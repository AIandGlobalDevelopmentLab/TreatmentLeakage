# scripts/5_appendix/identification_counterexample.R
# Numerical checks for the identification section and the proof appendix of the
# revised article. They show why the appendix conditions on (U, X) and why two
# representations that keep equally much information about U need not give the same
# estimand. arXiv version 1 states the equality as an expectation; the revised
# article replaces it (see the README).
# Two computations:
#   PART 1: counterexample to the equality ATE_{0,1} = ATE_{1,0}
#           ("both preserve half the information about U, lost in different places").
#   PART 2: counterexample to a pairwise version of the positivity condition
#           (W' \perp T | U + positivity in (X,U) does NOT imply 0 < Pr(T=1|X,W') < 1).
# All quantities computed by EXACT enumeration (no simulation error); a Monte Carlo
# check (n = 5,000,000, seed 20260711) is appended for Part 1.
#
# Inputs : none
# Output : output/tables/identification_counterexample.txt (also printed to the console)
# Run tier: Tier A: runs from the shipped files.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

out_lines <- character(0)
say <- function(...) {
  s <- sprintf(...)
  cat(s, "\n")
  out_lines <<- c(out_lines, s)
}

## ---------------------------------------------------------------------------
## PART 1: ATE_{0,1} vs ATE_{1,0}
## ---------------------------------------------------------------------------
## Structural model (no X for clarity; X plays no role in the equality):
##   U = (U1, U2) uniform on {0,1}^2                      -> H(U) = 2 bits
##   T | U ~ Bernoulli( plogis( alpha * (U1 + U2 - 1) ) ) -> both bits drive T
##   Y = beta1*U1 + beta2*U2 + tau*T + eps,  E[eps]=0     -> U1 (and optionally U2) drives Y
##
## Scenario ATE_{1,0}: W_U perfectly faithful (W_U = U); distiller imperfect,
##   keeps only U2  ==> adjust for V = U2.   (Loses the outcome-relevant bit U1.)
## Scenario ATE_{0,1}: W_U imperfectly faithful, keeps only U1; distiller perfect
##   ==> adjust for V = U1.                  (Loses the treatment-only bit U2.)
## Each representation preserves exactly 1 of 2 bits: I(V;U) = 1 bit = H(U)/2.
## "Half the information" is preserved in BOTH scenarios, but in different places.

adjusted_ate <- function(cells, vname) {
  # cells: data.frame with u1, u2, p (cell prob), pT (Pr(T=1|u)), ey1, ey0
  v <- cells[[vname]]
  tot <- 0
  for (val in unique(v)) {
    idx <- v == val
    pv  <- sum(cells$p[idx])
    # E[Y | T=1, V=val] and E[Y | T=0, V=val]
    w1 <- cells$p[idx] * cells$pT[idx]
    w0 <- cells$p[idx] * (1 - cells$pT[idx])
    ey1 <- sum(w1 * cells$ey1[idx]) / sum(w1)
    ey0 <- sum(w0 * cells$ey0[idx]) / sum(w0)
    tot <- tot + pv * (ey1 - ey0)
  }
  tot
}

naive_ate <- function(cells) {
  w1 <- cells$p * cells$pT
  w0 <- cells$p * (1 - cells$pT)
  sum(w1 * cells$ey1) / sum(w1) - sum(w0 * cells$ey0) / sum(w0)
}

full_ate <- function(cells) {  # adjust for U = (U1,U2) jointly: backdoor truth check
  sum(cells$p * (cells$ey1 - cells$ey0))
}

make_cells <- function(alpha, beta1, beta2, tau) {
  g <- expand.grid(u1 = 0:1, u2 = 0:1)
  g$p   <- 1/4
  g$pT  <- plogis(alpha * (g$u1 + g$u2 - 1))
  g$ey1 <- beta1 * g$u1 + beta2 * g$u2 + tau   # E[Y | T=1, U=u]
  g$ey0 <- beta1 * g$u1 + beta2 * g$u2         # E[Y | T=0, U=u]
  g
}

run_case <- function(label, alpha, beta1, beta2, tau) {
  cells <- make_cells(alpha, beta1, beta2, tau)
  a_true <- tau
  a_full <- full_ate(cells)                 # sanity: should equal tau
  a_01   <- adjusted_ate(cells, "u1")       # ATE_{0,1}: adjust for U1
  a_10   <- adjusted_ate(cells, "u2")       # ATE_{1,0}: adjust for U2
  a_nai  <- naive_ate(cells)
  say("--- %s ---", label)
  say("  alpha=%.4f (plogis(alpha)=%.2f), beta1=%.1f, beta2=%.1f, tau=%.1f",
      alpha, plogis(alpha), beta1, beta2, tau)
  say("  true ATE (tau)                       : %.6f", a_true)
  say("  adjust for full U (sanity check)     : %.6f", a_full)
  say("  ATE_{0,1}  (adjust for U1, F-half)   : %.6f   bias = %+.6f", a_01, a_01 - tau)
  say("  ATE_{1,0}  (adjust for U2, D-half)   : %.6f   bias = %+.6f", a_10, a_10 - tau)
  say("  naive (no adjustment)                : %.6f   bias = %+.6f", a_nai, a_nai - tau)
  say("  ATE_{0,1} - ATE_{1,0}                : %+.6f", a_01 - a_10)
  invisible(c(a01 = a_01, a10 = a_10))
}

say("==========================================================================")
say("PART 1: Counterexample to the equality ATE_{0,1} = ATE_{1,0}")
say("==========================================================================")
say("U=(U1,U2) uniform on {0,1}^2, H(U)=2 bits; each proxy keeps exactly 1 bit")
say("(I(V;U)=1 bit = half), but a DIFFERENT bit in the two scenarios.")
say("")

alpha <- qlogis(0.8)   # log(4): Pr(T=1|U1+U2=2)=0.8, =1: 0.5, =0: 0.2

# Case A: U1 drives Y, U2 drives only T (through the sum). Clean asymmetry.
resA <- run_case("Case A: Y = U1 + T  (outcome bit = U1; U2 affects T only)",
                 alpha, beta1 = 1, beta2 = 0, tau = 1)
say("")
# Case B: both bits drive Y, asymmetrically. Both estimands biased, still unequal.
resB <- run_case("Case B: Y = 2*U1 + 0.5*U2 + T (both bits confound, asymmetric)",
                 alpha, beta1 = 2, beta2 = 0.5, tau = 1)
say("")

## Monte Carlo confirmation of Case A (plug-in adjusted means, n large)
set.seed(20260711)
n  <- 5e6
u1 <- rbinom(n, 1, 0.5); u2 <- rbinom(n, 1, 0.5)
tt <- rbinom(n, 1, plogis(alpha * (u1 + u2 - 1)))
y  <- 1 * u1 + 1 * tt + rnorm(n)   # Case A with noise
adj_mc <- function(v) {
  tot <- 0
  for (val in unique(v)) {
    idx <- v == val
    tot <- tot + mean(idx) *
      (mean(y[idx & tt == 1]) - mean(y[idx & tt == 0]))
  }
  tot
}
say("Monte Carlo check, Case A (n = 5e6, Y includes N(0,1) noise):")
say("  ATE_{0,1} (adjust U1): %.4f   [exact: %.6f]", adj_mc(u1), resA["a01"])
say("  ATE_{1,0} (adjust U2): %.4f   [exact: %.6f]", adj_mc(u2), resA["a10"])
say("")

say("Reading: ATE_{0,1} recovers tau exactly (the lost bit U2 is instrument-like,")
say("not a confounder given U1), while ATE_{1,0} is biased upward -- and in Case A")
say("MORE biased than no adjustment at all (bias amplification / Z-bias from")
say("adjusting for the treatment-only bit while the outcome bit stays hidden).")
say("Equal AMOUNTS of preserved information about U do not equalize the estimands;")
say("preserving the SAME information (same sigma-algebra) is sufficient, trivially.")
say("")

## ---------------------------------------------------------------------------
## PART 2: the pairwise version of the positivity condition
## ---------------------------------------------------------------------------
say("==========================================================================")
say("PART 2: W' indep. of T given U, plus positivity in (X,U),")
say("        does NOT imply 0 < Pr(T=1 | X, W') < 1")
say("==========================================================================")
say("Model: U constant (trivial); X ~ Bern(1/2); B ~ Bern(1/2) indep.;")
say("       T = XOR(X, B); W' = B.")
say("Then: U = f(W') trivially (Assumption 1, surjective onto {u0});")
say("      Pr(T=1|X=x) = 1/2 in (0,1)  -> positivity in (X,U) HOLDS;")
say("      Pr(T=1|W'=b) = 1/2          -> W' indep T given U HOLDS (as stated);")
say("      but Pr(T=1|X=x, W'=b) = 1{x XOR b = 1} is DEGENERATE (0 or 1).")
say("")
g <- expand.grid(x = 0:1, b = 0:1); g$p <- 1/4; g$t <- as.integer(xor(g$x, g$b))
for (b in 0:1) say("  Pr(T=1 | W'=%d)        = %.2f", b,
                   sum(g$p[g$b == b & g$t == 1]) / sum(g$p[g$b == b]))
for (x in 0:1) say("  Pr(T=1 | X=%d)         = %.2f", x,
                   sum(g$p[g$x == x & g$t == 1]) / sum(g$p[g$x == x]))
for (x in 0:1) for (b in 0:1)
  say("  Pr(T=1 | X=%d, W'=%d)  = %.2f   <-- degenerate cells", x, b,
      sum(g$p[g$x == x & g$b == b & g$t == 1]) / sum(g$p[g$x == x & g$b == b]))
say("")
say("Conclusion: positivity given (X, W') needs the conditioning")
say("set (U, X):  W' indep (T, X) | U  (DAG-implied, since W's parents are U, R)")
say("plus positivity in (X, U). The pairwise version W' indep T | U is too weak.")

writeLines(out_lines, tab_out("identification_counterexample.txt"))
