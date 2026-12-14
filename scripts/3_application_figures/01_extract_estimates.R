# scripts/3_application_figures/01_extract_estimates.R
# Extracts all stored effect estimates of the application into two tidy CSVs that
# the figure script (02_figures.R) and the checks (03_checks.R) read.
#
# Inputs (stored estimates; est_in() reads output/estimates/<kind>/ if the pipeline
# has been rerun, otherwise the shipped results/reference-estimates/<kind>/):
#   tabular/effects.<out>.rds        list(Bootstraps [1064], observed_effect)
#                                    (from 2_application_pipeline/03_ipw_tabular_only.R)
#   tabular/effects.text.<out>.rds   list(Bootstraps [1596], observed_effect), legacy
#                                    text benchmark (from 04_ipw_legacy_text_benchmark.R)
#   point/effects.<spec>.rds         1-row data.frame (mcv pol3 dtp3 bcg mr_under5_WDI)
#                                    (from 05_ipw_text_point_estimates.R)
#   bootstrap/effects.<spec>.rds     list of 1014 one-row data.frames, country-block
#                                    bootstrap (from 06_ipw_text_bootstrap.R)
# Outputs: output/tables/data_tabular.csv, output/tables/data_specs.csv
# Run tier: Tier A: runs from the shipped files.
#
# The source_file column of data_tabular.csv keeps the original relative path
# ("results/reference-estimates/tabular/...") of each stored estimate.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

OUTCOMES <- c("mcv", "pol3", "dtp3", "bcg", "mr_under5_WDI")

## ---------------------------------------------------------------- tabular ----
summarize_draws <- function(x) {
  x <- as.numeric(x)
  c(boot_mean = mean(x, na.rm = TRUE),
    boot_sd   = sd(x,   na.rm = TRUE),
    q025 = unname(quantile(x, 0.025, na.rm = TRUE)),
    q05  = unname(quantile(x, 0.05,  na.rm = TRUE)),
    q95  = unname(quantile(x, 0.95,  na.rm = TRUE)),
    q975 = unname(quantile(x, 0.975, na.rm = TRUE)),
    n_draws = sum(!is.na(x)),
    n_na    = sum(is.na(x)))
}

tab_rows <- list()
for (series in c("tabular", "legacy_text")) {
  for (o in OUTCOMES) {
    f <- if (series == "tabular") sprintf("effects.%s.rds", o) else sprintf("effects.text.%s.rds", o)
    path <- file.path(est_in("tabular"), f)
    r <- readRDS(path)
    s <- summarize_draws(unlist(r$Bootstraps))
    tab_rows[[length(tab_rows) + 1]] <- data.frame(
      series = series, outcome = o, observed = r$observed_effect,
      t(s), source_file = paste0("results/reference-estimates/tabular/", f),
      stringsAsFactors = FALSE)
  }
}
df_tab <- do.call(rbind, tab_rows)
write.csv(df_tab, tab_out("data_tabular.csv"), row.names = FALSE)
cat("data_tabular.csv:", nrow(df_tab), "rows\n")

## ------------------------------------------------------------------ specs ----
pe_dir <- est_in("point")
se_dir <- est_in("bootstrap")
pe_files <- sort(list.files(pe_dir, pattern = "^effects\\..*\\.rds$"))
stopifnot(length(pe_files) == 423)

parse_spec <- function(fname) {
  spec <- sub("^effects\\.", "", sub("\\.rds$", "", fname))
  if (grepl("^imf_malletlda_v", spec)) {
    m <- regmatches(spec, regexec("^imf_malletlda_v([0-9]+)_([0-9]+)$", spec))[[1]]
    return(data.frame(spec = spec, distiller = "malletlda",
                      size = as.integer(m[2]), thr_raw = m[3],
                      stringency = as.numeric(m[3]), stringsAsFactors = FALSE))
  }
  m <- regmatches(spec, regexec("^(overlap|dspara|inlp)_([0-9]+)_([0-9]+)$", spec))[[1]]
  stopifnot(length(m) == 4)
  dist <- m[2]; size <- as.integer(m[3]); raw <- m[4]
  if (dist == "inlp") {
    val <- as.numeric(raw)                       # iterations 1..7
  } else {
    val <- as.numeric(paste0(substr(raw, 1, 1), ".", substr(raw, 2, nchar(raw))))  # '00025'->0.0025, '10'->1.0
  }
  data.frame(spec = spec, distiller = dist, size = size, thr_raw = raw,
             stringency = val, stringsAsFactors = FALSE)
}

meta <- do.call(rbind, lapply(pe_files, parse_spec))

# verify threshold sets against the documented grids
ov_expect <- sort(c(1.0,0.8,0.6,0.4,0.3,0.25,0.2,0.15,0.1,0.075,0.05,0.04,0.03,0.025,0.02,
                    0.015,0.01,0.005,0.0025,0.001,0.0005,0.0002,0.0001))
ov_got <- sort(unique(meta$stringency[meta$distiller == "overlap"]))
stopifnot(isTRUE(all.equal(ov_got, ov_expect)))
ds_got <- sort(unique(meta$stringency[meta$distiller == "dspara"]))
stopifnot(length(ds_got) == 24, min(ds_got) == 0.05, max(ds_got) == 1.0)
stopifnot(identical(sort(unique(meta$stringency[meta$distiller == "inlp"])), as.numeric(1:7)))
stopifnot(identical(sort(unique(meta$stringency[meta$distiller == "malletlda"])), as.numeric(0:16)))
cat("Threshold grids verified: overlap 23, dspara 24 (0.05-1.0), inlp 1-7, lda k 0-16\n")
cat("Sizes: overlap/dspara/inlp:", paste(sort(unique(meta$size[meta$distiller != "malletlda"])), collapse = ","),
    "| lda vocab:", paste(sort(unique(meta$size[meta$distiller == "malletlda"])), collapse = ","), "\n")

extract_sens_matrix <- function(se_list) {
  # returns draws x 5 matrix; robust to malformed elements
  bad <- 0L
  rows <- lapply(se_list, function(d) {
    if (is.data.frame(d) && all(OUTCOMES %in% names(d)) && nrow(d) == 1) {
      as.numeric(d[1, OUTCOMES])
    } else { bad <<- bad + 1L; rep(NA_real_, 5) }
  })
  m <- do.call(rbind, rows)
  colnames(m) <- OUTCOMES
  attr(m, "bad_elements") <- bad
  m
}

all_rows <- vector("list", length(pe_files))
t0 <- Sys.time()
for (i in seq_along(pe_files)) {
  f <- pe_files[i]
  mi <- meta[i, ]
  pe <- readRDS(file.path(pe_dir, f))
  stopifnot(is.data.frame(pe), all(OUTCOMES %in% names(pe)), nrow(pe) == 1)
  se <- readRDS(file.path(se_dir, f))
  M <- extract_sens_matrix(se)
  rows <- lapply(OUTCOMES, function(o) {
    s <- summarize_draws(M[, o])
    data.frame(spec = mi$spec, distiller = mi$distiller, size = mi$size,
               thr_raw = mi$thr_raw, stringency = mi$stringency,
               outcome = o, point = as.numeric(pe[1, o]), t(s),
               n_sens_elements = length(se), bad_elements = attr(M, "bad_elements"),
               stringsAsFactors = FALSE)
  })
  all_rows[[i]] <- do.call(rbind, rows)
  if (i %% 60 == 0) cat(sprintf("  ... %d/%d specs (%.0fs)\n", i, length(pe_files),
                                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
df_specs <- do.call(rbind, all_rows)
write.csv(df_specs, tab_out("data_specs.csv"), row.names = FALSE)
cat("data_specs.csv:", nrow(df_specs), "rows (", length(pe_files), "specs x 5 outcomes )\n")

## ------------------------------------------------------------------ checks ----
cat("\n== integrity checks ==\n")
cat("specs with any NA draws:", length(unique(df_specs$spec[df_specs$n_na > 0])), "\n")
if (any(df_specs$n_na > 0)) {
  print(unique(df_specs[df_specs$n_na > 0, c("spec", "outcome", "n_na")]))
}
cat("specs with bad list elements:", length(unique(df_specs$spec[df_specs$bad_elements > 0])), "\n")
cat("n_sens_elements range:", paste(range(df_specs$n_sens_elements), collapse = "-"), "\n")

# INLP: are point estimates literally constant across iterations?
cat("\n== INLP constancy check (point estimates by size) ==\n")
inlp <- df_specs[df_specs$distiller == "inlp", ]
for (sz in sort(unique(inlp$size))) {
  sub <- inlp[inlp$size == sz, ]
  rng <- tapply(sub$point, sub$outcome, function(x) diff(range(x)))
  cat(sprintf("size %6d: max range of point estimate across iters 1-7 = %.6g\n", sz, max(rng)))
}
cat("\n== INLP sd constancy (does the bootstrap SD vary across iters?) ==\n")
for (sz in sort(unique(inlp$size))) {
  sub <- inlp[inlp$size == sz, ]
  rng <- tapply(sub$boot_sd, sub$outcome, function(x) diff(range(x)))
  cat(sprintf("size %6d: max range of boot SD across iters 1-7 = %.6g\n", sz, max(rng)))
}

# dspara direction: distance of each threshold's point vector from the undistilled benchmark
cat("\n== dspara direction check (size 16384): L2 distance to overlap_16384_10 point vector ==\n")
und <- df_specs[df_specs$spec == "overlap_16384_10", c("outcome", "point")]
ds  <- df_specs[df_specs$distiller == "dspara" & df_specs$size == 16384, ]
for (t in sort(unique(ds$stringency))) {
  v <- merge(ds[ds$stringency == t, c("outcome", "point")], und, by = "outcome", suffixes = c("", ".und"))
  cat(sprintf("  thr %-6g L2=%7.3f  mort=%8.3f\n", t, sqrt(sum((v$point - v$point.und)^2)),
              v$point[v$outcome == "mr_under5_WDI"]))
}
cat("\nDone.\n")
