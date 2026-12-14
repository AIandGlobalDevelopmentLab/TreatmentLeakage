"""Step 6 of the simulation: the effect estimates.

For one estimator ("representation") this computes the inverse-propensity-weighted
estimate of the average treatment effect in every batch and writes one estimate
per line to <root>/results/<name>.txt. Propensities come from an L2-regularized
logistic regression (scikit-learn defaults, C = 1), estimated out of fold with
ten unshuffled folds; numerical covariates are standardized and the text block is
L2-normalized per document. Instances whose estimated propensity lies outside
(1e-12, 1 - 1e-12) are left out.

Names that need no text:
  group_diff    difference in mean outcomes, no adjustment
  not_adjusted  adjusts for the observed covariates C1-C3 only (ignores U)
  observed      adjusts for C1-C3 and the confounder U as if it were observed
  observed_T    as observed, with the treatment itself added (a deliberately leaked model)
  trueprop      uses the true propensity score
Any other name is read as the text representation <root>/text_repr/<i>/<name>.csv,
which is used together with C1-C3.

By default the estimate is the Horvitz-Thompson form (weighted sums divided by the
number of included instances); --use-hajek gives the self-normalized form and
--use-matching a propensity-score matching estimate instead.

    python ipw.py no_clean
    python ipw.py no_clean --props 0      # write the propensities of batch 0 instead
"""
import argparse
import os
import sys, time
import numpy as np
import pandas as pd
from sklearn.model_selection import KFold
from sklearn.linear_model import LogisticRegression, LinearRegression
from sklearn.preprocessing import StandardScaler, Normalizer
from sklearn.metrics import mean_squared_error

def estimate_propensities(C, T, n_folds=10, prop_estimator=LogisticRegression, probs=True):
    if n_folds == 1:
        prop_scorer = prop_estimator().fit(C, T)
        if probs:
            return prop_scorer.predict_proba(C)[:, 1]
        else:
            return prop_scorer.decision_function(C)[:, 1]
    else:
        folds = KFold(n_splits=n_folds)
        prop_scores = []
        for train_index, test_index in folds.split(C):
            prop_scorer = prop_estimator().fit(C[train_index], T[train_index])

            if probs:
                scores = prop_scorer.predict_proba(C[test_index])
                if len(scores.shape) != 2 or scores.shape[1] != 2:
                    raise Exception('Illegal shape')
                prop_scores.append(scores[:, 1])
            else:
                scores = prop_scorer.decision_function(C[test_index])
                if len(scores.shape) != 1:
                    raise Exception('Illegal shape')
                prop_scores.append(scores)
        return np.hstack(prop_scores)


def ATE_prop_matching_new2(C, T, Y, caliper_std=0.5, with_replacement=True, prop_estimator=LogisticRegression,
                           n_folds=10, verbose=False, no_lr=True):
    if isinstance(prop_estimator, np.ndarray):
        P = prop_estimator
    else:
        P = estimate_propensities(C, T, n_folds, prop_estimator)

    t0 = time.time()

    C_T0 = C[T == 0]
    Y_T0 = Y[T == 0]
    P_T0 = P[T == 0]

    C_T1 = C[T == 1]
    Y_T1 = Y[T == 1]
    P_T1 = P[T == 1]

    n_T0 = sum(T == 0)
    n_T1 = sum(T == 1)

    caliper = caliper_std * np.std(P)

    selected = []

    seen_T0 = np.zeros(n_T0)
    seen_T1 = np.zeros(n_T1)

    if with_replacement or n_T1 <= n_T0:
        for i_t1, p in enumerate(P_T1):

            if with_replacement:
                i_t0 = np.argmin(np.abs(P_T0 - p))
            else:
                i_t0 = np.argmin(np.abs(P_T0 - p) + 100 * seen_T0)
                if seen_T0[i_t0]:
                    continue

            pdiff = np.abs(P_T0[i_t0] - p)
            if pdiff < caliper:
                selected.append((C_T1[i_t1], 1, Y_T1[i_t1]))
                selected.append((C_T0[i_t0], 0, Y_T0[i_t0]))
                seen_T0[i_t0] = 1
                seen_T1[i_t1] = 1

    if with_replacement or n_T1 > n_T0:
        for i_t0, p in enumerate(P_T0):

            if with_replacement:
                i_t1 = np.argmin(np.abs(P_T1 - p))
            else:
                i_t1 = np.argmin(np.abs(P_T1 - p) + 100 * seen_T1)
                if seen_T1[i_t1]:
                    continue

            pdiff = np.abs(P_T1[i_t1] - p)
            if pdiff < caliper:
                selected.append((C_T1[i_t1], 1, Y_T1[i_t1]))
                selected.append((C_T0[i_t0], 0, Y_T0[i_t0]))
                seen_T0[i_t0] = 1
                seen_T1[i_t1] = 1

    X_m = np.array([list(c) + [t] for c, t, _ in selected])
    Y_m = np.array([y for _, _, y in selected])
    T_m = X_m[:, -1]

    t1 = time.time()

    if verbose:
        print(f'Number of selected instances: {len(selected)}')
        d = np.mean(Y_m[T_m == 1]) - np.mean(Y_m[T_m == 0])
        print(f'matched mean(Y[T=1])-mean(Y[T=0]): {d:.2f}')
        print(f'Matching time: {t1 - t0:.2f}')

    if no_lr:
        return np.mean(Y_m[T_m == 1]) - np.mean(Y_m[T_m == 0]), len(selected)/len(Y)
    else:
        lr = LinearRegression().fit(X_m, Y_m)
        return (lr.coef_[-1])

def ipwe(C, T, Y, n_folds=10, threshold=1e-3, prop_estimator=LogisticRegression, props_file=None, refprops=None, use_hajek=False):
    if isinstance(prop_estimator, np.ndarray):
        P1 = prop_estimator
    else:
        P1 = estimate_propensities(C, T, n_folds, prop_estimator)

    if props_file:
        with open(props_file, 'w') as f:
            for p in P1:
                print(f'{p:.4f}', file=f)
        if refprops is not None:
            mse = mean_squared_error(logodds(refprops), logodds(P1))
            print(f'Propensity log-odds MSE: {mse:.3f}')

    included = (P1 > threshold) & (P1 < 1 - threshold)
    n = included.sum()

    sum1 = np.sum(Y * T * included / P1) #/ n
    sum0 = np.sum(Y * (1 - T) * included / (1 - P1)) #/ n

    nhat1 = np.sum(T*included / P1)
    nhat0 = np.sum((1-T)*included / (1-P1))

    if use_hajek:
        return sum1/nhat1 - sum0/nhat0, n/len(Y)
    else:
        return sum1/n - sum0/n, n/len(Y)

def logodds(p):
    p = np.clip(p, 1e-16, 1-1e-16)
    return np.log(p)-np.log(1-p)

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('repr_name', help='estimator or text representation (see above)')
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    ap.add_argument('--props', type=int, default=None, metavar='BATCH',
                    help='write the estimated propensities of this one batch instead of the estimates')
    ap.add_argument('--use-hajek', action='store_true', help='self-normalized (Hajek) weights')
    ap.add_argument('--use-matching', action='store_true', help='propensity-score matching instead of weighting')
    args = ap.parse_args()

    repr_name = args.repr_name
    use_hajek = args.use_hajek
    use_matching = args.use_matching

    THRESHOLD = 1e-12

    if args.props is not None:
        firstdoc = args.props
        lastdoc = firstdoc + 1
        dump_props = True
        print(f'Computing propensities for batch {firstdoc}.')
    else:
        firstdoc = args.first
        lastdoc = args.last
        dump_props = False
        print(f'Using batches {firstdoc} to {lastdoc - 1}.')

    data_dir = f'{args.root}/csv'
    text_dir = f'{args.root}/text_repr'
    os.makedirs(f'{args.root}/results/props', exist_ok=True)
    res_file = f'{args.root}/results/{repr_name}.txt'

    if dump_props:
        props_file = f'{args.root}/results/props/{firstdoc}_{repr_name}.txt'
    else:
        props_file = None

    prop_estimator = lambda: LogisticRegression(max_iter=100000)

    if not dump_props:
        out = open(res_file, 'w')

    for i in range(firstdoc, lastdoc):
        if not dump_props:
            print('.', end='')
        sys.stdout.flush()
        if (i + 1) % 50 == 0:
            print(f' {i + 1}')

        data = pd.read_csv(f'{data_dir}/data_{i}.csv')
        C = data[data.columns[:3]].to_numpy()
        T = data['T'].to_numpy()
        Y = data.Y.to_numpy()

        refprops = data.true_prop.to_numpy() if dump_props else None

        if repr_name == 'trueprop':
            if not use_matching:
                ATE_est, prop_included = ipwe(C, T, Y, threshold=THRESHOLD, prop_estimator=data.true_prop.to_numpy(),
                                              props_file=props_file, refprops=refprops, use_hajek=use_hajek)
            else:
                ATE_est, prop_included = ATE_prop_matching_new2(C, T, Y, prop_estimator=data.true_prop.to_numpy(),
                                                                verbose=dump_props)
        elif repr_name == 'group_diff':
            mu_t0 = Y[T==0].mean()
            mu_t1 = Y[T==1].mean()
            ATE_est = mu_t1 - mu_t0
            prop_included = 1
        elif repr_name == 'observed' or repr_name == 'observedH':
            C = data[data.columns[:4]].to_numpy()
            ss = StandardScaler()
            Cs = ss.fit_transform(C)
            if not use_matching:
                ATE_est, prop_included = ipwe(Cs, T, Y, threshold=THRESHOLD, prop_estimator=prop_estimator,
                                              props_file=props_file, refprops=refprops, use_hajek=use_hajek)
            else:
                ATE_est, prop_included = ATE_prop_matching_new2(Cs, T, Y, prop_estimator=prop_estimator,
                                                                verbose=dump_props)
        elif repr_name == 'observed_T':
            C = data[data.columns[:5]].to_numpy()
            ss = StandardScaler()
            Cs = ss.fit_transform(C)
            if not use_matching:
                ATE_est, prop_included = ipwe(Cs, T, Y, threshold=THRESHOLD, prop_estimator=prop_estimator,
                                              props_file=props_file, refprops=refprops, use_hajek=use_hajek)
            else:
                ATE_est, prop_included = ATE_prop_matching_new2(Cs, T, Y, prop_estimator=prop_estimator,
                                                                verbose=dump_props)

        elif repr_name == 'not_adjusted':
            ss = StandardScaler()
            Cs = ss.fit_transform(C)
            if not use_matching:
                ATE_est, prop_included = ipwe(Cs, T, Y, threshold=THRESHOLD, prop_estimator=prop_estimator,
                                              props_file=props_file, refprops=refprops, use_hajek=use_hajek)
            else:
                ATE_est, prop_included = ATE_prop_matching_new2(Cs, T, Y, prop_estimator=prop_estimator,
                                                                verbose=dump_props)
        else:
            Xt = pd.read_csv(f'{text_dir}/{i}/{repr_name}.csv').to_numpy()

            ss = StandardScaler()
            Cs = ss.fit_transform(C)

            nrm = Normalizer()
            Xtn = nrm.fit_transform(Xt) # also for LDA?

            C_Xt = np.c_[Cs, Xtn]

            if not use_matching:
                ATE_est, prop_included = ipwe(C_Xt, T, Y, threshold=THRESHOLD, prop_estimator=prop_estimator,
                                              props_file=props_file, refprops=refprops, use_hajek=use_hajek)
            else:
                ATE_est, prop_included = ATE_prop_matching_new2(C_Xt, T, Y, prop_estimator=prop_estimator,
                                                                verbose=dump_props)

        if not dump_props:
            print(ATE_est, file=out)
            out.flush()
        else:
            print(f'Estimated ATE: {ATE_est:.3f}')
            print(f'Proportion included: {prop_included:.3f}')

    if not dump_props:
        print()
        out.close()

if __name__ == '__main__':
    main()
