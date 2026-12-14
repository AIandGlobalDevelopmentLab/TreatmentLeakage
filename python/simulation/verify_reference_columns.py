"""Recomputes the four estimators that need no text and compares them with the
published simulation table.

The numerical data of every batch are seeded, so the columns group_diff,
not_adjusted, observed and trueprop of data/simulation/all_results_221005.csv can
be recomputed without the paragraph pool. group_diff and trueprop involve no
model fit and should agree to floating-point precision; not_adjusted and observed
involve a logistic regression and agree up to small differences between versions
of scikit-learn.

    python verify_reference_columns.py              # all 1,000 batches, a few minutes
    python verify_reference_columns.py --last 50
"""
import argparse
import os

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

from generate_structured_data import generate_batch
from ipw import ipwe

HERE = os.path.dirname(os.path.abspath(__file__))
PUBLISHED = os.path.join(HERE, '..', '..', 'data', 'simulation', 'all_results_221005.csv')

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--published', default=PUBLISHED)
    ap.add_argument('--first', type=int, default=0)
    ap.add_argument('--last', type=int, default=1000)
    ap.add_argument('--n', type=int, default=10000)
    ap.add_argument('--out', default=None, help='optional CSV for the recomputed columns')
    args = ap.parse_args()

    published = pd.read_csv(args.published)
    prop_estimator = lambda: LogisticRegression(max_iter=100000)
    THRESHOLD = 1e-12

    rows = []
    for i in range(args.first, args.last):
        data = generate_batch(i, args.n)
        C = data[data.columns[:3]].to_numpy()
        C_U = data[data.columns[:4]].to_numpy()
        T = data['T'].to_numpy()
        Y = data.Y.to_numpy()
        rows.append({
            'group_diff': Y[T == 1].mean() - Y[T == 0].mean(),
            'not_adjusted': ipwe(StandardScaler().fit_transform(C), T, Y, threshold=THRESHOLD,
                                 prop_estimator=prop_estimator)[0],
            'observed': ipwe(StandardScaler().fit_transform(C_U), T, Y, threshold=THRESHOLD,
                             prop_estimator=prop_estimator)[0],
            'trueprop': ipwe(C, T, Y, threshold=THRESHOLD, prop_estimator=data.true_prop.to_numpy())[0],
        })
        if (i + 1) % 50 == 0:
            print(f'{i + 1} batches', flush=True)

    new = pd.DataFrame(rows, index=range(args.first, args.last))
    old = published.loc[new.index, new.columns]
    if args.out:
        new.to_csv(args.out, index_label='batch')

    print(f'\nBatches {args.first} to {args.last - 1}; true effect = 5')
    print(f'{"estimator":<14}{"max |diff|":>12}{"mean recomputed":>18}{"mean published":>17}')
    for c in new.columns:
        d = np.abs(new[c].to_numpy() - old[c].to_numpy()).max()
        print(f'{c:<14}{d:>12.2e}{new[c].mean():>18.6f}{old[c].mean():>17.6f}')
