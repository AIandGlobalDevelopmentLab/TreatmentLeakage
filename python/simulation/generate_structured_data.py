"""Step 1 of the simulation: the numerical data of each batch.

For every batch i this writes <root>/csv/data_<i>.csv with the columns
C1, C2, C3 (observed covariates X), C_p (the unobserved binary confounder U),
T (treatment), Y (outcome) and true_prop (the true propensity score).
The true average treatment effect is 5.

Each batch is seeded with its own index (np.random.seed(i)), so this step
reproduces the published batches exactly.

    python generate_structured_data.py                 # 1,000 batches of 10,000 rows
    python generate_structured_data.py --last 1 --n 200
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

mu_c1 = 100
sig_c1 = 50
mu_c2 = 500
sig_c2 = 200
mu_c3 = -200
sig_c3 = 50
sig_y = 50

def generate_instances(n):
    c1 = np.random.normal(mu_c1, sig_c1, size=n)
    c2 = np.random.normal(mu_c2, sig_c2, size=n)
    c3 = np.random.normal(mu_c3, sig_c3, size=n)
    cp = np.random.binomial(1, 0.5, size=n)

    # these settings give almost perfect balance treated/untreated
    # modify the last offset to affect the balance
    prop_logit = 0.008 * c1 + 0.002 * c2 + 1.3 * cp - 2.47
    prop = 1 / (1 + np.exp(-prop_logit))

    t = 1 * (np.random.random(size=n) < prop)

    y0 = 0.34 * c1 - 0.15 * c2 - 25 * cp
    y1 = y0 + 5

    y0 += np.random.normal(0, sig_y, size=n)
    y1 += np.random.normal(0, sig_y, size=n)

    y = t * y1 + (1 - t) * y0

    return np.c_[c1, c2, c3, cp, t, prop, y0, y1, y]


def generate_batch(i, n):
    """The data frame of batch i (seeded with i)."""
    np.random.seed(i)
    X = generate_instances(n)

    data = pd.DataFrame(X[:, [0, 1, 2, 3, 4, 8, 5]], columns=['C1', 'C2', 'C3', 'C_p', 'T', 'Y', 'true_prop'])
    data['C_p'] = data['C_p'].astype(int)
    data['T'] = data['T'].astype(int)
    return data


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    ap.add_argument('--n', type=int, default=10000, help='instances per batch')
    args = ap.parse_args()

    out_dir = f'{args.root}/csv'
    os.makedirs(out_dir, exist_ok=True)

    for i in range(args.first, args.last):
        if i % 10 == 0:
            print('.', end='')
            sys.stdout.flush()
        if i % 100 == 0:
            print()
        generate_batch(i, args.n).to_csv(f'{out_dir}/data_{i}.csv', index=None)
    print()
