"""Step 7 of the simulation: one table with all estimates.

Pastes the per-estimator files <root>/results/<name>.txt (one estimate per batch,
written by ipw.py) into <root>/results/all_results.csv, one column per estimator
and one row per batch: the layout of data/simulation/all_results_221005.csv.
With --props BATCH it instead pastes the propensity files of that batch into
<root>/results/props_<BATCH>.csv (the layout of props_0_211230.csv).

    python collect_results.py
    python collect_results.py --props 0
"""
import argparse
import os

import pandas as pd

# Column order of the published table. Estimators that were not run are skipped.
ORDER = ['group_diff', 'not_adjusted', 'no_clean', 'observed', 'trueprop', 'oracle_clean', 'over_clean',
         'inlp_1', 'inlp_2', 'inlp_3',
         'dspara_1000_0.25', 'dspara_1000_0.5', 'dspara_1000_0.75',
         'overlap_0.7', 'overlap_0.3', 'overlap_0.1',
         'malletlda_2s', 'malletlda_4s', 'malletlda_8s']


def read_column(filename):
    with open(filename, encoding='utf-8') as f:
        return [float(line) for line in f if line.strip()]


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--props', type=int, default=None, metavar='BATCH')
    args = ap.parse_args()

    res_dir = f'{args.root}/results'
    if args.props is None:
        available = {fn[:-4] for fn in os.listdir(res_dir) if fn.endswith('.txt')}
        suffix, src_dir, out_file = '', res_dir, f'{res_dir}/all_results.csv'
    else:
        prefix = f'{args.props}_'
        available = {fn[len(prefix):-4] for fn in os.listdir(f'{res_dir}/props')
                     if fn.startswith(prefix) and fn.endswith('.txt')}
        suffix, src_dir, out_file = prefix, f'{res_dir}/props', f'{res_dir}/props_{args.props}.csv'

    names = [n for n in ORDER if n in available] + sorted(available - set(ORDER))
    columns = {n: read_column(f'{src_dir}/{suffix}{n}.txt') for n in names}

    lengths = {n: len(c) for n, c in columns.items()}
    if len(set(lengths.values())) != 1:
        raise SystemExit(f'The estimators cover different numbers of rows: {lengths}')

    pd.DataFrame(columns).to_csv(out_file, index=None)
    print(f'{out_file}: {len(names)} columns, {next(iter(lengths.values()))} rows')
