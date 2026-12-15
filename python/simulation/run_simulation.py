"""Runs the simulation steps in order for a range of batches.

    python run_simulation.py --pool-dir generated                    # all 1,000 batches (days of computing)
    python run_simulation.py --pool-dir generated --last 20          # the first 20 batches
    python run_simulation.py --smoke                                 # a two-minute end-to-end test

The steps (each is a script in this folder that can also be run on its own):
  1  generate_structured_data.py        numerical data of each batch (exactly reproducible)
  2  generate_paragraph_pool.py         GPT-2 paragraph pool (only with --make-pool or --smoke)
  3  regenerate_texts.py                documents of each batch, assembled from the pool
  4  baseline_text_representations.py   non-distilled, oracle-distilled and over-distilled text
  5  overlap_cleaning.py, para_classification.py, inlp.py   three of the four distillers
  6  ipw.py                             one effect estimate per batch and estimator
  7  collect_results.py                 <root>/results/all_results.csv

The topic finder of the article (MALLET) is not part of this package, so the
columns malletlda_* of the published table are not produced.

--smoke generates a small balanced pool (112 + 56 pool documents), one batch of
200 documents, and runs every step on it. It shows that the code runs from start
to finish; its numbers mean nothing.
"""
import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

NO_TEXT = ['group_diff', 'not_adjusted', 'observed', 'trueprop']
BASELINES = ['no_clean', 'oracle_clean', 'over_clean']
OVERLAP_THRESHOLDS = ['0.7', '0.3', '0.1']
DSPARA_THRESHOLDS = ['0.25', '0.5', '0.75']
INLP_ITERATIONS = ['1', '2', '3']


def run(script, *script_args):
    cmd = [sys.executable, os.path.join(HERE, script), *map(str, script_args)]
    print('\n>>>', ' '.join(cmd), flush=True)
    subprocess.run(cmd, check=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    ap.add_argument('--n-docs', type=int, default=10000, help='documents per batch')
    ap.add_argument('--n-selected', type=int, default=1000, help='see para_classification.py')
    ap.add_argument('--pool-dir', default='generated', help='folder of the paragraph pool')
    ap.add_argument('--n-texts', type=int, default=6333, help='pool documents in --pool-dir')
    ap.add_argument('--n-tsep', type=int, default=9536, help='separate treatment texts in --pool-dir/T_wrongorder')
    ap.add_argument('--make-pool', action='store_true', help='generate the pool first (GPU recommended)')
    ap.add_argument('--smoke', action='store_true', help='small end-to-end test; overrides the size arguments')
    args = ap.parse_args()

    pool_args = []
    if args.smoke:
        args.root, args.pool_dir = 'smoke_test/run', 'smoke_test/pool'
        args.first, args.last, args.n_docs, args.n_selected = 0, 1, 200, 100
        args.n_texts, args.n_tsep, args.make_pool = 112, 56, True
        pool_args = ['--design', 'balanced']

    rng = ['--root', args.root, '--first', args.first, '--last', args.last]

    run('generate_structured_data.py', *rng, '--n', args.n_docs)
    if args.make_pool:
        run('generate_paragraph_pool.py', '--out', args.pool_dir, '--n-docs', args.n_texts,
            '--n-tsep-docs', args.n_tsep, *pool_args)
    run('regenerate_texts.py', *rng, '--pool-dir', args.pool_dir, '--n-texts', args.n_texts,
        '--tsep-dir', f'{args.pool_dir}/T_wrongorder', '--n-tsep', args.n_tsep)
    run('baseline_text_representations.py', *rng, '--n-docs', args.n_docs)
    run('overlap_cleaning.py', *rng, '--n-docs', args.n_docs, '--thresholds', *OVERLAP_THRESHOLDS)
    run('para_classification.py', *rng, '--n-docs', args.n_docs, '--n-selected', args.n_selected,
        '--thresholds', *DSPARA_THRESHOLDS)
    run('inlp.py', *rng, '--n-iter', *INLP_ITERATIONS)

    estimators = (NO_TEXT + BASELINES
                  + [f'inlp_{k}' for k in INLP_ITERATIONS]
                  + [f'dspara_{args.n_selected}_{t}' for t in DSPARA_THRESHOLDS]
                  + [f'overlap_{t}' for t in OVERLAP_THRESHOLDS])
    for name in estimators:
        run('ipw.py', name, *rng)
    run('collect_results.py', '--root', args.root)
