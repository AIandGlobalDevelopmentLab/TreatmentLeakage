"""Compares a rerun of simulation batches (new seeded paragraph pool) with the published table.

The numerical data of batch i are identical in both, so the comparison is paired by batch:
only the text differs. For each estimator the script prints the published mean over all
1,000 batches, the published and rerun means over the rerun batches, the spread across
batches in both, and the paired difference with its standard error.

    python compare_with_published.py ../../data/simulation/all_results_221005.csv new_generation/results/all_results.csv [first_batch] [OUT.csv]
"""
import sys
import numpy as np
import pandas as pd

TRUE_ATE = 5.0
pub = pd.read_csv(sys.argv[1])
new = pd.read_csv(sys.argv[2])
first = int(sys.argv[3]) if len(sys.argv) > 3 else 0
n = len(new)
sub = pub.iloc[first:first + n].reset_index(drop=True)
rename = {c: c.replace('dspara_1000_', 'dspara_') for c in pub.columns}
rows = []
for c in pub.columns:
    if c not in new.columns:
        rows.append(dict(estimator=rename[c], note='not produced by this package'))
        continue
    d = new[c] - sub[c]
    se = d.std(ddof=1) / np.sqrt(n)
    rows.append(dict(estimator=rename[c],
                     published_bias_1000=pub[c].mean() - TRUE_ATE,
                     published_bias_same_batches=sub[c].mean() - TRUE_ATE,
                     rerun_bias=new[c].mean() - TRUE_ATE,
                     published_sd_1000=pub[c].std(ddof=1),
                     rerun_sd=new[c].std(ddof=1),
                     paired_diff=d.mean(), paired_se=se,
                     z=d.mean() / se if se > 0 else 0.0,
                     max_abs_diff=d.abs().max()))
out = pd.DataFrame(rows)
pd.set_option('display.width', 250)
print(f'rerun batches {first} to {first + n - 1} (n = {n}); true effect {TRUE_ATE}')
print(out.round(3).to_string(index=False))
if len(sys.argv) > 4:
    out.to_csv(sys.argv[4], index=False)
