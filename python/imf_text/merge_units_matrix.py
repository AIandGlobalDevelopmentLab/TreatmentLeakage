"""Adds the unit identifiers to every term-document matrix in a folder.

Each matrix (one row per treatment unit, in the order of the units file) gets four
leading columns: IMF_country, IMF_arrangement, IMF_T (treatment) and IMF_years_docs
(the year|document pairs of the unit). These merged files are what the R pipeline
reads (scripts/2_application_pipeline/02_prepare_text.R).

    python merge_units_matrix.py units_LAB.tsv MATRIX_DIR MERGED_DIR
"""
import pandas as pd
import sys, os

def read_treatment_units(key_file):
    out = []

    with open(key_file) as f:
        out = [l.strip().split('\t') for l in f]

    for i, ts in enumerate(out):
        if len(ts) != 4:
            raise Exception('illegal number of columns')
        if ts[2] not in ['0', '1']:
            raise Exception('illegal T value')

    return out

def merge(units, matrix_file, output_file):

    df = pd.read_csv(matrix_file)

    df.insert(0, 'IMF_country', [u[0] for u in units])
    df.insert(1, 'IMF_arrangement', [u[1] for u in units])
    df.insert(2, 'IMF_T', [int(u[2]) for u in units])
    df.insert(3, 'IMF_years_docs', [u[3] for u in units])

    df.to_csv(output_file, index=None)

def merge_all(units, dirname, outdirname):
    for fn in sorted(os.listdir(dirname)):
        print(fn)
        merge(units, dirname + '/' + fn, outdirname + '/' + fn)

if __name__ == '__main__':
    unit_file = sys.argv[1]
    in_dir = sys.argv[2]
    out_dir = sys.argv[3]
    os.makedirs(out_dir, exist_ok=True)
    units = read_treatment_units(unit_file)
    merge_all(units, in_dir, out_dir)
