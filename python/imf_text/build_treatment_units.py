"""Builds the treatment units of the IMF application.

A unit is one IMF arrangement of one country. Its treatment status is 1 when the
arrangement carries at least one labour-market condition (policy area LAB) among
its binding conditions (prior actions, structural performance criteria and
structural benchmarks: types PA, SPC, SB) that was not waived and whose source
document is in the document collection; otherwise 0. The unit's text is the set of
source documents of its binding, non-waived conditions. Arrangements that share a
source document with another arrangement, or that span several countries, are
dropped.

Reads  the conditionality data set (one row per condition, with the columns
       Country Code, Arrangement ID, Year, Type, Policy Area (short), Waiver,
       Condition Source Document, Text, Number Applicable) and the folder of
       document texts (one .txt file per source document).
Writes a tab-separated file with one unit per line:
       country, arrangement, treatment (0/1), comma-separated year|document pairs.

    python build_treatment_units.py CONDITIONS.csv DOC_DIR units_LAB.tsv
"""
import argparse
import pandas as pd
import numpy as np
from collections import defaultdict, Counter
import sys, os

def read_imf_data(imf_data):

    data = pd.read_csv(imf_data)
    print(data.shape)

    country_year_to_policy = defaultdict(list)
    by_country = defaultdict(list)
    selected_texts = []

    cnt_id = defaultdict(list)

    for i, r in data.iterrows():

        cnt = r['Country Code']
        src = r['Condition Source Document']
        tp = r['Type']
        pa = r['Policy Area (short)']
        n = r['Number Applicable']
        y = r['Year']
        aid = r['Arrangement ID']

        txt = r['Text'].strip()

        waiver = r['Waiver']

        if txt and tp in ['PA', 'SPC', 'SB']:
            selected_texts.append(txt)

        if isinstance(src, str) and isinstance(pa, str):
            country_year_to_policy[(cnt, y)].append((pa, n))
            by_country[cnt].append((pa, src, y))

            cnt_id[(cnt, aid)].append((pa, src, y, tp, not np.isnan(waiver)))

        else:
            pass

    return by_country, country_year_to_policy, selected_texts, cnt_id


def get_existing_src(doc_dir):
    s = set()
    for fn in os.listdir(doc_dir):
        fn = fn[:-4]
        fn = fn.replace('-', '/')
        s.add(fn)
    return s


# A "treatment unit" is a tuple (country, [(year, source)], treatment status)
def write_units(units, filename):
    with open(filename, 'w') as f:
        for c, year_source, t, extra in units:
            ys_str = ','.join(f'{y}|{s}' for y, s in year_source)
            print(f'{c}\t{extra}\t{t}\t{ys_str}', file=f)

# *** Alternative, not used: document-level units ***
# Each document is a unit, treatment status is defined by the presence of a LAB policy.
def make_treatment_units_simple(by_country):
    units = []
    for cnt in sorted(by_country):
        stats = by_country[cnt]
        sources = sorted(set(src for _, src, _ in stats))
        for source in sources:
            treatment_status = 1*any(pa == 'LAB' for pa, s, _ in stats if s == source)
            year = min(y for _, s, y in stats if s == source)
            unit = (cnt, [(year, source)], treatment_status)
            units.append(unit)
    return units

# *** Alternative, not used: one source document per arrangement ***
def make_treatment_units_per_document(cnt_id):
    units = []
    for cnt, aid in sorted(cnt_id):
        l = cnt_id[(cnt, aid)]
        l = sorted(l, key=lambda t: (t[2], t[1], t[0]))

        T = 0
        selected_src = None
        selected_year = None
        for pa, src, y, tp, w in l:
            if w:
                continue
            if tp not in ['PA', 'SPC', 'SB']:
                continue
            if pa == 'LAB':
                selected_src = src
                selected_year = y
                T = 1
                break
        if not T:
            for pa, src, y, tp, w in l:
                if w:
                    continue
                if tp not in ['PA', 'SPC', 'SB']:
                    continue
                selected_src = src
                selected_year = y
                break
        if not selected_src:
            continue
        unit = (cnt, [(selected_year, selected_src)], T)
        units.append(unit)
    return units

# *** Used for the article: arrangement-level units with all source documents ***
# (country, [(year, source)], treatment status, arrangement)
def make_treatment_units_per_arrangement(cnt_id, existing_texts):
    units = []
    for cnt, aid in sorted(cnt_id):
        l = cnt_id[(cnt, aid)]
        l = sorted(l, key=lambda t: (t[2], t[1], t[0]))

        T = 0

        src_to_year = {}

        for pa, src, y, tp, waiver in l:
            if waiver:
                continue
            if tp not in ['PA', 'SPC', 'SB']:
                continue
            if src not in existing_texts:
                continue
            if pa == 'LAB':
                T = 1

            if src not in src_to_year:
                src_to_year[src] = y
            else:
                if y < src_to_year[src]:
                    src_to_year[src] = y

        if not src_to_year:
            continue

        ys = sorted((y, s) for s, y in src_to_year.items())
        units.append((cnt, ys, T, aid))

    arr_to_remove = set()
    if True:
        src_to_aid = defaultdict(set)
        for cnt, ys, T, aid in units:
            for _, s in ys:
                src_to_aid[s].add(aid)

        for s in src_to_aid:
            st = src_to_aid[s]
            if len(st) > 1:
                arr_to_remove.update(st)

    if True:
        aid_to_cnt = defaultdict(set)

        for cnt, ys, T, aid in units:
            aid_to_cnt[aid].add(cnt)

        for aid, cs in aid_to_cnt.items():
            if len(cs) > 1:
                arr_to_remove.add(aid)

    print(len(units))

    selected_units = [ u for u in units if u[3] not in arr_to_remove ]

    print(len(selected_units))

    return selected_units


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('conditions_csv', help='conditionality data set')
    ap.add_argument('doc_dir', help='folder with one .txt file per source document')
    ap.add_argument('out_tsv', help='units file to write')
    args = ap.parse_args()

    by_country, _, selected_texts, cnt_id = read_imf_data(args.conditions_csv)
    existing_texts = get_existing_src(args.doc_dir)
    units = make_treatment_units_per_arrangement(cnt_id, existing_texts)
    write_units(units, args.out_tsv)
