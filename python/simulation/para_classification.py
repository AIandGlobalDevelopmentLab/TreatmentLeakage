"""Distiller: passage classifier (distant supervision at the paragraph level).

Half of the documents train a first classifier in which every paragraph inherits
the treatment label of its document. The paragraphs of the other half are ranked
by that classifier; the n_selected highest and lowest ranked are labelled as
treatment paragraphs and 2 * n_selected from the middle of the ranking as other
paragraphs, and a second classifier is trained on them. A paragraph is kept when
the second classifier's treatment score is BELOW the threshold, so a lower
threshold removes more text. The kept text is written as a TF-IDF matrix over the
256 most frequent terms.

Reads  <root>/csv/data_<i>.csv and <root>/texts/<i>/texts
Writes <root>/text_repr/<i>/dspara_<n_selected>_<threshold>.csv
"""
import argparse
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.model_selection import cross_val_score, train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
import pandas as pd
import sys
import baseline_text_representations

def distsup_para_classification(X, Y, n_selected, threshold):

    # multi-paragraph documents
    X1, X2, Y1, Y2 = train_test_split(X, Y, test_size=0.5, random_state=0)

    Xp1 = [p for doc in X1 for p in doc]
    Yp1 = [l for doc, l in zip(X1, Y1) for _ in doc]

    model = make_pipeline(TfidfVectorizer(analyzer=lambda doc: doc),
                          LogisticRegression(max_iter=10000))
    model.fit(Xp1, Yp1)


    Xp2 = [p for doc in X2 for p in doc]

    scores = model.predict_proba(Xp2)
    ranked = sorted(zip(scores[:, 1], Xp2))

    Xpf = [p for _, p in ranked[:n_selected]]
    Xpf.extend([p for _, p in ranked[-n_selected:]])
    Xpf.extend([p for _, p in ranked[len(ranked) // 2 - n_selected: len(ranked) // 2 + n_selected]])
    Ypf = [1]*n_selected + [1]*n_selected + [0]*n_selected*2


    model2 = make_pipeline(TfidfVectorizer(analyzer=lambda doc: doc),
                           LogisticRegression(max_iter=10000))

    model2.fit(Xpf, Ypf)

    all_paras = [p for doc in X for p in doc]
    scores2 = model2.predict_proba(all_paras)[:, 1] # probability of T para

    ix = 0
    pruned_docs = []
    for doc in X:
        pruned_doc = []
        for p in doc:
            if scores2[ix] < threshold:
                pruned_doc.append(p)
            ix += 1
        pruned_docs.append('\n'.join(pruned_doc))


    return pruned_docs


def clean_T(text_dir, n_docs, csv_file, n_selected, threshold, voc_size, outfile_template):

    df = pd.read_csv(csv_file)
    T = df['T']

    docs = []
    for i in range(0, n_docs):
        fn = f'{i}.txt'
        lines, _, _ = baseline_text_representations.read_text(text_dir + '/' + fn)
        docs.append([l for _, l in lines])

    pruned_docs = distsup_para_classification(docs, T, n_selected, threshold)

    run_id = f'{n_selected}_{threshold}'
    outfilename = outfile_template.format(run_id)
    baseline_text_representations.save_vectorized(pruned_docs, outfilename, voc_size)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    ap.add_argument('--n-docs', type=int, default=10000, help='documents per batch')
    ap.add_argument('--n-selected', type=int, default=1000,
                    help='paragraphs taken from the top, the bottom and (twice) the middle of the ranking')
    ap.add_argument('--thresholds', type=float, nargs='+', default=[0.75],
                    help='one output file per threshold (the published runs used 0.25, 0.5 and 0.75)')
    args = ap.parse_args()

    VOC_SIZE = 256
    print(f'Running dist-sup paragraph pruning with {args.n_selected} top/middle/bottom and thresholds {args.thresholds}.')
    for run in range(args.first, args.last):
        print('.', end='')
        sys.stdout.flush()
        if (run+1) % 50 == 0:
            print(f' {run+1}')
        in_csv = f'{args.root}/csv/data_{run}.csv'
        in_text_dir = f'{args.root}/texts/{run}/texts'
        out_csv_templ = f'{args.root}/text_repr/{run}/dspara_' + '{}.csv'
        for threshold in args.thresholds:
            clean_T(in_text_dir, args.n_docs, in_csv, args.n_selected, threshold, VOC_SIZE, out_csv_templ)
    print()
