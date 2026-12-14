"""Distiller: passage-treatment matcher (similarity-based passage removal).

A paragraph is removed when the cosine similarity between its TF-IDF vector and
the TF-IDF vector of the treatment exemplars (the separate treatment texts of the
batch, texts_Tsep) reaches the threshold; paragraphs with a similarity BELOW the
threshold are kept. A lower threshold therefore removes more text. The kept text
is written as a TF-IDF matrix over the 256 most frequent terms.

Reads  <root>/texts/<i>/texts and <root>/texts/<i>/texts_Tsep
Writes <root>/text_repr/<i>/overlap_<threshold>.csv
"""
import argparse
import sys
import pandas as pd
from sklearn.feature_extraction.text import TfidfVectorizer
import baseline_text_representations

def prune_by_overlap(doc_lines, voc_size, T_lines, thresholds):
    vec = TfidfVectorizer(max_features=voc_size)


    lines = [l for ls in doc_lines for l in ls]
    lines.extend(l for ls in T_lines for l in ls)


    vec.fit(lines)

    all_T = ' '.join(l for doc in T_lines for l in doc)

    T_vector = vec.transform([all_T])


    # (n_thr, n_docs)
    outputs = [[] for _ in thresholds]

    for doc in doc_lines:
        lines_vectors = vec.transform(doc)

        # These vectors are normalized, so we only need to compute the dots.
        dots = lines_vectors.dot(T_vector.T).toarray()


        filtered_paras = [[] for _ in thresholds]
        for dot, line in zip(dots, doc):
            for t, filtered in zip(thresholds, filtered_paras):
                if dot < t:
                    filtered.append(line.strip())

        for out, paras in zip(outputs, filtered_paras):
            if len(paras) == 0:
                out.append('this document is empty')
            else:
                out.append('\n'.join(paras))


    return outputs


def clean_T(text_dir, tsep_dir, n_docs, thresholds, voc_size, outfile_template):

    docs = []
    docs_Tsep = []
    for i in range(0, n_docs):
        fn = f'{i}.txt'
        lines, _, _ = baseline_text_representations.read_text(text_dir + '/' + fn)
        lines_Tsep, _, _ = baseline_text_representations.read_text(tsep_dir + '/' + fn)
        docs.append([l for _, l in lines])
        docs_Tsep.append([l for _, l in lines_Tsep])


    all_pruned = prune_by_overlap(docs, voc_size, docs_Tsep, thresholds)


    for t, docs in zip(thresholds, all_pruned):
        outfilename = outfile_template.format(t)
        baseline_text_representations.save_vectorized(docs, outfilename, voc_size)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    ap.add_argument('--n-docs', type=int, default=10000, help='documents per batch')
    ap.add_argument('--thresholds', type=float, nargs='+',
                    default=[0.7, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1])
    args = ap.parse_args()

    VOC_SIZE = 256
    print(f'Running overlap pruning with thresholds {args.thresholds}.')
    for run in range(args.first, args.last):
        print('.', end='')
        sys.stdout.flush()
        if (run+1) % 50 == 0:
            print(f' {run+1}')
        in_text_dir = f'{args.root}/texts/{run}/texts'
        in_tsep_dir = f'{args.root}/texts/{run}/texts_Tsep'
        out_csv_templ = f'{args.root}/text_repr/{run}/overlap_' + '{}.csv'
        clean_T(in_text_dir, in_tsep_dir, args.n_docs, args.thresholds, VOC_SIZE, out_csv_templ)
    print()
