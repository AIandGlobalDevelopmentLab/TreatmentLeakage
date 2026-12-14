"""Distiller: topic finder, scikit-learn variant (NOT the variant in the article).

A 32-topic latent Dirichlet allocation model is fitted on the 256 most frequent
terms; topics are ranked by how strongly they are associated with the treatment
(ANOVA F), and the k most treatment-associated topics are dropped. The remaining
topic proportions are the document representation.

This scikit-learn variant produced the columns lda_0 ... lda_5 of the earlier
simulation run (data/simulation/all_results_211230.csv). The topic-finder results
reported in the article (columns malletlda_2s, _4s, _8s of all_results_221005.csv)
were produced with MALLET; that code is not part of this package (see README).

Reads  <root>/csv/data_<i>.csv and <root>/texts/<i>/texts
Writes <root>/text_repr/<i>/lda_<k>.csv
"""
import argparse
import sys
import pandas as pd

from sklearn.feature_extraction.text import CountVectorizer
from sklearn.decomposition import LatentDirichletAllocation
from sklearn.feature_selection import f_classif
import baseline_text_representations

def run_lda(doc_matrix, n_topics):
    lda = LatentDirichletAllocation(
        n_components=n_topics,  # number of topics
        learning_method="online",  # faster training by using the "online" algorithm
        max_iter=5,  # number of epochs
        random_state=0,  # random seed for reproducibility
        n_jobs=8,  # uses 8 available CPU cores
        verbose=0  # shows some output during training
    )
    lda.fit(doc_matrix)
    return lda.transform(doc_matrix)

def clean_T(text_dir, n_docs, csv_file, n_pruned_topics_range, outfile_template):
    df = pd.read_csv(csv_file)
    T = df['T']

    docs = []
    for i in range(0, n_docs):
        fn = f'{i}.txt'
        lines, _, _ = baseline_text_representations.read_text(text_dir + '/' + fn)
        docs.append( '\n'.join(l for _, l in lines) )

    tf_vectorizer = CountVectorizer(
        max_features=256, stop_words=[]
    )

    doc_matrix = tf_vectorizer.fit_transform(docs)

    doc_topics = run_lda(doc_matrix, 32)

    topic_scores, _ = f_classif(doc_topics, T)
    scored = sorted(zip(topic_scores, range(doc_topics.shape[1])), reverse=True)

    sorted_cols = [ix for _, ix in scored]

    for nt in range(n_pruned_topics_range[0], n_pruned_topics_range[1]):
        outfilename = outfile_template.format(nt)
        cols = sorted_cols[nt:]

        filtered_doc_topics = doc_topics[:, cols]
        filtered_docs_df = pd.DataFrame(filtered_doc_topics, columns=['c' + str(c) for c in cols])
        filtered_docs_df.to_csv(outfilename, index=None)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    ap.add_argument('--n-docs', type=int, default=10000, help='documents per batch')
    ap.add_argument('--pruned-min', type=int, default=0, help='smallest number of dropped topics')
    ap.add_argument('--pruned-max', type=int, default=6, help='one past the largest number of dropped topics')
    args = ap.parse_args()

    print(f'Running LDA pruning with {args.pruned_min} to {args.pruned_max} pruned topics.')
    for run in range(args.first, args.last):
        print('.', end='')
        sys.stdout.flush()
        if (run+1) % 50 == 0:
            print(f' {run+1}')
        in_csv = f'{args.root}/csv/data_{run}.csv'
        in_text_dir = f'{args.root}/texts/{run}/texts'
        out_csv_templ = f'{args.root}/text_repr/{run}/lda_' + '{}.csv'
        clean_T(in_text_dir, args.n_docs, in_csv, (args.pruned_min, args.pruned_max), out_csv_templ)
    print()
