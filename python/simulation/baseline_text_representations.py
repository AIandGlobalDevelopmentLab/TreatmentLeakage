"""Step 4 of the simulation: the reference text representations.

For every batch this reads the documents, strips the prompt tags and writes three
TF-IDF matrices over the 256 most frequent terms:
  no_clean.csv      all paragraphs (non-distilled text: full treatment leakage)
  oracle_clean.csv  confounder and residual paragraphs only (perfect distillation)
  over_clean.csv    residual paragraphs only (over-distillation)
The functions read_text and save_vectorized are shared by the distiller scripts.

Reads  <root>/texts/<i>/texts/<doc>.txt
Writes <root>/text_repr/<i>/{no_clean,oracle_clean,over_clean}.csv
"""
import argparse
import os
import sys, re
from sklearn.feature_extraction.text import TfidfVectorizer
import pandas as pd

MAX_FEATURES = 256

countries = [
    'Afghanistan',
    'Albania',
    'Algeria',
    'Andorra',
    'Angola',
    'Antigua and Barbuda',
    'Argentina',
    'Armenia',
    'Australia',
    'Austria',
    'Azerbaijan',
    'The Bahamas',
    'Bahrain',
    'Bangladesh',
    'Barbados',
    'Belarus',
    'Belgium',
    'Belize',
    'Benin',
    'Bhutan',
    'Bolivia',
    'Bosnia and Herzegovina',
    'Botswana',
    'Brazil',
    'Brunei',
    'Bulgaria',
    'Burkina Faso',
    'Burundi'
]

country_re = '(' + '|'.join(countries) + ')'
prompt_re = re.compile(rf'<prompt source="(.*?)" value="(.*?)">(.|\s)*?{country_re}(.|\s)*?</prompt>')


def read_text(filename):
    with open(filename, encoding='utf-8') as f:
        text = f.read()

    variables = {}
    country = None

    lines = text.split('\n\n')
    lines = [l.strip() for l in lines]

    noprompt_lines = []

    for line in lines:
        for m in prompt_re.findall(line):
            if not country:
                country = m[3]
            if m[0] not in variables:
                variables[m[0]] = m[1]
            noprompt_line = prompt_re.sub('', line)
            noprompt_lines.append(((m[0], m[1]), noprompt_line))

    return noprompt_lines, variables, country.strip()

def save_vectorized(docs, filename, voc_size):
    vec = TfidfVectorizer(max_features=voc_size)
    X = vec.fit_transform(docs).toarray()

    df = pd.DataFrame(X, columns=vec.get_feature_names_out())
    df.to_csv(filename, index=None)

def process_documents(dir_name, n_docs, outdir_name):

    orig_docs = []
    oracleclean_docs = []
    overclean_docs = []

    for i in range(0, n_docs):
        fn = f'{i}.txt'

        lines, _, _ = read_text(dir_name + '/' + fn)

        oracleclean_lines = []
        overclean_lines = []

        for (var, _), line in lines:
            if var == 'R':
                overclean_lines.append(line)
                oracleclean_lines.append(line)
            elif var == 'Cp':
                oracleclean_lines.append(line)

        orig_docs.append( '\n'.join(l for _, l in lines) )
        oracleclean_docs.append( '\n'.join(oracleclean_lines) )
        overclean_docs.append( '\n'.join(overclean_lines) )

    save_vectorized(orig_docs, f'{outdir_name}/no_clean.csv', MAX_FEATURES)
    save_vectorized(oracleclean_docs, f'{outdir_name}/oracle_clean.csv', MAX_FEATURES)
    save_vectorized(overclean_docs, f'{outdir_name}/over_clean.csv', MAX_FEATURES)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    ap.add_argument('--n-docs', type=int, default=10000, help='documents per batch')
    ap.add_argument('--mod', type=int, default=1,
                    help='with --offset: process only batches with batch %% mod == offset (to split the work over processes)')
    ap.add_argument('--offset', type=int, default=0)
    args = ap.parse_args()

    for run in range(args.first, args.last):
        if run % args.mod == args.offset:
            indir = f'{args.root}/texts/{run}/texts'
            outdir = f'{args.root}/text_repr/{run}'

            os.makedirs(outdir, exist_ok=True)
            process_documents(indir, args.n_docs, outdir)
