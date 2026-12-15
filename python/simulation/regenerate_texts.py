"""Step 3 of the simulation: the documents of each batch.

Every document is assembled from a fixed pool of GPT-2 paragraphs (made by
generate_paragraph_pool.py): for an instance with treatment T and confounder C_p
it draws, for one random country, 4 treatment paragraphs, 4 confounder paragraphs
and 12 residual paragraphs and shuffles them. It also writes 5 separate treatment
paragraphs per document (texts_Tsep), which the passage-treatment matcher uses as
its treatment exemplars. Batch i is seeded with random.seed(i).

Reads  <root>/csv/data_<i>.csv and the pool folders.
Writes <root>/texts/<i>/texts/<doc>.txt and <root>/texts/<i>/texts_Tsep/<doc>.txt
"""
import argparse
import os
import re
from collections import defaultdict
import random
import pandas as pd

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

# (country, var, val) -> lines
def read_text(filename, grouped_lines):
    with open(filename, encoding='utf-8') as f:
        text = f.read()
    lines = text.split('\n\n')
    lines = [l.strip() for l in lines]
    for line in lines:
        for var, value, _, cnt, _ in prompt_re.findall(line):
            grouped_lines[(cnt, var, value)].append(line)

def read_texts_2(dir_name, max_id, tsep):
    grouped_lines = defaultdict(list)
    for i in range(1, max_id+1):
        if tsep:
            fn = f'{i}_T.txt'
        else:
            fn = f'{i}.txt'
        read_text(dir_name + '/' + fn, grouped_lines)
    return grouped_lines


class ShufflerWrapper:
    def __init__(self, l):
        self.l = l

    def __iter__(self):
        return ShufflerWrapperIter(self.l)


class ShufflerWrapperIter:
    def __init__(self, l):
        self.l = list(l)
        self.next_ix = len(self.l)

    def __next__(self):
        if self.next_ix == len(self.l):
            random.shuffle(self.l)
            self.next_ix = 0
        out = self.l[self.next_ix]
        self.next_ix += 1
        return out


def generate_new_texts(old_texts, old_texts_Tsep, Cp, T, sizes):
    texts_iter = {k: iter(ShufflerWrapper(v)) for k, v in old_texts.items()}
    texts_Tsep_iter = {k: iter(ShufflerWrapper(v)) for k, v in old_texts_Tsep.items()}

    out = []
    out_Tsep = []

    for cp, t in zip(Cp, T):

        country = random.choice(countries)

        lines = []
        for _ in range(sizes['T']):
            lines.append(next(texts_iter[(country, 'T', str(int(t)))]))

        for _ in range(sizes['Cp']):
            lines.append(next(texts_iter[(country, 'Cp', str(int(cp)))]))

        for _ in range(sizes['R']):
            lines.append(next(texts_iter[(country, 'R', '1')]))

        random.shuffle(lines)

        out.append(lines)

        lines_T = []
        for _ in range(sizes['T_separate']):
            lines_T.append(next(texts_Tsep_iter[(country, 'T_separate', str(int(t)))]))

        out_Tsep.append(lines_T)

    return out, out_Tsep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--pool-dir', default='generated', help='folder with the pool documents 1.txt ... <n-texts>.txt')
    ap.add_argument('--n-texts', type=int, default=6333, help='number of pool documents')
    ap.add_argument('--tsep-dir', default='generated/T_wrongorder',
                    help='folder with the separate treatment texts 1_T.txt ... <n-tsep>_T.txt')
    ap.add_argument('--n-tsep', type=int, default=9536, help='number of separate treatment texts')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    args = ap.parse_args()

    print('Reading old texts...')
    old_data = read_texts_2(args.pool_dir, args.n_texts, False)
    old_data_Tsep = read_texts_2(args.tsep_dir, args.n_tsep, True)
    print('Done.')

    for ix in range(args.first, args.last):
        print(f'{ix}')

        data = pd.read_csv(f'{args.root}/csv/data_{ix}.csv')

        Cp = data.C_p.to_numpy()
        T = data['T'].to_numpy()

        random.seed(ix)

        texts_new, texts_new_Tsep = generate_new_texts(old_data, old_data_Tsep, Cp, T,
                                                       {'T': 4, 'Cp': 4, 'R': 12, 'T_separate': 5})

        out_dir = f'{args.root}/texts/{ix}'
        os.makedirs(f'{out_dir}/texts', exist_ok=True)
        os.makedirs(f'{out_dir}/texts_Tsep', exist_ok=True)

        for i in range(len(texts_new)):
            fn = f'{out_dir}/texts/{i}.txt'
            with open(fn, 'w', encoding='utf-8') as f:
                for l in texts_new[i]:
                    print(l, file=f)
                    print(file=f)
            fn_T = f'{out_dir}/texts_Tsep/{i}.txt'
            with open(fn_T, 'w', encoding='utf-8') as f:
                for l in texts_new_Tsep[i]:
                    print(l, file=f)
                    print(file=f)

if __name__ == '__main__':
    main()
