"""Splits every document text into pieces of at most 5,000 words.

Each file <name> in IN_DIR is written as <name>.0, <name>.1, ... in OUT_DIR, with
the words spread evenly over the pieces. This prepares long documents for topic
modelling.

    python split_imftexts.py IN_DIR OUT_DIR
"""
import sys, os
import numpy as np

MAX_NWORDS = 5000

def split_file(indir, outdir, filename):
    with open(indir + '/' + filename) as f:
        words = []
        for l in f:
            l = l.strip()
            if l:
                words.extend(l.split())
                
    nbr_files = int(np.ceil(len(words) / MAX_NWORDS))
    split_size = int(np.ceil(len(words) / nbr_files))
    
    for i in range(nbr_files):
        of = outdir + '/' + filename + '.' + str(i)
        with open(of, 'w') as f:
            sub = words[i*split_size: (i+1)*split_size]
            print(' '.join(sub), file=f)

if __name__ == '__main__':
    in_dir, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    for fn in sorted(os.listdir(in_dir)):
        split_file(in_dir, out_dir, fn)
