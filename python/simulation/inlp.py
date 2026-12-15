"""Distiller: null-space projector (iterative null-space projection, INLP).

Starting from the non-distilled TF-IDF matrix, a logistic regression predicting
the treatment is fitted n_iter times; after each fit the matrix is projected onto
the null space of the fitted weight vector, which removes the direction that
linearly predicts the treatment. More iterations remove more.

Reads  <root>/csv/data_<i>.csv and <root>/text_repr/<i>/no_clean.csv
Writes <root>/text_repr/<i>/inlp_<n_iter>.csv
"""
import argparse
import sys

import pandas as pd

############# INLP CODE #############
# The two functions below are taken from Ravfogel et al.'s nullspace_projection
# (MIT License, Copyright (c) 2022 Shauli Ravfogel); see THIRD_PARTY_NOTICES.md.
# originally from https://github.com/shauli-ravfogel/nullspace_projection/blob/master/src/inlp-oop/inlp.py
# described in https://aclanthology.org/2020.acl-main.647.pdf
import numpy as np
import scipy
from typing import List

def get_rowspace_projection(W: np.ndarray) -> np.ndarray:
    """
    :param W: the matrix over its nullspace to project
    :return: the projection matrix over the rowspace
    """

    if np.allclose(W, 0):
        w_basis = np.zeros_like(W.T)
    else:
        w_basis = scipy.linalg.orth(W.T)  # orthogonal basis

    w_basis = w_basis * np.sign(w_basis[0][0])  # handle sign ambiguity
    P_W = w_basis.dot(w_basis.T)  # orthogonal projection on W's rowspace

    return P_W


def get_projection_to_intersection_of_nullspaces(rowspace_projection_matrices: List[np.ndarray], input_dim: int):
    """
    Given a list of rowspace projection matrices P_R(w_1), ..., P_R(w_n),
    this function calculates the projection to the intersection of all nullspasces of the matrices w_1, ..., w_n.
    uses the intersection-projection formula of Ben-Israel 2013 http://benisrael.net/BEN-ISRAEL-NOV-30-13.pdf:
    N(w1)∩ N(w2) ∩ ... ∩ N(wn) = N(P_R(w1) + P_R(w2) + ... + P_R(wn))
    :param rowspace_projection_matrices: List[np.array], a list of rowspace projections
    :param dim: input dim
    """

    I = np.eye(input_dim)
    Q = np.sum(rowspace_projection_matrices, axis=0)
    P = I - get_rowspace_projection(Q)

    return P

############# END INLP CODE #############

from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler, Normalizer
from sklearn.pipeline import make_pipeline

def run_INLP(n_iter, X, Y):
    rowspace_projections = []

    Xp = X
    for i in range(n_iter):

        model = LogisticRegression(max_iter=100000)
        model.fit(Xp, Y)

        w = model.coef_

        P_rowspace_wi = get_rowspace_projection(w)
        rowspace_projections.append(P_rowspace_wi)

        P = get_projection_to_intersection_of_nullspaces(rowspace_projections, X.shape[1])

        Xp = Xp.dot(P)

    return Xp


def clean_T(text_repr_file, csv_file, n_iter, outfile_name):

    df = pd.read_csv(csv_file)
    T = df['T']
    
    X_df = pd.read_csv(text_repr_file)

    Xp = run_INLP(n_iter, X_df.to_numpy(), T)

    Xp_df = pd.DataFrame(Xp, columns=X_df.columns)
    Xp_df.to_csv(outfile_name, index=None)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='new_generation', help='working folder of the simulation')
    ap.add_argument('--first', type=int, default=0, help='first batch')
    ap.add_argument('--last', type=int, default=1000, help='one past the last batch')
    ap.add_argument('--n-iter', type=int, nargs='+', default=[3],
                    help='one output file per number of iterations (the published runs used 1, 2 and 3)')
    args = ap.parse_args()

    print(f'Running INLP with {args.n_iter} iterations.')
    for run in range(args.first, args.last):
        print('.', end='')
        sys.stdout.flush()
        if (run+1) % 50 == 0:
            print(f' {run+1}')
        in_csv = f'{args.root}/csv/data_{run}.csv'
        in_tdm = f'{args.root}/text_repr/{run}/no_clean.csv'
        for n_iter in args.n_iter:
            out_tdm = f'{args.root}/text_repr/{run}/inlp_{n_iter}.csv'
            clean_T(in_tdm, in_csv, n_iter, out_tdm)
    print()
