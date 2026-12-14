"""Diagnostic: how well can T and U be predicted from a text representation?

    python test_classification.py <root>/csv/data_0.csv <root>/text_repr/0/no_clean.csv

Prints the five-fold cross-validated accuracy of a logistic regression predicting
the treatment T and the unobserved confounder U (column C_p) from the matrix.
A good distiller lowers the T accuracy while keeping the U accuracy.
"""
import pandas as pd
import sys

from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score

data_file = sys.argv[1]
tdm_file = sys.argv[2]

df = pd.read_csv(data_file)
T = df['T']
U = df['C_p']

X = pd.read_csv(tdm_file).to_numpy()

Tscore = cross_val_score(LogisticRegression(), X, T).mean()
Uscore = cross_val_score(LogisticRegression(), X, U).mean()

print(f'T accuracy: {Tscore:.4f}')
print(f'U accuracy: {Uscore:.4f}')
