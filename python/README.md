# Python code

Two folders. `simulation/` holds the code of the simulation study. `imf_text/`
holds the code that turned the IMF documents into the term-document matrices of
the application.

Install the packages listed in `requirements.txt` (Python 3.12). Only
`generate_paragraph_pool.py` needs `torch` and `transformers`; a GPU is
recommended for it.

## simulation/

### The steps

| Step | Script | What it writes |
|---|---|---|
| 1 | `generate_structured_data.py` | The numerical data of each batch: covariates, confounder, treatment, outcome and true propensity for 10,000 units. Seeded with the batch number, so it is exactly reproducible. |
| 2 | `generate_paragraph_pool.py` | A pool of GPT-2 paragraphs on the treatment, confounder and residual topics. Prompts, keywords and shifts are in `generation-config.yaml`. |
| 3 | `regenerate_texts.py` | The documents of each batch. Every document is assembled from pool paragraphs that match the unit's treatment and confounder values: 4 treatment, 4 confounder and 12 residual paragraphs, in random order. |
| 4 | `baseline_text_representations.py` | TF-IDF representations (256 terms) of the full text, of the text without treatment paragraphs (oracle) and of the text without treatment and confounder paragraphs (over-distilled). |
| 5 | `overlap_cleaning.py`, `para_classification.py`, `inlp.py` | The representations after the similarity matcher, the passage classifier and iterative null-space projection. |
| 6 | `ipw.py` | One effect estimate per batch for a given representation: a logistic propensity model fitted out of fold (10 folds), then inverse-propensity weighting. |
| 7 | `collect_results.py` | `results/all_results.csv`, one row per batch and one column per estimator. |

`run_simulation.py` runs the steps in order. `lda_repr.py` is a topic-model
variant based on scikit-learn; it is not the topic finder of the article (see
below). `test_classification.py` reports how well a classifier recovers the
treatment from a representation.

### Running it

```
cd python/simulation

# two-minute end-to-end test on a small pool; the numbers mean nothing
python run_simulation.py --smoke

# check the four estimators that use no text against the published table
python verify_reference_columns.py

# a full-size pool (about 75 minutes on one GPU), then the first 20 batches (about 10 minutes per batch in one process)
python generate_paragraph_pool.py --out generated --seed 0
python run_simulation.py --pool-dir generated --last 20
python compare_with_published.py ../../data/simulation/all_results_221005.csv new_generation/results/all_results.csv
```

One batch of 10,000 documents needs about 0.4 GB of disk space. All 1,000 batches
take several days of computing.

### What can and cannot be reproduced

- **Exactly:** the numerical data of every batch, and from them the columns
  `group_diff` and `trueprop` of `data/simulation/all_results_221005.csv`. The
  columns `not_adjusted` and `observed` reproduce to within about 0.01 (the largest
  difference seen over the 1,000 batches was 0.0102, with scikit-learn 1.8); the
  difference comes from the version of scikit-learn.
- **In distribution only:** every column that uses text. The paragraph pool behind
  the published table was generated in 2021 without a random seed and was not
  archived. `generate_paragraph_pool.py` is a seeded re-implementation of the
  original generator; a pool from it is a new draw, so the text-based estimates of a
  rerun cannot match the published ones batch by batch. `compare_with_published.py`
  compares a rerun with the published table, paired by batch. In a rerun of batches
  0 to 19 with the pool of seed 0, ten of the twelve text-based columns had a mean
  within 0.3 of the published mean over the same batches; `overlap_0.7` and
  `dspara_1000_0.25` differed by 0.7 and 0.8. The spread across batches was similar,
  and in each distiller family the same setting had the smallest bias as in the
  published table. One pool is shared by all batches, so a shift that comes from the
  pool does not average out over batches.
- **Not with this package:** the topic-finder columns (`malletlda_*`). They were
  produced with MALLET, whose scripts are not included.

### Details worth knowing

- `ipw.py` computes the Horvitz-Thompson form of the weighting estimator by
  default; `--use-hajek` gives the normalised form.
- Documents are assembled by resampling paragraphs from the pool, so the same
  paragraph can occur in many documents and batches. Every document has the same
  composition: 4 treatment, 4 confounder and 12 residual paragraphs.
- The passage classifier's features are single characters, not words
  (`TfidfVectorizer(analyzer=lambda doc: doc)` applied to strings).
- `ipw.py` overwrites the result file of an estimator, and `collect_results.py`
  joins the estimator files of one `--root` folder by row. Use a new `--root` folder
  for every range of batches; otherwise results of different ranges can be joined.
- The two functions in `inlp.py` come from the upstream INLP code and are left as they are (see
  `THIRD_PARTY_NOTICES.md`).
- In the passage classifier, a paragraph is kept when its predicted treatment
  score is below the threshold, so a lower threshold removes more text.

## imf_text/

A record of how the application's text representations were built. These files
need the IMF document collection and the conditionality data, which are not
shipped (see `data/restricted/README.md`), so they cannot be run from this package
alone.

| File | What it does |
|---|---|
| `build_treatment_units.py` | Defines the treatment units (one IMF arrangement of one country), their treatment status (at least one binding labour-market condition) and their documents. |
| `imf_distill_and_vectorize.ipynb` | The working notebook that applied the distillers to the documents and wrote the term-document matrices. It is kept as a record of the steps; it is not a script that runs from top to bottom, and some cells are exploratory or incomplete. It also needs `matplotlib` and `seaborn`. Several cells display document text: clear the outputs before sharing a copy that was run on the restricted documents. |
| `merge_units_matrix.py` | Adds the unit identifiers to every matrix; the merged files are what the R pipeline reads. |
| `split_imftexts.py` | Splits long documents into pieces of at most 5,000 words for topic modelling. |
