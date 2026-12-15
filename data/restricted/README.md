# Inputs that are not shipped

The application pipeline (`scripts/2_application_pipeline/`) and the diagnostics
that refit models (`scripts/4_diagnostics/`, the scripts marked Tier B) start from
three inputs that are not part of this package. Everything downstream of them is
shipped: the estimates in `results/reference-estimates/` and the tables in
`results/reference-tables/`.

Place the inputs in this folder, or in any folder whose path you give in the
environment variable `TL_DATA_RESTRICTED`.

| File or folder | What it is | Read by |
|---|---|---|
| `IMFVAC_RD1_20161102.dta` | Country-year panel, 7,560 rows (216 countries, 1980 to 2014): vaccination coverage, under-five mortality, IMF programme indicator and the tabular covariates. | `01_prepare_tabular.R` |
| `IMF_vac_data.csv` | The subset of the panel for countries with IMF policy text; it defines the list of tabular covariates. | `01_prepare_tabular.R` |
| `IMFPolicyText/` | 423 term-document matrices, one CSV per text representation, in four sub-folders (see below). About 4 GB. | `02_prepare_text.R` |

Check the panel file before you use it. A damaged copy of `IMFVAC_RD1_20161102.dta`
exists, in which two scrambled 8-kilobyte blocks affect 27 rows (Cuba, Denmark and
the Dominican Republic). The SHA-256 checksums are:

```
c9845dd1a8c6f18c0e74c6272580bffbf693b6ea2ca01c2cade76d407a1a2035  intact file
e9c10a56bba313812b17a0469d582bea1c6642aa3650cd129989b8cca955b5ca  damaged copy
```

`01_prepare_tabular.R` stops with an error when a country-year occurs twice or a
country has a missing year, as is the case in the damaged copy.

## The term-document matrices

Each CSV has one row per treatment unit (an IMF arrangement of one country). The
first columns identify the unit (`IMF_country`, `IMF_arrangement`, `IMF_T` for
labour-market conditionality, `IMF_years_docs`); the remaining columns are the
terms or topics of the representation.

| Sub-folder | Distiller | Files | File name pattern |
|---|---|---|---|
| `overlap_merged/` | Similarity matcher | 115 | `overlap_<vocabulary size>_<threshold>.csv` |
| `dspara_merged/` | Passage classifier | 120 | `dspara_<vocabulary size>_<threshold>.csv` |
| `inlp_merged/` | Iterative null-space projection | 35 | `inlp_<vocabulary size>_<iterations>.csv` |
| `lda_merged/` | Topic finder | 153 | `imf_malletlda_v<vocabulary size>_<topics removed>.csv` |

The matrices were built from the IMF's Executive Board documents with the code in
`python/imf_text/`. The documents come from the IMF's public archives and are
subject to the archive's terms for redistribution, which is why neither the
documents nor the matrices derived from them are included here.

## The tabular data

The panel combines public sources: the World Development Indicators, the Quality of
Government data set (United Nations population figures, Ross-Mahdavi oil production,
Freedom House ratings, the Database of Political Institutions), the Uppsala Conflict
Data Program, United Nations General Assembly voting data and IMF programme records.
The article's appendix lists the source of every covariate.

## Access

To obtain the inputs for replication, contact the corresponding author of the
article.
