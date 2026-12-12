# Survey-Weighted Regression and Machine Learning for Classifying Diagnosed Diabetes in the U.S. Virgin Islands and Puerto Rico

Supplementary materials, 2023 CDC BRFSS codebook documentation, and reproducible workflows supporting the manuscript:

> **Survey-Weighted Regression and Machine Learning for Classifying Diagnosed Diabetes in the U.S. Virgin Islands and Puerto Rico: A Matched-Cycle Benchmarking and Comparative Study Using the 2023 CDC BRFSS**

---

## Overview

This repository houses supplementary documentation, variable coding verification notes, manuscript text updates, and analysis code accompanying the study:

* **Codebook Verification Notes (`codebook/`):** Exact response-disposition documentation for the 2023 CDC BRFSS calculated hypertension (`_RFHYPE6`, derived from `BPHIGH6`) and high blood cholesterol (`_RFCHOL3`, derived from `CHOLCHK3` and `TOLDHI3`) indicators.
* **Manuscript Revision Notes (`manuscript_updates/`):** Updated wording for **Section 2.8** and **Section 4.5** documenting how value `9` aggregates `"Don't know / Not sure"`, `"Refused"`, and `"Missing"` responses rather than representing a separate skip/not-asked routing category.
* **Analysis Scripts (`scripts/`):** Reproducible 2023 BRFSS benchmarking workflow (`benchmark_diabetes.R`) covering cohort/Kish ESS diagnostics, 10×5 PSU-clustered cross-validation (`svyglm`, `ranger`, `xgboost`), survey-weighted evaluation metrics, and a Bayesian hierarchical GLMM (`brms`).
* **Supplementary Tables (`supplementary_tables/`):** Optional supplementary tables and diagnostic outputs.

---

## Repository Structure

```text
├── README.md
├── codebook/
│   └── brfss_2023_rfhype6_rfchol3_disposition.md
├── manuscript_updates/
│   └── section_2_8_and_4_5_updates.md
├── scripts/
│   └── benchmark_diabetes.R
└── supplementary_tables/
    └── (supplementary tables and diagnostic outputs)
```

---

## Data Source & Access

* **Primary Data Source:** 2023 Behavioral Risk Factor Surveillance System (BRFSS) Combined Land Line and Cell Phone public-use dataset (`LLCP2023`), produced and maintained by the Centers for Disease Control and Prevention (CDC).
* **Geographic Scope:** U.S. Virgin Islands (`_STATE = 78`) and Puerto Rico (`_STATE = 72`).
* **Complex Survey Design Variables:** Final composite weight `_LLCPWT`, primary sampling unit `_PSU`, and stratification variable `_STSTR`.
* **Raw Data Redistribution:** Raw CDC BRFSS microdata files are **not** stored or redistributed in this repository. Users reproducing the analyses should download the official 2023 LLCP data files and 2023 BRFSS Codebook directly from the CDC BRFSS website.
* **Key Variable Coding Note:** On calculated variables `_RFHYPE6` and `_RFCHOL3`, value `9` represents a combined `"Don't know / Not sure"`, `"Refused"`, or `"Missing"` disposition on the underlying questionnaire items (`BPHIGH6`, `CHOLCHK3`, and `TOLDHI3`), rather than a separate skip/not-asked routing code.

---

## How to Use These Materials

1. Review `codebook/brfss_2023_rfhype6_rfchol3_disposition.md` for variable derivation rules and missing/unknown response handling.
2. Consult `manuscript_updates/section_2_8_and_4_5_updates.md` for the exact revised manuscript text in **Section 2.8** and **Section 4.5**.
3. Obtain the official 2023 CDC BRFSS public-use dataset locally and configure the input path in `scripts/benchmark_diabetes.R` before running the pipeline.
