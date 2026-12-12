# Survey-Weighted Regression and Machine Learning for Classifying Diagnosed Diabetes in the U.S. Virgin Islands and Puerto Rico

Supplementary materials, codebook documentation, and reproducible workflows supporting the manuscript:

> **Survey-Weighted Regression and Machine Learning for Classifying Diagnosed Diabetes in the U.S. Virgin Islands and Puerto Rico: A Matched-Cycle Benchmarking and Comparative Study Using the 2023 CDC BRFSS**

## Overview
This repository houses supplementary documentation and analytical artifacts accompanying the study, including:
- **Codebook Verification Notes:** Exact disposition documentation for the 2023 CDC BRFSS calculated hypertension (`_RFHYPE6`, derived from `BPHIGH6`) and high blood cholesterol (`_RFCHOL3`, derived from `CHOLCHK3` and `TOLDHI3`) indicators.
- **Manuscript Revision Notes:** Updated wording for **Section 2.8** and **Section 4.5** documenting how code `9` aggregates `"Don't know / Not sure"`, `"Refused"`, and `"Missing"` responses rather than representing a separate skip/not-asked routing category.
- **Supplementary Tables & Scripts:** Additional model diagnostics, survey-weighted benchmarking outputs, and analysis code (add or remove items below to match your uploaded files).

## Suggested Repository Structure
```text
├── README.md
├── codebook/
│   └── brfss_2023_rfhype6_rfchol3_disposition.md
├── manuscript_updates/
│   └── section_2_8_and_4_5_updates.md
├── scripts/
│   └── ...
└── supplementary_tables/
    └── ...
