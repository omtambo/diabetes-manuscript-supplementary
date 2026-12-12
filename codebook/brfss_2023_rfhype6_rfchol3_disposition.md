# 2023 BRFSS Codebook Disposition: `_RFHYPE6` and `_RFCHOL3`

## Summary
In the **2023 Behavioral Risk Factor Surveillance System (BRFSS)** documentation, unknown/missing values on calculated indicators **`_RFHYPE6`** (hypertension) and **`_RFCHOL3`** (high blood cholesterol) are assigned code **`9`**, representing a combined **"Don't know / Not sure," "Refused," or "Missing"** response disposition on the underlying source items rather than a distinct skip/not-asked routing category.

---

## Variable-by-Variable Disposition

### `_RFHYPE6` — Calculated Hypertension Indicator
* **Underlying Source Item:** `BPHIGH6` (ever told by a doctor, nurse, or other health professional that you have high blood pressure).
* **Code `9` Disposition:** Reflects *Don't know / Not sure*, *Refused*, or *Missing* values on `BPHIGH6` rather than a separate skip/not-asked routing code.

### `_RFCHOL3` — Calculated High Blood Cholesterol Indicator
* **Underlying Source Items:** `CHOLCHK3` (how long since you last had your blood cholesterol checked) and `TOLDHI3` (ever told by a doctor, nurse, or other health professional that your blood cholesterol is high).
* **Code `9` Disposition:** Reflects *Don't know / Not sure*, *Refused*, or *Missing* values on `CHOLCHK3` or `TOLDHI3` rather than a separate skip/not-asked routing code.

---

## Analytical Implication
Because code `9` conflates respondent uncertainty (*Don't know / Not sure*), refusal (*Refused*), and item missingness (*Missing*) rather than denoting a structural skip pattern, analysts should explicitly document how code `9` is handled (retained as a separate category, complete-case exclusion, or imputation) in both methods and limitations sections.
