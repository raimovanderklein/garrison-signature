# Garrison Signature — reproducibility specification

A complete, frozen protocol. Nothing here is fit to outcome.

## 1. The signature (frozen, no fitted parameters)

Operates on CD8 T-cell subset fractions within a sample.

- **build** = effector/resident-memory + reserve CD8 (IL7R⁺, TCF7⁺).
- **engaged** = exhausted / CXCL13⁺ CD8 (incl. proliferating).
- **parked score** = `build_fraction − engaged_fraction`  (continuous; +1 fully parked, −1 fully deployed).
- **binary call** (built-but-parked) = `build_fraction > 0.65 AND engaged_fraction < 0.05`.

Thresholds are the Position-8 arrival fingerprint (van der Klein 2026), specified before any
cohort was inspected.

## 2. Unit of analysis

- **Pelka colorectal:** the tumour **biosample** (`batchID` = patient × region × processing).
  This is the paper's unit and gives n = 110 after QC. Aggregating to patients/samples (n ≈ 60)
  is the WRONG unit and understates the result.
- **Bassez breast, Sade-Feldman melanoma:** the patient, pre-treatment (baseline) sample.

## 3. QC

A unit is scored only if it has **≥ 20 CD8 cells** and a known label (MMR / response).

## 4. Cohort → compartment mappings (no re-clustering; use the authors' labels)

| Cohort | accession | build clusters | engaged clusters |
|---|---|---|---|
| Pelka 2021 | GSE178341 | cTNI10, cTNI11, cTNI12 | cTNI14, cTNI15, cTNI16 |
| Bassez 2021 | BIOKEY (EGAS00001004809; public web metadata) | CD8_EM, CD8_RM | CD8_EX, CD8_EX_Proliferating |
| Sade-Feldman 2018 | GSE120575 | markers: TCF7, IL7R, SELL, CCR7, GZMK | markers: CXCL13, PDCD1, TOX, HAVCR2, LAG3 |

Melanoma has no cell-type labels in the released file, so it is scored from marker genes
(z-scored per cell, then per-patient mean of build-minus-engaged). This is a weaker method,
stated plainly.

## 5. Tests

- **Pelka:** binary Garrison call per biosample → 2×2 vs MMR → Fisher exact. Expected: n = 110,
  p = 0.0028.
- **Bassez / Sade-Feldman:** continuous parked score → AUC vs response (NE / Non-responder = 1).
  Expected: Bassez AUC ≈ 0.81 (parked → non-responder); Sade-Feldman AUC ≈ 0.06 for non-responder,
  i.e. 0.94 for responder — the direction flips.

## 6. The infiltration control (Pelka)

The parked score is anti-correlated with CD8 infiltration (rho ≈ −0.7); in logistic regression it
predicts MMRp holding infiltration constant. The signature is not an inflammation proxy.

## 7. The direction rule (external)

Escobar et al., Cancer Cell 2023 (doi:10.1016/j.ccell.2023.08.001): tumour immunogenicity sets
whether a parked reserve marks non-response (cold tumours) or response (hot tumours). Applied as
an *externally-derived* prediction, not fit here.

## 8. Reproduce

`python garrison_scorer.py` reproduces §5 from the shipped JSONs in ~2 s (needs only `scipy`).
`python build_fractions.py` regenerates the JSONs from raw data (needs `pandas`; see data/README.md).
