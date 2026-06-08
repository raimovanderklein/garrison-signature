# Data provenance

Every file here is public single-cell metadata from a published cohort. Each carries
its accession and what it is. Large raw matrices are NOT stored in the repo (they are
not needed — the signature is fraction-based and reads cell labels / markers); their
location is noted so the analysis is fully traceable.

## pelka/ — Pelka et al., Cell 2021 (colorectal)
GEO **GSE178341** (open access).
- `clusters.csv.gz`  — per-cell cluster assignments (`cl295v11SubShort` = the CD8 subtypes
  the signature reads). Source: GSE178341 supplementary `*_cluster.csv.gz`.
- `meta.csv.gz`      — per-cell clinical metadata incl. `MMRStatus`, `SPECIMEN_TYPE`,
  `PatientTypeID`. Source: GSE178341 supplementary `*_metatables.csv.gz`.
- `Samples.csv`      — sample-level table (64 tumour + 36 normal = 100 samples, 62 patients).
- NOT stored: the 1.1 GB count matrix `GSE178341_*_submit.h5` (not needed).
- Used by `src/run_pelka.py`.

## bassez/ — Bassez et al., Nature Medicine 2021 (breast, BIOKEY)
EGA **EGAS00001004809** (raw data controlled-access). The cell metadata below are the
authors' public web supplementary (the "BIOKEY_metaData_*_web.csv" portal release).
- `1870-BIOKEY_metaData_tcells_cohort1_web.csv` — per-T-cell metadata; `cellSubType` carries
  CD8_EM / CD8_RM / CD8_EX / CD8_EX_Proliferating (the signature's exact compartments) +
  `expansion` (E / NE = anti-PD-1 responder / non-responder) + `timepoint` (Pre / On).
- `1872-BIOKEY_metaData_cohort1_web.csv` — full per-cell metadata (used for total-cell counts
  in the infiltration control).
- NOT stored: the raw count `.rds` matrices (controlled-access EGA; not needed).
- Used by `src/run_bassez.py`.

## sade/ — Sade-Feldman et al., Cell 2018 (melanoma)
GEO **GSE120575** (open access).
- `sade_feldman_2018_melanoma_pretx_expression.csv` — per-cell expression of the signature's
  marker genes (TCF7, IL7R, SELL, CCR7, GZMK / CXCL13, PDCD1, TOX, HAVCR2, LAG3, …). No
  cell-type labels in this file, so the melanoma score is marker-based (weaker; documented).
- `sade_patient_id.txt.gz` — per-cell patient + **response** (Responder / Non-responder) +
  therapy. Source: GSE120575 supplementary `*_patient_ID_single_cells.txt.gz`.
- NOT stored: the 120 MB full TPM matrix `GSE120575_*_TPM_GEO.txt.gz` (location noted; the
  curated marker file above is the input used).
- Used by `src/run_sadefeldman.py`.

## Licences / use
All three are published, openly-referenceable cohorts. Bassez raw counts require EGA
data-access approval; only the authors' public cell-metadata release is used here.
