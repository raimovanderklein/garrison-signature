# The Garrison Signature

**A pre-registered single-cell signature of "built-but-parked" CD8 T cells that predicts
checkpoint-immunotherapy response across three cancers — and whose *direction* is set by tumour
immunogenicity.** No fitted parameters. All public data. Reproduce every number with one command.

> Independent research, pre-publication. Built to be checked, not believed — the data and the
> code are here; run it and tear it apart.

## Quick start

```bash
git clone https://github.com/raimovanderklein/garrison-signature
cd garrison-signature
pip install scipy                  # the only dependency for the scorer
python garrison_scorer.py
```

~2 seconds, no data download. It reproduces the three-cohort result below from the shipped
per-sample cell-fraction JSONs.

## What it is

The Garrison is a CD8 T-cell state: **built but never deployed.** Tumour-specific CD8 cells finish
development (effector / resident-memory, with IL7R reserve and TCF7 stem markers retained) but
never engage the tumour (the CXCL13⁺ exhausted compartment is absent). They sit at the egress
barrier — Position 8 of the cancer-immunity cycle.

The signature scores how built-but-parked a tumour's CD8 compartment is:

```
parked score = build_fraction − engaged_fraction
```

- **build** = effector/resident-memory + reserve CD8 (IL7R⁺, TCF7⁺)
- **engaged** = exhausted / CXCL13⁺ CD8

A strict binary call (*built but parked*) is `build > 0.65 AND engaged < 0.05`. Thresholds are
frozen from the Position-8 fingerprint, specified before any data was inspected
(`garrison_scorer.py`). No parameters are fit to outcome.

## Validated results

Reproduced by `python garrison_scorer.py` from the shipped JSONs:

| Cohort | Cancer | Response axis | n | Result |
|---|---|---|---|---|
| Pelka 2021 | colorectal | MMR status* | **110** biosamples | Garrison⁺ enriched in checkpoint-refractory MMRp, **Fisher p = 0.0028** |
| Bassez 2021 | breast | anti-PD-1 (real) | 29 patients | parked → non-responder, **AUC 0.81** |
| Sade-Feldman 2018 | melanoma | checkpoint (real) | 19 patients | parked → **responder** (direction flips), **AUC 0.94** |

\*MMR-deficient = checkpoint-responsive, MMR-proficient = refractory (Le *et al.* NEJM 2015;
KEYNOTE-177, NEJM 2020).

**Not just "hot tumour."** In colorectal the score is *anti*-correlated with CD8 infiltration
(rho ≈ −0.7) and still predicts refractory status holding infiltration constant — it is the
opposite of an inflammation marker.

## The inversion — and why it happens

The direction **flips in melanoma**: there a parked reserve marks *responders*, opposite to
colorectal and breast. This is not noise. It follows an externally-derived rule — **tumour
immunogenicity dictates reliance on the stem reserve** (Escobar *et al.*, *Cancer Cell* 2023,
[doi:10.1016/j.ccell.2023.08.001](https://doi.org/10.1016/j.ccell.2023.08.001)): in cold tumours
the reserve is *essential* (parked = stuck = non-responder); in hot tumours it is *dispensable*
and its presence marks responders. High-TMB melanoma flips; low-TMB colorectal and breast do not.
The flip is observed at baseline (pre-treatment), so it is set by immunogenicity, not treatment
timing.

## Dataset-locked mappings

The compartments are mapped to each cohort's own published cell labels — no re-clustering:

| Cohort | build | engaged |
|---|---|---|
| Pelka (GSE178341) | `cTNI10/12 (CD8+ IL7R+)`, `cTNI11 (CD8+ GZMK+)` | `cTNI14/15/16 (CD8+ CXCL13+ …)` |
| Bassez (BIOKEY) | `CD8_EM`, `CD8_RM` | `CD8_EX`, `CD8_EX_Proliferating` |
| Sade-Feldman (GSE120575) | markers TCF7/IL7R/SELL/CCR7/GZMK | markers CXCL13/PDCD1/TOX/HAVCR2/LAG3 |

## Repository structure

```
garrison_scorer.py                  # frozen signature + the three reproductions (read JSONs)
build_fractions.py                  # regenerate the JSONs from raw public data (run once)
pelka_biosample_fractions.json      # colorectal, per tumour biosample + MMR (n=127 → 110 scored)
bassez_cell_fractions.json          # breast, per patient + anti-PD-1 response (n=29)
sade_feldman_marker_scores.json     # melanoma, per patient + response (n=19)
EVIDENCE.md                         # full referenced dossier (every claim sourced)
GARRISON_REPRODUCIBILITY_SPEC.md    # protocol
results/                            # figures + per-sample score tables
src/                                # full from-raw-data scripts (per cohort)
data/README.md                      # raw-data accessions (raw files not shipped)
```

## Reproduce from raw public data

The shipped JSONs are derived; to rebuild them from source, fetch the public single-cell data
(accessions in `data/README.md`) and run `python build_fractions.py`. Colorectal (GSE178341) and
melanoma (GSE120575) are open; breast (BIOKEY) uses the authors' public cell-metadata release.

## Citation

van der Klein, R. (2026). *Completing the Chen-Mellman Cancer-Immunity Cycle.* Zenodo.
[doi:10.5281/zenodo.19958113](https://doi.org/10.5281/zenodo.19958113) — and *The Garrison
Signature*, [doi:10.5281/zenodo.20479101](https://doi.org/10.5281/zenodo.20479101).

```bibtex
@misc{vanderklein2026garrison,
  author = {van der Klein, Raimo},
  title  = {The Garrison Signature: a built-and-parked CD8 state behind checkpoint failure},
  year   = {2026}, publisher = {Zenodo}, doi = {10.5281/zenodo.20479101}
}
```

## References

Cohorts: Pelka *et al.* Cell 2021; Bassez *et al.* Nat Med 2021; Sade-Feldman *et al.* Cell 2018.
Direction rule: Escobar *et al.* Cancer Cell 2023. Reserve / licensing biology: Connolly *et al.*
Sci Immunol 2021; Schenkel *et al.* Immunity 2021; Im *et al.* Nature 2016; Miller *et al.* Nat
Immunol 2019. Full reference list with DOIs in `EVIDENCE.md`.

## Status

Pre-publication. One open thread: the colorectal odds-ratio point estimate needs estimator
reconciliation (the reproduced 2×2 has a structural zero); the significance and n reproduce
exactly. See `EVIDENCE.md` §3a.

## License

MIT — see `LICENSE`.

## Author

Raimo van der Klein, 2026.
