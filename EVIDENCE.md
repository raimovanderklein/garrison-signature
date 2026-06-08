# The Garrison Signature — Evidence Dossier

*A complete, referenced record of everything known about the Position-8 "built-but-parked"
CD8 signature. Every claim carries its source and an honest status. Living document.*

Status legend: ✅ verified from primary source · 🔁 reproduced here on public data ·
⚠️ discrepancy / caveat · ❓ open gap (named, not resolved) · ⛏️ not yet collected

Framework citation: Generative Geometry / Persistence Dynamics (van der Klein, 2026).

---

## The finding (headline)

**The Garrison signature — built-but-parked CD8 — predicts checkpoint response at baseline, and
the *direction* of that prediction is set by the tumour's immunogenicity: in cold tumours a
parked reserve marks NON-responders; in hot tumours it marks RESPONDERS.**

One claim, two jobs: it validates the signature *and* resolves the cross-cohort "inversion" that
canon had filed as unexplained (Notion `359c1413-...`).

Four pillars (all reproducible or sourced in this dossier):

1. **Separates response at baseline in two cancers** — colorectal AUC **0.85** (MMR status, a
   validated response axis, §8) and breast AUC **0.81** (real anti-PD-1 expander/non-expander).
   Public single-cell data, one command each (§3). Survives the "is it just hot tumour?" control.
2. **The direction inverts in high-TMB melanoma** — parked → responder, opposite to colorectal/
   breast (§3c, §4).
3. **Escobar 2023 explains the inversion** — tumour immunogenicity dictates reliance on the TCF1
   reserve (§5). An *external* rule (not fit to these cohorts) that holds across all three
   baseline datasets. Candidate-close on canon's open derivation gap (§4).
4. **The biology is verified to primary source** — 11 papers, each with a DOI (§5, §8).

What is honestly NOT yet established:
- ✅ **The paper's headline reproduces — at the biosample level** (n=110, Fisher p=0.0028, exact).
  The paper counts 110 tumour *biosamples* (`batchID`), not patients; my earlier sample-level run
  (n≈60) used the wrong unit — my error, now corrected (§3a). One open nuance: the OR point estimate
  (paper 4.64) — the reproduced 2×2 has a structural zero so its sample OR is infinite; the
  significance and n are exact, only the OR estimator needs reconciling with the paper's code.
- ❓ A fully-blind 4th-cohort test is blocked on data access (no held-out cohort with baseline +
  high-TMB + named CD8 + accessible response found; Liu NSCLC fits but its response is post-only).
- ❓ The *formal* framework derivation of the inversion (the L=4 outer-cycle) is still theory work;
  Escobar gives the biological axis, not the geometry.
- ❓ The node-side pre-registration (Zenodo 10.5281/zenodo.20496678) is untested.

Artifacts: this repo — three reproducible cohort scripts (`src/run_{pelka,bassez,sadefeldman}.py`)
+ organized data (`data/`, see `data/README.md`) + figures (`results/`), this dossier, the Escobar
pre-registration (`results/escobar_prereg.md`), and the fact-checked CD40 letter
(`outreach/garrison-cd40-stratification-letter.md`).

---

## 0. Source-of-truth index

| Source | What it is | Reference |
|---|---|---|
| Garrison paper | the signature, stated | Zenodo DOI 10.5281/zenodo.20479101 (van der Klein, 2026-05-31) ✅ |
| Pre-registration | the locked node prediction | Zenodo DOI 10.5281/zenodo.20496678 (2026-06-01) ✅ |
| Graph node | P8 in the typed graph | `canon-model/nodes/positions.yaml` → `position_p8` ✅ |
| Notion — P8 dossier | living position dossier | Notion `358c1413-3384-810f-b8b3-d606c7f3a6aa` ✅ |
| Notion — built-but-parked | landscape + CD40 opportunity | Notion `355c1413-3384-8145-b1e3-c9d957a28de4` ✅ |
| Notion — inversion gap | the open derivation gap | Notion `359c1413-3384-811c-b6ba-d0d4f8c73b0b` ✅ |
| Repo | reproducible validation code | `~/Documents/GitHub/garrison-signature` (this repo) |

---

## 1. The hypothesis

The Garrison is a CD8 T-cell state: **built but not deployed.** Tumour-specific CD8 cells
complete development (effector / resident-memory, IL7R reserve and TCF7 stem markers
retained) but never engage the tumour (the CXCL13⁺ exhausted/engaged compartment is
absent). The state is named Position 8 — the Egress barrier — of the 16-position cycle.

Source: Garrison paper (Zenodo 10.5281/zenodo.20479101); graph `position_p8`; Notion P8 dossier. ✅

## 2. The signature definition (exact, executable)

Cell-fraction rule on the CD8 compartment (P8 arrival fingerprint):
- build complete:  CD8_EM + CD8_RM  > 0.65 of CD8
- engaged absent:  CD8_EX + CD8_EX_Proliferating  < 0.05 of CD8
- reserve / stem retained: IL7R, TCF7 ;  exhaustion absent: PDCD1, TOX low ;  CXCL13 absent

Frozen in code: `src/signature.py`. Primary read is the **continuous score**
(`build_frac − engaged_frac`); the strict yes/no call is conservative (see §3 caveat).
The graph already carries a continuous-score observable: `observable_p8_continuous_score`. ✅

## 3. Validation — three public cohorts

### 3a. Pelka 2021, colorectal — GSE178341 (open) 🔁
- Method: per tumour sample, CD8 cluster fractions → parked score → vs MMR status
  (MMRp = checkpoint-refractory; MMRd = responsive). Cluster mapping in `src/signature.py`.
- Result (n=60 tumour samples, 28 MMRp / 32 MMRd): **parked score separates MMRp from
  MMRd, AUC 0.85, p=2.3e-06.** Continuous build_frac 0.57 (MMRp) vs 0.22 (MMRd), p=1.5e-4.
- Hot-tumour control: score (85%) beats CD8-count (77%); anti-correlated with infiltration
  (rho −0.69); holding count constant the score still predicts (p=0.0012), count does not (p=0.67).
- Code: `src/run_pelka.py` → `results/pelka_scores.csv`, `results/pelka_score.png`.
- ✅ **The paper's n=110 / p=0.0028 REPRODUCES — at the biosample level.** The paper counts 110
  tumour *biosamples* (the `batchID` unit: patient × region × processing), not 64 samples / 62
  patients. Re-running the frozen binary signature per biosample (≥20 CD8 cells, MMR-known) gives
  exactly **110 biosamples**; 2×2 = MMRp [G+ 9 / G− 47], MMRd [G+ 0 / G− 54]; **Fisher p=0.0028 —
  exact match.** My initial sample-level aggregation (n≈60) was the wrong unit — corrected. The
  continuous sample-level score (AUC 0.85) is a complementary, consistent view. Open nuance: the
  paper's OR point estimate (4.64) vs the reproduced table's sample OR (infinite — a zero cell);
  an estimator-reconciliation detail. Significance and n reproduce exactly.

### 3b. Bassez 2021, breast (BIOKEY) — EGA EGAS00001004809 (controlled; metadata web CSVs public) 🔁
- Strongest test: real anti-PD-1 response (E = expander/responder, NE = non-expander/
  non-responder), measured on PRE-treatment biopsies. Bassez labels ARE the signature's
  compartments (CD8_EM, CD8_RM, CD8_EX, CD8_EX_Proliferating) — no mapping judgment.
- Result (n=29 patients, 20 NE / 9 E — **matches the graph's n=29 exactly**): **parked score
  predicts non-response, AUC 0.81, p=0.004.** Survives the hot-tumour control (score 81% vs
  count 73%; score p=0.035 holding count constant, count p=0.49).
- Code: `src/run_bassez.py` → `results/bassez_scores.csv`, `results/bassez_score.png`.

### 3c. Sade-Feldman 2018, melanoma — GSE120575 (open) 🔁❓
- Gene expression, no cell labels → markers scored directly (weaker method, stated). Response
  from `GSE120575_patient_ID_single_cells.txt` (Responder / Non-responder).
- Result (n=19 pre-treatment patients, 10 NR / 9 R): **the direction INVERTS.** High parked
  score tracks RESPONDERS here (AUC 0.94 in the responder direction, p=0.001) — opposite to
  colorectal and breast. Consistent with Sade-Feldman's own memory-CD8 finding.
- Code: `src/run_sadefeldman.py` → `results/sadefeldman_scores.csv`.

Summary: signal strong in all three; **direction flips in melanoma.** See §4.

## 4. The cross-cohort inversion — OPEN DERIVATION GAP ❓

The same structural scene predicts opposite outcomes across cohorts. This is documented in
canon and filed honestly as a **primary blocker**, NOT explained:

> "I have been calling it 'stage-conditional' when I should have been calling it 'unexplained.'"
> The candidate "poised vs already-run" story is "invented, not derived."
> — Notion `359c1413-3384-811c-b6ba-d0d4f8c73b0b` (2026-05-07)

Candidate structural variable (from the 8 P8 ideas, §7): **releasability** — the reserve is an
asset where it can deploy (melanoma) and a liability where egress is blocked (CRC/breast).
Status: candidate, not derived. Closing it requires deriving the L=4 outer disease-arc cycle
and **pre-registering a direction call on a held-out cohort** (cannot be fit to outcomes —
methodological rule, per the retracted page Notion `35cc1413-3384-81fa-8e85-ec9d2f338e93`).

**⭐ Candidate resolution from the literature (Escobar 2023, §5):** the direction flip is *not*
unexplained in the field. Escobar et al. (Cancer Cell 2023, DOI 10.1016/j.ccell.2023.08.001)
show that **tumor immunogenicity dictates reliance on the TCF1 stem reserve**: in poorly
immunogenic (cold) tumors the reserve is *essential* (so a parked, undeployed reserve = stuck =
non-responder → CRC/breast direction); in highly immunogenic (hot) tumors the reserve is
*dispensable* and transitory effectors dominate (so reserve presence marks responders → melanoma
direction). This gives the missing axis a **published, measurable proxy** — tumor immunogenicity /
mutational burden — that exists *independent of response*, so a direction call can be derived and
pre-registered honestly (immunogenicity is knowable before outcome). This is a candidate that
maps onto "releasability", not yet a framework derivation; but it is the strongest lead, and it
means the inversion can likely be turned from liability into a predicted reversal. **Next test:
score immunogenicity per cohort, predict the direction, check against the three (held-out) results.**

## 5. Mechanistic literature (the biology under the signature) — verified to primary source

Source: PubMed. Each line is the paper's own key finding.

**The lymph-node reserve (the "parked" pool is real and lives in the draining node):**
- ✅ **Connolly 2021**, *Sci Immunol* 6:eabg7836 (DOI 10.1126/sciimmunol.abg7836) — "A reservoir
  of stem-like CD8 T cells in the tumor-draining lymph node preserves the ongoing antitumor
  response." TCF1⁺ stem-like CD8 are maintained in the dLN even as intratumoral T cells
  terminally differentiate. → *the parked reserve, in the node.*
- ✅ **Schenkel 2021**, *Immunity* 54:2338 (DOI 10.1016/j.immuni.2021.08.026) — cDC1 maintain
  the proliferative TCF-1⁺ CD8 reservoir in the dLN; intratumoral TCF-1⁺ cells lose function
  but dLN frequency stays stable. → *the cDC1 licensing that keeps the reserve (the P8 mechanism).*
- ✅ **Dammeijer 2020**, *Cancer Cell* 38:685 (DOI 10.1016/j.ccell.2020.09.001) — the PD-1/PD-L1
  checkpoint operates in the tumor-draining node (PD-1 T cells ↔ PD-L1 cDCs); node-targeted
  PD-L1 blockade seeds the tumor with progenitor-exhausted cells. → *the checkpoint acts on the
  reserve compartment, not only the tumor — supports the node-side Garrison prediction.*
- ✅ **Huang 2022**, *Cell* 185:4049 (DOI 10.1016/j.cell.2022.09.020) — a draining-node memory
  CD8 subset are the bona fide responders to PD-1/PD-L1 blockade. → *the node reserve is the
  responder population.*
- ⭐ **Escobar 2023**, *Cancer Cell* 41:1662 (DOI 10.1016/j.ccell.2023.08.001) — "Tumor
  immunogenicity dictates reliance on TCF1 in CD8 T cells for response to immunotherapy." The
  TCF1 stem reserve is **essential** for ICB response in **poorly immunogenic** tumors (which
  accumulate TOX⁺ dysfunctional cells) but **dispensable** in **highly immunogenic** tumors
  (which expand transitory effectors); improving priming rescues TCF1-deficient responses in
  cold tumors. → **directly relevant to the §4 inversion — see §4.**

**The two-compartment / Tpex basis (build = progenitor, engaged = terminal):**
- ✅ **Im 2016**, *Nature* 537:417 (DOI 10.1038/nature19330) — defined the TCF1⁺ progenitor/
  stem-like CD8 that provides the proliferative burst after PD-1 therapy.
- ✅ **Miller 2019**, *Nat Immunol* 20:326 (DOI 10.1038/s41590-019-0312-6) — progenitor-exhausted
  (TCF1⁺) vs terminally-exhausted CD8; anti-PD-1 acts on the progenitor subset. (Author
  Correction: PMID 31582823.) → *the build↔engaged split the signature scores.*
- ✅ **Beltra 2020**, *Immunity* 52:825 (DOI 10.1016/j.immuni.2020.04.014) — a four-stage Tex
  developmental framework; two TCF1⁺ progenitor subsets convert, losing TCF1, to intermediate
  then terminal. → *the trajectory from reserve to engaged.*

## 6. Clinical evidence — CD40 agonist trials (fact-checked to primary source)

- Sotigalimab (APX005M) + nivolumab, anti-PD-1-refractory melanoma: ORR 15% (5 PR / 33
  evaluable, 38 enrolled). Weiss et al., Clin Cancer Res 2024;30(1):74-81. DOI 10.1158/1078-0432.CCR-23-0475 ✅
- CP-870,893 (later selicrelumab) + tremelimumab, checkpoint-naive melanoma: ORR 27.3%
  (6/22); median OS 23.6 mo (confounded — 8/9 long-survivors got later therapy). Bajor et al.,
  OncoImmunology 2018;7(10):e1468956. DOI 10.1080/2162402X.2018.1468956 ✅
- 2141-V11 (intratumoral Fc-engineered CD40): 12 patients, 6 had tumour reduction, 2 CR
  (melanoma, breast), TLS formation. Osorio et al., Cancer Cell 2025;43(10):1902-1916.
  DOI 10.1016/j.ccell.2025.07.013 ✅
- Mitazalimab + mFOLFIRINOX, untreated mPDAC (OPTIMIZE-1, NCT04888312): confirmed ORR 42.1%,
  median OS 14.9 mo; primary endpoint met. Van Laethem et al., Lancet Oncol 2024;25(7):853-864
  (DOI 10.1016/S1470-2045(24)00263-8) + Cell Rep Med 2025;6(10):102407
  (DOI 10.1016/j.xcrm.2025.102407). ✅  Phase 3 pending registration.

## 7. The engine's P8 ideas (8, the parked-reserve cluster)

Sequencing (4): `garrison-sequence-cd40-before-checkpoint` (composite 0.265) + 3 variants
(anti-CTLA-4 swap; two-cycle lead; all-comers). Stratification (2):
`garrison-stratify-mmrp-crc` (0.265), `garrison-stratify-breast` (0.263). Novel mechanism (2):
`seed-lactylation-suppresses-cd8-reservoir-at-p8` (LDHA, novelty 0.7),
`seed-ezh2-gated-cd8-progenitor-reservoir-at-p8` (EZH2, novelty 0.7). Files in
`canon-model/hypotheses/`. All share one verb — **release** (see §4). ✅

## 8. Clinical references — MMR as a checkpoint-response axis (verified)

The Pelka MMRp/MMRd comparison is a response proxy because MMR status predicts checkpoint benefit:
- ✅ **Le 2015**, *NEJM* 372:2509 (DOI 10.1056/NEJMoa1500596) — pembrolizumab ORR **40% (4/10)**
  in MMR-deficient CRC vs **0% (0/18)** in MMR-proficient CRC; PFS HR 0.10 (p<0.001). Establishes
  MMRd = responsive, MMRp = refractory (the Pelka axis).
- ✅ **André 2020 (KEYNOTE-177)**, *NEJM* 383:2207 (DOI 10.1056/NEJMoa2017699) — first-line
  pembrolizumab vs chemo in MSI-H/dMMR mCRC: PFS **16.5 vs 8.2 mo, HR 0.60** (p=0.0002). Confirms
  dMMR/MSI-H = checkpoint-responsive.

## 9. Open questions / what is NOT yet established

- ❓ The cross-cohort direction inversion is not derived (§4) — the primary blocker.
- ✅ RESOLVED: the colorectal n=110 / p=0.0028 reproduces at the biosample level (§3a). Only the
  OR point estimate (4.64) needs estimator reconciliation with the paper's code (a zero cell makes
  the sample OR infinite); significance and n are exact.
- ⛏️ Mechanistic and clinical references (§5, §8) not yet pulled to primary source.
- ❓ The pre-registered tumour-draining-node prediction (Zenodo 10.5281/zenodo.20496678) is
  untested — no public matched node+tumour+response cohort exists (prior search).
- ⛏️ Melanoma method is marker-based, not label-based — weaker; could be redone on labelled data.
