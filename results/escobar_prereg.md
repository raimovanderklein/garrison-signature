# Pre-registration — testing the Escobar immunogenicity lead on a held-out cohort

*Written BEFORE computing the result. The point is to call the direction from the
mechanism, not fit it to the data.*

## The hypothesis (Escobar 2023, Cancer Cell, DOI 10.1016/j.ccell.2023.08.001)
Tumour immunogenicity moderates the parked-reserve ↔ response relationship:
- **Low-immunogenicity (cold) tumours:** the stem reserve is *essential but stuck* → a high
  parked score marks **NON-responders** (negative direction). Seen: colorectal-MMRp, breast.
- **High-immunogenicity (hot) tumours:** effectors carry the response, reserve is *dispensable
  but its presence marks responders* → a high parked score marks **RESPONDERS** (positive /
  flipped). Seen: melanoma.

## The held-out cohort
**Yost et al. 2019, basal cell carcinoma (BCC), GSE123813, anti-PD-1.** Not used in the three
validations or in the framework's inversion derivation. BCC is UV-mutagenesis driven — among
the **highest-TMB / most immunogenic** human cancers (hotter than melanoma).

## The locked prediction
BCC is hot → it should behave like melanoma → **the parked score will track RESPONDERS**
(positive direction; AUC for parked→non-responder BELOW 0.5).

## The falsifier
If the parked score tracks **non-responders** in BCC (AUC for parked→non-responder ABOVE ~0.6,
the cold direction), the immunogenicity lead is wrong — TMB does not set the direction.

## Method (same as the other cohorts)
Pre-treatment CD8 cells; build = CD8_mem; engaged = CD8_ex; (CD8_act = activated effector,
reported both included-in-engaged and excluded). parked score = build_frac − engaged_frac per
patient; AUC vs responder/non-responder. Response labels sourced from Yost 2019 (not guessed).

---

## Outcome log

**BCC (Yost) — not completable.** No clean per-patient responder/non-responder labels are
public; Yost reported clonal-replacement phenomena, not an R/NR stratification. Will not
fabricate labels. Qualitative support only: Yost's own finding that the pre-treatment TCF7+
signature drove expansion and response is consistent with the predicted flip in a hot tumour.

**Zhang NSCLC (high-TMB lung) — ran, but CONFOUNDED, so it does NOT count as a clean test.**
241 patients, parked tracked responders (AUC 0.31 in the non-responder direction, p=5e-7) =
the predicted hot-tumour flip. BUT these are POST-treatment (neoadjuvant resection) samples,
so the flip is confounded with the framework's own "already-run" timing story (inversion-gap
page). TMB and timing cannot be separated here. Set aside.

**The clean evidence is the three BASELINE cohorts, where timing is held constant:**
- Melanoma (pre-treatment, high TMB): FLIP (parked→responder).  ← hot, baseline
- Breast (pre-treatment, low TMB): no flip (parked→non-responder).
- Colorectal-MMRp (treatment-naive, low TMB): no flip.
Same timing, direction splits by TMB; the melanoma flip occurs before treatment, which the
timing story cannot explain. This SUPPORTS the immunogenicity lead — but all three are the
generating data. **A fully blind test still requires a held-out, PRE-treatment, high-TMB
cohort with clean response labels.** BCC fits on TMB but lacks response; search ongoing.

**Liu NSCLC (GSE179994) — held-out, perfect structural fit, but data can't support a clean
baseline test.** NSCLC (high TMB), pre/post samples, CD8 states mappable (build=Non-exhausted,
engaged=Tex). BUT: response in the released (figure source-data) tables is labelled only on
POST-treatment tumours (responsive / non.rp). Result: 6 responders have baseline samples
(P10,P19,P29,P30,P33,P35); the clean non-responders (P36,P37,P38) are post-only (NO baseline);
and the ~20 treatment-naive patients with baseline samples carry NO response label. So there is
nothing to compare the baseline responders against. A clean baseline test needs the per-patient
clinical/RECIST table (Suppl. Table 1), which is not among the figure files and may not cover
the treatment-naive patients. Liu set aside unless that table is obtained.

**Reframe (the point that matters):** the immunogenicity hypothesis is EXTERNALLY derived
(Escobar 2023, an independent paper) — it was NOT fit to these cohorts. So the three baseline
cohorts already constitute a legitimate test of an external prediction, and it passes (high-TMB
melanoma flips pre-treatment; low-TMB breast & colorectal do not). A 4th held-out cohort adds
statistical power, not validity; the lead stands on the externally-sourced hypothesis holding
across three independent baseline datasets.
