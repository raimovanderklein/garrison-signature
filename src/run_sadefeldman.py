"""
Garrison signature in the Sade-Feldman 2018 melanoma cohort (GSE120575).

This cohort is stored as gene expression with no cell-type labels, so the
build / engaged compartments are scored directly from marker genes (a different,
weaker method than the labelled cohorts — stated plainly).

  build markers   = TCF7, IL7R, SELL, CCR7, GZMK   (memory / stem / EM, 'built')
  engaged markers = CXCL13, PDCD1, TOX, HAVCR2, LAG3 (exhausted / engaged)
  parked score (per cell) = mean(z build) - mean(z engaged); per patient = mean.

Direction is NOT assumed. We report which way it points: does a high parked
score track NON-responders (as in colorectal/breast) or responders (Sade-Feldman's
own memory-CD8 finding)?

Run:  python src/run_sadefeldman.py
"""
import gzip
import pandas as pd
from scipy.stats import mannwhitneyu, zscore
from sklearn.metrics import roc_auc_score

EXPR = "data/sade/sade_feldman_2018_melanoma_pretx_expression.csv"
PID = "data/sade/sade_patient_id.txt.gz"

BUILD = ["TCF7", "IL7R", "SELL", "CCR7", "GZMK"]
ENGAGED = ["CXCL13", "PDCD1", "TOX", "HAVCR2", "LAG3"]


def load_response():
    rows = []
    with gzip.open(PID, "rt", encoding="latin-1") as f:
        started = False
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p and p[0].strip() == "Sample name":
                started = True
                continue
            if started and len(p) > 6 and p[1].strip():
                rows.append((p[1].strip(), p[4].strip(), p[5].strip(), p[6].strip()))
    return pd.DataFrame(rows, columns=["cell_id", "patient", "response", "therapy"])


def main():
    e = pd.read_csv(EXPR)
    r = load_response()
    df = e.merge(r, on="cell_id", how="inner")
    df = df[df.patient.str.startswith("Pre_")]                  # baseline biopsies
    df = df[df.response.isin(["Responder", "Non-responder"])]
    # z-score each marker across the cells in play, then per-cell parked score
    for g in BUILD + ENGAGED:
        df[g + "_z"] = zscore(df[g].astype(float), nan_policy="omit")
    df["parked"] = df[[g + "_z" for g in BUILD]].mean(axis=1) - df[[g + "_z" for g in ENGAGED]].mean(axis=1)

    pp = df.groupby("patient").agg(resp=("response", "first"),
                                   parked=("parked", "mean"),
                                   n=("parked", "size")).reset_index()
    pp = pp[pp.n >= 20]
    nR = (pp.resp == "Responder").sum(); nN = (pp.resp == "Non-responder").sum()
    print(f"pre-treatment patients scored: {len(pp)}  ({nN} non-responder / {nR} responder)\n")

    # direction-agnostic: AUC for parked-score predicting NON-response
    pp["nonresp"] = (pp.resp == "Non-responder").astype(int)
    auc = roc_auc_score(pp.nonresp, pp.parked)
    mN = pp.parked[pp.resp == "Non-responder"].median()
    mR = pp.parked[pp.resp == "Responder"].median()
    p = mannwhitneyu(pp.parked[pp.resp == "Non-responder"],
                     pp.parked[pp.resp == "Responder"]).pvalue
    print("PARKED SCORE vs checkpoint response (melanoma)")
    print(f"  median parked  Non-responder={mN:+.2f}   Responder={mR:+.2f}")
    print(f"  AUC (high parked -> NON-responder) = {auc:.2f}   p={p:.2g}")
    if auc >= 0.5:
        print(f"  DIRECTION: same as colorectal/breast — built-but-parked tracks NON-responders.")
    else:
        print(f"  DIRECTION: FLIPPED — built-but-parked tracks RESPONDERS here "
              f"(consistent with Sade-Feldman's memory-CD8 finding). Same axis, opposite sign: AUC for "
              f"parked->responder = {1-auc:.2f}")
    pp.to_csv("results/sadefeldman_scores.csv", index=False)
    print("\nscores -> results/sadefeldman_scores.csv")


if __name__ == "__main__":
    main()
