"""
Garrison signature in the Bassez 2021 breast cohort (BIOKEY), as a continuous
score. This is the strongest test of the three: real anti-PD-1 response
(expander E vs non-expander NE), not a proxy, measured on PRE-treatment biopsies.

Claim: the more built-but-parked a patient's CD8 cells are at baseline (high
score), the more likely they are a NON-responder (NE).

Bassez's own labels ARE the signature's compartments:
  build   = CD8_EM + CD8_RM
  engaged = CD8_EX + CD8_EX_Proliferating

Run:  python src/run_bassez.py
"""
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

DATA = "data/bassez"
TCELLS = f"{DATA}/1870-BIOKEY_metaData_tcells_cohort1_web.csv"
FULL = f"{DATA}/1872-BIOKEY_metaData_cohort1_web.csv"

BUILD = {"CD8_EM", "CD8_RM"}
ENGAGED = {"CD8_EX", "CD8_EX_Proliferating"}
ALL_CD8 = BUILD | ENGAGED | {"CD8_N", "CD8_EMRA"}


def main():
    t = pd.read_csv(TCELLS)
    t = t[t.timepoint == "Pre"]                                   # baseline only
    full = pd.read_csv(FULL, usecols=["patient_id", "timepoint"])
    total_pre = full[full.timepoint == "Pre"].groupby("patient_id").size()

    rows = []
    for pid, g in t.groupby("patient_id"):
        exp = [e for e in g.expansion.dropna().unique() if e in ("E", "NE")]
        if len(exp) != 1:
            continue
        cd8 = g[g.cellSubType.isin(ALL_CD8)]
        if len(cd8) < 20:
            continue
        build = cd8.cellSubType.isin(BUILD).sum() / len(cd8)
        engaged = cd8.cellSubType.isin(ENGAGED).sum() / len(cd8)
        rows.append(dict(patient=pid, resp=exp[0], score=build - engaged,
                         infiltration=len(cd8) / total_pre.get(pid, len(g))))
    s = pd.DataFrame(rows)
    s["refractory"] = (s.resp == "NE").astype(int)               # 1 = NE = non-responder
    n_ne, n_e = (s.resp == "NE").sum(), (s.resp == "E").sum()
    print(f"patients (pre-treatment, scored): {len(s)}  ({n_ne} NE / {n_e} E)\n")

    auc = roc_auc_score(s.refractory, s.score)
    pm = mannwhitneyu(s.score[s.resp == "NE"], s.score[s.resp == "E"],
                      alternative="greater").pvalue
    print("PARKED SCORE vs anti-PD-1 response")
    print(f"  median score  NE(non-responder)={s.score[s.resp=='NE'].median():+.2f}   "
          f"E(responder)={s.score[s.resp=='E'].median():+.2f}")
    print(f"  separation AUC = {auc:.2f}   p={pm:.2g}")
    print(f"  -> the baseline score ranks a random NE vs E pair correctly {auc*100:.0f}% of the time\n")

    auc_inf = roc_auc_score(s.refractory, -s.infiltration)
    rho = spearmanr(s.score, s.infiltration).correlation
    try:
        m = sm.Logit(s.refractory, sm.add_constant(s[["score", "infiltration"]])).fit(disp=0)
        ps, pi = m.pvalues["score"], m.pvalues["infiltration"]
    except Exception:
        ps = pi = float("nan")
    print("CONTROL — is it just 'how many CD8 cells'?")
    print(f"  parked score alone .... {auc*100:.0f}%      cell-count alone .... {auc_inf*100:.0f}%")
    print(f"  overlap (correlation) {rho:+.2f};  holding count constant score p={ps:.3g}, count p={pi:.3g}")

    fig, ax = plt.subplots(figsize=(4.2, 4))
    for i, (grp, col) in enumerate([("E", "#2f6b34"), ("NE", "#b07a45")]):
        y = s.score[s.resp == grp]
        x = [i + 0.05 * ((j % 6) - 2.5) for j in range(len(y))]
        ax.scatter(x, y, c=col, s=40, alpha=.8, edgecolor="white", linewidth=.6)
        ax.plot([i - .22, i + .22], [y.median()] * 2, c=col, lw=2.4)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["E\n(responder)", "NE\n(non-responder)"])
    ax.set_ylabel("parked score  (built − engaged CD8)")
    ax.axhline(0, color="#ccc", lw=.8, zorder=0)
    ax.set_title(f"Bassez 2021 breast (anti-PD-1)\nseparation AUC = {auc:.2f}", fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig("results/bassez_score.png", dpi=150)
    s.to_csv("results/bassez_scores.csv", index=False)
    print("\nfigure -> results/bassez_score.png   scores -> results/bassez_scores.csv")


if __name__ == "__main__":
    main()
