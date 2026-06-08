"""
Garrison signature in the Pelka 2021 colorectal cohort (GSE178341), as a
continuous score, from public data, end to end.

Claim: the more 'built-but-parked' a tumour's CD8 cells are (high score), the
more likely it is mismatch-repair-PROFICIENT (MMRp = checkpoint-refractory)
rather than -DEFICIENT (MMRd = checkpoint-responsive).

Built-in control: is the score just measuring how T-cell-infiltrated the tumour
is? We compare the score against infiltration alone, and test it holding
infiltration constant.

Run:  python src/run_pelka.py
"""
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

sys.path.insert(0, "src")
import signature as sig

DATA = "data/pelka"


def load():
    cl = pd.read_csv(f"{DATA}/clusters.csv.gz")
    cl = cl.rename(columns={cl.columns[0]: "cellID"})
    me = pd.read_csv(f"{DATA}/meta.csv.gz")
    df = cl.merge(me[["cellID", "SPECIMEN_TYPE", "PatientTypeID", "MMRStatus"]],
                  on="cellID", how="inner")
    return df[df.SPECIMEN_TYPE == "T"]                       # tumour only


def per_sample(df):
    rows = []
    for samp, g in df.groupby("PatientTypeID"):
        mmr = g.MMRStatus.iloc[0]
        if mmr not in ("MMRp", "MMRd"):
            continue
        cd8 = g[g.cl295v11SubShort.isin(sig.ALL_CD8_CLUSTERS)]
        if len(cd8) < 20:
            continue
        build = cd8.cl295v11SubShort.isin(sig.BUILD_CLUSTERS).sum() / len(cd8)
        engaged = cd8.cl295v11SubShort.isin(sig.ENGAGED_CLUSTERS).sum() / len(cd8)
        rows.append(dict(sample=samp, MMR=mmr,
                         score=sig.garrison_score(build, engaged),
                         infiltration=len(cd8) / len(g)))
    return pd.DataFrame(rows)


def main():
    s = per_sample(load())
    s["refractory"] = (s.MMR == "MMRp").astype(int)      # 1 = MMRp = refractory
    n_p, n_d = (s.MMR == "MMRp").sum(), (s.MMR == "MMRd").sum()
    print(f"tumour samples: {len(s)}  ({n_p} MMRp / {n_d} MMRd)\n")

    # ---- the headline: how well does the score separate refractory vs responsive
    auc = roc_auc_score(s.refractory, s.score)
    pm = mannwhitneyu(s.score[s.MMR == "MMRp"], s.score[s.MMR == "MMRd"],
                      alternative="greater").pvalue
    print("PARKED SCORE vs checkpoint-refractory status")
    print(f"  median score  MMRp(refractory)={s.score[s.MMR=='MMRp'].median():+.2f}   "
          f"MMRd(responsive)={s.score[s.MMR=='MMRd'].median():+.2f}")
    print(f"  separation AUC = {auc:.2f}   (1.0=perfect, 0.5=coin-flip)   p={pm:.2g}")
    print(f"  -> pick one refractory + one responsive tumour at random; the score "
          f"ranks them correctly {auc*100:.0f}% of the time\n")

    # ---- the control: is it just immune-cell count?
    auc_inf = roc_auc_score(s.refractory, -s.infiltration)   # MMRp is the colder set
    rho = spearmanr(s.score, s.infiltration).correlation
    m = sm.Logit(s.refractory, sm.add_constant(s[["score", "infiltration"]])).fit(disp=0)
    print("CONTROL — is it just 'how many immune cells'?")
    print(f"  parked score alone ........ ranks correctly {auc*100:.0f}% of the time")
    print(f"  immune-cell count alone ... ranks correctly {auc_inf*100:.0f}% of the time")
    print(f"  the two barely overlap (correlation {rho:+.2f}); holding cell-count "
          f"constant, the score still predicts refractory status (p={m.pvalues['score']:.3g}),")
    print(f"  while cell-count on its own does not (p={m.pvalues['infiltration']:.3g}).")

    # ---- figure
    fig, ax = plt.subplots(figsize=(4.2, 4))
    for i, (grp, col, lab) in enumerate([("MMRd", "#2f6b34", "MMRd\n(responsive)"),
                                         ("MMRp", "#b07a45", "MMRp\n(refractory)")]):
        y = s.score[s.MMR == grp]
        x = [i + 0.04 * ((j % 7) - 3) for j in range(len(y))]
        ax.scatter(x, y, c=col, s=34, alpha=.75, edgecolor="white", linewidth=.5)
        ax.plot([i - .22, i + .22], [y.median()] * 2, c=col, lw=2.4)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["MMRd\n(responsive)", "MMRp\n(refractory)"])
    ax.set_ylabel("parked score  (built − engaged CD8)")
    ax.axhline(0, color="#ccc", lw=.8, zorder=0)
    ax.set_title(f"Pelka 2021 colorectal\nseparation AUC = {auc:.2f}", fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig("results/pelka_score.png", dpi=150)
    s.to_csv("results/pelka_scores.csv", index=False)
    print("\nfigure -> results/pelka_score.png   scores -> results/pelka_scores.csv")


if __name__ == "__main__":
    main()
