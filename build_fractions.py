"""
build_fractions.py — derive the shipped per-unit cell-fraction JSONs from the raw
public cohorts. Run once; the JSONs it emits are what the repo ships and what
garrison_scorer.py reads. The raw single-cell data are NOT shipped (large /
controlled-access); these aggregate per-sample fractions are non-identifiable.

  pelka_biosample_fractions.json     colorectal, per tumour biosample (batchID), + MMR
  bassez_cell_fractions.json         breast (BIOKEY), per patient (pre-tx), + anti-PD-1 response
  sade_feldman_marker_scores.json    melanoma, per patient (pre-tx), marker-based score + response

Inputs expected under data/ (see data/README.md for accessions). Requires pandas.
"""
import json
import pandas as pd

# ---- Pelka colorectal (GSE178341): cTNI CD8 clusters -------------------------
P_BUILD = {"cTNI10", "cTNI11", "cTNI12"}
P_ENGAGED = {"cTNI14", "cTNI15", "cTNI16"}
P_ALLCD8 = P_BUILD | P_ENGAGED | {"cTNI13"}


def pelka():
    cl = pd.read_csv("data/pelka/clusters.csv.gz").rename(columns={"sampleID": "cellID"})
    me = pd.read_csv("data/pelka/meta.csv.gz", usecols=["cellID", "SPECIMEN_TYPE", "MMRStatus"])
    df = cl.merge(me, on="cellID", how="inner")
    df = df[df.SPECIMEN_TYPE == "T"]
    out = []
    for bid, g in df.groupby("batchID"):
        cd8 = g[g.cl295v11SubShort.isin(P_ALLCD8)]
        n = len(cd8)
        if n == 0:
            continue
        out.append(dict(biosample=bid, mmr=g.MMRStatus.iloc[0], n_cd8=int(n),
                        build_frac=round(cd8.cl295v11SubShort.isin(P_BUILD).sum() / n, 6),
                        engaged_frac=round(cd8.cl295v11SubShort.isin(P_ENGAGED).sum() / n, 6)))
    json.dump(out, open("pelka_biosample_fractions.json", "w"), indent=1)
    print(f"pelka_biosample_fractions.json: {len(out)} biosamples")


# ---- Bassez breast (BIOKEY): labels ARE the signature compartments -----------
B_BUILD = {"CD8_EM", "CD8_RM"}
B_ENGAGED = {"CD8_EX", "CD8_EX_Proliferating"}
B_ALLCD8 = B_BUILD | B_ENGAGED | {"CD8_N", "CD8_EMRA"}


def bassez():
    t = pd.read_csv("data/bassez/1870-BIOKEY_metaData_tcells_cohort1_web.csv")
    t = t[t.timepoint == "Pre"]
    out = []
    for pid, g in t.groupby("patient_id"):
        exp = [e for e in g.expansion.dropna().unique() if e in ("E", "NE")]
        cd8 = g[g.cellSubType.isin(B_ALLCD8)]
        if len(exp) != 1 or len(cd8) == 0:
            continue
        n = len(cd8)
        out.append(dict(patient=pid, response=exp[0], n_cd8=int(n),
                        build_frac=round(cd8.cellSubType.isin(B_BUILD).sum() / n, 6),
                        engaged_frac=round(cd8.cellSubType.isin(B_ENGAGED).sum() / n, 6)))
    json.dump(out, open("bassez_cell_fractions.json", "w"), indent=1)
    print(f"bassez_cell_fractions.json: {len(out)} patients")


# ---- Sade-Feldman melanoma (GSE120575): marker-based -------------------------
S_BUILD = ["TCF7", "IL7R", "SELL", "CCR7", "GZMK"]
S_ENGAGED = ["CXCL13", "PDCD1", "TOX", "HAVCR2", "LAG3"]


def sade_feldman():
    import gzip
    from scipy.stats import zscore
    e = pd.read_csv("data/sade/sade_feldman_2018_melanoma_pretx_expression.csv")
    rows = []
    with gzip.open("data/sade/sade_patient_id.txt.gz", "rt", encoding="latin-1") as f:
        on = False
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p and p[0].strip() == "Sample name":
                on = True; continue
            if on and len(p) > 6 and p[1].strip():
                rows.append((p[1].strip(), p[4].strip(), p[5].strip()))
    r = pd.DataFrame(rows, columns=["cell_id", "patient", "response"])
    df = e.merge(r, on="cell_id", how="inner")
    df = df[df.patient.str.startswith("Pre_") & df.response.isin(["Responder", "Non-responder"])]
    for g in S_BUILD + S_ENGAGED:
        df[g + "_z"] = zscore(df[g].astype(float), nan_policy="omit")
    df["parked"] = df[[g + "_z" for g in S_BUILD]].mean(axis=1) - df[[g + "_z" for g in S_ENGAGED]].mean(axis=1)
    pp = df.groupby("patient").agg(response=("response", "first"),
                                   parked_score=("parked", "mean"), n_cells=("parked", "size")).reset_index()
    pp = pp[pp.n_cells >= 20]
    out = [dict(patient=r.patient, response=r.response, n_cells=int(r.n_cells),
                parked_score=round(float(r.parked_score), 6)) for r in pp.itertuples()]
    json.dump(out, open("sade_feldman_marker_scores.json", "w"), indent=1)
    print(f"sade_feldman_marker_scores.json: {len(out)} patients")


if __name__ == "__main__":
    pelka(); bassez(); sade_feldman()
