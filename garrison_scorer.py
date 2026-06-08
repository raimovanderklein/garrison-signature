"""
garrison_scorer.py — the frozen Garrison signature + the cohort reproductions.

The signature scores a CD8 compartment on how "built-but-parked" it is:
  parked score = build_frac - engaged_frac
where build = effector/resident-memory + reserve CD8 (IL7R/TCF7 retained) and
engaged = exhausted/CXCL13+ CD8. A strict binary call (built but parked) is
build_frac > 0.65 AND engaged_frac < 0.05.

No fitted parameters. Thresholds frozen from the Position-8 fingerprint
(van der Klein, 2026). Reproduces the three cohorts from the shipped JSONs.

Run:  python garrison_scorer.py            # all three cohorts
      python garrison_scorer.py pelka      # one cohort
"""
import json
import sys

BUILD_THRESHOLD = 0.65
ENGAGED_THRESHOLD = 0.05


def parked_score(build_frac, engaged_frac):
    """Continuous: +1 fully parked, -1 fully deployed."""
    return build_frac - engaged_frac


def garrison_positive(build_frac, engaged_frac):
    """Strict binary call: built but parked."""
    return build_frac > BUILD_THRESHOLD and engaged_frac < ENGAGED_THRESHOLD


def _auc(labels, scores):
    """AUC of `scores` for label==1, no sklearn dependency (Mann–Whitney U / n1n2)."""
    pos = [s for l, s in zip(labels, scores) if l == 1]
    neg = [s for l, s in zip(labels, scores) if l == 0]
    if not pos or not neg:
        return float("nan")
    wins = sum((p > n) + 0.5 * (p == n) for p in pos for n in neg)
    return wins / (len(pos) * len(neg))


def pelka():
    rows = [r for r in json.load(open("pelka_biosample_fractions.json"))
            if r["n_cd8"] >= 20 and r["mmr"] in ("MMRp", "MMRd")]
    a = sum(garrison_positive(r["build_frac"], r["engaged_frac"]) and r["mmr"] == "MMRp" for r in rows)
    b = sum(garrison_positive(r["build_frac"], r["engaged_frac"]) and r["mmr"] == "MMRd" for r in rows)
    c = sum(not garrison_positive(r["build_frac"], r["engaged_frac"]) and r["mmr"] == "MMRp" for r in rows)
    d = sum(not garrison_positive(r["build_frac"], r["engaged_frac"]) and r["mmr"] == "MMRd" for r in rows)
    try:
        from scipy.stats import fisher_exact
        _, p = fisher_exact([[a, b], [c, d]])
        ptxt = f"{p:.4g}"
    except Exception:
        ptxt = "scipy needed"
    auc = _auc([1 if r["mmr"] == "MMRp" else 0 for r in rows],
               [parked_score(r["build_frac"], r["engaged_frac"]) for r in rows])
    print(f"PELKA colorectal  (n={len(rows)} biosamples, MMRp=checkpoint-refractory)")
    print(f"  binary Garrison vs MMR:  MMRp[G+ {a}/G- {c}]  MMRd[G+ {b}/G- {d}]  Fisher p={ptxt}")
    print(f"  continuous parked score: AUC(MMRp) = {auc:.2f}")


def bassez():
    rows = [r for r in json.load(open("bassez_cell_fractions.json")) if r["n_cd8"] >= 20]
    auc = _auc([1 if r["response"] == "NE" else 0 for r in rows],
               [parked_score(r["build_frac"], r["engaged_frac"]) for r in rows])
    print(f"BASSEZ breast  (n={len(rows)} patients, anti-PD-1; NE=non-responder)")
    print(f"  continuous parked score: AUC(non-responder) = {auc:.2f}")


def sade_feldman():
    rows = json.load(open("sade_feldman_marker_scores.json"))
    auc = _auc([1 if r["response"] == "Non-responder" else 0 for r in rows],
               [r["parked_score"] for r in rows])
    print(f"SADE-FELDMAN melanoma  (n={len(rows)} patients; marker-based)")
    print(f"  parked score: AUC(non-responder) = {auc:.2f}   "
          f"-> {'DIRECTION FLIPS (parked tracks RESPONDERS)' if auc < 0.5 else 'parked tracks non-responders'}")


COHORTS = {"pelka": pelka, "bassez": bassez, "sade_feldman": sade_feldman}

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else None
    for name, fn in COHORTS.items():
        if which in (None, name):
            fn(); print()
