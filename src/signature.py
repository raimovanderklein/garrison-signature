"""
The Garrison signature — frozen, executable definition.

The Garrison is a CD8 T-cell state: built but not deployed. Tumour-specific CD8
cells finish development (effector / resident-memory, IL7R reserve retained) but
never engage the tumour (the CXCL13+ exhausted/engaged compartment is absent).

The signature operates on CD8 subset FRACTIONS within a sample. Two compartments:

  BUILD   = effector-memory + reserve CD8 ("built"):  IL7R+ memory and GZMK+ EM
  ENGAGED = engaged / exhausted CD8 ("deployed"):     CXCL13+ (incl. proliferating)

A sample is Garrison-positive (built but parked) when the build compartment
dominates AND the engaged compartment is near-absent.

Definition source: Position-8 / Egress barrier, Generative Geometry
(van der Klein, 2026); cell-fraction thresholds per the P8 arrival fingerprint
(CD8_EM + CD8_RM > 0.65 of CD8; CD8_EX + CD8_EX_proliferating < 0.05).

Mapping to Pelka et al. 2021 (GSE178341, Cell) conventional CD8 clusters,
identified by their `cl295v11SubShort` code (full label in comment):
"""

# --- compartment -> Pelka CD8 cluster codes -----------------------------------
BUILD_CLUSTERS = [
    "cTNI10",  # CD8+ IL7R+        (reserve / memory, IL7R retained)
    "cTNI11",  # CD8+ GZMK+        (effector-memory)
    "cTNI12",  # CD8+ IL7R+        (reserve / memory, IL7R retained)
]
ENGAGED_CLUSTERS = [
    "cTNI14",  # CD8+ CXCL13+      (engaged / exhausted)
    "cTNI15",  # CD8+ CXCL13+ HSP+ (engaged / exhausted)
    "cTNI16",  # CD8+ CXCL13+ prolif (engaged / exhausted, proliferating)
]
# On neither axis — a minor Tc17 inflammatory subset. Excluded, but counted in
# the CD8 denominator so fractions are honest.
OTHER_CD8_CLUSTERS = [
    "cTNI13",  # CD8+ T IL17+
]
ALL_CD8_CLUSTERS = BUILD_CLUSTERS + ENGAGED_CLUSTERS + OTHER_CD8_CLUSTERS

# --- thresholds (frozen; from the P8 fingerprint) -----------------------------
BUILD_THRESHOLD = 0.65    # build fraction of CD8 must EXCEED this
ENGAGED_THRESHOLD = 0.05  # engaged fraction of CD8 must be BELOW this


def garrison_positive(build_frac: float, engaged_frac: float) -> bool:
    """Strict yes/no call (built but parked). Conservative: high specificity, low
    sensitivity. The continuous score below is the primary read."""
    return (build_frac > BUILD_THRESHOLD) and (engaged_frac < ENGAGED_THRESHOLD)


def garrison_score(build_frac: float, engaged_frac: float) -> float:
    """How built-but-parked the CD8 compartment is, on a sliding scale.

      +1.0  =  all built, none engaged   (fully parked)
       0.0  =  built and engaged balanced
      -1.0  =  all engaged               (fully deployed)

    This is the primary measure. The biology is a gradient, not a switch, so the
    signature is read as a continuous score rather than a hard threshold call.
    """
    return build_frac - engaged_frac
