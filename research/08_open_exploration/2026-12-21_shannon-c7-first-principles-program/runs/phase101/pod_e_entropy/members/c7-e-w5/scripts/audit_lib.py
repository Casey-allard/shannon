#!/usr/bin/env python3
"""p101-w5 independent PTC audit library.

Canonical domain: W = span_F7(D_B) subset F7^n.  D_B is negation-closed signed
rows (zero + both +-y of each pair), wt(y)=#nonzero coords, p(y)=u^wt(y)/Z,
Z=1+2 sum_pairs u^wt.  A linear functional l:W->F7 is uniquely fixed by its
values t=(t_0..t_{d-1}) on the pivot coordinates pivW (D projected onto pivW is
bijective onto F7^d).  l(y)=sum_j t_j y[piv_j] mod 7.  Distribution:
  p_c = (1/Z) sum_{y in D: l(y)=c} u^wt(y).
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEM = HERE.parent
RUNS = MEM.parents[3]
P100_W1 = RUNS / "phase100/pod_e_entropy/members/c7-e-w1/outputs"

U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
PSTAR = 0.526047541800843515323827385989659804076866996857
TAGS = ["n21", "n24new", "n30new"]

_META = None
_D = {}

def meta():
    global _META
    if _META is None:
        _META = json.loads((P100_W1 / "01_build_B.json").read_text())
    return _META

def load(tag):
    if tag not in _D:
        D = np.load(P100_W1 / f"D_{tag}.npy")
        wt = np.load(P100_W1 / f"wt_{tag}.npy")
        m = meta()[tag]
        piv = np.asarray(m["pivW"], dtype=np.int64)
        Dm = D.astype(np.int64) % 7
        # compress to canonical half: zero row (+ optionally one per pair).
        # For speed use all rows (weights sum already includes both signs).
        Dp = np.ascontiguousarray(Dm[:, piv])
        w = U ** wt.astype(np.float64)
        Z = float(w.sum())
        _D[tag] = dict(D=Dm, wt=wt, piv=piv, Dp=Dp, w=w, Z=Z,
                       dim=len(piv), n=int(D.shape[1]), npairs=(len(D) - 1) // 2)
    return _D[tag]

def distribution(tag, t, exact=False):
    """Return dict p0,p1..p6,p_pm1,.. and p_plus, p2, p3, Z.

    t: array length d.  For exact=True use Decimal with u to 120 digits and
    integer weight-enumerator accumulation (exact up to Decimal rounding).
    """
    t = np.asarray(t, dtype=np.int64) % 7
    B = load(tag)
    if not exact:
        r = (B["Dp"] @ t) % 7
        wsum = np.bincount(r, weights=B["w"], minlength=7)
        Z = B["Z"]
        # float high-accuracy sum using math.fsum on per-class weights
        return dict(p=[float(x / Z) for x in wsum], p_plus=float((wsum[1] + wsum[6]) / Z),
                    p2=float((wsum[2] + wsum[5]) / Z), p3=float((wsum[3] + wsum[4]) / Z),
                    Z=Z, wsum=[float(x) for x in wsum], t=[int(x) for x in t])
    # exact Decimal: accumulate exact weight counts per residue, then evaluate
    from decimal import Decimal, getcontext
    getcontext().prec = 140
    r = (B["Dp"] @ t) % 7
    wt = B["wt"].astype(np.int64)
    # integer counts per (residue, weight)
    mat = np.zeros((7, int(wt.max()) + 1), dtype=np.int64)
    np.add.at(mat, (r, wt), 1)
    # u is algebraic root of 1+u-... ; sufficient precision from 120 digits
    # compute u to full working precision from cos(pi/7)
    getcontext().prec = 160
    pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745")
    # cos via Taylor at x=pi/7
    x = pi / 7
    x2 = x * x
    s = Decimal(1); term = Decimal(1)
    for k in range(1, 100):
        term = term * (-x2) / Decimal((2 * k - 1) * (2 * k))
        s += term
        if abs(term) < Decimal(10) ** (-150):
            break
    u = Decimal(1) / (2 * s)
    Z = sum(Decimal(int(mat[:, w].sum())) * (u ** w) for w in range(wt.max() + 1))
    sums = [sum(Decimal(int(mat[c, w])) * (u ** w) for w in range(wt.max() + 1)) for c in range(7)]
    return dict(p=[str(x / Z) for x in sums], p_plus=str((sums[1] + sums[6]) / Z),
                p2=str((sums[2] + sums[5]) / Z), p3=str((sums[3] + sums[4]) / Z),
                Z=str(Z), counts=mat.astype(int).tolist(), t=[int(x) for x in t],
                u=str(u))


# Exact outer-A constants (from audited Phase98 spectra; strings identical to
# phase98 w3 01_theory98.json / phase99 w3 05_maps_bounds.json).
DELTA = {
    "n21": "0.00059533625990383919424988673576695596624062731074385044533918971000410328649933386840371531645617360238698570765",
    "n12": "0.00355189525543709990294713586165002642998635918378867096255332493522366715933826876151070858700997785793272626510911013",
}
LOSS2 = {
    "n21": "0.0789523452563714118353120139802140220897106499042446171935636282099383960004968446059354802286801087026617147762038029063623790379561744824583614829134193768184492194976",
    "n12": "0.0955274316046656707946680904829516664177726257107449211298856778520876754767827027605342452346086757275069660402754862406188236204548951454193970502574804487162873207311",
}
LOSS3 = {
    "n21": "0.1240763616760577374422134132688383233863158583273632101279475300507621695282429994871745101605297901112714320136219295596725079417251495380767514892114484177046338810578",
    "n12": "0.1203379358188478944743495349534632052306905704811673637154737609173233188812097801601905183108785596530992406673239517969856464466527674770216990063634429010512355721312",
}
PSTAR_S = "0.52604754180084351532382738598965980407686699685761751725992123971346079495580994"

def exact_gain(A, p_plus, p2, p3):
    """G_A = delta_A p_+ - L2_A p2 - L3_A p3, Decimal inputs as strings/Decimal."""
    from decimal import Decimal
    return Decimal(DELTA[A]) * Decimal(str(p_plus)) - Decimal(LOSS2[A]) * Decimal(str(p2)) - Decimal(LOSS3[A]) * Decimal(str(p3))
