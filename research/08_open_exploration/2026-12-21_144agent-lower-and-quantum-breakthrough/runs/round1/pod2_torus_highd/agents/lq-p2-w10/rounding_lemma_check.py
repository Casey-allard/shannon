#!/usr/bin/env python3
"""Independent exact-arithmetic sanity check of the half-grid rounding lemma.

Lemma (w13 / lead, re-derived here): the map
    R(x)_k = floor(2*x_k + 1/2) mod 7
sends any valid continuous-torus packing in (R/(7/2)Z)^d with cyclic L_inf
separation >= 1 to a zero-conflict code in Z_7^d of the same cardinality.
Hence M_torus(d) <= alpha(C7^{boxtimes d}); with x -> x/2 the reverse
inequality holds, so M_torus(d) = alpha(C7^{boxtimes d}).

This script checks (a) the 1D rounding inequality exhaustively on a fine
rational grid, (b) the round trip on the d=6 M=1118 discrete seed, and
(c) that rounded float configs from our relaxations are not valid codes
(as they must not be when separation < 1).
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

import torus_pack as tp

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
sys.path.insert(0, str(HERE.parent.parent / "tools"))
from pod2_exact import verify_discrete  # noqa: E402


def rnd_scalar(y: Fraction) -> int:
    """floor(y + 1/2) mod 7 for rational y in [0,7)."""
    v = (y + Fraction(1, 2)).__floor__()
    return v % 7


def cyc7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def main():
    out = {}
    # (a) 1D exhaustive check: y = 2x in [0,7), fine rational grid step 1/100.
    # Lemma reduces to: cyc_R(y_i,y_j) >= 2 => cyc_Z7(rnd(y_i),rnd(y_j)) >= 2.
    q = 100
    vals = [Fraction(k, q) for k in range(7 * q)]
    rv = [rnd_scalar(y) for y in vals]
    bad = 0
    checked = 0
    n = len(vals)
    for i in range(n):
        yi = vals[i]; ri = rv[i]
        for j in range(i + 1, n):
            # fast cyclic distance in y units (exact)
            d = vals[j] - yi
            if d > Fraction(7, 2):
                d = 7 - d
            if d >= 2:
                checked += 1
                if cyc7(ri, rv[j]) < 2:
                    bad += 1
    out["1d_grid_check"] = {"grid_step": "1/100", "pairs_with_cyc_y_dist_ge_2": checked,
                            "violations": bad, "ok": bad == 0}
    print("1d_grid_check:", out["1d_grid_check"], flush=True)

    # (b) seed round trip: x = s/2 -> 2x = s, R(2x) = s mod 7
    pts = tp.load_seed(CAMPAIGN / "seeds" / "d6_M1118.txt", d=6)
    S = np.array(pts, dtype=np.int64)
    R = np.floor(S + 0.5).astype(np.int64) % 7  # 2*x = s exactly
    same = bool(np.array_equal(R, S))
    vd = verify_discrete(S.tolist(), 6)
    out["seed_roundtrip"] = {"M": int(len(S)), "recovered_identical": same,
                             "verify_discrete_ok": bool(vd.get("ok")),
                             "min_cycle_check": bool(vd.get("ok"))}
    print("seed_roundtrip:", out["seed_roundtrip"], flush=True)

    # (c) rounded best numerical d=6 configs (not valid codes expected)
    for name in ("exp_sobol1198_s12", "exp_sobol1118_s11"):
        f = HERE / name / "best_X.npy"
        if not f.exists():
            continue
        X = np.load(f)
        Y = np.mod(np.floor(2.0 * X + 0.5).astype(np.int64), 7)
        v = verify_discrete(Y.tolist(), 6)
        out[name] = {"M": int(len(Y)), "rounding_is_zero_conflict": bool(v.get("ok")),
                     "verify_reason": v.get("reason", "")[:120]}
        print(name, out[name], flush=True)
    (HERE / "rounding_lemma_check.json").write_text(json.dumps(out, indent=1) + "\n")
    print("ALL_OK", out["1d_grid_check"]["violations"] == 0 and same and vd.get("ok"))


if __name__ == "__main__":
    main()
