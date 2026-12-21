#!/usr/bin/env python3
"""Computer-assisted sanity checks for the HALF-GRID ROUNDING LEMMA.

Lemma: for X,Y in R/7Z with cyclic distance delta in [2, 7/2] (the shorter arc),
the integer round-half-up map R(x)=floor(x+1/2) mod 7 satisfies
cyc_7(R(X)-R(Y)) >= 2.  Consequently every continuous-torus packing of M unit
L_inf cubes in (R/(7/2)Z)^d rounds coordinatewise (R(2x)) to a zero-conflict
Z_7^d code of the same size M; combined with x -> x/2 from any Z_7^d code,
M_torus(d) = alpha(C_7^{boxtimes d}) for every d.

Proof: lift so X=Y+delta with delta in [2,3.5]. Then
R(X)-R(Y) = floor(Y+delta+1/2)-floor(Y+1/2) in {floor(delta), floor(delta)+1}
subset {2,3,4}; all have cyclic distance >=2 mod 7.
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POD = HERE.parent.parent
CAMPAIGN = POD.parent.parent.parent
sys.path.insert(0, str(POD / "tools"))
from pod2_exact import verify_discrete, verify_torus  # noqa: E402


def main():
    out = {"lemma": "M_torus(d) = alpha(C7^{boxtimes d}) for all d (rounding lower/upper bound)"}
    rng = np.random.default_rng(0)
    # 1) exhaustive grid check of the one-coordinate inequality
    N = 1400
    grid = np.arange(N) * 7.0 / N
    R = np.floor(grid + 0.5).astype(np.int64) % 7
    bad = tested = 0
    for a in range(N):
        diff = np.abs(a - np.arange(N))
        diff = np.minimum(diff, N - diff) * 7.0 / N
        mask = diff >= 2.0 - 1e-12
        tested += int(mask.sum())
        d = (R[a] - R[mask]) % 7
        cyc = np.minimum(d, 7 - d)
        bad += int((cyc < 2).sum())
    out["exhaustive_grid"] = {"N": N, "grid_step": 7.0 / N, "pairs_delta_ge_2": tested,
                              "violations": bad, "ok": bad == 0}
    # 2) random real pair check
    badr = 0
    for _ in range(200000):
        b = rng.uniform(0, 7)
        delta = rng.uniform(2, 3.5)
        a = (b + delta) % 7
        dd = (int(np.floor(a + 0.5)) - int(np.floor(b + 0.5))) % 7
        if min(dd, 7 - dd) < 2:
            badr += 1
    out["random_real_pairs"] = {"n": 200000, "violations": badr, "ok": badr == 0}
    # 3) jitter mapped seed packings on the torus; round and verify discrete code
    cases = []
    for fn, d in [("d4_M108.txt", 4), ("d5_M367.txt", 5)]:
        pts = []
        p = CAMPAIGN / "seeds" / fn
        for line in p.read_text().splitlines():
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append([int(x) for x in s.split()])
        X = np.array(pts, dtype=float)
        for trial, eps in enumerate([0.0, 0.01, 0.03, 0.05]):
            Y = (X + rng.normal(0, eps, size=X.shape)) % 7.0
            tp = [[Fraction(v / 2.0).limit_denominator(10 ** 9) for v in row] for row in Y]
            tv = verify_torus(tp, d, need_min_sep=False)
            Rnd = (np.floor(Y + 0.5).astype(np.int64) % 7).tolist()
            rv = verify_discrete(Rnd, d, methods=("kdtree",))
            cases.append({"seed": fn, "trial": trial, "eps": eps,
                          "torus_valid": tv["ok"], "rounded_code_ok": rv["ok"],
                          "M": len(Rnd), "distinct_after_round": len(set(map(tuple, Rnd))) == len(Rnd)})
            if not tv["ok"]:
                break
    out["seed_jitter_checks"] = cases
    out["all_ok"] = bool(out["exhaustive_grid"]["ok"] and out["random_real_pairs"]["ok"] and
                         all(c["rounded_code_ok"] for c in cases if c["torus_valid"]))
    (HERE / "rounding_lemma_verification.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "seed_jitter_checks"}, indent=1))
    for c in cases:
        print(c)


if __name__ == "__main__":
    main()
