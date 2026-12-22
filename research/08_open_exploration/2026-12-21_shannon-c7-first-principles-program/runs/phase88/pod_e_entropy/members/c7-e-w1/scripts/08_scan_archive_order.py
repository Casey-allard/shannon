#!/usr/bin/env python3
"""Phase 88 w1 fast float order-DP scan over all archived worker candidates.

Checks whether any archived D set (not only the worker best) has a coordinate
permutation whose R_phi is below the validated best .4189652872167109784.
Float-only Boolean-lattice DP over 2^9 subsets (exact same decomposition as
02c_order_dp.py); any hit below best-1e-9 is reported for full validation.
"""
from __future__ import annotations
import glob
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib88 as L
import fast9 as F

OUT = HERE.parent / "outputs"
N = 9
FULL = (1 << N) - 1
BEST = 0.418965287216710978404973951786552


def float_order_min(K):
    key, piv = L.rref_key(K)
    if key is None:
        return None
    D, wt = F.build_D_rref(key, 9)
    m = len(D)
    if m == 0:
        return None
    u1 = F.u
    W = [u1 ** int(w) for w in wt]
    Z = sum(W)
    Wf = [w / Z for w in W]
    n = 9
    # canonical codes per subset + digits
    codes = [None] * (1 << n)
    codes[0] = [0] * m
    for S in range(1, 1 << n):
        lsb = S & -S
        c = lsb.bit_length() - 1
        Sp = S ^ lsb
        prev = codes[Sp]
        col = D[:, c]
        codes[S] = [prev[r] * 3 + (int(col[r]) + 1) for r in range(m)]
    dig = [[int(D[r, c]) for c in range(n)] for r in range(m)]
    phi_cache = {}

    def phi(C):
        v = phi_cache.get(C)
        if v is None:
            v = float(F.phi_fast(C))
            phi_cache[C] = v
        return v

    def step(S, j):
        cs = codes[S]
        groups = {}
        for r in range(m):
            pc = cs[r]
            g = groups.get(pc)
            if g is None:
                g = [0.0, 0.0, 0.0]
                groups[pc] = g
            g[dig[r][j] + 1] += Wf[r]
        tot = 0.0
        for g in groups.values():
            mp = g[0] + g[1] + g[2]
            if mp <= 0.0:
                continue
            C = 0.0
            for x in g:
                if x > 0.0:
                    q = x / mp
                    C += q * q
            if C < 1.0 / 7.0:
                C = 1.0 / 7.0
            if C > 1.0:
                C = 1.0
            tot += mp * phi(C)
        return tot

    order = sorted(range(1 << n), key=lambda s: s.bit_count())
    dp = [float('inf')] * (1 << n)
    dp[0] = 0.0
    for S in order:
        base = dp[S]
        if base == float('inf'):
            continue
        for j in range(n):
            if (S >> j) & 1:
                continue
            T = S | (1 << j)
            v = base + step(S, j)
            if v < dp[T]:
                dp[T] = v
    target = (sum(w * int(wt[r]) for r, w in enumerate(Wf)) * F.LN1U)
    return dp[FULL] - target


def main():
    t0 = time.time()
    res = {}
    found_lower = []
    n_total = 0
    for sp in sorted(glob.glob(str(OUT / "03_*_state.json"))):
        tag = Path(sp).name[len("03_"):-len("_state.json")]
        d = json.load(open(sp))
        cands = d.get("archive_top", [])
        vals = []
        seen = set()
        for rec in cands:
            key, piv = L.rref_key(rec["K"])
            if key is None or key in seen:
                continue
            seen.add(key)
            fmin = float_order_min(key)
            n_total += 1
            vals.append({"R_phi": rec["R_phi"], "D": rec["D"],
                         "order_min_float": fmin,
                         "K": [[int(x) for x in r] for r in key]})
            if fmin is not None and fmin < BEST - 1e-9:
                found_lower.append({"tag": tag, **vals[-1]})
        # also the best record itself
        key, piv = L.rref_key(d["best"]["K"])
        fmin_best = float_order_min(key)
        vals.sort(key=lambda r: r["order_min_float"] if r["order_min_float"]
                  is not None else 9e9)
        res[tag] = {
            "n_archive_candidates_scanned": len(vals),
            "best_state_float": d["best"]["R_phi"],
            "best_state_order_min_float": fmin_best,
            "archive_min_order_float": vals[0]["order_min_float"]
            if vals else None,
            "archive_top5_by_order_min": vals[:5],
            "archive_hits_below_best_minus_1e-9": sum(
                1 for v in vals if v["order_min_float"] is not None
                and v["order_min_float"] < BEST - 1e-9),
        }
        print(tag, "scanned", len(vals), "archive min order", 
              res[tag]["archive_min_order_float"],
              "best state order min", fmin_best, flush=True)
    out = {
        "phase": 88, "worker": "c7-pod-e/p88-w1",
        "kind": "archive_order_dp_float_scan",
        "best_known_R_phi": BEST,
        "total_candidates_scanned": n_total,
        "found_lower_than_best_minus_1e-9": found_lower,
        "any_lower": bool(found_lower),
        "per_worker": res,
        "seconds": round(time.time() - t0, 2),
    }
    (OUT / "08_archive_order_scan.json").write_text(json.dumps(out, indent=1))
    print("DONE scanned", n_total, "lower", len(found_lower),
          "sec", out["seconds"], flush=True)


if __name__ == "__main__":
    main()
