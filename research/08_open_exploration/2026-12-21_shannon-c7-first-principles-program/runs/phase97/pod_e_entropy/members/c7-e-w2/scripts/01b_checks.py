#!/usr/bin/env python3
"""p97-w2 01b: tolerance robustness and second-best decision gaps.

(a) tol=1e-13 vs tol=0 Pareto pruning: best R identical for all n<=3000.
(b) N=9999: smallest gap between best and second-best candidate R at each n
    (must be far above float rounding ~1e-12 for exact-arithmetic decisions).
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib97 as L


def run_gaps(AD, N):
    RA0 = {A: float(AD.R_table_float(A)[0]) for A in L.F2_A}
    DEL = {A: float(AD.R_table_float(A)[0] - AD.R_table_float(A)[AD.coset_code(A, 1)])
           for A in L.F2_A}
    dp = {}
    for n, a in enumerate([]):
        pass
    atoms = L.build_atoms()
    for n, a in atoms.items():
        dp[n] = [(a["R"], a["pmax"])]
    rows = []
    for n in range(3, N + 1, 3):
        cand = list(dp.get(n, []))
        for aa in range(3, n // 2 + 1, 3):
            bb = n - aa
            if aa not in dp or bb not in dp:
                continue
            for sa in dp[aa]:
                for sb in dp[bb]:
                    cand.append((sa[0] + sb[0], max(sa[1], sb[1])))
        for A in L.F2_A:
            m = n - A
            if m < 3 or m not in dp:
                continue
            q0, qt = AD.q0[A], AD.qt[A]
            for sm in dp[m]:
                v = (1 - sm[1]) * q0 + sm[1] * qt
                pn = max(sm[1], float(v.max()))
                cand.append((sm[0] + RA0[A] - DEL[A] * sm[1], pn))
        cand.sort(key=lambda x: x[0])
        best = cand[0]
        sec = None
        for r, p in cand[1:]:
            if r > best[0] + 1e-11:
                sec = (r, p); break
        gap = sec[0] - best[0] if sec else float("inf")
        rows.append((gap, n, best[0], len(cand)))
        order = sorted(range(len(cand)), key=lambda i: (cand[i][0], -cand[i][1]))
        pr = []; bestp = -1.0
        for i in order:
            r, p = cand[i]
            if p > bestp + 1e-13:
                pr.append((r, p)); bestp = p
        dp[n] = pr
    return rows


def main():
    t0 = time.time()
    AD = L.ACosetData()
    # (a) tolerance comparison N=3000
    res = {}
    for tol in (1e-13, 0.0):
        d = L.dp_closure(AD, 3000, tol=tol)
        res[tol] = {n: min(d[n], key=lambda s: s["R"])["R"] for n in range(3, 3001, 3)}
        print("tol", tol, "done", flush=True)
    maxd = max(abs(res[1e-13][n] - res[0.0][n]) for n in res[1e-13])
    ndiff = sum(1 for n in res[1e-13] if res[1e-13][n] != res[0.0][n])
    # (b) gaps N=9999
    rows = run_gaps(AD, 9999)
    beyond = [r for r in rows if r[1] > 300]
    beyond.sort()
    allsort = sorted((g, n, R, c) for g, n, R, c in rows if np.isfinite(g))
    out = dict(
        tolerance=dict(N=3000, tolA=1e-13, tolB=0.0, max_abs_diff=float(maxd),
                       n_diff=int(ndiff),
                       all_equal=bool(maxd == 0.0)),
        gaps=dict(N=9999,
                  min_gap_beyond300=dict(gap=beyond[0][0], n=beyond[0][1],
                                         n_candidates=beyond[0][3]),
                  smallest_overall=dict(gap=allsort[0][0], n=allsort[0][1],
                                        n_candidates=allsort[0][3]),
                  n_beyond300=int(len(beyond))),
        elapsed_sec=round(time.time() - t0, 2))
    (L.OUT / "01b_checks.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
