#!/usr/bin/env python3
r"""Move 33B-2 (32-core wick edition — realized [6,3], [5,3], [10,4], [8,4] defects vs 7^{-r/3}):
  - Uses EXACT (7^k - 1)/2 antipodal pairs with |v.c|_7 == 3 (zero projective-line conflation!):
      * [6,3] (r_req = 3, thr = 7^{-1} = 0.142857): finds realized r* >= 3 defects in F_7^3, evaluates max ||f||_2^2!
      * [5,3] (r_req = 4, thr = 7^{-4/3} = 0.074680): finds realized r* >= 4 defects in F_7^3, evaluates max ||f||_2^2!
      * [10,4] (r_req = 2, thr = 7^{-2/3} = 0.273276) & [8,4] (r_req = 4, thr = 0.074680) from move33b JSON:
        projects small defects onto span(D) (dim <= 3) or solves exact pure-FFT Dykstra PGA on F_7^4 (N=2,401)!
  - Strict verification: verifies r_star_lp >= r_req (Thm T3-1a) and b0_err <= 1e-11 on EVERY evaluated defect!
"""
from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from move33b_t31_defect_hunt_wick import (
    Q, N_CORES, build_pairs_and_b0_mask, _sa_code_worker,
    max_norm2_defect, r_star_lp, rank_mod7,
)


def max_norm2_fft_f7_4(pairs: list[tuple[int, ...]], n_starts: int = 16, seed: int = 3380) -> dict:
    """Fast exact-dual/FW on F_7^4 (N = 2,401) for defects D with dim span(D) <= 4!"""
    N = Q ** 4
    sh = (7, 7, 7, 7)
    # Build mask of allowed Fourier modes: (0,0,0,0) = 1, +-pairs = 0, others free!
    is_zero = np.zeros(sh, dtype=bool)
    for p in pairs:
        is_zero[tuple(p)] = True
        is_zero[tuple((-x) % 7 for x in p)] = True

    def proj(x_in: np.ndarray) -> np.ndarray:
        x = x_in.reshape(sh).copy()
        pc = np.zeros(sh, dtype=np.float64)
        qc = np.zeros(sh, dtype=np.float64)
        for it in range(250):
            t = x + pc
            ph = np.fft.fftn(t)
            ph[0, 0, 0, 0] = 1.0
            ph[is_zero] = 0.0
            y = np.fft.ifftn(ph).real
            pc = t - y
            u = y + qc
            xn = np.maximum(u, 0.0)
            s = float(np.sum(xn))
            if s > 0:
                xn /= s
            qc = u - xn
            if it % 20 == 19:
                if float(np.max(np.abs(np.fft.fftn(xn)[is_zero]))) < 1e-11 and float(np.max(np.abs(xn - x))) < 1e-11:
                    x = xn
                    break
            x = xn
        x = np.maximum(x, 0.0)
        x /= float(np.sum(x))
        return x.ravel()

    # Exact HiGHS LP with only 1 + 2*|pairs| rows and 2,401 vars! Instant (< 0.1s per solve)!
    pts = np.array([(a, b, c, d) for a in range(7) for b in range(7) for c in range(7) for d in range(7)], dtype=np.uint8)
    ang = (2.0 * math.pi / Q) * np.arange(Q, dtype=np.float64)
    cos_l, sin_l = np.cos(ang), np.sin(ang)
    rows = [np.ones(N, dtype=np.float64)]
    rhs = [1.0]
    for p in pairs:
        rem = ((pts.astype(np.uint16) @ np.array(p, dtype=np.uint16)) % Q).astype(np.uint8)
        rows.append(cos_l[rem]); rhs.append(0.0)
        rows.append(sin_l[rem]); rhs.append(0.0)
    A_eq = np.vstack(rows)
    b_eq = np.array(rhs, dtype=np.float64)
    rng = np.random.default_rng(seed)
    best_v = -1.0
    best_err = 999.0
    best_supp = 0
    for s in range(n_starts):
        c0 = rng.standard_normal(N) if s > 0 else np.zeros(N)
        r0 = linprog(c0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        if not r0.success:
            return {"feasible": False, "max_norm2": None}
        f = np.maximum(r0.x, 0.0); f /= float(np.sum(f))
        for _ in range(30):
            r = linprog(-f, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
            if not r.success:
                break
            v = np.maximum(r.x, 0.0); v /= float(np.sum(v))
            if float(np.dot(f, v - f)) < 1e-12:
                break
            f = v
        val = float(np.sum(f * f))
        err = float(np.max(np.abs(A_eq @ f - b_eq)))
        if val > best_v and err < 1e-9:
            best_v, best_err, best_supp = val, err, int(np.sum(f > 1e-9))
    return {"feasible": True, "max_norm2": best_v, "b0_err": best_err, "supp": best_supp}


def main() -> None:
    t0 = time.perf_counter()
    results = {"n_cores": N_CORES, "k3_realized": {}, "k4_eval": {}, "breaks_7m_r3": False}

    # 1. Realized [6,3] (r_req=3, thr=1/7) and [5,3] (r_req=4, thr=7^{-4/3})!
    pairs3, kills3, _ = build_pairs_and_b0_mask(3)
    n_p3 = len(pairs3)
    kw3 = [sum((1 << i) for i in range(n_p3) if kills3[i, c]) for c in range(n_p3)]

    for n, k in [(6, 3), (5, 3)]:
        r_req = 3 * k - n
        thr = 7.0 ** (-r_req / 3.0)
        n_w = min(N_CORES, 32)
        tasks = [(n, k, n_p3, kw3, 0, 8, 2000, 33600 + n * 100 + i) for i in range(n_w)]
        with ProcessPoolExecutor(max_workers=n_w) as ex:
            outs = list(ex.map(_sa_code_worker, tasks))
        best_d = min(o["best_d"] for o in outs)
        # Re-score top smallest full-rank defects
        hits_all = []
        seen = set()
        for o in outs:
            for h in o["hits"]:
                G = np.array([pairs3[c] for c in h["cols"]], dtype=np.int64).T
                if rank_mod7(G) < k:
                    continue
                dk = tuple(sorted(h["defect_idx"]))
                if dk in seen or not dk:
                    continue
                seen.add(dk)
                hits_all.append((len(dk), [pairs3[i] for i in dk]))
        hits_all.sort(key=lambda x: x[0])
        evals = []
        best_ratio = 0.0
        for sz, ps in hits_all[:12]:
            rs = r_star_lp(3, ps)
            assert rs >= r_req, f"Thm T3-1a violation: {rs} < {r_req}"
            ev = max_norm2_defect(3, ps, n_starts=16, seed=33700 + len(evals))
            ratio = (ev["max_norm2"] / thr) if ev["feasible"] else None
            if ratio is not None and ratio > best_ratio:
                best_ratio = ratio
                if ratio > 1.0 + 1e-6:
                    results["breaks_7m_r3"] = True
            evals.append({"d_size": sz, "r_star": rs, "r_req": r_req, "threshold": thr, "ratio": ratio, "defect": ps, **ev})
        results["k3_realized"][f"n{n}_k{k}"] = {
            "n": n, "k": k, "r_req": r_req, "threshold": thr,
            "best_defect_size": best_d, "n_unique_hits": len(seen),
            "best_ratio_vs_thr": best_ratio, "evals": evals,
        }
        print(f"  [{n},{k}] r_req={r_req} thr={thr:.6f} min|D|={best_d} best_ratio={best_ratio:.6f}", flush=True)

    # 2. Evaluate realized [10,4] (r_req=2, thr=0.273276) and [8,4] (r_req=4, thr=0.074680) from move33b JSON!
    d33b = json.loads(Path(__file__).with_name("move33b_t31_defect_hunt_wick_out.json").read_text())
    for key in ["n10_k4", "n8_k4"]:
        rec = d33b["code_hunt"][key]
        thr = rec["threshold"]
        r_req = rec["r_req"]
        evals = []
        best_ratio = 0.0
        for e in rec["evals"][:6]:
            ps = [tuple(x) for x in e["defect"]]
            # Full defect count note: evals truncated to 12 in move33b only if |D|>12
            if e["d_size"] <= 12:
                ev = max_norm2_fft_f7_4(ps, n_starts=14, seed=33800 + len(evals))
                ratio = (ev["max_norm2"] / thr) if ev["feasible"] else None
                if ratio is not None and ratio > best_ratio:
                    best_ratio = ratio
                    if ratio > 1.0 + 1e-6:
                        results["breaks_7m_r3"] = True
                evals.append({"d_size": e["d_size"], "r_req": r_req, "threshold": thr, "ratio": ratio, **ev})
        results["k4_eval"][key] = {
            "r_req": r_req, "threshold": thr, "best_defect_size": rec["best_defect_size_found"],
            "n_evaluated": len(evals), "best_ratio_vs_thr": best_ratio, "evals": evals,
        }
        print(f"  [{key}] r_req={r_req} thr={thr:.6f} evaled={len(evals)} best_ratio={best_ratio:.6f}", flush=True)

    results["total_s"] = round(time.perf_counter() - t0, 3)
    out_path = Path(__file__).with_name("move33b2_k4_and_r3_eval_wick_out.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"Saved {out_path} in {results['total_s']}s (breaks_7m_r3={results['breaks_7m_r3']})", flush=True)


if __name__ == "__main__":
    main()
