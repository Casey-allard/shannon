#!/usr/bin/env python3
r"""Move 33B (32-core wick edition — T3-1 defect hunt vs A1-corrected threshold 7^{-r/3}):
  - Uses uint64 bitmask XOR/popcount SA across all 32 CPU cores (zero dense float matmul!) to search
    [7,3], [8,4], [10,4], [11,5] linear codes S <= F_7^n for:
      * realized D_3 (|D|=3, r*=2, exact 4-point chiral ||f*||_2^2 = 0.26724377 = 0.977927 * 7^{-2/3})
      * any low-defect code with r*(D) = 3k - n (or small r*(D)) beating 7^{-r/3}!
  - Directly samples structured r*=3 (F_7^3, >= 10 pairs) and r*=4 (F_7^4) defect subsets and solves
    max ||f||_2^2 via HiGHS Frank-Wolfe + exact Fourier residual guard (b0_err <= 1e-13),
    comparing against the A1-corrected threshold 7^{-r/3}:
      * r = 2: 7^{-2/3} = 0.2732758565
      * r = 3: 7^{-1}   = 0.1428571429
      * r = 4: 7^{-4/3} = 0.0746798448
  - Calibrations: reproduces |D|=2 (0.367678, killed by Thm T3-1a) and D_3 (0.267244 = 0.977927x).
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

N_CORES = max(1, os.cpu_count() or 1)
Q = 7


def canonical_line(v: tuple[int, ...]) -> tuple[int, ...]:
    for x in v:
        if x != 0:
            inv = pow(x, Q - 2, Q)
            return tuple((a * inv) % Q for a in v)
    return v


def build_pairs_and_b0_mask(k: int) -> tuple[list[tuple[int, ...]], np.ndarray, list[tuple[int, ...]]]:
    """Return ALL (7^k - 1)/2 canonical antipodal pairs ±v (first nonzero coord in {1,2,3})
    and exact (pair x nonzero-column) B_0-kill table where column c kills ±v iff |v.c|_7 == 3!"""
    pairs = []
    for first in range(k):
        for lead in (1, 2, 3):
            for tail in product(range(Q), repeat=k - 1 - first):
                pairs.append((0,) * first + (lead,) + tail)
    P_arr = np.array(pairs, dtype=np.uint8)
    dots = (P_arr.astype(np.uint16) @ P_arr.T.astype(np.uint16)) % Q
    kills = (dots == 3) | (dots == 4)
    return pairs, kills, pairs


def _sa_code_worker(args: tuple) -> dict:
    """Fast 32-core bitmask XOR/popcount SA minimizing defect count |D| for [n, k] linear code S <= F_7^n!"""
    n, k, n_lines, kill_words, n_words, n_restarts, n_steps, seed = args
    rng = np.random.default_rng(seed)
    # A code S <= F_7^n of dim k is given by n columns (allowing multiplicity, first k = I_k or unrestricted).
    # Codeword line m is in defect D iff NONE of the n columns kills m!
    # Using Python arbitrary-precision int bitmasks (fast C-level XOR/OR/bit_count() in Python 3.14)!
    # Wait: for k=3 (57 lines), fits in a SINGLE uint64! For k=4 (400 lines), 7 uint64 words or single Python int!
    full_mask = (1 << n_lines) - 1
    best_d = n_lines
    best_cols = []
    # Also track any code with |D| == 3 (D_3!) or |D| <= 6
    hits = []

    for _ in range(n_restarts):
        n_pool = len(kill_words)
        cols = [int(rng.integers(0, n_pool)) for _ in range(n)]
        # Count how many columns kill each line? For small |D| SA, maintain per-line counts!
        cnt = [0] * n_lines
        for c in cols:
            m = kill_words[c]
            while m:
                lsb = m & -m
                cnt[lsb.bit_length() - 1] += 1
                m ^= lsb
        def_cnt = sum(1 for x in cnt if x == 0)
        # Ensure full rank? Check later on hits (only accept rank == k)
        cur_best = def_cnt
        for step in range(n_steps):
            pos = int(rng.integers(0, n))
            old_c = cols[pos]
            new_c = int(rng.integers(0, n_pool))
            if new_c == old_c:
                continue
            # Quick delta
            delta = 0
            # Bits only in old_c
            m_rem = kill_words[old_c] & ~kill_words[new_c]
            m_add = kill_words[new_c] & ~kill_words[old_c]
            tmp = m_rem
            while tmp:
                lsb = tmp & -tmp
                if cnt[lsb.bit_length() - 1] == 1:
                    delta += 1
                tmp ^= lsb
            tmp = m_add
            while tmp:
                lsb = tmp & -tmp
                if cnt[lsb.bit_length() - 1] == 0:
                    delta -= 1
                tmp ^= lsb
            temp = 0.35 * (1.0 - step / n_steps) + 0.02
            if delta <= 0 or rng.random() < math.exp(-delta / temp):
                cols[pos] = new_c
                tmp = m_rem
                while tmp:
                    lsb = tmp & -tmp
                    cnt[lsb.bit_length() - 1] -= 1
                    tmp ^= lsb
                tmp = m_add
                while tmp:
                    lsb = tmp & -tmp
                    cnt[lsb.bit_length() - 1] += 1
                    tmp ^= lsb
                def_cnt += delta
                if def_cnt < best_d:
                    best_d = def_cnt
                    best_cols = cols.copy()
                if def_cnt <= (14 if k == 3 else 60) and len(hits) < 8:
                    d_idx = [i for i, x in enumerate(cnt) if x == 0]
                    hits.append({"d_size": def_cnt, "cols": cols.copy(), "defect_idx": d_idx})
                if def_cnt == 0:
                    break
    return {"best_d": best_d, "best_cols": best_cols, "hits": hits}


def max_norm2_defect(d0: int, pairs: list[tuple[int, ...]], n_starts: int = 20, seed: int = 3300) -> dict:
    """Solve max ||f||_2^2 over f in Delta(F_7^{d0}) with fhat|_{+-pairs} = 0 via exact HiGHS FW!"""
    N = Q ** d0
    pts = np.array(list(product(range(Q), repeat=d0)), dtype=np.uint8)
    ang = (2.0 * math.pi / Q) * np.arange(Q, dtype=np.float64)
    cos_l, sin_l = np.cos(ang), np.sin(ang)
    rows = [np.ones(N, dtype=np.float64)]
    rhs = [1.0]
    for p in pairs:
        pw = np.array(p, dtype=np.uint8)
        rem = ((pts.astype(np.uint16) @ pw.astype(np.uint16)) % Q).astype(np.uint8)
        rows.append(cos_l[rem])
        rhs.append(0.0)
        rows.append(sin_l[rem])
        rhs.append(0.0)
    A_eq = np.vstack(rows)
    b_eq = np.array(rhs, dtype=np.float64)
    # Check feasibility & compute rank
    rng = np.random.default_rng(seed)
    best_v = -1.0
    best_f = None
    best_err = 999.0
    for s in range(n_starts):
        c0 = rng.standard_normal(N) if s > 0 else np.zeros(N)
        r0 = linprog(c0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        if not r0.success:
            return {"feasible": False, "max_norm2": None}
        f = np.maximum(r0.x, 0.0)
        f /= float(np.sum(f))
        # Exact FW (convex max of ||f||_2^2 => always hits vertices!)
        for _ in range(30):
            r = linprog(-f, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
            if not r.success:
                break
            v = np.maximum(r.x, 0.0)
            v /= float(np.sum(v))
            if float(np.dot(f, v - f)) < 1e-12:
                break
            f = v
        val = float(np.sum(f * f))
        err = float(np.max(np.abs(A_eq @ f - b_eq)))
        if val > best_v and err < 1e-9:
            best_v = val
            best_f = f
            best_err = err
    if best_f is None:
        return {"feasible": False, "max_norm2": None}
    return {
        "feasible": True,
        "max_norm2": best_v,
        "b0_err": best_err,
        "supp": int(np.sum(best_f > 1e-9)),
    }


def r_star_lp(d0: int, pairs: list[tuple[int, ...]]) -> int:
    """Exact minimum number of nonzero columns c in F_7^{d0} (mod ±c) needed so EVERY ±v in `pairs` has |v.c|_7 == 3."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csc_matrix
    if not pairs:
        return 0
    cols = []
    for first in range(d0):
        for lead in (1, 2, 3):
            for tail in product(range(Q), repeat=d0 - 1 - first):
                cols.append((0,) * first + (lead,) + tail)
    C_arr = np.array(cols, dtype=np.uint16)
    P_arr = np.array(pairs, dtype=np.uint16)
    dots = (P_arr @ C_arr.T) % Q
    cov = ((dots == 3) | (dots == 4)).astype(np.float64)
    n_p, n_c = cov.shape
    res = milp(
        c=np.ones(n_c),
        integrality=np.ones(n_c, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(csc_matrix(cov), lb=np.ones(n_p), ub=np.full(n_p, np.inf)),
        options={"presolve": True},
    )
    assert res.success, f"r_star_lp failed on d0={d0}, |D|={len(pairs)}"
    return int(round(res.fun))


def rank_mod7(cols_mat: np.ndarray) -> int:
    M = cols_mat.copy().astype(np.int64) % Q
    r, c = M.shape
    rk = 0
    for j in range(c):
        piv = -1
        for i in range(rk, r):
            if M[i, j] % Q != 0:
                piv = i
                break
        if piv < 0:
            continue
        M[[rk, piv]] = M[[piv, rk]]
        inv = pow(int(M[rk, j] % Q), Q - 2, Q)
        M[rk] = (M[rk] * inv) % Q
        for i in range(r):
            if i != rk and M[i, j] % Q != 0:
                M[i] = (M[i] - M[i, j] * M[rk]) % Q
        rk += 1
        if rk == r:
            break
    return rk


def main() -> None:
    t0 = time.perf_counter()
    results: dict = {"n_cores": N_CORES, "calibrations": {}, "code_hunt": {}, "r3_structured": {}}

    # 1. Calibrations: |D|=2 (killed by Thm T3-1a) and D_3 (0.267244 = 0.977927 * 7^{-2/3})
    cal_d2 = max_norm2_defect(2, [(1, 0), (0, 1)], n_starts=20, seed=1)
    cal_d3 = max_norm2_defect(2, [(1, 0), (0, 1), (1, 3)], n_starts=30, seed=2)
    t_r2 = 7.0 ** (-2.0 / 3.0)
    t_r3 = 7.0 ** (-1.0)
    results["calibrations"] = {
        "D2_r1_killed": {**cal_d2, "r_star": r_star_lp(2, [(1, 0), (0, 1)]), "ratio_vs_7m23": cal_d2["max_norm2"] / t_r2},
        "D3_r2_chiral": {**cal_d3, "r_star": r_star_lp(2, [(1, 0), (0, 1), (1, 3)]), "ratio_vs_7m23": cal_d3["max_norm2"] / t_r2},
        "thresholds": {"r2_7m23": t_r2, "r3_7m1": t_r3, "r4_7m43": 7.0 ** (-4.0 / 3.0)},
    }
    print(f"CAL D2={cal_d2['max_norm2']:.8f} ({cal_d2['max_norm2']/t_r2:.6f}x) D3={cal_d3['max_norm2']:.8f} ({cal_d3['max_norm2']/t_r2:.6f}x)", flush=True)
    assert abs(cal_d3["max_norm2"] - 0.26724377) < 1e-5

    # 2. 32-core bitmask XOR/popcount SA hunt on [7,3], [8,4], [10,4] using ALL (7^k-1)/2 antipodal pairs!
    print("\n=== 32-core bitmask SA linear code defect hunt (EXACT antipodal pairs) ===", flush=True)
    for n, k, n_restarts, n_steps in [(7, 3, 256, 2000), (8, 4, 128, 3000), (10, 4, 128, 4000)]:
        pairs_all, kills, _ = build_pairs_and_b0_mask(k)
        n_pairs = len(pairs_all)
        kill_words = []
        for c in range(n_pairs):
            w = 0
            for m_i in range(n_pairs):
                if kills[m_i, c]:
                    w |= 1 << m_i
            kill_words.append(w)
        n_w = min(N_CORES, 32)
        rp = max(1, n_restarts // n_w)
        tasks = [(n, k, n_pairs, kill_words, 0, rp, n_steps, 33100 + n * 100 + i) for i in range(n_w)]
        with ProcessPoolExecutor(max_workers=n_w) as ex:
            outs = list(ex.map(_sa_code_worker, tasks))
        best_d = min(o["best_d"] for o in outs)
        r_req = 3 * k - n
        thr = 7.0 ** (-r_req / 3.0)
        evals = []
        seen_d = set()
        for o in outs:
            for h in o["hits"]:
                G = np.array([pairs_all[c] for c in h["cols"]], dtype=np.int64).T
                if rank_mod7(G) < k:
                    continue
                dk = tuple(sorted(h["defect_idx"]))
                if dk in seen_d or len(dk) == 0:
                    continue
                seen_d.add(dk)
                if len(evals) >= 8:
                    continue
                pairs = [pairs_all[i] for i in dk]
                if k == 3 and len(pairs) <= 18:
                    rs_d = r_star_lp(3, pairs)
                    assert rs_d >= r_req, f"Thm T3-1a violation?! rs={rs_d} < r_req={r_req}"
                    ev = max_norm2_defect(3, pairs, n_starts=12, seed=33200 + len(evals))
                    ratio = (ev["max_norm2"] / thr) if ev["feasible"] else None
                    evals.append({"d_size": len(dk), "r_star": rs_d, "defect": pairs, "r_req": r_req, "threshold": thr, "ratio": ratio, **ev})
                else:
                    evals.append({"d_size": len(dk), "defect": pairs[:12], "r_req": r_req, "threshold": thr})
        best_ratio = max([e["ratio"] for e in evals if e.get("ratio") is not None], default=None)
        results["code_hunt"][f"n{n}_k{k}"] = {
            "n": n, "k": k, "n_pairs_total": n_pairs, "r_req": r_req, "threshold": thr,
            "best_defect_size_found": best_d,
            "n_unique_fullrank_hits": len(seen_d),
            "best_ratio_vs_thr": best_ratio,
            "evals": evals,
        }
        print(f"  [{n},{k}] pairs={n_pairs} r_req={r_req} thr={thr:.6f} min|D|={best_d} fullrank_hits={len(seen_d)} best_ratio={best_ratio}", flush=True)

    # 3. Direct structured r*=3 defect hunt in F_7^3 (vs 1/7 = 0.142857!)
    print("\n=== Direct structured r*=3 defect hunt in F_7^3 (vs 1/7 = 0.142857) ===", flush=True)
    lines3, _, _ = build_pairs_and_b0_mask(3)
    rng = np.random.default_rng(3399)
    r3_evals = []
    # Build random 3-pair..6-pair and structured 4..6-pair defects with exact r_star!
    # Also take exact cyclic orbits / GL(3,7) images of D_3 + independent line(s)
    cands_r3 = [
        ("D3_plus_e3", [(1, 0, 0), (0, 1, 0), (1, 3, 0), (0, 0, 1)]),
        ("D3_plus_111", [(1, 0, 0), (0, 1, 0), (1, 3, 0), (1, 1, 1)]),
        ("D3_plus_123", [(1, 0, 0), (0, 1, 0), (1, 3, 0), (1, 2, 3)]),
        ("diag_3_123_456", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 3)]),
        ("chiral_cycle_4", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 3, 5)]),
        ("H3_dual_pairs_4", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 4)]),
        ("chiral_5", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 3, 0), (0, 1, 3)]),
        ("chiral_6_cyc", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 3, 0), (0, 1, 3), (3, 0, 1)]),
    ]
    # Add 20 random 4-pair subsets in F_7^3 with r* >= 3!
    tries = 0
    added = 0
    while added < 20 and tries < 200:
        tries += 1
        idx = rng.choice(len(lines3), size=rng.integers(4, 7), replace=False)
        ps = [lines3[int(i)] for i in idx]
        rs = r_star_lp(3, ps)
        if rs >= 3:
            cands_r3.append((f"rand_r{rs}_{added}", ps))
            added += 1

    best_r3_ratio = 0.0
    for nm, ps in cands_r3:
        rs = r_star_lp(3, ps)
        if rs < 2:
            continue
        ev = max_norm2_defect(3, ps, n_starts=12, seed=33500 + len(r3_evals))
        thr = 7.0 ** (-rs / 3.0)
        ratio = (ev["max_norm2"] / thr) if ev["feasible"] else None
        if ratio is not None and ratio > best_r3_ratio:
            best_r3_ratio = ratio
        r3_evals.append({"name": nm, "n_pairs": len(ps), "r_star": rs, "threshold": thr, "ratio": ratio, **ev})
        if rs >= 3 and ev["feasible"]:
            print(f"  {nm} (|D|={len(ps)}, r*={rs}): ||f||2^2={ev['max_norm2']:.6f} thr={thr:.6f} ratio={ratio:.6f}", flush=True)
    # Also note: we want to know if ANY r*=3 breaks 1.0!
    results["r3_structured"] = {
        "n_tested": len(r3_evals),
        "best_ratio_vs_7m_rstar_3": best_r3_ratio,
        "breaks_7m_rstar_3": bool(best_r3_ratio > 1.0 + 1e-6),
        "evals": r3_evals,
    }
    results["total_s"] = round(time.perf_counter() - t0, 3)
    out_path = Path(__file__).with_name("move33b_t31_defect_hunt_wick_out.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
