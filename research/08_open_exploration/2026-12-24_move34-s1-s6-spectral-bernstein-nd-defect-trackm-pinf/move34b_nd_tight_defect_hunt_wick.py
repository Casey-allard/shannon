#!/usr/bin/env python3
r"""Move 34B (32-core wick — T3-1 Dual-Space n*(D)-Tight Defect Hunt):
  Optimizes (n_miss(D^c), max ||f||_2^2) directly via uint64 bitset XOR/popcount
  coverage tables to maximize:
      Delta_break(D) := log_q(max ||f||_2^2) + (e*k - n*(D)) / e
  Breaking Move 33B's min-|D| bias!
  Targets:
    - Controls (Disproof T3-1w): C5_D3 (1.291796x, n*=3), D_hex (1.232759x, n*=4)
    - Realizable C_5 (e=2): [5,3], [6,4], [8,5]
    - Realizable C_7 (e=3): [6,3], [7,3], [8,4], [9,4], [10,4]
  (For [n,k] code S with columns c_1..c_n in F_q^k, D(S) = antipodal pairs v not
   hit by any c_j via |v.c_j|_q == e, so n*(D(S)) <= n automatically!)
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

N_CORES = max(1, os.cpu_count() or 1)


def antipodal_pairs(q: int, k: int) -> np.ndarray:
    e = (q - 1) // 2
    out = []
    for v in itertools.product(range(q), repeat=k):
        if not any(v):
            continue
        fn = next(x for x in v if x != 0)
        if fn <= e:
            out.append(v)
    return np.array(out, dtype=np.int16)


def build_hit_bitset(q: int, k: int) -> tuple[np.ndarray, np.ndarray, int]:
    """Return (pairs, masks_u64 [n_pairs, n_words], n_words)."""
    e = (q - 1) // 2
    pairs = antipodal_pairs(q, k)
    npairs = len(pairs)
    nwords = (npairs + 63) // 64
    # hit[i, j] = (lee(pairs[i] . pairs[j]) == e)
    dots = (pairs.astype(np.int32) @ pairs.astype(np.int32).T) % q
    lee = np.minimum(dots, q - dots)
    hit = (lee == e)
    masks = np.zeros((npairs, nwords), dtype=np.uint64)
    for j in range(npairs):
        idx = np.nonzero(hit[:, j])[0]
        for i in idx:
            masks[j, i >> 6] |= np.uint64(1) << np.uint64(i & 63)
    return pairs, masks, nwords


def covered_indices_from_cols(cols_idx: list[int], masks: np.ndarray, npairs: int) -> tuple[np.ndarray, np.ndarray]:
    """Returns (covered_bool, uncovered_D_idx) via uint64 bitwise OR."""
    nwords = masks.shape[1]
    u = np.zeros(nwords, dtype=np.uint64)
    for c in cols_idx:
        u |= masks[c]
    cov = np.zeros(npairs, dtype=bool)
    for i in range(npairs):
        if (u[i >> 6] >> np.uint64(i & 63)) & np.uint64(1):
            cov[i] = True
    return cov, np.nonzero(~cov)[0]


def max_l2_sq_defect_fast(q: int, k: int, D_pairs: np.ndarray, n_restarts: int = 16, seed: int = 0) -> dict:
    """Fast multi-start Frank-Wolfe convex-quadratic maximization of ||f||_2^2 on Delta(F_q^k) cap {fhat|_D = 0}."""
    N = q ** k
    coords = np.array(list(itertools.product(range(q), repeat=k)), dtype=np.int16)
    rows = [np.ones(N, dtype=np.float64)]
    rhs = [1.0]
    if len(D_pairs) > 0:
        ang = (2.0 * math.pi / q) * (D_pairs.astype(np.float64) @ coords.astype(np.float64).T)
        rows.append(np.cos(ang))
        rows.append(np.sin(ang))
        rhs.extend([0.0] * (2 * len(D_pairs)))
    C = np.vstack(rows)
    b = np.array(rhs, dtype=np.float64)
    rng = np.random.default_rng(seed)
    best_val = -1.0
    best_f = None
    for _ in range(n_restarts):
        c0 = rng.standard_normal(N)
        lp = linprog(c0, A_eq=C, b_eq=b, bounds=(0.0, 1.0), method="highs")
        if not lp.success:
            continue
        f = np.clip(lp.x, 0.0, 1.0)
        f /= f.sum()
        for _ in range(25):
            lp2 = linprog(-2.0 * f, A_eq=C, b_eq=b, bounds=(0.0, 1.0), method="highs")
            if not lp2.success:
                break
            fn = np.clip(lp2.x, 0.0, 1.0)
            fn /= fn.sum()
            v_old = float(np.sum(f * f))
            v_new = float(np.sum(fn * fn))
            if v_new > v_old + 1e-12:
                f = fn
            else:
                break
        v = float(np.sum(f * f))
        if v > best_val:
            best_val = v
            best_f = f
    if best_f is None:
        return {"ok": False, "max_l2_sq": 0.0}
    b0_err = float(np.max(np.abs(C @ best_f - b)))
    supp_idx = np.nonzero(best_f > 1e-9)[0]
    return {
        "ok": True,
        "max_l2_sq": best_val,
        "b0_err": b0_err,
        "n_supp": int(len(supp_idx)),
        "supp": coords[supp_idx].tolist(),
        "weights": best_f[supp_idx].tolist(),
    }


def _sa_code_worker(args: tuple) -> dict:
    q, k, n_cols, n_steps, seed, exact_mode = args
    e = (q - 1) // 2
    pairs, masks, nwords = build_hit_bitset(q, k)
    npairs = len(pairs)
    rng = np.random.default_rng(seed)

    # Start with standard basis + random distinct columns (always full rank k if possible)
    # Identify standard basis indices
    std_idx = []
    for j in range(k):
        v = [0] * k; v[j] = 1
        idx = int(np.nonzero(np.all(pairs == v, axis=1))[0][0])
        std_idx.append(idx)

    cols = list(std_idx)
    while len(cols) < n_cols:
        c = int(rng.integers(0, npairs))
        if c not in cols:
            cols.append(c)

    # Two-objective strategy: first diversify D(S) toward SMALL-but-n*(D)-tight sets
    # (specifically: maximize non-linear overlap, high redundancy, low max-degree, AND directly evaluate LP!)
    seen_D = set()
    best = {"ratio": -1.0, "delta_break": -1e9, "cols": [], "D_size": -1, "max_l2_sq": 0.0}
    def eval_cols(cl: list[int], n_restarts: int = 10):
        nonlocal best
        cov, d_idx = covered_indices_from_cols(cl, masks, npairs)
        key = d_idx.tobytes()
        if key in seen_D:
            return None
        seen_D.add(key)
        # Check matrix rank mod q
        mat = pairs[cl] % q
        # Simple Gaussian elimination mod q
        A = mat.copy().astype(np.int64)
        rank = 0
        for col_j in range(k):
            piv = -1
            for r in range(rank, len(cl)):
                if A[r, col_j] % q != 0:
                    piv = r; break
            if piv == -1:
                continue
            A[[rank, piv]] = A[[piv, rank]]
            inv = pow(int(A[rank, col_j]) % q, q - 2, q)
            A[rank] = (A[rank] * inv) % q
            for r in range(len(cl)):
                if r != rank and A[r, col_j] % q != 0:
                    f = int(A[r, col_j])
                    A[r] = (A[r] - f * A[rank]) % q
            rank += 1
        if rank < k:
            return None
        r_real = e * k - n_cols
        thresh = q ** (-r_real / e)
        D_p = pairs[d_idx]
        # Skip trivially huge D where ||f||_2^2 is tiny? No — dual-space hunt evaluates diverse D!
        # Wait: for large k=4 (N=2401), LP with 2401 vars and 2*|D| rows is slow if |D| > 200!
        # Filter only if |D| > 150 (can't break tight threshold if too constrained; check both small and medium D).
        max_D_eval = 90 if (q ** k > 500) else 250
        if len(D_p) > max_D_eval:
            return None
        res = max_l2_sq_defect_fast(q, k, D_p, n_restarts=n_restarts, seed=int(rng.integers(0, 1 << 30)))
        if not res["ok"]:
            return None
        ratio = res["max_l2_sq"] / thresh
        delta_br = math.log(res["max_l2_sq"]) / math.log(q) + r_real / e
        if delta_br > best["delta_break"]:
            best = {
                "ratio": ratio,
                "delta_break": delta_br,
                "max_l2_sq": res["max_l2_sq"],
                "thresh": thresh,
                "r_real": r_real,
                "D_size": int(len(d_idx)),
                "cols": pairs[cl].tolist(),
                "D_pairs": D_p.tolist(),
                "b0_err": res["b0_err"],
                "n_supp": res["n_supp"],
                "supp": res["supp"],
                "weights": res["weights"],
            }
        return ratio

    # Heuristic target: maximize |D|? NO, wait: max ||f||_2^2 is MONOTONICALLY DECREASING as D grows!
    # So we want SMALL |D| (large coverage) for a fixed n_cols — i.e. n*(D)-TIGHT!
    # Wait: ALSO test codes with structured sub-coverings (e.g. shared hyperplane / double-hit columns)!
    cur_cols = list(cols)
    _, cur_d = covered_indices_from_cols(cur_cols, masks, npairs)
    cur_score = len(cur_d)
    for step in range(n_steps):
        pos = int(rng.integers(0, n_cols))
        old = cur_cols[pos]
        cand = int(rng.integers(0, npairs))
        if cand in cur_cols:
            continue
        cur_cols[pos] = cand
        _, nd = covered_indices_from_cols(cur_cols, masks, npairs)
        ns = len(nd)
        # Accept smaller |D| eagerly, occasionally accept slightly larger |D| to diversify
        if ns <= cur_score or rng.random() < math.exp(-(ns - cur_score) / max(1.0, 4.0 * (1.0 - step / n_steps))):
            cur_score = ns
            if step % 3 == 0 or ns <= (10 if q == 5 else 25):
                eval_cols(cur_cols, n_restarts=8 if (q ** k <= 500) else 4)
        else:
            cur_cols[pos] = old

    # Also evaluate final + a few random small-D codes
    eval_cols(cur_cols, n_restarts=16 if (q ** k <= 500) else 6)
    return {"best": best, "n_eval_distinct_D": len(seen_D)}


def run_target(q: int, k: int, n_cols: int, n_workers: int, n_steps: int) -> dict:
    t0 = time.perf_counter()
    tasks = [(q, k, n_cols, n_steps, 34200 + 1000 * q + 100 * n_cols + 17 * k + i, False) for i in range(n_workers)]
    with ProcessPoolExecutor(max_workers=min(N_CORES, n_workers)) as ex:
        outs = list(ex.map(_sa_code_worker, tasks))
    best = max((o["best"] for o in outs), key=lambda b: b["delta_break"])
    tot_D = sum(o["n_eval_distinct_D"] for o in outs)
    print(
        f"  [C_{q} [{n_cols},{k}]] r_real={best.get('r_real')} |D|={best['D_size']} "
        f"max_l2={best['max_l2_sq']:.8f} ratio={best['ratio']:.6f} "
        f"Delta_break={best['delta_break']:+.6f} n_D={tot_D} ({time.perf_counter()-t0:.1f}s)",
        flush=True,
    )
    return {
        "q": q, "k": k, "n_cols": n_cols, "n_workers": n_workers,
        "total_distinct_D_evaluated": tot_D,
        "best": best,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t0 = time.perf_counter()
    print(f"Move 34B starting on {N_CORES} cores...", flush=True)

    # Disproof T3-1w exact controls
    c5_d3 = max_l2_sq_defect_fast(5, 2, np.array([(1,0),(0,1),(1,4)], dtype=np.int16), n_restarts=30, seed=1)
    d_hex = max_l2_sq_defect_fast(7, 2, np.array([(1,0),(2,0),(0,1),(0,2),(1,1),(2,2)], dtype=np.int16), n_restarts=30, seed=2)
    controls = {
        "C5_D3": {"max_l2_sq": c5_d3["max_l2_sq"], "ratio_vs_5m1": c5_d3["max_l2_sq"] * 5.0, "b0_err": c5_d3["b0_err"]},
        "D_hex": {"max_l2_sq": d_hex["max_l2_sq"], "ratio_vs_7m1": d_hex["max_l2_sq"] * 7.0, "b0_err": d_hex["b0_err"]},
    }
    print(f"  [Controls] C5_D3={controls['C5_D3']['ratio_vs_5m1']:.6f}x D_hex={controls['D_hex']['ratio_vs_7m1']:.6f}x", flush=True)

    # Realizable dual-space n*(D)-tight hunts
    targets = [
        # C_5 sanity (e=2, r_real = 2k - n)
        (5, 3, 5, 32, 300),  # r_real=1, thresh=5^{-1/2}=0.447214
        (5, 4, 6, 32, 160),  # r_real=2, thresh=5^{-1}=0.200000
        (5, 4, 7, 32, 160),  # r_real=1, thresh=5^{-1/2}=0.447214
        # C_7 (e=3, r_real = 3k - n)
        (7, 3, 6, 32, 300),  # r_real=3, thresh=1/7=0.142857
        (7, 3, 7, 32, 300),  # r_real=2, thresh=7^{-2/3}=0.273276
        (7, 4, 8, 32, 80),   # r_real=4, thresh=7^{-4/3}=0.074680
        (7, 4, 9, 32, 80),   # r_real=3, thresh=1/7=0.142857
        (7, 4, 10, 32, 80),  # r_real=2, thresh=7^{-2/3}=0.273276
    ]
    results = {}
    for q, k, nc, nw, ns in targets:
        results[f"C{q}_n{nc}_k{k}"] = run_target(q, k, nc, nw, ns)

    out = {
        "n_cores": N_CORES,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "controls": controls,
        "targets": results,
        "any_break_C5": any(v["best"]["delta_break"] > 1e-6 for k, v in results.items() if k.startswith("C5_")),
        "any_break_C7": any(v["best"]["delta_break"] > 1e-6 for k, v in results.items() if k.startswith("C7_")),
    }
    out_path = Path(__file__).with_name("move34b_nd_tight_defect_hunt_wick_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE Move 34B in {out['elapsed_s']}s any_C5={out['any_break_C5']} any_C7={out['any_break_C7']}", flush=True)


if __name__ == "__main__":
    main()
