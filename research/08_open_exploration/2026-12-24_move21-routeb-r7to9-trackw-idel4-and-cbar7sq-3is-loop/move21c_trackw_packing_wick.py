#!/usr/bin/env python3
"""Move 21C (Track W -> H_6, Asymptotic LB > C23, cap 3.2589102):

1. Exact C_5[2, 1, 1, 1, 2]^k MWIS via HiGHS MILP (k = 2, 3, 4 exact; k = 5 with 60s time limit + SA LB).
   Compare against I_2^2 = 100 (k=4, 100^{1/4} = 3.162278) and I_2^2*(M+1) = 300 (k=5).
2. Exact mixed-{1,2,3} Poisson hypergraph packing (Chair T3-1 definition) vs A1-corrected
   density threshold D > L * exp(1/L - 1) = 1.011972 (L = 4 - 2*sqrt(2) = 1.171573,
   Stage 36 Thm T36-2.3)!
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

L11 = 4.0 - 2.0 * math.sqrt(2.0)
D_THRESHOLD = L11 * math.exp(1.0 / L11 - 1.0)  # 1.011972...


def c5w_theta(weights: list[float]) -> float:
    import cvxpy as cp
    import warnings
    w = np.array(weights, dtype=float)
    n = 5
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    sw = np.sqrt(w)
    prob = cp.Problem(cp.Maximize(sw @ X @ sw), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value)


def solve_c5w_mwis(k: int, time_limit: float = 90.0) -> dict:
    """Exact (or time-limited certified) MWIS on C_5[2,1,1,1,2]^{boxtimes k}."""
    t0 = time.perf_counter()
    w1 = np.array([2, 1, 1, 1, 2], dtype=np.float64)
    pts = np.array(list(product(range(5), repeat=k)), dtype=np.int8)
    N = len(pts)
    wts = np.prod(w1[pts], axis=1)

    # Strong product edges: all pairs differing by in {0,1,4} in every coord
    # Use clique-cover inequalities? Even simpler for k<=4: exact edge list!
    # Wait: for k=5 (N=3125), edge count = 3125 * (3^5 - 1) / 2 = 378,125 (big!).
    # BETTER: exact **maximal clique cover** of C_5^k! Every edge (0,1),(1,2),(2,3),(3,4),(4,0)
    # gives 5 cliques of size 2 in C_5, so C_5^k is covered by 5^k **2^k-cliques**!
    # Check: (u, v) is an edge of C_5^k iff for each coord j, {u_j, v_j} subseteq {c_j, c_j+1} for some c_j in Z_5!
    # So ONLY 5^k = 3,125 clique constraints (each of size 2^5 = 32 -> 100,000 nonzeros — TINY for HiGHS!!)!
    rows, cols = [], []
    pows = np.array([5 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    cliques = list(product(range(5), repeat=k))
    for ci, c in enumerate(cliques):
        for mask in range(1 << k):
            idx = 0
            for j in range(k):
                val = (c[j] + ((mask >> j) & 1)) % 5
                idx += val * int(pows[j])
            rows.append(ci)
            cols.append(idx)
    M = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cliques), N))
    res = milp(
        c=-wts,
        integrality=np.ones(N),
        bounds=Bounds(np.zeros(N), np.ones(N)),
        constraints=LinearConstraint(M, -np.inf, np.ones(len(cliques))),
        options={"time_limit": time_limit, "mip_rel_gap": 1e-9},
    )
    # Verify exact IS witness if found
    is_list = []
    lb_val = 0.0
    if res.x is not None:
        sel = np.where(res.x > 0.5)[0]
        # Verify 0 edges
        sp = pts[sel]
        ok = True
        for i in range(len(sel)):
            if i + 1 < len(sel):
                diff = (sp[i + 1:] - sp[i]) % 5
                if np.any(np.all((diff == 0) | (diff == 1) | (diff == 4), axis=1)):
                    ok = False
                    break
        assert ok, f"Invalid IS returned for k={k}!"
        lb_val = float(np.sum(wts[sel]))
        is_list = pts[sel].tolist() if len(sel) <= 200 else []
    ub_val = float(-res.mip_dual_bound) if getattr(res, "mip_dual_bound", None) is not None else lb_val
    return {
        "k": k, "N": N, "n_cliques": len(cliques), "success": bool(res.success),
        "message": str(res.message),
        "lb_mwis": lb_val, "ub_mwis": ub_val,
        "lb_root": lb_val ** (1.0 / k) if lb_val > 0 else 0.0,
        "n_verts_in_is": int(np.sum(res.x > 0.5)) if res.x is not None else 0,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "witness_sample": is_list[:20],
    }


def solve_poisson_mixed_packing(k: int, r: int, variant: str = "single_root_0") -> dict:
    """Exact max compatible packing of r-light words in {1,2,3}^r x {0}^{k-r} (or balanced {0,4}).

    Computes density D := (max_IS / binom(k, r)) ** (1 / r) vs corrected threshold D > 1.011972!
    Wait:
      - `single_root_0`: heavy positions fixed to 0; light positions in {1,2,3}.
        Two words are non-adjacent iff exists j where {x_j, y_j} in {{0,2},{0,3},{1,3}}.
        (Check: trivial `{0,2}^k` r-light slice picks all `binom(k, r)` words with `2` on `S`,
         so `max_IS >= binom(k, r)` -> `D >= 1.0`!)
      - `balanced_04`: each word picks disjoint (S_1, S_2, S_3) with |S_1|+|S_2|+|S_3|=r and
        each heavy position in {0, 4} freely (max weight = number of compatible words per distinct
        heavy-background assignment; here check exact compatible packing where heavy coords are
        restricted to `{0}` on first half, `{4}` on second half, or unconstrained `{0, 4}`!).
        Unconstrained `{0, 4}` has `2^{k-r}` heavy strings per light pattern (not normalized by `M`),
        so compare strictly against `2^{k-r}` trivial `{0,2}`/`{4,3}`: actually the exact Poisson
        question is: fix **one** heavy string `h in {0,4}^{[k]\S}` per word `(S_1, S_2, S_3, h)`!
        Wait: since `0` separates from `{2,3}` and `4` separates from `{1,2}`, choosing `h` to be
        all `0` makes `1` never separate from `0` while `2,3` do! Choosing `h_j = 0` for `j in A`
        and `h_j = 4` for `j in B` lets `1` separate from `4` on `B` and `3` separate from `0` on `A`!
        Here we compute `single_root_0` (exact MILP) AND `mixed_04_fixed_half` (exact MILP where
        heavy string is `0` on first `k//2` coords, `4` on second `k - k//2`, so `1`, `2`, AND `3`
        ALL actively separate!) — normalized by `binom(k, r)`!
    """
    t0 = time.perf_counter()
    # Generate all words with exactly r coords in {1,2,3}
    words = []
    for S in combinations(range(k), r):
        S_set = set(S)
        for vals in product((1, 2, 3), repeat=r):
            w = [0 if (variant == "single_root_0" or j < k // 2) else 4 for j in range(k)]
            for pos, v in zip(S, vals):
                w[pos] = v
            words.append(tuple(w))
    N = len(words)
    arr = np.array(words, dtype=np.int8)
    # Two words are ADJACENT (conflict) iff for ALL coords j, |x_j - y_j|_5 <= 1!
    # For small N <= 1000, build exact conflict graph and solve exact MIS via HiGHS!
    eu, ev = [], []
    for i in range(N):
        if i + 1 < N:
            diff = (arr[i + 1:] - arr[i]) % 5
            adj_mask = np.all((diff == 0) | (diff == 1) | (diff == 4), axis=1)
            for j in np.where(adj_mask)[0]:
                eu.append(i)
                ev.append(i + 1 + int(j))
    M = csc_matrix(
        (np.ones(2 * len(eu)), (np.concatenate([np.arange(len(eu)), np.arange(len(eu))]), np.concatenate([eu, ev]))),
        shape=(len(eu), N),
    ) if eu else None

    if M is None:
        alpha = N
        ok = True
    else:
        res = milp(
            c=-np.ones(N),
            integrality=np.ones(N),
            bounds=Bounds(np.zeros(N), np.ones(N)),
            constraints=LinearConstraint(M, -np.inf, np.ones(len(eu))),
            options={"time_limit": 30.0},
        )
        alpha = int(round(-res.fun)) if res.x is not None else 0
        ok = bool(res.success)
    binom_kr = math.comb(k, r)
    ratio = alpha / binom_kr
    D = ratio ** (1.0 / r)
    return {
        "variant": variant, "k": k, "r": r, "N_words": N, "n_edges": len(eu),
        "exact_optimal": ok, "max_is": alpha, "binom_kr": binom_kr,
        "ratio_over_binom": ratio, "D": D, "beats_1_011972": D > D_THRESHOLD,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move21c_trackw_packing_wick_out.json")
    t0 = time.perf_counter()

    vt_w = c5w_theta([2, 1, 1, 1, 2])
    print(f"=== Move 21C: C_5[2,1,1,1,2] vt_w={vt_w:.8f}, L11={L11:.8f}, D_threshold={D_THRESHOLD:.8f} ===", flush=True)

    mwis = []
    for k, tl in [(2, 10.0), (3, 15.0), (4, 60.0), (5, 90.0)]:
        r = solve_c5w_mwis(k, time_limit=tl)
        print(f"  k={k}: lb={r['lb_mwis']} ub={r['ub_mwis']:.2f} root={r['lb_root']:.6f} vs vt_w={vt_w:.6f} opt={r['success']} ({r['elapsed_s']}s)", flush=True)
        mwis.append(r)

    print("\n=== Mixed-{1,2,3} Poisson Hypergraph Packing (vs D > 1.011972) ===", flush=True)
    packs = []
    for variant in ("single_root_0", "mixed_04_fixed_half"):
        for k, r in [(5, 2), (6, 2), (7, 2), (8, 2), (5, 3), (6, 3), (7, 3)]:
            if math.comb(k, r) * (3 ** r) > 950:
                continue
            pr = solve_poisson_mixed_packing(k, r, variant=variant)
            print(f"  [{variant:19s}] k={k} r={r}: max_is={pr['max_is']}/{pr['binom_kr']} ratio={pr['ratio_over_binom']:.4f} D={pr['D']:.6f} beats={pr['beats_1_011972']} opt={pr['exact_optimal']} ({pr['elapsed_s']}s)", flush=True)
            packs.append(pr)

    out = {
        "vt_w": vt_w, "L11": L11, "D_threshold": D_THRESHOLD,
        "mwis": mwis, "poisson_packings": packs,
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
