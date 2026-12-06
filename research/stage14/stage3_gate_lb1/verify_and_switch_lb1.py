#!/usr/bin/env python3
"""Verify Gate LB-1 GPU candidates, exact |E(s)| coset spectra, and K>=4 nonlinear switching bounds."""

import json
import math
import os
import time
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26_LB = 3258840066218353.0 / 1e15
SEVEN_POW_8 = 7 ** 8
TARGET_M = WAVE26_LB ** 13  # 4,675,409.049...
TARGET_FRAC = TARGET_M / SEVEN_POW_8  # 0.8110269633...
C_LOV = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def canon_deltas_8():
    t = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 8), indexing="ij")).reshape(8, -1).T
    t = t[np.any(t != 0, axis=1)]
    first_nz = np.argmax(t != 0, axis=1)
    deltas = t[t[np.arange(len(t)), first_nz] == 1]
    assert len(deltas) == 3280
    return deltas


def gf7_rank(M):
    A = M.copy() % 7
    r, c = A.shape
    rk = 0
    for col in range(c):
        sel = None
        for rr in range(rk, r):
            if A[rr, col] != 0:
                sel = rr
                break
        if sel is None:
            continue
        A[[rk, sel]] = A[[sel, rk]]
        inv = pow(int(A[rk, col]), 5, 7)
        A[rk] = (A[rk] * inv) % 7
        for rr in range(r):
            if rr != rk and A[rr, col] != 0:
                A[rr] = (A[rr] - A[rr, col] * A[rk]) % 7
        rk += 1
    return rk


def gf7_row_basis(M):
    """Return independent rows over GF(7) generating rowspace(M)."""
    A = M.copy() % 7
    r, c = A.shape
    rk = 0
    for col in range(c):
        sel = None
        for rr in range(rk, r):
            if A[rr, col] != 0:
                sel = rr
                break
        if sel is None:
            continue
        A[[rk, sel]] = A[[sel, rk]]
        inv = pow(int(A[rk, col]), 5, 7)
        A[rk] = (A[rk] * inv) % 7
        for rr in range(r):
            if rr != rk and A[rr, col] != 0:
                A[rr] = (A[rr] - A[rr, col] * A[rk]) % 7
        rk += 1
    return A[:rk]


def exact_verify_matrix(A, deltas, u5):
    A = np.asarray(A, dtype=np.int64) % 7
    y = (deltas @ A) % 7
    is_bad = np.all((y == 0) | (y == 1) | (y == 6), axis=1)
    bad_idx = np.where(is_bad)[0]
    bad_cnt = int(len(bad_idx))
    if bad_cnt > 0:
        wts = np.sum(deltas[bad_idx] != 0, axis=1) + np.sum(y[bad_idx] != 0, axis=1)
        min_wt = int(np.min(wts))
        bad_dirs = deltas[bad_idx].tolist()
        rhs_sum = sum(C_LOV ** int(wt) for wt in wts)
    else:
        min_wt = 99
        bad_dirs = []
        rhs_sum = 0.0

    # Exact dual E_Lov over all 7^5 dual codewords
    H = np.hstack([(-A.T) % 7, np.eye(5, dtype=np.int64)]) % 7
    dual = (u5 @ H) % 7  # 16807 x 13
    lam = [1.0 + 2.0 * C_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
    w_lut = np.array([1.0, lam[1] / lam[0], lam[2] / lam[0], 0.0, 0.0, lam[2] / lam[0], lam[1] / lam[0]])
    w_prod = np.prod(w_lut[dual[1:]], axis=1)
    e_lov = float(np.sum(w_prod))
    rhs_e = (THETA_C7 ** 13 / SEVEN_POW_8 - 1.0) + (THETA_C7 ** 13 / SEVEN_POW_8) * 2.0 * rhs_sum
    poisson_err = abs(e_lov - rhs_e)
    assert poisson_err < 1e-10, f"Poisson mismatch {poisson_err}"

    nonzero_rows = int(np.sum(np.any(A != 0, axis=1)))
    nonzero_cols = int(np.sum(np.any(A != 0, axis=0)))
    return {
        "bad": bad_cnt,
        "minwt": min_wt,
        "bad_dirs": bad_dirs,
        "e_lov": e_lov,
        "rhs_sum": rhs_sum,
        "poisson_err": poisson_err,
        "rank_A": gf7_rank(A),
        "nonzero_rows": nonzero_rows,
        "nonzero_cols": nonzero_cols,
    }


def exact_shift_spectrum(A):
    """Exact |E(s)| for all 7^5 = 16,807 shifts s in F_7^5, where E(s) = {delta in {0,+-1}^8 : A*delta + s in {0,+-1}^5}."""
    d8 = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 8), indexing="ij")).reshape(8, -1).T  # 6561 x 8
    e5 = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T  # 243 x 5
    y = (d8 @ A) % 7  # 6561 x 5
    base7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    # s = e - y mod 7
    diffs = (e5[:, None, :] - y[None, :, :]) % 7  # 243 x 6561 x 5
    idx_s = (diffs @ base7).ravel()
    counts = np.bincount(idx_s, minlength=16807)
    return counts


def conflict_deltas_for_shift(d8, y8, s):
    """Return all delta in {0,+-1}^8 such that A*delta + s in {0,+-1}^5."""
    v = (y8 + s[None, :]) % 7
    ok = np.all((v == 0) | (v == 1) | (v == 6), axis=1)
    return d8[ok]


def exact_quotient_cpsat(bad_dirs, edge_deltas_dict, K, switched_disjoint=True, time_limit=15.0):
    """If rank(bad_dirs union edge_deltas) <= 5, solve exact CP-SAT MIS on 7^r * K quotient."""
    all_vecs = list(bad_dirs) + [(-np.array(d)) % 7 for d in bad_dirs]
    for lst in edge_deltas_dict.values():
        if len(lst) > 0:
            all_vecs.extend(lst.tolist())
    if len(all_vecs) == 0:
        return {"rank": 0, "status": "TRIVIAL", "frac": float(K)}
    B = gf7_row_basis(np.array(all_vecs, dtype=np.int64))
    rk = B.shape[0]
    if rk > 5:
        return {"rank": int(rk), "status": "RANK_TOO_HIGH"}

    #Wait: quotient map pi(u) in F_7^rk: choose rk pivot columns of B (B is already RREF!) -> pivot_cols = first nonzero col in each row of B
    piv_cols = [int(np.argmax(B[r] != 0)) for r in range(rk)]
    # Check: if v is in rowspace(B), v = v[piv_cols] @ B! Let's verify exactness!
    B_inv_vecs = {}
    for d in all_vecs:
        d_arr = np.array(d, dtype=np.int64) % 7
        assert np.all((d_arr[piv_cols] @ B) % 7 == d_arr), "Not in rowspace!"

    N_q = 7 ** rk
    base7 = np.array([7 ** (rk - 1 - i) for i in range(rk)], dtype=np.int64)
    u_q = np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * rk), indexing="ij")).reshape(rk, -1).T

    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{c}_{idx}") for idx in range(N_q)] for c in range(K)]

    if switched_disjoint:
        for idx in range(N_q):
            model.Add(sum(x[c][idx] for c in range(K)) <= 1)

    # Intra-color bad edges
    for bd in bad_dirs:
        bd_p = np.array(bd, dtype=np.int64)[piv_cols] % 7
        nbr = ((u_q + bd_p[None, :]) % 7) @ base7
        for c in range(K):
            for idx in range(N_q):
                nb = int(nbr[idx])
                if idx < nb:
                    model.Add(x[c][idx] + x[c][nb] <= 1)

    # Inter-color conflict edges
    for (a, b), deltas_ab in edge_deltas_dict.items():
        if len(deltas_ab) == 0:
            continue
        dp_unique = np.unique(deltas_ab[:, piv_cols] % 7, axis=0)
        for dp in dp_unique:
            nbr = ((u_q + dp[None, :]) % 7) @ base7
            for idx in range(N_q):
                nb = int(nbr[idx])
                model.Add(x[a][idx] + x[b][nb] <= 1)

    model.Maximize(sum(x[c][idx] for c in range(K) for idx in range(N_q)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 16
    st = solver.Solve(model)
    ub = solver.BestObjectiveBound() / float(N_q)
    lb = solver.ObjectiveValue() / float(N_q) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0.0
    return {
        "rank": int(rk),
        "N_q": int(N_q),
        "status": solver.StatusName(st),
        "ub_frac": float(ub),
        "lb_frac": float(lb),
    }


def lovasz_hoffman_fft_bound(bad_dirs, edge_deltas_dict, K, switched_disjoint=True):
    """Exact rigorous Lovasz-dual FFT upper bound on alpha(G)/7^8 via K(K+1)/2-parameter Hermitian Y(xi).
    Gains exactness by evaluating EVERY candidate Y on ALL 7^8 = 5,764,801 frequencies at the end!
    """
    # Collect unique delta vectors and build their frequency inner products on a fast sample (50,000 freqs) to optimize weights,
    # then verify rigorously over ALL 5,764,801 frequencies of F_7^8!
    # Wait: even better! Project bad_dirs + edge_deltas onto their GF(7) rowspace (rank r_q).
    all_vecs = list(bad_dirs)
    for lst in edge_deltas_dict.values():
        if len(lst) > 0:
            all_vecs.extend(lst.tolist())
    B = gf7_row_basis(np.array(all_vecs, dtype=np.int64))
    rk = B.shape[0]
    piv_cols = [int(np.argmax(B[r] != 0)) for r in range(rk)]
    N_freq = 7 ** rk
    # Enumerate ALL frequencies in F_7^rk! Wait: if rk <= 7 (7^7 = 823,543), full exact takes <0.5s! If rk == 8 (5.76M), batch in chunks of 500k!
    # Parameterize Y:
    # - w_bad (negative scalar for +-bad_dir edges inside each color c)
    # - w_disj (for switched_disjoint delta=0 between distinct colors a!=b)
    # - w_pair[a,b] for cross-edges between a and b (Wait: for each (a,b) split delta=0 from delta!=0 if delta=0 is present!)
    omega = np.exp(2j * np.pi / 7.0)

    # Precompute pair delta matrices in F_7^rk
    bad_q = np.array(bad_dirs, dtype=np.int64)[:, piv_cols] % 7 if len(bad_dirs) > 0 else np.zeros((0, rk), dtype=np.int64)
    pairs = []
    for (a, b), lst in sorted(edge_deltas_dict.items()):
        has_zero = bool(len(lst) > 0 and np.any(np.all(lst == 0, axis=1)))
        nz_lst = lst[np.any(lst != 0, axis=1)][:, piv_cols] % 7 if len(lst) > 0 else np.zeros((0, rk), dtype=np.int64)
        pairs.append((a, b, has_zero, nz_lst))

    # Build frequency grid (or compact sample for weight optimization when N_freq > 15k)
    if N_freq <= 15000:
        xi_opt = np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * rk), indexing="ij")).reshape(rk, -1).T
    else:
        rng = np.random.default_rng(777)
        xi_opt = rng.integers(0, 7, size=(12000, rk), dtype=np.int64)
        xi_opt[0] = 0

    def eval_bound_on_freqs(params, freqs):
        w_bad = -abs(params[0])
        w_disj = -abs(params[1]) if switched_disjoint else 0.0
        # Remaining params: for each pair, weight on delta!=0 edges (and weight on delta=0 if not switched_disjoint)
        M_f = len(freqs)
        # Build (M_f, K, K) Hermitian
        Y = np.zeros((M_f, K, K), dtype=np.complex128)
        if len(bad_q) > 0:
            # 2 * sum cos(2pi * freqs . bd / 7)
            ph = 2.0 * np.sum(np.cos(2.0 * np.pi * ((freqs @ bad_q.T) % 7) / 7.0), axis=1)
            for c in range(K):
                Y[:, c, c] = w_bad * ph
        idx_p = 2
        for (a, b, has_zero, nz_lst) in pairs:
            w_nz = -abs(params[idx_p]); idx_p += 1
            w_z = w_disj if switched_disjoint else (-abs(params[idx_p]) if has_zero else 0.0)
            if not switched_disjoint and has_zero:
                idx_p += 1
            sym_ab = np.full(M_f, w_z, dtype=np.complex128)
            if len(nz_lst) > 0:
                ph_ab = np.sum(omega ** ((freqs @ nz_lst.T) % 7), axis=1)
                sym_ab += w_nz * ph_ab
            Y[:, a, b] = sym_ab
            Y[:, b, a] = np.conj(sym_ab)

        # Zero-frequency block needs + 1_K 1_K^T
        is_zero = np.all(freqs == 0, axis=1)
        if np.any(is_zero):
            Y[is_zero] += 1.0
        # Eigvals
        eigs = np.linalg.eigvalsh(Y)
        return float(np.max(eigs[:, -1]))

    n_extra = len(pairs) if switched_disjoint else sum(1 + (1 if hz else 0) for _, _, hz, _ in pairs)
    x0 = np.full(2 + n_extra, 0.25)
    x0[0] = 1.0 / (2.0 * (1.0 + math.cos(math.pi / 7.0)))
    res = minimize(lambda p: eval_bound_on_freqs(p, xi_opt), x0, method="Powell", options={"maxfev": 150, "ftol": 1e-3})
    best_p = res.x

    # Exact verification over ALL 7^rk frequencies in chunks!
    max_eig = -1e9
    dims = [np.arange(7, dtype=np.int64)] * rk
    # Iterate in chunks over outer coordinate if N_freq > 150k
    if N_freq <= 15000:
        max_eig = eval_bound_on_freqs(best_p, xi_opt)
    else:
        grid_tail = np.array(np.meshgrid(*dims[2:], indexing="ij")).reshape(rk - 2, -1).T
        for a0 in range(7):
            for a1 in range(7):
                c0 = np.full((len(grid_tail), 1), a0, dtype=np.int64)
                c1 = np.full((len(grid_tail), 1), a1, dtype=np.int64)
                chunk = np.hstack([c0, c1, grid_tail])
                val = eval_bound_on_freqs(best_p, chunk)
                if val > max_eig:
                    max_eig = val
    return {"rank": int(rk), "hoffman_lovasz_ub_frac": float(max_eig)}


def find_best_shift_cliques(E_s, K_list):
    """Greedy + multi-start search for K distinct shifts in F_7^5 (with s_0 = 0) minimizing pairwise sum |E(s_a - s_b)|."""
    base7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    # Decode shift idx -> vector in F_7^5
    all_s = np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T
    order = np.argsort(E_s[1:]) + 1
    top_pool = order[:40].tolist()  # top 40 lowest-conflict nonzero shifts

    def sub_idx(a, b):
        va = all_s[a]
        vb = all_s[b]
        return int(((va - vb) % 7) @ base7)

    results = {}
    for K in K_list:
        best_sum = 10 ** 9
        best_clq = None
        for seed in top_pool[:15]:
            clq = [0, seed]
            while len(clq) < K:
                best_nxt, best_add = None, 10 ** 9
                for cand in order[:120]:
                    if cand in clq:
                        continue
                    add_e = sum(int(E_s[sub_idx(cand, prev)]) for prev in clq)
                    if add_e < best_add:
                        best_add = add_e
                        best_nxt = int(cand)
                clq.append(best_nxt)
            tot_e = sum(int(E_s[sub_idx(clq[i], clq[j])]) for i in range(K) for j in range(i + 1, K))
            if tot_e < best_sum:
                best_sum = tot_e
                best_clq = clq
        pair_e = [int(E_s[sub_idx(best_clq[i], best_clq[j])]) for i in range(K) for j in range(i + 1, K)]
        results[K] = {
            "shifts": [all_s[idx].tolist() for idx in best_clq],
            "pairwise_E": pair_e,
            "sum_pairwise_E": best_sum,
            "min_pairwise_E": min(pair_e),
        }
    return results


def main():
    t0 = time.time()
    dir_path = os.path.dirname(os.path.abspath(__file__))
    cand_path = os.path.join(dir_path, "gpu_candidates.json")
    with open(cand_path) as f:
        gpu_data = json.load(f)

    deltas = canon_deltas_8()
    u5 = np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T
    d8_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 8), indexing="ij")).reshape(8, -1).T

    verified = []
    for idx, c in enumerate(gpu_data["candidates"]):
        v = exact_verify_matrix(c["A"], deltas, u5)
        entry = {
            "idx": idx,
            "block": c["block"],
            "seed_group": c["seed_group"],
            "A": c["A"],
            **v,
        }
        verified.append(entry)

    zero_bad = [v for v in verified if v["bad"] == 0]
    nondeg_bad1 = [v for v in verified if v["bad"] == 1 and v["minwt"] >= 2]
    print(f"[VERIFIED] total={len(verified)} zero_bad={len(zero_bad)} nondeg_bad1={len(nondeg_bad1)} best_bad={verified[0]['bad']} minwt={verified[0]['minwt']} e_lov={verified[0]['e_lov']:.8f}")

    breakthrough = None
    coset_results = []
    if len(zero_bad) > 0:
        breakthrough = "EXACT_13_8_ZERO_BAD"
        print("!!! BREAKTHROUGH: |B_bad| == 0 FOUND !!!")
    else:
        # Test exact coset conflict spectrum on top 10 lowest-bad / lowest-elov non-degenerate candidates (plus best overall)
        nondeg_cands = [v for v in verified if v["minwt"] >= 2]
        test_list = nondeg_cands[:8]
        if len(test_list) == 0:
            test_list = verified[:5]

        for v in test_list:
            A = np.array(v["A"], dtype=np.int64) % 7
            E_s = exact_shift_spectrum(A)
            assert int(E_s[0]) == 2 * v["bad"] + 1
            min_s_e = int(np.min(E_s[1:]))
            zero_cosets = int(np.sum(E_s[1:] == 0))
            if v["bad"] == 1 and zero_cosets > 0:
                breakthrough = "ZERO_CONFLICT_COSET_IN_BAD1"
                print(f"!!! BREAKTHROUGH: zero-conflict coset in bad=1 matrix idx={v['idx']} !!!")

            y8 = (d8_full @ A) % 7
            clqs = find_best_shift_cliques(E_s, [2, 3, 4, 5, 6, 7])
            # Analyze full K-color switching for top candidate(s) (especially lowest min_s_e and lowest e_lov)
            v["min_shift_E"] = min_s_e
            v["zero_conflict_cosets"] = zero_cosets
            v["cliques"] = clqs
            coset_results.append(v)

        # Sort by min_shift_E, then e_lov, and run deep K=2..7 spectral + quotient CP-SAT switching on top 2!
        coset_results.sort(key=lambda x: (x["bad"], x["min_shift_E"], x["e_lov"]))
        for rank_i, v in enumerate(coset_results[:2]):
            A = np.array(v["A"], dtype=np.int64) % 7
            y8 = (d8_full @ A) % 7
            sw_analysis = {}
            for K in [2, 3, 4, 5, 6, 7]:
                shifts = [np.array(s, dtype=np.int64) for s in v["cliques"][K]["shifts"]]
                edge_dict = {}
                for a in range(K):
                    for b in range(a + 1, K):
                        edge_dict[(a, b)] = conflict_deltas_for_shift(d8_full, y8, (shifts[b] - shifts[a]) % 7)
                # Run exact FFT Lovasz-Hoffman UB BOTH with switched_disjoint=True (SwitchedAffineCode) & False (FiberGaugeCode)
                ub_sw = lovasz_hoffman_fft_bound(v["bad_dirs"], edge_dict, K, switched_disjoint=True)
                ub_fg = lovasz_hoffman_fft_bound(v["bad_dirs"], edge_dict, K, switched_disjoint=False)
                # Run CP-SAT exact quotient if rank <= 5
                cp_sw = exact_quotient_cpsat(v["bad_dirs"], edge_dict, K, switched_disjoint=True, time_limit=10.0) if ub_sw["rank"] <= 5 else {"status": f"rk={ub_sw['rank']}"}
                cp_fg = exact_quotient_cpsat(v["bad_dirs"], edge_dict, K, switched_disjoint=False, time_limit=10.0) if ub_fg["rank"] <= 5 else {"status": f"rk={ub_fg['rank']}"}
                sw_analysis[K] = {
                    "sum_pairwise_E": v["cliques"][K]["sum_pairwise_E"],
                    "min_pairwise_E": v["cliques"][K]["min_pairwise_E"],
                    "switched_ub": ub_sw,
                    "fiber_ub": ub_fg,
                    "cpsat_sw": cp_sw,
                    "cpsat_fg": cp_fg,
                }
                print(
                    f"[Cand {rank_i} bad={v['bad']} minwt={v['minwt']} minE={v['min_shift_E']}] K={K}: "
                    f"sw_UB={ub_sw['hoffman_lovasz_ub_frac']:.5f} (rk={ub_sw['rank']}), "
                    f"fg_UB={ub_fg['hoffman_lovasz_ub_frac']:.5f} (target>{TARGET_FRAC:.5f})"
                )
            v["switching_analysis"] = sw_analysis

    summary = {
        "gpu_elapsed_s": gpu_data["elapsed_s"],
        "gpu_total_moves": gpu_data["total_moves"],
        "target_frac": TARGET_FRAC,
        "target_m": TARGET_M,
        "breakthrough": breakthrough,
        "num_verified": len(verified),
        "num_zero_bad": len(zero_bad),
        "num_nondeg_bad1": len(nondeg_bad1),
        "best_by_seed_group": {
            sg: min(
                [v for v in verified if v["seed_group"] == sg],
                key=lambda x: (x["bad"], x["e_lov"]),
                default=None,
            )
            for sg in ["random", "elliptic_ag", "modular_hyperbolic", "a12_plus_r8"]
        },
        "deep_candidates": coset_results[:2],
        "top_verified_preview": [
            {k: v[k] for k in ["idx", "block", "seed_group", "bad", "minwt", "e_lov", "rank_A", "nonzero_rows", "nonzero_cols", "min_shift_E", "zero_conflict_cosets"] if k in v}
            for v in coset_results
        ],
        "verify_time_s": round(time.time() - t0, 3),
    }

    out_json = os.path.join(dir_path, "gate_lb1_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"[SAVED] {out_json} in {summary['verify_time_s']}s (breakthrough={breakthrough})")


if __name__ == "__main__":
    main()
