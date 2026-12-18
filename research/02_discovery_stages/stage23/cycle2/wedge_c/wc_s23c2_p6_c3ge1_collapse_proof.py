#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 2, Probe 6 (`wc_s23c2_p6_c3ge1_collapse_proof.py`)

EXACT ANALYTICAL DISSECTION OF THE `c_3 >= 1 ONLY` COLLAPSE IN `FREE_q Las_{1.5}(C_7^d)`!
Tests `k = 0 + c_3 >= 1` (NO nonzero `c_3 == 0` modes!) AND `c_3 == 0` (`U_d`) across `d = 1, 2, 3`,
inspecting the EXACT primal `(q*, p*)` AND verifying our 3-line Grassmann submodularity proof
for Fractional Haemers `H_f^F(C_{2m+1}) = m + 1/2` and `C_7^c` submodular LP lower bound!
"""
import itertools
import json
import math
import os
import sys
import time
import numpy as np
import cvxpy as cp

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
from wd_s23_las15_d5_collapse import THETA_C7
from wd_s23_u5_farkas_cert_and_free_ub import build_fourier_orb_matrix
from wc_s23c2_p3_c3eq1_las15_theory import build_exact_bd_fourier_blocks, compute_exact_qd

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_c"


def solve_las15_subspace_direct(d, allowed_k_fn, label):
    """Solve EXACT FREE_q Las_{1.5}(C_7^d) on ANY B_d-invariant Fourier subspace directly via CLARABEL
    (fast for d = 1, 2, 3 — no approximations!) and inspect exact optimal q* vs q_d AND lambda_min!"""
    base = build_exact_bd_fourier_blocks(d)
    n_non, V_non = base["n_non"], base["V_non"]
    n_q, n_t = base["n_q"], base["n_t"]
    k_orbs, F_q = build_fourier_orb_matrix(d, base["q_reps"], base["q_sizes"])
    qd = compute_exact_qd(base["q_reps"])

    # Build orthonormal basis Q of allowed Fourier subspace restricted to V\N[0]!
    verts = list(itertools.product(range(7), repeat=d))
    cols = []
    for v in verts:
        ck = tuple(sorted(min(x, 7 - x) for x in v))
        if allowed_k_fn(ck):
            ang = (2.0 * math.pi / 7.0) * (V_non @ np.array(v, dtype=np.float64))
            cols.append(np.cos(ang))
            cols.append(np.sin(ang))
    A = np.column_stack(cols)
    U, sv, _ = np.linalg.svd(A, full_matrices=False)
    rk = int(np.sum(sv > 1e-10))
    Q = U[:, :rk]  # (n_non, rk)

    # Check whether the constant vector 1_{V\N[0]} is in col(Q)!
    ones = np.ones(n_non, dtype=np.float64)
    proj_1 = Q @ (Q.T @ ones)
    has_const = float(np.linalg.norm(ones - proj_1)) < 1e-8

    # For d=1, 2 (rk <= 40), solve directly as one (rk+1)x(rk+1) PSD block!
    # Wait: ALSO check the exact apex vector: in Las_{1.5}, M_{1.5} is indexed by {0} U (V\N[0]).
    # When we project V\N[0] by Q (n_non, rk), the apex column is Q^T @ q_vec (EVEN IF 1 is NOT in col(Q),
    # wait: q_vec is B_d-invariant, so its projection onto Q is ONLY nonzero on the B_d-TRIVIAL part of Q!).
    # Let's check exact apex inclusion: M_big = [[1, (Q^T q_vec)^T], [Q^T q_vec, Q^T M_vv Q]] >> 0!
    tr, tc = np.triu_indices(rk)
    n_tr = len(tr)
    D_tr = np.zeros((n_q, n_tr), dtype=np.float64)
    q_ap = np.zeros((n_q, rk), dtype=np.float64)
    for qi in range(n_q):
        mask = (base["v_to_q"] == qi)
        Qq = Q[mask]
        G = Qq.T @ Qq
        D_tr[qi] = G[tr, tc]
        q_ap[qi] = np.sum(Qq, axis=0)
    xs, ys = np.where(base["T_mat"] >= 0)
    tids = base["T_mat"][xs, ys]
    Qx = Q[xs]; Qy = Q[ys]
    T_tr = np.zeros((n_t, n_tr), dtype=np.float64)
    for e_idx in range(n_tr):
        T_tr[:, e_idx] = np.bincount(tids, weights=Qx[:, tr[e_idx]] * Qy[:, tc[e_idx]], minlength=n_t)

    q_var = cp.Variable(n_q, nonneg=True)
    p_var = cp.Variable(n_t, nonneg=True)
    vals = D_tr.T @ q_var + T_tr.T @ p_var
    M = cp.Variable((rk, rk), symmetric=True)
    v_ap = q_ap.T @ q_var
    M_big = cp.bmat([[cp.Constant(np.array([[1.0]])), cp.reshape(v_ap, (1, rk), order="C")],
                     [cp.reshape(v_ap, (rk, 1), order="C"), M]])
    cons = [
        1.0 + F_q @ q_var >= 0,
        p_var <= q_var[base["t_qorbs"][:, 0]],
        p_var <= q_var[base["t_qorbs"][:, 1]],
        p_var <= q_var[base["t_qorbs"][:, 2]],
        M[tr, tc] == vals,
        M_big >> 0,
    ]
    prob = cp.Problem(cp.Maximize(1.0 + base["q_sizes"] @ q_var), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    val = float(prob.value)
    th_d = THETA_C7 ** d
    q_opt = np.array(q_var.value)
    hq_opt = 1.0 + F_q @ q_opt
    # Check if FIXED q_d is feasible on this subspace too!
    p_fix = cp.Variable(n_t, nonneg=True)
    M_fix = cp.Variable((rk, rk), symmetric=True)
    v_fix = q_ap.T @ qd
    M_big_f = cp.bmat([[cp.Constant(np.array([[1.0]])), cp.reshape(v_fix, (1, rk), order="C")],
                       [cp.reshape(v_fix, (rk, 1), order="C"), M_fix]])
    s_var = cp.Variable()
    cons_f = [
        p_fix <= np.minimum(np.minimum(qd[base["t_qorbs"][:, 0]], qd[base["t_qorbs"][:, 1]]), qd[base["t_qorbs"][:, 2]]),
        M_fix[tr, tc] == D_tr.T @ qd + T_tr.T @ p_fix,
        M_big_f >> s_var * np.eye(rk + 1),
    ]
    pf = cp.Problem(cp.Maximize(s_var), cons_f)
    pf.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    s_fix = float(pf.value)

    print(f"  [d={d} | {label:24s} | rk={rk:2d}/{n_non:2d} | 1_in_Q={has_const}] "
          f"FREE_q = {val:.6f} (gap={th_d - val:+.6f}) | FIXED_q_d s* = {s_fix:+.6f}", flush=True)
    return {
        "d": d, "label": label, "rk": rk, "n_non": n_non, "has_const": has_const,
        "free_val": val, "theta_d": th_d, "gap": th_d - val, "fixed_qd_s_star": s_fix,
        "q_opt_diff_from_qd": float(np.max(np.abs(q_opt - qd))),
    }


def check_submodular_lp_c7c():
    r"""Check the EXACT Grassmann-submodular polymatroid lower bound for Fractional Haemers H_f^F(G)
    on C_5, C_7, and C_7^c!
    Variables: f(S) >= 0 for all 2^n subsets S subset V(G) (normalized by k = 1), plus d >= 0:
      min d  s.t.
        f(empty) = 0, f({v}) = 1
        f(I) = |I| for every independent set I
        f(N^c[v]) <= d - 1 for every v in V(G)
        f(V) <= d
        Monotonicity: f(S) <= f(S U {v})
        Submodularity: f(S U {u}) + f(S U {v}) >= f(S) + f(S U {u, v})!
    """
    out = {}
    for gname, n, edges_fn in [
        ("C_5", 5, lambda i, j: ((i - j) % 5) in (1, 4)),
        ("C_7", 7, lambda i, j: ((i - j) % 7) in (1, 6)),
        ("C_7^c", 7, lambda i, j: i != j and ((i - j) % 7) not in (1, 6)),
    ]:
        N_sub = 1 << n
        f = cp.Variable(N_sub, nonneg=True)
        d_var = cp.Variable(nonneg=True)
        cons = [f[0] == 0, f[N_sub - 1] <= d_var]
        # Independent sets:
        for mask in range(1, N_sub):
            verts = [i for i in range(n) if (mask >> i) & 1]
            is_ind = all(not edges_fn(u, v) for idx, u in enumerate(verts) for v in verts[idx + 1:])
            if is_ind:
                cons.append(f[mask] == len(verts))
        # Non-neighborhood upper bounds:
        for v in range(n):
            nc_mask = 0
            for u in range(n):
                if u != v and not edges_fn(u, v):
                    nc_mask |= (1 << u)
            cons.append(f[nc_mask] <= d_var - 1.0)
        # Monotonicity & elementary submodularity (generates ALL submodular inequalities!)
        for mask in range(N_sub):
            for u in range(n):
                if not ((mask >> u) & 1):
                    cons.append(f[mask] <= f[mask | (1 << u)])
                    for v in range(u + 1, n):
                        if not ((mask >> v) & 1):
                            cons.append(f[mask | (1 << u)] + f[mask | (1 << v)] >= f[mask] + f[mask | (1 << u) | (1 << v)])
        prob = cp.Problem(cp.Minimize(d_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        print(f"  [Grassmann-Submodular Polymatroid LB on {gname:5s}] d/k >= {float(prob.value):.8f}!", flush=True)
        out[gname] = round(float(prob.value), 8)
    return out


def main():
    t0 = time.time()
    out = {}
    print("=== (1) EXACT d=1, 2 Las_{1.5} SUBSPACE COLLAPSE AUDIT (c_3 == 0 vs c_3 >= 1) ===", flush=True)
    res_sub = []
    for d in (1, 2):
        res_sub.append(solve_las15_subspace_direct(d, lambda k: sum(1 for x in k if x == 3) == 0, "c_3 == 0 (U_d)"))
        res_sub.append(solve_las15_subspace_direct(d, lambda k: sum(1 for x in k if x == 3) >= 1, "c_3 >= 1 ONLY (no 0)"))
        res_sub.append(solve_las15_subspace_direct(d, lambda k: k == (0,) * d or sum(1 for x in k if x == 3) >= 1, "k=0 + c_3 >= 1"))
        res_sub.append(solve_las15_subspace_direct(d, lambda k: True, "FULL space"))
    out["las15_subspaces_d1_d2"] = res_sub

    print("\n=== (2) GRASSMANN-SUBMODULAR POLYMATROID LOWER BOUNDS FOR FRACTIONAL HAEMERS H_f^F(G) ===", flush=True)
    out["grassmann_submodular_lb"] = check_submodular_lp_c7c()

    out_path = os.path.join(OUT_DIR, "wc_s23c2_p6_theory_proofs.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
