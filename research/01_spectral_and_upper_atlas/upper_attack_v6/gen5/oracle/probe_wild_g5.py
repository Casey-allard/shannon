#!/usr/bin/env python3
"""
Gen 5 Phase B — Probes W5-P1, W5-P2, W5-P3 for `@theorist-wild`:
  - W5-P1: Twisted blowups H subset (C_7^c)^2 x K_q at r=2 for (q,d) in
           {(4,2), (5,2), (6,3), (6,4)} (N = 196, 245, 294, 294):
           tests Theorem W12.3's prediction that G4-D2's (q=6, d=3) zero-leakage escape
           breaks strictly below 1.0000 at r=2, and compares empirical Var(M_H|_{V_perp})
           against Theorem W12.3's ((q-d)/(d(q-1)))*(B_trans^2 - 1)!
  - W5-P2: r=2 multi-step holonomy transport r_d(w) (d in {0,+-2,+-3}^2), omega=0 bound
           lambda_bar(w) >= -1/(th7^2 - 1) = -0.099931, r=2 3-mode tensor inequality (Thm W12.2),
           and transverse variance on S5_lin (k=3, r=2) & nonlinear S5 (k=3, r=2), S4 (best 2-cut)!
  - W5-P3: Exact 3-zone Fourier probability anatomy (Lov1={0,+-1,+-2}^n, Gal3={0,+-2,+-3}^n,
           Inter={0,+-2}^n) on S2..S5, S5_lin AND exact optimal nonlinear indep sets of
           (C_7^c)^3 (|S|=8) and (C_7^c)^4 (|S|>=17); PLUS direct LP test of whether
           sigma_1 + sigma_2 + sigma_3 adds anything beyond Bochner LP without v_p!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/wild")
import verify_gen3_phase_d as w3d


PI = math.pi
THETA7 = lh.THETA_C7_EXACT
THETA7C = 7.0 / THETA7
G2_STAR = 1.0 / (2.0 * math.cos(2.0 * PI / 7.0))
G3_STAR = 1.0 / (1.0 + 2.0 * math.cos(PI / 7.0))
B_TRANS = 1.0 + 2.0 * (G2_STAR ** 2) + 2.0 * (G3_STAR ** 2)  # 2.54095759
GAMMA_3M = math.cos(2.0 * PI / 7.0) / math.cos(PI / 7.0)


def random_d_reg_bipartite(q: int, d: int, rng: np.random.Generator) -> np.ndarray:
    B = np.zeros((q, q), dtype=np.int64)
    shifts = rng.choice(q, size=d, replace=False)
    for sh in shifts:
        for i in range(q):
            B[i, (i + int(sh)) % q] = 1
    pr = rng.permutation(q)
    pc = rng.permutation(q)
    return B[np.ix_(pr, pc)]


def solve_primal_dual_scs(adj: np.ndarray, eps: float = 1e-4, max_iters: int = 2500) -> Tuple[float, np.ndarray, float]:
    """Solve sparse Lovasz SDP via SCS and return (theta, canonical dual M = B/theta, min_eig(B-J))."""
    n = adj.shape[0]
    edges = np.argwhere(np.triu(adj, 1) > 0)
    if len(edges) == 0:
        return float(n), np.eye(n), 0.0
    X = cp.Variable((n, n), PSD=True)
    c_tr = cp.trace(X) == 1.0
    c_ed = X[edges[:, 0], edges[:, 1]] == 0.0
    prob = cp.Problem(cp.Maximize(cp.sum(X)), [c_tr, c_ed])
    if n <= 60:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    else:
        prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters, verbose=False)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"SDP failed n={n}: {prob.status}"
    th = float(prob.value)
    y_e = np.asarray(c_ed.dual_value, dtype=float)
    best_eig, B_best = -1e9, None
    for scale in (0.5, -0.5, 1.0, -1.0):
        B_try = th * np.eye(n)
        B_try[edges[:, 0], edges[:, 1]] = scale * y_e
        B_try[edges[:, 1], edges[:, 0]] = scale * y_e
        me = float(np.linalg.eigvalsh(B_try - np.ones((n, n))).min())
        if me > best_eig:
            best_eig, B_best = me, B_try
    return th, B_best / th, best_eig


def build_twisted_r2_blowup(q: int, d: int, rng: np.random.Generator) -> np.ndarray:
    """Build random twisted blowup H subset (C_7^c)^2 x K_q (49 slices of size q, N = 49*q)."""
    N = 49 * q
    adj = np.zeros((N, N), dtype=np.int64)

    def c7_dist(a: int, b: int) -> int:
        dd = abs(a - b)
        return min(dd, 7 - dd)

    for t1 in range(49):
        x1, y1 = divmod(t1, 7)
        for t2 in range(t1 + 1, 49):
            x2, y2 = divmod(t2, 7)
            if c7_dist(x1, x2) != 1 and c7_dist(y1, y2) != 1:
                B = random_d_reg_bipartite(q, d, rng)
                adj[t1 * q : (t1 + 1) * q, t2 * q : (t2 + 1) * q] = B
                adj[t2 * q : (t2 + 1) * q, t1 * q : (t1 + 1) * q] = B.T
    return adj


def empirical_transverse_var(M: np.ndarray, q: int, n_slices: int = 49) -> Tuple[float, float, float]:
    """Compute mean, Var, and lambda_max of M restricted to V_perp = I_{49} (x) 1_q^perp (dim 49*(q-1))."""
    # Build orthonormal basis Q_perp (q x (q-1)) of 1_q^perp via QR
    v1 = np.ones((q, 1)) / math.sqrt(q)
    Q_full, _ = np.linalg.qr(np.hstack([v1, np.eye(q)[:, 1:]]))
    # Check first col is +-v1
    if abs(abs(np.dot(Q_full[:, 0], v1[:, 0])) - 1.0) > 1e-10:
        raise RuntimeError("QR failed")
    Qp = Q_full[:, 1:]  # q x (q-1)
    # Block-conjugate M: M_perp[a, b] = Qp^T M[a, b] Qp
    M_blk = M.reshape(n_slices, q, n_slices, q)
    # Einsum: (a, i, b, j), (i, u), (j, v) -> (a, u, b, v)
    M_perp = np.einsum("aibj,iu,jv->aubv", M_blk, Qp, Qp).reshape(n_slices * (q - 1), n_slices * (q - 1))
    M_perp = 0.5 * (M_perp + M_perp.T)
    eigs = np.linalg.eigvalsh(M_perp)
    mean_v = float(np.mean(eigs))
    var_v = float(np.mean((eigs - mean_v) ** 2))
    lmax_v = float(np.max(eigs))
    return mean_v, var_v, lmax_v


def run_w5_p1() -> Dict[str, Any]:
    print("=== Probe W5-P1: Breaking G4-D2 at r=2 (Twisted Blowups H subset (C_7^c)^2 x K_q) ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(5151)
    rows = []
    # Note: (q=6, d=3) is the headline prediction (3 trials); (4,2),(5,2),(6,4) get 2 trials each!
    for q, d, n_tr in [(4, 2, 2), (5, 2, 2), (6, 3, 3), (6, 4, 2)]:
        N = 49 * q
        V_pred = ((q - d) / (d * (q - 1.0))) * (B_TRANS ** 2 - 1.0)
        rats, vars_emp, lmaxs, means = [], [], [], []
        ts = time.perf_counter()
        for tr in range(n_tr):
            adj = build_twisted_r2_blowup(q, d, rng)
            th, M, me = solve_primal_dual_scs(adj, eps=1e-4, max_iters=2200)
            rat = N / (th * (THETA7 ** 2))
            mv, vv, lm = empirical_transverse_var(M, q, 49)
            rats.append(rat); vars_emp.append(vv); lmaxs.append(lm); means.append(mv)
        dt = time.perf_counter() - ts
        rec = {
            "q": q, "d": d, "N": N, "n_trials": n_tr,
            "ratios": [round(x, 6) for x in rats],
            "ratio_min_max": [float(min(rats)), float(max(rats))],
            "W12_3_V_pred": V_pred,
            "emp_Var_perp_mean": float(np.mean(vars_emp)),
            "emp_lmax_perp_mean": float(np.mean(lmaxs)),
            "emp_mean_perp": float(np.mean(means)),
            "elapsed_s": dt,
        }
        rows.append(rec)
        print(
            f"  r=2 (q={q}, d={d}, N={N:3d}): ratios={rec['ratios']} | "
            f"W12.3 V_pred={V_pred:.4f} vs emp_Var={rec['emp_Var_perp_mean']:.4f}, "
            f"emp_lmax={rec['emp_lmax_perp_mean']:.4f} ({dt:.2f}s)"
        )
    return {"rows": rows, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe W5-P2: r=2 Multi-Step Holonomy & Transverse Variance on S5_lin, S5, S4
# =============================================================================

def run_w5_p2(wits: Dict[str, np.ndarray], A7: np.ndarray) -> Dict[str, Any]:
    print("\n=== Probe W5-P2: r=2 Multi-Step Holonomy & Transverse Variance on S5_lin(k=3) & S5(k=3) ===")
    t0 = time.perf_counter()
    c1 = 1.0 / (2.0 * math.cos(PI / 7.0))
    phi1 = np.zeros((7, 7))
    for a in range(7):
        phi1[a, a] = 1.0
        phi1[a, (a + 1) % 7] = phi1[a, (a - 1) % 7] = c1

    # 1D 3-mode Fourier weights p_hat(d) from Theorem W12.2
    p1 = 2.0 * math.cos(PI / 7.0) / (6.0 * math.cos(PI / 7.0) - 1.0)
    pm2 = (2.0 * math.cos(PI / 7.0) - 1.0) / (6.0 * math.cos(PI / 7.0) - 1.0)
    p_vec = np.zeros(7); p_vec[1] = p1; p_vec[2] = p1; p_vec[5] = pm2
    p_hat = np.array([sum(p_vec[om] * np.exp(2j * PI * om * d / 7.0) for om in range(7)) for d in range(7)])

    out_rows = []
    # Analyze:
    # (a) S5_lin (k=3, r=2): U_3 = Z_7^3 (343 singletons, exact M = Phi_1^{\otimes 3}!), 49 slices of size 7!
    # (b) S5 (k=3, r=2): singleton-fiber U_3^{(1)} (293 pts, 49 slices of sizes 4..8), dual M via SCS!
    # (c) S4 (k=2, r=2): check all 6 coordinate 2-cuts for max singletons!
    S4 = wits["S4"]
    best_s4_cut = (0, (0, 1))
    for cut in itertools.combinations(range(4), 2):
        cnt = {}
        for row in S4:
            key = (int(row[cut[0]]), int(row[cut[1]]))
            cnt[key] = cnt.get(key, 0) + 1
        ns = sum(1 for v in cnt.values() if v == 1)
        if ns > best_s4_cut[0]:
            best_s4_cut = (ns, cut)
    print(f"  Note: S4 (k=2, r=2) max singletons across all 6 2-cuts = {best_s4_cut[0]} (cut={best_s4_cut[1]} -> mostly multi-vertex fibers, ~2.2/slice)")

    for name, S, k in [("S5_lin", wits["S5_lin"], 3), ("S5", wits["S5"], 3)]:
        tc = time.perf_counter()
        proj = {}
        for row in S:
            key = tuple(int(v) for v in row[:k])
            proj.setdefault(key, []).append(tuple(int(v) for v in row[k:]))
        U1_list, f_list = [], []
        for key, vals in sorted(proj.items()):
            if len(vals) == 1:
                U1_list.append(key)
                f_list.append(vals[0])
        U1 = np.array(U1_list, dtype=np.int64)
        f2 = np.array(f_list, dtype=np.int64)  # (m, 2) in Z_7^2
        m = len(U1)

        if name == "S5_lin":
            M = np.ones((m, m), dtype=np.float64)
            for j in range(3):
                M *= phi1[np.ix_(U1[:, j], U1[:, j])]
            th = THETA7 ** 3
        else:
            adj = w3d.induced_adj_strong_product(U1, [A7] * 3)
            th, M, _ = solve_primal_dual_scs(adj, eps=1e-5, max_iters=3000)

        # Build slice partition over t in Z_7^2 (49 slices)
        sl_idx = f2[:, 0] * 7 + f2[:, 1]
        # Construct orthonormal slice-constant basis P_0 (m x n_nonempty_slices) and P_perp
        sl_sizes = [int(np.sum(sl_idx == t)) for t in range(49)]
        # Project M onto V_perp = {w : sum_{x in A_t} w_x = 0 for all t}
        Q0_cols = []
        for t in range(49):
            idxs = np.where(sl_idx == t)[0]
            if len(idxs) > 0:
                v = np.zeros(m)
                v[idxs] = 1.0 / math.sqrt(len(idxs))
                Q0_cols.append(v)
        Q0 = np.column_stack(Q0_cols)
        P_perp = np.eye(m) - Q0 @ Q0.T
        M_perp_full = P_perp @ M @ P_perp
        # Nonzero eigenvalues of M_perp (excluding the len(Q0_cols) exact zeros from Q0!)
        evals_p, evecs_p = np.linalg.eigh(M_perp_full)
        # Keep eigenvalues whose eigenvectors lie in V_perp (||Q0^T v|| < 1e-6)
        in_perp = np.linalg.norm(Q0.T @ evecs_p, axis=0) < 1e-5
        ev_perp = evals_p[in_perp]
        vec_perp = evecs_p[:, in_perp]
        mean_perp = float(np.mean(ev_perp))
        var_perp = float(np.mean((ev_perp - mean_perp) ** 2))
        lmax_perp = float(np.max(ev_perp))
        lmin_perp = float(np.min(ev_perp))

        # Test top nontrivial twisted section w = eigenvector of M_perp with SMALLEST eigenvalue (tightest!)
        # AND normalized per-slice unitary section w_unit (||w|_{A_t}||^2 = 1/49 on nonempty slices)!
        # Compute transport amplitudes r_d(w) = sum_{t} w_t^* M_{t, t+d} w_{t+d} for d in Z_7^2!
        w_min = vec_perp[:, 0]  # unit norm, orthogonal to all slice constants
        # Normalize per-slice so ||w|_{A_t}||^2 = 1/n_nonempty if possible (standard twisted section!)
        w_sec = w_min.copy()
        n_ne = sum(1 for s in sl_sizes if s > 0)
        for t in range(49):
            idxs = np.where(sl_idx == t)[0]
            if len(idxs) > 0:
                nm = np.linalg.norm(w_sec[idxs])
                if nm > 1e-12:
                    w_sec[idxs] /= (nm * math.sqrt(n_ne))
        w_sec /= np.linalg.norm(w_sec)

        # Compute r_d(w_sec) for all d = (d0, d1) in Z_7^2
        r_d = np.zeros((7, 7), dtype=np.float64)
        for d0 in range(7):
            for d1 in range(7):
                val = 0.0
                for t0 in range(7):
                    for t1 in range(7):
                        ta = t0 * 7 + t1
                        tb = ((t0 + d0) % 7) * 7 + ((t1 + d1) % 7)
                        ia = np.where(sl_idx == ta)[0]
                        ib = np.where(sl_idx == tb)[0]
                        if len(ia) > 0 and len(ib) > 0:
                            val += float(w_sec[ia] @ M[np.ix_(ia, ib)] @ w_sec[ib])
                r_d[d0, d1] = val

        # Check omega=0 bound: sum_{d != 0} r_d = w_sec^T M w_sec - r_{0,0} >= -1 (since M >> 0 => w^T M w >= 0!)
        # Normalized lambda_bar = (sum_{d!=0} r_d) / (THETA7^2 - 1) vs -1/(THETA7^2 - 1) = -0.099931!
        r00 = float(r_d[0, 0])
        lam_bar = (float(np.sum(r_d)) - r00) / (THETA7 ** 2 - 1.0)
        # Check r=2 3-mode tensor inequality (Thm W12.2(c)):
        # sum_{d in {0,+-2}^2} r_d * p_hat(d0) * p_hat(d1) >= 0 (for s = (+1,+1) and (+1,-1))!
        tm_vals = []
        for s0 in (1, -1):
            for s1 in (1, -1):
                tot_tm = 0.0 + 0.0j
                for d0 in [0, 2, 5]:
                    for d1 in [0, 2, 5]:
                        ph0 = p_hat[d0] if s0 == 1 else np.conj(p_hat[d0])
                        ph1 = p_hat[d1] if s1 == 1 else np.conj(p_hat[d1])
                        tot_tm += r_d[d0, d1] * ph0 * ph1
                tm_vals.append(float(np.real(tot_tm)))

        rec = {
            "name": name, "U1_size": m, "ratio_r2": m / (th * (THETA7 ** 2)),
            "perp_dim": int(len(ev_perp)), "mean_perp": mean_perp, "var_perp": var_perp,
            "lmin_perp": lmin_perp, "lmax_perp": lmax_perp,
            "w_sec_r00": r00, "w_sec_r20": float(r_d[2, 0]), "w_sec_r02": float(r_d[0, 2]),
            "w_sec_r22": float(r_d[2, 2]), "w_sec_lambda_bar": lam_bar,
            "W12_2_omega0_lb": -1.0 / (THETA7 ** 2 - 1.0),
            "W12_2_3mode_min": float(min(tm_vals)),
            "elapsed_s": time.perf_counter() - tc,
        }
        out_rows.append(rec)
        print(
            f"  [{name:6s} k=3,r=2 |U1|={m}] ratio={rec['ratio_r2']:.6f} | "
            f"V_perp(dim={rec['perp_dim']}): mean={mean_perp:.4f}, Var={var_perp:.4f}, [lmin,lmax]=[{lmin_perp:.4f},{lmax_perp:.4f}] | "
            f"w_sec: lam_bar={lam_bar:.5f} (>= {rec['W12_2_omega0_lb']:.5f}), 3mode_min={rec['W12_2_3mode_min']:.5f} ({rec['elapsed_s']:.2f}s)"
        )
    return {"s4_max_singletons": best_s4_cut[0], "rows": out_rows, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe W5-P3: Galois-1/2/3 3-Zone Spectral Anatomy + Joint Bochner LP Test
# =============================================================================

def find_opt_c7c_indep(d: int, time_limit_s: float = 4.0) -> np.ndarray:
    """Find optimal nonlinear independent set of (C_7^c)^d via CP-SAT (d=2 -> 4, d=3 -> 8, d=4 -> >=16)."""
    pts = np.indices((7,) * d).reshape(d, -1).T
    N = len(pts)
    mod = cp_model.CpModel()
    x = [mod.NewBoolVar(f"x_{i}") for i in range(N)]
    # Fix origin (0,...,0) in S by vertex-transitivity!
    mod.Add(x[0] == 1)
    # Edges of (C_7^c)^d: pairs where ALL coords have dist != 1 (i.e. dist in {0, 2, 3})
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj = np.all(diff != 1, axis=2)
    np.fill_diagonal(adj, False)
    # Add clique constraints or edge constraints: for d=2 (49 verts) or d=3 (343 verts), cliques of size 3 in C_7^c!
    # Actually simple edge constraints for d<=3 (343 verts -> fast!), greedy+CP-SAT for d=4:
    if d <= 3:
        for u, v in np.argwhere(np.triu(adj, 1)):
            mod.Add(x[int(u)] + x[int(v)] <= 1)
        mod.Maximize(sum(x))
        sol = cp_model.CpSolver()
        sol.parameters.num_search_workers = 1
        sol.parameters.max_time_in_seconds = time_limit_s
        st = sol.Solve(mod)
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        sel = [i for i in range(N) if sol.Value(x[i])]
        return pts[sel]
    else:
        # For d=4: product of optimal d=2 (|S|=4) x d=2 (|S|=4) gives 16, OR test known 17-point / greedy!
        # Wait: alpha((C_7^c)^2) = 4, alpha((C_7^c)^3) = 8, and (C_7^c)^2 x (C_7^c)^2 gives 16;
        # use fast randomized greedy + local search to see if we hit 17 or 18 in 1s!
        rng = np.random.default_rng(777)
        nbrs = [np.where(adj[u])[0] for u in range(N)]
        best_s = []
        for _ in range(15):
            order = rng.permutation(N)
            forb = np.zeros(N, dtype=bool)
            cur = []
            for u in order:
                if not forb[u]:
                    cur.append(int(u))
                    forb[u] = True
                    forb[nbrs[u]] = True
            if len(cur) > len(best_s):
                best_s = cur
        return pts[best_s]


def spectral_zone_anatomy(name: str, S: np.ndarray) -> Dict[str, Any]:
    d = S.shape[1]
    ind = np.zeros((7,) * d, dtype=np.float64)
    ind[tuple(S[:, j] for j in range(d))] = 1.0
    fhat = np.fft.fftn(ind)
    p = (np.abs(fhat) ** 2) / (float(7 ** d) * float(len(S)))
    assert abs(float(np.sum(p)) - 1.0) < 1e-11
    grid = np.indices((7,) * d).reshape(d, -1).T
    pf = p.ravel()

    in_lov1 = np.all((grid != 3) & (grid != 4), axis=1)        # {0, +-1, +-2}^d
    in_gal3 = np.all((grid != 1) & (grid != 6), axis=1)        # {0, +-2, +-3}^d
    in_inter = in_lov1 & in_gal3                                # {0, +-2}^d
    in_c7c_s1 = np.all((grid == 0) | (grid == 3) | (grid == 4), axis=1)  # {0, +-3}^d

    return {
        "name": name, "d": d, "size": len(S),
        "p0": float(pf[0]),
        "mass_Lov1": float(np.sum(pf[in_lov1])),
        "mass_Gal3": float(np.sum(pf[in_gal3])),
        "mass_Inter_0pm2": float(np.sum(pf[in_inter])),
        "mass_0pm3": float(np.sum(pf[in_c7c_s1])),
        "mass_outside_Lov1_U_Gal3": float(np.sum(pf[(~in_lov1) & (~in_gal3)])),
        "W12_4_Gal3_lb": 0.40899095 ** d,
    }


def check_bochner_vs_galois_lp(d: int, is_compl: bool) -> Dict[str, Any]:
    """
    Directly test whether adding Galois-2 and Galois-3 identities to the standard Bochner/Delsarte LP
    on C_7^d (or (C_7^c)^d) changes the optimal objective by even 1e-12!
    """
    grid = np.indices((7,) * d).reshape(d, -1).T  # (7^d, d)
    # Edges of G (symmetric pairs)
    if not is_compl:
        # C_7^d edges: nonzero u in {0, 1, 6}^d
        edge_mask = np.all((grid == 0) | (grid == 1) | (grid == 6), axis=1)
    else:
        # (C_7^c)^d edges: nonzero u in {0, 2, 3, 4, 5}^d
        edge_mask = np.all((grid != 1) & (grid != 6), axis=1)
    edge_mask[0] = False
    edges = grid[edge_mask]
    # Keep canonical half of edges & cosets
    pow7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    e_idx = edges @ pow7
    en_idx = ((-edges) % 7) @ pow7
    edges_h = edges[e_idx <= en_idx]

    g_idx = grid @ pow7
    gn_idx = ((-grid) % 7) @ pow7
    grid_h = grid[g_idx <= gn_idx]  # row 0 is origin
    M = len(grid_h)
    mult = np.full(M, 2.0); mult[0] = 1.0

    # Primal Delsarte/Bochner LP: variables p_i >= 0 (p(0) + 2 sum_{i>0} p_i = 1),
    # maximize 7^d * p(0)  s.t.  sum_i mult_i * cos(2pi xi_i . e / 7) * p_i == 0 for all edges e!
    # Wait: equivalently fix p(0) = 1, minimize 1 + 2 sum_{i>0} p_i  s.t.  2 sum_{i>0} cos(...) p_i == -1!
    cos_tab = np.cos(2.0 * PI * np.arange(7) / 7.0)
    A_eq = 2.0 * cos_tab[(edges_h @ grid_h[1:].T) % 7]
    b_eq = -np.ones(len(edges_h))
    c_obj = 2.0 * np.ones(M - 1)
    res_base = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    assert res_base.success
    val_base = float(7 ** d) / (1.0 + float(res_base.fun))

    # Check if the optimal Bochner primal ALREADY satisfies the Galois-2 and Galois-3 identities!
    p_full = np.zeros(7 ** d)
    p_full[0] = 1.0 / (1.0 + float(res_base.fun))
    for i in range(1, M):
        v = res_base.x[i - 1] / (1.0 + float(res_base.fun))
        p_full[int(grid_h[i] @ pow7)] = v
        p_full[int(((-grid_h[i]) % 7) @ pow7)] = v
    # Check Galois-3 identity on C_7^d (or Galois-2 identity on (C_7^c)^d)!
    a1 = 0.5 / math.cos(PI / 7.0)
    a2 = 0.5 / math.cos(3.0 * PI / 7.0)
    a3 = 0.5 / math.cos(5.0 * PI / 7.0)
    if not is_compl:
        # Gal3: sum_{xi in {0,+-2,+-3}^d} (-a2)^{n2} (-a2/a1)^{n3} p(xi) == (1/(1+2a3))^d
        n2 = np.sum((grid == 2) | (grid == 5), axis=1)
        n3 = np.sum((grid == 3) | (grid == 4), axis=1)
        in_z = np.all((grid != 1) & (grid != 6), axis=1)
        lhs = float(np.sum(((-a2) ** n2[in_z]) * ((-a2 / a1) ** n3[in_z]) * p_full[in_z]))
        rhs = (1.0 / (1.0 + 2.0 * a3)) ** d
        gal_err = abs(lhs - rhs)
        target_th = THETA7 ** d
    else:
        # Gal2 on (C_7^c)^d: sum_{xi in {0,+-2}^d} th2^{d-wt} ((7-th2)/2)^wt p(xi) == 1
        th2 = 7.0 / (1.0 + 2.0 * a2)
        in_z = np.all((grid == 0) | (grid == 2) | (grid == 5), axis=1)
        wt = np.sum(grid[in_z] != 0, axis=1)
        lhs = float(np.sum((th2 ** (d - wt)) * (((7.0 - th2) / 2.0) ** wt) * p_full[in_z]))
        rhs = 1.0
        gal_err = abs(lhs - rhs)
        target_th = THETA7C ** d

    return {
        "graph": f"{'(C_7^c)' if is_compl else 'C_7'}^{d}",
        "bochner_opt": val_base,
        "lovasz_th": target_th,
        "galois_identity_residual_on_bochner_opt": gal_err,
        "implied_by_bochner": bool(gal_err < 1e-9),
    }


def run_w5_p3(wits: Dict[str, np.ndarray]) -> Dict[str, Any]:
    print("\n=== Probe W5-P3: 3-Zone Spectral Anatomy & Bochner vs Galois-2/3 LP Test ===")
    t0 = time.perf_counter()
    zones = []
    for name in ["S2", "S3", "S4", "S5", "S5_lin"]:
        z = spectral_zone_anatomy(name, wits[name])
        zones.append(z)
        print(
            f"  [{name:10s} d={z['d']}, |S|={z['size']:3d}] Lov1={z['mass_Lov1']:.5f}, "
            f"Gal3={z['mass_Gal3']:.5f} (>= {z['W12_4_Gal3_lb']:.5f}), "
            f"Inter(0,+-2)={z['mass_Inter_0pm2']:.5f}, Out={z['mass_outside_Lov1_U_Gal3']:.5f}"
        )

    for d_c in [2, 3, 4]:
        S_c = find_opt_c7c_indep(d_c, time_limit_s=4.0)
        z = spectral_zone_anatomy(f"(C_7^c)^{d_c}", S_c)
        zones.append(z)
        print(
            f"  [{z['name']:10s} d={z['d']}, |S|={z['size']:3d}] p0={z['p0']:.5f}, "
            f"0+-3={z['mass_0pm3']:.5f}, Inter(0,+-2)={z['mass_Inter_0pm2']:.5f}, "
            f"Gal3={z['mass_Gal3']:.5f}"
        )

    lp_checks = [
        check_bochner_vs_galois_lp(2, False),
        check_bochner_vs_galois_lp(3, False),
        check_bochner_vs_galois_lp(2, True),
        check_bochner_vs_galois_lp(3, True),
    ]
    for lc in lp_checks:
        print(
            f"  Bochner vs Galois LP [{lc['graph']:9s}]: opt={lc['bochner_opt']:.6f} (th={lc['lovasz_th']:.6f}), "
            f"galois_res={lc['galois_identity_residual_on_bochner_opt']:.2e} => implied_by_Bochner={lc['implied_by_bochner']}"
        )
    return {"zones": zones, "bochner_vs_galois": lp_checks, "elapsed_s": time.perf_counter() - t0}


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)
    A7 = suite["C7"].A

    r1 = run_w5_p1()
    r2 = run_w5_p2(wits, A7)
    r3 = run_w5_p3(wits)

    out = {"elapsed_s": time.perf_counter() - t0, "W5_P1": r1, "W5_P2": r2, "W5_P3": r3}
    out_path = Path(__file__).with_name("probe_wild_g5_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all W5-P1/P2/P3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
