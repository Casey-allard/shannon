#!/opt/homebrew/opt/python@3.15/bin/python3
"""Test dual-certified P_3(C_7^3) SDP upper bounds D(k) >= max_{|I|=k} a^T n(I)
on our candidate 3D integral facets:
  - a_frozen (d=6 @ vartheta, pseudo = +0.026008, SA = +0.000116)
  - a5       (d=5 @ 3.3173,   pseudo = +68.0189,  SA = +65.3217)
  - a_T      (d=5 @ 3.3173,   pseudo = +92.7806,  SA = +92.4136)
Uses FULL B_3 Terwilliger SDP (10 blocks, M_0>=0, M_1>=0, L_x(x_0)>=0, L_x(1-y_0)>=0)
+ explicit p_hat >= 0 + exact P_2(C_7^2) convex-hull embedding!
"""
from __future__ import annotations

import itertools
import math
import sys
import time
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
W18_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round2_agy/pod3_globald/r2_p3_w18"
)
CHUNK3_A1 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_a1_2d3d/script.py"
)
for _p in (str(HERE), str(W18_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import explore_3d as e3  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402


def build_p_to_n3d_map(data: dict) -> tuple[np.ndarray, np.ndarray]:
    """Build exact linear map n_o(I) = M_n @ z + c_n (17 x n_vars) for q=7, d=3.
    Recall p_phys(u) = (1/N) sum_xi p_hat(xi) cos(2pi xi.u/7), and
    n_o = mult_o * sigma * p_phys(u_o) (since e_o = c * p_phys(u_o) and N*c = sigma).
    """
    q, d, N = data["q"], data["d"], data["N"]
    sigma = float(data["sigma"])
    n_vars = data["n_vars"]
    p_var_idx = data["p_var_idx"]
    info = data["info"]
    orb2_list = info["orb2_list"]
    V = list(itertools.product(range(q), repeat=d))
    v_orb2 = info["v_orb2"]
    M_n = np.zeros((17, n_vars), dtype=np.float64)
    c_n = np.zeros(17, dtype=np.float64)
    for oi, delta in enumerate(e3.ORB7_3_COORDS):
        mult = float(e3.ORB7_3_MULT[oi])
        scale = mult * sigma / float(N)
        c_n[oi] = scale * sigma  # xi = 0 term: p_hat(0) = sigma
        for ik, k in enumerate(V):
            ko = int(v_orb2[ik])
            if ko == 0 or ko not in p_var_idx:
                continue
            vid = p_var_idx[ko]
            dot = k[0] * delta[0] + k[1] * delta[1] + k[2] * delta[2]
            M_n[oi, vid] += scale * math.cos(2.0 * math.pi * dot / q)
    return M_n, c_n


def build_p_to_e2d_map(data: dict) -> tuple[np.ndarray, np.ndarray]:
    """Build exact 2D slice map e_2d(I) = E2 @ z + c2 (8 x n_vars) for q=7, d=3."""
    M_n, c_n = build_p_to_n3d_map(data)
    # 2D facet-product slice in C_7^3: sum_{s in {0,1}} x_{(t0, t1, a-s)}
    # Average over the 3 pairs of axes: e2d[(a,b)] = c * (p(a,b,1) + 2*p(a,b,0) + p(a,b,-1))
    # Since n_o = sigma * mult_3d * p_o, we have p_o = n_o / (sigma * mult_3d).
    sigma = float(data["sigma"])
    N = float(data["N"])
    cval = sigma / N
    E2 = np.zeros((8, data["n_vars"]), dtype=np.float64)
    c2 = np.zeros(8, dtype=np.float64)
    # Build (a,b,c) -> oi map
    o3_map = {c: i for i, c in enumerate(e3.ORB7_3_COORDS)}
    for oi2, (a, b) in enumerate(e3.c3.ORB7_COORDS):
        for dz, wt in ((0, 2.0), (1, 2.0)):  # dz=0 -> wt 2; dz=+-1 -> wt 1+1=2
            t = tuple(sorted((a, b, dz)))
            if t in o3_map:
                oi3 = o3_map[t]
                fac = cval * wt / (sigma * float(e3.ORB7_3_MULT[oi3]))
                E2[oi2] += fac * M_n[oi3]
                c2[oi2] += fac * c_n[oi3]
    return E2, c2


def solve_c7_3_p3_max(sigma: float, a_n: np.ndarray, V7: np.ndarray, use_p2: bool = True, use_3pt_pos: bool = True):
    rho = sigma ** (1.0 / 3.0)
    data = ts.build_terwilliger_sdp_data(7, 3, rho, eff_only=False, use_clique_localizer=True)
    lin = ts._build_objectives_and_linear_constraints(data)
    n_vars = data["n_vars"]
    M_n, c_n = build_p_to_n3d_map(data)
    q_z = -(M_n.T @ a_n)  # minimize -a_n^T n = -(max a_n^T n)
    obj_const = float(a_n @ c_n)

    # Equalities: Phi = 1, E_edge = 0
    eq_rows = [lin["phi_c"], lin["ee_c"]]
    eq_rhs = [1.0 - float(lin["phi_const"]), -float(lin["ee_const"])]

    # Inequalities: A_ub_2pt + explicit p_hat >= 0!
    ub_parts = [sparse.csc_matrix(lin["A_ub_2pt"])]
    bub_parts = [lin["b_ub_2pt"].astype(float).copy()]
    # Explicit p_hat >= 0
    p_var_idx = data["p_var_idx"]
    p_nn = np.zeros((len(p_var_idx), n_vars), dtype=float)
    for r_i, vid in enumerate(sorted(p_var_idx.values())):
        p_nn[r_i, vid] = -1.0
    ub_parts.append(sparse.csc_matrix(p_nn))
    bub_parts.append(np.zeros(len(p_var_idx), dtype=float))

    # Optional: 3-point physical nonnegativity (t_ge_0 and clq3_pos) via terwilliger_sdp?
    # Build directly using build_exact_3pt_phys_constraints!
    if use_3pt_pos:
        phys = ts.build_exact_3pt_phys_constraints(data, mode="all_3pt")
        if isinstance(phys, tuple):
            A3, b3 = phys[0], phys[1]
            ub_parts.append(sparse.csc_matrix(A3))
            bub_parts.append(np.asarray(b3, dtype=float))
        elif isinstance(phys, dict) and "A_ub" in phys:
            ub_parts.append(sparse.csc_matrix(phys["A_ub"]))
            bub_parts.append(np.asarray(phys["b_ub"], dtype=float))

    A_ub = sparse.vstack(ub_parts, format="csc")
    b_ub = np.concatenate(bub_parts)
    m_ub = len(b_ub)

    if use_p2:
        E2, c2 = build_p_to_e2d_map(data)
        K = V7.shape[0]
        n_tot = n_vars + K
        q_ext = np.concatenate([q_z, np.zeros(K)])
        A_eq = sparse.vstack([
            sparse.hstack([sparse.csc_matrix(np.array(eq_rows)), sparse.csc_matrix((len(eq_rows), K))]),
            sparse.hstack([sparse.csc_matrix(E2), sparse.csc_matrix(-V7.T)]),
            sparse.hstack([sparse.csc_matrix((1, n_vars)), sparse.csc_matrix(np.ones((1, K)))]),
        ], format="csc")
        b_eq = np.concatenate([np.array(eq_rhs), -c2, [1.0]])
        m_eq = len(b_eq)
        A_lam = sparse.hstack([sparse.csc_matrix((K, n_vars)), -sparse.eye(K, format="csc")], format="csc")
        A_parts = [A_eq, sparse.hstack([A_ub, sparse.csc_matrix((m_ub, K))], format="csc"), A_lam]
        b_parts = [b_eq, b_ub, np.zeros(K)]
        cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub + K)]
        m_lin = m_eq + m_ub + K
    else:
        K = 0
        n_tot = n_vars
        q_ext = q_z
        A_eq = sparse.csc_matrix(np.array(eq_rows))
        b_eq = np.array(eq_rhs)
        m_eq = len(b_eq)
        A_parts = [A_eq, A_ub]
        b_parts = [b_eq, b_ub]
        cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub)]
        m_lin = m_eq + m_ub

    for bd in data["blocks"]:
        ns = bd["size"] * (bd["size"] + 1) // 2
        if K > 0:
            A_parts.append(sparse.hstack([(-bd["A_m0"]).tocsc(), sparse.csc_matrix((ns, K))], format="csc"))
            b_parts.append(bd["c_m0"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            A_parts.append(sparse.hstack([(-bd["A_x"]).tocsc(), sparse.csc_matrix((ns, K))], format="csc"))
            b_parts.append(bd["cx_vec"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            A_parts.append(sparse.hstack([(-bd["A_ly"]).tocsc(), sparse.csc_matrix((ns, K))], format="csc"))
            b_parts.append(bd["c_ly"].astype(float))
            cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        else:
            A_parts.append((-bd["A_m0"]).tocsc()); b_parts.append(bd["c_m0"].astype(float)); cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            A_parts.append((-bd["A_x"]).tocsc()); b_parts.append(bd["cx_vec"].astype(float)); cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            A_parts.append((-bd["A_ly"]).tocsc()); b_parts.append(bd["c_ly"].astype(float)); cones.append(clarabel.PSDTriangleConeT(bd["size"]))

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-8
    settings.tol_gap_rel = 1e-8
    settings.tol_feas = 1e-8
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_ext, A_full, b_full, cones, settings).solve()
    st = str(sol.status)
    if "Infeasible" in st:
        return st, None, None
    p_val = -(float(q_ext @ np.asarray(sol.x)) - obj_const)
    d_val = (float(b_full @ np.asarray(sol.z)) + obj_const)
    return st, p_val, d_val


def main():
    _, V7, _ = e3.c3.enum_p2_c7sq()
    # Check build_exact_3pt_phys_constraints signature quickly
    import inspect
    print("3pt_phys sig:", inspect.signature(ts.build_exact_3pt_phys_constraints), flush=True)

    a_frozen = np.array([-1.0, 0.332154, -0.195557, 0.156828, -0.084538, -0.044428, 0.039515, -0.044728,
                         0.088015, -0.032506, -0.016297, 0.019886, -0.027646, 0.024180, -0.012136, 0.007353, -0.002740])
    all10 = [(0,0),(0,1),(1,1),(0,2),(0,3),(1,2),(1,3),(2,2),(2,3),(3,3)]
    a10_idx = {c: i for i, c in enumerate(all10)}
    M_T = np.zeros((10, 17), dtype=np.float64)
    for oi, (a, b, c) in enumerate(e3.ORB7_3_COORDS):
        for p, q in ((a, b), (a, c), (b, c)):
            M_T[a10_idx[(min(p, q), max(p, q))], oi] += 1.0 / 3.0
    a_T = M_T.T @ np.array([-0.05686, 0.65727, 0.93878, 0.42593, -0.37321, -0.04745, -0.46, 0.12501, -0.23829, 1.0])

    # Run WITHOUT use_3pt_pos first to verify speed & exact numbers!
    for label, a_vec, pval, sa_v in [
        ("a_frozen (d=6@th)", a_frozen, 0.026008, 0.000116),
        ("a_T (d=5@3.3173)", a_T, 92.7806, 92.4136),
    ]:
        print(f"\n=== P_3(C_7^3) + P_2(C_7^2) dual UB for {label} (pseudo={pval}, SA={sa_v}) ===", flush=True)
        for k in (33, 32, 31, 30, 29, 28):
            t0 = time.perf_counter()
            st, pv, dv = solve_c7_3_p3_max(float(k), a_vec, V7, use_p2=True, use_3pt_pos=False)
            print(f"  k={k:2d}: status={st:15s} primal={pv} dual_UB={dv} ({time.perf_counter()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
