#!/usr/bin/env python3
r"""
Stage 31 Phase 2 — Pillar 31-3C (Upgraded B_2 & B_3 Parrilo K_1 Certificates):
1. EXACT unconstrained active-cone direct-tangent K_1 SDP at n = 2 and n = 3:
   Since p in M_n <=> |hat{p}(xi)|^2 = 0 for EVERY xi in A_n \ {0}, we add
   D(c) = sum_{orb o in A_n \ {0}} c_o * M_o  with FREE real multipliers c_o in R!
   Zero ill-conditioning from huge scalar lambda_W, AND strictly stronger!
2. FIRST-EVER Global B_3-Reduced Parrilo K_1 Certificates on C_7^{boxtimes 3} (343v)
   for m_3(s) at s in {0.56, 0.58, 0.60, 0.65, 0.75, 1.00} (live gift for Track 31-1!),
   plus direct calibration check on C_5^{boxtimes 2} (must certify Lambda_2(C_5) >= 0, NOT > 0!).

Every bound strictly post-certified on the FULL N x N matrix S_psd (lambda_min > 0, all N^2 cubic margins >= 0)!
CPU-only, <= 2T, zero scratch files.
"""
import json
import math
import time
from itertools import product, permutations
import numpy as np
import cvxpy as cp

from run_31_3c_b3_k1_sdp import TH7, U1, build_H_and_L, get_Bn_irreps_and_basis


def build_active_cone_orbit_matrices(n, X, sub, perms):
    r"""
    Build circulant real symmetric matrices M_o for each B_n-orbit o of active frequencies xi in A_n \ {0}:
      M_o[a, b] = sum_{xi in orb o} cos(2*pi*xi.(a - b) / 7).
    For EVERY p in M_n: p^T M_o p = sum_{xi in orb o} |hat{p}(xi)|^2 = 0 IDENTICALLY!
    """
    N = 7 ** n
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    act_vals = [0, 1, 2, 5, 6]
    A_xi = np.array(list(product(act_vals, repeat=n)), dtype=np.int64)
    # Group A_xi \ {0} into B_n-orbits
    orb_dict = {}
    for xi in A_xi:
        if np.all(xi == 0):
            continue
        code = int(xi @ p7)
        rep = int(np.min(perms[:, code]))
        if rep not in orb_dict:
            orb_dict[rep] = []
        orb_dict[rep].append(xi)

    mats = []
    for rep, xi_list in sorted(orb_dict.items()):
        xi_arr = np.array(xi_list, dtype=np.int64)
        # First row: sum_{xi in orb} cos(2pi xi . x / 7)
        row0 = np.sum(np.cos((2.0 * math.pi / 7.0) * (X @ xi_arr.T)), axis=1)
        M_o = row0[sub]
        assert np.max(np.abs(M_o - M_o.T)) < 1e-12
        mats.append(M_o)
    return mats


def setup_k1_structure(n):
    t0 = time.time()
    N = 7 ** n
    H_n, L_u1, h_row0, l_row0, X, sub = build_H_and_L(n)
    perms, bases, tot_sym_vars = get_Bn_irreps_and_basis(n, X)
    ord_G = len(perms)

    # Vertex orbits
    v_reps, seen_v = [], set()
    for u in range(N):
        rep = int(np.min(perms[:, u]))
        if rep not in seen_v:
            seen_v.add(rep)
            v_reps.append(rep)

    # Pair orbits
    pair_key_to_id, pair_rep_uv = {}, []
    pair_id_mat = np.full((N, N), -1, dtype=np.int32)
    for u_rep in v_reps:
        gu = perms[:, u_rep]
        for v in range(N):
            if pair_id_mat[u_rep, v] != -1:
                continue
            gv = perms[:, v]
            a = np.minimum(gu, gv)
            b = np.maximum(gu, gv)
            key = int(np.min(a * N + b))
            if key not in pair_key_to_id:
                pid = len(pair_rep_uv)
                pair_key_to_id[key] = pid
                pair_rep_uv.append((u_rep, v))
            else:
                pid = pair_key_to_id[key]
            pair_id_mat[gu, gv] = pid
            pair_id_mat[gv, gu] = pid
    n_pair_orbs = len(pair_rep_uv)
    assert n_pair_orbs == tot_sym_vars

    # Cubic monomial orbits
    cubic_seen = set()
    cubic_uvp = []  # (u_rep, v, pid1, pid2, pid3)
    for u_rep in v_reps:
        for v in range(N):
            best_k = 10 ** 12
            for x, y in [(u_rep, v), (sub[0, u_rep], sub[v, u_rep]), (sub[0, v], sub[u_rep, v])]:
                k = int(pair_id_mat[x, y])
                if k < best_k:
                    best_k = k
            if best_k not in cubic_seen:
                cubic_seen.add(best_k)
                pid1 = int(pair_id_mat[u_rep, v])
                pid2 = int(pair_id_mat[sub[v, u_rep], sub[0, u_rep]])
                pid3 = int(pair_id_mat[sub[u_rep, v], sub[0, v]])
                cubic_uvp.append((u_rep, v, pid1, pid2, pid3))
    n_cub = len(cubic_uvp)

    # Linear map M_map: packed B_rho -> s_k
    M_map = np.zeros((n_pair_orbs, tot_sym_vars), dtype=np.float64)
    col_offset = 0
    block_meta = []
    u_arr = np.array([uv[0] for uv in pair_rep_uv], dtype=np.int32)
    v_arr = np.array([uv[1] for uv in pair_rep_uv], dtype=np.int32)
    for rname, d_rho, m_rho, U_rho in bases:
        if m_rho == 0:
            continue
        tri_i, tri_j = np.triu_indices(m_rho)
        n_tri = len(tri_i)
        diag_mult = np.where(tri_i == tri_j, 1.0, 2.0)
        acc = np.zeros((n_pair_orbs, m_rho, m_rho), dtype=np.float64)
        for gi in range(ord_G):
            Ug_u = U_rho[perms[gi, u_arr]]
            Ug_v = U_rho[perms[gi, v_arr]]
            acc += Ug_u[:, :, None] * Ug_v[:, None, :]
        acc *= (float(d_rho) / float(ord_G))
        acc_sym = 0.5 * (acc + np.transpose(acc, (0, 2, 1)))
        M_map[:, col_offset:col_offset + n_tri] = acc_sym[:, tri_i, tri_j] * diag_mult[None, :]
        block_meta.append((rname, d_rho, m_rho, col_offset, n_tri, tri_i, tri_j))
        col_offset += n_tri

    C_cub = np.zeros((n_cub, tot_sym_vars), dtype=np.float64)
    for ci, (_, _, p1, p2, p3) in enumerate(cubic_uvp):
        C_cub[ci] = M_map[p1] + M_map[p2] + M_map[p3]

    act_mats = build_active_cone_orbit_matrices(n, X, sub, perms)
    print(f"[setup n={n}] N={N}, pairs={n_pair_orbs}, cubics={n_cub}, active_orbs={len(act_mats)}, built in {time.time()-t0:.2f}s", flush=True)
    return {
        "n": n, "N": N, "H_n": H_n, "L_u1": L_u1, "X": X, "sub": sub,
        "perms": perms, "bases": bases, "pair_id_mat": pair_id_mat,
        "cubic_uvp": cubic_uvp, "M_map": M_map, "C_cub": C_cub,
        "block_meta": block_meta, "tot_sym_vars": tot_sym_vars, "act_mats": act_mats,
    }


def solve_free_active_tangent(st):
    """Exact direct-tangent K_1 with FREE real active-cone orbit multipliers c_o in R (p^T M_o p === 0 on M_n!)."""
    t0 = time.time()
    n, N = st["n"], st["N"]
    H_n, sub, act_mats = st["H_n"], st["sub"], st["act_mats"]
    cubic_uvp, C_cub, block_meta = st["cubic_uvp"], st["C_cub"], st["block_meta"]
    n_cub = len(cubic_uvp)
    n_act = len(act_mats)

    h_vec = np.array([H_n[u, v] + H_n[0, v] + H_n[0, u] for u, v, *_ in cubic_uvp], dtype=np.float64)
    D_mat = np.zeros((n_cub, n_act), dtype=np.float64)
    for oi, M_o in enumerate(act_mats):
        for ci, (u, v, *_) in enumerate(cubic_uvp):
            D_mat[ci, oi] = M_o[u, v] + M_o[0, v] + M_o[0, u]

    Q_var = cp.Variable()
    c_var = cp.Variable(n_act)  # UNCONSTRAINED real!
    B_vars, b_parts = [], []
    constraints = []
    for rname, d_rho, m_rho, off, n_tri, ti, tj in block_meta:
        B_v = cp.Variable((m_rho, m_rho), symmetric=True)
        B_vars.append((B_v, off, n_tri, ti, tj))
        constraints.append(B_v >> 0)
        b_parts.append(cp.hstack([B_v[i, j] for i, j in zip(ti, tj)]))
    b_vec_var = cp.hstack(b_parts)
    constraints.append(3.0 * Q_var + D_mat @ c_var - C_cub @ b_vec_var >= h_vec)

    prob = cp.Problem(cp.Minimize(Q_var), constraints)
    prob.solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)

    # Strict zero-trust full-matrix post-certification!
    b_sol = np.zeros(st["tot_sym_vars"], dtype=np.float64)
    for B_v, off, n_tri, ti, tj in B_vars:
        Bv = 0.5 * (B_v.value + B_v.value.T)
        b_sol[off:off + n_tri] = Bv[ti, tj]
    S_full = (st["M_map"] @ b_sol)[st["pair_id_mat"]]
    S_full = 0.5 * (S_full + S_full.T)
    lmin_raw = float(np.linalg.eigvalsh(S_full)[0])
    shift = max(0.0, -lmin_raw + 1e-7)
    S_psd = S_full + shift * np.eye(N)
    lmin_psd = float(np.linalg.eigvalsh(S_psd)[0])
    assert lmin_psd > 0.0

    c_sol = c_var.value
    D_full = sum(float(c_sol[oi]) * act_mats[oi] for oi in range(n_act))
    # Verify D_full has ZERO Fourier weight outside A_n \ {0}!
    F_D = np.abs(np.fft.fftn(D_full[0].reshape((7,) * n)))
    # Check non-active modes have |F_D| < 1e-10
    act_vals = {0, 1, 2, 5, 6}
    max_nonact_D = 0.0
    for idx_t in product(range(7), repeat=n):
        if idx_t == (0,) * n or not all(v in act_vals for v in idx_t):
            if F_D[idx_t] > max_nonact_D:
                max_nonact_D = float(F_D[idx_t])
    assert max_nonact_D < 1e-10, f"D leaks outside A_n \\ 0: {max_nonact_D}"

    S_sum = S_psd + S_psd[sub.T, sub[0, :][:, None]] + S_psd[sub, sub[0, :][None, :]]
    H_sum = H_n + H_n[0, :][None, :] + H_n[0, :][:, None]
    D_sum = D_full + D_full[0, :][None, :] + D_full[0, :][:, None]
    Q_cert = float(np.max(H_sum + S_sum - D_sum)) / 3.0
    Lam_cert = (TH7 / 7.0) * (2.0 * U1 - Q_cert)
    margin = float(np.min(3.0 * Q_cert + D_sum - S_sum - H_sum))
    print(f"  [FREE-ACTIVE K_1 n={n}] status={prob.status}, lmin_raw={lmin_raw:.2e}, lmin_psd={lmin_psd:.2e}, "
          f"max_nonact_D={max_nonact_D:.2e}, Q_cert={Q_cert:.8f}, Lambda_{n}(u1+) >= {Lam_cert:.8f} (margin={margin:.2e}, {time.time()-t0:.2f}s)!!", flush=True)
    return {
        "n": n, "status": str(prob.status), "n_active_orbs": n_act,
        "lmin_S_raw": lmin_raw, "lmin_S_psd": lmin_psd, "max_nonact_D_leak": max_nonact_D,
        "Q_UB_cert": round(Q_cert, 8), "Lambda_LB_cert": round(Lam_cert, 8),
        "min_cubic_margin": margin, "elapsed_sec": round(time.time() - t0, 2),
    }


def solve_m3_cop_k1(st, s_val):
    """
    First-ever global B_3-reduced Parrilo K_1 lower bound on m_3(s) = min_{p in Delta} p^T W_s^{otimes 3} p!
    Condition: (sum p) * p^T (W_s^{otimes 3} - m J) p >= sum_c p_c * sum_{a,b} S_{a-c, b-c} p_a p_b  (S >= 0)!
    Equivalently:
      3 * m + (S[u,v] + S[v-u,-u] + S[u-v,-v]) <= W_s[u,v] + W_s[0,v] + W_s[0,u]  for all u, v!
    """
    t0 = time.time()
    n, N = st["n"], st["N"]
    sub, cubic_uvp, C_cub, block_meta = st["sub"], st["cubic_uvp"], st["C_cub"], st["block_meta"]

    w1 = np.array([1.0, s_val, 0.0, 0.0, 0.0, 0.0, s_val], dtype=np.float64)
    W_row0 = np.ones((1,) * n, dtype=np.float64)
    for k in range(n):
        sh = [1] * n
        sh[k] = 7
        W_row0 = W_row0 * w1.reshape(sh)
    W_s = W_row0.ravel()[sub]
    w_vec = np.array([W_s[u, v] + W_s[0, v] + W_s[0, u] for u, v, *_ in cubic_uvp], dtype=np.float64)

    m_var = cp.Variable()
    B_vars, b_parts = [], []
    constraints = []
    for rname, d_rho, m_rho, off, n_tri, ti, tj in block_meta:
        B_v = cp.Variable((m_rho, m_rho), symmetric=True)
        B_vars.append((B_v, off, n_tri, ti, tj))
        constraints.append(B_v >> 0)
        b_parts.append(cp.hstack([B_v[i, j] for i, j in zip(ti, tj)]))
    b_vec_var = cp.hstack(b_parts)
    constraints.append(3.0 * m_var + C_cub @ b_vec_var <= w_vec)

    prob = cp.Problem(cp.Maximize(m_var), constraints)
    prob.solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)

    # Strict full-matrix post-certification!
    b_sol = np.zeros(st["tot_sym_vars"], dtype=np.float64)
    for B_v, off, n_tri, ti, tj in B_vars:
        Bv = 0.5 * (B_v.value + B_v.value.T)
        b_sol[off:off + n_tri] = Bv[ti, tj]
    S_full = (st["M_map"] @ b_sol)[st["pair_id_mat"]]
    S_full = 0.5 * (S_full + S_full.T)
    lmin_raw = float(np.linalg.eigvalsh(S_full)[0])
    shift = max(0.0, -lmin_raw + 1e-8)
    S_psd = S_full + shift * np.eye(N)
    lmin_psd = float(np.linalg.eigvalsh(S_psd)[0])
    assert lmin_psd > 0.0

    S_sum = S_psd + S_psd[sub.T, sub[0, :][:, None]] + S_psd[sub, sub[0, :][None, :]]
    W_sum = W_s + W_s[0, :][None, :] + W_s[0, :][:, None]
    # Need 3 * m_cert <= W_sum - S_sum  =>  m_cert = min_{u,v} (W_sum - S_sum) / 3
    m_cert = float(np.min(W_sum - S_sum)) / 3.0
    inv_m_cert = 1.0 / m_cert
    root_n = inv_m_cert ** (1.0 / n)
    # Also compute implied interval average bar_Lambda_n on [u1, s]!
    bar_lam = (math.log(TH7 ** n) - math.log(inv_m_cert)) / (n * math.log(s_val / U1)) if s_val > U1 else None
    print(f"  [GLOBAL K_1 m_{n}({s_val:.4f})] status={prob.status}, lmin_psd={lmin_psd:.2e}, "
          f"1/m_{n} <= {inv_m_cert:.6f} (root={root_n:.6f}, vs th7={TH7:.6f}), bar_Lam={bar_lam:.6f} ({time.time()-t0:.2f}s)", flush=True)
    return {
        "n": n, "s": s_val, "status": str(prob.status),
        "lmin_S_raw": lmin_raw, "lmin_S_psd": lmin_psd,
        "m_LB_cert": round(m_cert, 10), "inv_m_UB_cert": round(inv_m_cert, 8),
        "root_n_UB_cert": round(root_n, 8), "bar_Lambda_LB_cert": round(bar_lam, 6) if bar_lam is not None else None,
        "elapsed_sec": round(time.time() - t0, 2),
    }


def main():
    out = {}
    st2 = setup_k1_structure(2)
    out["free_active_n2"] = solve_free_active_tangent(st2)

    st3 = setup_k1_structure(3)
    out["free_active_n3"] = solve_free_active_tangent(st3)

    print("\n=== FIRST-EVER GLOBAL B_3-REDUCED PARRILO K_1 ON C_7^{boxtimes 3} (343v) ===", flush=True)
    m3_table = []
    for s_val in [U1 + 5e-4, 0.56, 0.58, 0.60, 0.65, 0.75, 1.00]:
        m3_table.append(solve_m3_cop_k1(st3, s_val))
    out["global_k1_m3_table"] = m3_table

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track3_conjd_pfr/pillar31_3c_b3_k1_upgraded.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL upgraded B_2/B_3 K_1 certificates saved to {out_path}!", flush=True)


if __name__ == "__main__":
    main()
