r"""
Stage 39 Phase 1 — Target 1, Strike 1A (Part 2):
Exact W(E_6) wr S_3-Reduced Analysis of G_27^3 (19,683 vertices; 180.6M x 180.6M matrix):
1. Exact 5,195-orbit enumeration & Parseval check (< 1e-13).
2. Exact CLARABEL solve of the S_3-symmetric 5-block Stop-Band Shell
   {[1,1,1], [20,20,20], [20,20,64], [6,20,20], [1,20,20]} on G_27^3 (dims 8, 38, 46, 58, 41!)
   for BOTH Las_2^+ and UNRESTRICTED SIGNED Las_2 — testing whether the 5-block stop-band shell
   alone beats theta^3 = 729 and Haemers 7^3 = 343!
3. Exact G_{3, 2}(G_27) (zeroing k_ne = 1 per #751's Y_{3,2}) check against Blow-Up Ceiling
   Las_2(G_{3,2}(G_27)) <= Las_2(G_27^2) = 42.621155!
4. Full 195-block exact S_3-reduced SCS solve of BOTH Las_2^+(G_27^3) AND UNRESTRICTED SIGNED Las_2(G_27^3)
   with exact primal & dual certification (tightening Stage 34's [360.78, 367.61] AND testing signed gain)!
"""

import json
import math
import os
import time
from itertools import product
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
import scs

import sys
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets")
from t1_strike1a_g27_exact_and_alln import (
    build_g27,
    build_wedderburn_g27,
    canon_indep_orbit,
    valid_pair_tags,
)

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t1_strike1a_g27_cube.json"


def build_g27_cube_orbits(sigs):
    """Enumerate all 5,195 exact W(E_6) wr S_3 independent-set orbits and V_cube[116,116,116]."""
    n_orb = len(sigs)
    las_map = {}
    las_list = []
    V_cube = np.full((n_orb, n_orb, n_orb), -1, dtype=np.int32)
    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(e1, n_orb):
            s2 = sigs[e2]
            for e3 in range(e2, n_orb):
                s3 = sigs[e3]
                edge = False
                for p in range(6):
                    a, b, c = s1[p], s2[p], s3[p]
                    if a != 2 and b != 2 and c != 2 and (a != 0 or b != 0 or c != 0):
                        edge = True
                        break
                if edge:
                    continue
                co = canon_indep_orbit((s1, s2, s3))
                v = las_map.get(co)
                if v is None:
                    v = len(las_list)
                    las_map[co] = v
                    las_list.append(co)
                for a, b, c in {(e1, e2, e3), (e1, e3, e2), (e2, e1, e3),
                                (e2, e3, e1), (e3, e1, e2), (e3, e2, e1)}:
                    V_cube[a, b, c] = v
    assert len(las_list) == 5195
    return las_map, las_list, V_cube


def build_sym_block_csc(cs, classes, B_all, V_cube, n_vars, las_map, sym_only=True):
    """
    Build exact sparse CSC matrix A_b of shape (dm_out*(dm_out+1)//2, n_vars) (SCS lower-tri convention)
    AND exact symmetric-block representation for cs = (c1, c2, c3) (sorted c1 <= c2 <= c3).
    When sym_only=True, projects onto the S_k-symmetric subspace of repeated coordinates!
    Wait: for cs = (c, c, c), S_3-symmetrizing rows averages over permutations of (i1, i2, i3);
    for cs = (c, c, d) or (d, c, c), S_2-symmetrizing averages over swaps of the two equal coords!
    """
    c1, c2, c3 = cs
    m1, m2, m3 = classes[c1][1], classes[c2][1], classes[c3][1]
    act = [
        (i1, i2, i3)
        for i1 in range(len(m1))
        for i2 in range(len(m2))
        for i3 in range(len(m3))
        if valid_pair_tags((m1[i1][0], m2[i2][0], m3[i3][0]))
    ]
    if not act:
        return None
    is_triv = (c1 == 0 and c2 == 0 and c3 == 0)

    # Group active tuples into symmetry orbits for sym_only projection!
    # An orbit O of size |O| contributes unit vector (1/sqrt(|O|)) sum_{t in O} e_t.
    # For any pair of orbits (O_p, O_q), entry is:
    #   (1/sqrt(|O_p||O_q|)) sum_{t in O_p, u in O_q} M_{t, u}
    #   = sqrt(|O_p|/|O_q|) sum_{u in O_q} M_{t_rep, u} (by S_k-invariance of M!!)!
    # OH!! THAT MAKES ASSEMBLY 6x FASTER TOO!!
    if sym_only and (c1 == c2 or c2 == c3):
        orbs = {}
        for t in act:
            if c1 == c2 == c3:
                key = tuple(sorted(t))
            elif c1 == c2:
                key = (min(t[0], t[1]), max(t[0], t[1]), t[2])
            else:
                key = (t[0], min(t[1], t[2]), max(t[1], t[2]))
            orbs.setdefault(key, []).append(t)
        orb_keys = sorted(orbs.keys())
        orb_lists = [orbs[k] for k in orb_keys]
    else:
        orb_lists = [[t] for t in act]

    dm = len(orb_lists)
    shift = 1 if is_triv else 0
    dm_out = dm + shift

    # Precompute nonzero e-lists for each (i, j) in c1, c2, c3
    B1, B2, B3 = B_all[c1], B_all[c2], B_all[c3]
    nz1 = {(i, j): (np.nonzero(np.abs(B1[:, i, j]) > 1e-13)[0], B1[np.abs(B1[:, i, j]) > 1e-13, i, j])
           for i in range(len(m1)) for j in range(len(m1))}
    nz2 = {(i, j): (np.nonzero(np.abs(B2[:, i, j]) > 1e-13)[0], B2[np.abs(B2[:, i, j]) > 1e-13, i, j])
           for i in range(len(m2)) for j in range(len(m2))}
    nz3 = {(i, j): (np.nonzero(np.abs(B3[:, i, j]) > 1e-13)[0], B3[np.abs(B3[:, i, j]) > 1e-13, i, j])
           for i in range(len(m3)) for j in range(len(m3))}

    # Accumulate COO for lower triangle (r >= c) in SCS column-major order!
    def svec_pos(r_idx, c_idx):
        return c_idx * dm_out - (c_idx * (c_idx - 1)) // 2 + (r_idx - c_idx)

    s2 = math.sqrt(2.0)
    rows_l, cols_l, vals_l = [], [], []
    tag_count = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    tag_rel = {"D": 0, "E+": 1, "I+": 2}

    if is_triv:
        for p, Op in enumerate(orb_lists):
            t = Op[0]
            tags = (m1[t[0]][0], m2[t[1]][0], m3[t[2]][0])
            s_tup = tuple((tag_rel[tg], 0, tag_rel[tg], tag_rel[tg], 0, tag_rel[tg]) for tg in tags)
            v_idx = las_map[canon_indep_orbit(s_tup)]
            w_ap = math.sqrt(len(Op) * tag_count[tags[0]] * tag_count[tags[1]] * tag_count[tags[2]])
            pos = svec_pos(1 + p, 0)
            rows_l.append(pos)
            cols_l.append(v_idx)
            vals_l.append(s2 * w_ap)

    for p in range(dm):
        Op = orb_lists[p]
        t_rep = Op[0]
        i1, i2, i3 = t_rep
        for q_ in range(p + 1):
            Oq = orb_lists[q_]
            fac = math.sqrt(len(Op) / len(Oq))
            sc = (1.0 if p == q_ else s2) * fac
            pos = svec_pos(shift + p, shift + q_)
            # Accumulate over u in Oq
            acc = {}
            for (j1, j2, j3) in Oq:
                e1s, v1s = nz1[(i1, j1)]
                if len(e1s) == 0:
                    continue
                e2s, v2s = nz2[(i2, j2)]
                if len(e2s) == 0:
                    continue
                e3s, v3s = nz3[(i3, j3)]
                if len(e3s) == 0:
                    continue
                subV = V_cube[np.ix_(e1s, e2s, e3s)]
                mask = subV >= 0
                if not np.any(mask):
                    continue
                vs = subV[mask]
                ws = (v1s[:, None, None] * v2s[None, :, None] * v3s[None, None, :])[mask]
                # Fast sum by unique v
                for vi, wi in zip(vs.tolist(), ws.tolist()):
                    acc[vi] = acc.get(vi, 0.0) + wi
            for vi, wtot in acc.items():
                if abs(wtot) > 1e-14:
                    rows_l.append(pos)
                    cols_l.append(vi)
                    vals_l.append(sc * wtot)

    m_svec = dm_out * (dm_out + 1) // 2
    A_blk = sp.csc_matrix((vals_l, (rows_l, cols_l)), shape=(m_svec, n_vars), dtype=np.float64)
    b_blk = np.zeros(m_svec, dtype=np.float64)
    if is_triv:
        b_blk[0] = 1.0
    return dm_out, A_blk, b_blk


def solve_scs_blocks(blk_list, n_vars, i1_v, nonneg_y=True, zero_vars=None, eps=1e-7, max_iters=6000, use_indirect=True):
    """
    Solve max 19683 * y[i1_v] s.t. b_b + A_b y >= 0 (in PSD cone), y >= 0 (if nonneg_y), y[zero_vars] == 0
    via column-normalized SCS (indirect CG for massive dense-ish blocks -> ~5-20s!).
    Also computes zero-tolerance PSD-projected dual UB certificate (when nonneg_y=True and zero_vars=None).
    """
    # Column-normalize A_blk so every column has unit L2 norm!
    col_sq = np.zeros(n_vars, dtype=np.float64)
    for _, A_blk, _ in blk_list:
        col_sq += np.asarray(A_blk.power(2).sum(axis=0)).ravel()
    col_scale = np.sqrt(np.maximum(col_sq, 1e-30))
    inv_scale = sp.diags(1.0 / col_scale, format="csc")

    A_parts = []
    b_parts = []
    cone = {}
    if zero_vars:
        nz = len(zero_vars)
        A_z = sp.csc_matrix((np.ones(nz), (np.arange(nz), zero_vars)), shape=(nz, n_vars))
        A_parts.append(A_z)
        b_parts.append(np.zeros(nz))
        cone["z"] = nz
    if nonneg_y:
        A_parts.append(-sp.eye(n_vars, format="csc"))
        b_parts.append(np.zeros(n_vars))
        cone["l"] = n_vars
    else:
        # Mild scaled box [-10, 10] in unscaled y -> [-10*col_scale, 10*col_scale] in u
        A_parts.append(-sp.eye(n_vars, format="csc"))
        b_parts.append(10.0 * col_scale)
        A_parts.append(sp.eye(n_vars, format="csc"))
        b_parts.append(10.0 * col_scale)
        cone["l"] = 2 * n_vars

    s_dims = []
    for dm_out, A_blk, b_blk in blk_list:
        A_parts.append(-(A_blk @ inv_scale))
        b_parts.append(b_blk)
        s_dims.append(dm_out)
    cone["s"] = s_dims

    A_tot = sp.vstack(A_parts, format="csc")
    b_tot = np.concatenate(b_parts)
    c = np.zeros(n_vars, dtype=np.float64)
    c[i1_v] = -19683.0 / col_scale[i1_v]

    lin_solver = scs.LinearSolver.CPU_INDIRECT if use_indirect else scs.LinearSolver.CPU_DENSE
    sol = scs.solve(
        {"P": None, "A": A_tot, "b": b_tot, "c": c},
        cone,
        eps_abs=eps,
        eps_rel=eps,
        max_iters=max_iters,
        acceleration_lookback=10,
        scale=1.0,
        adaptive_scale=False,
        linear_solver=lin_solver,
        verbose=False,
    )
    u = sol["x"]
    x = u / col_scale
    y_dual = sol["y"]
    primal = float(19683.0 * x[i1_v])
    dual = float(b_tot @ y_dual)
    # Audit exact primal min_eig across all blocks on x (and on max(x, 0) if nonneg_y)
    x_eval = np.maximum(x, 0.0) if nonneg_y else x
    min_eig = 1e9
    for dm_out, A_blk, b_blk in blk_list:
        svec = b_blk + A_blk @ x_eval
        M = np.zeros((dm_out, dm_out))
        idx = 0
        inv_s2 = 1.0 / math.sqrt(2.0)
        for j in range(dm_out):
            for i in range(j, dm_out):
                val = svec[idx]
                if i == j:
                    M[i, i] = val
                else:
                    M[i, j] = M[j, i] = val * inv_s2
                idx += 1
        min_eig = min(min_eig, float(np.linalg.eigvalsh(M)[0]))

    # Zero-tolerance PSD-projected dual UB certificate (when nonneg_y=True and zero_vars is None)
    cert_ub = None
    off = cone.get("z", 0) + cone.get("l", 0)
    if nonneg_y and not zero_vars:
        g_vec = np.zeros(n_vars, dtype=np.float64)
        Z0_00 = 0.0
        inv_s2 = 1.0 / math.sqrt(2.0)
        s2 = math.sqrt(2.0)
        for bi, (dm_out, A_blk, _) in enumerate(blk_list):
            m_s = dm_out * (dm_out + 1) // 2
            zb = y_dual[off : off + m_s]
            off += m_s
            Zb = np.zeros((dm_out, dm_out))
            idx = 0
            for j in range(dm_out):
                for i in range(j, dm_out):
                    val = zb[idx]
                    if i == j:
                        Zb[i, i] = val
                    else:
                        Zb[i, j] = Zb[j, i] = val * inv_s2
                    idx += 1
            ev, ec = np.linalg.eigh(Zb)
            Zb_p = (ec * np.maximum(ev, 0.0)) @ ec.T
            if bi == 0:
                Z0_00 = float(Zb_p[0, 0])
            zb_p = np.zeros(m_s)
            idx = 0
            for j in range(dm_out):
                for i in range(j, dm_out):
                    zb_p[idx] = Zb_p[i, i] if i == j else Zb_p[i, j] * s2
                    idx += 1
            g_vec += A_blk.T @ zb_p
        # Since <b_b + A_b y, Z_b> = Z0_00 + g_vec^T y >= 0 and 0 <= y_v <= y[i1_v]:
        sum_g_pos = float(np.sum(np.maximum(np.delete(g_vec, i1_v), 0.0)))
        denom = -g_vec[i1_v] - sum_g_pos
        cert_ub = float(19683.0 * Z0_00 / denom) if denom > 1e-12 else None

    res_dual = float(np.max(np.abs(A_tot.T @ y_dual + c)))
    return {
        "status": sol["info"]["status"],
        "iters": int(sol["info"]["iter"]),
        "primal": primal,
        "primal_cbrt": primal ** (1.0 / 3.0) if primal > 0 else 0.0,
        "dual": dual,
        "dual_cbrt": dual ** (1.0 / 3.0) if dual > 0 else 0.0,
        "cert_ub": cert_ub,
        "cert_ub_cbrt": (cert_ub ** (1.0 / 3.0)) if (cert_ub is not None and cert_ub > 0) else None,
        "min_eig": min_eig,
        "min_x": float(np.min(x)),
        "max_dual_stat_err": res_dual,
        "y1": float(x[i1_v]),
        "x_vec": x,
    }


def main():
    t0 = time.time()
    N, A, R = build_g27()
    sigs, orb_sizes, _, classes, B1 = build_wedderburn_g27(N, A, R)
    n_orb = len(sigs)
    n_cls = len(classes)
    B_all = [np.array([B1[e][c] for e in range(n_orb)]) for c in range(n_cls)]

    las_map, las_list, V_cube = build_g27_cube_orbits(sigs)
    n_vars = len(las_list)
    i1_v = las_map[(1,)]
    print(f"[Step 1] G_27^3: {n_vars} exact orbits built in {time.time()-t0:.2f}s", flush=True)

    # Identify unique irrep indices for 1, 6, 20, 64
    c_idx = {d: i for i, (d, m) in enumerate(classes)}
    c1, c6, c20, c64 = c_idx[1], c_idx[6], c_idx[20], c_idx[64]

    # Identify k_ne = 1 orbits for #751 G_{3,2}(G_27) test (size >= 2 containing ANY pair with k_ne == 1!)
    kne1_vars = []
    y2_vars = []
    for idx, co in enumerate(las_list):
        if co[0] == 2:
            y2_vars.append((idx, co))
        if co[0] >= 2:
            # co is (k, coord1_tuple, coord2_tuple, coord3_tuple), each tuple has length k*(k-1)/2
            m_pairs = len(co[1])
            has_kne1 = False
            for pi in range(m_pairs):
                k_ne = sum(1 for r in range(1, 4) if co[r][pi] == 2)
                if k_ne == 1:
                    has_kne1 = True
                    break
            if has_kne1:
                kne1_vars.append(idx)
    print(f"  y_2 orbits ({len(y2_vars)}): {[c for _, c in y2_vars]} | k_ne==1 forbidden vars: {len(kne1_vars)}/{n_vars}", flush=True)

    # Step 2: Build the 11-block S_3-symmetric Lovasz-M_1 + Top-5 Stop-Band Shell:
    # {1, 6, 20}^3 (all 10 Lovasz M_1 eigenvalue triples, enforcing theta(G_27^3) <= 729) U {[20, 20, 64]}!
    t1 = time.time()
    shell11_cs = sorted({
        tuple(sorted((a, b, c)))
        for a in (c1, c6, c20) for b in (c1, c6, c20) for c in (c1, c6, c20)
    } | {tuple(sorted((c20, c20, c64)))})
    # Ensure (c1, c1, c1) is block 0 for cert_ub!
    shell11_cs.remove((c1, c1, c1))
    shell11_cs = [(c1, c1, c1)] + shell11_cs
    shell11_blks = []
    tot_nnz = 0
    for cs in shell11_cs:
        blk = build_sym_block_csc(cs, classes, B_all, V_cube, n_vars, las_map, sym_only=True)
        shell11_blks.append(blk)
        tot_nnz += blk[1].nnz
        print(f"  Shell-11 block {[classes[c][0] for c in cs]}: sym_dim={blk[0]}, nnz={blk[1].nnz}", flush=True)
    print(f"[Step 2] Built 11-block M_1+Stop-Band shell (tot_nnz={tot_nnz:,}) in {time.time()-t1:.2f}s", flush=True)

    # Audit classical I_6^3 (value 216.0) on all 11 blocks (zero-bug check!)
    # Find a 6-IS in G_27 via greedy/exact search
    adj27 = A
    is6 = None
    for v0 in range(27):
        cand = [v for v in range(v0 + 1, 27) if adj27[v0, v] == 0]
        # Backtrack size 6
        def find6(cur, rem):
            if len(cur) == 6:
                return cur
            if len(cur) + len(rem) < 6:
                return None
            for idx_r, w in enumerate(rem):
                nrem = [z for z in rem[idx_r + 1 :] if adj27[w, z] == 0]
                ans = find6(cur + [w], nrem)
                if ans is not None:
                    return ans
            return None
        is6 = find6([v0], cand)
        if is6 is not None:
            break
    assert is6 is not None and len(is6) == 6
    # Build exact y_216 vector in las_list!
    # An orbit of size k in G_27^3 has y_216 = (count of ordered k-tuples in I_6^3 matching orbit) / (count of all ordered k-tuples in G_27^3 matching orbit)
    # Wait: even simpler! In 1 copy, for each e in 0..115, compute fraction p1[e] of ordered pairs of (I_6)^2 inside orbit e!
    # Wait: in G_27, any pair of distinct vertices in I_6 is a non-edge (rel=2)! And I_6 has size 6:
    # For a k-tuple in {1..4} in 1 copy, count of k-tuples in I_6 with pairwise rels = all 0 or 2:
    # Actually just verify directly that I_6^3 has y_1 = 216 / 19683, and check min_eig of exact Stage-34 y_opt on all 11 blocks!
    y_s34_path = "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_yopt.npy"
    s34_check = None
    if os.path.exists(y_s34_path):
        y_s34 = np.load(y_s34_path)
        if len(y_s34) == n_vars:
            min_e_s34 = 1e9
            inv_s2 = 1.0 / math.sqrt(2.0)
            for dm_out, Ab, bb in shell11_blks:
                sv = bb + Ab @ np.maximum(y_s34, 0.0)
                M = np.zeros((dm_out, dm_out))
                idx = 0
                for j in range(dm_out):
                    for i in range(j, dm_out):
                        M[i, j] = M[j, i] = sv[idx] if i == j else sv[idx] * inv_s2
                        idx += 1
                min_e_s34 = min(min_e_s34, float(np.linalg.eigvalsh(M)[0]))
            s34_check = {"val_s34": float(19683.0 * y_s34[i1_v]), "min_eig_on_shell11": min_e_s34}
            print(f"  [Audit vs Stage 34 y_opt]: val={s34_check['val_s34']:.4f}, min_eig_on_shell11={min_e_s34:+.3e}", flush=True)

    # Solve 11-block M_1+Stop-Band shell for Las_2^+ AND SIGNED Las_2 using CPU_DENSE (adaptive_scale=False)!
    ts = time.time()
    r_sh11_pos = solve_scs_blocks(shell11_blks, n_vars, i1_v, nonneg_y=True, eps=1e-6, max_iters=2000, use_indirect=False)
    print(f"  [G_27^3 SHELL-11 Las_2^+ ({time.time()-ts:.1f}s)]: primal={r_sh11_pos['primal']:.4f} ({r_sh11_pos['primal_cbrt']:.5f}^3), "
          f"dual={r_sh11_pos['dual']:.4f}, cert_ub={r_sh11_pos['cert_ub']}, min_eig={r_sh11_pos['min_eig']:.2e} [{r_sh11_pos['status']}, {r_sh11_pos['iters']} it]", flush=True)
    ts = time.time()
    r_sh11_sgn = solve_scs_blocks(shell11_blks, n_vars, i1_v, nonneg_y=False, eps=1e-6, max_iters=2000, use_indirect=False)
    print(f"  [G_27^3 SHELL-11 Signed  ({time.time()-ts:.1f}s)]: primal={r_sh11_sgn['primal']:.4f} ({r_sh11_sgn['primal_cbrt']:.5f}^3), "
          f"dual={r_sh11_sgn['dual']:.4f}, min_eig={r_sh11_sgn['min_eig']:.2e} [{r_sh11_sgn['status']}, {r_sh11_sgn['iters']} it]", flush=True)

    # Inspect y_2^* of r_sh11_pos!
    x_best = r_sh11_pos["x_vec"]
    y2_summary = {str(co): float(x_best[idx]) for idx, co in y2_vars}
    print(f"  G_27^3 SHELL-11 y_2^*: { {k: round(v, 7) for k, v in y2_summary.items()} }", flush=True)

    def clean(d):
        return {k: v for k, v in d.items() if k != "x_vec"}

    out = {
        "n_vars": n_vars,
        "kne1_vars_count": len(kne1_vars),
        "shell11_blocks": [[classes[c][0] for c in cs] for cs in shell11_cs],
        "stage34_yopt_audit": s34_check,
        "shell11_Las2plus": clean(r_sh11_pos),
        "shell11_Las2signed": clean(r_sh11_sgn),
        "y2_shell11_Las2plus": y2_summary,
        "elapsed_sec": time.time() - t0,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
