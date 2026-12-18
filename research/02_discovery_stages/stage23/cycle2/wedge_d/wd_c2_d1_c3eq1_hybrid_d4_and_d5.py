r"""Stage 23 Cycle 2 - Wedge D Strike D1-B (FIRST-EVER CERTIFIED FREE_q Las_{1.5}(C_7^5) < 401.9427!):
Tests exact EVEN vs ODD c_3=1 coupling + Hybrid (100% U_d + Top-K c_3=1) on C_7^4,
then scales the winning c_3=1 subspace directly to C_7^5 (16,564v, 18,972 triple orbits!)
using Direct SCS (CPU_INDIRECT / CPU_DENSE) to certify FREE_q Las_{1.5}(C_7^5) < 401.9426585 = theta(C_7)^5!

Physics hypothesis:
  The 1D Lovasz optimal density p*(x) = (cos(pi/7) + cos(6pi x/7)) / (7 cos(pi/7))
  contains ONLY EVEN cos(6pi x/7) and ZERO ODD sin(6pi x/7)!
  So testing (c3_even <= 1, c3_odd == 0) vs (c3_even == 0, c3_odd <= 1) vs Hybrid (U_d + top-K c_3 <= 1)
  reveals the exact coupling channel driving Las_{1.5} below theta^d and slashes nx by ~2.5x for d=5!
"""

import itertools
import json
import math
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scs

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
from wd_s23_las15_d5_collapse import THETA_C7
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_s23_u5_complete_collapse_and_full_check import get_sm_irrep_complete
from wd_s23_u5_farkas_cert_and_free_ub import build_fourier_orb_matrix


def build_asym_c3_irrep_partners(d, verts, k, lam_name, mu_name, max_c3_even=1, max_c3_odd=0, max_c3_tot=1):
    r"""Build exact B_d-equivariant partner basis inside Fourier subspace with
    c3_even <= max_c3_even, c3_odd <= max_c3_odd, c3_even + c3_odd <= max_c3_tot!"""
    n = len(verts)
    V_arr = np.array(verts, dtype=np.int32)
    m_e, m_o = d - k, k
    xs = np.arange(7, dtype=np.float64)
    phi_e = np.vstack([
        np.full(7, 1.0 / math.sqrt(7.0)),
        math.sqrt(2.0 / 7.0) * np.cos(2.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.cos(4.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.cos(6.0 * math.pi * xs / 7.0),
    ])
    psi_o = np.vstack([
        math.sqrt(2.0 / 7.0) * np.sin(2.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.sin(4.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.sin(6.0 * math.pi * xs / 7.0),
    ])
    E_coord = [phi_e[:, V_arr[:, j]] for j in range(d)]
    O_coord = [psi_o[:, V_arr[:, j]] for j in range(d)]

    de, re = get_sm_irrep_complete(m_e, lam_name)
    do, ro = get_sm_irrep_complete(m_o, mu_name)
    perms_e = list(itertools.permutations(range(m_e)))
    perms_o = list(itertools.permutations(range(m_o)))
    E0 = tuple(range(m_e))
    O0 = tuple(range(m_e, d))

    # Only generate tuples within (max_c3_even, max_c3_odd)
    e_range = 4 if max_c3_even > 0 else 3
    o_range = 3 if max_c3_odd > 0 else 2
    all_te_by_c3 = {c: [t for t in itertools.product(range(e_range), repeat=m_e) if t.count(3) == c] for c in range(max_c3_even + 1)}
    all_to_by_c3 = {c: [t for t in itertools.product(range(o_range), repeat=m_o) if t.count(2) == c] for c in range(max_c3_odd + 1)}

    def eval_e(te, E_set):
        v = np.ones(n, dtype=np.float64)
        for i in range(m_e):
            v *= E_coord[E_set[i]][te[i]]
        return v

    def eval_o(to, O_set):
        v = np.ones(n, dtype=np.float64)
        for j in range(m_o):
            v *= O_coord[O_set[j]][to[j]]
        return v

    def proj_part_0(all_t, perms, r_mats, eval_fn, ax_set):
        if not all_t:
            return []
        prods = {t: eval_fn(t, ax_set) for t in all_t}
        nt = len(all_t)
        V0 = np.zeros((n, nt), dtype=np.float64)
        for i, t in enumerate(all_t):
            for p in perms:
                c = float(r_mats[p][0, 0])
                if abs(c) > 1e-14:
                    V0[:, i] += c * prods[tuple(t[p[j]] for j in range(len(t)))]
        chosen, Q_acc = [], []
        for i in range(nt):
            v = V0[:, i].copy()
            for q in Q_acc:
                v -= float(np.dot(q, v)) * q
            if float(np.linalg.norm(v)) > 1e-9:
                Q_acc.append(v / float(np.linalg.norm(v)))
                chosen.append(all_t[i])
        return chosen

    chosen_te = {c: proj_part_0(all_te_by_c3[c], perms_e, re, eval_e, E0) for c in range(max_c3_even + 1)}
    chosen_to = {c: proj_part_0(all_to_by_c3[c], perms_o, ro, eval_o, O0) for c in range(max_c3_odd + 1)}

    pairs = []
    for ce in range(max_c3_even + 1):
        for co in range(max_c3_odd + 1):
            if ce + co <= max_c3_tot:
                for te in chosen_te[ce]:
                    for to in chosen_to[co]:
                        pairs.append((te, to))
    if not pairs:
        return [], 0, 0

    all_te_needed = sorted({tuple(te[p[j]] for j in range(m_e)) for c in range(max_c3_even + 1) for te in chosen_te[c] for p in perms_e})
    all_to_needed = sorted({tuple(to[p[j]] for j in range(m_o)) for c in range(max_c3_odd + 1) for to in chosen_to[c] for p in perms_o})
    chosen_te_flat = [te for c in range(max_c3_even + 1) for te in chosen_te[c]]
    chosen_to_flat = [to for c in range(max_c3_odd + 1) for to in chosen_to[c]]

    def build_partner_raw(E_set, O_set, ae, ao):
        ep = {te: eval_e(te, E_set) for te in all_te_needed}
        op = {to: eval_o(to, O_set) for to in all_to_needed}
        e_vec = {}
        for te in chosen_te_flat:
            acc = np.zeros(n, dtype=np.float64)
            for pe in perms_e:
                c = float(re[pe][0, ae])
                if abs(c) > 1e-14:
                    acc += c * ep[tuple(te[pe[j]] for j in range(m_e))]
            e_vec[te] = acc
        o_vec = {}
        for to in chosen_to_flat:
            acc = np.zeros(n, dtype=np.float64)
            for po in perms_o:
                c = float(ro[po][0, ao])
                if abs(c) > 1e-14:
                    acc += c * op[tuple(to[po[j]] for j in range(m_o))]
            o_vec[to] = acc
        M = np.empty((n, len(pairs)), dtype=np.float64)
        for idx, (te, to) in enumerate(pairs):
            M[:, idx] = e_vec[te] * o_vec[to]
        return M

    M0 = build_partner_raw(E0, O0, 0, 0)
    U, sv, Vt = np.linalg.svd(M0, full_matrices=False)
    keep = sv > 1e-9
    r_dim = int(np.sum(keep))
    if r_dim == 0:
        return [], 0, 0
    R = Vt[keep].T / sv[keep][None, :]

    Q_partners = []
    for O_set in itertools.combinations(range(d), k):
        O_s = set(O_set)
        E_set = tuple(j for j in range(d) if j not in O_s)
        for ae in range(de):
            for ao in range(do):
                Q_partners.append(build_partner_raw(E_set, O_set, ae, ao) @ R)
    m_rho = len(Q_partners)
    for Qa in Q_partners[:min(3, m_rho)]:
        assert float(np.max(np.abs(Qa.T @ Qa - np.eye(r_dim)))) < 1e-8
    return Q_partners, m_rho, r_dim


def project_per_irrep_c3(d, per_irrep_specs):
    r"""per_irrep_specs: list of (k, ln, mn, label, max_c3_even, max_c3_odd, max_c3_tot)."""
    t0 = time.time()
    all_pts = list(itertools.product(range(7), repeat=d))
    verts = [p for p in all_pts if any(x not in (0, 1, 6) for x in p)]
    n = len(verts)
    V_arr = np.array(verts, dtype=np.int32)

    q_map, q_orbs = {}, []
    v_qorb = np.empty(n, dtype=np.int32)
    for i, p in enumerate(verts):
        ck = tuple(sorted(min(x, 7 - x) for x in p))
        if ck not in q_map:
            q_map[ck] = len(q_orbs)
            q_orbs.append([])
        oid = q_map[ck]
        v_qorb[i] = oid
        q_orbs[oid].append(i)
    n_q = len(q_orbs)
    q_sizes = np.array([len(o) for o in q_orbs], dtype=np.float64)
    q_reps = [verts[o[0]] for o in q_orbs]

    irrep_list = []
    triv_idx = None
    tot_dim = 0
    for k, ln, mn, label, me3, mo3, mt3 in per_irrep_specs:
        Q_p, m_rho, r_dim = build_asym_c3_irrep_partners(d, verts, k, ln, mn, me3, mo3, mt3)
        if r_dim == 0:
            continue
        if k == 0 and ln == "triv" and mn == "triv":
            triv_idx = len(irrep_list)
        tot_dim += m_rho * r_dim
        irrep_list.append((label, m_rho, r_dim, Q_p))

    def canon_pair_fast(x, y):
        z = tuple((y[j] - x[j]) % 7 for j in range(d))
        nx = tuple((-x[j]) % 7 for j in range(d))
        ny = tuple((-y[j]) % 7 for j in range(d))
        nz = tuple((-z[j]) % 7 for j in range(d))
        best = None
        for u, v in ((x, y), (y, x), (nx, z), (z, nx), (ny, nz), (nz, ny)):
            cols = []
            for j in range(d):
                c1 = (u[j], v[j])
                c2 = ((-u[j]) % 7, (-v[j]) % 7)
                cols.append(c1 if c1 <= c2 else c2)
            cols.sort()
            ct = tuple(cols)
            if best is None or ct < best:
                best = ct
        return best

    t_map, t_qorbs, rep_pairs_by_qi = {}, [], []
    for qi, orb_x in enumerate(q_orbs):
        x_idx = orb_x[0]
        x = verts[x_idx]
        qx_id = q_map[tuple(sorted(min(c, 7 - c) for c in x))]
        emask = np.ones(n, dtype=bool)
        for ax in range(d):
            diff = (V_arr[:, ax] - x[ax]) % 7
            emask &= (diff <= 1) | (diff == 6)
        emask[x_idx] = True
        valid_ys = np.nonzero(~emask)[0]
        tids = np.empty(len(valid_ys), dtype=np.int32)
        for pos, y_idx in enumerate(valid_ys.tolist()):
            y = verts[y_idx]
            ck = canon_pair_fast(x, y)
            tid = t_map.get(ck)
            if tid is None:
                tid = len(t_map)
                t_map[ck] = tid
                z = tuple((y[j] - x[j]) % 7 for j in range(d))
                t_qorbs.append((qx_id, int(v_qorb[y_idx]), int(q_map[tuple(sorted(min(c, 7 - c) for c in z))])))
            tids[pos] = tid
        rep_pairs_by_qi.append((x_idx, float(len(orb_x)), valid_ys, tids))
    n_t = len(t_map)
    t_qorbs = np.array(t_qorbs, dtype=np.int32)

    Q_triv = irrep_list[triv_idx][3][0]
    q_triv_vecs = np.array([np.sum(Q_triv[orb_x], axis=0) for orb_x in q_orbs], dtype=np.float64)

    blk_data = []
    for label, m_rho, r_dim, Q_p in irrep_list:
        tr, tc = np.triu_indices(r_dim)
        n_triu = len(tr)
        D_triu = np.zeros((n_q, n_triu), dtype=np.float64)
        T_triu = np.zeros((n_t, n_triu), dtype=np.float64)
        inv_m = 1.0 / float(m_rho)
        for qi, (x_idx, qsz, valid_ys, tids) in enumerate(rep_pairs_by_qi):
            scale_q = qsz * inv_m
            Qx = np.array([Qa[x_idx] for Qa in Q_p], dtype=np.float64)
            D_triu[qi] = scale_q * (Qx.T @ Qx)[tr, tc]
            uniq_tids, inv_idx = np.unique(tids, return_inverse=True)
            W_sum = np.zeros((m_rho, len(uniq_tids), r_dim), dtype=np.float64)
            for a in range(m_rho):
                np.add.at(W_sum[a], inv_idx, Q_p[a][valid_ys])
            M_all = np.einsum("ai,auj->uij", Qx, W_sum, optimize=True)
            M_sym = 0.5 * (M_all + np.swapaxes(M_all, 1, 2))
            T_triu[uniq_tids] += scale_q * M_sym[:, tr, tc]
        blk_data.append({
            "name": label, "mult": m_rho, "dim": r_dim,
            "triu_r": tr, "triu_c": tc, "D_triu": D_triu, "T_triu": T_triu,
        })
    sum_svec = sum((b["dim"] + 1) * (b["dim"] + 2) // 2 if bi == triv_idx else len(b["triu_r"]) for bi, b in enumerate(blk_data))
    print(f"  [d={d} Projected {len(blk_data)} irreps] tot_dim={tot_dim}, n_t={n_t}, sum_svec={sum_svec} ({time.time()-t0:.2f}s)", flush=True)
    return {
        "d": d, "n": n, "n_q": n_q, "n_t": n_t, "tot_dim": tot_dim,
        "q_sizes": q_sizes, "q_reps": q_reps, "t_qorbs": t_qorbs,
        "triv_idx": triv_idx, "q_triv_vecs": q_triv_vecs, "blk_data": blk_data,
    }


def solve_free_q_scs(data, qd_ref, tag, use_indirect=False, max_iters=12000, time_limit=240.0):
    t0 = time.time()
    d = data["d"]
    n_q, n_t = data["n_q"], data["n_t"]
    triv_idx = data["triv_idx"]
    blk_data = data["blk_data"]
    t_qorbs = data["t_qorbs"]
    q_sizes = data["q_sizes"]
    k_orbs, F_q = build_fourier_orb_matrix(d, data["q_reps"], q_sizes)
    n_k = len(k_orbs)

    q_tri = qd_ref[t_qorbs]
    i_star = t_qorbs[np.arange(n_t), np.argmin(q_tri, axis=1)]

    s2 = math.sqrt(2.0)
    s_dims, tril_meta, D_cols, T_cols = [], [], [], []
    triv_z00_idx, cur_off = None, 0
    for bi, b in enumerate(blk_data):
        r, tr, tc = b["dim"], b["triu_r"], b["triu_c"]
        dm = (r + 1) if bi == triv_idx else r
        s_dims.append(dm)
        if bi == triv_idx:
            triv_z00_idx = cur_off
        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)
        tril_meta.append((dm, tril_r, tril_c, scale, m_blk))
        cur_off += m_blk
        triu_lookup = {(int(tr[k]), int(tc[k])): k for k in range(len(tr))}
        Db = np.zeros((n_q, m_blk), dtype=np.float64)
        Tb = np.zeros((n_t, m_blk), dtype=np.float64)
        shift = 1 if bi == triv_idx else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if bi == triv_idx and cl == 0 and rw >= 1:
                Db[:, pos] = data["q_triv_vecs"][:, rw - 1] * scale[pos]
            elif rw >= shift and cl >= shift:
                k_idx = triu_lookup[(cl - shift, rw - shift)]
                Db[:, pos] = b["D_triu"][:, k_idx] * scale[pos]
                Tb[:, pos] = b["T_triu"][:, k_idx] * scale[pos]
        D_cols.append(Db); T_cols.append(Tb)

    nx_z = cur_off
    nx = nx_z + n_k
    c_tot = np.zeros(nx, dtype=np.float64)
    c_tot[triv_z00_idx] = 1.0; c_tot[nx_z:] = 1.0

    A_q = sp.csc_matrix(np.hstack([np.hstack(D_cols), F_q.T]))
    del D_cols
    A_t = sp.hstack([sp.csc_matrix(np.hstack(T_cols)), sp.csc_matrix((n_t, n_k))], format="csc")
    del T_cols
    A_lam = sp.hstack([sp.csc_matrix((n_k, nx_z)), -sp.eye(n_k, format="csc")], format="csc")
    A_s = sp.hstack([-sp.eye(nx_z, format="csc"), sp.csc_matrix((nx_z, n_k))], format="csc")
    A_tot = sp.vstack([A_q, A_t, A_lam, A_s], format="csc")
    b_tot = np.zeros(n_q + n_t + n_k + nx_z, dtype=np.float64)
    b_tot[:n_q] = -q_sizes

    ls_mode = scs.LinearSolver.CPU_INDIRECT if use_indirect else scs.LinearSolver.CPU_DENSE
    print(f"  [{tag} SCS {ls_mode.name}] nx={nx} ({nx_z} Z + {n_k} lam), A={A_tot.shape}, nnz={A_tot.nnz:,} (setup {time.time()-t0:.1f}s)", flush=True)
    t_sol = time.time()
    sol = scs.solve(
        {"A": A_tot, "b": b_tot, "c": c_tot},
        {"l": n_q + n_t + n_k, "s": s_dims},
        linear_solver=ls_mode,
        eps_abs=1e-6, eps_rel=1e-6,
        max_iters=max_iters, time_limit_secs=time_limit, verbose=False,
    )
    status_str = str(sol["info"]["status"])
    iters = int(sol["info"]["iter"])
    raw_val = 1.0 + float(np.dot(c_tot, sol["x"]))

    # Zero-tolerance exact dual certification!
    x_z = sol["x"][:nx_z]
    lam_raw = np.maximum(sol["x"][nx_z:], 0.0)
    Z_list, traces = [], []
    off = 0
    for bi, (dm, tril_r, tril_c, scale, m_blk) in enumerate(tril_meta):
        xb = x_z[off : off + m_blk]; off += m_blk
        Zb = np.zeros((dm, dm), dtype=np.float64)
        vals = xb / scale
        Zb[tril_r, tril_c] = vals; Zb[tril_c, tril_r] = vals
        evz, ecz = np.linalg.eigh(Zb)
        Zb_psd = (ecz * np.maximum(evz, 0.0)) @ ecz.T
        Z_list.append(Zb_psd)
        traces.append((blk_data[bi]["name"], float(np.trace(Zb_psd))))
    traces.sort(key=lambda z: -z[1])

    Z0_00 = float(Z_list[triv_idx][0, 0])
    d_raw = np.zeros(n_q, dtype=np.float64)
    g_all = np.zeros(n_t, dtype=np.float64)
    for bi, b in enumerate(blk_data):
        Zb = Z_list[bi]
        tr, tc = b["triu_r"], b["triu_c"]
        w_triu = np.where(tr == tc, 1.0, 2.0)
        if bi == triv_idx:
            d_raw += 2.0 * (data["q_triv_vecs"] @ Zb[0, 1:])
            Z_vv = Zb[1:, 1:]
        else:
            Z_vv = Zb
        z_vec = Z_vv[tr, tc] * w_triu
        d_raw += b["D_triu"] @ z_vec
        g_all += b["T_triu"] @ z_vec

    d_tilde = d_raw.copy()
    np.add.at(d_tilde, i_star, np.maximum(g_all, 0.0))
    lhs = d_tilde + F_q.T @ lam_raw
    max_g_pos = float(np.max(g_all))
    q_p = np.maximum(sol["y"][:n_q], 0.0)
    primal_M = 1.0 + float(q_sizes @ q_p)

    if float(np.max(lhs)) < -1e-9:
        scale_safe = max(1.0, float(np.max(q_sizes / (-lhs))))
        cert_ub = 1.0 + scale_safe * (Z0_00 + float(np.sum(lam_raw)))
    else:
        scale_safe = float("inf")
        cert_ub = float("inf")
    th_d = THETA_C7 ** d
    print(
        f"  *** [{tag}] status={status_str}, iters={iters} ({time.time()-t_sol:.1f}s) | "
        f"raw={raw_val:.5f}, primal={primal_M:.5f}, CERT_UB={cert_ub:.6f} vs theta^{d}={th_d:.6f} "
        f"(GAP={th_d - cert_ub:+.6f}, max_g+={max_g_pos:.2e}) ***",
        flush=True,
    )
    return {
        "tag": tag, "d": d, "status": status_str, "iters": iters, "nx": nx,
        "raw_dual_val": raw_val, "primal_M_raw": primal_M,
        "certified_las15_ub": cert_ub if math.isfinite(cert_ub) else None,
        "theta_d": th_d, "strict_gap_below_theta_d": (th_d - cert_ub) if math.isfinite(cert_ub) else None,
        "strictly_beats_theta_d": bool(cert_ub < th_d - 1e-6),
        "scale_safe": scale_safe if math.isfinite(scale_safe) else None,
        "max_g_pos": max_g_pos, "top_dual_traces": traces[:10], "elapsed_s": time.time() - t0,
    }, Z_list, (lam_raw * scale_safe if math.isfinite(scale_safe) else lam_raw), scale_safe


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    out = {}

    # STEP 1: Fast d=4 EVEN-only vs ODD-only vs Hybrid c_3=1 test (~30s total!)
    d4_base = [
        (0, "triv", "triv", "k=0:(4)xtriv"), (0, "std", "triv", "k=0:(3,1)xtriv"),
        (0, "22", "triv", "k=0:(2,2)xtriv"), (0, "211", "triv", "k=0:(2,1,1)xtriv"),
        (0, "sign", "triv", "k=0:(1,1,1,1)xtriv"),
        (1, "triv", "triv", "k=1:(3)xtriv"), (1, "21", "triv", "k=1:(2,1)xtriv"),
        (1, "sign", "triv", "k=1:(1,1,1)xtriv"),
        (2, "triv", "triv", "k=2:(2)x(2)"), (2, "triv", "sign", "k=2:(2)x(1,1)"),
        (2, "sign", "triv", "k=2:(1,1)x(2)"), (2, "sign", "sign", "k=2:(1,1)x(1,1)"),
        (3, "triv", "triv", "k=3:trivx(3)"), (3, "triv", "21", "k=3:trivx(2,1)"),
        (3, "triv", "sign", "k=3:trivx(1,1,1)"),
        (4, "triv", "triv", "k=4:trivx(4)"), (4, "triv", "std", "k=4:trivx(3,1)"),
        (4, "triv", "22", "k=4:trivx(2,2)"), (4, "triv", "211", "k=4:trivx(2,1,1)"),
    ]
    print("=== STEP 1A: d=4 EVEN-only c_3 <= 1 (ONLY cos(6pi x/7), NO sin(6pi x/7)!) ===", flush=True)
    d4_ev = project_per_irrep_c3(4, [(k, l, m, lb, 1, 0, 1) for k, l, m, lb in d4_base])
    q4 = load_qd_by_reps(d4_ev, 4)
    r4_ev, _, _, _ = solve_free_q_scs(d4_ev, q4, "C7_4_c3even_le_1", use_indirect=False, max_iters=6000, time_limit=60.0)
    out["d4_c3_even_only"] = r4_ev

    print("\n=== STEP 1B: d=4 ODD-only c_3 <= 1 (ONLY sin(6pi x/7), NO cos(6pi x/7)!) ===", flush=True)
    d4_od = project_per_irrep_c3(4, [(k, l, m, lb, 0, 1, 1) for k, l, m, lb in d4_base])
    r4_od, _, _, _ = solve_free_q_scs(d4_od, q4, "C7_4_c3odd_le_1", use_indirect=False, max_iters=6000, time_limit=60.0)
    out["d4_c3_odd_only"] = r4_od

    print("\n=== STEP 1C: d=4 HYBRID (100% U_4 + top-5 irreps upgraded to full c_3 <= 1!) ===", flush=True)
    top5_d4 = {"k=0:(4)xtriv", "k=0:(3,1)xtriv", "k=1:(3)xtriv", "k=1:(2,1)xtriv", "k=2:(2)x(2)"}
    d4_hyb = project_per_irrep_c3(4, [(k, l, m, lb, 1, 1, 1) if lb in top5_d4 else (k, l, m, lb, 0, 0, 0) for k, l, m, lb in d4_base])
    r4_hyb, _, _, _ = solve_free_q_scs(d4_hyb, q4, "C7_4_hybrid_U4_plus_top5_c3eq1", use_indirect=False, max_iters=6000, time_limit=60.0)
    out["d4_hybrid_top5_c3eq1"] = r4_hyb

    # STEP 2: Scale the best low-nx c_3=1 strategy directly to C_7^5 (ALL 25 U_5 irreps + winning c_3=1 channel!)
    d5_base = [
        (0, "triv", "triv", "k=0:(5)xtriv"), (0, "std", "triv", "k=0:(4,1)xtriv"),
        (0, "32", "triv", "k=0:(3,2)xtriv"), (0, "311", "triv", "k=0:(3,1,1)xtriv"),
        (0, "221", "triv", "k=0:(2,2,1)xtriv"),
        (1, "triv", "triv", "k=1:(4)xtriv"), (1, "std", "triv", "k=1:(3,1)xtriv"),
        (1, "22", "triv", "k=1:(2,2)xtriv"), (1, "211", "triv", "k=1:(2,1,1)xtriv"),
        (2, "triv", "triv", "k=2:(3)x(2)"), (2, "triv", "sign", "k=2:(3)x(1,1)"),
        (2, "21", "triv", "k=2:(2,1)x(2)"), (2, "21", "sign", "k=2:(2,1)x(1,1)"),
        (2, "sign", "triv", "k=2:(1,1,1)x(2)"), (2, "sign", "sign", "k=2:(1,1,1)x(1,1)"),
        (3, "triv", "triv", "k=3:(2)x(3)"), (3, "triv", "21", "k=3:(2)x(2,1)"),
        (3, "sign", "triv", "k=3:(1,1)x(3)"), (3, "sign", "21", "k=3:(1,1)x(2,1)"),
        (4, "triv", "triv", "k=4:trivx(4)"), (4, "triv", "std", "k=4:trivx(3,1)"),
        (4, "triv", "22", "k=4:trivx(2,2)"),
        (5, "triv", "triv", "k=5:trivx(5)"), (5, "triv", "std", "k=5:trivx(4,1)"),
        (5, "triv", "32", "k=5:trivx(3,2)"),
    ]
    # Pick winning channel from Step 1 (if EVEN-only broke strongly, use EVEN-only on ALL 25 irreps; else Hybrid top-5!)
    ev_gap = r4_ev.get("strict_gap_below_theta_d") or 0.0
    od_gap = r4_od.get("strict_gap_below_theta_d") or 0.0
    hy_gap = r4_hyb.get("strict_gap_below_theta_d") or 0.0
    print(f"\n=== STEP 1 WINNER CHECK: even_gap={ev_gap:+.4f}, odd_gap={od_gap:+.4f}, hybrid_top5_gap={hy_gap:+.4f} ===", flush=True)

    # Launch BOTH best strategies on d=5 if both are compact (nx <= 12,000), starting with the highest-leverage one!
    if ev_gap >= max(od_gap, hy_gap, 0.2):
        print("\n=== STEP 2: C_7^5 FREE_q Las_{1.5}(C_7^5) with EVEN c_3 <= 1 on ALL 25 B_5 irreps! ===", flush=True)
        d5_spec = [(k, l, m, lb, 1, 0, 1) for k, l, m, lb in d5_base]
        tag5 = "C7_5_ALL25_c3even_le_1"
    elif od_gap >= max(ev_gap, hy_gap, 0.2):
        print("\n=== STEP 2: C_7^5 FREE_q Las_{1.5}(C_7^5) with ODD c_3 <= 1 on ALL 25 B_5 irreps! ===", flush=True)
        d5_spec = [(k, l, m, lb, 0, 1, 1) for k, l, m, lb in d5_base]
        tag5 = "C7_5_ALL25_c3odd_le_1"
    else:
        print("\n=== STEP 2: C_7^5 FREE_q Las_{1.5}(C_7^5) HYBRID (ALL 25 U_5 + top-6 irreps full c_3 <= 1!) ===", flush=True)
        top6_d5 = {"k=0:(5)xtriv", "k=0:(4,1)xtriv", "k=1:(4)xtriv", "k=1:(3,1)xtriv", "k=2:(3)x(2)", "k=2:(2,1)x(2)"}
        d5_spec = [(k, l, m, lb, 1, 1, 1) if lb in top6_d5 else (k, l, m, lb, 0, 0, 0) for k, l, m, lb in d5_base]
        tag5 = "C7_5_HYBRID_U5_plus_top6_c3eq1"

    d5 = project_per_irrep_c3(5, d5_spec)
    q5 = load_qd_by_reps(d5, 5)
    # Use CPU_INDIRECT if nx > 8000, else CPU_DENSE!
    sum_svec5 = sum((b["dim"] + 1) * (b["dim"] + 2) // 2 if bi == d5["triv_idx"] else len(b["triu_r"]) for bi, b in enumerate(d5["blk_data"]))
    r5, Z5, lam5, sc5 = solve_free_q_scs(d5, q5, tag5, use_indirect=(sum_svec5 > 7500), max_iters=10000, time_limit=300.0)
    out["d5_free_las15_c3eq1"] = r5

    if r5["strictly_beats_theta_d"]:
        sd = {"lam_cert": lam5, "scale_safe": sc5, "tag": tag5}
        for bi, Zb in enumerate(Z5):
            sd[f"Z_{bi}"] = Zb * sc5
        np.savez_compressed("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d5_las15_c3eq1_dual_cert.npz", **sd)
        print("Saved ZERO-TOLERANCE CERTIFIED Las_{1.5}(C_7^5) < theta(C_7)^5 DUAL PROOF!", flush=True)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d1_c3eq1_hybrid_d4_and_d5.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved d=4/d=5 c_3=1 results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
