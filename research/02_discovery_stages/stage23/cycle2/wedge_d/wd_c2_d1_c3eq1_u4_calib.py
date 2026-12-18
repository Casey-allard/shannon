r"""Stage 23 Cycle 2 - Wedge D Probe 1 (Target D1):
Exact c_3 <= 1 Subspace (U_4 + c_3 = 1) Calibration on FREE_q Las_{1.5}(C_7^4)!

Background from Cycle 1:
  - U_4 (c_3 = 0, dim = 624): FREE_q Las_{1.5}(C_7^4)|_{U_4} = 121.152193 == theta(C_7)^4 (EXACT COLLAPSE!).
  - Full space (c_3 <= 4, dim = 2,320): FREE_q Las_{1.5}(C_7^4) = 119.536709 < 121.152193 (-1.33% BREAK!).
This probe tests:
  1. Exact dimension & B_4-irrep spectrum of W_4^{(1)} := span{e_k : c_3(k) <= 1}|_{V\N[0]}
     (i.e. U_4 + single-axis k_j = +-3 coupling!).
  2. Exact FREE_q Las_{1.5}(C_7^4)|_{W_4^{(1)}} via Direct SCS CPU_DENSE (zero-tolerance dual UB!)
     — measuring what fraction of the full 1.6155 break is captured by c_3 <= 1 ALONE,
     and identifying the exact minimal subset of B_4 irreps in W_4^{(1)} needed for d=5!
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
from wd_s23_las15_d5_collapse import THETA_C7, std_irrep_sm, perm_sign
from wd_s23_las15_d5_u5_farkas import irrep_s4_22, hook_2_1_1_irrep_s4, load_qd_by_reps
from wd_s23_u5_complete_collapse_and_full_check import get_sm_irrep_complete
from wd_s23_u5_farkas_cert_and_free_ub import build_fourier_orb_matrix


def build_c3_bounded_irrep_partners(d, verts, k, lam_name, mu_name, max_c3=1):
    r"""Build exact B_d-equivariant partner basis Q_0..Q_{m-1} strictly inside the Fourier subspace
    W_d^{(max_c3)}|_{V\N[0]} = span{e_k : #{j : k_j in {+-3}} <= max_c3}|_{V\N[0]}!
    1D even Fourier basis: 0 -> 1/sqrt(7), 1 -> cos(2pi x/7), 2 -> cos(4pi x/7), 3 -> cos(6pi x/7) [c_3!]
    1D odd  Fourier basis: 0 -> sin(2pi x/7), 1 -> sin(4pi x/7), 2 -> sin(6pi x/7) [c_3!]
    """
    n = len(verts)
    V_arr = np.array(verts, dtype=np.int32)
    m_e, m_o = d - k, k
    xs = np.arange(7, dtype=np.float64)
    phi_e = np.vstack([
        np.full(7, 1.0 / math.sqrt(7.0)),
        math.sqrt(2.0 / 7.0) * np.cos(2.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.cos(4.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.cos(6.0 * math.pi * xs / 7.0),
    ])  # index 3 is c_3!
    psi_o = np.vstack([
        math.sqrt(2.0 / 7.0) * np.sin(2.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.sin(4.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.sin(6.0 * math.pi * xs / 7.0),
    ])  # index 2 is c_3!
    E_coord = [phi_e[:, V_arr[:, j]] for j in range(d)]
    O_coord = [psi_o[:, V_arr[:, j]] for j in range(d)]

    de, re = get_sm_irrep_complete(m_e, lam_name)
    do, ro = get_sm_irrep_complete(m_o, mu_name)
    perms_e = list(itertools.permutations(range(m_e)))
    perms_o = list(itertools.permutations(range(m_o)))

    E0 = tuple(range(m_e))
    O0 = tuple(range(m_e, d))

    # Split even tuples by c3_e in 0..max_c3 and odd tuples by c3_o in 0..max_c3 (so c3_e + c3_o <= max_c3!)
    all_te_by_c3 = {c: [t for t in itertools.product(range(4), repeat=m_e) if t.count(3) == c] for c in range(max_c3 + 1)}
    all_to_by_c3 = {c: [t for t in itertools.product(range(3), repeat=m_o) if t.count(2) == c] for c in range(max_c3 + 1)}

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
            nrm = float(np.linalg.norm(v))
            if nrm > 1e-9:
                Q_acc.append(v / nrm)
                chosen.append(all_t[i])
        return chosen

    chosen_te = {c: proj_part_0(all_te_by_c3[c], perms_e, re, eval_e, E0) for c in range(max_c3 + 1)}
    chosen_to = {c: proj_part_0(all_to_by_c3[c], perms_o, ro, eval_o, O0) for c in range(max_c3 + 1)}

    pairs = []
    for ce in range(max_c3 + 1):
        for co in range(max_c3 + 1 - ce):
            for te in chosen_te[ce]:
                for to in chosen_to[co]:
                    pairs.append((te, to))
    if not pairs:
        return [], 0, 0

    all_te_needed = sorted({tuple(te[p[j]] for j in range(m_e)) for c in range(max_c3 + 1) for te in chosen_te[c] for p in perms_e})
    all_to_needed = sorted({tuple(to[p[j]] for j in range(m_o)) for c in range(max_c3 + 1) for to in chosen_to[c] for p in perms_o})
    chosen_te_flat = [te for c in range(max_c3 + 1) for te in chosen_te[c]]
    chosen_to_flat = [to for c in range(max_c3 + 1) for to in chosen_to[c]]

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


def project_c3_bounded(d, irrep_specs, max_c3=1):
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
    for k, ln, mn, label in irrep_specs:
        Q_p, m_rho, r_dim = build_c3_bounded_irrep_partners(d, verts, k, ln, mn, max_c3=max_c3)
        if r_dim == 0:
            continue
        if k == 0 and ln == "triv" and mn == "triv":
            triv_idx = len(irrep_list)
        tot_dim += m_rho * r_dim
        irrep_list.append((label, m_rho, r_dim, Q_p))
    print(f"[W_{d}^(c3<={max_c3})] {len(irrep_list)} irreps, sum(mult*dim)={tot_dim} (raw={sum(math.comb(d,c)*(2**c)*(5**(d-c)) for c in range(max_c3+1))}) in {time.time()-t0:.2f}s", flush=True)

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
    print(f"  Projected {len(blk_data)} irreps (n_t={n_t}, sum_svec={sum(len(b['triu_r']) for b in blk_data)}) in {time.time()-t0:.2f}s", flush=True)
    return {
        "d": d, "n": n, "n_q": n_q, "n_t": n_t, "tot_dim": tot_dim,
        "q_sizes": q_sizes, "q_reps": q_reps, "t_qorbs": t_qorbs,
        "triv_idx": triv_idx, "q_triv_vecs": q_triv_vecs, "blk_data": blk_data,
    }


def solve_free_q_scs_dense(data, qd_ref, tag, time_limit=120.0):
    from wd_s23_u5_free_las15_exact_ub import solve_free_q_ud_exact_dual
    res, _, _, _ = solve_free_q_ud_exact_dual(data, qd_ref, tag, max_iters=10000, time_limit=time_limit)
    return res


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"

    # ALL 19 B_4 irreps!
    d4_all19 = [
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
    out = {}
    for mc3 in (0, 1, 2):
        print(f"\n=== C_7^4 Calibration: FREE_q Las_{{1.5}}(C_7^4) restricted to c_3 <= {mc3} ===", flush=True)
        d4 = project_c3_bounded(4, d4_all19, max_c3=mc3)
        q4 = load_qd_by_reps(d4, 4)
        res = solve_free_q_scs_dense(d4, q4, f"C7_4_c3_le_{mc3}_all19", time_limit=90.0)
        out[f"c3_le_{mc3}_all19"] = res
        out[f"c3_le_{mc3}_dims"] = [(b["name"], b["mult"], b["dim"]) for b in d4["blk_data"]]

    # Also test top-8 B_4 irreps ONLY on c_3 <= 1 (to plan exact d=5 budget!)
    d4_top8 = [
        (0, "triv", "triv", "k=0:(4)xtriv"), (0, "std", "triv", "k=0:(3,1)xtriv"),
        (1, "triv", "triv", "k=1:(3)xtriv"), (1, "21", "triv", "k=1:(2,1)xtriv"),
        (2, "triv", "triv", "k=2:(2)x(2)"), (2, "triv", "sign", "k=2:(2)x(1,1)"),
        (2, "sign", "triv", "k=2:(1,1)x(2)"), (3, "triv", "triv", "k=3:trivx(3)"),
    ]
    print("\n=== C_7^4 Calibration: FREE_q Las_{1.5}(C_7^4) on top-8 B_4 irreps with c_3 <= 1 ===", flush=True)
    d4_t8 = project_c3_bounded(4, d4_top8, max_c3=1)
    q4_t8 = load_qd_by_reps(d4_t8, 4)
    out["c3_le_1_top8"] = solve_free_q_scs_dense(d4_t8, q4_t8, "C7_4_c3_le_1_top8", time_limit=60.0)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d1_c3eq1_u4_calib.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved c_3 <= 0, 1, 2 calibration to {out_path}", flush=True)


if __name__ == "__main__":
    main()
