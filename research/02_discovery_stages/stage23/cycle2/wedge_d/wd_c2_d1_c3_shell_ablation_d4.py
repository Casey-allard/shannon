r"""Stage 23 Cycle 2 - Wedge D Fast Calibration (25s):
Tests low-frequency c_3=1 coupling shells on C_7^4:
  (A) U_4 + {c_3 = 1, c_2 = 0 on other coords}   (dim 625 + 216 = 841!)
  (B) U_4 + {c_3 = 1, c_2 <= 1 on other coords}  (dim 625 + 648 = 1,273!)
  (C) U_4 + {c_3 = 1, c_2 = 0, c_1 <= 1}         (ultra-low harmonic shell!)
  (D) U_4 + {c_3 = 1 on ALL k <= 2 irreps ONLY}
  (E) U_4 + {c_3 = 1 on ALL k <= 3 irreps ONLY}
If (A) or (B) breaks theta^4 strongly, it scales to ALL 31 B_5 irreps on C_7^5
with nx ~ 5,000-8,000 -> fast, exact ZERO-TOLERANCE certification of FREE_q Las_{1.5}(C_7^5) < 401.9427!"""

import itertools
import json
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d")
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_s23_u5_complete_collapse_and_full_check import get_sm_irrep_complete
from wd_c2_d1_c3eq1_hybrid_d4_and_d5 import solve_free_q_scs


def build_filtered_c3_irrep_partners(d, verts, k, lam_name, mu_name, tuple_filter):
    r"""Build exact B_d-equivariant partner basis inside any S_d-symmetric Fourier subset
    specified by tuple_filter(c0, c1, c2, c3, k_odd) -> bool!"""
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

    # Group even tuples by (c2_e, c3_e) and odd tuples by (c2_o, c3_o) so S_{m_e} x S_{m_o} invariance is EXACT!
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

    # Group by (c0_e, c1_e, c2_e, c3_e) for even and (c1_o, c2_o, c3_o) for odd
    e_groups = {}
    for te in itertools.product(range(4), repeat=m_e):
        c3 = te.count(3)
        if c3 > 1:
            continue
        key = (te.count(0), te.count(1), te.count(2), c3)
        e_groups.setdefault(key, []).append(te)
    o_groups = {}
    for to in itertools.product(range(3), repeat=m_o):
        c3 = to.count(2)
        if c3 > 1:
            continue
        key = (to.count(0), to.count(1), c3)  # freq 1, 2, 3
        o_groups.setdefault(key, []).append(to)

    chosen_e, chosen_o = {}, {}
    pairs = []
    for ek, etups in e_groups.items():
        for ok, otups in o_groups.items():
            c0 = ek[0]
            c1 = ek[1] + ok[0]
            c2 = ek[2] + ok[1]
            c3 = ek[3] + ok[2]
            if not tuple_filter(c0, c1, c2, c3, k):
                continue
            if ek not in chosen_e:
                chosen_e[ek] = proj_part_0(etups, perms_e, re, eval_e, E0)
            if ok not in chosen_o:
                chosen_o[ok] = proj_part_0(otups, perms_o, ro, eval_o, O0)
            for te in chosen_e[ek]:
                for to in chosen_o[ok]:
                    pairs.append((te, to))
    if not pairs:
        return [], 0, 0

    chosen_te_flat = sorted({te for te, _ in pairs})
    chosen_to_flat = sorted({to for _, to in pairs})
    all_te_needed = sorted({tuple(te[p[j]] for j in range(m_e)) for te in chosen_te_flat for p in perms_e})
    all_to_needed = sorted({tuple(to[p[j]] for j in range(m_o)) for to in chosen_to_flat for p in perms_o})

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
    return Q_partners, m_rho, r_dim


def project_d4_filtered(tuple_filter, tag):
    d = 4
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
            q_map[ck] = len(q_orbs); q_orbs.append([])
        oid = q_map[ck]; v_qorb[i] = oid; q_orbs[oid].append(i)
    n_q = len(q_orbs)
    q_sizes = np.array([len(o) for o in q_orbs], dtype=np.float64)
    q_reps = [verts[o[0]] for o in q_orbs]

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
    irrep_list, triv_idx, tot_dim = [], None, 0
    for k, ln, mn, label in d4_base:
        Q_p, m_rho, r_dim = build_filtered_c3_irrep_partners(d, verts, k, ln, mn, tuple_filter)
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
            cols = [min((u[j], v[j]), ((-u[j]) % 7, (-v[j]) % 7)) for j in range(d)]
            cols.sort()
            ct = tuple(cols)
            if best is None or ct < best:
                best = ct
        return best

    t_map, t_qorbs, rep_pairs_by_qi = {}, [], []
    for qi, orb_x in enumerate(q_orbs):
        x_idx = orb_x[0]; x = verts[x_idx]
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
                tid = len(t_map); t_map[ck] = tid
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
        D_triu = np.zeros((n_q, len(tr)), dtype=np.float64)
        T_triu = np.zeros((n_t, len(tr)), dtype=np.float64)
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
        blk_data.append({"name": label, "mult": m_rho, "dim": r_dim, "triu_r": tr, "triu_c": tc, "D_triu": D_triu, "T_triu": T_triu})
    sum_svec = sum((b["dim"] + 1) * (b["dim"] + 2) // 2 if bi == triv_idx else len(b["triu_r"]) for bi, b in enumerate(blk_data))
    print(f"\n=== [{tag}] {len(blk_data)} irreps, tot_dim={tot_dim}, sum_svec={sum_svec} (proj {time.time()-t0:.2f}s) ===", flush=True)
    return {"d": d, "n": n, "n_q": n_q, "n_t": n_t, "tot_dim": tot_dim, "q_sizes": q_sizes, "q_reps": q_reps,
            "t_qorbs": t_qorbs, "triv_idx": triv_idx, "q_triv_vecs": q_triv_vecs, "blk_data": blk_data}


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "3"
    os.environ["OMP_NUM_THREADS"] = "3"
    tests = [
        ("A_U4_plus_c3eq1_c2eq0", lambda c0, c1, c2, c3, k: (c3 == 0) or (c3 == 1 and c2 == 0)),
        ("B_U4_plus_c3eq1_c2le1", lambda c0, c1, c2, c3, k: (c3 == 0) or (c3 == 1 and c2 <= 1)),
        ("C_U4_plus_c3eq1_k_le_2", lambda c0, c1, c2, c3, k: (c3 == 0) or (c3 == 1 and k <= 2)),
        ("D_U4_plus_c3eq1_k_le_3", lambda c0, c1, c2, c3, k: (c3 == 0) or (c3 == 1 and k <= 3)),
        ("E_c3le1_c2le1_GLOBAL", lambda c0, c1, c2, c3, k: (c3 <= 1 and c2 <= 1)),
    ]
    out = {}
    for tag, flt in tests:
        pkg = project_d4_filtered(flt, tag)
        q4 = load_qd_by_reps(pkg, 4)
        res, _, _, _ = solve_free_q_scs(pkg, q4, tag, use_indirect=False, max_iters=5000, time_limit=45.0)
        out[tag] = res
    out_p = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d1_c3_shell_ablation_d4.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_p}", flush=True)


if __name__ == "__main__":
    main()
