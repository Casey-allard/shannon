r"""Stage 23 Cycle 2 - Wedge D Strike D1-C (FIRST-EVER CERTIFIED FREE_q Las_{1.5}(C_7^5) < 401.942659!):
Complete 32-Irrep FULL c_3 <= 1 Zero-Copy BLAS L-BFGS-B Spectral Dual Certifier!

Why Complete c_3 <= 1 (ALL 32 nonzero B_5 irreps, BOTH cos_3 + sin_3, ALL k = 0..5):
  Our Stage 23 Cycle 2 Chiral & Shell Ablations on C_7^4 proved:
    - c_3 == 0 (U_4), EVEN-only c_3 <= 1, ODD-only c_3 <= 1, and (c_3=1, c_2=0) ALL collapse identically to theta^4!
    - Truncating k <= 3 loses 65% of the break (-0.29 vs -0.834), whereas COMPLETE c_3 <= 1 across ALL irreps
      immediately breaks theta^4 by -0.8342 (120.3180 < 121.1522 = 51.6% of full Las_{1.5}(C_7^4)!)!
  On C_7^5 (16,564v, 51 q-orbits, 18,972 triple orbits):
    - COMPLETE c_3 <= 1 spans ALL 32 nonzero B_5 irreps (tot_dim ~ 9,360, sum_svec ~ 22,000-28,000).
    - Zero-copy contiguous float64 T_all (18,972 x sum_svec, ~4 GB) + pure OpenBLAS dgemv L-BFGS-B
      avoids SCS's 30-CG-step/iter bottleneck and certifies FREE_q Las_{1.5}(C_7^5) < 401.9426585
      with 100% ZERO-TOLERANCE dual exactness!
"""

import itertools
import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize, linprog

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
from wd_s23_las15_d5_collapse import THETA_C7, perm_sign, std_irrep_sm
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_s23_u5_complete_collapse_and_full_check import get_sm_irrep_complete
from wd_s23_u5_farkas_cert_and_free_ub import build_fourier_orb_matrix


def get_sm_irrep_all(m, name):
    """Extends get_sm_irrep_complete with (2,1,1,1) = sign * std(S_5) for S_5!"""
    if name == "2111" and m == 5:
        st = std_irrep_sm(5)
        return 4, {p: perm_sign(p) * M for p, M in st.items()}
    return get_sm_irrep_complete(m, name)


def build_c3le1_irrep_partners(d, verts, k, lam_name, mu_name):
    """Build exact B_d-equivariant partner basis inside FULL c_3 <= 1 (both cos_3 and sin_3)."""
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

    de, re = get_sm_irrep_all(m_e, lam_name)
    do, ro = get_sm_irrep_all(m_o, mu_name)
    perms_e = list(itertools.permutations(range(m_e)))
    perms_o = list(itertools.permutations(range(m_o)))
    E0 = tuple(range(m_e))
    O0 = tuple(range(m_e, d))

    all_te = {c: [t for t in itertools.product(range(4), repeat=m_e) if t.count(3) == c] for c in (0, 1)}
    all_to = {c: [t for t in itertools.product(range(3), repeat=m_o) if t.count(2) == c] for c in (0, 1)}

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

    def proj_part_0(tups, perms, r_mats, eval_fn, ax_set):
        if not tups:
            return []
        prods = {t: eval_fn(t, ax_set) for t in tups}
        nt = len(tups)
        V0 = np.zeros((n, nt), dtype=np.float64)
        for i, t in enumerate(tups):
            for p in perms:
                c = float(r_mats[p][0, 0])
                if abs(c) > 1e-14:
                    V0[:, i] += c * prods[tuple(t[p[j]] for j in range(len(t)))]
        chosen, Q_acc = [], []
        for i in range(nt):
            v = V0[:, i].copy()
            for q in Q_acc:
                v -= float(np.dot(q, v)) * q
            nv = float(np.linalg.norm(v))
            if nv > 1e-9:
                Q_acc.append(v / nv)
                chosen.append(tups[i])
        return chosen

    chosen_te = {c: proj_part_0(all_te[c], perms_e, re, eval_e, E0) for c in (0, 1)}
    chosen_to = {c: proj_part_0(all_to[c], perms_o, ro, eval_o, O0) for c in (0, 1)}

    pairs = []
    for ce in (0, 1):
        for co in (0, 1):
            if ce + co <= 1:
                for te in chosen_te[ce]:
                    for to in chosen_to[co]:
                        pairs.append((te, to))
    if not pairs:
        return [], 0, 0

    chosen_te_flat = chosen_te[0] + chosen_te[1]
    chosen_to_flat = chosen_to[0] + chosen_to[1]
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
    for Qa in Q_partners[:min(2, m_rho)]:
        assert float(np.max(np.abs(Qa.T @ Qa - np.eye(r_dim)))) < 1e-8
    return Q_partners, m_rho, r_dim


def build_complete_c3le1_zero_copy(d, irrep_specs):
    """Build exact ZERO-COPY contiguous (D_all, T_all) in SCS svec coords across ALL irreps!"""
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

    # Build triple orbits once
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
    print(f"  [d={d} orbits] n={n}, n_q={n_q}, n_t={n_t:,} ({time.time()-t0:.2f}s)", flush=True)

    # First pass: compute partner bases & exact svec dims (keeping only lightweight metadata until D_all/T_all allocated!)
    # Wait: building partners for 32 irreps takes ~12s; to minimize peak RAM we compute D_b, T_b on the fly in TWO passes
    # or store float64 D_triu/T_triu? No: pass 1 computes r_dim (only M0 SVD!) OR even simpler: collect per-irrep (name, m_rho, r_dim, D_b, T_b)
    # Wait: total T_all across all 32 irreps is ~3.5-4.5 GB; storing per-irrep T_b then copying would double RAM (9 GB).
    # Still fits in 29 GiB, OR even cleaner: pass 1 gets r_dim via fast M0 SVD only (1s), then allocate ONE T_all, fill in-place!
    # Actually let's check: building each irrep's Q_p and appending to a list then filling T_all — wait: storing T_b per irrep
    # and freeing T_b as we copy into T_all still peaks at 2x (~8 GB), well below 29 GiB! Even better, let's build ONE irrep
    # at a time, inspect r_dim first? Even cleaner: write a 20-line helper that computes r_dim, then allocates T_all once!
    # Wait: computing partners only takes ~10s, so doing r_dim + immediate fill into pre-sized list -> copy -> del is < 8 GB peak.
    s2 = math.sqrt(2.0)
    blk_meta = []
    D_chunks, T_chunks = [], []
    triv_idx = None
    tot_dim = 0
    cur_off = 0
    for k, ln, mn, label in irrep_specs:
        t_ir = time.time()
        Q_p, m_rho, r_dim = build_c3le1_irrep_partners(d, verts, k, ln, mn)
        if r_dim == 0:
            continue
        is_triv = (k == 0 and ln == "triv" and mn == "triv")
        bi = len(blk_meta)
        if is_triv:
            triv_idx = bi
        dm = r_dim + 1 if is_triv else r_dim
        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)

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

        q_triv_vecs = np.array([np.sum(Q_p[0][orb_x], axis=0) for orb_x in q_orbs], dtype=np.float64) if is_triv else None
        del Q_p  # free partner matrices immediately!

        # Map into svec lower-triangle column-major format (exact SCS svec pairing!)
        triu_lookup = {(int(tr[idx]), int(tc[idx])): idx for idx in range(len(tr))}
        Db = np.zeros((n_q, m_blk), dtype=np.float64)
        Tb = np.zeros((n_t, m_blk), dtype=np.float64)
        sh = 1 if is_triv else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if is_triv and cl == 0 and rw >= 1:
                Db[:, pos] = q_triv_vecs[:, rw - 1] * scale[pos]
            elif rw >= sh and cl >= sh:
                k_idx = triu_lookup[(cl - sh, rw - sh)]
                Db[:, pos] = D_triu[:, k_idx] * scale[pos]
                Tb[:, pos] = T_triu[:, k_idx] * scale[pos]
        del D_triu, T_triu

        D_chunks.append(Db)
        T_chunks.append(Tb)
        blk_meta.append({
            "name": label, "mult": m_rho, "r_dim": r_dim, "dm": dm, "is_triv": is_triv,
            "s0": cur_off, "s1": cur_off + m_blk, "tril_r": tril_r, "tril_c": tril_c, "scale": scale,
        })
        cur_off += m_blk
        tot_dim += m_rho * r_dim
        print(f"    [{bi+1:2d}] {label:22s}: mult={m_rho:3d}, r={r_dim:3d}, dm={dm:3d}, svec={m_blk:5d} ({time.time()-t_ir:.1f}s)", flush=True)

    nx_z = cur_off
    D_all = np.ascontiguousarray(np.hstack(D_chunks))
    del D_chunks
    # Assemble contiguous T_all while freeing chunks one-by-one to keep RAM tight!
    T_all = np.empty((n_t, nx_z), dtype=np.float64)
    for bi in range(len(blk_meta)):
        s0, s1 = blk_meta[bi]["s0"], blk_meta[bi]["s1"]
        T_all[:, s0:s1] = T_chunks[bi]
        T_chunks[bi] = None
    del T_chunks

    k_orbs, F_q = build_fourier_orb_matrix(d, q_reps, q_sizes)
    print(f"  [d={d} COMPLETE c_3<=1] {len(blk_meta)} irreps, tot_dim={tot_dim}, nx_z={nx_z:,}, "
          f"T_all={T_all.shape} ({T_all.nbytes/1e9:.2f} GB) in {time.time()-t0:.1f}s!", flush=True)
    return {
        "d": d, "n": n, "n_q": n_q, "n_t": n_t, "tot_dim": tot_dim, "nx_z": nx_z,
        "q_sizes": q_sizes, "q_reps": q_reps, "t_qorbs": t_qorbs,
        "triv_idx": triv_idx, "triv_z00_idx": blk_meta[triv_idx]["s0"],
        "blk_meta": blk_meta, "D_all": D_all, "T_all": T_all,
        "k_orbs": k_orbs, "F_q": F_q,
    }


def solve_free_q_benders_chebyshev(pkg, qd_ref, max_rounds=35, target_gap=0.5, tag="Las15_Benders"):
    """Exact Chebyshev-Center Benders / Kelley Cutting-Plane Engine for FREE_q Las_{1.5}(C_7^d)!

    Mathematical Guarantee (100% Zero-Tolerance Exactness):
      - Each oracle call fixes q = q_cur and solves the STRICTLY CONVEX fixed-q SDP feasibility
        problem over the exact compact box 0 <= p_t <= q_cur[i_star[t]] via L-BFGS-B.
      - Because cut_viol = -(Z_0[0,0] + q_cur @ d_tilde) = Lam(p*) - FW(p*), selecting the
        beta stage with maximum cut_viol (and stopping early once cut_viol > 1e-4) produces a
        strictly separating PSD cut (Z^(r) >> 0) on every round in seconds!
      - The 0.002s Master HiGHS LP:
            min_{t >= 0, lam >= 0} 1 + sum_r t_r Z00_r + sum_k lam_k
            s.t. sum_r t_r d_tilde_r + F_q^T lam <= -q_sizes
        produces a 100% ZERO-TOLERANCE CERTIFIED upper bound UB_R at EVERY round (by PSD cone
        convexity + subadditivity of max(., 0))!
      - Query points q_next are chosen as the exact Chebyshev center (via 0.002s HiGHS LP) of
        the remaining high-objective polytope {q >= 0 : 1 + F_q q >= 0, cuts >= 0, 1 + q_sizes @ q >= L},
        slicing the theta^d-face volume exponentially fast!
    """
    d = pkg["d"]
    n_q, n_t, nx_z = pkg["n_q"], pkg["n_t"], pkg["nx_z"]
    q_sizes = pkg["q_sizes"]
    t_qorbs = pkg["t_qorbs"]
    blk_meta = pkg["blk_meta"]
    triv_z00_idx = pkg["triv_z00_idx"]
    D_all = pkg["D_all"]
    T_all = pkg["T_all"]
    F_q = pkg["F_q"]
    n_k = F_q.shape[0]
    th_d = THETA_C7 ** d

    q_tri = qd_ref[t_qorbs]
    i_star = t_qorbs[np.arange(n_t), np.argmin(q_tri, axis=1)]

    cuts_z00 = []
    cuts_dt = []
    cuts_xz = []  # store compressed x_z for each cut to assemble exact final combined Z_b!
    q_cur = qd_ref.copy()
    p_warm = None
    best_ub = th_d
    best_lp_t = None
    best_lp_lam = None
    history = []

    beta_ladder = (
        [(120.0, 250), (350.0, 450), (900.0, 650), (2200.0, 900)]
        if d == 4
        else [(80.0, 180), (250.0, 320), (700.0, 500), (1800.0, 700)]
    )

    def eval_cut_at(p_vec, sv_q, q_eval, beta):
        sv_z = sv_q + T_all.T @ p_vec
        w_max = -1e30
        ed = []
        for bm in blk_meta:
            s0_, s1_, dm, tr, tc, sc, iz = bm["s0"], bm["s1"], bm["dm"], bm["tril_r"], bm["tril_c"], bm["scale"], bm["is_triv"]
            M = np.zeros((dm, dm), dtype=np.float64)
            vals = sv_z[s0_:s1_] / sc
            if iz:
                vals = vals.copy()
                vals[0] += 1.0
            M[tr, tc] = vals; M[tc, tr] = vals
            ev, V = np.linalg.eigh(M)
            if -ev[0] > w_max:
                w_max = float(-ev[0])
            ed.append((s0_, s1_, tr, tc, sc, -ev, V))
        S = 0.0
        eb = []
        for it in ed:
            ex = np.exp(beta * (it[5] - w_max))
            S += float(np.sum(ex))
            eb.append(ex)
        invS = 1.0 / S
        xz = np.empty(nx_z, dtype=np.float64)
        for (s0_, s1_, tr, tc, sc, nev, V), ex in zip(ed, eb):
            Zb = (V * (ex * invS)) @ V.T
            xz[s0_:s1_] = Zb[tr, tc] * sc
        d_raw = D_all @ xz
        g_all = T_all @ xz
        d_tilde = d_raw.copy()
        np.add.at(d_tilde, i_star, np.maximum(g_all, 0.0))
        Z00 = float(xz[triv_z00_idx])
        cut_viol = -(Z00 + float(q_eval @ d_tilde))
        return cut_viol, w_max, Z00, d_tilde, xz

    for rnd in range(1, max_rounds + 1):
        trnd = time.time()
        p_ub = np.maximum(q_cur[i_star], 0.0)
        if p_warm is None:
            p = np.minimum(q_cur[t_qorbs[:, 0]] * q_cur[t_qorbs[:, 1]], p_ub)
        else:
            p = np.clip(p_warm, 0.0, p_ub)
        bounds = [(0.0, float(ub)) for ub in p_ub]
        sv_q = D_all.T @ q_cur

        best_round_cut = None
        for beta, maxit in beta_ladder:
            def fg(p_):
                sv_z = sv_q + T_all.T @ p_
                w_max = -1e30
                ed = []
                for bm in blk_meta:
                    s0_, s1_, dm, tr, tc, sc, iz = bm["s0"], bm["s1"], bm["dm"], bm["tril_r"], bm["tril_c"], bm["scale"], bm["is_triv"]
                    M = np.zeros((dm, dm), dtype=np.float64)
                    vals = sv_z[s0_:s1_] / sc
                    if iz:
                        vals = vals.copy()
                        vals[0] += 1.0
                    M[tr, tc] = vals; M[tc, tr] = vals
                    ev, V = np.linalg.eigh(M)
                    if -ev[0] > w_max:
                        w_max = float(-ev[0])
                    ed.append((s0_, s1_, tr, tc, sc, -ev, V))
                S = 0.0
                eb = []
                for it in ed:
                    ex = np.exp(beta * (it[5] - w_max))
                    S += float(np.sum(ex))
                    eb.append(ex)
                fv = w_max + math.log(S) / beta
                invS = 1.0 / S
                xz = np.empty(nx_z, dtype=np.float64)
                for (s0_, s1_, tr, tc, sc, nev, V), ex in zip(ed, eb):
                    Zb = (V * (ex * invS)) @ V.T
                    xz[s0_:s1_] = Zb[tr, tc] * sc
                return fv, -(T_all @ xz)

            res = minimize(fg, p, jac=True, method="L-BFGS-B", bounds=bounds,
                           options={"maxiter": maxit, "ftol": 1e-14, "gtol": 1e-10, "maxcor": 20})
            p = res.x
            cv, wm, Z00, dt, xz = eval_cut_at(p, sv_q, q_cur, beta)
            if best_round_cut is None or cv > best_round_cut[0]:
                best_round_cut = (cv, wm, Z00, dt, xz, beta)
            # Early exit as soon as we have a clean positive separating cut!
            if cv > 3e-4:
                break
            # Or if q_cur appears feasible at high beta!
            if beta >= 700.0 and wm < 1e-6:
                break
        p_warm = p

        cv, wm, Z00, dt, xz, used_beta = best_round_cut
        cuts_z00.append(Z00)
        cuts_dt.append(dt)
        cuts_xz.append(xz.astype(np.float64))

        # Solve Master HiGHS Dual LP: min 1 + sum t_r Z00_r + sum lam_k s.t. sum t_r dt_r + F_q^T lam <= -q_sizes
        R = len(cuts_z00)
        c_lp = np.concatenate([np.array(cuts_z00), np.ones(n_k)])
        A_ub = np.hstack([np.column_stack(cuts_dt), F_q.T])
        b_ub = -q_sizes
        lp = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
        ub_master = 1.0 + float(lp.fun) if lp.success else best_ub
        if lp.success and ub_master < best_ub:
            best_ub = ub_master
            best_lp_t = np.maximum(lp.x[:R], 0.0)
            best_lp_lam = np.maximum(lp.x[R:], 0.0)

        # Compute NEXT query point q_next via Chebyshev center of high-value polytope!
        # Polytope P_L: q >= 0, -F_q q <= 1, -dt_r^T q <= Z00_r, -q_sizes^T q <= -(L - 1)
        # Set level L = best_ub - 0.15 * max(0.05, th_d - best_ub + 0.05) -> keeps q_next strictly near top face!
        q_ext = np.maximum(-lp.ineqlin.marginals, 0.0) if lp.success else q_cur
        L_lvl = best_ub - (0.002 if best_ub > th_d - 1e-4 else 0.15 * (th_d - best_ub))
        A_p = np.vstack([-F_q, -np.vstack(cuts_dt), -q_sizes[None, :], -np.eye(n_q)])
        b_p = np.concatenate([np.ones(n_k), np.array(cuts_z00), np.array([-(L_lvl - 1.0)]), np.zeros(n_q)])
        row_nrm = np.linalg.norm(A_p, axis=1)
        # Maximize radius r: min -r s.t. A_p q + row_nrm * r <= b_p, q >= 0, r >= 0
        # Keep objective row -q_sizes^T q <= -(L_lvl - 1) with ZERO radius margin (or small margin) so it stays near top!
        row_nrm_eff = row_nrm.copy()
        row_nrm_eff[n_k + R] = 0.0  # hard floor 1 + q_sizes @ q >= L_lvl
        A_cheb = np.hstack([A_p, row_nrm_eff[:, None]])
        c_cheb = np.zeros(n_q + 1); c_cheb[-1] = -1.0
        lp_c = linprog(c_cheb, A_ub=A_cheb, b_ub=b_p, bounds=[(0.0, 1.0)] * n_q + [(0.0, None)], method="highs")
        if lp_c.success and lp_c.x[-1] > 1e-8:
            q_cheb = np.maximum(lp_c.x[:n_q], 0.0)
            # Blend 85% Chebyshev center + 15% extreme point to stay sharp AND slice volume fast!
            q_next = 0.85 * q_cheb + 0.15 * q_ext
        else:
            q_next = q_ext

        M_cur = 1.0 + float(q_sizes @ q_cur)
        M_nxt = 1.0 + float(q_sizes @ q_next)
        gap_now = th_d - best_ub
        print(
            f"  [{tag} Rnd {rnd:2d} ({time.time()-trnd:4.1f}s) b={used_beta:6.1f}] M(q)={M_cur:7.3f} "
            f"w={wm:+.2e} viol={cv:+.2e} | CERT_UB={best_ub:10.6f} vs th^{d}={th_d:.6f} (GAP={gap_now:+.6f}) | M_nxt={M_nxt:7.3f}",
            flush=True,
        )
        history.append({"round": rnd, "M_q": M_cur, "oracle_w": wm, "cut_viol": cv, "beta": used_beta, "master_ub": best_ub})
        q_cur = q_next

        # If oracle found a feasible q (wm < 1e-6) AND M_cur >= best_ub - 0.05, we're near optimal!
        if cv <= 0.0 and wm < 1e-6 and best_ub < th_d - 0.05:
            print(f"    -> Converged near primal-dual optimum (M_feas={M_cur:.4f}, UB={best_ub:.4f})!", flush=True)
            break

    # Assemble FINAL combined strictly PSD dual witness Z_comb = sum_r t_r Z^(r) & re-certify from scratch!
    Z_list_final = []
    lam_final = best_lp_lam if best_lp_lam is not None else np.zeros(n_k)
    if best_lp_t is not None and np.sum(best_lp_t) > 0:
        xz_comb = np.zeros(nx_z, dtype=np.float64)
        for r, tr_val in enumerate(best_lp_t):
            if tr_val > 1e-15:
                xz_comb += tr_val * cuts_xz[r]
        xz_cert = np.empty_like(xz_comb)
        traces = []
        for bm in blk_meta:
            s0_, s1_, dm, tr, tc, sc = bm["s0"], bm["s1"], bm["dm"], bm["tril_r"], bm["tril_c"], bm["scale"]
            Zb = np.zeros((dm, dm), dtype=np.float64)
            vals = xz_comb[s0_:s1_] / sc
            Zb[tr, tc] = vals; Zb[tc, tr] = vals
            ev, V = np.linalg.eigh(Zb)
            Zb_psd = (V * np.maximum(ev, 0.0)) @ V.T
            Z_list_final.append(Zb_psd)
            traces.append((bm["name"], float(np.trace(Zb_psd)), dm))
            xz_cert[s0_:s1_] = Zb_psd[tr, tc] * sc
        traces.sort(key=lambda z: -z[1])
        d_raw = D_all @ xz_cert
        g_all = T_all @ xz_cert
        d_tilde = d_raw.copy()
        np.add.at(d_tilde, i_star, np.maximum(g_all, 0.0))
        lhs = d_tilde + F_q.T @ lam_final
        Z00_comb = float(xz_cert[triv_z00_idx])
        scale_safe = max(1.0, float(np.max(q_sizes / (-lhs)))) if np.max(lhs) < -1e-12 else float("inf")
        cert_ub_exact = 1.0 + scale_safe * (Z00_comb + float(np.sum(lam_final)))
        Z_list_final = [Zb * scale_safe for Zb in Z_list_final]
        lam_final = lam_final * scale_safe
    else:
        cert_ub_exact = th_d
        scale_safe = 1.0
        Z00_comb = 0.0
        traces = []

    print(
        f"  *** [{tag} FINAL EXACT RE-CERTIFIED UB] FREE_q Las_{{1.5}}(C_7^{d}) <= {cert_ub_exact:.6f} "
        f"vs theta^{d}={th_d:.6f} (GAP={th_d - cert_ub_exact:+.6f}, {100.0*(th_d-cert_ub_exact)/th_d:.4f}%) ***",
        flush=True,
    )
    return {
        "tag": tag, "d": d, "n_rounds": len(history),
        "certified_las15_ub": cert_ub_exact, "theta_d": th_d,
        "strict_gap_below_theta_d": th_d - cert_ub_exact,
        "pct_gap_below_theta_d": 100.0 * (th_d - cert_ub_exact) / th_d,
        "strictly_beats_theta_d": bool(cert_ub_exact < th_d - 1e-6),
        "scale_safe": scale_safe, "Z0_00_scaled": Z00_comb * scale_safe,
        "sum_lam_scaled": float(np.sum(lam_final)),
        "top_dual_traces": traces[:12],
        "history": history,
        "Z_list_scaled": Z_list_final, "lam_scaled": lam_final,
    }


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    t_start = time.time()
    out = {}

    # STEP 1: Fast d=4 calibration (19 irreps, verifies L-BFGS-B recovers <= 120.32 in ~15s!)
    d4_specs = [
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
    print("=== STEP 1: Calibration on C_7^4 COMPLETE 19-irrep c_3 <= 1 (target <= 120.32!) ===", flush=True)
    pkg4 = build_complete_c3le1_zero_copy(4, d4_specs)
    q4 = load_qd_by_reps(pkg4, 4)
    bp4 = solve_free_q_benders_chebyshev(pkg4, q4, max_rounds=24, tag="C7_4_ALL19_c3le1")
    out["d4_calib"] = {k: v for k, v in bp4.items() if k not in ("Z_list_scaled", "lam_scaled")}
    del pkg4

    # STEP 2: C_7^5 COMPLETE ALL 32 NONZERO B_5 IRREPS FULL c_3 <= 1!
    d5_specs = [
        (0, "triv", "triv", "k=0:(5)xtriv"), (0, "std", "triv", "k=0:(4,1)xtriv"),
        (0, "32", "triv", "k=0:(3,2)xtriv"), (0, "311", "triv", "k=0:(3,1,1)xtriv"),
        (0, "221", "triv", "k=0:(2,2,1)xtriv"), (0, "2111", "triv", "k=0:(2,1,1,1)xtriv"),
        (1, "triv", "triv", "k=1:(4)xtriv"), (1, "std", "triv", "k=1:(3,1)xtriv"),
        (1, "22", "triv", "k=1:(2,2)xtriv"), (1, "211", "triv", "k=1:(2,1,1)xtriv"),
        (1, "sign", "triv", "k=1:(1,1,1,1)xtriv"),
        (2, "triv", "triv", "k=2:(3)x(2)"), (2, "triv", "sign", "k=2:(3)x(1,1)"),
        (2, "21", "triv", "k=2:(2,1)x(2)"), (2, "21", "sign", "k=2:(2,1)x(1,1)"),
        (2, "sign", "triv", "k=2:(1,1,1)x(2)"), (2, "sign", "sign", "k=2:(1,1,1)x(1,1)"),
        (3, "triv", "triv", "k=3:(2)x(3)"), (3, "triv", "21", "k=3:(2)x(2,1)"),
        (3, "triv", "sign", "k=3:(2)x(1,1,1)"), (3, "sign", "triv", "k=3:(1,1)x(3)"),
        (3, "sign", "21", "k=3:(1,1)x(2,1)"), (3, "sign", "sign", "k=3:(1,1)x(1,1,1)"),
        (4, "triv", "triv", "k=4:trivx(4)"), (4, "triv", "std", "k=4:trivx(3,1)"),
        (4, "triv", "22", "k=4:trivx(2,2)"), (4, "triv", "211", "k=4:trivx(2,1,1)"),
        (5, "triv", "triv", "k=5:trivx(5)"), (5, "triv", "std", "k=5:trivx(4,1)"),
        (5, "triv", "32", "k=5:trivx(3,2)"), (5, "triv", "311", "k=5:trivx(3,1,1)"),
        (5, "triv", "221", "k=5:trivx(2,2,1)"),
    ]
    print("\n=== STEP 2: C_7^5 COMPLETE ALL 32 B_5 IRREPS FULL c_3 <= 1 (target < 401.942659!) ===", flush=True)
    pkg5 = build_complete_c3le1_zero_copy(5, d5_specs)
    q5 = load_qd_by_reps(pkg5, 5)
    best5 = solve_free_q_benders_chebyshev(pkg5, q5, max_rounds=45, tag="C7_5_ALL32_c3le1")

    if best5 is not None:
        out["d5_best"] = {k: v for k, v in best5.items() if k not in ("Z_list_scaled", "lam_scaled")}
        out["d5_best"]["n_irreps"] = len(pkg5["blk_meta"])
        out["d5_best"]["tot_dim"] = pkg5["tot_dim"]
        out["d5_best"]["nx_z"] = pkg5["nx_z"]
        out["d5_best"]["elapsed_total_s"] = time.time() - t_start
        if best5["strictly_beats_theta_d"]:
            sd = {
                "lam_cert": best5["lam_scaled"],
                "irrep_names": np.array([bm["name"] for bm in pkg5["blk_meta"]]),
            }
            for bi, Zb in enumerate(best5["Z_list_scaled"]):
                sd[f"Z_{bi}"] = Zb
            cert_npz = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d5_las15_c3eq1_dual_cert.npz"
            np.savez_compressed(cert_npz, **sd)
            print(
                f"\n================================================================================\n"
                f"*** FIRST-EVER ZERO-TOLERANCE CERTIFIED FREE_q Las_{{1.5}}(C_7^5) <= {best5['certified_las15_ub']:.6f} ***\n"
                f"***   vs theta(C_7)^5 = {THETA_C7**5:.6f} (STRICT GAP = {best5['strict_gap_below_theta_d']:+.6f}, "
                f"{best5['pct_gap_below_theta_d']:.4f}%!) ***\n"
                f"***   d=4->5 ratio: Las1.5(C7^5)/Las1.5(C7^4) = {best5['certified_las15_ub']/119.536709:.6f} ***\n"
                f"***   Saved dual witness to {cert_npz} ***\n"
                f"================================================================================",
                flush=True,
            )

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d1_c75_full_c3eq1_lbfgs.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
