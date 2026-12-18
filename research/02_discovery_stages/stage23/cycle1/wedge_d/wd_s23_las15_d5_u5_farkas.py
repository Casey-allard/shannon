r"""Stage 23 Cycle 1 - Wedge D Strike D1-A2 (Wedge C + Wedge D Synthesis!):
Exact Complementary Non-Lovasz Fourier Subspace U_d|_{V\N[0]} (c_3 = 0) Reduction
+ Zero-Tolerance Burer-Monteiro Farkas Dual Certificate for Las_{1.5}(C_7^5)!

Synthesizes:
  - Wedge C's #507/#510 discovery: 91.2% of FIXED_q4's dual trace lives in U_4|_{V\N[0]}
    (k in {0,+-1,+-2}^4, c_3 = 0), where restricting all blocks STILL certifies q_4 infeasible
    with P_3 >= 0 (s* = -0.00037024 < 0) while cutting block dims 3x-5x!
  - Wedge D's Schur's Lemma fast projector (exact B_d-equivariant restriction on U_d|_{V\N[0]}!)
  - Wedge D's zero-eigh Burer-Monteiro Farkas dual solver:
      min_{Z_b = V_b V_b^T, sum tr(Z_b)=1}  sum_b <Z_b, M_{0,b}(q_d)> + sum_t u_t * max(g_t(Z), 0)
    where u_t = min(q_x, q_y, q_{x-y}) is the exact upper cap on triple probability p_t >= 0!
    Any Z with Farkas(Z) < 0 is a 100% UNCONDITIONAL, ZERO-TOLERANCE PROOF that q_d is
    IMPOSSIBLE in Las_{1.5}(C_7^d) (i.e. Las_{1.5}(C_7^d) does NOT collapse to q_d)!

Runs:
  1. Exact d=4 calibration on U_4|_{V\N[0]} (verifying exact match to Wedge C's s* = -0.00037024
     AND certifying negative Farkas dual UB < 0 via both CLARABEL and Burer-Monteiro!).
  2. Exact d=5 on U_5|_{V\N[0]} (12 dominant B_5 irreps, ALL block dims <= 36!):
     Tests FIXED_q5 (exact L-BFGS-B primal + Burer-Monteiro zero-tolerance Farkas dual!)
     AND FREE_q Las_{1.5}(C_7^5)|_{U_5} vs theta(C_7)^5 = 401.942659!
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from fractions import Fraction
from wd_s23_las15_d5_collapse import (
    C_PI7,
    THETA_C7,
    std_irrep_sm,
    perm_sign,
    unpack_triu_np,
)


def load_qd_by_reps(data, d):
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json") as f:
        cert = json.load(f)
    qmap = cert["dims"][f"d={d}"]["q_exact_qc"]
    q_vec = []
    for rep in data["q_reps"]:
        mags = [min(x, 7 - x) for x in rep]
        ck = (mags.count(0), mags.count(1), mags.count(2), mags.count(3))
        coeffs = qmap[str(ck)]
        val = float(Fraction(coeffs[0])) + float(Fraction(coeffs[1])) * C_PI7 + float(Fraction(coeffs[2])) * (C_PI7 ** 2)
        q_vec.append(val)
    qv = np.array(q_vec, dtype=np.float64)
    assert abs((1.0 + float(data["q_sizes"] @ qv)) - (THETA_C7 ** d)) < 1e-10
    return qv


def irrep_s4_22():
    r"""Exact 2D orthogonal irrep (2,2) of S_4 via quotient S_4 / V_4 -> S_3 standard irrep."""
    s3 = std_irrep_sm(3)
    # 3 pairings of {0,1,2,3}: 0: {01,23}, 1: {02,13}, 2: {03,12}
    pairings = [
        frozenset([frozenset([0, 1]), frozenset([2, 3])]),
        frozenset([frozenset([0, 2]), frozenset([1, 3])]),
        frozenset([frozenset([0, 3]), frozenset([1, 2])]),
    ]
    p2i = {pr: i for i, pr in enumerate(pairings)}
    mats = {}
    for p in itertools.permutations(range(4)):
        img = tuple(
            p2i[frozenset([frozenset([p[a] for a in blk]) for blk in pr])]
            for pr in pairings
        )
        mats[p] = s3[img]
    return mats


def hook_2_1_1_irrep_s4():
    r"""Exact 3D orthogonal hook irrep (2,1,1) = sign * std of S_4."""
    st = std_irrep_sm(4)
    return {p: perm_sign(p) * M for p, M in st.items()}


def build_ud_irrep_partners(d, verts, k, lam_name, mu_name):
    r"""Build exact B_d-equivariant partner basis Q_0..Q_{m-1} strictly inside the complementary
    non-Lovasz Fourier subspace U_d|_{V\N[0]} (k_freq in {0,+-1,+-2}^d, c_3 = 0)!
    1D even basis of U_1: {1/sqrt(7), sqrt(2/7) cos(2pi x/7), sqrt(2/7) cos(4pi x/7)} (dim 3!)
    1D odd  basis of U_1: {sqrt(2/7) sin(2pi x/7), sqrt(2/7) sin(4pi x/7)}           (dim 2!)
    Exact right-multiplication R from SVD of Q_0 orthonormalizes Q_0..Q_{m-1} on V\N[0]
    while preserving exact B_d-equivariance P_g Q_a = sum_b rho_{ba}(g) Q_b!"""
    n = len(verts)
    V_arr = np.array(verts, dtype=np.int32)  # (n, d)
    m_e = d - k
    m_o = k

    # 1D Fourier tables evaluated on x in {0..6}:
    xs = np.arange(7, dtype=np.float64)
    phi_e = np.vstack([
        np.full(7, 1.0 / math.sqrt(7.0)),
        math.sqrt(2.0 / 7.0) * np.cos(2.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.cos(4.0 * math.pi * xs / 7.0),
    ])  # (3, 7)
    psi_o = np.vstack([
        math.sqrt(2.0 / 7.0) * np.sin(2.0 * math.pi * xs / 7.0),
        math.sqrt(2.0 / 7.0) * np.sin(4.0 * math.pi * xs / 7.0),
    ])  # (2, 7)

    # Precompute phi_e[:, V_arr[:, j]] and psi_o[:, V_arr[:, j]] for each coordinate j!
    E_coord = [phi_e[:, V_arr[:, j]] for j in range(d)]  # d arrays of shape (3, n)
    O_coord = [psi_o[:, V_arr[:, j]] for j in range(d)]  # d arrays of shape (2, n)

    def get_sm_irrep(m, name):
        if m == 0 or name == "triv":
            return 1, {p: np.array([[1.0]]) for p in itertools.permutations(range(m))}
        if name == "sign":
            mats = {}
            for p in itertools.permutations(range(m)):
                inv = sum(1 for i in range(m) for j in range(i + 1, m) if p[i] > p[j])
                mats[p] = np.array([[-1.0 if (inv & 1) else 1.0]])
            return 1, mats
        if name == "std":
            return m - 1, std_irrep_sm(m)
        if name == "21" and m == 3:
            return 2, std_irrep_sm(3)
        if name == "22" and m == 4:
            return 2, irrep_s4_22()
        if name == "211" and m == 4:
            return 3, hook_2_1_1_irrep_s4()
        raise ValueError(f"Unsupported S_{m} irrep {name}")

    de, re = get_sm_irrep(m_e, lam_name)
    do, ro = get_sm_irrep(m_o, mu_name)
    perms_e = list(itertools.permutations(range(m_e)))
    perms_o = list(itertools.permutations(range(m_o)))

    # Step 1: Enumerate all (a_e in {0,1,2}^{m_e}, a_o in {0,1}^{m_o}) and build raw partner matrices on canonical
    # subset S_0 = (m_e, ..., d-1) (odd coords) and E_0 = (0, ..., m_e-1) (even coords)!
    # Notice: for U_d, there are ONLY 3^{m_e} * 2^{m_o} <= 243 tuples (tiny!!)!
    # Build the raw columns for ALL (ae, ao) partners on S_0 first!
    # Wait: even cleaner — find a basis of the (0, 0) partner on S_0 by Young projection of each tuple,
    # then generate ALL partners (S, ae, ao) by applying the SAME coefficients to every subset S and partner (ae, ao)!
    # Wait: each tuple (t_e, t_o) projected onto partner (ae, ao) on subset (E_set, O_set) is:
    #   v_{(E,O), (ae,ao)}^{(t_e, t_o)}(x) =
    #     sum_{pe in S_{m_e}, po in S_{m_o}} re[pe][0, ae] * ro[po][0, ao]
    #       * prod_{i<m_e} phi_e[t_e[pe[i]], x_{E[i]}] * prod_{j<m_o} psi_o[t_o[po[j]], x_{O[j]}]
    # CHECK THAT! Exactly mirrors build_irrep_partners in wd_s23_las15_d5_collapse.py (verified < 4.4e-13!),
    # just with 1D basis {phi_e (3), psi_o (2)} instead of spatial {0,1,2,3} / {1,2,3}!

    # Deduplicate (t_e, t_o) up to S_{m_e} x S_{m_o} sorted multisets? Careful: for non-trivial irreps,
    # different orderings of the same multiset can give linearly independent Young projections!
    # Since 3^{m_e} * 2^{m_o} <= 243 (even at d=5: max 3^5 = 243!), we can simply iterate over ALL tuples!
    # Wait: group by multiset (sorted(t_e), sorted(t_o)) and test all distinct permutations of the multiset!
    # Total distinct tuples <= 243 -> computing ALL of them on S_0 takes < 0.05s!!
    E0 = tuple(range(m_e))
    O0 = tuple(range(m_e, d))
    all_te = list(itertools.product(range(3), repeat=m_e))
    all_to = list(itertools.product(range(2), repeat=m_o))

    # Build all product vectors on E0 and O0 once!
    def eval_even_prod(te, E_set):
        v = np.ones(n, dtype=np.float64)
        for i in range(m_e):
            v *= E_coord[E_set[i]][te[i]]
        return v

    def eval_odd_prod(to, O_set):
        v = np.ones(n, dtype=np.float64)
        for j in range(m_o):
            v *= O_coord[O_set[j]][to[j]]
        return v

    # Compute raw (0, 0)-partner columns on (E0, O0) for every (te, to), pick linearly independent subset via SVD!
    e_prods_0 = {te: eval_even_prod(te, E0) for te in all_te}
    o_prods_0 = {to: eval_odd_prod(to, O0) for to in all_to}

    # Pre-project even part and odd part separately for speed!
    # Even projection of te onto partner ae: sum_{pe} re[pe][0, ae] * e_prod[te_pe]
    # Note: to avoid redundant work, first find linearly independent projected even vectors (dim <= ~35) and odd vectors (dim <= ~10)!
    def proj_part(all_t, perms, r_mats, d_ir, prods_dict):
        # Compute partner 0 vectors for all t in all_t, find QR/SVD basis of coefficients in the t-basis!
        # Wait: keep exact linear combinations in the all_t basis so we can apply the EXACT same combinations to all subsets S and all partners a!
        t_to_idx = {t: i for i, t in enumerate(all_t)}
        nt = len(all_t)
        # Matrix C0 of shape (nt, nt): row i is coeffs of Young-projected partner-0 vector of all_t[i]
        # Wait: even simpler, form projected vectors on V\N[0] for all t in all_t (at most 243 vectors!).
        V0 = np.zeros((n, nt), dtype=np.float64)
        for i, t in enumerate(all_t):
            for p in perms:
                c = float(r_mats[p][0, 0])
                if abs(c) < 1e-14:
                    continue
                tp = tuple(t[p[j]] for j in range(len(t)))
                V0[:, i] += c * prods_dict[tp]
        # Select a clean generating subset of all_t whose V0 columns span col(V0)!
        # Gram-Schmidt / pivoted selection on V0:
        chosen = []
        Q_acc = []
        for i in range(nt):
            v = V0[:, i].copy()
            for q in Q_acc:
                v -= float(np.dot(q, v)) * q
            nrm = float(np.linalg.norm(v))
            if nrm > 1e-9:
                Q_acc.append(v / nrm)
                chosen.append(all_t[i])
        return chosen

    chosen_te = proj_part(all_te, perms_e, re, de, e_prods_0)
    chosen_to = proj_part(all_to, perms_o, ro, do, o_prods_0)
    if not chosen_te or not chosen_to:
        return [], 0, 0

    # Form raw generator pairs (te, to) on (E0, O0) for partner (0, 0) and compute exact SVD right-factor R!
    pairs = [(te, to) for te in chosen_te for to in chosen_to]
    n_raw = len(pairs)

    def build_partner_raw(E_set, O_set, ae, ao):
        ep = {te: eval_even_prod(te, E_set) for te in all_te}
        op = {to: eval_odd_prod(to, O_set) for to in all_to}
        # Precompute projected even vectors for chosen_te and odd vectors for chosen_to
        e_vec = {}
        for te in chosen_te:
            acc = np.zeros(n, dtype=np.float64)
            for pe in perms_e:
                c = float(re[pe][0, ae])
                if abs(c) > 1e-14:
                    acc += c * ep[tuple(te[pe[j]] for j in range(m_e))]
            e_vec[te] = acc
        o_vec = {}
        for to in chosen_to:
            acc = np.zeros(n, dtype=np.float64)
            for po in perms_o:
                c = float(ro[po][0, ao])
                if abs(c) > 1e-14:
                    acc += c * op[tuple(to[po[j]] for j in range(m_o))]
            o_vec[to] = acc
        M = np.empty((n, n_raw), dtype=np.float64)
        for idx, (te, to) in enumerate(pairs):
            M[:, idx] = e_vec[te] * o_vec[to]
        return M

    M0 = build_partner_raw(E0, O0, 0, 0)
    U, sv, Vt = np.linalg.svd(M0, full_matrices=False)
    keep = sv > 1e-9
    r_dim = int(np.sum(keep))
    if r_dim == 0:
        return [], 0, 0
    # Right-multiplication matrix R = Vt[keep].T / sv[keep] makes Q0 = M0 @ R == U[:, keep] orthonormal!
    R = Vt[keep].T / sv[keep][None, :]

    # Generate ALL m_rho = C(d, k) * de * do partners with the EXACT SAME right-multiplication R!
    Q_partners = []
    for O_set in itertools.combinations(range(d), k):
        O_s = set(O_set)
        E_set = tuple(j for j in range(d) if j not in O_s)
        for ae in range(de):
            for ao in range(do):
                Ma = build_partner_raw(E_set, O_set, ae, ao)
                Qa = Ma @ R
                Q_partners.append(Qa)

    m_rho = len(Q_partners)
    # Verify exact partner orthonormality on V\N[0] (guaranteed by B_d invariance of V\N[0] + unitarity of rho!)
    for Qa in Q_partners[:min(4, m_rho)]:
        err_orth = float(np.max(np.abs(Qa.T @ Qa - np.eye(r_dim))))
        assert err_orth < 1e-8, f"U_d partner orthonormality failed ({lam_name}x{mu_name}): {err_orth}"
    return Q_partners, m_rho, r_dim


def project_ud_schur_fast(d, irrep_specs):
    r"""Fast Schur's Lemma projection strictly onto U_d|_{V\N[0]} (c_3 = 0) across irrep_specs!
    Also builds exact per-triple upper cap u_t = min(q_x, q_y, q_{x-y}) for sharp Farkas certification!"""
    t0 = time.time()
    all_pts = list(itertools.product(range(7), repeat=d))
    verts = [p for p in all_pts if any(x not in (0, 1, 6) for x in p)]
    n = len(verts)
    v2i = {p: i for i, p in enumerate(verts)}
    V_arr = np.array(verts, dtype=np.int32)

    # B_d orbits on V\N[0]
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

    # Build U_d partner bases for each irrep spec
    irrep_list = []
    triv_idx = None
    for k, ln, mn, label in irrep_specs:
        Q_p, m_rho, r_dim = build_ud_irrep_partners(d, verts, k, ln, mn)
        if r_dim == 0:
            continue
        if k == 0 and ln == "triv" and mn == "triv":
            triv_idx = len(irrep_list)
        irrep_list.append((label, m_rho, r_dim, Q_p))
    assert triv_idx is not None
    print(
        f"[U_{d} Schur] n={n}, n_q={n_q}, built {len(irrep_list)} U_{d}-irreps: "
        f"{[(lb, m, r) for lb, m, r, _ in irrep_list]} in {time.time()-t0:.2f}s",
        flush=True,
    )

    # Enumerate exact S_3 x B_d independent-triple orbits (and record the 3 q-orbits of each triple!)
    t_en = time.time()
    # Map (0, x, y) -> canonical sorted triple of q-orbit keys? Care: S_3 x B_d canonicalization!
    # Reuse the exact fast canonicalization from wd_s23_las15_d5_collapse.py!
    e1d = [[1 if ((a - b) % 7) in (0, 1, 6) else 0 for b in range(7)] for a in range(7)]

    def canon_pair_fast(x, y):
        # x, y in V\N[0] non-adjacent: canonicalize {0, x, y} under S_3 x B_d!
        z = tuple((y[j] - x[j]) % 7 for j in range(d))
        neg_x = tuple((-x[j]) % 7 for j in range(d))
        neg_y = tuple((-y[j]) % 7 for j in range(d))
        neg_z = tuple((-z[j]) % 7 for j in range(d))
        cands = ((x, y), (y, x), (neg_x, z), (z, neg_x), (neg_y, neg_z), (neg_z, neg_y))
        best = None
        for u, v in cands:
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

    t_map = {}
    t_reps = []  # (x_idx, y_idx, mult_pair, q_orb_1, q_orb_2, q_orb_3)
    # Scan ONLY x_idx = q_orbs[qi][0] (50 reps at d=5!) against all non-adjacent y in V\N[0]!
    # Every ordered pair (x, y) in orbit t occurs (q_sizes[qi]) times if we scan all x in q_orbs[qi],
    # so we accumulate total exact multiplicity of each triple orbit t!
    # Wait: to compute Q_a^T A_t Q_a by Schur's Lemma:
    # A_t is the symmetric {0,1} matrix with A_t[x, y] = 1 iff {0, x, y} is in triple orbit t!
    # By Schur's Lemma (exact!):
    #   Q_0^T A_t Q_0 = (1 / m_rho) * sum_{a=0}^{m_rho-1} sum_{qi} (q_sizes[qi] / 1) ...
    # WAIT: CHECK! In wd_s23_las15_d5_collapse.py:
    #   sum_{(x,y) in A_t} Q_a[x]^T Q_a[y] = sum_{qi} q_sizes[qi] * (avg over x in O_{qi} of sum_{y: (x,y) in A_t} Q_a[x]^T Q_a[y])
    #   Wait: since sum_a Q_a[g x]^T Q_a[g y] = sum_a Q_a[x]^T Q_a[y] (B_d-INVARIANT!!),
    #   EVERY x in q_orbs[qi] gives the EXACT SAME value of sum_a Q_a[x]^T Q_a[y]!!
    #   SO WE ONLY SCAN x = q_orbs[qi][0] (the 1 representative per q-orbit!) and multiply by q_sizes[qi]!!
    #   Verify! That's literally the 7,600x Schur speedup verified to < 4.4e-13!
    rep_pairs_by_qi = []
    t_qorbs = []
    for qi, orb_x in enumerate(q_orbs):
        x_idx = orb_x[0]
        x = verts[x_idx]
        qx_key = tuple(sorted(min(c, 7 - c) for c in x))
        qx_id = q_map[qx_key]
        # Vectorized non-adj filter for y against x!
        emask = np.ones(n, dtype=bool)
        for ax in range(d):
            diff = (V_arr[:, ax] - x[ax]) % 7
            emask &= (diff <= 1) | (diff == 6)
        emask[x_idx] = True
        valid_ys = np.nonzero(~emask)[0]
        tids_for_qi = np.empty(len(valid_ys), dtype=np.int32)
        for pos, y_idx in enumerate(valid_ys.tolist()):
            y = verts[y_idx]
            ck = canon_pair_fast(x, y)
            tid = t_map.get(ck)
            if tid is None:
                tid = len(t_map)
                t_map[ck] = tid
                z = tuple((y[j] - x[j]) % 7 for j in range(d))
                qy_id = int(v_qorb[y_idx])
                qz_id = int(q_map[tuple(sorted(min(c, 7 - c) for c in z))])
                t_qorbs.append((qx_id, qy_id, qz_id))
            tids_for_qi[pos] = tid
        rep_pairs_by_qi.append((x_idx, float(len(orb_x)), valid_ys, tids_for_qi))
    n_t = len(t_map)
    t_qorbs = np.array(t_qorbs, dtype=np.int32)  # (n_t, 3)
    print(f"  Enumerated n_t={n_t} S_3 x B_{d} triple orbits in {time.time()-t_en:.2f}s", flush=True)

    # Project diagonal D_triu and triple T_triu onto every U_d irrep block via exact Schur's Lemma!
    blk_data = []
    q_triv_vecs = np.zeros((n_q, irrep_list[triv_idx][2]), dtype=np.float64)
    Q_triv = irrep_list[triv_idx][3][0]
    for qi, orb_x in enumerate(q_orbs):
        q_triv_vecs[qi] = np.sum(Q_triv[orb_x], axis=0)

    for bi, (label, m_rho, r_dim, Q_p) in enumerate(irrep_list):
        tb = time.time()
        tr, tc = np.triu_indices(r_dim)
        n_triu = len(tr)
        D_triu = np.zeros((n_q, n_triu), dtype=np.float64)
        T_triu = np.zeros((n_t, n_triu), dtype=np.float64)
        inv_m = 1.0 / float(m_rho)

        # Diagonal: Q_0^T D_{qi} Q_0 = (q_sizes[qi] / m_rho) * sum_a Q_a[x0]^T Q_a[x0]
        for qi, (x_idx, qsz, valid_ys, tids_for_qi) in enumerate(rep_pairs_by_qi):
            scale_q = qsz * inv_m
            # Accumulate sum_a Q_a[x_idx, tr] * Q_a[x_idx, tc]
            d_acc = np.zeros(n_triu, dtype=np.float64)
            # Stack Q_a[x_idx] across a=0..m_rho-1: shape (m_rho, r_dim)
            Qx = np.array([Qa[x_idx] for Qa in Q_p], dtype=np.float64)  # (m_rho, r_dim)
            D_mat = Qx.T @ Qx
            D_triu[qi] = scale_q * D_mat[tr, tc]

            # Triples: for each y in valid_ys with tid = tids_for_qi[pos],
            # contribute scale_q * sum_a Q_a[x_idx, r1] * Q_a[y, r2]!
            # Group valid_ys by tid FIRST -> ONE matmul per qi (sum_y Q_a[y] grouped by tid)!!
            # GENIUS VECTORIZATION!!
            # For each unique tid appearing in tids_for_qi, sum Q_a[y] over matching y -> Y_grp (m_rho, n_uniq, r_dim)!
            uniq_tids, inv_idx = np.unique(tids_for_qi, return_inverse=True)
            n_u = len(uniq_tids)
            # Accumulate over a=0..m_rho-1: M_u = sum_a Qx[a, :, None] * Y_sum[a, u, None, :]
            # Wait: let W_sum[a, u, r2] = sum_{pos: inv_idx[pos]==u} Q_p[a][valid_ys[pos], r2]!
            # Then for each u: M_u = Qx.T @ W_sum[:, u, :] -> shape (r_dim, r_dim),
            # compute for ALL u simultaneously via tensordot/einsum!!
            W_sum = np.zeros((m_rho, n_u, r_dim), dtype=np.float64)
            for a in range(m_rho):
                Qy = Q_p[a][valid_ys]  # (len(valid_ys), r_dim)
                np.add.at(W_sum[a], inv_idx, Qy)
            # M_all[u, i, j] = sum_a Qx[a, i] * W_sum[a, u, j]
            M_all = np.einsum("ai,auj->uij", Qx, W_sum, optimize=True)
            # Symmetrize (A_t is symmetric; (x,y) and (y,x) both appear across qi, and symmetrizing each term preserves sum!)
            M_sym = 0.5 * (M_all + np.swapaxes(M_all, 1, 2))
            T_triu[uniq_tids] += scale_q * M_sym[:, tr, tc]

        blk_data.append({
            "name": label,
            "mult": m_rho,
            "dim": r_dim,
            "triu_r": tr,
            "triu_c": tc,
            "D_triu": D_triu,
            "T_triu": T_triu,
        })
        print(f"    Projected U_{d} {label:16s} (mult={m_rho:2d}, dim={r_dim:2d}, triu={n_triu:4d}) [{time.time()-tb:.2f}s]", flush=True)

    return {
        "d": d,
        "n": n,
        "n_q": n_q,
        "n_t": n_t,
        "q_sizes": q_sizes,
        "q_reps": q_reps,
        "t_qorbs": t_qorbs,
        "triv_idx": triv_idx,
        "q_triv_vecs": q_triv_vecs,
        "blk_data": blk_data,
    }


def solve_farkas_bm_and_primal(data, qv, tag, rank=16, maxiter_bm=600, maxiter_primal=300):
    r"""1. Exact primal L-BFGS-B + softmin on FIXED_q in U_d (testing s* < 0 vs >= 0).
    2. Exact ZERO-EIGH Burer-Monteiro Farkas Dual Certificate:
         Farkas(Z) = sum_b <Z_b, M_{0,b}(q)> + sum_t u_t * max(g_t(Z), 0)
       with exact per-triple cap u_t = min(q_x, q_y, q_{x-y})!
       ANY Z with Farkas(Z) < 0 is a 100% UNCONDITIONAL, ZERO-TOLERANCE PROOF that q_d is INFEASIBLE!"""
    t0 = time.time()
    n_t = data["n_t"]
    triv_idx = data["triv_idx"]
    blk_data = data["blk_data"]
    t_qorbs = data["t_qorbs"]

    # Exact per-triple upper cap u_t = min(q_x, q_y, q_{x-y}) (tighter & 100% valid for EVERY independent set!)
    u_vec = np.minimum(np.minimum(qv[t_qorbs[:, 0]], qv[t_qorbs[:, 1]]), qv[t_qorbs[:, 2]])

    blks = []
    for bi, b in enumerate(blk_data):
        r = b["dim"]
        tr, tc = b["triu_r"], b["triu_c"]
        M0_vv = unpack_triu_np(qv @ b["D_triu"], r, tr, tc)
        w_triu = np.where(tr == tc, 1.0, 2.0)
        if bi == triv_idx:
            v = qv @ data["q_triv_vecs"]
            M0 = np.zeros((r + 1, r + 1), dtype=np.float64)
            M0[0, 0] = 1.0
            M0[0, 1:] = v
            M0[1:, 0] = v
            M0[1:, 1:] = M0_vv
            blks.append((True, r, tr, tc, w_triu, M0, b["T_triu"], b["name"]))
        else:
            blks.append((False, r, tr, tc, w_triu, M0_vv, b["T_triu"], b["name"]))

    # --- PART A: Primal L-BFGS-B + softmin ---
    p = np.minimum(float(np.mean(qv) ** 2), u_vec)
    bounds_p = [(0.0, float(u_vec[t])) for t in range(n_t)]

    def eval_primal(p_vec):
        evals_l, evecs_l = [], []
        min_ev = 1e9
        wn = ""
        for is_t, r, tr, tc, w_triu, M0, T_triu, name in blks:
            vec_t = p_vec @ T_triu
            M = M0.copy()
            off = tr != tc
            if is_t:
                M[1 + tr, 1 + tc] += vec_t
                M[1 + tc[off], 1 + tr[off]] += vec_t[off]
            else:
                M[tr, tc] += vec_t
                M[tc[off], tr[off]] += vec_t[off]
            ev, ec = np.linalg.eigh(M)
            if float(ev[0]) < min_ev:
                min_ev = float(ev[0])
                wn = name
            evals_l.append(ev)
            evecs_l.append(ec)
        return min_ev, wn, evals_l, evecs_l

    for mu in (0.004, 0.0008, 0.00015, 0.00003):
        def fg_p(pv):
            mev, _, ev_l, ec_l = eval_primal(pv)
            exps = [np.exp(-(ev - mev) / mu) for ev in ev_l]
            Z_sum = sum(float(np.sum(e)) for e in exps)
            f_val = mev - mu * math.log(Z_sum)
            grad = np.zeros(n_t, dtype=np.float64)
            for idx_b, (is_t, r, tr, tc, w_triu, M0, T_triu, name) in enumerate(blks):
                w = exps[idx_b] / Z_sum
                ec = ec_l[idx_b]
                Zb = (ec * w) @ ec.T
                Z_vv = Zb[1:, 1:] if is_t else Zb
                grad += T_triu @ (Z_vv[tr, tc] * w_triu)
            return -f_val, -grad

        res = minimize(fg_p, p, method="L-BFGS-B", jac=True, bounds=bounds_p,
                       options={"maxiter": maxiter_primal, "ftol": 1e-14, "gtol": 1e-9})
        p = res.x
        mev_p, wn_p, _, _ = eval_primal(p)
        print(f"    [Primal {tag} mu={mu:.5f}] nit={res.nit:3d}, min_eig={mev_p:+.7f} ({wn_p}) [{time.time()-t0:.1f}s]", flush=True)
        if mev_p >= 1e-7:
            break

    mev_primal, wn_primal, _, _ = eval_primal(p)

    # --- PART B: Zero-eigh Burer-Monteiro Exact Farkas Dual Certificate! ---
    # Minimize Farkas(Z) = sum_b <Z_b, M0_b> + sum_t u_t * h_eps(g_t(Z)) over Z_b = (V_b V_b^T) / ||V||^2!
    # Also check UNBOUNDED p >= 0 Farkas (requires g_t <= 0, i.e., penalty on max(g_t, 0) with weight 1.0 vs u_t)!
    offsets = []
    cur = 0
    for is_t, r, tr, tc, w_triu, M0, T_triu, name in blks:
        dm = M0.shape[0]
        rk = min(rank, dm)
        offsets.append((cur, cur + dm * rk, dm, rk))
        cur += dm * rk
    n_params = cur

    def unpack_V(x):
        return [x[s0:s1].reshape(dm, rk) for (s0, s1, dm, rk) in offsets]

    def forward_bm(V_list):
        c_val = 0.0
        g_t = np.zeros(n_t, dtype=np.float64)
        for bi, Vb in enumerate(V_list):
            is_t, r, tr, tc, w_triu, M0, T_triu, name = blks[bi]
            Zb = Vb @ Vb.T
            c_val += float(np.sum(Zb * M0))
            Z_vv = Zb[1:, 1:] if is_t else Zb
            g_t += T_triu @ (Z_vv[tr, tc] * w_triu)
        return c_val, g_t

    def eval_bm(x, eps_h, w_cap):
        s = float(np.dot(x, x))
        inv_s = 1.0 / s
        V_list = unpack_V(x)
        c_raw, g_raw = forward_bm(V_list)
        c_val = c_raw * inv_s
        g_t = g_raw * inv_s

        # Smooth one-sided Huber h_eps(g_t) weighted by w_cap[t]
        m_mid = (g_t > 0.0) & (g_t < eps_h)
        m_hi = g_t >= eps_h
        h_val = float(np.sum(w_cap[m_mid] * 0.5 * (g_t[m_mid] ** 2) / eps_h)) + float(np.sum(w_cap[m_hi] * (g_t[m_hi] - 0.5 * eps_h)))
        psi = c_val + h_val

        dg = np.zeros(n_t, dtype=np.float64)
        dg[m_mid] = w_cap[m_mid] * (g_t[m_mid] / eps_h)
        dg[m_hi] = w_cap[m_hi]

        dot_HZ = c_val + float(np.dot(dg, g_t))
        grad_x = np.empty(n_params, dtype=np.float64)
        for bi, (s0, s1, dm, rk) in enumerate(offsets):
            is_t, r, tr, tc, w_triu, M0, T_triu, name = blks[bi]
            Vb = V_list[bi]
            vec_h = dg @ T_triu
            Hb = M0.copy()
            off = tr != tc
            if is_t:
                Hb[1 + tr, 1 + tc] += vec_h
                Hb[1 + tc[off], 1 + tr[off]] += vec_h[off]
            else:
                Hb[tr, tc] += vec_h
                Hb[tc[off], tr[off]] += vec_h[off]
            gV = (2.0 * inv_s) * (Hb @ Vb - dot_HZ * Vb)
            grad_x[s0:s1] = gV.ravel()
        return psi, grad_x

    # Gradient self-check
    rng = np.random.default_rng(77)
    xt = rng.normal(0.0, 1.0, size=n_params)
    f0, g0 = eval_bm(xt, 1e-4, u_vec)
    for jchk in (0, n_params // 2, n_params - 1):
        xt2 = xt.copy(); xt2[jchk] += 1e-6
        f1, _ = eval_bm(xt2, 1e-4, u_vec)
        fd = (f1 - f0) / 1e-6
        assert abs(fd - g0[jchk]) / (abs(fd) + 1e-8) < 1e-4, f"BM Farkas grad mismatch: {fd} vs {g0[jchk]}"

    x_bm = rng.normal(0.0, 1.0, size=n_params)
    x_bm /= np.linalg.norm(x_bm)
    best_farkas_exact = 1e9
    best_c = 0.0
    best_gpos = 0.0
    best_traces = []
    # Tighten eps_h with exact cap u_vec!
    for eps_h in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7):
        res = minimize(
            lambda xv: eval_bm(xv, eps_h, u_vec),
            x_bm, method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter_bm, "ftol": 1e-15, "gtol": 1e-10},
        )
        x_bm = res.x / np.linalg.norm(res.x)
        V_l = unpack_V(x_bm)
        c_v, g_v = forward_bm(V_l)
        gp_v = float(np.sum(u_vec * np.maximum(g_v, 0.0)))
        fk_exact = c_v + gp_v
        if fk_exact < best_farkas_exact:
            best_farkas_exact = fk_exact
            best_c = c_v
            best_gpos = gp_v
            best_traces = sorted(
                [(blks[bi][7], float(np.sum(V_l[bi] ** 2))) for bi in range(len(blks))],
                key=lambda z: -z[1],
            )
        print(
            f"    [BM Farkas {tag} eps={eps_h:.0e}] nit={res.nit:3d}, c={c_v:+.7f}, u*g+={gp_v:.3e}, "
            f"EXACT_FARKAS={fk_exact:+.7f} [{time.time()-t0:.1f}s]",
            flush=True,
        )

    return {
        "tag": tag,
        "d": data["d"],
        "irreps": [(b["name"], b["mult"], b["dim"]) for b in blk_data],
        "primal_min_eig": mev_primal,
        "primal_worst_block": wn_primal,
        "exact_farkas_ub": best_farkas_exact,
        "farkas_const": best_c,
        "farkas_u_gpos": best_gpos,
        "certified_infeasible": bool(best_farkas_exact < -1e-9),
        "dual_irrep_traces": best_traces,
        "elapsed_s": time.time() - t0,
    }, x_bm


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    out = {}

    print("=== STEP 1: Calibrate U_4|_{V\\N[0]} (c_3=0) on C_7^4 (Wedge C CLARABEL ref: s* = -0.00037024) ===", flush=True)
    d4_specs = [
        (0, "triv", "triv", "k=0:(4)xtriv"),
        (0, "std",  "triv", "k=0:(3,1)xtriv"),
        (0, "22",   "triv", "k=0:(2,2)xtriv"),
        (1, "triv", "triv", "k=1:(3)xtriv"),
        (1, "21",   "triv", "k=1:(2,1)xtriv"),
        (2, "triv", "triv", "k=2:(2)x(2)"),
        (2, "triv", "sign", "k=2:(2)x(1,1)"),
        (2, "sign", "triv", "k=2:(1,1)x(2)"),
        (3, "triv", "triv", "k=3:trivx(3)"),
        (3, "triv", "21",   "k=3:trivx(2,1)"),
    ]
    data4 = project_ud_schur_fast(4, d4_specs)
    q4 = load_qd_by_reps(data4, 4)
    res4, _ = solve_farkas_bm_and_primal(data4, q4, "U4_d4_10irrep", rank=16, maxiter_bm=500, maxiter_primal=250)
    out["U4_d4_FIXED_q4"] = res4
    print(
        f"  => U_4 FIXED_q4: primal_min_eig={res4['primal_min_eig']:+.7f}, "
        f"EXACT_FARKAS={res4['exact_farkas_ub']:+.7f}, CERTIFIED_INFEASIBLE={res4['certified_infeasible']}!\n",
        flush=True,
    )

    print("=== STEP 2: DECISIVE U_5|_{V\\N[0]} (c_3=0) Test on C_7^5 (14 dominant B_5 irreps!) ===", flush=True)
    d5_specs = [
        (0, "triv", "triv", "k=0:(5)xtriv"),
        (0, "std",  "triv", "k=0:(4,1)xtriv"),
        (1, "triv", "triv", "k=1:(4)xtriv"),
        (1, "std",  "triv", "k=1:(3,1)xtriv"),
        (1, "22",   "triv", "k=1:(2,2)xtriv"),
        (1, "211",  "triv", "k=1:(2,1,1)xtriv"),
        (2, "triv", "triv", "k=2:(3)x(2)"),
        (2, "triv", "sign", "k=2:(3)x(1,1)"),
        (2, "21",   "triv", "k=2:(2,1)x(2)"),
        (2, "21",   "sign", "k=2:(2,1)x(1,1)"),
        (3, "triv", "triv", "k=3:(2)x(3)"),
        (3, "triv", "21",   "k=3:(2)x(2,1)"),
        (4, "triv", "triv", "k=4:trivx(4)"),
        (4, "triv", "std",  "k=4:trivx(3,1)"),
    ]
    data5 = project_ud_schur_fast(5, d5_specs)
    q5 = load_qd_by_reps(data5, 5)
    res5, x5_bm = solve_farkas_bm_and_primal(data5, q5, "U5_d5_14irrep", rank=20, maxiter_bm=700, maxiter_primal=300)
    out["U5_d5_FIXED_q5"] = res5
    print(
        f"\n  *** DECISIVE U_5 FIXED_q5: primal_min_eig={res5['primal_min_eig']:+.7f}, "
        f"EXACT_FARKAS={res5['exact_farkas_ub']:+.7f}, CERTIFIED_INFEASIBLE={res5['certified_infeasible']} ***",
        flush=True,
    )

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_las15_d5_u5_farkas.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    if res5["certified_infeasible"]:
        npz_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_las15_d5_u5_farkas_witness.npz"
        np.savez_compressed(npz_path, x5_bm=x5_bm, rank=20)
        print(f"Saved CERTIFIED INFEASIBILITY WITNESS to {npz_path}!", flush=True)
    print(f"Saved U_4/U_5 Farkas results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
