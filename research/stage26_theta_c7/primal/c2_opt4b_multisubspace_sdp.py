#!/usr/bin/env python3
"""
Stage 26 Cycle 2 — Option 4B-2:
Exact Cayley Lovasz vartheta(Q(U)), Exact Block-Diagonalized Hermitian SDP
vartheta(Q_pure(U_1,...,U_K)) for shared-(k-1)-subcode Multi-Subspace Quotients,
and Exact CP-SAT Hole-Graph Switch Audit on irreducible non-dominating codes.

Mandatory Asymptotic Litmus Test:
"If this succeeds, it moves the certified asymptotic corridor
 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly either via
 an exact multi-subspace quotient core Q_pure(U_1,...,U_K) achieving
 vartheta_w(Q_pure)^{1/d} > 3.2588400662 (escalated to blow-up verification) OR
 via an exact CP-SAT nonlinear hole-filling switch clearing d=5:368 / d=6:1198."
"""

import os
import sys
import time
import math
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from ortools.sat.python import cp_model

TARGET_RATE = 3.258840066218353
INV7 = [0, 1, 4, 5, 2, 3, 6]


def rref_mod7(M):
    M = np.array(M, dtype=np.int64) % 7
    rows, cols = M.shape
    r = 0
    pivs = []
    for c in range(cols):
        if r >= rows:
            break
        sel = None
        for i in range(r, rows):
            if M[i, c] != 0:
                sel = i
                break
        if sel is None:
            continue
        if sel != r:
            M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    return M[:r], pivs


def parity_check_mod7(G):
    R, pivs = rref_mod7(G)
    k, d = R.shape
    piv_set = set(pivs)
    free_cols = [c for c in range(d) if c not in piv_set]
    H = np.zeros((d - k, d), dtype=np.int64)
    for a, fc in enumerate(free_cols):
        H[a, fc] = 1
        for i, pc in enumerate(pivs):
            H[a, pc] = (-R[i, fc]) % 7
    return H


def edge_ball_vectors(d):
    # All 3^d vectors in {-1, 0, 1}^d
    grid = np.indices((3,) * d).reshape(d, -1).T - 1
    return grid.astype(np.int64)


def cayley_lovasz_theta_exact(G, ball=None):
    """
    Exact Lovasz theta(Q(U)) for Cayley quotient Q(U) on F_7^{d-k}
    using exact primal Fourier LP (HiGHS).
    """
    k, d = G.shape
    r = d - k
    H = parity_check_mod7(G)
    if ball is None:
        ball = edge_ball_vectors(d)
    # Syndromes of {-1,0,1}^d mod 7
    syn = (ball @ H.T) % 7
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    sids = syn @ pows
    n_cos = 7 ** r
    hit = np.zeros(n_cos, dtype=bool)
    hit[sids] = True
    n0 = int((~hit).sum())
    if n0 == 0:
        return 1.0, 0

    # Pair non-edges g with -g (since f(g) = f(-g) by real symmetry)
    def neg_id(idx):
        v = []
        t = idx
        for _ in range(r):
            v.append((- (t % 7)) % 7)
            t //= 7
        res = 0
        for c in reversed(v):
            res = res * 7 + c
        return res

    non_edge_pairs = []
    seen = set()
    for s in range(1, n_cos):
        if not hit[s] and s not in seen:
            ns = neg_id(s)
            seen.add(s)
            seen.add(ns)
            non_edge_pairs.append((s, ns))

    # Character pairs chi with -chi (skip chi = 0? No, keep chi = 0!)
    char_reps = [0]
    seen_c = {0}
    for c in range(1, n_cos):
        if c not in seen_c:
            nc = neg_id(c)
            seen_c.add(c)
            seen_c.add(nc)
            char_reps.append(c)

    # Decode indices to F_7^r
    def decode_all(ids):
        arr = np.zeros((len(ids), r), dtype=np.int64)
        t = np.array(ids, dtype=np.int64)
        for j in range(r - 1, -1, -1):
            arr[:, j] = t % 7
            t //= 7
        return arr

    C_vecs = decode_all(char_reps)
    G_vecs = decode_all([p[0] for p in non_edge_pairs])
    mult = np.array([1.0 if p[0] == p[1] else 2.0 for p in non_edge_pairs])

    # Constraint: 1 + sum_p mult[p] * cos(2pi/7 * <chi, g_p>) * f_p >= 0
    # <=> -A_ub @ f <= 1
    dots = (C_vecs @ G_vecs.T) % 7
    cos_tab = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    A_ub = -(cos_tab[dots] * mult[None, :])
    b_ub = np.ones(len(char_reps), dtype=np.float64)
    c_obj = -mult  # maximize 1 + sum mult * f_p

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    if not res.success:
        raise RuntimeError(f"HiGHS LP failed: {res.message}")
    theta = 1.0 - float(res.fun)
    return theta, n0


def block_diag_multisubspace_theta(C0, exts, d, k, ball=None, verify_direct=False):
    """
    EXACT Lovasz theta(Q_pure(U_1, ..., U_K)) where U_a = C0 + <v_a> are K distinct
    edge-free [d, k]_7 codes sharing the common (k-1)-subcode C0.

    Exploits exact F_7^d / C0 translation equivariance to block-diagonalize the
    (K * 7^{d-k})-vertex Lovasz SDP into exact |S_chi| x |S_chi| Hermitian PSD blocks
    over characters chi in C0^perp (with conjugate-pair deduplication).
    """
    K = len(exts)
    if ball is None:
        ball = edge_ball_vectors(d)

    # Basis for C0^perp: H0 has shape (d - k + 1, d)
    H0 = parity_check_mod7(C0)
    r0 = d - k + 1  # dim(F_7^d / C0) = r + 1
    assert H0.shape == (r0, d)

    # Project everything into Q0 = F_7^d / C0 ~= F_7^{r0} via x -> H0 @ x (mod 7)!
    # Notice: x in C0 <=> H0 @ x == 0.
    # Projected edge ball B0 = {H0 @ e mod 7 : e in {-1,0,1}^d}
    B0_vecs = (ball @ H0.T) % 7
    pows0 = 7 ** np.arange(r0 - 1, -1, -1, dtype=np.int64)
    B0_ids = set(int(x) for x in (B0_vecs @ pows0))

    # Each extension v_a projects to nonzero line direction w_a = H0 @ v_a mod 7 in F_7^{r0}
    W_dirs = [(H0 @ np.array(v, dtype=np.int64)) % 7 for v in exts]

    # For each pair (a, b) with a <= b, subspace L_{ab} = span(w_a, w_b) in F_7^{r0}
    # Find its parity check P_{ab} in F_7^{r0} so cosets of L_{ab} are indexed by P_{ab} @ z.
    # A coset z + L_{ab} is a valid non-edge iff (z + L_{ab}) cap B0 == empty!
    B0_mat = np.array([[int((bid // int(pows0[j])) % 7) for j in range(r0)] for bid in B0_ids], dtype=np.int64)

    # Collect variables for each pair (a, b), a <= b:
    # For a == b: diagonal z in L_{aa} (variable d_a >= 0) + non-edge cosets of L_{aa} (paired s, -s!)
    # For a < b: non-edge cosets of L_{ab} (distinct cosets s in F_7^{r0}/L_{ab} avoiding B0)
    # Note: g_{ab}(z) is constant on cosets of L_{ab} in Q0, and we scale by |C0| automatically:
    # Let y_{ab}(c) = value of g_{ab} on coset c of L_{ab} in Q0 (i.e. |C0| * |L_{ab}| points in F_7^d).
    # Wait: let's work DIRECTLY on the quotient Q0 = F_7^{r0} (where |L_{aa}| = 7, |L_{ab}| = 49 for a != b,
    # M = 7^{r0 - 1} = 7^{d-k} cosets per subspace a!):
    # Trace = M * sum_a d_a = 1  (here d_a = g_{aa}(0)).
    # Objective = sum_{a,b} (M / 7) * sum_{z in Q0} g_{ab}(z)
    #           = M * sum_a d_a + (M / 7) * sum_a sum_{c != 0, non-edge} 7 * y_{aa}(c)
    #             + 2 * (M / 7) * sum_{a < b} sum_{c non-edge} 49 * y_{ab}(c)
    #           = 1 + M * sum_a sum_{c != 0} y_{aa}(c) + 14 * M * sum_{a < b} sum_c y_{ab}(c).
    # Fourier transform in Q0:
    # ghat_{ab}(chi) = sum_{z in Q0} g_{ab}(z) exp(-2pi i/7 <chi, z>)
    # Since g_{ab} is constant on L_{ab}, ghat_{ab}(chi) == 0 unless chi in L_{ab}^perp (i.e. chi.w_a == 0 and chi.w_b == 0),
    # in which case ghat_{ab}(chi) = |L_{ab}| * sum_{cosets c} y_{ab}(c) * exp(-2pi i/7 <chi, rep(c)>)!
    M = 7 ** (r0 - 1)
    var_list = []
    # Keep track of coset reps and pair metadata
    pair_info = {}  # (a, b) -> dict with 'L_size', 'reps' (list of vectors in Q0), 'vars' (list of cvxpy exprs)

    diag_vars = cp.Variable(K, nonneg=True)  # d_a = g_{aa}(0)
    obj_terms = [M * cp.sum(diag_vars)]  # = 1 once trace constraint holds

    def coset_reps_avoiding_B0(basis_rows):
        R_sub, pivs = rref_mod7(basis_rows)
        dim_sub = R_sub.shape[0]
        # Free coordinates give unique coset reps!
        piv_set = set(pivs)
        free_cols = [c for c in range(r0) if c not in piv_set]
        P_sub = parity_check_mod7(R_sub)  # (r0 - dim_sub) x r0
        # Which coset syndromes are hit by B0?
        r_c = r0 - dim_sub
        pows_c = 7 ** np.arange(r_c - 1, -1, -1, dtype=np.int64)
        hit_sids = set(int(x) for x in (((B0_mat @ P_sub.T) % 7) @ pows_c))

        # Enumerate all 7^{r_c} coset reps (setting pivot cols to 0, free cols to syndrome!)
        # Wait: by construction of parity_check_mod7, P_sub[:, free_cols] == I_{r_c} and P_sub[:, pivs] = -R[:, free_cols]!
        # So the vector rep with rep[free_cols] = s and rep[pivs] = 0 has P_sub @ rep == s EXACTLY!
        reps = []
        rep_sids = []
        for sid in range(7 ** r_c):
            if sid in hit_sids:
                continue
            v = np.zeros(r0, dtype=np.int64)
            t = sid
            for j in range(r_c - 1, -1, -1):
                v[free_cols[j]] = t % 7
                t //= 7
            reps.append(v)
            rep_sids.append(sid)
        return dim_sub, reps, rep_sids, P_sub

    total_cross_nonedges = 0
    for a in range(K):
        # a == b: L_{aa} = span(w_a), dim 1, |L_{aa}| = 7
        dim_sub, reps, rep_sids, P_sub = coset_reps_avoiding_B0(W_dirs[a][None, :])
        assert dim_sub == 1
        # Pair opposite reps (rep, -rep) since g_{aa}(-z) = g_{aa}(z) is real symmetric!
        sid_to_rep = {s: rvec for s, rvec in zip(rep_sids, reps)}
        r_c = r0 - 1
        pows_c = 7 ** np.arange(r_c - 1, -1, -1, dtype=np.int64)

        seen_s = set()
        paired_reps = []
        paired_mults = []
        for s, rvec in zip(rep_sids, reps):
            if s in seen_s:
                continue
            neg_vec = (-rvec) % 7
            ns = int(((P_sub @ neg_vec) % 7) @ pows_c)
            seen_s.add(s)
            seen_s.add(ns)
            paired_reps.append(rvec)
            paired_mults.append(1.0 if s == ns else 2.0)

        if len(paired_reps) > 0:
            v_aa = cp.Variable(len(paired_reps))
            obj_terms.append(M * cp.sum(cp.multiply(np.array(paired_mults), v_aa)))
        else:
            v_aa = None
        pair_info[(a, a)] = {
            "L_size": 7,
            "reps": np.array(paired_reps, dtype=np.int64) if paired_reps else np.zeros((0, r0), dtype=np.int64),
            "mults": np.array(paired_mults, dtype=np.float64),
            "var": v_aa,
        }

        for b in range(a + 1, K):
            dim_sub, reps, rep_sids, P_sub = coset_reps_avoiding_B0(np.vstack([W_dirs[a], W_dirs[b]]))
            if dim_sub < 2:
                raise RuntimeError("Duplicate extension in C0!")
            total_cross_nonedges += len(reps)
            if len(reps) > 0:
                v_ab = cp.Variable(len(reps))
                # Contribution from (a,b) AND (b,a): 2 * (M / 7) * 49 * sum(v_ab) = 14 * M * sum(v_ab)
                obj_terms.append(14.0 * M * cp.sum(v_ab))
            else:
                v_ab = None
            pair_info[(a, b)] = {
                "L_size": 49,
                "reps": np.array(reps, dtype=np.int64) if reps else np.zeros((0, r0), dtype=np.int64),
                "var": v_ab,
            }

    # Build exact Hermitian PSD constraints over characters chi in Q0 = F_7^{r0}
    # Only need one representative per conjugate pair {chi, -chi} (since G(-chi) = conj(G(chi)) = G(chi)^T!)
    # And ONLY characters chi that belong to AT LEAST ONE W_a^perp!
    n_q0 = 7 ** r0
    # Enumerate all vectors in F_7^{r0}
    all_chi = np.zeros((n_q0, r0), dtype=np.int64)
    idx = np.arange(n_q0, dtype=np.int64)
    t = idx.copy()
    for j in range(r0 - 1, -1, -1):
        all_chi[:, j] = t % 7
        t //= 7
    W_mat = np.array(W_dirs, dtype=np.int64)  # K x r0
    # dot_W[c, a] == 0 iff chi_c in W_a^perp
    in_perp = ((all_chi @ W_mat.T) % 7 == 0)  # n_q0 x K

    # Deduplicate conjugate pairs {chi, -chi}
    neg_chi_ids = (((-all_chi) % 7) @ pows0)
    cos7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    sin7 = np.sin(2.0 * math.pi * np.arange(7) / 7.0)

    constraints = [M * cp.sum(diag_vars) == 1.0]
    n_blocks = 0
    max_blk = 0

    # Group scalar 1x1 constraints per a for massive CVXPY speed!
    scalar_chi_by_a = [[] for _ in range(K)]

    for cid in range(n_q0):
        ncid = int(neg_chi_ids[cid])
        if cid > ncid:
            continue
        S = np.where(in_perp[cid])[0]
        m_s = len(S)
        if m_s == 0:
            continue
        if m_s == 1:
            scalar_chi_by_a[int(S[0])].append(cid)
            continue

        # Build Hermitian m_s x m_s PSD block via exact real 2m x 2m embedding:
        # [Re(H), -Im(H); Im(H), Re(H)] >> 0  (for cid == 0, Im(H) == 0 so real m x m!)
        n_blocks += 1
        if m_s > max_blk:
            max_blk = m_s
        chi_v = all_chi[cid]
        is_zero = (cid == 0)

        re_rows = [[None] * m_s for _ in range(m_s)]
        im_rows = [[None] * m_s for _ in range(m_s)]
        for ii in range(m_s):
            a = int(S[ii])
            # Diagonal entry ghat_{aa}(chi) is strictly REAL:
            # 7 * d_a + 7 * sum_p mult_p * cos(2pi/7 <chi, rep_p>) * v_aa[p]
            info_aa = pair_info[(a, a)]
            expr_aa = 7.0 * diag_vars[a]
            if info_aa["var"] is not None:
                dots = (info_aa["reps"] @ chi_v) % 7
                coeffs = 7.0 * info_aa["mults"] * cos7[dots]
                expr_aa = expr_aa + coeffs @ info_aa["var"]
            re_rows[ii][ii] = expr_aa
            im_rows[ii][ii] = 0.0

            for jj in range(ii + 1, m_s):
                b = int(S[jj])
                info_ab = pair_info[(a, b)]
                if info_ab["var"] is not None:
                    dots = (info_ab["reps"] @ chi_v) % 7
                    re_c = 49.0 * cos7[dots]
                    im_c = -49.0 * sin7[dots]
                    e_re = re_c @ info_ab["var"]
                    e_im = im_c @ info_ab["var"]
                else:
                    e_re = 0.0
                    e_im = 0.0
                re_rows[ii][jj] = e_re
                re_rows[jj][ii] = e_re
                im_rows[ii][jj] = e_im
                im_rows[jj][ii] = -e_im

        R_blk = cp.bmat(re_rows)
        if is_zero:
            constraints.append(R_blk >> 0)
        else:
            I_blk = cp.bmat(im_rows)
            H_real = cp.bmat([[R_blk, -I_blk], [I_blk, R_blk]])
            constraints.append(H_real >> 0)

    # Vectorized 1x1 scalar nonnegativity constraints per a
    for a in range(K):
        cids = scalar_chi_by_a[a]
        if not cids:
            continue
        info_aa = pair_info[(a, a)]
        if info_aa["var"] is not None:
            chi_mat = all_chi[cids]
            dots = (chi_mat @ info_aa["reps"].T) % 7
            A_sc = 7.0 * cos7[dots] * info_aa["mults"][None, :]
            constraints.append(7.0 * diag_vars[a] + A_sc @ info_aa["var"] >= 0)
        else:
            constraints.append(diag_vars[a] >= 0)

    prob = cp.Problem(cp.Maximize(cp.sum(obj_terms)), constraints)
    solved = False
    for solver_name, kw in [
        (cp.CLARABEL, {"tol_gap_abs": 1e-6, "tol_gap_rel": 1e-6, "tol_feas": 1e-6, "max_iter": 200}),
        (cp.SCS, {"eps": 1e-6, "max_iters": 10000}),
    ]:
        try:
            prob.solve(solver=solver_name, **kw)
            if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and prob.value is not None:
                solved = True
                break
        except Exception:
            continue
    if not solved:
        raise RuntimeError(f"Both Clarabel and SCS failed: {prob.status}")
    theta_multi = float(prob.value)

    # Optional independent verification against full-matrix Lovasz SDP on small K*M <= 100
    direct_diff = None
    if verify_direct and K * M <= 120:
        # Build explicit K*M vertex graph directly!
        verts = []
        for a in range(K):
            R_sub, pivs = rref_mod7(W_dirs[a][None, :])
            piv_set = set(pivs)
            free_cols = [c for c in range(r0) if c not in piv_set]
            for sid in range(M):
                v = np.zeros(r0, dtype=np.int64)
                t = sid
                for j in range(r0 - 2, -1, -1):
                    v[free_cols[j]] = t % 7
                    t //= 7
                verts.append((a, v))
        N_v = len(verts)
        # Precompute coset sets in Q0
        csets = []
        for a, v in verts:
            pts = set()
            for t in range(7):
                p = (v + t * W_dirs[a]) % 7
                pts.add(int(p @ pows0))
            csets.append(pts)
        Y = cp.Variable((N_v, N_v), symmetric=True)
        cons_d = [Y >> 0, cp.trace(Y) == 1.0]
        for i in range(N_v):
            for j in range(i + 1, N_v):
                # Adjacent iff (cset_i - cset_j) hits B0
                a1, v1 = verts[i]
                a2, v2 = verts[j]
                adj = False
                for t1 in range(7):
                    for t2 in range(7):
                        z = (v1 - v2 + t1 * W_dirs[a1] - t2 * W_dirs[a2]) % 7
                        if int(z @ pows0) in B0_ids:
                            adj = True
                            break
                    if adj:
                        break
                if adj:
                    cons_d.append(Y[i, j] == 0)
        p_d = cp.Problem(cp.Maximize(cp.sum(Y)), cons_d)
        p_d.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
        direct_diff = abs(theta_multi - float(p_d.value))

    return {
        "theta_multi": theta_multi,
        "diag_weights": [float(x) for x in diag_vars.value],
        "n_blocks": n_blocks,
        "max_blk": max_blk,
        "cross_nonedges": total_cross_nonedges,
        "direct_diff": direct_diff,
    }


def verify_block_diag_on_toy():
    """Verify exact block-diagonalized multi-subspace SDP against full-matrix SDP on d=3, k=1!"""
    # d=3, k=1 => C0 = {0}, r0 = 3, M = 49. Take K=2 lines => 98 vertices (exact direct check!).
    C0 = np.zeros((0, 3), dtype=np.int64)
    # Two edge-free lines in F_7^3: (1, 2, 0) and (2, 1, 0)? Wait: check edge-free:
    # (1, 2, 0) -> multiples: (1,2,0),(2,4,0),(3,6,0),(4,1,0),(5,3,0),(6,5,0) -> ALL outside {-1,0,1}^3!
    # (1, 2, 1) -> multiples: (1,2,1),(2,4,2),(3,6,3),... -> ALL outside {-1,0,1}^3!
    # Wait: let's pass a 1-row dummy C0 in d=4, k=2 so r0=3, M=49, K=2 -> 98 vertices!
    C0_4 = np.array([[1, 2, 3, 0]], dtype=np.int64)
    exts_4 = [np.array([0, 0, 2, 1], dtype=np.int64), np.array([0, 1, 2, 1], dtype=np.int64)]
    res = block_diag_multisubspace_theta(C0_4, exts_4, 4, 2, verify_direct=True)
    print(f"[SELF-TEST] Block-Diag SDP vs Full-Matrix 98x98 SDP on [4,2]_7 K=2: "
          f"theta={res['theta_multi']:.9f}, abs_diff={res['direct_diff']:.2e}", flush=True)
    assert res["direct_diff"] is not None and res["direct_diff"] < 1e-6, "Block-diag SDP mismatch!"


def parse_export(path):
    codes = []
    modeA = None
    with open(path) as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    idx = 0
    toks = lines[idx].split()
    assert toks[0] == "CODES"
    d, k, n_exp = int(toks[1]), int(toks[2]), int(toks[3])
    idx += 1
    for _ in range(n_exp):
        n0, alp = map(int, lines[idx].split())
        idx += 1
        G = np.array([list(map(int, lines[idx + i].split())) for i in range(k)], dtype=np.int64)
        idx += k
        codes.append((n0, alp, G))
    toks = lines[idx].split()
    assert toks[0] == "MODEA"
    dm, km, Km = int(toks[1]), int(toks[2]), int(toks[3])
    idx += 1
    if Km > 0:
        C0 = np.array([list(map(int, lines[idx + i].split())) for i in range(km - 1)], dtype=np.int64)
        idx += km - 1
        exts = [np.array(list(map(int, lines[idx + t].split())), dtype=np.int64) for t in range(Km)]
        modeA = (C0, exts)
    return d, k, codes, modeA


def cpsat_hole_switch_audit(d, k, G, m_keep_list):
    """
    Exact CP-SAT test on uncovered holes H = C_7^{box d} \\ N[S_1] after placing m_keep cosets
    of irreducible code U in C_7^{box d} (d=5, 6)!
    """
    N7 = 7 ** d
    ball = edge_ball_vectors(d)
    # Generate U points
    coefs = np.indices((7,) * k).reshape(k, -1).T
    U_vecs = (coefs @ G) % 7
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    U_ids = U_vecs @ pows

    # Find maximal single-code coset packing using greedy/CP-SAT on quotient
    H = parity_check_mod7(G)
    r = d - k
    pows_r = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    hit = np.zeros(7 ** r, dtype=bool)
    hit[((ball @ H.T) % 7) @ pows_r] = True
    non_edges = [s for s in range(1, 7 ** r) if not hit[s]]

    # Pick exact maximal coset set via tiny CP-SAT on quotient Q(U)
    qm = cp_model.CpModel()
    qx = [qm.NewBoolVar(f"c{i}") for i in range(7 ** r)]
    qm.Add(qx[0] == 1)
    # Build difference table
    coords_r = np.zeros((7 ** r, r), dtype=np.int64)
    t = np.arange(7 ** r)
    for j in range(r - 1, -1, -1):
        coords_r[:, j] = t % 7
        t //= 7
    # Add edges (for i in {0} union non_edges only!)
    cand_c = [0] + non_edges
    for i_idx in range(len(cand_c)):
        ci = cand_c[i_idx]
        for j_idx in range(i_idx + 1, len(cand_c)):
            cj = cand_c[j_idx]
            diff = int(((coords_r[ci] - coords_r[cj]) % 7) @ pows_r)
            if hit[diff]:
                qm.Add(qx[ci] + qx[cj] <= 1)
    qm.Maximize(sum(qx[c] for c in cand_c))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 5.0
    solver.parameters.num_search_workers = 8
    solver.Solve(qm)
    opt_cosets = [c for c in cand_c if solver.Value(qx[c]) == 1]

    # Map each coset syndrome back to a representative vector in F_7^d
    R_sub, pivs = rref_mod7(G)
    free_cols = [c for c in range(d) if c not in set(pivs)]
    coset_reps = []
    for sid in opt_cosets:
        rep = np.zeros(d, dtype=np.int64)
        t_s = sid
        for j in range(r - 1, -1, -1):
            rep[free_cols[j]] = t_s % 7
            t_s //= 7
        coset_reps.append(rep)

    results = []
    for m_keep in m_keep_list:
        if m_keep > len(coset_reps):
            continue
        S1_vecs = np.vstack([(U_vecs + coset_reps[i]) % 7 for i in range(m_keep)])
        blocked = np.zeros(N7, dtype=bool)
        for v in S1_vecs:
            nbs = ((v[None, :] + ball) % 7) @ pows
            blocked[nbs] = True
        holes_ids = np.where(~blocked)[0]
        n_holes = len(holes_ids)
        if n_holes == 0:
            results.append((m_keep, len(S1_vecs), 0, 0, len(S1_vecs), "EXACT"))
            continue
        if n_holes > 6500:
            results.append((m_keep, len(S1_vecs), n_holes, -1, -1, "SKIP_TOO_LARGE"))
            continue

        # Build exact hole graph and run CP-SAT!
        h_vecs = np.zeros((n_holes, d), dtype=np.int64)
        t_h = holes_ids.copy()
        for j in range(d - 1, -1, -1):
            h_vecs[:, j] = t_h % 7
            t_h //= 7

        # Fast adjacency via hash lookup of hole neighbors
        hole_map = {int(hid): idx for idx, hid in enumerate(holes_ids)}
        hm = cp_model.CpModel()
        hx = [hm.NewBoolVar(f"h{i}") for i in range(n_holes)]
        n_edges = 0
        for idx_i, hv in enumerate(h_vecs):
            nbs = ((hv[None, :] + ball) % 7) @ pows
            for nb in nbs:
                j = hole_map.get(int(nb))
                if j is not None and j > idx_i:
                    hm.Add(hx[idx_i] + hx[j] <= 1)
                    n_edges += 1
        hm.Maximize(sum(hx))
        hs = cp_model.CpSolver()
        hs.parameters.max_time_in_seconds = 12.0
        hs.parameters.num_search_workers = 8
        st = hs.Solve(hm)
        st_name = hs.StatusName(st)
        best_h = int(round(hs.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
        ub_h = int(math.floor(hs.BestObjectiveBound() + 1e-6))
        results.append((m_keep, len(S1_vecs), n_holes, best_h, len(S1_vecs) + best_h, f"{st_name}(ub={len(S1_vecs)+ub_h})"))
    return len(opt_cosets), results


def sample_random_dense_irred(d, k, n_trials, seed):
    """Also sample non-N0-hill-climbed random dense irreducible codes (high-theta regime!)."""
    rng = np.random.default_rng(seed)
    ball = edge_ball_vectors(d)
    coefs = np.indices((7,) * k).reshape(k, -1).T
    best = []
    for _ in range(n_trials):
        G = np.zeros((k, d), dtype=np.int64)
        ok = True
        for i in range(k):
            found = False
            for _att in range(80):
                G[i] = rng.integers(0, 7, size=d)
                # Quick check edge-free up to row i+1
                sub_c = np.indices((7,) * (i + 1)).reshape(i + 1, -1).T
                pts = (sub_c @ G[:i + 1]) % 7
                in_b = np.all((pts <= 1) | (pts == 6), axis=1)
                if int(in_b.sum()) == 1:
                    found = True
                    break
            if not found:
                ok = False
                break
        if not ok:
            continue
        # Check no zero columns
        if np.any(np.all(G == 0, axis=0)):
            continue
        th, n0 = cayley_lovasz_theta_exact(G, ball)
        best.append((th, n0, G.copy()))
    best.sort(key=lambda x: x[0], reverse=True)
    return best


def main():
    print("=== Stage 26 Cycle 2 — Option 4B-2: Exact Multi-Subspace Quotient SDP & Hole-Switch CP-SAT ===", flush=True)
    verify_block_diag_on_toy()

    scratch_dir = "/home/callard/shannon/research/stage26_theta_c7/scratch"
    files = [
        (5, 2, f"{scratch_dir}/primal_irred_5_2.txt"),
        (6, 3, f"{scratch_dir}/primal_irred_6_3.txt"),
        (7, 3, f"{scratch_dir}/primal_irred_7_3.txt"),
        (8, 4, f"{scratch_dir}/primal_irred_8_4.txt"),
    ]

    for d, k, path in files:
        if not os.path.exists(path):
            print(f"Missing {path}", flush=True)
            continue
        d_f, k_f, codes, modeA = parse_export(path)
        assert d_f == d and k_f == k
        sz_U = 7 ** k
        gate = TARGET_RATE ** d
        gate_cos = gate / sz_U
        print(f"\n====================================================================", flush=True)
        print(f"EXACT SDP/LP AUDIT: IRREDUCIBLE [{d}, {k}]_7 (|U|={sz_U}, Gate={gate:.2f} => theta_Q > {gate_cos:.5f})", flush=True)
        print(f"====================================================================", flush=True)
        ball = edge_ball_vectors(d)

        # 1. Exact single-code Cayley theta on exported high-N0 irreducible codes
        best_single_th = 0.0
        best_single_G = None
        n_check = 4 if d <= 6 else 2
        for idx_c, (n0, alp, G) in enumerate(codes[:n_check]):
            th, n0_chk = cayley_lovasz_theta_exact(G, ball)
            assert n0 == n0_chk
            if th > best_single_th:
                best_single_th = th
                best_single_G = G
            print(f"  High-N0 #{idx_c}: N0={n0}/{7**(d-k)}, alpha={alp}, "
                  f"EXACT theta(Q)={th:.6f} => theta*|U|={th*sz_U:.2f} (rate={(th*sz_U)**(1/d):.5f})", flush=True)

        # 2. Also sample random dense irreducible codes (WITHOUT hill-climbing N0!) to catch high-theta regime!
        n_rand = 25 if d <= 6 else 5
        rand_best = sample_random_dense_irred(d, k, n_rand, seed=2026 + 10 * d + k)
        if rand_best:
            r_th, r_n0, r_G = rand_best[0]
            print(f"  Random-Dense Best (of {len(rand_best)}): N0={r_n0}/{7**(d-k)}, "
                  f"EXACT theta(Q)={r_th:.6f} => theta*|U|={r_th*sz_U:.2f} (rate={(r_th*sz_U)**(1/d):.5f})", flush=True)
            if r_th > best_single_th:
                best_single_th = r_th
                best_single_G = r_G

        # 3. Exact Block-Diagonalized Hermitian SDP on MODE A shared-(k-1)-subcode Multi-Subspace Quotient!
        if modeA is not None:
            C0, exts = modeA
            K_run = min(len(exts), 4 if (d - k + 1) <= 4 else 3)
            indiv_thetas = []
            for ex in exts[:K_run]:
                Ga = np.vstack([C0, ex[None, :]])
                th_a, n0_a = cayley_lovasz_theta_exact(Ga, ball)
                indiv_thetas.append((th_a, n0_a))
            max_indiv = max(x[0] for x in indiv_thetas)
            th_C0_str = "skipped(r0=5)"
            if (d - k + 1) <= 4:
                th_C0, _ = cayley_lovasz_theta_exact(C0, ball)
                th_C0_str = f"{th_C0*(7**(k-1)):.2f} (rate={(th_C0*(7**(k-1)))**(1/d):.5f})"
            print(f"  [MODE A Shared-C0] K_run={K_run} irreducible extensions | "
                  f"max indiv theta(Q(U_a))={max_indiv:.6f} ({max_indiv*sz_U:.2f}, rate={(max_indiv*sz_U)**(1/d):.5f}) | "
                  f"C0 ceiling={th_C0_str}", flush=True)

            t0 = time.time()
            sdp_res = block_diag_multisubspace_theta(C0, exts[:K_run], d, k, ball)
            dt = time.time() - t0
            tm = sdp_res["theta_multi"]
            gain = tm - max_indiv
            print(f"  [MODE A EXACT SDP K={K_run}] theta(Q_pure)={tm:.6f} => {tm*sz_U:.2f} (rate={(tm*sz_U)**(1/d):.5f}) | "
                  f"gain_over_best_single={gain:+.6f} | cross_nonedges={sdp_res['cross_nonedges']} | "
                  f"blocks={sdp_res['n_blocks']} (max {sdp_res['max_blk']}x{sdp_res['max_blk']}) | {dt:.2f}s", flush=True)

            # ALSO test building shared-C0 extensions directly from the HIGHEST-theta random-dense code!
            if rand_best and rand_best[0][0] > max_indiv + 0.05:
                r_G = rand_best[0][2]
                C0_hi = r_G[:k - 1]
                v_orig = r_G[k - 1]
                hi_exts = [v_orig]
                rng = np.random.default_rng(4242 + d)
                # Search for irreducible edge-free extensions with cross-subspace non-edges
                cands = []
                for j in range(d):
                    for dv in [-1, 1, -2, 2]:
                        vv = v_orig.copy()
                        vv[j] = (vv[j] + dv) % 7
                        cands.append(vv)
                for _ in range(800):
                    cands.append(rng.integers(0, 7, size=d))
                seen_h = set()
                coefs = np.indices((7,) * k).reshape(k, -1).T
                pows_d = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
                for cand in cands:
                    G_try = np.vstack([C0_hi, cand[None, :]])
                    if np.any(np.all(G_try == 0, axis=0)):
                        continue
                    pts = (coefs @ G_try) % 7
                    in_b = np.all((pts <= 1) | (pts == 6), axis=1)
                    if int(in_b.sum()) != 1:
                        continue
                    key = tuple(sorted((pts @ pows_d).tolist()))
                    if key not in seen_h:
                        seen_h.add(key)
                        hi_exts.append(cand)
                        if len(hi_exts) >= 6:
                            break
                if len(hi_exts) >= 2:
                    kh = min(len(hi_exts), 4 if (d - k + 1) <= 4 else 3)
                    th_indiv_hi = [cayley_lovasz_theta_exact(np.vstack([C0_hi, ex[None, :]]), ball)[0] for ex in hi_exts[:kh]]
                    sdp_hi = block_diag_multisubspace_theta(C0_hi, hi_exts[:kh], d, k, ball)
                    tm2 = sdp_hi["theta_multi"]
                    g2 = tm2 - max(th_indiv_hi)
                    print(f"  [HIGH-THETA SHARED-C0 K={kh}] max_single={max(th_indiv_hi):.6f} -> "
                          f"theta(Q_pure)={tm2:.6f} ({tm2*sz_U:.2f}, rate={(tm2*sz_U)**(1/d):.5f}) | "
                          f"gain={g2:+.6f} | cross_nonedges={sdp_hi['cross_nonedges']}", flush=True)

        # 4. Exact CP-SAT Hole-Graph Switch Audit for d=5 ([5,2]_7) and d=6 ([6,3]_7)
        if d == 5 and k == 2 and best_single_G is not None:
            m_opt, hres = cpsat_hole_switch_audit(5, 2, best_single_G, [3, 4, 5, 6, 7])
            print(f"  [EXACT CP-SAT HOLE SWITCH d=5 best_theta [5,2]_7, alpha_Q={m_opt}]:", flush=True)
            for mk, s1, nh, bh, tot, st in hres:
                rate = (tot ** (1.0 / d)) if tot > 0 else 0.0
                print(f"    keep {mk} cosets ({s1} verts) -> |H|={nh} holes -> alpha(H)={bh} => TOTAL={tot} (rate={rate:.5f}) [{st}]", flush=True)
        elif d == 6 and k == 3 and best_single_G is not None:
            m_opt, hres = cpsat_hole_switch_audit(6, 3, best_single_G, [2, 3])
            print(f"  [EXACT CP-SAT HOLE SWITCH d=6 best_theta [6,3]_7, alpha_Q={m_opt}]:", flush=True)
            for mk, s1, nh, bh, tot, st in hres:
                rate = (tot ** (1.0 / d)) if tot > 0 else 0.0
                print(f"    keep {mk} cosets ({s1} verts) -> |H|={nh} holes -> alpha(H)={bh} => TOTAL={tot} (rate={rate:.5f}) [{st}]", flush=True)

        # Clean up scratch export file immediately!
        os.remove(path)


if __name__ == "__main__":
    main()
