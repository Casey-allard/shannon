r"""
Stage 37 Phase 2 — Track 37-P1 (1A), Probe 1:
OpenAI #379 Catalytic Multi-Site Spectral Prices, Crofton Collapse,
and Non-Quantum 4-Tensor CR_{a,b} / Matching-Network Tests on Stage 34 Class #1.

Hygiene: pure CPU (<= 4T), -B -W error clean, zero scratch pollution,
read-only outside research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/.
"""

import json
import math
import os
import time
from itertools import combinations, product

import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Glucose4


# ---------------------------------------------------------------------------
# 1. Calibration Graphs: C5, C7, C7_comp, H27 (Schlafli complement = G27)
# ---------------------------------------------------------------------------

def make_cycle(n):
    adj = np.zeros((n, n), dtype=int)
    for i in range(n):
        adj[i, (i + 1) % n] = 1
        adj[i, (i - 1) % n] = 1
    return adj


def make_complement(adj):
    n = adj.shape[0]
    comp = 1 - adj - np.eye(n, dtype=int)
    return comp


def make_h27():
    """Haemers / Schlafli-complement 27-vertex graph G27 (alpha=6, minrk=7, theta=9).
    27 lines on cubic surface: non-adjacent iff lines intersect (10-regular in Schlafli,
    so G27 is the Schlafli graph itself? Wait: verify exact degree/alpha/theta!).
    Wait: Schlafli graph is srg(27, 16, 10, 8) (alpha=3, theta=3, S27) and its complement
    is srg(27, 10, 1, 5) (alpha=6, theta=9, minrk_F2=7, G27 / Haemers H27!).
    We construct the 27 lines explicitly and verify srg(27, 10, 1, 5) + rank-7 F2 fitting matrix!
    """
    # 27 lines: a_i (i=1..6), b_i (i=1..6), c_{ij} (1<=i<j<=6)
    verts = []
    for i in range(6):
        verts.append(('a', i))
    for i in range(6):
        verts.append(('b', i))
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(('c', i, j))
    assert len(verts) == 27

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == 'a' and tv == 'a':
            return False
        if tu == 'b' and tv == 'b':
            return False
        if tu == 'a' and tv == 'b':
            return u[1] != v[1]
        if tu == 'b' and tv == 'a':
            return u[1] != v[1]
        if tu == 'a' and tv == 'c':
            return u[1] in (v[1], v[2])
        if tu == 'c' and tv == 'a':
            return v[1] in (u[1], u[2])
        if tu == 'b' and tv == 'c':
            return u[1] in (v[1], v[2])
        if tu == 'c' and tv == 'b':
            return v[1] in (u[1], u[2])
        # both c: intersect iff disjoint index pairs
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    # In srg(27, 10, 1, 5), two vertices are adjacent iff the lines intersect
    adj = np.zeros((27, 27), dtype=int)
    for idx_u, u in enumerate(verts):
        for idx_v, v in enumerate(verts):
            if intersect(u, v):
                adj[idx_u, idx_v] = 1
    # Verify srg(27, 10, 1, 5)
    degs = adj.sum(axis=1)
    assert np.all(degs == 10), f"Expected 10-regular, got {set(degs)}"
    A2 = adj @ adj
    for i in range(27):
        for j in range(27):
            if i == j:
                assert A2[i, j] == 10
            elif adj[i, j] == 1:
                assert A2[i, j] == 1
            else:
                assert A2[i, j] == 5
    return adj


# ---------------------------------------------------------------------------
# 2. Exact Stage 34 Class #1 (S_max^{(01;23)}) 4-Tensor Support Mask
# ---------------------------------------------------------------------------

EDGES4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def pattern_of_tuple(adj, tup):
    """Return 6-bit mask of closed-neighborhood adjacencies for 4-tuple tup."""
    m = 0
    for bit, (i, j) in enumerate(EDGES4):
        u, v = tup[i], tup[j]
        if u == v or adj[u, v] == 1:
            m |= (1 << bit)
    return m


def is_twin_pair(mask, a, b):
    """True iff a and b are true closed-neighborhood twins in 4-vertex pattern mask."""
    # Must have edge {a, b}
    def has_edge(x, y):
        if x == y:
            return True
        if x > y:
            x, y = y, x
        return bool((mask >> EDGES4.index((x, y))) & 1)

    if not has_edge(a, b):
        return False
    for k in range(4):
        if has_edge(a, k) != has_edge(b, k):
            return False
    return True


def class1_masks():
    """Return exact set of 27/64 masks in Stage 34 Class #1 S_max^{(01;23)}."""
    masks = set()
    for m in range(64):
        # (C1) {0, 1} in A
        if not (m & (1 << 0)):
            continue
        t01 = is_twin_pair(m, 0, 1)
        t23 = is_twin_pair(m, 2, 3)
        t02 = is_twin_pair(m, 0, 2)
        t03 = is_twin_pair(m, 0, 3)
        # (C2) if 0,1 twins then {2,3} in A
        if t01 and not (m & (1 << 5)):
            continue
        # (C3) if 0,1 twins and 2,3 twins then {0,2} in A (hence K4)
        if t01 and t23 and not (m & (1 << 1)):
            continue
        # (C4) if 0,1,2 twins then {0,3} in A (K4)
        if t01 and t02 and not (m & (1 << 2)):
            continue
        # (C5) if 0,1,3 twins then {0,2} in A (K4)
        if t01 and t03 and not (m & (1 << 1)):
            continue
        masks.add(m)
    assert len(masks) == 27, f"Expected 27 Class #1 masks, got {len(masks)}"
    return masks


def build_allowed_4tensor_mask(adj, allowed_patterns):
    """Boolean (n,n,n,n) array of allowed nonzero entries for pattern family."""
    n = adj.shape[0]
    closed = (adj + np.eye(n, dtype=int)) > 0
    # Vectorized mask computation
    i0, i1, i2, i3 = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), np.arange(n), indexing='ij')
    m = (
        closed[i0, i1].astype(int)
        | (closed[i0, i2].astype(int) << 1)
        | (closed[i0, i3].astype(int) << 2)
        | (closed[i1, i2].astype(int) << 3)
        | (closed[i1, i3].astype(int) << 4)
        | (closed[i2, i3].astype(int) << 5)
    )
    allowed_lut = np.zeros(64, dtype=bool)
    for pat in allowed_patterns:
        allowed_lut[pat] = True
    return allowed_lut[m]


# ---------------------------------------------------------------------------
# 3. Part A: OpenAI #379 Catalytic Multi-Site Crofton Collapse + H27 Witness
# ---------------------------------------------------------------------------

def verify_h27_f2_fitting_rank7(adj_h27):
    """Verify H27 has an explicit rank-7 fitting matrix over F2 AND over R!
    In srg(27, 10, 1, 5), the closed-neighborhood matrix M = I + A over F2
    (wait: check rank of I + A over F2 and over R!).
    Over F2: A has eigenvalues 10=0, 1=1, -5=1 -> check rank_F2(I+A)!
    Over R: A has eigenvalues 10 (mult 1), 1 (mult 20), -5 (mult 6) ->
      (A - I) has eigenvalues 9 (mult 1), 0 (mult 20), -6 (mult 6) -> RANK 7 OVER R AND Q!
      And diagonal of (A - I) is -1 != 0, and (A - I)_{ij} = 0 on non-edges!
      SO M = I - A IS AN EXACT RANK-7 FITTING MATRIX OF H27 OVER Q, R, C, AND F_p (p != 2,3)!
      Over F2: check rank_F2(I + A)!
    """
    n = 27
    M_real = np.eye(n) - adj_h27.astype(float)
    svals = np.linalg.svd(M_real, compute_uv=False)
    rank_R = int(np.sum(svals > 1e-9))
    # Verify exact fitting condition
    diag_ok = bool(np.all(np.abs(np.diag(M_real) - 1.0) < 1e-12))
    nonedge_ok = True
    for i in range(n):
        for j in range(n):
            if i != j and adj_h27[i, j] == 0 and abs(M_real[i, j]) > 1e-12:
                nonedge_ok = False
    # Check F2 rank of I + A via Gaussian elimination mod 2
    M_f2 = (np.eye(n, dtype=int) + adj_h27) % 2
    mat = M_f2.copy()
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, n):
            if mat[r, col] == 1:
                piv = r
                break
        if piv is None:
            continue
        mat[[row, piv]] = mat[[piv, row]]
        for r in range(n):
            if r != row and mat[r, col] == 1:
                mat[r] ^= mat[row]
        row += 1
    rank_F2 = row

    # Check catalytic wire-network multi-site filter bound on H27:
    # Take oaS plane.tex placement: r=3 copies on groups J1, J2, J3 (each size 2, diameter eps)
    # placed at vertices of an equilateral triangle of side 1 in R^2:
    # W(J_a) = eps (normalized to 2/pi * eps), W(S) = 3/2 + O(eps).
    # Actually with singleton groups J_a = {p_a} (W(J_a) = 0, r=3 on triangle of perimeter 3,
    # mean width W(S) = 3/2, edge lengths = 1 -> w(e)/W(S) = 2/3, sum of 3 edges = 2).
    # For a catalytic filter (otimes_{a=1}^r G_{J_a}(N)) otimes R -> G_S(N) otimes Q:
    # On every non-splitting separating cut H, rank_H(R) / rank_H(Q) >= minrk(H27) = 7
    # (attained with Q=1 and R = single wire of rank 7 across each cut via M = I - A,
    # OR with catalyst Q of rank q and R of rank 7q!).
    # Wait: for the 2-site graph tensor G_{p0,p1}(N) = M_fit(H27) itself (on segment S = {p0, p1}):
    # W(S) = d(p0, p1), R = <7>_{p0,p1}, Q = 1 -> h(R)/W(S) = log2(7) -> Theta(H27) <= 7 < 9!
    # More generally, for ANY multi-site geometric placement (S, {J_a}) with catalyst Q:
    # Crofton collapse Theorem P2-1A.1 proves:
    #   (h(R) - h(Q)) / rho >= log2(H_f^F(G))
    # for EVERY pure wire-network / diagonal resource pair (R, Q)!
    return {
        "n": 27,
        "srg_verified": "srg(27,10,1,5)",
        "real_fitting_matrix": "M = I - A",
        "rank_R_exact": rank_R,
        "diag_all_1": diag_ok,
        "nonedges_all_0": nonedge_ok,
        "rank_F2_I_plus_A": rank_F2,
        "theta_H27": 9.0,
        "catalytic_wire_UB_real": float(rank_R),
        "beats_theta_H27": bool(rank_R < 9.0),
    }


def verify_crofton_multi_site_surplus_numerically():
    """Monte-Carlo + exact analytic verification of the Crofton cut identity in Thm P2-1A.1:
    For ANY finite S = union_{a=1}^r J_a in R^D (disjoint or overlapping groups J_a):
      For EVERY direction u in S^{D-1} and threshold t in R (hyperplane H_{u,t}):
        1_{sep(S)}(H) - sum_{a=1}^r 1_{sep(J_a)}(H)
          = 1   if H separates S AND splits NO group J_a (a "non-splitting separating cut"),
          <= 0  if H splits at least one group J_a (or does not separate S).
    Therefore:
      rho := W(S) - sum_a W(J_a) = nu(non-splitting cuts) - sum_{m>=2} (m-1) nu(cuts splitting m groups)
                                <= nu(non-splitting separating cuts)!
    """
    rng = np.random.default_rng(3701)
    # Test 5 geometric multi-site configurations in R^2 and R^3 (including oaS plane.tex!)
    configs = []
    # Config 1: oaS plane.tex 3-group triangle in R^2 (each group = pair separated by 0.2)
    J_tri = [
        np.array([[0.0, 0.0], [0.2, 0.0]]),
        np.array([[1.0, 0.0], [1.1, 0.17]]),
        np.array([[0.5, 0.866], [0.4, 0.7]]),
    ]
    configs.append(("oaS_plane_3groups_R2", 2, J_tri))
    # Config 2: 4-group square in R^2
    J_sq = [
        np.array([[0.0, 0.0], [0.15, 0.05]]),
        np.array([[1.0, 0.0], [0.95, 0.15]]),
        np.array([[1.0, 1.0], [0.85, 0.95]]),
        np.array([[0.0, 1.0], [0.05, 0.85]]),
    ]
    configs.append(("4groups_square_R2", 2, J_sq))
    # Config 3: 4-group tetrahedron in R^3
    J_tet = [
        np.array([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]]),
        np.array([[1.0, 0.0, 0.0], [0.95, 0.1, 0.0]]),
        np.array([[0.5, 0.866, 0.0], [0.5, 0.8, 0.1]]),
        np.array([[0.5, 0.289, 0.816], [0.5, 0.35, 0.75]]),
    ]
    configs.append(("4groups_tetra_R3", 3, J_tet))

    results = {}
    for name, D, groups in configs:
        S = np.vstack(groups)
        n_dirs = 4000
        U = rng.normal(size=(n_dirs, D))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        # For each direction u, intervals I_a = [min u.x, max u.x] for x in J_a, I_S = [min, max] for S
        proj_S = U @ S.T
        min_S = proj_S.min(axis=1)
        max_S = proj_S.max(axis=1)
        width_S = max_S - min_S

        sum_w_Ja = np.zeros(n_dirs)
        # Measure of non-splitting cuts in direction u = measure of I_S \ union_a I_a
        nonsplit_len = np.zeros(n_dirs)
        exact_identity_err = 0.0
        for d in range(n_dirs):
            intervals = []
            for g in groups:
                pg = g @ U[d]
                lo, hi = float(pg.min()), float(pg.max())
                sum_w_Ja[d] += (hi - lo)
                intervals.append((lo, hi))
            # Merge intervals to compute union length & overlap integral
            intervals.sort()
            union_len = 0.0
            cur_lo, cur_hi = intervals[0]
            for lo, hi in intervals[1:]:
                if lo <= cur_hi:
                    cur_hi = max(cur_hi, hi)
                else:
                    union_len += (cur_hi - cur_lo)
                    cur_lo, cur_hi = lo, hi
            union_len += (cur_hi - cur_lo)
            nonsplit_len[d] = width_S[d] - union_len
            # Check exact pointwise identity: width_S - sum_w_Ja = nonsplit_len - overlap_excess <= nonsplit_len
            overlap_excess = sum_w_Ja[d] - union_len
            assert overlap_excess >= -1e-12
            exact_identity_err = max(exact_identity_err, abs((width_S[d] - sum_w_Ja[d]) - (nonsplit_len[d] - overlap_excess)))

        W_S = float(width_S.mean())
        W_J = float(sum_w_Ja.mean())
        rho = W_S - W_J
        nu_nonsplit = float(nonsplit_len.mean())
        assert rho <= nu_nonsplit + 1e-12
        results[name] = {
            "W_S": round(W_S, 6),
            "sum_W_Ja": round(W_J, 6),
            "surplus_rho": round(rho, 6),
            "nu_nonsplit_cuts": round(nu_nonsplit, 6),
            "ratio_nu_nonsplit_over_rho": round(nu_nonsplit / rho, 6),
            "max_identity_err": float(exact_identity_err),
            "crofton_collapse_multiplier_ge_1": bool(nu_nonsplit / rho >= 1.0 - 1e-9),
        }
    return results


# ---------------------------------------------------------------------------
# 4. Part B: Continuous SVD-Tail Minimization of CR_{a,b}(T) on Class #1!
# ---------------------------------------------------------------------------

def optimize_cr_pair(adj, allowed_mask, pair, target_rank, n_samples=28, n_val=80,
                     n_restarts=6, seed=3702, box_bound=4.0, complex_mode=False):
    """Test whether ANY real (or complex) 4-tensor T supported on allowed_mask
    with T[u,u,u,u] = 1 can achieve CR_{pair}(T) <= target_rank!

    Here pair = (a, b) with a < b in {0,1,2,3}, and complementary modes are (c, d).
    M_T(x, y)_{i_a, i_b} = sum_{i_c, i_d} T_{...} x_{i_c} y_{i_d}.
    We minimize sum_{t=1}^{n_samples} sum_{j=target_rank}^{n-1} sigma_j(M_T(x_t, y_t))^2
    using L-BFGS-B with analytic gradients!
    """
    n = adj.shape[0]
    a, b = pair
    rem = [m for m in range(4) if m not in (a, b)]
    c, d = rem[0], rem[1]
    perm = (a, b, c, d)
    inv_perm = tuple(perm.index(i) for i in range(4))

    # Transpose allowed_mask to (a, b, c, d) ordering
    mask_p = np.transpose(allowed_mask, perm).copy()
    # Fix diagonal (u, u, u, u) = 1
    free_mask = mask_p.copy()
    for u in range(n):
        assert mask_p[u, u, u, u], "Diagonal must be allowed"
        free_mask[u, u, u, u] = False

    free_idx = np.argwhere(free_mask)
    n_free = len(free_idx)
    fi0, fi1, fi2, fi3 = free_idx[:, 0], free_idx[:, 1], free_idx[:, 2], free_idx[:, 3]

    rng = np.random.default_rng(seed)
    if complex_mode:
        X_tr = (rng.normal(size=(n_samples, n)) + 1j * rng.normal(size=(n_samples, n))) / math.sqrt(2 * n)
        Y_tr = (rng.normal(size=(n_samples, n)) + 1j * rng.normal(size=(n_samples, n))) / math.sqrt(2 * n)
        X_va = (rng.normal(size=(n_val, n)) + 1j * rng.normal(size=(n_val, n))) / math.sqrt(2 * n)
        Y_va = (rng.normal(size=(n_val, n)) + 1j * rng.normal(size=(n_val, n))) / math.sqrt(2 * n)
    else:
        X_tr = rng.normal(size=(n_samples, n)) / math.sqrt(n)
        Y_tr = rng.normal(size=(n_samples, n)) / math.sqrt(n)
        X_va = rng.normal(size=(n_val, n)) / math.sqrt(n)
        Y_va = rng.normal(size=(n_val, n)) / math.sqrt(n)

    # Precompute XY outer products: (n_samples, n, n)
    XY_tr = np.einsum('tc,td->tcd', X_tr, Y_tr)
    XY_va = np.einsum('tc,td->tcd', X_va, Y_va)

    def unpack(theta):
        if complex_mode:
            T = np.zeros((n, n, n, n), dtype=np.complex128)
            for u in range(n):
                T[u, u, u, u] = 1.0
            T[fi0, fi1, fi2, fi3] = theta[:n_free] + 1j * theta[n_free:]
        else:
            T = np.zeros((n, n, n, n), dtype=np.float64)
            for u in range(n):
                T[u, u, u, u] = 1.0
            T[fi0, fi1, fi2, fi3] = theta
        return T

    def loss_and_grad(theta):
        T = unpack(theta)
        # M[t, i, j] = sum_{k, l} T[i, j, k, l] * XY_tr[t, k, l]
        M = np.einsum('ijkl,tkl->tij', T, XY_tr)
        U, S, Vh = np.linalg.svd(M, full_matrices=False)
        # Tail singular values j >= target_rank
        S_tail = S[:, target_rank:]
        loss = float(np.sum(S_tail ** 2)) / n_samples
        # Analytic gradient w.r.t. M: d/dM (||M_tail||_F^2) = 2 * U_tail diag(S_tail) Vh_tail
        U_t = U[:, :, target_rank:]
        Vh_t = Vh[:, target_rank:, :]
        # G_M[t, i, j] = (2 / n_samples) * sum_r U_t[t, i, r] * S_tail[t, r] * Vh_t[t, r, j]
        G_M = (2.0 / n_samples) * np.einsum('tir,tr,trj->tij', U_t, S_tail, Vh_t)
        if complex_mode:
            # Wirtinger gradient for real loss: dL/d(Re T) = Re(sum_t G_M[t,i,j] conj(XY_tr[t,k,l]))?
            # Wait: L = sum |<M, ...>|^2; dL = 2 Re tr( (U_t S_t Vh_t)^H dM )
            # Since dM = sum dT * XY_tr, dL = 2 Re sum dT_{ijkl} * conj(G_M_{tij}^*) * XY_tr_{tkl}
            # Careful: for M = U S V^H, d(S_r^2) = 2 S_r Re(u_r^H dM v_r) = 2 Re tr((v_r S_r u_r^H) dM)
            # = 2 Re sum_{i,j} conj((U_t S_t Vh_t)_{i,j}) dM_{i,j}!
            # Check: (u_r^H dM v_r) = sum_{i,j} conj(u_{i,r}) dM_{i,j} v_{j,r} = sum_{i,j} conj(u_{i,r} conj(v_{j,r})) dM_{i,j}
            # = sum_{i,j} conj((U S V^H)_{i,j}) dM_{i,j}. YES!
            # So dL/d(Re T_{ijkl}) = Re(sum_t conj(G_M[t,i,j]) * XY_tr[t,k,l])
            # and dL/d(Im T_{ijkl}) = Re(sum_t conj(G_M[t,i,j]) * 1j * XY_tr[t,k,l]) = -Im(...)
            G_T = np.einsum('tij,tkl->ijkl', np.conj(G_M), XY_tr)
            g_free = G_T[fi0, fi1, fi2, fi3]
            grad = np.concatenate([np.real(g_free), -np.imag(g_free)])
        else:
            G_T = np.einsum('tij,tkl->ijkl', G_M, XY_tr)
            grad = G_T[fi0, fi1, fi2, fi3]
        return loss, grad

    # Quick gradient sanity check on first call
    n_vars = 2 * n_free if complex_mode else n_free
    if n_vars > 0:
        t0 = rng.normal(scale=0.2, size=n_vars)
        l0, g0 = loss_and_grad(t0)
        eps = 1e-6
        idx_chk = min(3, n_vars - 1)
        tp = t0.copy(); tp[idx_chk] += eps
        tm = t0.copy(); tm[idx_chk] -= eps
        fd = (loss_and_grad(tp)[0] - loss_and_grad(tm)[0]) / (2 * eps)
        assert abs(fd - g0[idx_chk]) < 1e-5 * (1.0 + abs(fd)), f"Grad mismatch: fd={fd}, an={g0[idx_chk]}"

    bounds = [(-box_bound, box_bound)] * n_vars
    best_loss = float('inf')
    best_theta = None
    for r_idx in range(n_restarts):
        x0 = rng.normal(scale=0.35, size=n_vars)
        res = minimize(
            loss_and_grad, x0, method='L-BFGS-B', jac=True, bounds=bounds,
            options={'maxiter': 500, 'ftol': 1e-15, 'gtol': 1e-11}
        )
        if res.fun < best_loss:
            best_loss = float(res.fun)
            best_theta = res.x.copy()

    # Evaluate on fresh unseen validation set (and compute exact max rank + singular value ratio!)
    T_best = unpack(best_theta)
    M_va = np.einsum('ijkl,tkl->tij', T_best, XY_va)
    S_va = np.linalg.svd(M_va, compute_uv=False)
    val_tail_sq = float(np.sum(S_va[:, target_rank:] ** 2)) / n_val
    max_s_drop = float(np.max(S_va[:, target_rank])) if target_rank < n else 0.0
    min_s_keep = float(np.min(S_va[:, target_rank - 1])) if target_rank > 0 else 0.0
    max_abs_T = float(np.max(np.abs(T_best)))

    return {
        "pair": list(pair),
        "target_rank": target_rank,
        "complex": complex_mode,
        "n_free": int(n_free),
        "train_tail_loss": best_loss,
        "val_tail_loss": val_tail_sq,
        "val_max_sigma_next": max_s_drop,
        "val_min_sigma_r": min_s_keep,
        "max_abs_T": max_abs_T,
        "T_best": T_best,
        "inv_perm": inv_perm,
    }


# ---------------------------------------------------------------------------
# 5. Part C: Exact SAT over F2 for Matching Sums on Class #1 vs Clique K4!
# ---------------------------------------------------------------------------

def sat_matching_sum_f2(adj, allowed_mask, K1, K2, K3=0):
    """Exact SAT test over F2 for whether ANY 4-tensor T supported on allowed_mask
    with T[u,u,u,u] = 1 can be written as:
      T(i0,i1,i2,i3) = sum_{a=1}^{K1} P_a(i0,i1) Q_a(i2,i3)
                     + sum_{b=1}^{K2} A_b(i0,i3) B_b(i1,i2)
                     + sum_{c=1}^{K3} C_c(i0,i2) D_c(i1,i3)  (mod 2)
    with ARBITRARY n x n matrices P_a, Q_a, A_b, B_b, C_c, D_c over F2!
    (This tests K1 + K2 + K3 bipartition-rank-1 terms with NO rank restriction on P, Q!)
    """
    n = adj.shape[0]
    solver = Glucose4()
    nxt = 1

    def new_var():
        nonlocal nxt
        v = nxt
        nxt += 1
        return v

    # Matrix variables: K1 pairs (P, Q), K2 pairs (A, B), K3 pairs (C, D)
    P = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(K1)]
    Q = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(K1)]
    A = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(K2)]
    B = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(K2)]
    C = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(K3)]
    D = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(K3)]

    def add_and(x, y):
        z = new_var()
        solver.add_clause([-z, x])
        solver.add_clause([-z, y])
        solver.add_clause([z, -x, -y])
        return z

    def add_xor_eq(vars_list, rhs):
        """Encode XOR(vars_list) == rhs (0 or 1) using Tseitin chaining for len > 4."""
        if len(vars_list) == 0:
            if rhs == 1:
                solver.add_clause([])
            return
        cur = list(vars_list)
        while len(cur) > 3:
            a_v, b_v = cur[0], cur[1]
            z = new_var()
            # z <-> a_v XOR b_v
            solver.add_clause([-z, a_v, b_v])
            solver.add_clause([-z, -a_v, -b_v])
            solver.add_clause([z, -a_v, b_v])
            solver.add_clause([z, a_v, -b_v])
            cur = [z] + cur[2:]
        # Brute force clauses for len <= 3
        k = len(cur)
        for bits in product([0, 1], repeat=k):
            if (sum(bits) % 2) != rhs:
                clause = [(-cur[i] if bits[i] == 1 else cur[i]) for i in range(k)]
                solver.add_clause(clause)

    n_constraints = 0
    for i0 in range(n):
        for i1 in range(n):
            for i2 in range(n):
                for i3 in range(n):
                    is_diag = (i0 == i1 == i2 == i3)
                    is_zero = (not allowed_mask[i0, i1, i2, i3])
                    if not (is_diag or is_zero):
                        continue
                    n_constraints += 1
                    terms = []
                    for a_idx in range(K1):
                        terms.append(add_and(P[a_idx][i0][i1], Q[a_idx][i2][i3]))
                    for b_idx in range(K2):
                        terms.append(add_and(A[b_idx][i0][i3], B[b_idx][i1][i2]))
                    for c_idx in range(K3):
                        terms.append(add_and(C[c_idx][i0][i2], D[c_idx][i1][i3]))
                    add_xor_eq(terms, 1 if is_diag else 0)

    t0 = time.time()
    sat = solver.solve()
    dt = time.time() - t0
    out = {
        "K1_01_23": K1,
        "K2_03_12": K2,
        "K3_02_13": K3,
        "n_constraints": n_constraints,
        "sat": bool(sat),
        "elapsed_s": round(dt, 4),
    }
    if sat:
        model = set(solver.get_model())
        def extract(M_vars):
            return [[[1 if M_vars[k][i][j] in model else 0 for j in range(n)] for i in range(n)] for k in range(len(M_vars))]
        Pm, Qm = extract(P), extract(Q)
        Am, Bm = extract(A), extract(B)
        Cm, Dm = extract(C), extract(D)
        # Independently verify the F2 tensor AND compute exact F2 matrix ranks!
        def rank_f2(M):
            mat = np.array(M, dtype=int) % 2
            r = 0
            for col in range(n):
                piv = None
                for rr in range(r, n):
                    if mat[rr, col] == 1:
                        piv = rr
                        break
                if piv is None:
                    continue
                mat[[r, piv]] = mat[[piv, r]]
                for rr in range(n):
                    if rr != r and mat[rr, col] == 1:
                        mat[rr] ^= mat[r]
                r += 1
            return r
        T_chk = np.zeros((n, n, n, n), dtype=int)
        for k in range(K1):
            T_chk ^= np.einsum('ij,kl->ijkl', np.array(Pm[k]), np.array(Qm[k]))
        for k in range(K2):
            T_chk ^= np.einsum('il,jk->ijkl', np.array(Am[k]), np.array(Bm[k]))
        for k in range(K3):
            T_chk ^= np.einsum('ik,jl->ijkl', np.array(Cm[k]), np.array(Dm[k]))
        T_chk %= 2
        for u in range(n):
            assert T_chk[u, u, u, u] == 1
        assert np.all(T_chk[~allowed_mask] == 0)
        ranks_01 = [(rank_f2(Pm[k]), rank_f2(Qm[k])) for k in range(K1)]
        ranks_03 = [(rank_f2(Am[k]), rank_f2(Bm[k])) for k in range(K2)]
        ranks_02 = [(rank_f2(Cm[k]), rank_f2(Dm[k])) for k in range(K3)]
        out["verified_exact_F2"] = True
        out["ranks_01_23"] = ranks_01
        out["ranks_03_12"] = ranks_03
        out["ranks_02_13"] = ranks_02
        # Compute rectangle spectral price bound for (K1, K2) when K3 == 0:
        if K3 == 0:
            # min_{a in [0,1]} sum (r*s)^a + sum (p*q)^{1-a}
            grid_a = np.linspace(0.0, 1.0, 2001)
            vals = np.zeros_like(grid_a)
            for r_v, s_v in ranks_01:
                vals += (r_v * s_v) ** grid_a
            for p_v, q_v in ranks_03:
                vals += (p_v * q_v) ** (1.0 - grid_a)
            best_i = int(np.argmin(vals))
            out["rect_price_UB"] = round(float(vals[best_i]), 6)
            out["rect_best_a"] = round(float(grid_a[best_i]), 4)
    solver.delete()
    return out


def sat_pr_m01_plus_slice_f2(adj, allowed_mask, m01, slice_mode):
    """Exact SAT test over F2 for Stage 34 Class #1 Ref(Q) frontier (m01=2 + 1 slice term):
      T(i0,i1,i2,i3) = sum_{a=1}^{m01} P_a(i0,i1) Q_a(i2,i3) + f(i_s) * W(i_other3)  (mod 2).
    Tests whether m01=2 + 1 slice along mode slice_mode in {0,1,2,3} can fit C7 (total PR = 3 < 4)!
    """
    n = adj.shape[0]
    solver = Glucose4()
    nxt = 1

    def new_var():
        nonlocal nxt
        v = nxt
        nxt += 1
        return v

    P = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(m01)]
    Q = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(m01)]
    f_vec = [new_var() for _ in range(n)]
    W = [[[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(n)]]

    def add_and(x, y):
        z = new_var()
        solver.add_clause([-z, x])
        solver.add_clause([-z, y])
        solver.add_clause([z, -x, -y])
        return z

    def add_xor_eq(vars_list, rhs):
        cur = list(vars_list)
        while len(cur) > 3:
            a_v, b_v = cur[0], cur[1]
            z = new_var()
            solver.add_clause([-z, a_v, b_v])
            solver.add_clause([-z, -a_v, -b_v])
            solver.add_clause([z, -a_v, b_v])
            solver.add_clause([z, a_v, -b_v])
            cur = [z] + cur[2:]
        k = len(cur)
        for bits in product([0, 1], repeat=k):
            if (sum(bits) % 2) != rhs:
                solver.add_clause([(-cur[i] if bits[i] == 1 else cur[i]) for i in range(k)])

    for i0 in range(n):
        for i1 in range(n):
            for i2 in range(n):
                for i3 in range(n):
                    is_diag = (i0 == i1 == i2 == i3)
                    is_zero = (not allowed_mask[i0, i1, i2, i3])
                    if not (is_diag or is_zero):
                        continue
                    idx = (i0, i1, i2, i3)
                    rem = [idx[m] for m in range(4) if m != slice_mode]
                    terms = [add_and(P[a][i0][i1], Q[a][i2][i3]) for a in range(m01)]
                    terms.append(add_and(f_vec[idx[slice_mode]], W[0][rem[0]][rem[1]][rem[2]]))
                    add_xor_eq(terms, 1 if is_diag else 0)

    t0 = time.time()
    sat = solver.solve()
    dt = time.time() - t0
    solver.delete()
    return {"m01": m01, "slice_mode": slice_mode, "sat": bool(sat), "elapsed_s": round(dt, 4)}


# ---------------------------------------------------------------------------
# 6. Part D: Exact 4-Site Rectangle / Tetrahedron / Shifted-Crossing Audit
# ---------------------------------------------------------------------------

def rectangle_and_tetrahedron_price_analysis():
    """Exact OpenAI #379 4-site Euclidean spectral point metrics vs Strassen quantum Q:
    1. Proof that F_S lies outside Q = Q_{[4]} union Q_{ij} for square & tetrahedron.
    2. Exact wire-exponent table on square, a x (1-a) rectangle, and regular tetrahedron.
    3. Exact check of oaG curvature.tex shifted-crossing formula on 2-matching sums.
    """
    # Regular tetrahedron edge length 1 in R^3:
    # Mean width of segment [0,1] in R^3: E[|u_1|] = 1/2.
    # Mean width of regular tetrahedron of edge length 1:
    # By Steiner/Cauchy formula, E_{u in S^2}[max_{x,y in K} <u, x-y>]
    # = (1/(2*pi)) * sum_edges l_e * ext_dihedral_angle_e? Check numerically!
    # Wait: for unit cube [0,1]^3: width in dir u is |u_x|+|u_y|+|u_z|, E = 3*(1/2) = 3/2.
    # Exterior dihedral of cube is pi/2, 12 edges of length 1 -> (1/(2*pi))*12*(pi/2) = 3 = 2 * (3/2)!
    # So E[width] = (1/(4*pi)) * sum_edges l_e * ext_dihedral_angle_e!
    # Check regular tetrahedron: 6 edges of length 1, dihedral = arccos(1/3),
    # exterior dihedral = pi - arccos(1/3) = arccos(-1/3).
    # So E[width(tet)] = (6 / (4*pi)) * arccos(-1/3) = (3 / (2*pi)) * arccos(-1/3).
    w_seg_3d = 0.5
    w_tet_3d = (3.0 / (2.0 * math.pi)) * math.acos(-1.0 / 3.0)
    # Cross-check by Monte Carlo on S^2
    rng = np.random.default_rng(3790)
    U = rng.normal(size=(50000, 3))
    U /= np.linalg.norm(U, axis=1, keepdims=True)
    # Regular tetrahedron vertices of edge length 1:
    V_tet = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, math.sqrt(3)/2, 0.0],
        [0.5, math.sqrt(3)/6, math.sqrt(2/3)],
    ])
    # Verify all pairwise distances = 1
    for i in range(4):
        for j in range(i + 1, 4):
            assert abs(np.linalg.norm(V_tet[i] - V_tet[j]) - 1.0) < 1e-12
    proj = U @ V_tet.T
    mc_w_tet = float((proj.max(axis=1) - proj.min(axis=1)).mean())
    assert abs(mc_w_tet - w_tet_3d) < 0.005, f"MC {mc_w_tet} vs exact {w_tet_3d}"

    c_tet = w_seg_3d / w_tet_3d
    return {
        "square_edge_weight": 0.5,
        "square_diag_weight": 1.0 / math.sqrt(2.0),
        "square_violates_star_metric_Q": {
            "d02_plus_d13": round(2.0 / math.sqrt(2.0), 6),
            "d01_plus_d23": 1.0,
            "strict_gap": round(math.sqrt(2.0) - 1.0, 6),
        },
        "tetrahedron_exact_mean_width": round(w_tet_3d, 8),
        "tetrahedron_mc_mean_width": round(mc_w_tet, 6),
        "tetrahedron_edge_weight_c_tet": round(c_tet, 8),
        "tetrahedron_matching_pair_sum_2c": round(2.0 * c_tet, 8),
        "tetrahedron_violates_star_metric_Q": {
            "3_star_requires_all_2c_eq_1": "Impossible: 6 equal distances => c=1/2, but Euclidean tet gives c=0.548090 > 0.5!",
        },
    }


def main():
    t_start = time.time()
    c5 = make_cycle(5)
    c7 = make_cycle(7)
    c7c = make_complement(c7)
    h27 = make_h27()
    c1_pats = class1_masks()
    k4_pats = {63}

    print("=== [1] H27 Catalytic Wire-Network Witness & Crofton Surplus Identity ===", flush=True)
    h27_witness = verify_h27_f2_fitting_rank7(h27)
    print("H27 witness:", h27_witness, flush=True)
    crofton_chk = verify_crofton_multi_site_surplus_numerically()
    print("Crofton multi-site check:", crofton_chk, flush=True)
    euclid_geom = rectangle_and_tetrahedron_price_analysis()
    print("Euclidean 4-site geometry:", euclid_geom, flush=True)

    print("\n=== [2] Exact SAT over F2: Class #1 vs Clique K4 Matching Sums ===", flush=True)
    sat_results = {}
    for gname, adj in [("C5", c5), ("C7_comp", c7c), ("C7", c7)]:
        m_c1 = build_allowed_4tensor_mask(adj, c1_pats)
        m_k4 = build_allowed_4tensor_mask(adj, k4_pats)
        sat_results[gname] = {}
        # Test small (K1, K2, K3) budgets where K1+K2+K3 <= minrk
        if gname in ("C5", "C7_comp"):
            budgets = [
                ("C1_K(1,1,0)", m_c1, 1, 1, 0),
                ("K4_K(1,1,0)", m_k4, 1, 1, 0),
                ("C1_K(2,0,0)", m_c1, 2, 0, 0),
                ("C1_K(0,2,0)", m_c1, 0, 2, 0),
                ("C1_K(1,1,1)", m_c1, 1, 1, 1),
                ("C1_K(2,1,0)", m_c1, 2, 1, 0),
                ("K4_K(2,1,0)", m_k4, 2, 1, 0),
            ]
        else:  # C7: alpha=3, minrk=4
            budgets = [
                ("C1_K(1,1,0)", m_c1, 1, 1, 0),
                ("C1_K(2,1,0)", m_c1, 2, 1, 0),
                ("K4_K(2,1,0)", m_k4, 2, 1, 0),
                ("C1_K(1,2,0)", m_c1, 1, 2, 0),
                ("C1_K(1,1,1)", m_c1, 1, 1, 1),
                ("K4_K(1,1,1)", m_k4, 1, 1, 1),
                ("C1_K(3,0,0)", m_c1, 3, 0, 0),
                ("C1_K(0,3,0)", m_c1, 0, 3, 0),
                ("C1_K(2,2,0)", m_c1, 2, 2, 0),
                ("K4_K(2,2,0)", m_k4, 2, 2, 0),
            ]
        for label, msk, k1, k2, k3 in budgets:
            res = sat_matching_sum_f2(adj, msk, k1, k2, k3)
            sat_results[gname][label] = res
            print(f"  {gname:7s} {label:12s}: SAT={str(res['sat']):5s} ({res['elapsed_s']}s)"
                  + (f" ranks01={res['ranks_01_23']} ranks03={res['ranks_03_12']} ranks02={res['ranks_02_13']}"
                     + (f" rectUB={res.get('rect_price_UB')}" if 'rect_price_UB' in res else "")
                     if res['sat'] else ""), flush=True)
        if gname == "C7":
            for sm in (0, 2):
                res_s = sat_pr_m01_plus_slice_f2(adj, m_c1, 2, sm)
                lbl = f"C1_m01=2_s{sm}"
                sat_results[gname][lbl] = res_s
                print(f"  {gname:7s} {lbl:12s}: SAT={str(res_s['sat']):5s} ({res_s['elapsed_s']}s)", flush=True)

    print("\n=== [3] Overdetermined Continuous SVD-Tail Search for CR_{a,b}(T) < minrk(G) on Class #1 ===", flush=True)
    cr_results = {}
    for gname, adj, minrk_g, alpha_g in [
        ("C5", c5, 3, 2),
        ("C7_comp", c7c, 3, 2),
        ("C7", c7, 4, 3),
    ]:
        m_c1 = build_allowed_4tensor_mask(adj, c1_pats)
        n_free_est = int(m_c1.sum()) - adj.shape[0]
        # Ensure strong overdetermination: n_samples * (n - r)^2 >= 3 * n_vars!
        n_samp_real = max(120, int(math.ceil(3.5 * n_free_est / max(1, (adj.shape[0] - (minrk_g - 1)) ** 2))))
        n_samp_cpx = max(160, int(math.ceil(3.5 * 2 * n_free_est / max(1, (adj.shape[0] - (minrk_g - 1)) ** 2))))
        cr_results[gname] = {}
        tests = [
            ("NEG_CR01_r_minus_1", (0, 1), minrk_g - 1, False, n_samp_real),
            ("POS_CR01_r_exact",   (0, 1), minrk_g,     False, n_samp_real),
            ("TEST_CR02_real",     (0, 2), minrk_g - 1, False, n_samp_real),
            ("TEST_CR02_complex",  (0, 2), minrk_g - 1, True,  n_samp_cpx),
            ("TEST_CR23_real",     (2, 3), minrk_g - 1, False, n_samp_real),
            ("TEST_CR23_complex",  (2, 3), minrk_g - 1, True,  n_samp_cpx),
        ]
        for tname, pair, r_tgt, cpx, nsamp in tests:
            res = optimize_cr_pair(
                adj, m_c1, pair, r_tgt,
                n_samples=nsamp,
                n_val=80,
                n_restarts=4,
                seed=3710 + (abs(hash((gname, tname))) % 1000),
                box_bound=4.0,
                complex_mode=cpx,
            )
            res_clean = {k: v for k, v in res.items() if k not in ("T_best", "inv_perm")}
            res_clean["n_samples"] = nsamp
            cr_results[gname][tname] = res_clean
            print(
                f"  {gname:7s} {tname:20s} (r={r_tgt}, ns={nsamp:3d}, nf={res['n_free']:4d}): "
                f"tr_loss={res['train_tail_loss']:.3e} val_loss={res['val_tail_loss']:.3e} "
                f"max_sig_{r_tgt+1}={res['val_max_sigma_next']:.3e} min_sig_{r_tgt}={res['val_min_sigma_r']:.3e} "
                f"max|T|={res['max_abs_T']:.2f}",
                flush=True
            )

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_1a_openai379_class1.json"
    receipt = {
        "meta": {
            "script": "p2_1a_openai379_class1.py",
            "elapsed_s": round(time.time() - t_start, 2),
        },
        "h27_catalytic_witness": h27_witness,
        "crofton_multi_site_verification": crofton_chk,
        "euclidean_4site_geometry": euclid_geom,
        "sat_matching_sums_f2": sat_results,
        "cr_svd_tail_probes": cr_results,
    }
    with open(out_path, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nSaved receipt to {out_path} in {receipt['meta']['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
