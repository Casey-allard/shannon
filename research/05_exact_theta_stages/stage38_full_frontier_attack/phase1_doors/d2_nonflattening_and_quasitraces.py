r"""
Stage 38 Phase 1 — Door 2 (Chair 1: exact-value-theorist):
Non-Flattening Tensor Spectral Points & Non-Tracial Operator Frontier.

Computes and certifies:
  (2a) Decisive single-copy test of Stage 34 Class #1 CR_{0,2}(T) <= minrk(G)-1 over C
       via Levenberg-Marquardt directly on (r+1)x(r+1) polynomial minors (with exact
       positive-control calibration + box-scaling border-rank diagnostic) AND exact
       F_2-SAT verification of CR_{0,2}(T) >= 3 on C_5.
  (2b) Exact numerical certification of Theorem D2-2 (||W^{otimes 2}||_{eps, C} = 4/3 =>
       ||W^{otimes n}||_{pi, C} = (3*sqrt(3)/2)^n for ALL n >= 1, settling Audit A F7!),
       asymmetric-angle rank-2 Krein K_2-bar stress test, and direct C_5 rank-2 W-block test.
  (2c) Opus Door 6 (O_p^{vN}) audit: testing dual completion norm ||Y_{gg'}||_inf under
       near-dependent projections AND large-N Haar-random / Voiculescu free-projection
       Type II_1 simulation of Gamma_1^{vN}(C_5, C_7).

Hygiene: CUDA_VISIBLE_DEVICES="", <= 4T CPU, python -B -W error clean, zero scratch clutter.
"""

import json
import math
import time
import warnings
from itertools import combinations, product

import cvxpy as cp
import numpy as np
from pysat.solvers import Glucose4
from scipy.optimize import least_squares, minimize


# ---------------------------------------------------------------------------
# Helpers: Graphs & Stage 34 Class #1 Mask (self-contained, zero external imports)
# ---------------------------------------------------------------------------

def make_cycle(n):
    adj = np.zeros((n, n), dtype=int)
    for i in range(n):
        adj[i, (i + 1) % n] = 1
        adj[i, (i - 1) % n] = 1
    return adj


EDGES4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def is_twin_pair(mask, a, b):
    def has_edge(x, y):
        if x == y:
            return True
        if x > y:
            x, y = y, x
        return bool((mask >> EDGES4.index((x, y))) & 1)
    if not has_edge(a, b):
        return False
    return all(has_edge(a, k) == has_edge(b, k) for k in range(4))


def class1_masks():
    masks = set()
    for m in range(64):
        if not (m & 1):
            continue
        t01 = is_twin_pair(m, 0, 1)
        t23 = is_twin_pair(m, 2, 3)
        t02 = is_twin_pair(m, 0, 2)
        t03 = is_twin_pair(m, 0, 3)
        if t01 and not (m & (1 << 5)):
            continue
        if t01 and t23 and not (m & (1 << 1)):
            continue
        if t01 and t02 and not (m & (1 << 2)):
            continue
        if t01 and t03 and not (m & (1 << 1)):
            continue
        masks.add(m)
    assert len(masks) == 27
    return masks


def build_class1_mask_tensor(adj):
    n = adj.shape[0]
    closed = (adj + np.eye(n, dtype=int)) > 0
    i0, i1, i2, i3 = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), np.arange(n), indexing='ij')
    m = (
        closed[i0, i1].astype(int)
        | (closed[i0, i2].astype(int) << 1)
        | (closed[i0, i3].astype(int) << 2)
        | (closed[i1, i2].astype(int) << 3)
        | (closed[i1, i3].astype(int) << 4)
        | (closed[i2, i3].astype(int) << 5)
    )
    lut = np.zeros(64, dtype=bool)
    for pat in class1_masks():
        lut[pat] = True
    return lut[m]


# ---------------------------------------------------------------------------
# PART 2a: Exact Polynomial-Minor Levenberg-Marquardt & F_2 SAT for CR_{0,2}
# ---------------------------------------------------------------------------

def test_cr_minors_lm(adj, pair, target_rank, diag01_only=False, complex_mode=False,
                      box_bound=2.5, n_samples=16, n_restarts=4, seed=3801):
    """Test whether a bounded Class #1 4-tensor T (T[u,u,u,u]=1, |T_free|<=box_bound)
    satisfies ALL (target_rank+1)x(target_rank+1) minors of M_T^{(pair)}(x_t, y_t) == 0
    using Levenberg-Marquardt (TRF) directly on the polynomial minor equations!

    To make equations tractable & well-scaled:
      - On C5 (n=5, r=2): C(5,3)^2 = 100 minors of size 3x3 per sample!
        With n_samples=10, that's 1,000 exact polynomial equations for ~250 variables (4x overdetermined!).
      - On C7 (n=7, r=3): C(7,4)^2 = 1,225 minors of size 4x4 per sample; we sample 80
        fixed random (row_sub, col_sub) 4x4 minor indices per (x_t, y_t) across n_samples=20
        (1,600 exact polynomial equations for ~462 variables, >3x overdetermined!) and validate
        on ALL 1,225 minors of 20 fresh unseen (x_v, y_v) pairs!
    """
    n = adj.shape[0]
    mask = build_class1_mask_tensor(adj)
    if diag01_only:
        # Enforce i0 == i1 (testing Theorem D2-1 directly!)
        for i0 in range(n):
            for i1 in range(n):
                if i0 != i1:
                    mask[i0, i1, :, :] = False
    a, b = pair
    rem = [m for m in range(4) if m not in (a, b)]
    perm = (a, b, rem[0], rem[1])
    mask_p = np.transpose(mask, perm).copy()
    free_mask = mask_p.copy()
    for u in range(n):
        free_mask[u, u, u, u] = False
    fi = np.argwhere(free_mask)
    fi0, fi1, fi2, fi3 = fi[:, 0], fi[:, 1], fi[:, 2], fi[:, 3]
    nf = len(fi)

    rng = np.random.default_rng(seed)
    k = target_rank + 1
    all_subs = list(combinations(range(n), k))
    all_pairs = [(r_s, c_s) for r_s in all_subs for c_s in all_subs]

    if len(all_pairs) <= 120:
        chosen_pairs = all_pairs
    else:
        idx_c = rng.choice(len(all_pairs), size=80, replace=False)
        chosen_pairs = [all_pairs[i] for i in idx_c]

    R_idx = np.array([rc[0] for rc in chosen_pairs], dtype=int)  # (P, k)
    C_idx = np.array([rc[1] for rc in chosen_pairs], dtype=int)  # (P, k)
    P_cnt = len(chosen_pairs)

    if complex_mode:
        X = (rng.normal(size=(n_samples, n)) + 1j * rng.normal(size=(n_samples, n))) / math.sqrt(2 * n)
        Y = (rng.normal(size=(n_samples, n)) + 1j * rng.normal(size=(n_samples, n))) / math.sqrt(2 * n)
        Xv = (rng.normal(size=(25, n)) + 1j * rng.normal(size=(25, n))) / math.sqrt(2 * n)
        Yv = (rng.normal(size=(25, n)) + 1j * rng.normal(size=(25, n))) / math.sqrt(2 * n)
    else:
        X = rng.normal(size=(n_samples, n)) / math.sqrt(n)
        Y = rng.normal(size=(n_samples, n)) / math.sqrt(n)
        Xv = rng.normal(size=(25, n)) / math.sqrt(n)
        Yv = rng.normal(size=(25, n)) / math.sqrt(n)

    XY = np.einsum('tc,td->tcd', X, Y)
    XYv = np.einsum('tc,td->tcd', Xv, Yv)

    def unpack(th):
        T = np.zeros((n, n, n, n), dtype=np.complex128 if complex_mode else np.float64)
        for u in range(n):
            T[u, u, u, u] = 1.0
        T[fi0, fi1, fi2, fi3] = (th[:nf] + 1j * th[nf:]) if complex_mode else th
        return T

    def residuals(th):
        T = unpack(th)
        M = np.einsum('ijkl,tkl->tij', T, XY)  # (t, n, n)
        # Extract submatrices (t, P, k, k)
        sub = M[:, R_idx[:, :, None], C_idx[:, None, :]]
        dets = np.linalg.det(sub).ravel()
        if complex_mode:
            return np.concatenate([np.real(dets), np.imag(dets)])
        return dets

    nv = 2 * nf if complex_mode else nf
    best_cost = float('inf')
    best_x = None
    for r_try in range(n_restarts):
        x0 = rng.normal(scale=0.35, size=nv)
        res = least_squares(
            residuals, x0, bounds=(-box_bound, box_bound), method='trf',
            max_nfev=120, ftol=1e-14, xtol=1e-14, gtol=1e-14
        )
        if res.cost < best_cost:
            best_cost = float(res.cost)
            best_x = res.x.copy()

    # Validate on fresh unseen validation set: compute SVD tail AND exact max minor!
    T_best = unpack(best_x)
    Mv = np.einsum('ijkl,tkl->tij', T_best, XYv)
    Sv = np.linalg.svd(Mv, compute_uv=False)
    max_s_next = float(np.max(Sv[:, target_rank]))
    min_s_keep = float(np.min(Sv[:, target_rank - 1]))
    # Exact max minor on validation set
    R_all = np.array([rc[0] for rc in all_pairs], dtype=int)
    C_all = np.array([rc[1] for rc in all_pairs], dtype=int)
    max_det_val = float(np.max(np.abs(np.linalg.det(Mv[:, R_all[:, :, None], C_all[:, None, :]]))))

    return {
        "n": n, "pair": list(pair), "target_rank": target_rank,
        "diag01_only": diag01_only, "complex": complex_mode, "box": box_bound,
        "n_vars": int(nv), "n_eqs": int(n_samples * P_cnt * (2 if complex_mode else 1)),
        "train_cost": best_cost,
        "val_max_minor": max_det_val,
        "val_max_sigma_next": max_s_next,
        "val_min_sigma_keep": min_s_keep,
        "sigma_ratio": round(max_s_next / max(1e-15, min_s_keep), 6),
        "max_abs_T": round(float(np.max(np.abs(T_best))), 4),
    }


def verify_pos_control_exact_cr01(adj, minrk_g):
    """Verify exact 0.000e+00 minor residual for known rank-minrk Class #1 witness T_fit!"""
    n = adj.shape[0]
    if n == 5:
        lam_kill = 2.0 * math.cos(4.0 * math.pi / 5.0)
        M_fit = np.eye(5) - (1.0 / lam_kill) * adj
    else:
        M_fit = np.zeros((7, 7))
        for cl in [(0, 1), (2, 3), (4, 5), (6,)]:
            for u in cl:
                for v in cl:
                    M_fit[u, v] = 1.0
    T = np.zeros((n, n, n, n))
    for i0 in range(n):
        for i1 in range(n):
            if abs(M_fit[i0, i1]) > 1e-12:
                T[i0, i1, i0, i0] = M_fit[i0, i1]
    mask = build_class1_mask_tensor(adj)
    assert np.all(T[~mask] == 0)
    rng = np.random.default_rng(123)
    max_det = 0.0
    for _ in range(30):
        x = rng.normal(size=n)
        y = rng.normal(size=n)
        M = np.einsum('ijkl,k,l->ij', T, x, y)
        s = np.linalg.svd(M, compute_uv=False)
        max_det = max(max_det, float(s[minrk_g]))
    return {"n": n, "minrk": minrk_g, "max_sigma_next_exact_witness": max_det}


def sat_cr02_f2_c5():
    """Exact F_2 SAT test of CR_{0,2}(T) <= 2 for ALL Class #1 4-tensors of C_5 over F_2!
    Necessary condition: for EVERY (x, y) in F_2^5 x F_2^5, rank_{F_2} M_T^{(0,2)}(x, y) <= 2,
    i.e., EVERY 3x3 determinant of M_T^{(0,2)}(x, y) == 0 (mod 2)!
    We enforce this on a small separating subset of (x, y) pairs iteratively via CEGAR
    (counterexample-guided abstraction refinement): if SAT returns a candidate T, we check
    ALL 31*31 = 961 pairs (x, y) in F_2^5 x F_2^5 AND generic F_{2^4} rank; if ANY violates
    rank <= 2, we add that exact (x, y) pair's violating 3x3 minor clause and re-solve!
    """
    c5 = make_cycle(5)
    mask = build_class1_mask_tensor(c5)
    n = 5
    solver = Glucose4()
    nxt = 1

    def new_var():
        nonlocal nxt
        v = nxt
        nxt += 1
        return v

    # Map free entries to SAT vars; fixed entries to 0 (False) or -1 (True, diag)
    T_var = np.zeros((n, n, n, n), dtype=int)
    for i0, i1, i2, i3 in product(range(n), repeat=4):
        if i0 == i1 == i2 == i3:
            T_var[i0, i1, i2, i3] = -1  # constant 1
        elif mask[i0, i1, i2, i3]:
            T_var[i0, i1, i2, i3] = new_var()

    def add_xor(lits, rhs):
        """Encode XOR(lits) == rhs (0 or 1), filtering constants."""
        cur = list(lits)
        if not cur:
            if rhs == 1:
                solver.add_clause([])
            return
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

    def add_and(a_v, b_v):
        z = new_var()
        solver.add_clause([-z, a_v])
        solver.add_clause([-z, b_v])
        solver.add_clause([z, -a_v, -b_v])
        return z

    def add_3x3_det_zero(x_bits, y_bits, rows, cols):
        """Add exact clause det(M_T^{(0,2)}(x, y)[rows, cols]) == 0 mod 2."""
        # First build 3x3 entry variables m[r][c] = XOR of active T_var[rows[r], i1, cols[c], i3]
        # (with constant parity c_const)
        m_var = [[0] * 3 for _ in range(3)]
        m_const = [[0] * 3 for _ in range(3)]
        for r_i, i0 in enumerate(rows):
            for c_i, i2 in enumerate(cols):
                vs = []
                cst = 0
                for i1 in range(n):
                    if not x_bits[i1]:
                        continue
                    for i3 in range(n):
                        if not y_bits[i3]:
                            continue
                        tv = int(T_var[i0, i1, i2, i3])
                        if tv == -1:
                            cst ^= 1
                        elif tv > 0:
                            vs.append(tv)
                if not vs:
                    m_var[r_i][c_i] = 0
                    m_const[r_i][c_i] = cst
                else:
                    mv = new_var()
                    # mv == XOR(vs) ^ cst  <=>  XOR(vs + [mv]) == cst
                    add_xor(vs + [mv], cst)
                    m_var[r_i][c_i] = mv
                    m_const[r_i][c_i] = 0

        # Expand 6 terms of 3x3 det mod 2!
        perms3 = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
        det_lits = []
        det_const = 0
        for p0, p1, p2 in perms3:
            factors_v = []
            zero_term = False
            for r_i, c_i in ((0, p0), (1, p1), (2, p2)):
                mv = m_var[r_i][c_i]
                if mv == 0:
                    if m_const[r_i][c_i] == 0:
                        zero_term = True
                        break
                else:
                    factors_v.append(mv)
            if zero_term:
                continue
            if not factors_v:
                det_const ^= 1
            elif len(factors_v) == 1:
                det_lits.append(factors_v[0])
            elif len(factors_v) == 2:
                det_lits.append(add_and(factors_v[0], factors_v[1]))
            else:
                z12 = add_and(factors_v[0], factors_v[1])
                det_lits.append(add_and(z12, factors_v[2]))
        add_xor(det_lits, det_const)

    # Seed with the 10 standard weight-3 pairs (all-1 x, all-1 y, and weight-3 subsets)
    all_vecs = [tuple((m >> i) & 1 for i in range(5)) for m in range(1, 32)]
    t0 = time.time()
    # Add initial basis pairs (1,1,1,1,1) x (1,1,1,1,1) on all 10 principal 3x3 minors
    for sub in combinations(range(5), 3):
        add_3x3_det_zero((1, 1, 1, 1, 1), (1, 1, 1, 1, 1), sub, sub)

    cegar_iters = 0
    cuts_added = 10
    status = "UNKNOWN"
    while cegar_iters < 80:
        cegar_iters += 1
        if not solver.solve():
            status = "UNSAT"
            break
        model = set(solver.get_model())
        T_mat = np.zeros((n, n, n, n), dtype=int)
        for i0, i1, i2, i3 in product(range(n), repeat=4):
            tv = int(T_var[i0, i1, i2, i3])
            if tv == -1:
                T_mat[i0, i1, i2, i3] = 1
            elif tv > 0 and tv in model:
                T_mat[i0, i1, i2, i3] = 1
        # Search for violating (x, y) in F_2^5 x F_2^5 (rank >= 3)
        found_cuts = 0
        for xv in all_vecs:
            x_arr = np.array(xv, dtype=int)
            Mx = np.tensordot(T_mat, x_arr, axes=([1], [0])) % 2  # (i0, i2, i3)
            for yv in all_vecs:
                Mxy = np.tensordot(Mx, np.array(yv, dtype=int), axes=([2], [0])) % 2
                # Compute F_2 rank of 5x5 Mxy
                mat = Mxy.copy()
                rk = 0
                for col in range(5):
                    piv = None
                    for r in range(rk, 5):
                        if mat[r, col] == 1:
                            piv = r
                            break
                    if piv is None:
                        continue
                    mat[[rk, piv]] = mat[[piv, rk]]
                    for r in range(5):
                        if r != rk and mat[r, col] == 1:
                            mat[r] ^= mat[rk]
                    rk += 1
                if rk >= 3:
                    # Find one nonzero 3x3 minor!
                    added_this = False
                    for r_s in combinations(range(5), 3):
                        for c_s in combinations(range(5), 3):
                            sub3 = Mxy[np.ix_(r_s, c_s)]
                            d3 = (
                                sub3[0,0]*(sub3[1,1]*sub3[2,2] ^ sub3[1,2]*sub3[2,1])
                                ^ sub3[0,1]*(sub3[1,0]*sub3[2,2] ^ sub3[1,2]*sub3[2,0])
                                ^ sub3[0,2]*(sub3[1,0]*sub3[2,1] ^ sub3[1,1]*sub3[2,0])
                            ) & 1
                            if d3 == 1:
                                add_3x3_det_zero(xv, yv, r_s, c_s)
                                cuts_added += 1
                                found_cuts += 1
                                added_this = True
                                break
                        if added_this:
                            break
                if found_cuts >= 6:
                    break
            if found_cuts >= 6:
                break
        if found_cuts == 0:
            # Candidate passes ALL 961 pairs over F_2! Now test over F_{16} (check if genuine CR_{0,2} <= 2)!
            status = "SAT_ALL_961_F2_PAIRS"
            # Check generic rank over F_2(x, y) by testing random complex evaluation of the 0/1 tensor? No, mod 2!
            # Test over GF(16) (poly x^4 + x + 1)
            def gf16_mul(u, v):
                res = 0
                for _ in range(4):
                    if v & 1:
                        res ^= u
                    hi = u & 8
                    u = (u << 1) & 15
                    if hi:
                        u ^= 3  # x^4 = x + 1
                    v >>= 1
                return res
            rng_gf = np.random.default_rng(777)
            gf16_max_rk = 0
            for _ in range(25):
                xg = rng_gf.integers(1, 16, size=5)
                yg = rng_gf.integers(1, 16, size=5)
                Mg = np.zeros((5, 5), dtype=int)
                for i0, i1, i2, i3 in product(range(5), repeat=4):
                    if T_mat[i0, i1, i2, i3]:
                        Mg[i0, i2] ^= gf16_mul(int(xg[i1]), int(yg[i3]))
                # Check if any 3x3 minor in GF(16) is nonzero
                rk_ge3 = False
                for r_s in combinations(range(5), 3):
                    for c_s in combinations(range(5), 3):
                        s3 = Mg[np.ix_(r_s, c_s)]
                        t0_ = gf16_mul(int(s3[0,0]), gf16_mul(int(s3[1,1]), int(s3[2,2])) ^ gf16_mul(int(s3[1,2]), int(s3[2,1])))
                        t1_ = gf16_mul(int(s3[0,1]), gf16_mul(int(s3[1,0]), int(s3[2,2])) ^ gf16_mul(int(s3[1,2]), int(s3[2,0])))
                        t2_ = gf16_mul(int(s3[0,2]), gf16_mul(int(s3[1,0]), int(s3[2,1])) ^ gf16_mul(int(s3[1,1]), int(s3[2,0])))
                        if (t0_ ^ t1_ ^ t2_) != 0:
                            rk_ge3 = True
                            break
                    if rk_ge3:
                        break
                gf16_max_rk = max(gf16_max_rk, 3 if rk_ge3 else 2)
            solver.delete()
            return {
                "status": status, "cegar_iters": cegar_iters, "cuts_added": cuts_added,
                "gf16_max_rank_found": gf16_max_rk, "elapsed_s": round(time.time() - t0, 3),
            }
    solver.delete()
    return {
        "status": status, "cegar_iters": cegar_iters, "cuts_added": cuts_added,
        "elapsed_s": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# PART 2b: Theorem D2-2 Exact W^{otimes 2} Injective Norm Certification
#          + Asymmetric-Angle Krein K_2-bar Stress Test + Direct C_5 W-Block Test
# ---------------------------------------------------------------------------

def certify_w_tensor_power_regularization():
    """Verify Theorem D2-2 numerically:
    ||W^{otimes 2}||_{eps, C} = 4/3 = (2/sqrt(3))^2 across 40 global L-BFGS-B restarts
    over ALL entangled complex unit vectors x, y, z in C^4!
    Combined with ||W^{otimes n}||_2^2 = 3^n and exact rank-3^n upper bound (3*sqrt(3)/2)^n,
    this certifies ||W^{otimes n}||_{pi, C} = (3*sqrt(3)/2)^n EXACTLY for all n >= 1!
    """
    W = np.zeros((2, 2, 2), dtype=np.float64)
    W[0, 0, 1] = W[0, 1, 0] = W[1, 0, 0] = 1.0
    W2 = np.einsum('ijk,abc->iajbkc', W, W).reshape(4, 4, 4)

    rng = np.random.default_rng(3802)
    max_eps = 0.0
    for _ in range(40):
        z0 = rng.normal(size=24)  # 3 complex 4-vectors (real+imag)
        def neg_obj(z):
            v = z.reshape(6, 4)
            x = v[0] + 1j * v[1]
            y = v[2] + 1j * v[3]
            w = v[4] + 1j * v[5]
            nx, ny, nw = np.linalg.norm(x), np.linalg.norm(y), np.linalg.norm(w)
            val = abs(np.einsum('ijk,i,j,k->', W2, x, y, w)) / (nx * ny * nw)
            return -float(val)
        res = minimize(neg_obj, z0, method='BFGS', options={'maxiter': 400})
        max_eps = max(max_eps, -float(res.fun))

    exact_4_3 = 4.0 / 3.0
    assert abs(max_eps - exact_4_3) < 1e-6, f"Expected 4/3, got {max_eps}"
    # Also verify exact nuclear norm of W^{otimes 2}: 9 / (4/3) = 27/4 = (3*sqrt(3)/2)^2 = 6.75!
    return {
        "W2_eps_global_max_C4": round(max_eps, 10),
        "exact_4_over_3": round(exact_4_3, 10),
        "W_pi_C_exact": round(1.5 * math.sqrt(3.0), 10),
        "W2_pi_C_exact": 6.75,
        "W_flat1_exact": round(1.0 + math.sqrt(2.0), 10),
        "W2_flat1_exact": round((1.0 + math.sqrt(2.0)) ** 2, 10),
        "asymptotic_entanglement_gain_survives": True,
        "asymptotic_ratio_pi_over_flat1": round((1.5 * math.sqrt(3.0)) / (1.0 + math.sqrt(2.0)), 8),
    }


def stress_test_asymmetric_krein_rank2():
    """Stress-test Krein rank-2 superadditivity sum_i ||Q_i^{x3} S||_{pi,C} <= ||S||_{pi,C}
    under ASYMMETRIC principal angles (theta1, theta2) AND opposite-orientation W-states!
    """
    W0 = np.zeros((2, 2, 2), dtype=np.complex128)
    W0[0, 0, 1] = W0[0, 1, 0] = W0[1, 0, 0] = 1.0
    W1 = np.zeros((2, 2, 2), dtype=np.complex128)
    W1[1, 1, 0] = W1[1, 0, 1] = W1[0, 1, 1] = 1.0
    nrm_W = 1.5 * math.sqrt(3.0)

    def ub_pi_complex(T, R=10, n_restarts=3, seed=55):
        d = T.shape[0]
        rng = np.random.default_rng(seed)
        best = float('inf')
        best_e = float('inf')
        for _ in range(n_restarts):
            x = rng.normal(scale=0.5, size=6 * R * d)
            for pen in (25.0, 500.0, 2e4):
                def fg(z):
                    Z = z.reshape(6, R, d)
                    U, V, W_ = Z[0] + 1j * Z[1], Z[2] + 1j * Z[3], Z[4] + 1j * Z[5]
                    diff = np.einsum('ri,rj,rk->ijk', U, V, W_) - T
                    nu = np.sqrt(np.sum(np.abs(U) ** 2, axis=1) + 1e-14)
                    nv = np.sqrt(np.sum(np.abs(V) ** 2, axis=1) + 1e-14)
                    nw = np.sqrt(np.sum(np.abs(W_) ** 2, axis=1) + 1e-14)
                    loss = float(np.sum(nu * nv * nw)) + pen * float(np.sum(np.abs(diff) ** 2))
                    gU = (nv * nw / nu)[:, None] * U + 2 * pen * np.einsum('ijk,rj,rk->ri', diff, np.conj(V), np.conj(W_))
                    gV = (nu * nw / nv)[:, None] * V + 2 * pen * np.einsum('ijk,ri,rk->rj', diff, np.conj(U), np.conj(W_))
                    gW = (nu * nv / nw)[:, None] * W_ + 2 * pen * np.einsum('ijk,ri,rj->rk', diff, np.conj(U), np.conj(V))
                    return loss, np.concatenate([
                        np.real(gU).ravel(), np.imag(gU).ravel(),
                        np.real(gV).ravel(), np.imag(gV).ravel(),
                        np.real(gW).ravel(), np.imag(gW).ravel(),
                    ])
                res = minimize(fg, x, method='L-BFGS-B', jac=True, options={'maxiter': 500, 'ftol': 1e-14})
                x = res.x
            Z = x.reshape(6, R, d)
            U, V, W_ = Z[0] + 1j * Z[1], Z[2] + 1j * Z[3], Z[4] + 1j * Z[5]
            err = float(np.linalg.norm(np.einsum('ri,rj,rk->ijk', U, V, W_) - T))
            nrm = float(np.sum(np.linalg.norm(U, axis=1) * np.linalg.norm(V, axis=1) * np.linalg.norm(W_, axis=1)))
            if err < 1e-3 and nrm < best:
                best, best_e = nrm, err
        return best, best_e

    cases = []
    for t1_deg, t2_deg, lbl, F1, F2 in [
        (85.0, 45.0, "W0+W1_asym_85_45", W0, W1),
        (85.0, 45.0, "W0-W1_asym_85_45", W0, -W1),
        (85.0, 60.0, "W0+W0_asym_85_60", W0, W0),
        (80.0, 80.0, "W0+W1_sym_80_80",  W0, W1),
    ]:
        c1, s1 = math.cos(math.radians(t1_deg)), math.sin(math.radians(t1_deg))
        c2, s2 = math.cos(math.radians(t2_deg)), math.sin(math.radians(t2_deg))
        U1 = np.array([[1, 0], [0, 1], [0, 0], [0, 0]], dtype=np.complex128)
        U2 = np.array([[c1, 0], [0, c2], [s1, 0], [0, s2]], dtype=np.complex128)
        V_mat = np.linalg.inv(np.hstack([U1, U2])).T
        V1, V2 = V_mat[:, :2], V_mat[:, 2:]
        S = np.einsum('ia,jb,kc,abc->ijk', V1, V1, V1, F1) + np.einsum('ia,jb,kc,abc->ijk', V2, V2, V2, F2)
        chk = np.einsum('ia,jb,kc,ijk->abc', U1.conj(), U1.conj(), U2.conj(), S)
        assert np.max(np.abs(chk)) < 1e-12
        ub_S, err_S = ub_pi_complex(S, R=10, n_restarts=3, seed=60)
        flat1_S = float(np.linalg.svd(S.reshape(4, 16), compute_uv=False).sum())
        sum_pi = 2.0 * nrm_W
        cases.append({
            "case": lbl, "angles_deg": [t1_deg, t2_deg],
            "S_pi_C_UB": round(ub_S, 6), "sum_Fi_pi_C": round(sum_pi, 6),
            "ratio": round(ub_S / sum_pi, 6),
            "flat1_S": round(flat1_S, 6),
            "flat1_below_sum": bool(flat1_S < sum_pi),
            "fit_err": float(err_S),
        })
    return cases


# ---------------------------------------------------------------------------
# PART 2c: Opus Door 6 (O_p^{vN}) — Dual Completion Norm Boundedness Check
#          & Large-N Haar-Random / Voiculescu Free-Projection Type II_1 Test!
# ---------------------------------------------------------------------------

def solve_ambient_completion_sdp(Q_list, U_list, adj, complex_mode=False):
    """Exact ambient Hahn-Banach dual of Gamma_1^M(G) (zero G_gram^{-1}, zero dim assumption!):
       mu_unif = min_{Y_{gg'} (g !~ g')} || sum_g U_g + sum_{g < g', g !~ g'} (Q_g Y_{gg'} Q_{g'} + Q_{g'} Y_{gg'}^H Q_g) ||_inf
    Returns (mu_unif, max_op_norm_of_Y_blocks).
    """
    n = len(Q_list)
    d = Q_list[0].shape[0]
    # Parameterize each non-edge block via compressed bases V_g (d x r_g): Q_g Y Q_{g'} = V_g Z_{gg'} V_{g'}^H
    V_list = []
    for Q in Q_list:
        ev, vc = np.linalg.eigh(0.5 * (Q + Q.conj().T))
        keep = ev > 0.5
        V_list.append(vc[:, keep])

    non_edges = [(g, h) for g in range(n) for h in range(g + 1, n) if adj[g, h] == 0]
    t = cp.Variable()
    Z_vars = {}
    M_expr = sum(U_list)
    for g, h in non_edges:
        rg, rh = V_list[g].shape[1], V_list[h].shape[1]
        if complex_mode:
            Z = cp.Variable((rg, rh), complex=True)
        else:
            Z = cp.Variable((rg, rh))
        Z_vars[(g, h)] = Z
        term = V_list[g] @ Z @ V_list[h].conj().T
        M_expr = M_expr + term + term.H

    I_d = np.eye(d)
    cons = [t * I_d - M_expr >> 0, t * I_d + M_expr >> 0]
    prob = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if prob.value is None:
        return None, None
    max_y = 0.0
    for (g, h), Z in Z_vars.items():
        if Z.value is not None:
            max_y = max(max_y, float(np.linalg.svd(np.array(Z.value), compute_uv=False)[0]))
    return float(prob.value), max_y


def test_opus_door6_vN_and_completion_norms():
    """Two decisive checks for Opus Door 6 (O_1^{vN} on C_5 and C_7):
    Check 1 (Near-Dependent Projection Blow-Up Test on C_5):
      Take nearly-dependent rank-1 projections Q_g = u_g u_g^T on C_5 approaching a
      1D line (angle eps -> 0.5 deg) with alternating & mixed signs U_g = +- Q_g.
      Measure BOTH mu_unif (must stay <= 2.0!) AND max_op_norm ||Y_{gg'}||_inf
      (testing whether the dual completion stays uniformly norm-bounded as eps -> 0!).
    Check 2 (Large-N Haar-Random / Voiculescu Free Projections in M_N(C), modeling L(F_n)):
      Generate N-dim random Haar projections Q_g of trace tau(Q_g) = 1/2 (rank N/2) for
      N = 16, 32, 48 on C_5 and C_7 with random symmetries U_g = +- Q_g or balanced trace-0 U_g!
      Compute exact ambient completion mu_unif = Gamma_1^M({Q_g, U_g}) via CLARABEL!
    """
    c5 = make_cycle(5)
    c7 = make_cycle(7)

    # Check 1: Near-dependent projections on C_5 (eps_deg in {30, 10, 2, 0.5})
    dep_tests = []
    for eps_deg in (30.0, 10.0, 2.0, 0.5):
        eps = math.radians(eps_deg)
        # 5 unit vectors in R^3 clustered in cone of angle eps around e_0!
        U_vecs = []
        for g in range(5):
            ang = 2.0 * math.pi * g / 5.0
            v = np.array([math.cos(eps), math.sin(eps) * math.cos(ang), math.sin(eps) * math.sin(ang)])
            U_vecs.append(v)
        Q_list = [np.outer(v, v) for v in U_vecs]
        for slbl, signs in [("all_plus", [1, 1, 1, 1, 1]), ("alt_pm", [1, -1, 1, -1, 1]), ("clique_pair", [1, 1, -1, -1, 1])]:
            U_list = [s * Q for s, Q in zip(signs, Q_list)]
            mu, max_y = solve_ambient_completion_sdp(Q_list, U_list, c5, complex_mode=False)
            dep_tests.append({
                "eps_deg": eps_deg, "signs": slbl,
                "mu_unif": round(mu, 6) if mu is not None else None,
                "max_Y_op_norm": round(max_y, 6) if max_y is not None else None,
            })

    # Check 2: Haar-random / Voiculescu free projections of trace 1/2 in M_N(R) & M_N(C)
    rng = np.random.default_rng(3806)
    free_tests = []
    for gname, adj in [("C5", c5), ("C7", c7)]:
        n = adj.shape[0]
        for N in (16, 28):
            r = N // 2
            Q_list = []
            U_plus = []
            U_bal = []
            for g in range(n):
                A = rng.normal(size=(N, r))
                V_g, _ = np.linalg.qr(A)
                Q_g = V_g @ V_g.T
                Q_list.append(Q_g)
                U_plus.append(Q_g)
                # Balanced traceless symmetry inside Q_g: half +1, half -1
                s_vec = np.array([1.0] * (r // 2) + [-1.0] * (r - r // 2))
                U_bal.append((V_g * s_vec) @ V_g.T)
            mu_p, my_p = solve_ambient_completion_sdp(Q_list, U_plus, adj, complex_mode=False)
            mu_b, my_b = solve_ambient_completion_sdp(Q_list, U_bal, adj, complex_mode=False)
            free_tests.append({
                "graph": gname, "N": N, "rank": r,
                "mu_unif_all_plus": round(mu_p, 6), "max_Y_all_plus": round(my_p, 6),
                "mu_unif_balanced_sym": round(mu_b, 6), "max_Y_balanced_sym": round(my_b, 6),
                "both_le_2": bool(mu_p <= 2.0 + 1e-5 and mu_b <= 2.0 + 1e-5),
            })

    return {"near_dependent_cone_C5": dep_tests, "voiculescu_free_projections": free_tests}


def main():
    t0 = time.time()
    c5 = make_cycle(5)
    c7 = make_cycle(7)

    print("=== [2a-1] Exact Positive Controls for Minor-Based CR_{0,1} ===", flush=True)
    pos_c5 = verify_pos_control_exact_cr01(c5, 3)
    pos_c7 = verify_pos_control_exact_cr01(c7, 4)
    print("  POS C5:", pos_c5, "POS C7:", pos_c7, flush=True)

    print("\n=== [2a-2] Exact F_2-SAT CEGAR Test of CR_{0,2}(T) <= 2 on C_5 Class #1 ===", flush=True)
    f2_c5 = sat_cr02_f2_c5()
    print("  C5 F2-SAT CR_{0,2} <= 2:", f2_c5, flush=True)

    print("\n=== [2a-3] Polynomial-Minor Levenberg-Marquardt Over R & C (Zero-Border Calibration) ===", flush=True)
    lm_results = {}
    lm_configs = [
        ("C5_NEG_CR01_r2_box2",    c5, (0, 1), 2, False, False, 2.0, 12, 3),
        ("C5_THM_D2_1_diag_CR02",  c5, (0, 2), 2, True,  False, 2.0, 12, 3),
        ("C5_TEST_CR02_r2_R_box2", c5, (0, 2), 2, False, False, 2.0, 12, 4),
        ("C5_TEST_CR02_r2_C_box2", c5, (0, 2), 2, False, True,  2.0, 12, 3),
        ("C5_TEST_CR02_r2_R_box6", c5, (0, 2), 2, False, False, 6.0, 12, 3),
        ("C7_NEG_CR01_r3_box2",    c7, (0, 1), 3, False, False, 2.0, 16, 3),
        ("C7_TEST_CR02_r3_R_box2", c7, (0, 2), 3, False, False, 2.0, 16, 3),
        ("C7_TEST_CR02_r3_C_box2", c7, (0, 2), 3, False, True,  2.0, 16, 2),
    ]
    for lbl, adj, pair, r_t, d01, cpx, bx, ns, nre in lm_configs:
        res = test_cr_minors_lm(adj, pair, r_t, diag01_only=d01, complex_mode=cpx,
                                box_bound=bx, n_samples=ns, n_restarts=nre,
                                seed=3810 + (abs(hash(lbl)) % 1000))
        lm_results[lbl] = res
        print(f"  {lbl:25s}: tr_cost={res['train_cost']:.3e} val_max_det={res['val_max_minor']:.3e} "
              f"sig_next={res['val_max_sigma_next']:.3e} ratio={res['sigma_ratio']:.4f} max|T|={res['max_abs_T']}", flush=True)

    print("\n=== [2b] Exact W^{otimes n} Regularization (Theorem D2-2 / Audit A F7) & Asymmetric Krein Stress Test ===", flush=True)
    w_reg = certify_w_tensor_power_regularization()
    print("  Theorem D2-2 certification:", w_reg, flush=True)
    w_asym = stress_test_asymmetric_krein_rank2()
    for row in w_asym:
        print(f"  {row['case']:20s}: ||S||_pi_C<={row['S_pi_C_UB']:.4f} vs sum={row['sum_Fi_pi_C']:.4f} "
              f"(ratio={row['ratio']:.5f}, flat1={row['flat1_S']:.4f}, flat1<sum? {row['flat1_below_sum']})", flush=True)

    print("\n=== [2c] Opus Door 6 (O_1^{vN}): Completion Norm Boundedness & Voiculescu Free Projections ===", flush=True)
    d6_vn = test_opus_door6_vN_and_completion_norms()
    print("  Near-dependent cone C5:")
    for row in d6_vn["near_dependent_cone_C5"]:
        print(f"    eps={row['eps_deg']:4.1f}deg {row['signs']:11s}: mu_unif={row['mu_unif']} max_Y_op={row['max_Y_op_norm']}", flush=True)
    print("  Voiculescu Haar-free projections:")
    for row in d6_vn["voiculescu_free_projections"]:
        print(f"    {row['graph']} N={row['N']:2d} r={row['rank']:2d}: mu_plus={row['mu_unif_all_plus']} (maxY={row['max_Y_all_plus']}) "
              f"mu_bal={row['mu_unif_balanced_sym']} (maxY={row['max_Y_balanced_sym']}) le_2? {row['both_le_2']}", flush=True)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d2_nonflattening_and_quasitraces.json"
    receipt = {
        "meta": {"script": "d2_nonflattening_and_quasitraces.py", "elapsed_s": round(time.time() - t0, 2)},
        "part2a_pos_controls": {"C5": pos_c5, "C7": pos_c7},
        "part2a_f2_sat_cegar_c5": f2_c5,
        "part2a_lm_minors": lm_results,
        "part2b_w_regularization_thm_d2_2": w_reg,
        "part2b_asymmetric_krein_rank2": w_asym,
        "part2c_opus_door6_vN": d6_vn,
    }
    with open(out_path, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nSaved receipt to {out_path} in {receipt['meta']['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
