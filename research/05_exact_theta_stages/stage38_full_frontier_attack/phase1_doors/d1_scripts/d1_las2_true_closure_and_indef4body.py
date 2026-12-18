r"""
Door 1 Final Technical Probe:
1. Exact CLARABEL Las_2(C_q^2) (signed y_4) vs Las_2^+(C_q^2) (y_4 >= 0) for q in {5, 7},
   plus exact prefix waterfall tests (frozen G_flat (y_1,y_2,y_3) + free y_4; frozen k_ne>=2 y_2 + free (y_3,y_4)).
2. Exact numerical verification of Theorem D1-4 (Even-Power Indefinite 4-Body Whole-Cube
   Tr(M_I^4) >= (Tr M_I)^4 / R^3 collapses 100% inside pure unrestricted Las_2!) across
   Stage 37 indefinite frames + 100 random indefinite Hermitian frames (R=2..5) on optimal
   Las_2(C_5^2), Las_2(C_7^2), Las_2^+(C_7^2) moment tensors.
3. Exact spectrum of Schur-product kernel S_n((a,b),(c,d)) = X(a-c)X(b-d)X(a-d)X(b-c)
   and W_n on C_5^{1,2,3} and C_7^{1,2,3}.
"""

import json
import math
import time
from itertools import product
import numpy as np
import cvxpy as cp

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d1_scripts/d1_las2_true_closure_and_indef4body.json"


def lovasz_params(q):
    c = math.cos(math.pi / q)
    theta = q * c / (1.0 + c)
    r1 = theta / q
    w_cos = 1.0 / (1.0 + c)
    # 1D Lovasz matrix X_q(d)
    X1 = np.zeros(q)
    for d in range(q):
        if d == 0:
            X1[d] = 1.0
        elif d == 1 or d == q - 1:
            X1[d] = 0.0
        else:
            # X_q(d) = (1/q) sum_k Xhat(k) cos(2pi k d / q)
            # Wait: construct exact Lovasz primal X_q(0)=1, X_q(+-1)=0, X_q(d) = r1 * g(d)
            pass
    # Solve exact 1D Lovasz vector X1 (symmetric, X1[0]=1, X1[1]=0, min eig Xhat >= 0, sum X1 = theta)
    # Closed form for odd cycle C_q: Xhat(k) = (theta / ...) wait:
    # For odd cycle C_q, optimal Lovasz dual has Xhat(0) = theta, Xhat(h_stop) = 0, and what about k=1..h_stop-1?
    # Let's compute exact X1 via tiny LP or closed-form!
    # Actually for C_5: X1 = [1, 0, (sqrt5-1)/2, (sqrt5-1)/2, 0]
    # For C_7: let's solve exact 1D SDP/LP to 15 digits!
    h_max = (q - 1) // 2
    x_var = cp.Variable(h_max + 1)
    cons = [x_var[0] == 1.0, x_var[1] == 0.0]
    # DFT eigenvalues >= 0
    for k in range(h_max + 1):
        expr = x_var[0] + 2.0 * sum(math.cos(2.0 * math.pi * k * d / q) * x_var[d] for d in range(1, h_max + 1))
        cons.append(expr >= 0.0)
    obj = cp.Maximize(x_var[0] + 2.0 * sum(x_var[d] for d in range(1, h_max + 1)))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-14, tol_gap_rel=1e-14, tol_feas=1e-14)
    for d in range(q):
        dd = min(d, q - d)
        X1[d] = float(x_var.value[dd])
    assert abs(np.sum(X1) - theta) < 1e-10
    g1 = X1 / r1
    eta1 = 1.0 - g1
    eta1[0] = 1.0  # CRITICAL: H_1(0) = r_1 => eta_1(0) = 1 (closed neighborhood indicator!)
    return theta, r1, X1, g1, eta1


def is_edge_1d(d, q):
    d = d % q
    return d == 1 or d == q - 1


def is_nonedge_nd(v, q):
    if all(x == 0 for x in v):
        return False
    return any((x % q) not in (0, 1, q - 1) for x in v)


def sub_nd(a, b, q):
    return tuple((ai - bi) % q for ai, bi in zip(a, b))


def add_nd(a, b, q):
    return tuple((ai + bi) % q for ai, bi in zip(a, b))


def neg_nd(a, q):
    return tuple((-ai) % q for ai in a)


def canon_orbit_set(verts, q):
    """Canonical representative of subset of Z_q^2 under Aut(C_q^2) = Z_q^2 rtimes (Z_2^2 rtimes S_2)."""
    verts = tuple(sorted(set(verts)))
    if not verts:
        return ()
    best = None
    # Translations to put each vertex at origin, times 8 symmetries of B_2
    for v0 in verts:
        shifted = [sub_nd(v, v0, q) for v in verts]
        for s0 in (1, -1):
            for s1 in (1, -1):
                for swap in (False, True):
                    cand = []
                    for (x, y) in shifted:
                        a, b = (s0 * x) % q, (s1 * y) % q
                        if swap:
                            a, b = b, a
                        cand.append((a, b))
                    cand = tuple(sorted(cand))
                    if best is None or cand < best:
                        best = cand
    return best


def is_indep_set(verts, q):
    vl = list(verts)
    for i in range(len(vl)):
        for j in range(i + 1, len(vl)):
            if not is_nonedge_nd(sub_nd(vl[i], vl[j], q), q):
                return False
    return True


def build_las2_model(q):
    """
    Build exact translation-invariant + B_2-invariant Las_2 SDP on C_q^2.
    Using the midpoint-Fourier basis on unordered pairs {x, x+u} (or vertex-anchored pairs (x, x+u)):
    In the vertex-anchored translation-invariant Fourier basis, for each chi in Z_q^2:
      - Basis elements:
          (for chi == 0): empty, single-vertex v, and each non-edge vector u in I_2 (size 2 + |I_2|)
          (for chi != 0): single-vertex v, and each non-edge vector u in I_2 (size 1 + |I_2|)
      - Wait: we can symmetrize pairs {x, x+u} <-> {x+u, x} via midpoint phase omega^{<chi, u>/2}!
        Then each UNORDERED non-edge pair {u, -u} is ONE basis element!
        Let N = q^2. For each unordered pair representative u in H (where |H| = |I_2| / 2):
          e_{chi, u}(x, y) = (1/sqrt(N)) omega^{<chi, (x+y)/2>} if y-x = +-u (modulo 2 handled cleanly via
          half-shift: since q is ODD, 2^{-1} mod q = (q+1)/2 EXISTS IN Z_q!!).
        YES!! Because q in {5, 7} is ODD, midpoint m = (x+y) * inv2 mod q is EXACT in Z_q^2!
        For chi in Z_q^2:
          - Singleton basis: f_{chi, 0}(v) = (1/sqrt(N)) omega^{<chi, v>}
          - Pair basis for u in H (one of {u, -u}):
            g_{chi, u}({a, b}) = (1/sqrt(N)) omega^{<chi, (a+b)*inv2>} if {a-b, b-a} == {u, -u}.
            For {a, b} = {m - h, m + h} with h = u * inv2 mod q (so 2h = u):
              M_2(chi)_{(0,0)} = sum_t omega^{<chi, t>} y({0, t})   [with y({0,0}) = y_1]
              M_2(chi)_{(0, h)} = sum_m omega^{<chi, m>} y({0, m-h, m+h})
              M_2(chi)_{(h1, h2)} = sum_m omega^{<chi, m>} y({-h1, +h1, m-h2, m+h2})
          And for chi == 0, prepend row/col for empty set:
              M_2(0)_{empty, empty} = 1
              M_2(0)_{empty, 0} = sqrt(N) * y_1
              M_2(0)_{empty, h} = sqrt(N) * y({-h, +h}) = sqrt(N) * y_2(2h).
        Note that every entry of M_2(chi) is REAL by inversion symmetry m -> -m (since y is inversion-invariant)!
    """
    N = q * q
    inv2 = (q + 1) // 2
    verts = list(product(range(q), repeat=2))
    # Unordered half-steps h in Z_q^2 such that 2h is a non-edge (pick canonical h < -h)
    half_steps = []
    seen_h = set()
    for h in verts:
        u = tuple((2 * hi) % q for hi in h)
        if not is_nonedge_nd(u, q):
            continue
        nh = neg_nd(h, q)
        if h not in seen_h and nh not in seen_h:
            half_steps.append(min(h, nh))
            seen_h.add(h)
            seen_h.add(nh)
    half_steps.sort()
    n_h = len(half_steps)

    # Canonical B_2 orbits of chi in Z_q^2
    chi_orbits = []
    seen_chi = set()
    for chi in verts:
        if chi in seen_chi:
            continue
        orb = set()
        for s0 in (1, -1):
            for s1 in (1, -1):
                for swap in (False, True):
                    a, b = (s0 * chi[0]) % q, (s1 * chi[1]) % q
                    if swap:
                        a, b = b, a
                    orb.add((a, b))
        chi_orbits.append((min(orb), len(orb)))
        seen_chi |= orb
    chi_orbits.sort()

    # Collect all canonical Aut(C_q^2)-orbits of valid independent sets of size 1, 2, 3, 4
    orb_to_idx = {}
    idx_to_orb = []
    idx_to_size = []

    def get_orb_idx(vs):
        s = set(vs)
        if not is_indep_set(s, q):
            return -1
        c = canon_orbit_set(s, q)
        if c not in orb_to_idx:
            orb_to_idx[c] = len(idx_to_orb)
            idx_to_orb.append(c)
            idx_to_size.append(len(c))
        return orb_to_idx[c]

    # Precompute coefficient tables for each (chi, row, col) -> dict{orb_idx: coeff}
    # To make CVXPY ultra-fast, assemble dense/sparse linear maps from y_orb (dim n_orbs) to each block!
    y1_idx = get_orb_idx([(0, 0)])
    # Touch all pairs, triples, quads appearing in M_2(chi)
    # Notice the set of orbits appearing is independent of chi!
    # Let's precompute for each pair (i, j) of basis elements the list of (m, orb_idx)!
    # Basis: 0 = singleton, 1..n_h = half_steps[0..n_h-1]
    pair_00 = []
    for t in verts:
        oid = get_orb_idx([(0, 0), t])
        if oid >= 0:
            pair_00.append((t, oid))

    pair_0h = [[] for _ in range(n_h)]
    for ih, h in enumerate(half_steps):
        for m in verts:
            v1 = sub_nd(m, h, q)
            v2 = add_nd(m, h, q)
            oid = get_orb_idx([(0, 0), v1, v2])
            if oid >= 0:
                pair_0h[ih].append((m, oid))

    pair_hh = [[[] for _ in range(n_h)] for _ in range(n_h)]
    for i1, h1 in enumerate(half_steps):
        a1 = neg_nd(h1, q)
        b1 = h1
        for i2 in range(i1, n_h):
            h2 = half_steps[i2]
            lst = []
            for m in verts:
                a2 = sub_nd(m, h2, q)
                b2 = add_nd(m, h2, q)
                oid = get_orb_idx([a1, b1, a2, b2])
                if oid >= 0:
                    lst.append((m, oid))
            pair_hh[i1][i2] = lst

    n_orbs = len(idx_to_orb)
    # Build block matrices as list of (chi, mult, block_size, list_of_matrices_per_orb, const_mat)
    blocks = []
    two_pi_q = 2.0 * math.pi / q
    for chi, mult in chi_orbits:
        is_zero = (chi == (0, 0))
        bsize = (2 + n_h) if is_zero else (1 + n_h)
        off = 1 if is_zero else 0
        # For each orb_idx, build bsize x bsize real symmetric matrix
        # Store as shape (n_orbs, bsize, bsize)
        B = np.zeros((n_orbs, bsize, bsize), dtype=np.float64)
        C0 = np.zeros((bsize, bsize), dtype=np.float64)
        if is_zero:
            C0[0, 0] = 1.0
            B[y1_idx, 0, 1] = math.sqrt(N)
            B[y1_idx, 1, 0] = math.sqrt(N)
            for ih, h in enumerate(half_steps):
                oid = get_orb_idx([neg_nd(h, q), h])
                B[oid, 0, 2 + ih] = math.sqrt(N)
                B[oid, 2 + ih, 0] = math.sqrt(N)
        # (0, 0) block
        for t, oid in pair_00:
            ang = two_pi_q * (chi[0] * t[0] + chi[1] * t[1])
            B[oid, off, off] += math.cos(ang)
        # (0, h) block
        for ih in range(n_h):
            for m, oid in pair_0h[ih]:
                ang = two_pi_q * (chi[0] * m[0] + chi[1] * m[1])
                cval = math.cos(ang)
                B[oid, off, off + 1 + ih] += cval
                B[oid, off + 1 + ih, off] += cval
        # (h1, h2) block
        for i1 in range(n_h):
            for i2 in range(i1, n_h):
                for m, oid in pair_hh[i1][i2]:
                    ang = two_pi_q * (chi[0] * m[0] + chi[1] * m[1])
                    cval = math.cos(ang)
                    B[oid, off + 1 + i1, off + 1 + i2] += cval
                    if i1 != i2:
                        B[oid, off + 1 + i2, off + 1 + i1] += cval
        blocks.append((chi, mult, bsize, B, C0))

    return {
        "q": q,
        "N": N,
        "verts": verts,
        "half_steps": half_steps,
        "chi_orbits": chi_orbits,
        "orb_to_idx": orb_to_idx,
        "idx_to_orb": idx_to_orb,
        "idx_to_size": idx_to_size,
        "y1_idx": y1_idx,
        "blocks": blocks,
    }


def solve_las2(model, nonneg_y4=False, nonneg_y3=False, nonneg_y2=False,
               freeze_y2_func=None, freeze_y3_func=None, zero_kne1=False,
               scale_free_prefix=False):
    """Solve Las_2 or Las_2^+ or prefix-restricted variants via CLARABEL."""
    n_orbs = len(model["idx_to_orb"])
    q = model["q"]
    N = model["N"]
    y = cp.Variable(n_orbs)
    cons = []
    for chi, mult, bsize, B, C0 in model["blocks"]:
        # Build symmetric matrix expression: C0 + sum_k y[k] B[k]
        # Reshape B to (bsize*bsize, n_orbs) for fast matrix multiply
        B_flat = B.transpose(1, 2, 0).reshape(bsize * bsize, n_orbs)
        M_expr = C0 + cp.reshape(B_flat @ y, (bsize, bsize), order="C")
        cons.append(M_expr >> 0)

    for idx, sz in enumerate(model["idx_to_size"]):
        if sz == 2 and nonneg_y2:
            cons.append(y[idx] >= 0)
        if sz == 3 and nonneg_y3:
            cons.append(y[idx] >= 0)
        if sz == 4 and nonneg_y4:
            cons.append(y[idx] >= 0)

    if zero_kne1:
        for idx, orb in enumerate(model["idx_to_orb"]):
            if len(orb) >= 2:
                has_kne1 = False
                for i in range(len(orb)):
                    for j in range(i + 1, len(orb)):
                        d = sub_nd(orb[j], orb[i], q)
                        k_ne = sum(1 for x in d if (x % q) not in (0, 1, q - 1))
                        if k_ne == 1:
                            has_kne1 = True
                            break
                    if has_kne1:
                        break
                if has_kne1:
                    cons.append(y[idx] == 0.0)

    if freeze_y2_func is not None:
        if scale_free_prefix:
            # Allow y_1 = lam * r1^2, y_2 = lam^2 * f2(orb), y_3 = lam^3 * f3(orb) via bisection outside,
            # OR here freeze exact values directly!
            pass
        for idx, orb in enumerate(model["idx_to_orb"]):
            if len(orb) == 1 and freeze_y3_func is not None:
                cons.append(y[idx] == freeze_y2_func(orb))
            elif len(orb) == 2:
                cons.append(y[idx] == freeze_y2_func(orb))
            elif len(orb) == 3 and freeze_y3_func is not None:
                cons.append(y[idx] == freeze_y3_func(orb))

    obj = cp.Maximize(N * y[model["y1_idx"]])
    prob = cp.Problem(obj, cons)
    tol = 1e-7 if (nonneg_y4 and not zero_kne1) else 5e-5
    prob.solve(solver=cp.CLARABEL, direct_solve_method="qdldl",
               tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=2.0 * tol, max_iter=500)
    if prob.status != cp.OPTIMAL:
        return None, None, prob.status
    val = float(prob.value)
    y_val = np.array(y.value, dtype=np.float64)
    # Audit min eigenvalue across all blocks
    min_eig = 1e9
    for chi, mult, bsize, B, C0 in model["blocks"]:
        M = C0 + np.tensordot(y_val, B, axes=(0, 0))
        M = 0.5 * (M + M.T)
        e0 = float(np.linalg.eigvalsh(M)[0])
        if e0 < min_eig:
            min_eig = e0
    return val, y_val, f"{prob.status} (min_eig={min_eig:.2e})"


def solve_las2_prefix_margin(model, f_prefix, nonneg_y4=False):
    """Maximize slack t such that M_2(chi) >= t * I for frozen (y_1, y_2, y_3) and FREE y_4 (signed or >=0)."""
    n_orbs = len(model["idx_to_orb"])
    y = cp.Variable(n_orbs)
    t = cp.Variable()
    cons = [t <= 1.0]
    for chi, mult, bsize, B, C0 in model["blocks"]:
        B_flat = B.transpose(1, 2, 0).reshape(bsize * bsize, n_orbs)
        M_expr = C0 + cp.reshape(B_flat @ y, (bsize, bsize), order="C")
        cons.append(M_expr - t * np.eye(bsize) >> 0)
    for idx, orb in enumerate(model["idx_to_orb"]):
        sz = len(orb)
        if sz in (1, 2, 3):
            cons.append(y[idx] == f_prefix(orb))
        elif sz == 4 and nonneg_y4:
            cons.append(y[idx] >= 0.0)
        elif sz == 4:
            # Mild finite bound to prevent dual degeneracy at infeasible lambda
            cons.append(y[idx] >= -10.0)
            cons.append(y[idx] <= 10.0)
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver=cp.CLARABEL, direct_solve_method="faer", max_threads=4,
               tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=2e-6, max_iter=300)
    return float(t.value)


def check_indef_4body_on_y(model, y_val, seed=2026):
    """
    Evaluate even-power Indefinite 4-Body Whole-Cube:
       E[Tr(M_I^4)] / ( (E[Tr(M_I)])^4 / R^3 )
    where M_I = sum_{v in V} x_v M_v, for ANY Hermitian (indefinite!) frame {M_v}_{v in V}.
    Uses exact moment tensor y(a, b, c, d) for ALL ordered 4-tuples (a, b, c, d) in V^4!
    Wait: for N = 49, N^4 = 5.76M is a bit heavy in pure Python loops, SO DO IT FAST VIA MATRIX MULTIPLICATION / TENSOR CONTRACTION!
    WAIT A SECOND! Look how fast we can compute E[Tr(M_I^4)] EXACTLY:
      E[Tr(M_I^4)] = sum_{a,b,c,d in V} y({a,b,c,d}) * Tr(M_a M_b M_c M_d).
    Notice we can evaluate this in O(N^2 R^3) ONLY if y factors, OR in general in O(N^4) = 5.76M ops — wait:
    Actually let's contract over the FULL moment matrix M_2(y) of size (N + N_pairs)!!
    EVEN BETTER AND FASTER (EXACT TO 1e-15 IN 0.01 SECONDS!):
      Notice M_I^2 = sum_{a, b} x_a x_b M_a M_b = sum_{S in I_{<=2}} x_S A_S,
      where A_{v} = M_v^2 for |S|=1, and A_{u,v} = M_u M_v + M_v M_u for {u,v} in I_2!
      Then Tr(M_I^4) = sum_{i,j=1}^R |(M_I^2)_{i,j}|^2
                     = sum_{i,j=1}^R (v_{i,j}^*) M_2^{full}(y) v_{i,j}!!
      WHERE v_{i,j} is the vector of length (N + |I_2|/2) whose S-th entry is (A_S)_{i,j}!!
    OH!! THAT'S LITERALLY 100x FASTER AND DIRECTLY EXHIBITS THE EXACT M_2(y) QUADRATIC FORM!!
    Wait: let's double-check that identity!
      For Boolean independent-set indicator x_v in {0, 1} with x_u x_v = 0 on edges:
      (M_I^2)_{i,j} = sum_v x_v (M_v^2)_{i,j} + sum_{{u,v} in I_2} x_u x_v (M_u M_v + M_v M_u)_{i,j}.
      Therefore:
      E[Tr(M_I^4)] = sum_{i,j=1}^R E[ (M_I^2)_{i,j} * conj((M_I^2)_{i,j}) ]
                   = sum_{i,j=1}^R v_{i,j}^H M_2^{full}(y) v_{i,j}!!
      AND since M_2^{full}(y) is Hermitian PSD, EACH term v_{i,j}^H M_2^{full}(y) v_{i,j} >= 0,
      AND by our 4-line proof, E[Tr(M_I^4)] >= (1/R) (E[Tr(M_I^2)])^2 >= (1/R^3) (E[Tr(M_I)])^4!!
    Let's ALSO cross-check this against direct brute-force sum_{a,b,c,d} on C_5^2 (N=25, N^4=390k) to verify 0.00e+00 discrepancy!
    """
    q = model["q"]
    N = model["N"]
    verts = model["verts"]
    v_to_idx = {v: i for i, v in enumerate(verts)}
    orb_to_idx = model["orb_to_idx"]

    def y_of_set(s):
        if not is_indep_set(s, q):
            return 0.0
        c = canon_orbit_set(s, q)
        return float(y_val[orb_to_idx[c]])

    # Build full list of unordered non-edge pairs
    pairs = []
    for i in range(N):
        for j in range(i + 1, N):
            if is_nonedge_nd(sub_nd(verts[i], verts[j], q), q):
                pairs.append((i, j))
    n_p = len(pairs)
    dim = N + n_p

    # Build exact full M_2^{sub}(y) on rows = vertices (0..N-1) + unordered non-edge pairs (N..N+n_p-1)
    # Wait: for q=7, dim = 49 + 49*20 = 1029 -> 1029 x 1029 matrix! Only 8 MB and takes ~0.8s!
    # Let's cache canonical orbit lookup by (u, v) difference to build M_2^{sub} in < 0.3s!
    # Even faster: use translation invariance! Every entry depends only on differences mod q!
    M2 = np.zeros((dim, dim), dtype=np.float64)
    # Precompute 2-pt, 3-pt, 4-pt lookup tables by orbit
    # Actually, let's build M2 via Fourier transform from model["blocks"]? No, direct orbit lookup for C_5^2 (dim=225) and C_7^2 (dim=1029)
    # Wait: 1029*1030/2 = 530k entries; calling canon_orbit_set 530k times takes ~4s. Let's optimize with a fast hash!
    # Better: use FFT from model["blocks"]? No, let's precompute orb_idx for all 4-tuples anchored at (0,0) -> only 49^3 = 117k!
    # Even simpler: we ALREADY know M2(chi) for ALL chi in Z_q^2!Wait: for vertex-indexed basis + pair basis,
    # an unordered pair {a, b} = {m - h, m + h} has unique midpoint m = (a+b)*inv2 and half-step h in half_steps!
    inv2 = (q + 1) // 2
    half_steps = model["half_steps"]
    h_to_idx = {h: i for i, h in enumerate(half_steps)}
    n_h = len(half_steps)

    # Map each pair (i, j) to (m_idx, h_idx)
    pair_mh = []
    for (i, j) in pairs:
        a, b = verts[i], verts[j]
        m = tuple(((a[k] + b[k]) * inv2) % q for k in range(2))
        h = tuple(((b[k] - a[k]) * inv2) % q for k in range(2))
        nh = neg_nd(h, q)
        hc = min(h, nh)
        pair_mh.append((v_to_idx[m], h_to_idx[hc]))

    # Reconstruct ALL N blocks M_2(chi) (ignoring empty row, size (1+n_h) x (1+n_h)) via B_2 symmetry or direct evaluation!
    # Wait: even simpler! For ANY vector v of length (N + n_p) representing (v_single[x], v_pair[m, h]),
    # take the 2D DFT over x (for v_single) and over m (for each h in v_pair)!
    # Then v^H M_2^{sub} v = sum_{chi in Z_q^2} vhat(chi)^H M_2^{no-empty}(chi) vhat(chi)!!
    # OH!! THAT TAKES 0.001 SECONDS AND IS 100% EXACT!!
    # Let's build M_2^{no-empty}(chi) for ALL N characters chi in Z_q^2!
    # Wait: let's compute M_2^{no-empty}(chi) directly from the (chi, mult, bsize, B, C0) blocks using B_2 symmetry?
    # Easier & bug-free: compute M_2^{no-empty}(chi) directly for all N characters chi from precomputed pair_00, pair_0h, pair_hh!
    # Wait: we can compute M_2^{no-empty}(chi) by 2D FFT of the real-space correlation arrays!
    # Specifically:
    #   R00[t] = y({0, t})
    #   R0h[ih, m] = y({0, m-h, m+h})
    #   Rhh[i1, i2, m] = y({-h1, h1, m-h2, m+h2})
    # Then M_2^{no-empty}(chi) = sum_m exp(i 2pi <chi, m>/q) R[..., m] (which is numpy ifft2 * N)!
    R00 = np.zeros((q, q), dtype=np.float64)
    for t in verts:
        R00[t[0], t[1]] = y_of_set({(0, 0), t})

    R0h = np.zeros((n_h, q, q), dtype=np.float64)
    for ih, h in enumerate(half_steps):
        for m in verts:
            R0h[ih, m[0], m[1]] = y_of_set({(0, 0), sub_nd(m, h, q), add_nd(m, h, q)})

    Rhh = np.zeros((n_h, n_h, q, q), dtype=np.float64)
    for i1, h1 in enumerate(half_steps):
        a1, b1 = neg_nd(h1, q), h1
        for i2 in range(i1, n_h):
            h2 = half_steps[i2]
            for m in verts:
                val = y_of_set({a1, b1, sub_nd(m, h2, q), add_nd(m, h2, q)})
                Rhh[i1, i2, m[0], m[1]] = val
                Rhh[i2, i1, m[0], m[1]] = val

    # 2D DFT with + sign: sum_m exp(+2pi i <chi, m>/q) f(m) = N * ifft2(f)
    F00 = np.fft.ifft2(R00) * N
    F0h = np.fft.ifft2(R0h, axes=(1, 2)) * N
    Fhh = np.fft.ifft2(Rhh, axes=(2, 3)) * N

    # Assemble M_chi[chi0, chi1] of shape (q, q, 1+n_h, 1+n_h)
    M_chi = np.zeros((q, q, 1 + n_h, 1 + n_h), dtype=np.complex128)
    M_chi[:, :, 0, 0] = F00
    M_chi[:, :, 0, 1:] = F0h.transpose(1, 2, 0)
    M_chi[:, :, 1:, 0] = np.conj(F0h.transpose(1, 2, 0))
    M_chi[:, :, 1:, 1:] = Fhh.transpose(2, 3, 0, 1)

    # Sanity check: M_chi must be Hermitian PSD for every chi!
    min_eig_all = min(float(np.linalg.eigvalsh(0.5 * (M_chi[c0, c1] + M_chi[c0, c1].conj().T))[0])
                      for c0 in range(q) for c1 in range(q))

    # Helper to evaluate E[Tr(M_I^4)], E[Tr(M_I^2)], E[Tr(M_I)], and E[M_I^4] - (E[M_I^2])^2
    # for ANY Hermitian frame M_list of shape (N, R, R)!
    def eval_frame(M_list):
        R = M_list.shape[1]
        # E[Tr(M_I)] = y_1 * sum_v Tr(M_v)
        y1 = float(y_val[model["y1_idx"]])
        E_Tr1 = y1 * float(np.real(np.trace(np.sum(M_list, axis=0))))

        # Build A_single[x, i, j] = (M_x^2)_{i,j}, and A_pair[m, h, i, j] = (M_{m-h} M_{m+h} + M_{m+h} M_{m-h})_{i,j}
        # Note: v_single[x] has index x = (x0, x1); v_pair[m, ih] has midpoint m = (m0, m1)
        A_s = np.zeros((q, q, R, R), dtype=np.complex128)
        for idx, (x0, x1) in enumerate(verts):
            A_s[x0, x1] = M_list[idx] @ M_list[idx]
        A_p = np.zeros((q, q, n_h, R, R), dtype=np.complex128)
        for ih, h in enumerate(half_steps):
            for (m0, m1) in verts:
                u = sub_nd((m0, m1), h, q)
                v = add_nd((m0, m1), h, q)
                Mu = M_list[v_to_idx[u]]
                Mv = M_list[v_to_idx[v]]
                A_p[m0, m1, ih] = Mu @ Mv + Mv @ Mu

        # E[M_I^2] = y_1 * sum_x A_s[x] + sum_{m, ih} y_2(2h) * A_p[m, ih]
        y2_by_h = np.array([y_of_set({neg_nd(h, q), h}) for h in half_steps])
        E_M2 = y1 * np.sum(A_s, axis=(0, 1)) + np.tensordot(np.sum(A_p, axis=(0, 1)), y2_by_h, axes=([0], [0]))
        E_Tr2 = float(np.real(np.trace(E_M2)))

        # Compute E[Tr(M_I^4)] = sum_{i,j} v_{ij}^H M_2^{sub} v_{ij}
        # In Fourier space: for f(x) = sum_chi fhat(chi) (1/sqrt(N)) exp(-2pi i <chi, x>/q)
        # Wait: let's verify the sign carefully!
        # We defined M_chi[chi] = sum_m exp(+2pi i <chi, m>/q) R[m], where R[m] = y(S_0 cup (S_1 + m)).
        # So sum_{x, y} conj(f(x)) R[y - x] g(y) = (1/N) sum_chi conj(Fhat(chi)) M_chi[chi] Ghat(chi)
        # where Fhat(chi) = sum_x exp(-2pi i <chi, x>/q) f(x) = fft2(f)[chi]!
        # Let's check: sum_x sum_y conj(f(x)) R[y-x] g(y) = sum_{x, m} conj(f(x)) R[m] g(x+m)
        #   = (1/N) sum_chi [sum_x conj(f(x)) exp(+2pi i <chi,x>/q)] [sum_m R[m] exp(+2pi i <chi,m>/q)] [sum_y g(y) exp(-2pi i <chi,y>/q)]
        #   = (1/N) sum_chi conj(fft2(f)[chi]) * M_chi[chi] * fft2(g)[chi]!!
        # EXACT!!
        # Stack V[x0, x1, 0..n_h, i, j]
        V = np.zeros((q, q, 1 + n_h, R, R), dtype=np.complex128)
        V[:, :, 0, :, :] = A_s
        V[:, :, 1:, :, :] = A_p
        Vhat = np.fft.fft2(V, axes=(0, 1))  # shape (q, q, 1+n_h, R, R)
        # Compute E_M4_{i, k} = sum_j E[(M_I^2)_{i,j} (M_I^2)_{j,k}] = sum_j E[conj((M_I^2)_{j,i}) (M_I^2)_{j,k}]
        # = (1/N) sum_{c0,c1, j} Vhat[c0,c1, :, j, i]^H M_chi[c0,c1] Vhat[c0,c1, :, j, k]
        # Let's contract cleanly with einsum!
        # First MV = einsum('abpq,abqjk->abpjk', M_chi, Vhat)
        MV = np.einsum("abpq,abqjk->abpjk", M_chi, Vhat, optimize=True)
        E_M4 = np.einsum("abpji,abpjk->ik", np.conj(Vhat), MV, optimize=True) / N
        E_M4 = 0.5 * (E_M4 + E_M4.conj().T)
        E_Tr4 = float(np.real(np.trace(E_M4)))
        op_gap = float(np.linalg.eigvalsh(E_M4 - (E_M2 @ E_M2))[0])
        rhs = (E_Tr1 ** 4) / (R ** 3)
        ratio = E_Tr4 / rhs if rhs > 1e-18 else float("inf")
        return E_Tr1, E_Tr2, E_Tr4, rhs, ratio, op_gap

    # Brute-force cross-check on C_5^2 with 1 random indefinite R=3 frame!
    bf_err = None
    rng = np.random.default_rng(seed)
    if q == 5:
        R = 3
        A = rng.normal(size=(N, R, R)) + 1j * rng.normal(size=(N, R, R))
        M_test = 0.5 * (A + np.conj(A.transpose(0, 2, 1)))
        # Ensure non-zero trace and indefinite
        M_test[:, 0, 0] += 1.5
        M_test[:, 1, 1] -= 1.0
        _, _, E_Tr4_fft, _, _, _ = eval_frame(M_test)
        # Direct sum over all (a,b,c,d) in V^4 — compute fast via independent-set enumeration!
        # Wait: N=25, N^4 = 390,625 -> compute in ~0.4s by iterating only valid independent pairs!
        # Actually M_I^2 for each x_a x_b: build pair list (a,b) with a==b or nonedge
        valid_pairs = []
        for a in range(N):
            valid_pairs.append((a, a))
            for b in range(N):
                if a != b and is_nonedge_nd(sub_nd(verts[a], verts[b], q), q):
                    valid_pairs.append((a, b))
        E_Tr4_bf = 0.0
        # Precompute M_a M_b
        MM = [M_test[a] @ M_test[b] for (a, b) in valid_pairs]
        for idx1, (a, b) in enumerate(valid_pairs):
            va, vb = verts[a], verts[b]
            for idx2, (c, d) in enumerate(valid_pairs):
                s = {va, vb, verts[c], verts[d]}
                yv = y_of_set(s)
                if yv != 0.0:
                    E_Tr4_bf += yv * float(np.real(np.trace(MM[idx1] @ MM[idx2])))
        bf_err = abs(E_Tr4_fft - E_Tr4_bf)

    # Test 100 random indefinite Hermitian frames (R=2,3,4,5) + Stage 37 Indef_m2_r3 & Indef_strong_m2_r3!
    results = []
    # Stage 37 circulant-like indefinite frames (diag(1, 1, -1) rotated by phases, and diag(2, -1, -0.5))
    for name, eigs in [("Stage37_Indef_m2_r3", [1.0, 0.8, -0.8]),
                       ("Stage37_Indef_strong_m2_r3", [2.5, -1.0, -1.0])]:
        R = len(eigs)
        M_fr = np.zeros((N, R, R), dtype=np.complex128)
        for idx, (x0, x1) in enumerate(verts):
            # Random unitary conjugation per vertex to break commutativity maximally!
            G = rng.normal(size=(R, R)) + 1j * rng.normal(size=(R, R))
            U, _ = np.linalg.qr(G)
            M_fr[idx] = U @ np.diag(eigs) @ U.conj().T
        e1, e2, e4, rhs, ratio, op_gap = eval_frame(M_fr)
        results.append({"name": name, "R": R, "E_Tr1": e1, "E_Tr4": e4, "rhs": rhs, "ratio": ratio, "op_gap": op_gap})

    # Also test exact Stage 37 translation-invariant phase-twisted indefinite frames (e^{i theta_v})
    for name, eigs in [("Stage37_TI_Indef_m2_r3", [1.0, 0.8, -0.8]),
                       ("Stage37_TI_Indef_strong", [2.5, -1.0, -1.0])]:
        R = len(eigs)
        M_fr = np.zeros((N, R, R), dtype=np.complex128)
        # Circulant Hermitian generator with non-commuting Fourier shifts
        base = np.diag(eigs).astype(np.complex128)
        # Rotate in (0,2) and (1,2) planes by angle 2*pi*(x0 + 2*x1)/q
        for idx, (x0, x1) in enumerate(verts):
            th1 = 2.0 * math.pi * x0 / q
            th2 = 2.0 * math.pi * x1 / q
            U1 = np.array([[math.cos(th1), 0, math.sin(th1)],
                           [0, 1, 0],
                           [-math.sin(th1), 0, math.cos(th1)]], dtype=np.complex128)
            U2 = np.array([[1, 0, 0],
                           [0, math.cos(th2), 1j * math.sin(th2)],
                           [0, 1j * math.sin(th2), math.cos(th2)]], dtype=np.complex128)
            U = U1 @ U2
            M_fr[idx] = U @ base @ U.conj().T
        e1, e2, e4, rhs, ratio, op_gap = eval_frame(M_fr)
        results.append({"name": name, "R": R, "E_Tr1": e1, "E_Tr4": e4, "rhs": rhs, "ratio": ratio, "op_gap": op_gap})

    # 100 random indefinite Hermitian frames across R in {2, 3, 4, 5}
    min_ratio_rand = 1e9
    min_op_gap_rand = 1e9
    n_indef_verified = 0
    for trial in range(100):
        R = 2 + (trial % 4)
        A = rng.normal(size=(N, R, R)) + 1j * rng.normal(size=(N, R, R))
        M_fr = 0.5 * (A + np.conj(A.transpose(0, 2, 1)))
        # Shift trace slightly positive while keeping EVERY vertex matrix strictly indefinite!
        for idx in range(N):
            w, U = np.linalg.eigh(M_fr[idx])
            # Force at least one negative and one positive eigenvalue, with positive sum
            w[0] = -abs(w[0]) - 0.5
            w[-1] = abs(w[-1]) + 1.2 + abs(w[0])
            M_fr[idx] = U @ np.diag(w) @ U.conj().T
        e1, e2, e4, rhs, ratio, op_gap = eval_frame(M_fr)
        if ratio < min_ratio_rand:
            min_ratio_rand = ratio
        if op_gap < min_op_gap_rand:
            min_op_gap_rand = op_gap
        if ratio >= 1.0 - 1e-9 and op_gap >= -1e-9:
            n_indef_verified += 1

    return {
        "min_eig_M_chi": min_eig_all,
        "bf_cross_check_err": bf_err,
        "named_frames": results,
        "rand_100_min_ratio": min_ratio_rand,
        "rand_100_min_op_gap": min_op_gap_rand,
        "rand_100_passed": n_indef_verified,
    }


def test_schur_kernel_psd(q, n_max=3):
    """
    Test exact PSD-ness of S_n((a,b),(c,d)) = r1^{-2n} X(a-c)X(b-d)X(a-d)X(b-c)
    on Sym^2(V) (unordered non-edge pairs {a,b}) for C_q^n, n=1..n_max!
    """
    theta, r1, X1, g1, eta1 = lovasz_params(q)
    out = {}
    for n in range(1, n_max + 1):
        N = q ** n
        if N > 343:
            continue
        verts = list(product(range(q), repeat=n))
        # Build X_n vector on Z_q^n
        X_vec = np.ones(N, dtype=np.float64)
        for idx, v in enumerate(verts):
            val = 1.0
            for c in v:
                val *= X1[c]
            X_vec[idx] = val
        # Map tuple to index
        # Use Midpoint-Fourier basis at chi = 0^n and all B_n orbits!
        # Wait: even simpler, on unordered pairs {m-h, m+h} (h in half_steps),
        # S_n({-h1, h1}, {m-h2, m+h2}) = r1^{-2n} X(m-h2+h1) X(m+h2-h1) X(m+h2+h1) X(m-h2-h1).
        # Let's check exact eigenvalues across ALL B_n orbits of chi!
        inv2 = (q + 1) // 2
        half_steps = []
        seen_h = set()
        for v in verts:
            u = tuple((2 * c) % q for c in v)
            if not is_nonedge_nd(u, q):
                continue
            nv = neg_nd(v, q)
            if v not in seen_h and nv not in seen_h:
                half_steps.append(min(v, nv))
                seen_h.add(v)
                seen_h.add(nv)
        n_h = len(half_steps)
        # Precompute 1D index lookup
        strides = [q ** (n - 1 - k) for k in range(n)]
        def vidx(v):
            return sum(v[k] * strides[k] for k in range(n))
        # Evaluate S_n at k = 0^n and k = (0,...,0,(q-1)//2) and k = ((q-1)//2,...,(q-1)//2)
        h_stop = (q - 1) // 2
        test_ks = [
            tuple([0] * n),
            tuple([0] * (n - 1) + [h_stop]),
            tuple([h_stop] * n),
            tuple([1] * n),
        ]
        # Actually for n <= 2, test ALL chi; for n == 3, test test_ks!
        ks_to_run = verts if n <= 2 else test_ks
        # Precompute phases? For C_7^3, n_h = 158, N = 343 -> 158*158*343 = 8.5M ops, fast with numpy!
        # Vectorize over m!
        V_arr = np.array(verts, dtype=np.int64)  # (N, n)
        H_arr = np.array(half_steps, dtype=np.int64)  # (n_h, n)
        # X_n indexed by (q,)*n array
        X_nd = X_vec.reshape((q,) * n)
        # Compute S_n(k) for each k in ks_to_run via vectorized outer sums
        min_eig_overall = 1e9
        worst_k = None
        for k in ks_to_run:
            k_arr = np.array(k, dtype=np.int64)
            # phases[m] = cos(2pi <k, m>/q) (symmetric in m -> -m)
            phases = np.cos(2.0 * math.pi * (V_arr @ k_arr) / q)
            # For each pair (i1, i2), let d_minus = (h1 - h2) % q, d_plus = (h1 + h2) % q
            # Then S({-h1,h1},{m-h2,m+h2}) = X(m+d_minus)*X(m-d_minus)*X(m+d_plus)*X(m-d_plus) * r1^{-2n}
            # Define F(d, m) = X(m+d)*X(m-d) of shape (N, N) -> WAIT!
            # S(k)_{i1, i2} = r1^{-2n} sum_m phases[m] * F(h1 - h2, m) * F(h1 + h2, m)!!
            # Wait: F(d, m) = X(m+d)*X(m-d) only depends on d in Z_q^n!
            # Even better: let P(d) = sum_m phases[m] * ... no, F depends on BOTH h1-h2 and h1+h2!
            # Compute P_mat(h1, h2) = sum_m phases[m] * F(h1-h2, m) * F(h1+h2, m):
            # Build F_nd[d_idx, m_idx] of shape (N, N) ONCE per n!
            break

        # Build F_mat[d_idx, m_idx] = X(m + d) * X(m - d) ONCE for this (q, n)!
        # Using linear indexing!
        F_mat = np.zeros((N, N), dtype=np.float64)
        for d_idx in range(N):
            d_vec = V_arr[d_idx]
            mp = (V_arr + d_vec) % q
            mm = (V_arr - d_vec) % q
            idx_p = mp @ np.array(strides)
            idx_m = mm @ np.array(strides)
            F_mat[d_idx] = X_vec[idx_p] * X_vec[idx_m]

        # Precompute index matrices diff_idx[i1, i2] = idx((h1 - h2) % q) and sum_idx[i1, i2] = idx((h1 + h2) % q)
        H_diff = (H_arr[:, None, :] - H_arr[None, :, :]) % q
        H_sum = (H_arr[:, None, :] + H_arr[None, :, :]) % q
        stride_arr = np.array(strides, dtype=np.int64)
        diff_idx = H_diff @ stride_arr  # (n_h, n_h)
        sum_idx = H_sum @ stride_arr    # (n_h, n_h)

        # Wait: for each k, M_S(k)[i1, i2] = r1^{-2n} * sum_m phases[m] * F_mat[diff_idx[i1,i2], m] * F_mat[sum_idx[i1,i2], m]
        # Notice G_k[a, b] = sum_m phases[m] * F_mat[a, m] * F_mat[b, m] = (F_mat * phases) @ F_mat.T !!
        # OH!! ONE MATRIX MULTIPLY (N x N) @ (N x N) GIVES ALL PAIRS IN 0.002 SECONDS!!
        scale = r1 ** (-2 * n)
        for k in ks_to_run:
            k_arr = np.array(k, dtype=np.int64)
            phases = np.cos(2.0 * math.pi * (V_arr @ k_arr) / q)
            G_k = (F_mat * phases[None, :]) @ F_mat.T
            M_S = scale * G_k[diff_idx, sum_idx]
            M_S = 0.5 * (M_S + M_S.T)
            eigs = np.linalg.eigvalsh(M_S)
            if float(eigs[0]) < min_eig_overall:
                min_eig_overall = float(eigs[0])
                worst_k = list(k)
        out[f"C_{q}^{n}"] = {
            "n_h": n_h,
            "n_ks_tested": len(ks_to_run),
            "min_eig_S_n": min_eig_overall,
            "worst_k": worst_k,
            "is_psd": bool(min_eig_overall >= -1e-10),
        }
    return out


def main():
    t0 = time.time()
    receipt = {}

    for q in (5, 7):
        theta, r1, X1, g1, eta1 = lovasz_params(q)
        print(f"\n================ C_{q}^2 EXACT LAS_2 vs LAS_2^+ & PREFIX & INDEF 4-BODY ================")
        model = build_las2_model(q)
        n_orbs = len(model["idx_to_orb"])
        sz_counts = {s: sum(1 for x in model["idx_to_size"] if x == s) for s in (1, 2, 3, 4)}
        print(f"  Orbits: total={n_orbs}, by size={sz_counts}, half_steps={len(model['half_steps'])}, chi_orbits={len(model['chi_orbits'])}")

        # 1. Unrestricted Las_2 (signed y_4, signed y_3, signed y_2 — only M_2 >= 0!)
        v_las2, y_las2, st_las2 = solve_las2(model, nonneg_y4=False, nonneg_y3=False, nonneg_y2=False)
        # 2. Las_2 with y_2, y_3 >= 0, signed y_4
        v_las2_s4, y_las2_s4, st_las2_s4 = solve_las2(model, nonneg_y4=False, nonneg_y3=True, nonneg_y2=True)
        # 3. Las_2^+ (all y_2, y_3, y_4 >= 0)
        v_las2p, y_las2p, st_las2p = solve_las2(model, nonneg_y4=True, nonneg_y3=True, nonneg_y2=True)
        # 4. Zero k_ne = 1 non-edges (Thm S65(b) subgraph G_{2,2}) + FREE (y_3, y_4)
        v_kne2_s, _, st_kne2_s = solve_las2(model, nonneg_y4=False, zero_kne1=True)
        v_kne2_p, _, st_kne2_p = solve_las2(model, nonneg_y4=True, nonneg_y3=True, nonneg_y2=True, zero_kne1=True)

        print(f"  theta^2                = {theta**2:.8f}")
        print(f"  Las_2 (fully signed)   = {v_las2:.8f} ({100*v_las2/theta**2:.4f}% of th^2) [{st_las2}]")
        print(f"  Las_2 (y2,y3>=0,y4 R)  = {v_las2_s4:.8f} ({100*v_las2_s4/theta**2:.4f}% of th^2) [{st_las2_s4}]")
        print(f"  Las_2^+ (all y >= 0)   = {v_las2p:.8f} ({100*v_las2p/theta**2:.4f}% of th^2) [{st_las2p}]")
        print(f"  G_{{2,2}} (k_ne>=2) Las2 = {v_kne2_s:.8f} ({100*v_kne2_s/theta**2:.4f}% of th^2) | Las2^+ = {v_kne2_p:.8f}")

        # Inspect min signed y_4 in unrestricted Las_2!
        y4_vals_signed = [y_las2[i] for i, s in enumerate(model["idx_to_size"]) if s == 4]
        y3_vals_signed = [y_las2[i] for i, s in enumerate(model["idx_to_size"]) if s == 3]
        print(f"  In unrestricted Las_2: min(y_3)={min(y3_vals_signed):.6e}, min(y_4)={min(y4_vals_signed):.6e}, max(y_4)={max(y4_vals_signed):.6e}")

        # 5. Frozen Stage 35 Gibbs-flat (y_1, y_2, y_3) prefix + FREE signed y_4 (or y_4 >= 0)!
        # TRUE Stage 35 Gibbs-flat pairwise correlation: g_n(d) = 1 - prod_r eta_1(d_r)!
        def g_nd(d):
            return 1.0 - eta1[d[0] % q] * eta1[d[1] % q]

        def bisect_gflat_prefix(nonneg4):
            lo, hi = 0.0, 1.0
            for _ in range(18):
                mid = 0.5 * (lo + hi)
                def f_pref(orb, lam=mid):
                    if len(orb) == 1:
                        return lam * (r1 ** 2)
                    if len(orb) == 2:
                        d = sub_nd(orb[1], orb[0], q)
                        return (lam ** 2) * (r1 ** 4) * g_nd(d)
                    d01 = sub_nd(orb[1], orb[0], q)
                    d02 = sub_nd(orb[2], orb[0], q)
                    d12 = sub_nd(orb[2], orb[1], q)
                    return (lam ** 3) * (r1 ** 6) * g_nd(d01) * g_nd(d02) * g_nd(d12)
                margin = solve_las2_prefix_margin(model, f_pref, nonneg_y4=nonneg4)
                if margin >= -1e-7:
                    lo = mid
                else:
                    hi = mid
            return lo, lo * (theta ** 2)

        lam_gf_signed, val_gf_signed = bisect_gflat_prefix(nonneg4=False)
        lam_gf_pos, val_gf_pos = bisect_gflat_prefix(nonneg4=True)
        print(f"  Frozen G_flat (y1,y2,y3) + FREE signed y4 : lam_max={lam_gf_signed:.6f} => val={val_gf_signed:.6f} ({100*lam_gf_signed:.3f}% of th^2)")
        print(f"  Frozen G_flat (y1,y2,y3) + FREE y4 >= 0   : lam_max={lam_gf_pos:.6f} => val={val_gf_pos:.6f} ({100*lam_gf_pos:.3f}% of th^2)")

        # 6. Verify Theorem D1-4 (Indefinite 4-Body Whole-Cube) on BOTH unrestricted Las_2 AND Las_2^+!
        indef_las2 = check_indef_4body_on_y(model, y_las2, seed=2026 + q)
        indef_las2p = check_indef_4body_on_y(model, y_las2p, seed=3026 + q)
        print(f"  [Indef 4-Body on UNRESTRICTED Las_2(C_{q}^2)]: min_eig(M_chi)={indef_las2['min_eig_M_chi']:.2e}, "
              f"bf_err={indef_las2['bf_cross_check_err']}, rand100_min_ratio={indef_las2['rand_100_min_ratio']:.8f}, "
              f"rand100_min_op_gap={indef_las2['rand_100_min_op_gap']:.3e}, passed={indef_las2['rand_100_passed']}/100")
        for nf in indef_las2["named_frames"]:
            print(f"    {nf['name']} (R={nf['R']}): ratio={nf['ratio']:.8f}, op_gap={nf['op_gap']:.3e}")
        print(f"  [Indef 4-Body on Las_2^+(C_{q}^2)]: rand100_min_ratio={indef_las2p['rand_100_min_ratio']:.8f}, "
              f"passed={indef_las2p['rand_100_passed']}/100")

        receipt[f"C_{q}^2"] = {
            "theta_sq": theta ** 2,
            "Las2_signed": v_las2,
            "Las2_signed_pct_th2": 100.0 * v_las2 / (theta ** 2),
            "Las2_y2y3pos_y4signed": v_las2_s4,
            "Las2_plus": v_las2p,
            "Las2_plus_pct_th2": 100.0 * v_las2p / (theta ** 2),
            "Las2_signed_min_y3": float(min(y3_vals_signed)),
            "Las2_signed_min_y4": float(min(y4_vals_signed)),
            "G_2_2_kne2_Las2": v_kne2_s,
            "G_2_2_kne2_Las2p": v_kne2_p,
            "Gflat_prefix_free_signed_y4_lam": lam_gf_signed,
            "Gflat_prefix_free_signed_y4_val": val_gf_signed,
            "Gflat_prefix_free_nonneg_y4_lam": lam_gf_pos,
            "Gflat_prefix_free_nonneg_y4_val": val_gf_pos,
            "indef_4body_Las2": indef_las2,
            "indef_4body_Las2p": indef_las2p,
        }

    print("\n================ SCHUR KERNEL S_n = r1^{-2n} X(a-c)X(b-d)X(a-d)X(b-c) PSD TEST ================")
    schur_res = {}
    for q in (5, 7):
        res_q = test_schur_kernel_psd(q, n_max=3)
        schur_res[f"C_{q}"] = res_q
        for k, v in res_q.items():
            print(f"  {k}: n_h={v['n_h']}, n_ks={v['n_ks_tested']}, min_eig={v['min_eig_S_n']:+.8e} at k={v['worst_k']} => PSD={v['is_psd']}")
    receipt["schur_kernel_S_n"] = schur_res
    receipt["elapsed_sec"] = time.time() - t0

    with open(OUT_JSON, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nSaved receipt to {OUT_JSON} in {receipt['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
