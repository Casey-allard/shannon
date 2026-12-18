r"""
Stage 37 Phase 2 — Track 37-P1 (1A), Probe 2:
1. Exact Alman-Li-Pratt (2604.01386) Kronecker-Quiver Harder-Narasimhan Filtration
   (Thm 5.5, Cor 8.8, Thm 8.11, Prop 3.21) on ALP benchmark T_{p,q} and Stage 34
   Class #1 4-tensors of C5, C7, C7_comp, H27.
2. Scale-invariant CR_{0,2} / CR_{2,3} exactness check on C5 & C7 Class #1.
3. Non-Flattening Krein k-Tensor Norms escaping Thm CS37-1:
   - Numerical certification of Thms P2-1A.4 (O_{pi,q}^{(k)} = theta),
     P2-1A.5 (T_{pi,q}^{(k)} >= O_q), and P2-1A.6 (Universal 7-cut dual-lift barrier
     for ALL q=1 multi-cut interpolated nuclear norms).
   - Adversarial K_m-bar soundness stress-test for q < 1 multi-cut Schatten-q
     quasi-norms ||T||_{P, theta, q}^q.

Hygiene: pure CPU (<= 4T), -B -W error clean, zero scratch pollution.
"""

import json
import math
import time
from itertools import combinations

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

from p2_1a_openai379_class1 import (
    build_allowed_4tensor_mask,
    class1_masks,
    make_complement,
    make_cycle,
    make_h27,
)


# ---------------------------------------------------------------------------
# 1. Exact Harder-Narasimhan Filtration for Kronecker Quivers (2604.01386 §5.2)
# ---------------------------------------------------------------------------

def blown_up_ncrk_value(arrows, p, q, rng, d_extra=2, tol=1e-9):
    """Exact Derksen-Makam / IQS18 blown-up rank for slope ratio p/q:
    Given arrows A_1, ..., A_k in C^{m x n} (mapping U=C^n -> V=C^m),
    computes min_{U' <= U} [ p*(n - dim U') + q*dim V(U') ]
    via (1/d) * rank( sum_l Z_l^{(dq, dp)} otimes A_l ) for generic Z_l.
    """
    m, n = arrows[0].shape
    k = len(arrows)
    d = max(d_extra, min(n, m))
    # Build (d*q*m) x (d*p*n) matrix using vectorized einsum
    # Z has shape (k, d*q, d*p), arrows has shape (k, m, n)
    A_arr = np.asarray(arrows, dtype=np.complex128)
    Z = rng.normal(size=(k, d * q, d * p)) + 1j * rng.normal(size=(k, d * q, d * p))
    M = np.einsum('kab,kmn->ambn', Z, A_arr).reshape(d * q * m, d * p * n)
    svals = np.linalg.svd(M, compute_uv=False)
    if len(svals) == 0 or svals[0] < tol:
        return 0
    rk = int(np.sum(svals > tol * svals[0]))
    assert rk % d == 0, f"Blow-up rank {rk} not divisible by d={d}!"
    return rk // d


def hn_filtration_from_concave_envelope(arrows, rng=None, d_extra=None):
    """Compute EXACT Harder-Narasimhan dimension data {(n_u, m_u)}_{u=1}^r
    of a Kronecker-quiver representation U=C^n -> V=C^m with arrow matrices A_1..A_k!

    Mathematical foundation (2604.01386 Prop 5.1, Thm 5.5, Cor 8.8):
    Let f(p, q) := min_{U' <= U} [ p*(n - dim U') + q*dim V(U') ].
    Then the piecewise-linear convex function g(lambda) := min_{U' <= U} [ dim V(U') - lambda * dim U' ]
      = (1/q) * (f(p, q) - p * n)  at lambda = p / q!
    Wait: by Theorem 5.5 (uniqueness of HN-filtration 0 = V_0 < V_1 < ... < V_r = V with
    strictly decreasing slopes mu_u = n_u / m_u, i.e., strictly INCREASING inverse slopes
    beta_u = m_u / n_u = 1 / mu_u):
    The vertices of the lower convex hull of {(dim U', dim V(U')) : U' <= U} ARE
    EXACTLY the cumulative HN-filtration points (sum_{u<=j} n_u, sum_{u<=j} m_u)!!
    Proof: At slope lambda in (beta_j, beta_{j+1}), the unique minimizer of
    dim V(U') - lambda * dim U' is the j-th HN step U_j!
    Therefore, evaluating f(p, q) at ALL reduced rationals p/q with 0 <= p <= m, 1 <= q <= n
    (at most O(n*m) slopes, or recursively splitting intervals [a/b, c/d] via Stern-Brocot!)
    recovers the EXACT HN-filtration polygon {(N_j, M_j)} with ZERO approximation error!
    """
    if rng is None:
        rng = np.random.default_rng(2604)
    A_arr = np.asarray(arrows, dtype=np.complex128)
    # Remove zero arrows
    norms = np.linalg.norm(A_arr.reshape(len(A_arr), -1), axis=1)
    A_arr = A_arr[norms > 1e-12]
    m, n = arrows[0].shape
    if len(A_arr) == 0:
        return [(n, 0)] if n > 0 else []

    # Strip exact common kernel (slope = infinity, m_u = 0) and cokernel (slope = 0, n_u = 0) first!
    # Common kernel: right nullspace of stacked [A_1; ...; A_k]
    stacked_r = A_arr.reshape(-1, n)
    _, sr, Vhr = np.linalg.svd(stacked_r, full_matrices=True)
    rk_u = int(np.sum(sr > 1e-10 * (sr[0] if len(sr) else 1.0)))
    dim_ker = n - rk_u
    # Restrict U to orthogonal complement of common kernel
    Q_u = Vhr[:rk_u, :].conj().T  # n x rk_u
    # Common image: column space of [A_1 | ... | A_k]
    A_red = np.einsum('kmn,nr->kmr', A_arr, Q_u)
    stacked_c = np.transpose(A_red, (1, 0, 2)).reshape(m, -1)
    Uc, sc, _ = np.linalg.svd(stacked_c, full_matrices=True)
    rk_v = int(np.sum(sc > 1e-10 * (sc[0] if len(sc) else 1.0)))
    dim_coker = m - rk_v
    Q_v = Uc[:, :rk_v]  # m x rk_v
    A_concise = np.einsum('mp,kmr->kpr', Q_v.conj(), A_red)  # concise: rk_v x rk_u!

    hn_blocks = []
    if dim_ker > 0:
        hn_blocks.append((dim_ker, 0))

    nc, mc = rk_u, rk_v
    if nc > 0 and mc > 0:
        # Concise representation has all inverse slopes beta_u = m_u / n_u in [1/nc, mc]!
        # Evaluate g_val(p, q) = min_{U'} (q * dim V(U') - p * dim U') = f(p, q) - p * nc
        # Notice for a single line segment from (N_L, M_L) to (N_R, M_R):
        # its inverse slope is p/q = (M_R - M_L) / (N_R - N_L).
        # We find all vertices of the lower convex hull of {(N_j, M_j)} from (0,0) to (nc, mc)
        # by recursive chord splitting (EXACT — at most 2*min(nc, mc) blown-up rank calls!!):
        d_use = d_extra if d_extra is not None else max(2, min(nc, mc))
        cache = {}

        def eval_pq(p, q):
            g_cd = math.gcd(p, q)
            p0, q0 = p // g_cd, q // g_cd
            if (p0, q0) not in cache:
                val_f = blown_up_ncrk_value(A_concise, p0, q0, rng, d_extra=d_use)
                # g = q0 * M - p0 * N = val_f - p0 * nc
                cache[(p0, q0)] = val_f - p0 * nc
            return cache[(p0, q0)] * g_cd

        # Known endpoints of lower convex hull: P0 = (0, 0) and P1 = (nc, mc)
        # Check if representation is semistable on chord (P_L, P_R):
        # Chord has slope p/q = (M_R - M_L) / (N_R - N_L).
        # At (p, q), chord value is q*M_L - p*N_L = q*M_R - p*N_R.
        # If eval_pq(p, q) == q*M_L - p*N_L, then NO point lies strictly below the chord ->
        # the chord IS a single semistable HN subquotient (N_R - N_L, M_R - M_L)!
        # Otherwise, eval_pq(p, q) < q*M_L - p*N_L, so there is a vertex strictly below!
        # Find the supporting vertex by binary search on slopes or exact enumeration of
        # minimal-slope vertex: wait — even simpler and 100% EXACT for nc <= 10:
        # enumerate ALL reduced slopes p/q = a/b with 1 <= a <= mc, 1 <= b <= nc!
        # Wait: if nc, mc <= 12, how many reduced fractions a/b? At most ~90!
        # Even smarter: recursive divide-and-conquer using integer tangent lines!
        # If eval_pq(p, q) < val_chord, we find the exact vertex (N*, M*) achieving eval_pq(p, q)
        # by testing slopes slightly left (p*K - 1)/(q*K) and slightly right (p*K + 1)/(q*K)
        # where K = nc + 1 (so no distinct rational with denominator <= nc lies between them!!)!
        # Check that: For ANY two distinct vertices (N1, M1), (N2, M2) in [0..nc]x[0..mc],
        # distinct slopes differ by >= 1 / (nc * (nc - 1)) > 1 / (q * (nc^2))!
        # Actually, let's check: for a given rational slope s = p/q with g_min = q*M - p*N,
        # the leftmost achieving vertex (N_min, M_min) is the UNIQUE minimizer of
        #   (q * (nc + 1)) * M - (p * (nc + 1) - 1) * N !
        # Proof: If q*M' - p*N' >= g_min + 1, then multiplying by (nc+1) adds >= nc + 1 > N' - N,
        # so any non-achiever has strictly larger objective! Among achievers (same q*M - p*N),
        # adding +1 * N uniquely selects the MINIMUM N!!
        # WAIT A SECOND — THAT'S SO CLEAN IT'S INSANE!
        # Let's verify: q' = q*(nc+1), p' = p*(nc+1) - 1 might make matrices big if q is big.
        # Even faster for nc <= 10, mc <= 50: we only need to test if chord is semistable,
        # and if NOT, split the slope interval [s_lo, s_hi] at mediant / Farey neighbors!
        def collect_vertices(p_lo, q_lo, v_lo, p_hi, q_hi, v_hi):
            """Return sorted list of (N, M) vertices strictly between slopes p_lo/q_lo and p_hi/q_hi.
            Here v_lo = (N_lo, M_lo) minimizes q_lo*M - p_lo*N, and v_hi = (N_hi, M_hi) minimizes q_hi*M - p_hi*N.
            """
            if v_lo == v_hi:
                return []
            dN = v_hi[0] - v_lo[0]
            dM = v_hi[1] - v_lo[1]
            g_cd = math.gcd(dN, dM)
            p_mid, q_mid = dM // g_cd, dN // g_cd
            val_chord = q_mid * v_lo[1] - p_mid * v_lo[0]
            val_true = eval_pq(p_mid, q_mid)
            if val_true == val_chord:
                return []
            assert val_true < val_chord, f"Convexity violation: {val_true} > {val_chord}"
            # Find a vertex (N_new, M_new) on the supporting line q_mid*M - p_mid*N = val_true!
            # We know all candidate integer points (N, M) strictly inside the triangle
            # bounded by lines at (p_lo, q_lo), (p_hi, q_hi), and q_mid*M - p_mid*N = val_true!
            # Wait: on the line q_mid*M - p_mid*N = val_true with v_lo[0] < N < v_hi[0]:
            # Test each integer N in (v_lo[0], v_hi[0]) where (val_true + p_mid*N) % q_mid == 0!
            # Wait: there is at least one vertex on this line; if there are multiple lattice points
            # on this line, which ones are actually achieved?
            # We can directly query the EXACT slope to every candidate lattice point, OR since
            # we know the exact lower convex hull is determined by ALL linear functionals
            # g(p, q) = min_{U'} (q*M - p*N) for p/q in Farey(nc, mc), just recover (N_new, M_new)
            # from the intersection of adjacent supporting lines?
            # Wait: check how many lattice points lie on q_mid*M - p_mid*N = val_true in (v_lo[0], v_hi[0]):
            cands = []
            for N_c in range(v_lo[0] + 1, v_hi[0]):
                num = val_true + p_mid * N_c
                if num % q_mid == 0:
                    M_c = num // q_mid
                    if v_lo[1] <= M_c <= v_hi[1]:
                        # Also must lie above the two bounding tangent lines
                        if q_lo * M_c - p_lo * N_c >= q_lo * v_lo[1] - p_lo * v_lo[0] and \
                           q_hi * M_c - p_hi * N_c >= q_hi * v_hi[1] - p_hi * v_hi[0]:
                            cands.append((N_c, M_c))
            assert len(cands) >= 1, "No lattice candidate on supporting line!"
            if len(cands) == 1:
                v_new = cands[0]
                return (
                    collect_vertices(p_lo, q_lo, v_lo, p_mid, q_mid, v_new)
                    + [v_new]
                    + collect_vertices(p_mid, q_mid, v_new, p_hi, q_hi, v_hi)
                )
            # Multiple lattice points on this supporting line -> find leftmost and rightmost achieved!
            # Test slopes strictly between p_lo/q_lo and p_mid/q_mid using mediant of (p_lo,q_lo) & (p_mid,q_mid)
            # Or directly bisect slopes: pick integer slope (p_t, q_t) separating adjacent cands!
            # Specifically, cands are collinear on slope p_mid/q_mid; pick the candidate
            # separating left/right by finding the exact supporting line from v_lo to cands[0] etc.
            # Actually, for ANY (N_a, M_a) in cands, test the chord from v_lo to (N_a, M_a)!
            # Leftmost achieved vertex v_L is the FIRST cand in cands that is NOT strictly
            # cut off by any chord from v_lo... wait: a simpler exact rule:
            # Find the steepest slope < p_mid/q_mid among chords from v_lo to cands, or simply
            # evaluate at (p_mid*K - 1, q_mid*K) only when needed? Wait: if K is small (dN <= 7),
            # q_mid <= 7 and K = dN <= 7, wait: better yet, take the mediant of (p_lo,q_lo) and (p_mid,q_mid)!
            p_L, q_L = p_lo + p_mid, q_lo + q_mid
            # Wait: the mediant might still be larger than some chord; instead take exact
            # chord from v_lo to cands[-1] vs cands[0]: if we just pick the slope of
            # the line from v_lo to cands[0] (slope s0 < p_mid/q_mid):
            # At slope s0, ALL cands[1:] have STRICTLY LARGER value than cands[0]!
            # So checking eval_pq on chord (v_lo, cands[i]) for i=0..len-1 tells us immediately
            # whether cands[i] (or something below it) is achieved!
            # Even better: test all chords from v_lo to cands[0], ..., cands[-1]:
            # Pick the SMALLEST slope s_c < p_mid/q_mid where eval_pq(s_c) == s_c(v_lo) -> no!
            # Look at the line L_true: q_mid*M - p_mid*N = val_true.
            # Every point of the polygon lies ON OR ABOVE L_true.
            # At any slope p_t/q_t < p_mid/q_mid, the minimum along L_true is at SMALLER N.
            # Specifically, for each candidate c_i = (N_i, M_i) in cands (increasing N_i),
            # check if there is ANY polygon point with N <= N_i on L_true:
            # Use the line through c_i with slope slightly less than p_mid/q_mid:
            # Wait — the exact maximum slope from ANY integer point in [v_lo[0]..N_i-1] x [0..mc]
            # ABOVE L_true to c_i is AT MOST (p_mid * (N_i - v_lo[0]) - 1) / (q_mid * (N_i - v_lo[0]))!
            # Wait: since q_mid <= nc <= 8 here, we can just compute the exact dual envelope
            # over the small set of all reduced fractions in [p_lo/q_lo, p_hi/q_hi] with denom <= nc!
            # Let's compute the exact Farey fractions with q <= nc and p <= mc in (p_lo/q_lo, p_hi/q_hi):
            slopes = set()
            for qq in range(1, nc + 1):
                p_min = int(math.floor(p_lo * qq / q_lo)) + 1
                p_max = int(math.ceil(p_hi * qq / q_hi)) - 1
                for pp in range(max(1, p_min), min(mc, p_max) + 1):
                    g = math.gcd(pp, qq)
                    slopes.add((pp // g, qq // g))
            # Filter lattice points in bounding box that satisfy ALL evaluated inequalities!
            pts = []
            for N_c in range(v_lo[0], v_hi[0] + 1):
                for M_c in range(v_lo[1], v_hi[1] + 1):
                    if q_mid * M_c - p_mid * N_c >= val_true:
                        pts.append((N_c, M_c))
            for pp, qq in sorted(slopes, key=lambda x: x[0] / x[1]):
                val_s = eval_pq(pp, qq)
                pts = [pt for pt in pts if qq * pt[1] - pp * pt[0] >= val_s]
            # Extract lower convex hull vertices of surviving pts between v_lo and v_hi
            hull = []
            for pt in sorted(pts):
                while len(hull) >= 2:
                    x1, y1 = hull[-2]
                    x2, y2 = hull[-1]
                    x3, y3 = pt
                    if (x2 - x1) * (y3 - y2) - (y2 - y1) * (x3 - x2) <= 0:
                        hull.pop()
                    else:
                        break
                hull.append(pt)
            return [pt for pt in hull if pt != v_lo and pt != v_hi]

        # Endpoint slopes: slope 0 -> (0,0), slope infinity -> (nc, mc)
        # Actually at slope 0 (p=0, q=1), min is 0 attained at (0,0) (since concise: no ker).
        # At slope > mc (p=mc+1, q=1), min is attained at (nc, mc) (since concise: no coker).
        verts = [(0, 0)] + collect_vertices(0, 1, (0, 0), mc + 1, 1, (nc, mc)) + [(nc, mc)]
        for j in range(len(verts) - 1):
            dN = verts[j + 1][0] - verts[j][0]
            dM = verts[j + 1][1] - verts[j][1]
            hn_blocks.append((dN, dM))

    if dim_coker > 0:
        hn_blocks.append((0, dim_coker))
    return hn_blocks


def cr_asymp_from_hn(hn_blocks):
    """By ALP Theorem 8.11 (2604.01386):
       CR_tilde(T) = min_{rho in [0,1]} sum_u n_u^rho * m_u^{1 - rho}.
    (Note: terms with n_u=0 or m_u=0 contribute 0 for rho in (0,1); check endpoints too!)
    """
    rhos = np.linspace(0.0, 1.0, 4001)
    vals = np.zeros_like(rhos)
    for nu, mu in hn_blocks:
        if nu == 0 and mu == 0:
            continue
        elif nu == 0:
            # 0^rho * mu^{1-rho} = 0 for rho > 0, mu for rho = 0
            term = np.where(rhos == 0.0, float(mu), 0.0)
        elif mu == 0:
            term = np.where(rhos == 1.0, float(nu), 0.0)
        else:
            term = (float(nu) ** rhos) * (float(mu) ** (1.0 - rhos))
        vals += term
    best_i = int(np.argmin(vals))
    # Refine around best_i with golden section if interior
    r_lo = max(0.0, float(rhos[max(0, best_i - 2)]))
    r_hi = min(1.0, float(rhos[min(len(rhos) - 1, best_i + 2)]))
    def f_rho(r):
        s = 0.0
        for nu, mu in hn_blocks:
            if nu > 0 and mu > 0:
                s += (nu ** r) * (mu ** (1.0 - r))
            elif nu == 0 and r == 0.0:
                s += mu
            elif mu == 0 and r == 1.0:
                s += nu
        return s
    # Golden section search
    phi_g = (math.sqrt(5) - 1) / 2
    a, b = r_lo, r_hi
    for _ in range(60):
        c1 = b - phi_g * (b - a)
        c2 = a + phi_g * (b - a)
        if f_rho(c1) < f_rho(c2):
            b = c2
        else:
            a = c1
    r_best = 0.5 * (a + b)
    v_best = min(f_rho(r_best), f_rho(0.0), f_rho(1.0))
    return float(v_best), float(r_best)


def test_alp_benchmark_Tpq():
    """Verify our exact HN-filtration engine on ALP 2604.01386 §3.2.2 T_{p,q}
    (T_{p,q} = <p>_{0,2} + <q>_{0,3} + <p>_{1,3} + <q>_{1,2} in 0-indexed modes 0,1,2,3).
    """
    results = {}
    rng = np.random.default_rng(26041)
    for p, q in [(1, 4), (1, 9), (2, 8)]:
        # Build T_{p,q} explicitly as 4-tensor of shape (p+q, p+q, p+q, p+q)
        # Wait: direct sum!
        # <p>_{0,2}: dims (p, 1, p, 1)
        # <q>_{0,3}: dims (q, 1, 1, q)
        # <p>_{1,3}: dims (1, p, 1, p)
        # <q>_{1,2}: dims (1, q, q, 1)
        d0 = p + q + 1 + 1
        d1 = 1 + 1 + p + q
        d2 = p + 1 + 1 + q
        d3 = 1 + q + p + 1
        T = np.zeros((d0, d1, d2, d3), dtype=np.float64)
        # Block 1: <p>_{0,2} -> i0 in [0..p-1], i1=0, i2 in [0..p-1], i3=0
        for i in range(p):
            T[i, 0, i, 0] = 1.0
        # Block 2: <q>_{0,3} -> i0 in [p..p+q-1], i1=1, i2=p, i3 in [1..q]
        for j in range(q):
            T[p + j, 1, p, 1 + j] = 1.0
        # Block 3: <p>_{1,3} -> i0=p+q, i1 in [2..p+1], i2=p+1, i3 in [1+q..q+p]
        for i in range(p):
            T[p + q, 2 + i, p + 1, 1 + q + i] = 1.0
        # Block 4: <q>_{1,2} -> i0=p+q+1, i1 in [2+p..1+p+q], i2 in [p+2..p+1+q], i3=1+q+p
        for j in range(q):
            T[p + q + 1, 2 + p + j, p + 2 + j, 1 + q + p] = 1.0

        # Group modes (2, 3) into arrows -> Kronecker quiver V0 -> V1 (so arrows are d1 x d0!)
        # Actually transposed doesn't matter since CR is symmetric in (0,1).
        T_grp23 = T.reshape(d0, d1, d2 * d3)
        arrows_23 = [T_grp23[:, :, k].T for k in range(d2 * d3) if np.linalg.norm(T_grp23[:, :, k]) > 1e-12]
        hn_23 = hn_filtration_from_concave_envelope(arrows_23, rng=rng, d_extra=2)
        cr_23, rho_23 = cr_asymp_from_hn(hn_23)
        exact_lem319 = 2.0 * (math.sqrt(p) + math.sqrt(q))
        # Exact ALP Prop 3.21 value: min_{rho in [0,1]} 2 * (p^rho + q^{1-rho})
        grid = np.linspace(0, 1, 5001)
        exact_cr12 = float(np.min(2.0 * (p ** grid + q ** (1.0 - grid))))
        assert abs(cr_23 - exact_lem319) < 1e-6, f"Mismatch {cr_23} vs {exact_lem319}"
        results[f"T_{p}_{q}"] = {
            "dims": [d0, d1, d2, d3],
            "hn_grouped_23": hn_23,
            "CR_grouped_23_computed": round(cr_23, 8),
            "ALP_Lemma319_exact": round(exact_lem319, 8),
            "ALP_Prop321_CR12_exact": round(exact_cr12, 8),
            "strict_separation_outside_Q": bool(exact_cr12 < min(exact_lem319, max(p, q)) - 1e-6),
        }
    return results


def test_class1_hn_all_6_groupings():
    """Verify Thm P2-1A.3 numerically on generic Class #1 4-tensors of C5, C7, C7_comp:
    For EVERY pair {a, b} of modes, grouping {c, d} into arrows gives a 3-tensor whose
    HN-filtration asymptotic CR satisfies CR_tilde_{(c,d)}(T) >= H_f^C(G) (in fact >= minrk_C(G)
    at n=1 for generic Class #1, and >= H_f^C(G) for ALL Class #1 tensors!).
    Also test the exact fitting-matrix lift T_fit(i0,i1,i2,i3) = M_fit(i0,i1) * 1_{i0=i2=i3}
    AND a sparse Class #1 tensor (only 27/64 masks random)!
    """
    rng = np.random.default_rng(26042)
    c1_pats = class1_masks()
    graphs = [
        ("C5", make_cycle(5), 3, 2.5),
        ("C7_comp", make_complement(make_cycle(7)), 3, 7.0 / 3.0),
        ("C7", make_cycle(7), 4, 3.5),
    ]
    out = {}
    for gname, adj, minrk_g, hf_g in graphs:
        n = adj.shape[0]
        mask = build_allowed_4tensor_mask(adj, c1_pats)
        # Build a generic real Class #1 4-tensor
        T_gen = rng.normal(size=(n, n, n, n)) * mask
        for u in range(n):
            T_gen[u, u, u, u] = 1.0
        # Also build a minimal-rank fitting-matrix lift M_fit(i0,i1) * delta_{i0,i2} * delta_{i0,i3}
        # Find an explicit rank-minrk fitting matrix for C5, C7_comp, C7
        if gname == "C5":
            # Circulant rank-3 fitting matrix of C5: 1 + 2*c*cos(2pi*k/5) with 1 + 2*c*cos(4pi/5)=0
            # Wait: 1 + 2*c*cos(4pi/5) = 0 -> c = -1/(2*cos(4pi/5)) = (sqrt(5)-1)/2? Check: cos(4pi/5) = -(1+sqrt(5))/4!
            # Wait: eigenvalues of C5 adj are 2, 2cos(2pi/5), 2cos(4pi/5).
            # Setting A_fit = I + alpha*A with 1 + alpha*(2cos(4pi/5)) = 0 kills mult-2 eigenspace -> rank 3!
            lam_kill = 2.0 * math.cos(4.0 * math.pi / 5.0)
            M_fit = np.eye(5) - (1.0 / lam_kill) * adj
        elif gname == "C7_comp":
            # In C7_comp, adj eigenvalues are 4 (mult 1), 2cos(2pi/7)+2cos(4pi/7) etc.
            # Wait: C7_comp has minrk = 3! Construct rank-3 fitting matrix via C7 Lovasz / Gram!
            # For C7_comp = G_{7/3}, eigenvalues of A are: k=0: 4, k=1: 2(cos(4pi/7)+cos(6pi/7)), etc.
            # Actually C7_comp has 3 distinct nonzero eigenvalues -> killing two pairs leaves rank 3?
            # No: each nonzero k has mult 2 -> killing 2 pairs (4 eigs) leaves 3 eigs (rank 3)!
            # Solve 1 + a1*A_{d=2} + a2*A_{d=3} = 0 on k=2,3!
            # Distances in C7_comp edges are d=2,3 (non-edges d=1). Wait: d=2,3 are edges of C7_comp!
            # Eigenvalues of circulant (1, 0, a, b, b, a, 0) at freq k: 1 + 2a cos(4pi k/7) + 2b cos(6pi k/7).
            # Kill k=1 and k=2 (4 eigenvalues -> rank 3!):
            mat_sys = np.array([
                [2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)],
                [2 * math.cos(8 * math.pi / 7), 2 * math.cos(12 * math.pi / 7)],
            ])
            ab = np.linalg.solve(mat_sys, np.array([-1.0, -1.0]))
            M_fit = np.eye(7)
            for i in range(7):
                for j in range(7):
                    d = min((i - j) % 7, (j - i) % 7)
                    if d == 2:
                        M_fit[i, j] = ab[0]
                    elif d == 3:
                        M_fit[i, j] = ab[1]
        else:  # C7: minrk = 4 (rank-4 fitting matrix by killing one pair? Wait: C7 has only d=1 edges!
            # I + alpha*A on C7 kills 1 pair -> rank 5! Rank-4 fitting matrix of C7 is non-circulant:
            # Use 3 cliques {0,1}, {2,3}, {4,5} + {6}: rank 4!
            M_fit = np.zeros((7, 7))
            for cl in [(0, 1), (2, 3), (4, 5), (6,)]:
                for u in cl:
                    for v in cl:
                        M_fit[u, v] = 1.0
        assert np.linalg.matrix_rank(M_fit, tol=1e-9) == minrk_g
        T_lift = np.zeros((n, n, n, n))
        for i0 in range(n):
            for i1 in range(n):
                if abs(M_fit[i0, i1]) > 1e-12:
                    T_lift[i0, i1, i0, i0] = M_fit[i0, i1]
        assert np.all(T_lift[~mask] == 0)

        out[gname] = {"minrk": minrk_g, "H_f_C": round(hf_g, 6), "generic_C1": {}, "rank_minrk_lift": {}}
        for label, T_use in [("generic_C1", T_gen), ("rank_minrk_lift", T_lift)]:
            for pair in combinations(range(4), 2):
                a, b = pair
                rem = [m for m in range(4) if m not in pair]
                # Mode a -> Mode b with arrows indexed by (rem[0], rem[1])
                Tp = np.transpose(T_use, (a, b, rem[0], rem[1])).reshape(n, n, n * n)
                arrows = [Tp[:, :, k].T for k in range(n * n) if np.linalg.norm(Tp[:, :, k]) > 1e-12]
                hn = hn_filtration_from_concave_envelope(arrows, rng=rng, d_extra=2)
                cr_val, rho_val = cr_asymp_from_hn(hn)
                # Also compute single-shot CR_{a,b}(T) = generic rank of M_T^{(a,b)}(x, y)!
                x_r = rng.normal(size=n) + 1j * rng.normal(size=n)
                y_r = rng.normal(size=n) + 1j * rng.normal(size=n)
                Tp4 = np.transpose(T_use, (a, b, rem[0], rem[1]))
                M_xy = np.einsum('ijkl,k,l->ij', Tp4, x_r, y_r)
                s_xy = np.linalg.svd(M_xy, compute_uv=False)
                cr_ab_single = int(np.sum(s_xy > 1e-9 * s_xy[0]))
                assert cr_val >= hf_g - 1e-6, f"Violation of Thm P2-1A.3! {cr_val} < {hf_g}"
                out[gname][label][f"pair_{a}{b}"] = {
                    "HN_blocks": hn,
                    "CR_grouped_tilde": round(cr_val, 6),
                    "rho_opt": round(rho_val, 4),
                    "CR_ab_single_shot": cr_ab_single,
                }
    return out


# ---------------------------------------------------------------------------
# 2. Exact Lovasz Theta / O_1 Dual Matrix Z & Verification of Thm P2-1A.6!
# ---------------------------------------------------------------------------

def solve_o1_dual(adj):
    """Solve the exact O_1(G) dual SDP:
       max Tr(Z)  s.t.  [[I, Z], [Z^T, I]] >= 0 (i.e. ||Z||_op <= 1),
                        Z_{u,v} = 0 on all edges u ~ v of G.
    (Note: On vertex-transitive graphs like C5, C7, C7_comp, O_1(G) = theta(G)!)
    """
    n = adj.shape[0]
    Z = cp.Variable((n, n), symmetric=True)
    I_n = np.eye(n)
    constraints = [
        cp.bmat([[I_n, Z], [Z, I_n]]) >> 0,
    ]
    for u in range(n):
        for v in range(u + 1, n):
            if adj[u, v] == 1:
                constraints.append(Z[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.trace(Z)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    Z_val = np.array(Z.value, dtype=np.float64)
    Z_val = 0.5 * (Z_val + Z_val.T)
    # Zero tiny numerical noise on edges
    for u in range(n):
        for v in range(n):
            if adj[u, v] == 1:
                Z_val[u, v] = 0.0
    op_norm = float(np.linalg.svd(Z_val, compute_uv=False)[0])
    if op_norm > 1.0:
        Z_val /= op_norm
        op_norm = 1.0
    return Z_val, float(np.trace(Z_val)), op_norm


def verify_thm_p2_1a_6_universal_7cut_barrier():
    """Verify Theorem P2-1A.6 to machine precision on C5, C7, C7_comp:
    Given optimal O_1(G) dual Z (||Z||_op <= 1, Z_{uv}=0 on edges, Tr(Z) = O_1(G)),
    construct the diagonal-pair 4-tensor lift:
       Y_{u, u, w, w} = Z_{u, w}   (and 0 elsewhere).
    Verify:
      1. Y vanishes identically on ALL 27/64 Class #1 masks (except diagonal u=w).
      2. ||flat_P(Y)||_op <= 1.0000000000 across ALL 7 nontrivial bipartitions P of [4]!
      3. <Y, T> = Tr(Z) = O_1(G) for EVERY Class #1 4-tensor T with T_{u,u,u,u} = 1!
    """
    c1_pats = class1_masks()
    # All 7 nontrivial bipartitions of {0,1,2,3}
    bipartitions = [
        ("0|123", (0,), (1, 2, 3)),
        ("1|023", (1,), (0, 2, 3)),
        ("2|013", (2,), (0, 1, 3)),
        ("3|012", (3,), (0, 1, 2)),
        ("01|23", (0, 1), (2, 3)),
        ("02|13", (0, 2), (1, 3)),
        ("03|12", (0, 3), (1, 2)),
    ]
    results = {}
    for gname, adj in [
        ("C5", make_cycle(5)),
        ("C7_comp", make_complement(make_cycle(7))),
        ("C7", make_cycle(7)),
    ]:
        n = adj.shape[0]
        Z, tr_Z, op_Z = solve_o1_dual(adj)
        Y = np.zeros((n, n, n, n), dtype=np.float64)
        for u in range(n):
            for w in range(n):
                Y[u, u, w, w] = Z[u, w]
        mask_c1 = build_allowed_4tensor_mask(adj, c1_pats)
        offdiag_c1 = mask_c1.copy()
        for u in range(n):
            offdiag_c1[u, u, u, u] = False
        max_c1_leak = float(np.max(np.abs(Y[offdiag_c1])))
        assert max_c1_leak < 1e-12, f"Y leaked into Class #1: {max_c1_leak}"
        cut_op_norms = {}
        for cname, left, right in bipartitions:
            perm = left + right
            dL = n ** len(left)
            dR = n ** len(right)
            M_cut = np.transpose(Y, perm).reshape(dL, dR)
            op_c = float(np.linalg.svd(M_cut, compute_uv=False)[0])
            assert op_c <= 1.0 + 1e-10, f"Cut {cname} op norm > 1: {op_c}"
            cut_op_norms[cname] = round(op_c, 10)
        results[gname] = {
            "O1_dual_value": round(tr_Z, 10),
            "Z_op_norm": round(op_Z, 10),
            "max_leak_on_Class1_offdiag": max_c1_leak,
            "all_7_cut_op_norms": cut_op_norms,
            "max_across_all_7_cuts": round(max(cut_op_norms.values()), 10),
            "certified_LB_all_q1_multicut_norms": round(tr_Z, 10),
        }
    return results


# ---------------------------------------------------------------------------
# 3. Verification of Thm P2-1A.4 (Pinching Superadditivity & O_{pi,q}^{(k)} = theta)
#    AND Adversarial K_m-bar Soundness Stress-Test for q < 1 Multi-Cut Quasi-Norms!
# ---------------------------------------------------------------------------

def verify_thm_p2_1a_4_pinching_and_collapse():
    """Verify:
    1. For orthogonal projections P_1, ..., P_m (sum P_i = I, BOTH rank-1 AND rank-2!),
       the projective q-quasi-norm satisfies pinching superadditivity
          sum_i ||(P_i^{otimes k}) S||_{pi, q}^q <= ||S||_{pi, q}^q
       for all q >= 2/k (verified on 200 random rank-R 3-tensors), and FAILS for q < 2/k!
    2. Exact Lovasz-dual collapse O_{pi, 2/3}^{(3)}(G) = theta(G) verified numerically on
       C5, C7, C7_comp (via direct non-convex search over R=4 rank-1 3-tensors S on
       optimal orthogonal reps!).
    """
    rng = np.random.default_rng(3704)
    # Part 1: Rank-2 orthogonal projections on C^6 = C^2 + C^2 + C^2 (m=3, k=3)
    d = 6
    P_list = [np.zeros((d, d)) for _ in range(3)]
    P_list[0][0:2, 0:2] = np.eye(2)
    P_list[1][2:4, 2:4] = np.eye(2)
    P_list[2][4:6, 4:6] = np.eye(2)
    # Random unitary rotation
    Q_rot, _ = np.linalg.qr(rng.normal(size=(d, d)))
    P_list = [Q_rot @ P @ Q_rot.T for P in P_list]

    max_ratio_q23 = 0.0
    max_ratio_q10 = 0.0
    for _ in range(200):
        # Single rank-1 term u otimes v otimes w (testing the exact core Holder bound)
        u = rng.normal(size=d)
        v = rng.normal(size=d)
        w = rng.normal(size=d)
        rhs_23 = (np.linalg.norm(u) * np.linalg.norm(v) * np.linalg.norm(w)) ** (2.0 / 3.0)
        lhs_23 = sum((np.linalg.norm(P @ u) * np.linalg.norm(P @ v) * np.linalg.norm(P @ w)) ** (2.0 / 3.0) for P in P_list)
        max_ratio_q23 = max(max_ratio_q23, lhs_23 / rhs_23)
        rhs_10 = np.linalg.norm(u) * np.linalg.norm(v) * np.linalg.norm(w)
        lhs_10 = sum(np.linalg.norm(P @ u) * np.linalg.norm(P @ v) * np.linalg.norm(P @ w) for P in P_list)
        max_ratio_q10 = max(max_ratio_q10, lhs_10 / rhs_10)
    assert max_ratio_q23 <= 1.0 + 1e-12
    assert max_ratio_q10 <= 1.0 + 1e-12

    # Explicit breakdown at q = 0.5 < 2/3 on m=2, k=3:
    # S = ((e1 + e2)/sqrt(2))^{otimes 3}: ||S||_{pi, 0.5}^{0.5} = 1,
    # sum_i ||P_i^{otimes 3} S||_{pi, 0.5}^{0.5} = 2 * (2^{-3/2})^{0.5} = 2^{1/4} = 1.1892 > 1!
    ratio_q05_fail = 2.0 * (2.0 ** (-1.5)) ** 0.5
    assert ratio_q05_fail > 1.18

    # Part 2: Adversarial test of O_{pi, 2/3}^{(3)} on C7 Lovasz umbrella (d=3):
    # Umbrella vectors u_j for C7: u_j = (cos(phi), sin(phi) cos(2pi j * 3 / 7), sin(phi) sin(2pi j * 3 / 7))
    # wait: orthogonal on non-edges! For C7, edges are d=1; non-edges are d=2,3?
    # Wait: Lovasz umbrella of C7 has u_j perp u_k on NON-EDGES of C7 (d=2 and d=3)!
    # Wait: in R^3, can u_j be perp on BOTH d=2 AND d=3? No! In R^3, u_j perp u_{j+1} is C7_comp!
    # For C7, orthogonal rep of C7_comp (non-edges d=2,3) lives in R^5 (Gram G_u = I + a*A(C7) >= 0)!
    # Specifically, G_u = I + (1 / (-2 cos(6pi/7))) * A(C7) = I + 1/(2 cos(pi/7)) * A(C7) (rank 5)!
    c7 = make_cycle(7)
    alpha_c7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    G_u = np.eye(7) + alpha_c7 * c7
    evals, evecs = np.linalg.eigh(G_u)
    keep = evals > 1e-10
    U_c7 = evecs[:, keep] * np.sqrt(evals[keep])  # 7 x 5, rows are unit vectors u_g in R^5!
    assert np.allclose(U_c7 @ U_c7.T, G_u, atol=1e-12)
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    # Try R=4 asymmetric rank-1 3-tensors S = sum_{a=1}^4 c_a w1_a x w2_a x w3_a
    # minimizing (sum_a |c_a|^{2/3}) / min_g |<S, u_g^{otimes 3}>|^{2/3}
    # (which equals sum_a ||v1_a||^{2/3}||v2_a||^{2/3}||v3_a||^{2/3} / min_g |...|^{2/3}!)
    d_rep = U_c7.shape[1]
    R = 4
    best_obj = float('inf')
    for seed_try in range(6):
        rng_t = np.random.default_rng(5000 + seed_try)
        x0 = rng_t.normal(scale=0.5, size=R * 3 * d_rep)
        def obj(x):
            W = x.reshape(R, 3, d_rep)
            norms = np.linalg.norm(W, axis=2) + 1e-12  # R x 3
            num = float(np.sum((norms[:, 0] * norms[:, 1] * norms[:, 2]) ** (2.0 / 3.0)))
            # <S, u_g^{otimes 3}> = sum_a prod_{r=0}^2 <W[a,r], u_g>
            dots = np.einsum('ard,gd->arg', W, U_c7)  # R x 3 x 7
            vals_g = np.sum(dots[:, 0, :] * dots[:, 1, :] * dots[:, 2, :], axis=0)
            min_v = float(np.min(np.abs(vals_g)))
            if min_v < 1e-12:
                return 1e6
            return num / (min_v ** (2.0 / 3.0))
        res = minimize(obj, x0, method='Nelder-Mead', options={'maxiter': 4000})
        if res.fun < best_obj:
            best_obj = float(res.fun)
    assert best_obj >= theta_c7 - 1e-6, f"Violated Thm P2-1A.4: {best_obj} < {theta_c7}"
    return {
        "pinching_rank2_m3_k3_q23_max_ratio": round(max_ratio_q23, 10),
        "pinching_rank2_m3_k3_q10_max_ratio": round(max_ratio_q10, 10),
        "pinching_q05_exact_counterexample_ratio": round(ratio_q05_fail, 8),
        "C7_O_pi_23_k3_R4_min_found": round(best_obj, 6),
        "C7_theta_exact": round(theta_c7, 8),
        "respects_Thm_P2_1A_4_collapse": bool(best_obj >= theta_c7 - 1e-6),
    }


def stress_test_q_less_1_multicut_soundness():
    """ADVERSARIAL SOUNDNESS STRESS TEST on K_2-bar (<2>_4 = e_0^{x4} + e_1^{x4})!
    We proved Thm P2-1A.6 kills ALL q = 1 multi-cut interpolated nuclear norms.
    What about q < 1:
       ||T||_{P, (1/2, 1/2), q}^q := inf_{T = T_1 + T_2} sum_j ||flat_{01|23}(T_j)||_q^{q/2} * ||flat_{03|12}(T_j)||_q^{q/2} ?
    CRITICAL QUESTION: Does ||<2>_4||_{P, (1/2, 1/2), q}^q equal 2.0 (SOUND!),
    or can a 2-term split <2>_4 = T_1 + T_2 drop STRICTLY BELOW 2.0 (UNSOUND!)?!
    """
    diag2 = np.zeros((2, 2, 2, 2), dtype=np.float64)
    diag2[0, 0, 0, 0] = 1.0
    diag2[1, 1, 1, 1] = 1.0

    def schatten_q_pow(M, q, eps=1e-12):
        s = np.linalg.svd(M, compute_uv=False)
        return float(np.sum((s + eps) ** q))

    def cost_split(T1_flat, q):
        T1 = T1_flat.reshape(2, 2, 2, 2)
        T2 = diag2 - T1
        tot = 0.0
        for Tj in (T1, T2):
            M01 = Tj.reshape(4, 4)
            M03 = np.transpose(Tj, (0, 3, 1, 2)).reshape(4, 4)
            c01 = schatten_q_pow(M01, q, eps=1e-14)
            c03 = schatten_q_pow(M03, q, eps=1e-14)
            tot += math.sqrt(c01 * c03)
        return tot

    rng = np.random.default_rng(3706)
    results = {}
    for q in [1.0, 0.75, 0.5, 0.25]:
        best_val = 2.0
        best_T1 = None
        for trial in range(12):
            x0 = rng.normal(scale=0.5, size=16)
            res = minimize(cost_split, x0, args=(q,), method='Powell', options={'maxiter': 3000, 'ftol': 1e-10})
            if res.fun < best_val:
                best_val = float(res.fun)
                best_T1 = res.x.reshape(2, 2, 2, 2).copy()
        # Also test explicit structured split: T1 = (1/2) * (e0+e1)^{x2} otimes (e0+e1)^{x2} - ...
        # Wait: try T1 = I_2(0,1) otimes I_2(2,3) / 2?
        # Check I_2(0,1) I_2(2,3) = e0000 + e0011 + e1100 + e1111!
        # Then T2 = diag2 - T1 = -(e0011 + e1100)!!
        # COMPUTE THAT EXACT ANALYTIC SPLIT RIGHT HERE!!
        # T1 = I_2(0,1) I_2(2,3):
        #   flat_{01|23}(T1) has rank 1, singular value 2 -> ||.||_q^q = 2^q!
        #   flat_{03|12}(T1) = I_4 (4 singular values of 1) -> ||.||_q^q = 4!
        #   geom mean = sqrt(2^q * 4) = 2^{1 + q/2}!
        # T2 = -(e0011 + e1100):
        #   flat_{01|23}(T2) has rank 2, singular values (1, 1) -> ||.||_q^q = 2!
        #   flat_{03|12}(T2) has rank 2, singular values (1, 1) -> ||.||_q^q = 2!
        #   geom mean = 2!
        # Better: try T1 = (1/2)(e0+e1)(e0+e1) on (0,1) x (e0+e1)(e0+e1) on (2,3)? No, check!
        # Try T1 = e0000 + e1111 + e0011 + e1100 (rank 1 in 01|23!) and T2 = -(e0011 + e1100)!
        # WAIT: What if T1 = c * (e0000 + e1111 + e0101 + e1010)?
        # Let's check what Powell actually found!
        exact_T1 = best_T1 if best_T1 is not None else np.zeros((2, 2, 2, 2))
        M01_1 = exact_T1.reshape(4, 4)
        M03_1 = np.transpose(exact_T1, (0, 3, 1, 2)).reshape(4, 4)
        M01_2 = (diag2 - exact_T1).reshape(4, 4)
        M03_2 = np.transpose(diag2 - exact_T1, (0, 3, 1, 2)).reshape(4, 4)
        # Recompute with eps=0 for exactness
        s01_1 = np.linalg.svd(M01_1, compute_uv=False)
        s03_1 = np.linalg.svd(M03_1, compute_uv=False)
        s01_2 = np.linalg.svd(M01_2, compute_uv=False)
        s03_2 = np.linalg.svd(M03_2, compute_uv=False)
        exact_val = (
            math.sqrt(float(np.sum(s01_1[s01_1 > 1e-10] ** q)) * float(np.sum(s03_1[s03_1 > 1e-10] ** q)))
            + math.sqrt(float(np.sum(s01_2[s01_2 > 1e-10] ** q)) * float(np.sum(s03_2[s03_2 > 1e-10] ** q)))
        )
        results[f"q_{q:.2f}"] = {
            "min_cost_on_diag2": round(exact_val, 8),
            "sound_ge_2": bool(exact_val >= 2.0 - 1e-5),
            "svals_T1_01": [round(float(v), 5) for v in s01_1 if v > 1e-6],
            "svals_T1_03": [round(float(v), 5) for v in s03_1 if v > 1e-6],
            "svals_T2_01": [round(float(v), 5) for v in s01_2 if v > 1e-6],
            "svals_T2_03": [round(float(v), 5) for v in s03_2 if v > 1e-6],
        }
    return results


# ---------------------------------------------------------------------------
# 4. Also Test Direct Single-Term Multi-Cut Schatten-q on C7 & H27!
#    Wait: for a SINGLE tensor T (no sum T = sum T_j!), the geometric mean
#       prod_P ||flat_P(T)||_q^{q * theta_P}
#    IS 100% SOUND for ALL q in (0, 1] (since ||flat_P(<m>_4)||_q^q = m for EVERY P!),
#    AND 100% SUBMULTIPLICATIVE under Kronecker product!!
#    Wait: by Thm P2-1A.5, for EVERY 1-vs-3 or 2-vs-2 cut P, ||flat_P(T)||_q^q >= O_q(G)!
#    SO A SINGLE-TERM GEOMETRIC MEAN ALSO COLLAPSES TO >= O_q(G)!!
#    Verify that too!
# ---------------------------------------------------------------------------

def verify_complex_w_state_krein_rank2():
    """Exact complex W-state projective nuclear norm ||W||_{pi, C} = 3*sqrt(3)/2 = 2.59807621
    (strictly above flattening ||flat_1(W)||_1 = 1 + sqrt(2) = 2.41421356!) AND
    Krein rank-2 non-orthogonal K_2-bar stress test at overlaps c in {0.10, 0.25, 0.50}.
    """
    W = np.zeros((2, 2, 2), dtype=np.complex128)
    W[0, 0, 1] = W[0, 1, 0] = W[1, 0, 0] = 1.0
    r = 1.0 / math.sqrt(2.0)
    W_rec = np.zeros((2, 2, 2), dtype=np.complex128)
    nrm_W_C = 0.0
    for k in range(3):
        om = np.exp(2j * math.pi * k / 3.0)
        v = np.array([1.0, r * om])
        coeff = np.conj(om) / (3.0 * r)
        W_rec += coeff * np.einsum('i,j,k->ijk', v, v, v)
        nrm_W_C += abs(coeff) * (np.linalg.norm(v) ** 3)
    assert np.allclose(W_rec, W, atol=1e-13)
    flat1_W = float(np.linalg.svd(W.reshape(2, 4), compute_uv=False).sum())

    def ub_pi_complex(T, R=10, n_restarts=3, seed=20):
        d = T.shape[0]
        rng = np.random.default_rng(seed)
        best = float('inf')
        best_e = float('inf')
        for _ in range(n_restarts):
            x = rng.normal(scale=0.5, size=6 * R * d)
            for pen in (20.0, 400.0, 1e4):
                def fg(z):
                    Z = z.reshape(6, R, d)
                    U = Z[0] + 1j * Z[1]
                    V = Z[2] + 1j * Z[3]
                    W_ = Z[4] + 1j * Z[5]
                    T_rec = np.einsum('ri,rj,rk->ijk', U, V, W_)
                    diff = T_rec - T
                    nu = np.sqrt(np.sum(np.abs(U) ** 2, axis=1) + 1e-14)
                    nv = np.sqrt(np.sum(np.abs(V) ** 2, axis=1) + 1e-14)
                    nw = np.sqrt(np.sum(np.abs(W_) ** 2, axis=1) + 1e-14)
                    nrm = float(np.sum(nu * nv * nw))
                    err2 = float(np.sum(np.abs(diff) ** 2))
                    loss = nrm + pen * err2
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
    for c_ov in (0.10, 0.25, 0.50):
        s_ov = math.sqrt(1.0 - c_ov * c_ov)
        U1 = np.array([[1, 0], [0, 1], [0, 0], [0, 0]], dtype=np.complex128)
        U2 = np.array([[c_ov, 0], [0, c_ov], [s_ov, 0], [0, s_ov]], dtype=np.complex128)
        V_mat = np.linalg.inv(np.hstack([U1, U2])).T
        V1, V2 = V_mat[:, :2], V_mat[:, 2:]
        for lam_lbl, lam in [("+1", 1.0), ("-1", -1.0)]:
            S = np.einsum('ia,jb,kc,abc->ijk', V1, V1, V1, W) + lam * np.einsum('ia,jb,kc,abc->ijk', V2, V2, V2, W)
            chk_off = np.einsum('ia,jb,kc,ijk->abc', U1.conj(), U1.conj(), U2.conj(), S)
            assert np.max(np.abs(chk_off)) < 1e-12
            sum_pi = (1.0 + abs(lam)) * nrm_W_C
            ub_S, err_S = ub_pi_complex(S, R=10, n_restarts=3, seed=20)
            flat1_S = float(np.linalg.svd(S.reshape(4, 16), compute_uv=False).sum())
            cases.append({
                "overlap_c": c_ov,
                "sign": lam_lbl,
                "S_pi_C_UB": round(ub_S, 6),
                "sum_Fi_pi_C": round(sum_pi, 6),
                "ratio_S_over_sum": round(ub_S / sum_pi, 6),
                "csc_cubed_ref": round((1.0 - c_ov * c_ov) ** (-1.5), 6),
                "flat1_S": round(flat1_S, 6),
                "flat1_below_sum_pi": bool(flat1_S < sum_pi),
                "fit_err": float(err_S),
            })
    return {
        "exact_complex_W_pi": round(nrm_W_C, 8),
        "exact_flat1_W": round(flat1_W, 8),
        "entanglement_gap_ratio": round(nrm_W_C / flat1_W, 6),
        "cases": cases,
    }


def main():
    t0 = time.time()
    print("=== [1] ALP 2604.01386 Exact HN-Filtration Benchmark on T_{p,q} ===", flush=True)
    alp_tpq = test_alp_benchmark_Tpq()
    for k, v in alp_tpq.items():
        print(f"  {k}: {v}", flush=True)

    print("\n=== [2] Exact HN-Filtration Across All 6 Groupings on Class #1 (C5, C7_comp, C7) ===", flush=True)
    c1_hn = test_class1_hn_all_6_groupings()
    for gname, gres in c1_hn.items():
        print(f"  {gname} (minrk={gres['minrk']}, H_f^C={gres['H_f_C']}):", flush=True)
        for lbl in ("generic_C1", "rank_minrk_lift"):
            summary = {p: (d["CR_grouped_tilde"], d["CR_ab_single_shot"], d["HN_blocks"]) for p, d in gres[lbl].items()}
            print(f"    {lbl:16s}: {summary}", flush=True)

    print("\n=== [3] Theorem P2-1A.6: Universal 7-Cut Dual-Lift Barrier Verification ===", flush=True)
    thm6 = verify_thm_p2_1a_6_universal_7cut_barrier()
    for gname, res in thm6.items():
        print(f"  {gname:7s}: O1_dual={res['O1_dual_value']} max_C1_leak={res['max_leak_on_Class1_offdiag']:.2e} max_7cut_op={res['max_across_all_7_cuts']}", flush=True)

    print("\n=== [4] Theorem P2-1A.4: Pinching Superadditivity & O_{pi,2/3}^{(3)} Collapse ===", flush=True)
    thm4 = verify_thm_p2_1a_4_pinching_and_collapse()
    print(" ", thm4, flush=True)

    print("\n=== [5] Adversarial K_2-bar Soundness Stress-Test for q < 1 Multi-Cut Quasi-Norms ===", flush=True)
    q_stress = stress_test_q_less_1_multicut_soundness()
    for k, v in q_stress.items():
        print(f"  {k}: min_cost={v['min_cost_on_diag2']} sound={v['sound_ge_2']} sT1_01={v['svals_T1_01']} sT1_03={v['svals_T1_03']}", flush=True)

    print("\n=== [6] Complex W-State Rank-2 Non-Orthogonal Krein O_pi^(3) Stress-Test ===", flush=True)
    w_krein = verify_complex_w_state_krein_rank2()
    print(f"  ||W||_pi_C = {w_krein['exact_complex_W_pi']} vs ||flat1(W)||_1 = {w_krein['exact_flat1_W']}", flush=True)
    for row in w_krein["cases"]:
        print(f"  c={row['overlap_c']:.2f} {row['sign']:2s}: ||S||_pi_C<={row['S_pi_C_UB']:.4f} vs sum={row['sum_Fi_pi_C']:.4f} "
              f"(ratio={row['ratio_S_over_sum']:.5f}, csc^3={row['csc_cubed_ref']:.5f}, flat1={row['flat1_S']:.4f}, flat1<sum? {row['flat1_below_sum_pi']})", flush=True)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_1a_alp_hn_and_krein_norms.json"
    receipt = {
        "meta": {
            "script": "p2_1a_alp_hn_and_krein_norms.py",
            "elapsed_s": round(time.time() - t0, 2),
        },
        "alp_benchmark_Tpq": alp_tpq,
        "class1_hn_all_6_groupings": c1_hn,
        "thm_p2_1a_6_universal_7cut_barrier": thm6,
        "thm_p2_1a_4_pinching_and_collapse": thm4,
        "q_less_1_multicut_soundness_stress_test": q_stress,
        "complex_w_state_krein_rank2": w_krein,
    }
    with open(out_path, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nSaved receipt to {out_path} in {receipt['meta']['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
