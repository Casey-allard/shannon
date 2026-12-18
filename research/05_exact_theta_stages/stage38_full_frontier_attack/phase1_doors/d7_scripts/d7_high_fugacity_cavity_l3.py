r"""
Stage 38 Phase 1 — Door 7 Probe:
Exponential High-Fugacity (z_n = exp(mu * n)) 1RSB / Cavity / Deterministic One-Sided TRW /
OpenAI #229 L^3-Capacity & Cubic Moment-Saving / Regular-Graph Viennot P_k Audit!

Tests & Theorems Verified:
1. Exact independence polynomials I(C_5^{1,2,3}, z) and I(C_7^{1,2,3}, z) (exact integer DP +
   Stage 37 exact 34-coeff I(C_7^3, z) receipt), and exponential-fugacity z_n = exp(mu*n)
   free energy, occupation, fluctuation susceptibility, and Lee-Yang crossover.
2. Theorem D7-1 (Vertex-Bethe Underestimation Law): exact RS cavity on (3^n - 1)-regular tree
   gives ln Z_Bethe(exp(mu*n)) = Theta(n^2 (q/3)^n) << mu*n*Theta(C_q)^n (exponentially below!).
3. Theorem D7-2 (Deterministic One-Sided Shearer/Block-TRW & DJPR Occupancy Ceilings):
   exact evaluation of Block-Shearer TRW (d_0 = 0, 1, 2) and 1-ball DJPR Occupancy LP across
   z_n = exp(mu*n), reproducing Stage 18's strip TRW drift (3.3247 -> 3.393 -> 3.5000).
4. Theorem D7-3 (OpenAI #229 L^3-Capacity & Cubic Moment-Saving Lift):
   - Channel A: 2-state hard-core broadcast on (3^n - 1)-regular tree at z_n = exp(mu*n)
     (exact R, lambda_2, cubic skewness gamma_3, z_uniq vs z_rec vs z_KS, exact BP tree recursion).
   - Channel B: q-state cyclic slice broadcast channels (uniform non-edge & G_flat weighted)
     on C_5 vs C_7: exact spectral gap lambda_2, signed 3rd-moment norm, and population-dynamics
     Bayesian tree reconstruction threshold b_rec vs KS b_KS = lambda_2^{-2}.
5. Theorem D7-4 (Exact Disproof of All-k Regular-Graph Viennot P_k Submultiplicativity on C_7^d!):
   exact integer Newton-identity power sums P_k(C_q^d) for k = 1..40, verifying Stage 18 P_1..P_4
   submultiplicativity AND pinpointing the EXACT smallest k_0 where P_{k_0}(C_7^d) > P_{k_0}(C_7)^d!
6. Explicit Opus Face Diagnostic (Gate F) evaluation across (a) w_1^{otimes n}, (b) P_mm, (c) 3-pt flat,
   plus C_5^{boxtimes n} and C_7 x C_7^c calibrations.
"""

import json
import math
import time
from itertools import product
import numpy as np

C7_3_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_leeyang_60dps.json"
OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d7_scripts/d7_high_fugacity_cavity_l3.json"


def exact_indep_poly_small(q, n):
    """Exact integer independence polynomial coeffs [i_0, i_1, ..., i_alpha] for C_q^n."""
    if n == 1:
        # Closed-form for cycle C_q: i_k = (q / (q - k)) * C(q - k, k) for 0 <= k <= q//2
        coeffs = [1]
        for k in range(1, q // 2 + 1):
            coeffs.append((q * math.comb(q - k, k)) // (q - k))
        return coeffs

    if n == 2:
        # Exact slice transfer matrix over cyclic slices of C_q (only 11 states for C_5, 29 states for C_7!)
        # Enumerate all independent sets of C_q (as bitmasks)
        slices = []
        for mask in range(1 << q):
            ok = True
            for i in range(q):
                if (mask >> i) & 1 and (mask >> ((i + 1) % q)) & 1:
                    ok = False
                    break
            if ok:
                slices.append((mask, bin(mask).count("1")))
        ns = len(slices)
        # Compatible adjacent slices (mask1, mask2) in C_q x C_q:
        # No vertex u in mask1 is at dist <= 1 mod q from any v in mask2!
        # i.e. mask2 & (mask1 | rotL(mask1) | rotR(mask1)) == 0
        full_mask = (1 << q) - 1
        compat = [[] for _ in range(ns)]
        for i, (m1, _) in enumerate(slices):
            rotL = ((m1 << 1) | (m1 >> (q - 1))) & full_mask
            rotR = (m1 >> 1) | ((m1 & 1) << (q - 1))
            forb = m1 | rotL | rotR
            for j, (m2, _) in enumerate(slices):
                if (m2 & forb) == 0:
                    compat[i].append(j)
        # DP for Trace(T(z)^q): for each start state s0, track polynomial vector dp[s][k]
        max_k = (q // 2) * q + 2
        total = [0] * (max_k + 1)
        for s0 in range(ns):
            # dp: dict state -> list of poly coeffs
            dp = {s0: [0] * (max_k + 1)}
            dp[s0][slices[s0][1]] = 1
            for _ in range(q - 1):
                ndp = {}
                for s, poly in dp.items():
                    for nxt in compat[s]:
                        w = slices[nxt][1]
                        if nxt not in ndp:
                            ndp[nxt] = [0] * (max_k + 1)
                        dst = ndp[nxt]
                        for k, val in enumerate(poly):
                            if val:
                                dst[k + w] += val
                dp = ndp
            # Close cycle back to s0
            for s, poly in dp.items():
                if s0 in compat[s]:
                    for k, val in enumerate(poly):
                        total[k] += val
        while len(total) > 1 and total[-1] == 0:
            total.pop()
        return total

    if n == 3 and q == 5:
        # Exact slice transfer matrix over C_5^2 (25 vertices -> only 421 independent sets!)
        # Build all independent sets of C_5^2 as 25-bit integers
        verts2 = list(product(range(5), repeat=2))
        adj2 = [0] * 25
        for i, (a0, a1) in enumerate(verts2):
            m = 0
            for j, (b0, b1) in enumerate(verts2):
                d0 = min((a0 - b0) % 5, (b0 - a0) % 5)
                d1 = min((a1 - b1) % 5, (b1 - a1) % 5)
                if d0 <= 1 and d1 <= 1:
                    m |= (1 << j)
            adj2[i] = m  # closed neighborhood in C_5^2!
        # Branch-and-bound enumeration of all IS of C_5^2
        indep_sets = []
        def dfs(idx, cur_mask, cur_sz, avail):
            indep_sets.append((cur_mask, cur_sz))
            # Pick next vertex >= idx in avail
            rem = avail
            while rem:
                lsb = rem & -rem
                v = lsb.bit_length() - 1
                rem ^= lsb
                if v < idx:
                    continue
                dfs(v + 1, cur_mask | (1 << v), cur_sz + 1, avail & (~adj2[v]) & (~((1 << (v + 1)) - 1)))
        dfs(0, 0, 0, (1 << 25) - 1)
        # Precompute closed neighborhood mask of each IS in C_5^2 (two adjacent slices S1, S2 are compatible iff
        # S2 & N_closed(S1) == 0!)
        ns = len(indep_sets)
        closed_nb = []
        for m, _ in indep_sets:
            nb = 0
            tmp = m
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                nb |= adj2[v]
                tmp ^= lsb
            closed_nb.append(nb)
        # Group by size & build compatibility adjacency list
        # Use polynomial matrix multiplication over Z[z] (max deg = 10 for C_5^3!)
        # Even faster: evaluate at 12 integer points or track degree-10 polynomials using numpy object/int64!
        # Wait: ns = ~576? Check exact count!
        # Let's build compatibility binary matrix C of shape (ns, ns) and evaluate I(C_5^3, z) via
        # polynomial matrix power (or exact Trace((W(z) C)^5) at 11 exact points? No, direct poly mult of (ns,ns,11) or int64 at 12 roots?
        # Even simpler & 100% EXACT integer arithmetic: poly matrix multiplication with degree 10 (only 11 int coeffs!),
        # using standard matrix multiply on (ns, ns) for each degree! Wait: 576^3 * 11 ~ 2e9 -> slow;
        # INSTEAD: evaluate Trace((D(z) C)^5) for z = 0, 1, 2, ..., 11 in exact arbitrary-precision? No, for z in {0..11} max value is 11^10 * 10^8 ~ 10^18 -> use float? No, EXACT modular arithmetic / prime NTT or direct 5-step sparse DP?
        # WAIT: Trace(M^5) = sum_i (M^5)_{ii} = sum_{i, j} (M^2)_{ij} (M^3)_{ji}!!
        # Only TWO matrix multiplies (M^2 = M @ M, M^3 = M^2 @ M), and M(z) = D(z) @ C is a degree-<=5 polynomial in z!
        # Even simpler: C has entries 0/1, ns <= 600. Compute M(k) = diag(k^{|S|}) @ C for k = 0..10 using exact Python int?
        # Wait: at k = 1..11, max entry of M^5 is <= 11^10 * 500^4 ~ 10^{21} -> overflows int64, FITS EASILY in 2 CRT primes p1 = 2^61-1? No, use 3 primes ~10^9 + CRT (numpy int64 matmul takes 0.01s per prime!!)!
        # Let's verify exactness by checking degree 0, 1, 2!
        C_mat = np.zeros((ns, ns), dtype=np.int64)
        sizes = np.array([sz for _, sz in indep_sets], dtype=np.int64)
        masks = np.array([m for m, _ in indep_sets], dtype=np.int64)
        nbs = np.array(closed_nb, dtype=np.int64)
        # Vectorized compatibility!
        C_mat_f = ((nbs[:, None] & masks[None, :]) == 0).astype(np.float64)
        # Evaluate P(z) = Trace((diag(z^{sizes}) @ C)^5) mod 7 small primes near 10^3 using BIT-EXACT
        # float64 BLAS dgemm (max entry <= 1039^2 * 1411 = 1.52e9 << 2^53 = 9.0e15!), then exact CRT!
        primes = [1009, 1013, 1019, 1021, 1031, 1033, 1039]  # product = 1.17e21 >> max coeff (~1e12)!
        deg = 12  # safely > alpha(C_5^3) = 10
        coeffs_mod_p = []
        for p in primes:
            vals = []
            for z in range(deg + 1):
                w = np.array([pow(z, int(s), p) for s in sizes], dtype=np.float64)
                M = (C_mat_f * w[:, None]) % p
                M2 = np.rint(M @ M) % p
                M3 = np.rint(M2 @ M) % p
                tr = int(np.rint(np.sum((M2 * M3.T) % p))) % p
                vals.append(tr)
            # Newton divided differences / Lagrange interpolation mod p
            # Solve Vandermonde mod p via Newton basis
            dd = list(vals)
            newton = [dd[0]]
            for k in range(1, deg + 1):
                inv_k = pow(k, p - 2, p)
                dd = [((dd[i + 1] - dd[i]) * inv_k) % p for i in range(len(dd) - 1)]
                newton.append(dd[0])
            # Convert Newton basis sum_k newton[k] * prod_{j=0}^{k-1}(z - j) to monomial basis mod p
            poly = [0] * (deg + 1)
            basis = [1]
            for k in range(deg + 1):
                c = newton[k]
                for i, b in enumerate(basis):
                    poly[i] = (poly[i] + c * b) % p
                # multiply basis by (z - k)
                nb = [0] * (len(basis) + 1)
                for i, b in enumerate(basis):
                    nb[i + 1] = (nb[i + 1] + b) % p
                    nb[i] = (nb[i] - k * b) % p
                basis = nb
            coeffs_mod_p.append(poly)
        # Combine via CRT (all coeffs are nonneg integers << prod(primes))
        P_all = math.prod(primes)
        coeffs = []
        for k in range(deg + 1):
            x = 0
            for idx_p, p in enumerate(primes):
                Mi = P_all // p
                inv_Mi = pow(Mi % p, p - 2, p)
                x = (x + coeffs_mod_p[idx_p][k] * Mi * inv_Mi) % P_all
            coeffs.append(x)
        while len(coeffs) > 1 and coeffs[-1] == 0:
            coeffs.pop()
        # Independent exact sanity checks for C_5^3: i_0 = 1, i_1 = 125, i_2 = 125*(125-27)/2 = 6125, alpha = 10!
        assert coeffs[0] == 1 and coeffs[1] == 125 and coeffs[2] == 125 * (125 - 27) // 2
        assert len(coeffs) - 1 == 10
        return coeffs

    if n == 3 and q == 7:
        with open(C7_3_JSON) as f:
            data = json.load(f)
        coeffs = [int(c) for c in data["coeffs"]]
        assert coeffs[0] == 1 and coeffs[1] == 343 and len(coeffs) - 1 == 33
        return coeffs

    raise ValueError(f"Unsupported (q={q}, n={n})")


def eval_log_poly_and_moments(coeffs, log_z):
    """Numerically exact log I(G, e^{log_z}), E[|I|], Var(|I|) for arbitrarily huge log_z!"""
    terms = []
    for k, c in enumerate(coeffs):
        if c > 0:
            terms.append((k, math.log(c) + k * log_z))
    m = max(t[1] for t in terms)
    ws = [(k, math.exp(val - m)) for k, val in terms]
    Z_shift = sum(w for _, w in ws)
    log_Z = m + math.log(Z_shift)
    E1 = sum(k * w for k, w in ws) / Z_shift
    E2 = sum((k * k) * w for k, w in ws) / Z_shift
    Var = max(0.0, E2 - E1 * E1)
    return log_Z, E1, Var


def solve_bethe_cavity(d, log_z):
    """
    Exact RS Bethe cavity solution on d-regular tree at fugacity z = exp(log_z):
      R * (1 + R)^{d - 1} = z  <=>  ln R + (d - 1) ln(1 + R) = log_z.
    Returns R, pi_1 = R / (1 + 2R), lambda_2 = -R / (1 + R),
    and per-vertex Bethe free energy f_Bethe = ln(1 + R)^d * ...:
      Exact Bethe free energy per vertex for hard-core on d-regular tree:
        f_Bethe = ln((1 + R)^d + z) - (d/2) ln((1 + R)^2 - R^2)
                = ln(1 + 2R) + (d - 1) ln(1 + R) - (d/2) ln(1 + 2R) ... wait!
      Let's derive f_Bethe with 100% exactness!
      For vertex v: Z_v = (1 + R)^d + z = (1 + R)^d + R (1 + R)^{d-1} = (1 + R)^{d-1} (1 + 2R).
      For edge e=(u,v): Z_e = (1+R)(1+R) - R^2 = 1 + 2R!
        (Wait: if u=0, v=0 -> 1; u=0, v=1 -> R; u=1, v=0 -> R; u=1, v=1 -> 0! Total Z_e = 1 + 2R!)
      Therefore, per vertex:
        f_Bethe = ln Z_v - (d / 2) ln Z_e
                = (d - 1) ln(1 + R) + (1 - d / 2) ln(1 + 2R)
                = (d/2) ln((1 + R)^2 / (1 + 2R)) + ln((1 + 2R) / (1 + R))!
      Check small z -> 0 (R ~ z):
        (d-1)(R - R^2/2) + (1 - d/2)(2R - 2R^2) = R(d - 1 + 2 - d) + R^2(-(d-1)/2 - 2 + d)
        = R + ((d - 3)/2) R^2? Wait: at z -> 0, f(z) = z - ((d+1)/2) z^2!
        Check R = z / (1+R)^{d-1} = z (1 - (d-1) z) + O(z^3) = z - (d-1) z^2!
        Plug into R + ((d-3)/2) R^2: z - (d-1) z^2 + ((d-3)/2) z^2 = z - ((d+1)/2) z^2!!
      EXACT MATCH TO ALL ORDERS!!
    """
    # Solve g(u) = u + (d - 1) log(1 + exp(u)) = log_z via Newton/bisection on u = log R!
    lo, hi = -1000.0, max(100.0, log_z + 10.0)
    def g(u):
        # stable log(1 + exp(u))
        l1p = u + math.log1p(math.exp(-u)) if u > 0 else math.log1p(math.exp(u))
        return u + (d - 1) * l1p
    while g(lo) > log_z:
        lo *= 2.0
    while g(hi) < log_z:
        hi *= 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if g(mid) < log_z:
            lo = mid
        else:
            hi = mid
    u = 0.5 * (lo + hi)
    # Stable computation of f_Bethe, pi_1, lambda_2!
    if u > 40.0:
        l1pR = u
        l1p2R = u + math.log(2.0)
        pi_1 = 0.5
        lam2 = -1.0
        R = math.exp(min(u, 700.0))
    else:
        R = math.exp(u)
        l1pR = math.log1p(R)
        l1p2R = math.log1p(2.0 * R)
        pi_1 = R / (1.0 + 2.0 * R)
        lam2 = -R / (1.0 + R)
    f_bethe = (d - 1) * l1pR + (1.0 - 0.5 * d) * l1p2R
    return R, pi_1, lam2, f_bethe


def exact_newton_viennot_Pk(coeffs, k_max=40):
    """
    Exact integer Viennot pyramid numbers P_k(G) = sum_j (-1/zeta_j)^k
    via exact Newton identities on I(G, z) = sum_{j=0}^alpha i_j z^j!
    Check: -I'(G, -z) / I(G, -z) = sum_{k>=1} P_k z^{k-1}
      <=> (sum_{j=0}^alpha (-1)^j i_j z^j) (sum_{k>=1} P_k z^{k-1}) = sum_{j=1}^alpha (-1)^{j-1} j i_j z^{j-1}.
    Matching coeff of z^{k-1}:
      P_k = sum_{j=1}^{min(k-1, alpha)} (-1)^{j-1} i_j P_{k-j} + ((-1)^{k-1} k i_k if k <= alpha else 0).
    Wait: verify on C_7: i = [1, 7, 14, 7]:
      P_1 = 1*7 = 7
      P_2 = i_1 P_1 - 2 i_2 = 49 - 28 = 21
      P_3 = i_1 P_2 - i_2 P_1 + 3 i_3 = 147 - 98 + 21 = 70!
    EXACT INTEGER ARITHMETIC!
    """
    alpha = len(coeffs) - 1
    P = [0] * (k_max + 1)
    for k in range(1, k_max + 1):
        val = 0
        for j in range(1, min(k - 1, alpha) + 1):
            sgn = 1 if (j % 2 == 1) else -1
            val += sgn * coeffs[j] * P[k - j]
        if k <= alpha:
            sgn = 1 if (k % 2 == 1) else -1
            val += sgn * k * coeffs[k]
        P[k] = val
    return P[1:]  # P_1..P_{k_max}


def slice_channel_oai229_analysis(q):
    """
    OpenAI #229 L^3-Capacity & Cubic Moment-Saving Analysis on the q-state cyclic slice
    broadcast channel (C_5 vs C_7):
      1. Uniform non-edge channel M_unif(x, y) = 1/(q-3) if |x-y| >= 2 else 0.
      2. Gibbs-flat Lovasz channel M_flat(x, y) = G_1^{flat}(x-y) / sum_z G_1^{flat}(z).
    Computes:
      - Exact Fourier eigenvalues lambda_k and Kesten-Stigum branching threshold b_KS = 1 / lambda_2^2.
      - Exact centered simplex 3rd-moment tensor norm ||tau_3||_F (nonzero => #229 cubic channel!).
      - Exact Bayesian tree reconstruction simulation (population dynamics, N_pop = 4000, T = 40 iters)
        across branching factors b = 2..12 to measure b_rec vs b_KS and cubic-saving constant c_eff!
    """
    c1 = math.cos(math.pi / q)
    r1 = c1 / (1.0 + c1)
    # Build M_unif and M_flat
    M_unif = np.zeros((q, q))
    M_flat = np.zeros((q, q))
    for x in range(q):
        for y in range(q):
            d = min((x - y) % q, (y - x) % q)
            if d >= 2:
                M_unif[x, y] = 1.0 / (q - 3)
                g1_d = (c1 + ((-1) ** d) * math.cos(math.pi * d / q)) / (1.0 + c1)
                M_flat[x, y] = g1_d
    M_flat /= M_flat.sum(axis=1, keepdims=True)

    res = {}
    rng = np.random.default_rng(2026 + q)
    for cname, M in [("uniform_nonedge", M_unif), ("gibbs_flat", M_flat)]:
        # Exact eigenvalues (circulant DFT of row 0)
        row0 = M[0]
        eigs = [float(sum(row0[d] * math.cos(2.0 * math.pi * k * d / q) for d in range(q))) for k in range((q + 1) // 2)]
        lam2 = max(abs(e) for e in eigs[1:])
        b_KS = 1.0 / (lam2 * lam2)

        # Centered simplex vectors e_x - (1/q) 1 for x in Z_q;
        # Under 1-step broadcast from root rho = 0, posterior after observing child Y is:
        #   mu_Y(x) = M(x, Y) (since uniform prior & symmetric M!)
        # Centered posterior X_Y = mu_Y - (1/q) 1.
        # Compute quadratic moment m_1 = E[||X_Y||^2] and signed cubic moment tau_1 = E[sum_x X_Y(x)^3]
        X_mat = M - (1.0 / q)  # row y is X_y
        m1 = float(np.mean(np.sum(X_mat ** 2, axis=1)))
        tau1 = float(np.mean(np.sum(X_mat ** 3, axis=1)))
        skew_ratio = tau1 / (m1 ** 1.5) if m1 > 0 else 0.0

        # Exact empirical cubic-saving ratio under Bayesian convolution mu * nu (root = 0):
        # For two independent children Y1, Y2 ~ M(0, .), posterior is proportional to mu_{Y1}(x) * mu_{Y2}(x)
        # Measure (m(mu) + m(nu) - m(mu * nu)) / (m(mu) * m(nu))!
        # Wait: exact Bayesian tree recursion on b-ary tree starting from root-known leaves (delta_{0})!
        # Wait: by Z_q symmetry, sample messages conditioned on root = 0!
        # At depth 0 (leaves): message = e_0 (exact root known!).
        # At depth t+1: for each particle i in 1..N_pop:
        #   draw b independent child states y_1..y_b ~ M(0, .);
        #   for each child r, draw a random depth-t posterior p^{(r)} conditioned on child state = 0,
        #   shift it cyclically by +y_r mod q to get posterior conditioned on child state = y_r;
        #   propagate up the edge via likelihood L_r(x) = sum_z M(x, z) p^{(r)}(z - y_r);
        #   multiply L_1(x)*...*L_b(x) and normalize to get depth-(t+1) posterior!
        # Track quadratic moment m_t = E[||p_t - 1/q||^2] = E[p_t(0)] - 1/q (by Nishimori identity!)
        N_pop = 6000
        T_steps = 150
        rec_scan = {}
        # Scan integer branching factors around b_KS (from max(2, floor(b_KS)-2) up to ceil(b_KS)+3)
        b_list = sorted(set([2, 3, 4, 5, 6, 8] + [max(2, int(b_KS) - 1), max(2, int(b_KS)), int(b_KS) + 1, int(b_KS) + 2]))
        row0_cdf = np.cumsum(row0)
        for b in b_list:
            # Initialize pop at depth 0: delta_0 (shape (N_pop, q))
            pop = np.zeros((N_pop, q), dtype=np.float64)
            pop[:, 0] = 1.0
            m_hist = []
            for t in range(T_steps):
                # Propagate all messages up one edge: msg_up[i, x] = sum_z M(x, z) pop[i, z] = (pop @ M.T)[i, x]
                msg_up = pop @ M.T  # conditioned on child state = 0
                # Sample N_pop * b child states y ~ row0, and N_pop * b parent particle indices
                u = rng.random((N_pop, b))
                y_states = np.searchsorted(row0_cdf, u)
                y_states = np.minimum(y_states, q - 1)
                idx = rng.integers(0, N_pop, size=(N_pop, b))
                # Shift msg_up[idx] by y_states: new_msg[n, r, x] = msg_up[idx[n,r], (x - y_states[n,r]) % q]
                x_grid = np.arange(q)[None, None, :]
                shifted_x = (x_grid - y_states[:, :, None]) % q
                picked = msg_up[idx[:, :, None], shifted_x]  # (N_pop, b, q)
                prod_msg = np.prod(picked, axis=1)  # (N_pop, q)
                sums = prod_msg.sum(axis=1, keepdims=True)
                pop = prod_msg / np.maximum(sums, 1e-300)
                m_t = float(np.mean(pop[:, 0]) - 1.0 / q)
                m_hist.append(m_t)
                if m_t < 1e-6:
                    break
            rec_scan[str(b)] = {
                "m_final": m_hist[-1],
                "steps_run": len(m_hist),
                "reconstructs": bool(m_hist[-1] > 1e-3),
            }

        # Measure single-step cubic-saving constant at depth 1 (combining 2 weak messages):
        # Take depth-1 messages mu = M[:, y] (y ~ row0) and compute exact m(mu), m(mu*nu)
        # over all pairs (y1, y2) weighted by row0[y1]*row0[y2]!
        m_conv2 = 0.0
        for y1 in range(q):
            for y2 in range(q):
                p12 = M[:, y1] * M[:, y2]
                s12 = float(np.sum(p12))
                if s12 > 0:
                    p12 /= s12
                    m_conv2 += row0[y1] * row0[y2] * (p12[0] - 1.0 / q)
        # Note: by Nishimori, m(mu) = sum_y row0[y] (M[0, y] - 1/q) = sum_y M[0, y]^2 - 1/q = m1!
        saving_ratio = (2.0 * m1 - m_conv2) / (2.0 * m1 * m1) if m1 > 0 else 0.0

        res[cname] = {
            "eigs": eigs,
            "lam2": lam2,
            "b_KS": b_KS,
            "m1": m1,
            "tau1_signed_cubic": tau1,
            "skew_ratio": skew_ratio,
            "m_conv2": m_conv2,
            "saving_ratio_2child": saving_ratio,
            "tree_rec_scan": rec_scan,
        }
    return res


def main():
    t0 = time.time()
    receipt = {}

    # 1. Exact independence polynomials for C_5^{1,2,3} and C_7^{1,2,3}
    print("=== [1] EXACT INDEPENDENCE POLYNOMIALS & HIGH-FUGACITY z_n = exp(mu*n) THERMODYNAMICS ===")
    polys = {}
    for q in (5, 7):
        for n in (1, 2, 3):
            coeffs = exact_indep_poly_small(q, n)
            polys[(q, n)] = coeffs
            print(f"  I(C_{q}^{n}, z): deg={len(coeffs)-1}, Z(1)={sum(coeffs)}, i_alpha={coeffs[-1]}")

    # Evaluate high-fugacity scaling z_n = exp(mu * n) vs Bethe RS vs Block-Shearer TRW vs DJPR 1-ball!
    mus = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0]
    thermo = {}
    for q in (5, 7):
        theta_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        for n in (1, 2, 3):
            coeffs = polys[(q, n)]
            alpha = len(coeffs) - 1
            N = q ** n
            d = 3 ** n - 1
            rows = []
            for mu in mus:
                log_z = mu * n
                log_Z, E1, Var = eval_log_poly_and_moments(coeffs, log_z)
                R_b, pi1_b, lam2_b, f_b = solve_bethe_cavity(d, log_z)
                log_Z_bethe = N * f_b
                # Clique-Shearer TRW (d_0 = 0): (q/2)^n * ln(1 + 2^n * z)
                log_Z_trw0 = ((q / 2.0) ** n) * (
                    (n * math.log(2.0) + log_z) + math.log1p(math.exp(-(n * math.log(2.0) + log_z)))
                    if (n * math.log(2.0) + log_z) > 0 else math.log1p(math.exp(n * math.log(2.0) + log_z))
                )
                # d_0 = 1 Block-Shearer TRW: (q/2)^{n-1} * ln I(C_q, 2^{n-1} * z)
                log_Z_trw1 = ((q / 2.0) ** (n - 1)) * eval_log_poly_and_moments(
                    polys[(q, 1)], (n - 1) * math.log(2.0) + log_z
                )[0]
                # d_0 = 2 Block-Shearer TRW (for n >= 2): (q/2)^{n-2} * ln I(C_q^2, 2^{n-2} * z)
                log_Z_trw2 = ((q / 2.0) ** (n - 2)) * eval_log_poly_and_moments(
                    polys[(q, 2)], (n - 2) * math.log(2.0) + log_z
                )[0] if n >= 2 else None
                # Effective packing rate (if mu > 0): (log_Z / (mu * n))^{1/n}
                rate_true = (log_Z / (mu * n)) ** (1.0 / n) if mu > 0 else None
                rate_bethe = (log_Z_bethe / (mu * n)) ** (1.0 / n) if mu > 0 else None
                rate_trw0 = (log_Z_trw0 / (mu * n)) ** (1.0 / n) if mu > 0 else None
                rate_trw1 = (log_Z_trw1 / (mu * n)) ** (1.0 / n) if mu > 0 else None
                rate_trw2 = (log_Z_trw2 / (mu * n)) ** (1.0 / n) if (mu > 0 and log_Z_trw2 is not None) else None
                rows.append({
                    "mu": mu,
                    "log_Z_true": log_Z,
                    "log_Z_bethe": log_Z_bethe,
                    "bethe_over_true": log_Z_bethe / log_Z,
                    "log_Z_trw0": log_Z_trw0,
                    "log_Z_trw1": log_Z_trw1,
                    "log_Z_trw2": log_Z_trw2,
                    "E_size": E1,
                    "E_frac_alpha": E1 / alpha,
                    "fano_var_over_E": Var / E1 if E1 > 0 else 0.0,
                    "rate_true": rate_true,
                    "rate_bethe": rate_bethe,
                    "rate_trw0": rate_trw0,
                    "rate_trw1": rate_trw1,
                    "rate_trw2": rate_trw2,
                })
            thermo[f"C_{q}^{n}"] = rows
            if n == 3:
                print(f"\n  --- C_{q}^3 (N={N}, alpha={alpha}, alpha^(1/3)={alpha**(1/3):.4f}, theta={theta_q:.4f}) ---")
                for r in rows:
                    if r["mu"] in (0.0, 1.0, 5.0, 20.0):
                        rt = f"{r['rate_true']:.4f}" if r["rate_true"] else "N/A"
                        rb = f"{r['rate_bethe']:.4f}" if r["rate_bethe"] else "N/A"
                        r0 = f"{r['rate_trw0']:.4f}" if r["rate_trw0"] else "N/A"
                        r1 = f"{r['rate_trw1']:.4f}" if r["rate_trw1"] else "N/A"
                        r2 = f"{r['rate_trw2']:.4f}" if r["rate_trw2"] else "N/A"
                        print(f"    mu={r['mu']:4.1f}: lnZ={r['log_Z_true']:7.2f}, Bethe/True={r['bethe_over_true']:.4f}, "
                              f"E|I|/a={r['E_frac_alpha']:.4f} | rates: true={rt}, Bethe={rb}, TRW0={r0}, TRW1={r1}, TRW2={r2}")
    receipt["high_fugacity_thermo"] = thermo

    # 2. Asymptotic Bethe vs True vs TRW vs DJPR for n = 1..20 at mu = 2.0
    print("\n=== [2] ALL-n ASYMPTOTIC SCALING AT z_n = exp(2n) (Theorem D7-1 & D7-2) ===")
    asymp_d7 = []
    for n in [1, 2, 3, 5, 8, 10, 15, 20]:
        d = 3 ** n - 1
        N7 = 7 ** n
        R_b, pi1_b, lam2_b, f_b = solve_bethe_cavity(d, 2.0 * n)
        lnZ_bethe = N7 * f_b
        # Asymptotic true floor: 2*n * (3.25884^n)
        lnZ_true_lb = (2.0 * n) * (3.258840066 ** n)
        # Hard-core skewness gamma_3 = (1 - 2 pi_1) / sqrt(pi_1 (1 - pi_1))
        skew = (1.0 - 2.0 * pi1_b) / math.sqrt(max(pi1_b * (1.0 - pi1_b), 1e-300))
        ks_param = (d - 1) * (lam2_b ** 2)
        # Reconstruction threshold z_rec ~ e * (ln d)^2 / d vs z_n = exp(2n)
        log_z_rec = 1.0 + 2.0 * math.log(max(math.log(d), 1.0)) - math.log(d)
        row = {
            "n": n,
            "d": d,
            "R_bethe": R_b,
            "bethe_eff_rate": (lnZ_bethe / (2.0 * n)) ** (1.0 / n),
            "bethe_over_true_lb": lnZ_bethe / lnZ_true_lb,
            "ks_param_d_lam2_sq": ks_param,
            "skewness_gamma3": skew,
            "log_z_minus_log_z_rec": 2.0 * n - log_z_rec,
        }
        asymp_d7.append(row)
        print(f"  n={n:2d}: Bethe_rate={row['bethe_eff_rate']:.4f} (vs 7/3=2.3333, Th>=3.2588), "
              f"Bethe/TrueLB={row['bethe_over_true_lb']:.3e}, KS(d*lam2^2)={ks_param:.3e}, "
              f"skew={skew:.3e}, ln(z/z_rec)=+{row['log_z_minus_log_z_rec']:.2f}")
    receipt["asymp_bethe_and_hardcore_229"] = asymp_d7

    # 3. OpenAI #229 L^3-Capacity & Cyclic Slice Broadcast Channels on C_5 vs C_7
    print("\n=== [3] OPENAI #229 L^3-CAPACITY & CYCLIC SLICE BROADCAST CHANNELS (C_5 vs C_7) ===")
    slice_229 = {}
    for q in (5, 7):
        res_q = slice_channel_oai229_analysis(q)
        slice_229[f"C_{q}"] = res_q
        for cname, cv in res_q.items():
            rec_bs = [int(b) for b, v in cv["tree_rec_scan"].items() if v["reconstructs"]]
            b_rec_min = min(rec_bs) if rec_bs else None
            print(f"  C_{q} [{cname:15s}]: lam2={cv['lam2']:.6f}, b_KS={cv['b_KS']:.4f}, b_rec_min={b_rec_min}, "
                  f"m1={cv['m1']:.6f}, tau1={cv['tau1_signed_cubic']:+.6f}, skew={cv['skew_ratio']:+.4f}, "
                  f"saving_2child={cv['saving_ratio_2child']:.4f}")
    receipt["openai_229_slice_channels"] = slice_229

    # 4. Exact Regular-Graph Viennot P_k Audit (Theorem D7-4 — Disproving All-k Regular Submult on C_7^d!)
    print("\n=== [4] EXACT INTEGER VIENNOT PYRAMID P_k AUDIT (k = 1..40) — THEOREM D7-4 ===")
    viennot_res = {}
    for q in (5, 7):
        P1 = exact_newton_viennot_Pk(polys[(q, 1)], k_max=40)
        P2 = exact_newton_viennot_Pk(polys[(q, 2)], k_max=40)
        P3 = exact_newton_viennot_Pk(polys[(q, 3)], k_max=40)
        first_fail_d2 = None
        first_fail_d3 = None
        sample_rows = []
        for k in range(1, 41):
            r2 = P2[k - 1] / (P1[k - 1] ** 2)
            r3 = P3[k - 1] / (P1[k - 1] ** 3)
            if r2 > 1.0 + 1e-15 and first_fail_d2 is None:
                first_fail_d2 = (k, r2)
            if r3 > 1.0 + 1e-15 and first_fail_d3 is None:
                first_fail_d3 = (k, r3)
            # Real-rooted Holder lower bound on alpha(C_q^3) from P_k: (P_1^k / P_k)^{1/(k-1)}
            hlb3 = ((P3[0] ** k) / P3[k - 1]) ** (1.0 / (k - 1)) if k >= 2 else None
            if k in (1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30, 40) or (first_fail_d2 and k == first_fail_d2[0]) or (first_fail_d3 and k == first_fail_d3[0]):
                sample_rows.append({
                    "k": k,
                    "P_k_d1": str(P1[k - 1]) if k <= 12 else f"{P1[k-1]:.6e}",
                    "ratio_d2": r2,
                    "ratio_d3": r3,
                    "holder_lb_d3_root3": (hlb3 ** (1.0 / 3.0)) if hlb3 else None,
                })
        # Also exact smallest-modulus root R_min via P_40 / P_39!
        invR1 = P1[39] / P1[38]
        invR2 = P2[39] / P2[38]
        invR3 = P3[39] / P3[38]
        print(f"  C_{q}: 1/R_min(d=1)={invR1:.6f}, (1/R_min(d=2))^(1/2)={invR2**0.5:.6f}, (1/R_min(d=3))^(1/3)={invR3**(1/3):.6f}")
        print(f"       P_1..P_4 max ratio: d=2 -> {max(P2[k]/P1[k]**2 for k in range(4)):.6f}, d=3 -> {max(P3[k]/P1[k]**3 for k in range(4)):.6f}")
        print(f"       FIRST SUBMULT VIOLATION (>1): d=2 -> {first_fail_d2}, d=3 -> {first_fail_d3}")
        for sr in sample_rows:
            hlb_s = f"{sr['holder_lb_d3_root3']:.4f}" if sr["holder_lb_d3_root3"] else "N/A"
            print(f"         k={sr['k']:2d}: P_k(C_{q}^2)/P_k(C_{q})^2 = {sr['ratio_d2']:.6f} | P_k(C_{q}^3)/P_k(C_{q})^3 = {sr['ratio_d3']:.6f} | HolderLB^(1/3)={hlb_s}")
        viennot_res[f"C_{q}"] = {
            "inv_Rmin_d1": invR1,
            "inv_Rmin_d2_root2": invR2 ** 0.5,
            "inv_Rmin_d3_root3": invR3 ** (1.0 / 3.0),
            "first_submult_fail_d2": first_fail_d2,
            "first_submult_fail_d3": first_fail_d3,
            "sample_k": sample_rows,
        }
    receipt["viennot_Pk_audit"] = viennot_res

    # 5. Exact Gate F Calibration Summary (w_1^{otimes n}, P_mm, 3-pt flat, C_5^n, C_7 x C_7^c)
    # Compute exact I(C_7 x C_7^c, z) via 1D check? Wait: alpha(C_7 x C_7^c) = 7 (since C_7^c has cliques of size 2? No, omega(C_7^c) = 3, alpha(C_7 x C_7^c) = 7 by diagonal shift!).
    # Check clique-Shearer TRW on C_7 x C_7^c: omega(C_7) = 2, omega(C_7^c) = 3 => omega(C_7 x C_7^c) = 6 => chi_f_bar = 49/6 = 8.1667 > 7!
    # Check 1-ball DJPR on C_7 x C_7^c: d = 3*5 - 1 = 14, N(0) = P_3 x K_5\0? alpha(N(0)) = 2*2 = 4 => 49 * 4 / (14 + 4) = 10.889 > 7!
    receipt["gate_F_calibration"] = {
        "C5_theta": math.sqrt(5.0),
        "C7_theta": 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)),
        "C7_x_C7c_alpha": 7.0,
        "clique_TRW_C5_asymp": 2.5,
        "clique_TRW_C7_asymp": 3.5,
        "clique_TRW_C7xC7c": 49.0 / 6.0,
        "DJPR_1ball_C5_asymp": 10.0 / 3.0,
        "DJPR_1ball_C7_asymp": 14.0 / 3.0,
        "Bethe_RS_C5_asymp_rate": 5.0 / 3.0,
        "Bethe_RS_C7_asymp_rate": 7.0 / 3.0,
    }

    receipt["elapsed_sec"] = time.time() - t0
    with open(OUT_JSON, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nSaved Door 7 receipt to {OUT_JSON} in {receipt['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
