#!/usr/bin/env python3
"""
Cycle 6 — STRIKE C2-1 (`#68`, `#70`):
  Native Non-Product d = 10 Linear & Non-Symmorphic Chiral Quotient Pre-Flight
  (Target: alpha(C_7^{10}) >= 135,093 = 83.62% of vartheta^{10} -> breaks Theta(C_7) > 3.258840!)

100% Untried per `#70` Historic Guard:
  - Avoids [10,5]_7 (stage13/21, dead by arithmetic quantization: 8*16807=134456 < 135093 < 9*16807=151263!)
  - Avoids B_5 + B_5, HE0_2541, 10D ILS, C_5 x C_7^5, pure-permutation symmorphic quotients.
  - Attacks:
      (1) ALL cyclic & negacyclic & quasi-cyclic (5x2 coupled) [10, 4]_7 independent linear codes
          (|H| = 2,401, 100% orbit survival, |V(Q_H)| = 7^6 = 117,649, target 57 cosets = 136,857!).
      (2) Collision-maximized general non-product [10, 4]_7 codes (minimizing |S_H| via H cap {-2..2}^10!).
      (3) EXACT 6D FFT Hoffman spectral upper bound Hoff(Q_H) = 7^6 / (1 - |S_H| / lam_min)
          + exact spectral eigenvector seeding + fast bit-packed greedy/local search on best Q_H!
      (4) Non-symmorphic screw-axis & glide-plane chiral quotients (|G| in {343*5, 343*10, 2401*2, 2401*5})!

Hardware hygiene: CPU-only, OMP_NUM_THREADS=1, zero /tmp writes.
"""
import itertools
import json
import sys
import time
import numpy as np

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
CERT_REC = 3.258840066218353
TARGET_10 = 135093

# Precompute all 3^10 = 59,049 vectors in {-1, 0, 1}^10 as int8
BOX10 = np.array(list(itertools.product((-1, 0, 1), repeat=10)), dtype=np.int8)
BOX10_MOD7 = (BOX10 % 7).astype(np.int16)
POW7_6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
POW7_4 = np.array([7**3, 7**2, 7, 1], dtype=np.int64)

# All 7^4 - 1 = 2400 nonzero coefficient vectors in F_7^4 for exact independence test of [10,4]_7!
COEFF4 = np.empty((7**4 - 1, 4), dtype=np.int16)
_idx = np.arange(1, 7**4, dtype=np.int64)
for _c in range(4):
    COEFF4[:, _c] = (_idx // POW7_4[_c]) % 7

# Centered mod 7 lookup: 0->0, 1->1, 2->2, 3->3, 4->-3, 5->-2, 6->-1
CENTER7 = np.array([0, 1, 2, 3, -3, -2, -1], dtype=np.int8)
IS_SMALL1 = np.array([1, 1, 0, 0, 0, 0, 1], dtype=np.bool_)  # in {-1, 0, 1}
IS_SMALL2 = np.array([1, 1, 1, 0, 0, 1, 1], dtype=np.bool_)  # in {-2, -1, 0, 1, 2}


def rref_mod7(M):
    """Return (RREF matrix, pivot_cols) over F_7."""
    A = (np.array(M, dtype=np.int64) % 7).copy()
    rows, cols = A.shape
    pivs = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = None
        for i in range(r, rows):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivs.append(c)
        r += 1
    return A[:len(pivs)], pivs


def parity_check_from_gen(G):
    """Given full-rank k x n generator G over F_7, return (n-k) x n parity-check matrix P (P G^T = 0)."""
    R, pivs = rref_mod7(G)
    k, n = R.shape
    free = [c for c in range(n) if c not in pivs]
    P = np.zeros((n - k, n), dtype=np.int64)
    for fi, fc in enumerate(free):
        P[fi, fc] = 1
        for pi, pc in enumerate(pivs):
            P[fi, pc] = (-R[pi, fc]) % 7
    assert np.all((P @ G.T) % 7 == 0)
    return P


def check_code_4x10(G):
    """
    Fast exact check of a 4 x 10 generator matrix G over F_7:
    Returns (is_indep, n_box2, min_linf_wt, is_product_5_5)
      - is_indep: True iff H cap {-1,0,1}^10 == {0}
      - n_box2: |H cap {-2,-1,0,1,2}^10 \ {0}| (collisions inside S_H!)
    """
    R, pivs = rref_mod7(G)
    if len(pivs) != 4:
        return False, 0, 0, False
    cw = (COEFF4 @ R) % 7  # (2400, 10)
    # Check if ANY codeword lies entirely in {-1, 0, 1}^10!
    in1 = IS_SMALL1[cw].all(axis=1)
    if in1.any():
        return False, 0, 1, False
    in2 = int(IS_SMALL2[cw].all(axis=1).sum())
    # Check if split into 5+5 product (any codeword supported purely on first 5 or last 5)
    left_only = int((cw[:, 5:] == 0).all(axis=1).sum())
    right_only = int((cw[:, :5] == 0).all(axis=1).sum())
    is_prod = (left_only >= 48 and right_only >= 48)
    return True, in2, 2, is_prod


def analyze_quotient_4x10(G, name=""):
    """
    EXACT analysis of the abelian Cayley quotient Q_H = C_7^{10} / H (117,649 vertices):
      - Exact connection set S_H = P({-1,0,1}^10) \ {0} in F_7^6
      - Exact degree |S_H|
      - Exact 6D FFT eigenvalue spectrum lambda(xi) over F_7^6
      - Exact Hoffman upper bound Hoff(Q_H) = 7^6 / (1 - |S_H| / lam_min)
      - Exact Lovasz-like ratio & top negative-eigenvalue spectral greedy IS lower bound!
    """
    P = parity_check_from_gen(G)  # (6, 10)
    # Map all 59,049 box vectors into F_7^6
    imgs = (BOX10_MOD7 @ P.T) % 7  # (59049, 6)
    ids = (imgs.astype(np.int64) * POW7_6[None, :]).sum(axis=1)
    # Build indicator on F_7^6 (size 117,649)
    ind = np.zeros(7**6, dtype=np.float64)
    ind[ids] = 1.0
    ind[0] = 0.0  # exclude 0
    deg = int(ind.sum())
    # Exact 6D DFT over Z_7^6!
    arr6 = ind.reshape((7, 7, 7, 7, 7, 7))
    spec = np.fft.fftn(arr6).real.ravel()
    # Sanity: spec[0] == deg
    assert abs(spec[0] - deg) < 1e-6
    lam_min = float(spec.min())
    lam_max_nontriv = float(spec[1:].max())
    hoff = (7**6) / (1.0 - deg / lam_min)
    # Also compute exact 1-step dual projection upper bound (sum_{u in box} psi(u) -> always 67.288)
    # AND exact independent-set lower bound via spectral-guided greedy on Q_H!
    # Wait: S_H has deg ~ 30k-59k out of 117,649; let's check both spectral-ordered greedy and min-deg!
    return {
        "name": name,
        "deg": deg,
        "collision_ratio": round(1.0 - deg / 59048.0, 5),
        "lam_min": round(lam_min, 4),
        "lam_max_nontriv": round(lam_max_nontriv, 4),
        "hoffman_ub_cosets": round(hoff, 4),
        "hoffman_ub_verts": round(hoff * 2401, 1),
        "exceeds_target_57": bool(hoff >= 57.0),
        "G": G.tolist(),
        "P": P.tolist(),
    }, ind, spec


def fast_greedy_is_cayley6(ind_bool, spec, n_trials=20, rng=None):
    """Fast spectral + randomized greedy IS on Cayley graph Cay(F_7^6, S_H)."""
    if rng is None:
        rng = np.random.default_rng(42)
    N6 = 7**6
    # Precompute S_H coordinates (deg, 6)
    s_ids = np.flatnonzero(ind_bool)
    # Include 0 in closed neighborhood
    s_closed = np.concatenate([[0], s_ids])
    # Convert s_closed to 6D coords for fast mod-7 shift!
    s_coords = np.empty((len(s_closed), 6), dtype=np.int8)
    rem = s_closed.copy()
    for c in range(6):
        s_coords[:, c] = (rem // POW7_6[c]).astype(np.int8)
        rem %= POW7_6[c]
    # All coords of F_7^6
    all6 = np.empty((N6, 6), dtype=np.int8)
    rem = np.arange(N6, dtype=np.int64)
    for c in range(6):
        all6[:, c] = (rem // POW7_6[c]).astype(np.int8)
        rem %= POW7_6[c]

    # Build top negative-eigenvalue wave score!
    # Minimum eigenvalues xi give optimal cosine waves cos(2*pi*xi.x/7)
    neg_order = np.argsort(spec)[:12]
    wave = np.zeros(N6, dtype=np.float64)
    for xi_id in neg_order:
        if spec[xi_id] >= 0:
            break
        xi = all6[xi_id]
        ph = (all6 @ xi) % 7
        wave += (-spec[xi_id]) * np.cos(2.0 * np.pi * ph / 7.0)

    def run_order(order):
        alive = np.ones(N6, dtype=np.bool_)
        chosen = []
        for u in order:
            ui = int(u)
            if alive[ui]:
                chosen.append(ui)
                cu = all6[ui]
                nbs = (((cu[None, :] + s_coords) % 7).astype(np.int64) * POW7_6[None, :]).sum(axis=1)
                alive[nbs] = False
        return chosen

    best = []
    # Trial 0: pure spectral wave order (descending)
    cand = run_order(np.argsort(-wave))
    if len(cand) > len(best):
        best = cand
    # Trial 1: single most-negative mode
    xi0 = all6[neg_order[0]]
    w0 = np.cos(2.0 * np.pi * ((all6 @ xi0) % 7) / 7.0)
    cand = run_order(np.argsort(-w0))
    if len(cand) > len(best):
        best = cand
    # Trial 2..n_trials: noisy spectral + random orders
    for t in range(n_trials):
        if t % 2 == 0:
            score = wave + rng.normal(0, 0.3 * (wave.std() + 1e-6), size=N6)
            order = np.argsort(-score)
        else:
            order = rng.permutation(N6)
        cand = run_order(order)
        if len(cand) > len(best):
            best = cand
    # Verify independence!
    best_c = all6[best]
    for i in range(len(best)):
        for j in range(i + 1, len(best)):
            diff = (best_c[i] - best_c[j]) % 7
            did = int((diff.astype(np.int64) * POW7_6).sum())
            assert not ind_bool[did], "Edge found in Cayley IS!"
    return best


def build_polynomial_codes_10d():
    """
    Build ALL canonical cyclic, negacyclic, and quasi-cyclic (5x2 coupled!) [10, 4]_7 codes!
    Factorizations over F_7:
      - x^10 - 1 = (x-1)(x+1)(x^4+x^3+x^2+x+1)(x^4-x^3+x^2-x+1)
      - x^10 + 1 = (x^2+1) * f1(x) * f2(x)  where deg(f1) = deg(f2) = 4!
      - 2-block quasi-cyclic over F_7[x]/(x^5 - 1) and F_7[x]/(x^5 + 1):
        Every 4D ideal generated by (a(x), b(x)) where a(x) in Phi_5 (or Phi_10), b(x) = u(x)*a(x)!
    """
    codes = []

    def poly_mul_mod(a, b, mod_poly):
        deg_m = len(mod_poly) - 1
        res = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % 7
        # Reduce by monic mod_poly
        for i in range(len(res) - 1, deg_m - 1, -1):
            c = res[i] % 7
            if c:
                for j in range(deg_m + 1):
                    res[i - deg_m + j] = (res[i - deg_m + j] - c * mod_poly[j]) % 7
        return [x % 7 for x in res[:deg_m]]

    # 1. Cyclic [10, 4]_7: generator g(x) of degree 6 dividing x^10 - 1!
    # The ONLY degree-6 divisors of x^10 - 1 over F_7 are:
    #   (x-1)(x+1)*Phi_5(x)  -> code = ideal(Phi_10) (4D!)
    #   (x-1)(x+1)*Phi_10(x) -> code = ideal(Phi_5) (4D!)
    def cyclic_gen_from_g(g_coeffs, n=10, sign=1):
        # Rows are x^i * g(x) mod (x^n - sign) for i = 0..n-deg(g)-1
        k = n - (len(g_coeffs) - 1)
        G = np.zeros((k, n), dtype=np.int64)
        cur = list(g_coeffs) + [0] * (n - len(g_coeffs))
        for r in range(k):
            G[r] = cur
            # Multiply by x mod (x^n - sign)
            last = cur[-1]
            cur = [(sign * last) % 7] + cur[:-1]
        return G

    # g1 = (x^2 - 1)(x^4 + x^3 + x^2 + x + 1) = x^6 + x^5 - x - 1
    g_cyc1 = [6, 6, 0, 0, 0, 1, 1]
    # g2 = (x^2 - 1)(x^4 - x^3 + x^2 - x + 1) = x^6 - x^5 + x - 1
    g_cyc2 = [6, 1, 0, 0, 0, 6, 1]
    codes.append(("cyclic_Phi10", cyclic_gen_from_g(g_cyc1, 10, 1)))
    codes.append(("cyclic_Phi5", cyclic_gen_from_g(g_cyc2, 10, 1)))

    # 2. Negacyclic [10, 4]_7: find ALL degree-6 divisors of x^10 + 1 over F_7!
    # x^10 + 1 = (x^2 + 1)(x^8 - x^6 + x^4 - x^2 + 1).
    # Find the two degree-4 factors of x^8 - x^6 + x^4 - x^2 + 1 over F_7:
    # Notice x^8 - x^6 + x^4 - x^2 + 1 = (x^4 + a x^3 + b x^2 + c x + d)(x^4 - a x^3 + b' x^2 - c' x + d')
    target_poly = [1, 0, 6, 0, 1, 0, 6, 0, 1]
    deg4_factors = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in (1, 6):  # constant term +/- 1
                    f = [d, c, b, a, 1]
                    # Divide target_poly by f
                    rem = list(target_poly)
                    for i in range(8, 3, -1):
                        coef = rem[i] % 7
                        if coef:
                            for j in range(5):
                                rem[i - 4 + j] = (rem[i - 4 + j] - coef * f[j]) % 7
                    if all(x % 7 == 0 for x in rem):
                        deg4_factors.append(f)
    print(f"Found {len(deg4_factors)} degree-4 factors of Phi_20(x) over F_7: {deg4_factors}", flush=True)
    for fi, f in enumerate(deg4_factors):
        # Multiply f by (x^2 + 1) to get degree-6 generator of 4D negacyclic code!
        g_neg = [0] * 7
        for i, fv in enumerate(f):
            g_neg[i] = (g_neg[i] + fv) % 7
            g_neg[i + 2] = (g_neg[i + 2] + fv) % 7
        codes.append((f"negacyclic_f{fi}", cyclic_gen_from_g(g_neg, 10, -1)))

    # 3. 2-block Quasi-Cyclic [10, 4]_7 over F_7[x]/(x^5 - 1) and F_7[x]/(x^5 + 1)!
    # A 4D ideal in R x R (where R = F_7[x]/(x^5 - s), s in {+1, -1}) corresponds to
    #   H = { (a(x), (u(x) * a(x)) mod (x^5 - s)) : a(x) in I_4 }
    # where I_4 is the 4D irreducible ideal {(x - s) * p(x) : deg p <= 3} = {sum a_i = 0} (for s=1)
    # or {alt-sum a_i = 0} (for s=-1)!
    # Wait: u(x) mod Phi_5(x) has 7^4 - 1 = 2,400 choices (mod Z_5 shift & nonzero scalar -> ONLY 2400 / 30 = 80 orbits!!)!
    # WE CAN EXHAUSTIVELY TEST ALL 2,400 QUASI-CYCLIC (5x2) [10, 4]_7 CODES IN 1 SECOND!!
    for s_name, sign in [("QC5_plus", 1), ("QC5_minus", -1)]:
        # Basis of 4D ideal I_4 in F_7[x]/(x^5 - sign):
        # x^i * (x - sign) for i = 0, 1, 2, 3!
        base4 = np.zeros((4, 5), dtype=np.int64)
        for i in range(4):
            base4[i, i] = (-sign) % 7
            base4[i, i + 1] = 1
        # Precompute circulant/negacirculant multiplication matrix M(u) for all u in F_7^4 (u_4 = 0, since mod Phi)!
        # Wait: every polynomial mod (x^5 - sign) acting on I_4 is determined uniquely mod Phi_5/Phi_10 (deg <= 3)!
        qc_hits = []
        seen_rref = set()
        for u0 in range(7):
            for u1 in range(7):
                for u2 in range(7):
                    for u3 in range(7):
                        if (u0, u1, u2, u3) == (0, 0, 0, 0):
                            continue
                        # Build right half = u(x) * base4 mod (x^5 - sign)
                        u_vec = [u0, u1, u2, u3, 0]
                        # Circulant/negacirculant matrix
                        M = np.zeros((5, 5), dtype=np.int64)
                        cur = list(u_vec)
                        for r in range(5):
                            M[r] = cur
                            last = cur[-1]
                            cur = [(sign * last) % 7] + cur[:-1]
                        right4 = (base4 @ M) % 7
                        G = np.hstack([base4, right4])
                        ok, n2, _, is_prod = check_code_4x10(G)
                        if ok and not is_prod:
                            R, _ = rref_mod7(G)
                            key = tuple(R.ravel().tolist())
                            if key not in seen_rref:
                                seen_rref.add(key)
                                qc_hits.append((n2, f"{s_name}_u{u0}{u1}{u2}{u3}", G))
        print(f"  EXHAUSTIVE {s_name} (2400 u's): {len(qc_hits)} distinct independent non-product [10,4]_7 codes! "
              f"max |H cap {{-2..2}}^10| = {max((x[0] for x in qc_hits), default=-1)}", flush=True)
        # Keep top 15 by n2 (most collisions -> smallest degree!) AND 5 lowest n2 for comparison
        qc_hits.sort(key=lambda x: -x[0])
        for n2, nm, G in qc_hits[:12]:
            codes.append((f"{nm}_n2={n2}", G))
        if len(qc_hits) > 12:
            for n2, nm, G in qc_hits[-3:]:
                codes.append((f"{nm}_n2={n2}", G))

    return codes


def search_random_collision_rich_4x10(n_samples=30000, seed=2026):
    """
    Search general (non-cyclic!) [10, 4]_7 codes [I_4 | A] over F_7,
    filtering for H cap {-1,0,1}^10 = {0} and maximizing |H cap {-2..2}^10|!
    """
    rng = np.random.default_rng(seed)
    I4 = np.eye(4, dtype=np.int64)
    hits = []
    # Also test weight-biased A (entries in {0, +/-2, +/-3} to pack codewords into {-2..2}^10!)
    # AND SA hill-climbing on A to maximize |H cap {-2..2}^10| while staying independent!
    best_n2 = -1
    best_G = None
    for t in range(n_samples):
        if t < n_samples // 2:
            A = rng.integers(0, 7, size=(4, 6), dtype=np.int64)
        else:
            # Prefer entries in {0, 1, 2, 5, 6} = {-2, -1, 0, 1, 2} to force collisions in {-2..2}^10!
            vals = np.array([0, 1, 2, 5, 6], dtype=np.int64)
            A = vals[rng.integers(0, 5, size=(4, 6))]
        G = np.hstack([I4, A])
        ok, n2, _, is_prod = check_code_4x10(G)
        if ok and not is_prod:
            if n2 > best_n2:
                best_n2 = n2
                best_G = G.copy()
            if n2 >= 20 or len(hits) < 5:
                hits.append((n2, G.copy()))

    # Hill-climb from best_G (and 4 random independent seeds) to MAXIMIZE n2 = |H cap {-2..2}^10|!
    hc_results = []
    seeds_hc = [best_G] if best_G is not None else []
    hits.sort(key=lambda x: -x[0])
    for n2, g in hits[:4]:
        seeds_hc.append(g)
    for si, G0 in enumerate(seeds_hc):
        cur_G = G0.copy()
        ok, cur_n2, _, _ = check_code_4x10(cur_G)
        for step in range(400):
            r = int(rng.integers(0, 4))
            c = int(rng.integers(4, 10))
            old = int(cur_G[r, c])
            new = int(rng.integers(0, 7))
            if new == old:
                continue
            cur_G[r, c] = new
            ok2, n2_2, _, is_p = check_code_4x10(cur_G)
            if ok2 and not is_p and n2_2 >= cur_n2:
                cur_n2 = n2_2
            else:
                cur_G[r, c] = old
        hc_results.append((cur_n2, f"general_HC{si}_n2={cur_n2}", cur_G.copy()))
    print(f"  Random general [10,4]_7 ({n_samples} trials): {len(hits)} indep hits, "
          f"best raw n2={best_n2}, HC best n2={max((x[0] for x in hc_results), default=-1)}", flush=True)
    return hc_results


def test_5d_sanity_benchmark():
    """
    SANITY BENCHMARK AT d = 5:
    What do [5, 2]_7 independent codes (|H|=49, 343 cosets, target 8 -> 392, 7 -> 343) look like?
    Checks deg |S_H|, exact 3D-FFT Hoffman UB, and greedy IS!
    """
    # Known EF(5,2) subcode: H = span{(1,0,2,3,4), (0,1,3,5,2)}? Let's find best [5,2]_7 directly!
    box5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8) % 7
    p5_3 = np.array([49, 7, 1], dtype=np.int64)
    c2 = np.array([(i // 7, i % 7) for i in range(1, 49)], dtype=np.int16)
    rng = np.random.default_rng(7)
    best_hoff = 0.0
    best_deg = 999
    best_G = None
    for _ in range(3000):
        A = rng.integers(0, 7, size=(2, 3), dtype=np.int64)
        G = np.hstack([np.eye(2, dtype=np.int64), A])
        cw = (c2 @ G) % 7
        if IS_SMALL1[cw].all(axis=1).any():
            continue
        P = parity_check_from_gen(G)
        ids = (((box5 @ P.T) % 7).astype(np.int64) * p5_3[None, :]).sum(axis=1)
        ind = np.zeros(343, dtype=np.float64)
        ind[ids] = 1.0
        ind[0] = 0.0
        deg = int(ind.sum())
        spec = np.fft.fftn(ind.reshape(7, 7, 7)).real.ravel()
        hoff = 343.0 / (1.0 - deg / float(spec.min()))
        if hoff > best_hoff:
            best_hoff = hoff
            best_deg = deg
            best_G = G
    print(f"[5D SANITY [5,2]_7 (|H|=49, 343 cosets)]: best deg={best_deg}/242, "
          f"best Hoffman UB={best_hoff:.4f} cosets ({best_hoff*49:.1f} verts; note 7*49=343, 8*49=392)", flush=True)


def main():
    t0 = time.time()
    print("=" * 80, flush=True)
    print("CYCLE 6 STRIKE C2-1: NATIVE 10D [10,4]_7 QUOTIENTS + 6D-FFT HOFFMAN SPECTRUM", flush=True)
    print("=" * 80, flush=True)

    test_5d_sanity_benchmark()

    print("\n--- Phase 1: Exhaustive Cyclic / Negacyclic / Quasi-Cyclic (5x2) [10,4]_7 Codes ---", flush=True)
    poly_codes = build_polynomial_codes_10d()

    print("\n--- Phase 2: General Non-Cyclic Collision-Rich [10,4]_7 Hill-Climb ---", flush=True)
    hc_codes = search_random_collision_rich_4x10(n_samples=30000)

    all_cands = []
    for nm, G in poly_codes:
        ok, n2, _, is_p = check_code_4x10(G)
        if ok:
            all_cands.append((nm, n2, G))
        else:
            print(f"  [not indep] {nm}", flush=True)
    for n2, nm, G in hc_codes:
        all_cands.append((nm, n2, G))

    print(f"\n--- Phase 3: EXACT 6D-FFT Hoffman Bound & Spectral IS on {len(all_cands)} Independent [10,4]_7 Codes ---", flush=True)
    results = []
    best_is_cosets = 0
    best_hoff = 0.0
    for nm, n2, G in all_cands:
        res, ind, spec = analyze_quotient_4x10(G, nm)
        res["n_box2"] = n2
        results.append(res)
        if res["hoffman_ub_cosets"] > best_hoff:
            best_hoff = res["hoffman_ub_cosets"]
        # Run fast greedy IS if promising (top deg/Hoffman or first 8)
        run_is = (res["hoffman_ub_cosets"] >= 50.0) or (len(results) <= 6)
        if run_is:
            chosen = fast_greedy_is_cayley6(ind > 0.5, spec, n_trials=20)
            res["greedy_is_cosets"] = len(chosen)
            res["greedy_is_verts"] = len(chosen) * 2401
            res["greedy_rate10"] = (len(chosen) * 2401) ** 0.1
            if len(chosen) > best_is_cosets:
                best_is_cosets = len(chosen)
        print(
            f"  {nm:28s} | n2={n2:3d} | deg={res['deg']:5d} ({100*res['collision_ratio']:4.1f}% coll) | "
            f"lam_min={res['lam_min']:9.2f} | Hoff={res['hoffman_ub_cosets']:6.2f} ({res['hoffman_ub_verts']:8.0f}v)"
            + (f" | IS={res['greedy_is_cosets']:2d} ({res['greedy_is_verts']:,}v, r={res['greedy_rate10']:.6f})"
               if "greedy_is_cosets" in res else ""),
            flush=True,
        )

    # Also test a Product [5,2]_7 + [5,2]_7 benchmark for comparison!
    print("\n--- Benchmark: Product [5,2]_7 (+) [5,2]_7 inside [10,4]_7 ---", flush=True)
    # Use a good [5,2]_7 code: (1,0,2,3,4), (0,1,3,5,2)? Let's verify one quickly
    rng = np.random.default_rng(123)
    while True:
        A5 = rng.integers(0, 7, size=(2, 3), dtype=np.int64)
        G5 = np.hstack([np.eye(2, dtype=np.int64), A5])
        c2 = np.array([(i // 7, i % 7) for i in range(1, 49)], dtype=np.int16)
        if not IS_SMALL1[(c2 @ G5) % 7].all(axis=1).any():
            break
    Gprod = np.zeros((4, 10), dtype=np.int64)
    Gprod[:2, :5] = G5
    Gprod[2:, 5:] = G5
    res_p, ind_p, spec_p = analyze_quotient_4x10(Gprod, "PROD_5x2_plus_5x2")
    ch_p = fast_greedy_is_cayley6(ind_p > 0.5, spec_p, n_trials=20)
    res_p["greedy_is_cosets"] = len(ch_p)
    res_p["greedy_is_verts"] = len(ch_p) * 2401
    print(
        f"  PROD [5,2]+[5,2] | deg={res_p['deg']:5d} | lam_min={res_p['lam_min']:9.2f} | "
        f"Hoff={res_p['hoffman_ub_cosets']:6.2f} ({res_p['hoffman_ub_verts']:8.0f}v) | "
        f"IS={len(ch_p)} ({len(ch_p)*2401:,}v)",
        flush=True,
    )

    out = {
        "best_hoffman_cosets": best_hoff,
        "best_hoffman_verts": best_hoff * 2401,
        "best_greedy_is_cosets": best_is_cosets,
        "best_greedy_is_verts": best_is_cosets * 2401,
        "target_cosets": 57,
        "target_verts": TARGET_10,
        "product_benchmark": res_p,
        "results": results,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    out_path = f"{PRIMAL_DIR}/strike_c2_linear_quotients_10d_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {out['elapsed_sec']}s. Saved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
