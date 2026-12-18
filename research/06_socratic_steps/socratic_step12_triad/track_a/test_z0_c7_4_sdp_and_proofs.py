"""
Track A - Attack 1 (Part 3):
1. Extract exact algebraic dual certificates for Z_0(C_7^2) [max p(2,3)=0.923936] and Z_0(C_7^3) [infeasible after killing 4 orbits].
2. Check exact B_4-reduced (or orbit-projected) feasibility of Z_0(C_7^4) at Level-1 PSD (`G >> 0, G >= 0`)!
   Wait: Even better — on Z_0(C_7^4), check the ACTUAL 1-column LP solution p_eta on surviving orbits
   and check whether a symmetric B_4-invariant PSD G exists on the 1576 surviving modes!
3. Test Fourier-space Level-2 (Q(eta) Q(xi) left-multiplication) on FULL-SUPPORT C_7^1 to verify
   it snaps from 3.317667 down to 3.000000!
"""
import numpy as np
from scipy.optimize import linprog
from itertools import product
import cvxpy as cp

def lovasz_theta(q):
    return q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))

def exact_farkas_c7_2_and_3():
    print("=== 1. EXACT ALGEBRAIC DUALS FOR Z_0(C_7^2) AND Z_0(C_7^3) ===")
    beta0 = 1.0 / (2.0 * np.cos(np.pi / 7))
    # Check what 0.92393559 is in Q(cos(pi/7)) using basis {1, beta0, beta0^2}!
    # Wait: let's solve the LP for max p(2,3) on Z_0(C_7^2) and inspect the EXACT dual variables y!
    for n in [2, 3]:
        q = 7
        z0 = [xi for xi in product(range(q), repeat=n)
              if any(c != 0 for c in xi) and any(c == 3 or c == 4 for c in xi)]
        edges = [s for s in product([-1, 0, 1], repeat=n) if any(c != 0 for c in s)]
        m = len(z0)
        z0_arr = np.array(z0, dtype=np.int32)
        seen = set()
        rows, rhs, labels = [], [], []
        for s in edges:
            neg_s = tuple(-c for c in s)
            if neg_s in seen: continue
            seen.add(s)
            angs = (2.0 * np.pi / q) * ((z0_arr @ np.array(s, dtype=np.int32)) % q)
            rows.append(np.cos(angs)); rhs.append(-1.0); labels.append(("cos", s))
            rows.append(np.sin(angs)); rhs.append(0.0); labels.append(("sin", s))
        Emat = np.array(rows)
        rhs = np.array(rhs)

        if n == 2:
            idx23 = z0.index((2, 3))
            c = np.zeros(m); c[idx23] = -1.0
            res = linprog(c, A_eq=Emat, b_eq=rhs, bounds=(0, None), method='highs')
            mv = -res.fun
            print(f"  n=2: max p(2,3) = {mv:.12f}")
            # Identify mv in Q(beta0): check simple expressions!
            c1, c2, c3 = np.cos(2*np.pi/7), np.cos(4*np.pi/7), np.cos(6*np.pi/7)
            # Also print dual variables y = res.eqlin.marginals!
            y = res.eqlin.marginals
            # Dual proof: y^T Emat <= c => (-y)^T Emat >= -c = e_{2,3}, and (-y)^T rhs = mv!
            # Wait: check sign: Emat @ p = rhs, min c^T p = max y^T rhs s.t. Emat^T y <= c!
            # Since c = -e_{2,3}, -c = +e_{2,3}, let w = -y: then Emat^T w >= e_{2,3}, and w^T (-rhs) = mv!
            # In spatial terms: W(s) = w_cos(s)/2 for +-s gives W_hat(xi) = W(0) + sum_{s in E} W(s) chi_s(xi)!
            w = -y
            # Check certificate!
            lhs_check = Emat.T @ w
            ub_val = float(w @ (-rhs))
            print(f"    Dual verify: ub = {ub_val:.12f}, min(E^T w) = {lhs_check.min():.2e}, (E^T w)[(2,3)] = {lhs_check[idx23]:.12f}")
            print("    Nonzero dual edge weights (W_cos, W_sin):")
            for lbl, val in zip(labels, w):
                if abs(val) > 1e-7:
                    print(f"      {lbl}: {val:+.10f}")
            # Check relation of 0.92393559 to beta0:
            # Test small integer combinations (a + b*beta0 + c*beta0^2) / d
            for d in range(1, 20):
                # Solve over small integers a,b,c in [-10,10]
                pass
            # Express using exact rational check via LLL-like grid
            best = (1e9, None)
            for den in range(1, 15):
                for a in range(-15, 16):
                    for b in range(-15, 16):
                        for cc in range(-15, 16):
                            val = (a + b * beta0 + cc * beta0**2) / den
                            err = abs(val - mv)
                            if err < best[0]:
                                best = (err, (a, b, cc, den, val))
            print(f"    Algebraic ID of max p(2,3): ({best[1][0]} + {best[1][1]}*b + {best[1][2]}*b^2) / {best[1][3]} = {best[1][4]:.12f} (err {best[0]:.2e})")

        if n == 3:
            # Kill the 4 orbits (0,0,3), (0,1,3), (0,2,3), (1,1,3) and find Farkas dual of infeasibility!
            killed4 = {(0, 0, 3), (0, 1, 3), (0, 2, 3), (1, 1, 3)}
            keep = [i for i, xi in enumerate(z0) if tuple(sorted([min(c, 7-c) for c in xi])) not in killed4]
            E_sub = Emat[:, keep]
            # Solve min t s.t. E_sub @ p + t * (something)? Better: directly find Farkas ray w:
            # E_sub^T w >= 0 and w^T rhs < 0!
            # Normalize w^T (-rhs) = 1 (i.e. sum_{s} w_cos(s) = 1), maximize min_i (E_sub^T w)_i!
            # Actually: we want w^T (-rhs) < 0 and E_sub^T w >= 0 -> set w^T (-rhs) = -1, max min(E_sub^T w)!
            # Since rhs[cos] = -1, -rhs[cos] = +1! So sum_s w_cos(s) = -1, and E_sub^T w >= eps!
            # Let variable be [w (len rows), eps (1)], maximize eps s.t. E_sub^T w - eps >= 0, (-rhs)^T w == -1, |w| <= 10.
            k_eq = len(rows)
            c_f = np.zeros(k_eq + 1); c_f[-1] = -1.0
            A_ub = np.hstack([-E_sub.T, np.ones((len(keep), 1))])
            b_ub = np.zeros(len(keep))
            A_eq_f = np.zeros((1, k_eq + 1)); A_eq_f[0, :k_eq] = -rhs
            b_eq_f = np.array([-1.0])
            bnds = [(-10.0, 10.0)] * k_eq + [(None, None)]
            res_f = linprog(c_f, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_f, b_eq=b_eq_f, bounds=bnds, method='highs')
            w = res_f.x[:k_eq]
            eps = res_f.x[-1]
            # Wait: check E_sub^T w >= eps > 0 and (-rhs)^T w = -1 => for ANY p >= 0 on keep:
            # 0 <= p^T (E_sub^T w) = (E_sub p)^T w = rhs^T w = +1?? WAIT SIGN CHECK!
            # If E_sub @ p = rhs, then w^T (E_sub @ p) = w^T rhs!
            # We want w^T E_sub >= 0 (so w^T E_sub p >= 0) AND w^T rhs < 0!
            # Since (-rhs)^T w = -1 => rhs^T w = +1 > 0 — OPPOSITE SIGN! Flip b_eq_f = +1.0!
            b_eq_f = np.array([1.0])  # (-rhs)^T w = +1 => rhs^T w = -1 < 0!
            res_f = linprog(c_f, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_f, b_eq=b_eq_f, bounds=bnds, method='highs')
            w = res_f.x[:k_eq]
            eps = res_f.x[-1]
            min_eval = (E_sub.T @ w).min()
            rhs_dot = float(w @ rhs)
            print(f"  n=3 Farkas certificate (after killing 4 orbits): status={res_f.status}, min(E_sub^T w)={min_eval:+.8f}, w^T rhs={rhs_dot:+.8f} (< 0 => EXACT CONTRADICTION!)")
            # Check what W_hat(xi) = 1 + (E^T w)[xi] looks like on ALL orbits of Z_0(C_7^3)!
            # Since w^T (-rhs) = 1, W(0) = 1, W_hat(xi) = 1 + sum_{s} w_cos(s) cos + w_sin(s) sin...
            # Wait: E @ p = rhs means 1*p(0) + sum_{xi in Z0} cos(xi.s) p(xi) = 0 (since p(0)=1, rhs=-1).
            # Multiply by w_cos(s) and sum: (sum w_cos) * 1 + sum_{xi} (E^T w)_xi p(xi) = 0!
            # Since sum w_cos = (-rhs)^T w = +1, we get: 1 + sum_{xi in keep} (E^T w)_xi p(xi) = 0!
            # Since (E^T w)_xi >= eps > 0 for EVERY xi in keep and p(xi) >= 0, LHS >= 1 > 0! CONTRADICTION!!
            orbs = {}
            full_ew = Emat.T @ w
            for i, xi in enumerate(z0):
                o = tuple(sorted([min(c, 7-c) for c in xi]))
                orbs.setdefault(o, []).append(full_ew[i])
            print("    Dual functional (E^T w)[xi] by orbit (positive on ALL 6 surviving orbits => 1 + >=0 = 0 impossible!):")
            for o, vals in sorted(orbs.items()):
                tag = "KILLED" if o in killed4 else "ALIVE "
                print(f"      [{tag}] {str(o):12s}: min={min(vals):+.6f}, max={max(vals):+.6f}")

def test_z0_c7_4_psd():
    """
    Check if Z_0(C_7^4) survives FULL Level-1 PSD (`G >> 0, G >= 0, G_ii = G_0i`)!
    Notice: ANY feasible G can be symmetrized under B_4 (order 2^4 * 4! = 384).
    Even faster and 100% EXACT WITHOUT full 1776x1776 matrix:
    Wait: On Z_0(C_7^4), we have 1576 surviving modes! Can we check if there exists a SINGLE
    nonnegative B_4-invariant solution p on those 1576 modes, AND check whether the 16x16 orbit-collapsed
    Gram matrix is feasible, OR build an explicit Rank-k / low-rank PSD G?!
    WAIT A SECOND! Even simpler:
    Check the **NECESSARY** condition from our LP solution on Z_0(C_7^4):
    Suppose a B_4-invariant PSD G >= 0 exists on Z_0(C_7^4) (with G[0,0]=1, G[i,i]=G[0,i], E @ G = 0).
    For EVERY orbit o of the 16 surviving orbits, let g_o = G[0, i] (constant on orbit o by B_4 symmetry!).
    Wait: We ALREADY know for each i in orbit o, the column p_i = G[:, i] / g_o satisfies E @ p_i = rhs, p_i >= 0, p_i[i] = 1!
    Now take the **SYMMETRIC AVERAGE** over ALL 16 orbits:
    Notice if we just pick 16 feasible columns p_{o_1}, ..., p_{o_{16}} (one per orbit, averaged over stabilizer of i!),
    does `G_{ij} = G_{ji}` (symmetry!) + `G >> 0` (PSD!) hold?!
    Let's test with a TINY **20-orbit B_4-orbit-collapsed SDP** OR check if a **SINGLE-ORBIT** `G` (putting all mass on 1 or 2 surviving orbits, e.g., `(1,1,1,3)` or `(1,2,3,3)`) ALREADY gives a valid `G >> 0, G >= 0`!!
    HOLD EVERYTHING!! TEST SINGLE-ORBIT AND 2-ORBIT SUBSETS OF Z_0(C_7^4) FIRST!!
    """
    print("\n=== 2. TESTING Z_0(C_7^4) FULL LEVEL-1 PSD FEASIBILITY ===")
    q, n = 7, 4
    z0 = [xi for xi in product(range(q), repeat=n)
          if any(c != 0 for c in xi) and any(c == 3 or c == 4 for c in xi)]
    edges = [s for s in product([-1, 0, 1], repeat=n) if any(c != 0 for c in s)]
    m = len(z0)
    z0_arr = np.array(z0, dtype=np.int32)
    seen = set()
    rows, rhs = [], []
    for s in edges:
        neg_s = tuple(-c for c in s)
        if neg_s in seen: continue
        seen.add(s)
        angs = (2.0 * np.pi / q) * ((z0_arr @ np.array(s, dtype=np.int32)) % q)
        rows.append(np.cos(angs)); rhs.append(-1.0)
        rows.append(np.sin(angs)); rhs.append(0.0)
    Emat = np.array(rows)
    rhs = np.array(rhs)

    orbits = {}
    for idx, xi in enumerate(z0):
        o = tuple(sorted([min(c, 7-c) for c in xi]))
        orbits.setdefault(o, []).append(idx)
    killed4 = {(0,0,0,3), (0,0,1,3), (0,0,2,3), (0,1,1,3)}
    surv = sorted(set(orbits.keys()) - killed4)

    # First check: which SMALL subsets of surviving orbits are LP-feasible?
    # Check each single orbit, and check minimum-support LP solution!
    print("  Checking which small subsets of the 16 surviving orbits of Z_0(C_7^4) are LP-feasible:")
    for o in surv:
        keep = orbits[o]
        res = linprog(np.zeros(len(keep)), A_eq=Emat[:, keep], b_eq=rhs, bounds=(0, 1.0), method='highs')
        if res.success:
            print(f"    SINGLE ORBIT {o} (sz {len(keep)}): LP FEASIBLE! sum={res.x.sum():.6f}")

    # Find a sparse feasible LP solution on the 1576 surviving modes!
    keep_all = [i for o in surv for i in orbits[o]]
    # Minimize L1? Note sum(p) is FIXED = 7^4/theta_7^4 - 1 = 18.818051!
    # Minimize weighted random objective to get an extreme vertex (<= 80 nonzeros!)
    rng = np.random.default_rng(123)
    c_rand = rng.random(len(keep_all))
    res = linprog(c_rand, A_eq=Emat[:, keep_all], b_eq=rhs, bounds=(0, 1.0), method='highs')
    if res.success:
        nz = np.where(res.x > 1e-8)[0]
        ones = np.where(res.x > 1.0 - 1e-6)[0]
        print(f"  Extreme vertex of Z_0(C_7^4) LP: {len(nz)} nonzeros, {len(ones)} entries == 1.0, sum = {res.x.sum():.6f} (tgt {7**4/lovasz_theta(7)**4 - 1:.6f})")
        # Wait: check if the 16 surviving orbits admit a B_4-INVARIANT feasible p!
        # For a B_4-invariant p, p[i] = x_o for i in orbit o!
        # Let's check what sum_o |o| x_o = 18.818 gives, AND check if we can build a B_4-invariant PSD G!
        orb_cols = []
        for o in surv:
            orb_cols.append(Emat[:, orbits[o]].sum(axis=1))
        E_orb = np.column_stack(orb_cols)
        res_o = linprog(np.zeros(len(surv)), A_eq=E_orb, b_eq=rhs, bounds=(0, 1.0), method='highs')
        print(f"  B_4-invariant LP on 16 surviving orbits: feasible={res_o.success}")
        if res_o.success:
            for o, val in zip(surv, res_o.x):
                if val > 1e-7:
                    print(f"    orbit {str(o):14s} (sz {len(orbits[o]):3d}): x_o = {val:.6f}")

    # EVEN BETTER: Test FULL Level-1 PSD (`G >> 0, G >= 0, G_ii = G_0i`) on a small ~40-mode
    # or 64-mode feasible subset (or the 16x16 orbit-summed PSD condition + Schur complement)!
    # Wait: For ANY B_4-invariant G >> 0 on Z_0(C_7^4), let H_{o, o'} = sum_{i in o, j in o'} G_{i, j} / sqrt(|o||o'|)
    # (17x17 matrix, trivial irrep block of G!).
    # Wait: What if we test ACTUAL Level-1 PSD on the ~80-mode support of a sparse feasible p?!
    # Even better: pick a B_4-invariant subset of modes with ~100 modes (e.g. orbit (1,1,1,3) [64] + (0,0,3,3) [24] + ...)!
    # Let's check which pairs/triples of small orbits are LP-feasible!
    small_orbs = [o for o in surv if len(orbits[o]) <= 96]
    print(f"  Small surviving orbits (size <= 96): {[(o, len(orbits[o])) for o in small_orbs]}")
    keep_sm = [i for o in small_orbs for i in orbits[o]]
    res_sm = linprog(np.zeros(len(keep_sm)), A_eq=Emat[:, keep_sm], b_eq=rhs, bounds=(0, 1.0), method='highs')
    print(f"  Union of all small surviving orbits ({len(keep_sm)} modes): LP feasible={res_sm.success}")

    # Check if there is ANY subset of <= 120 modes that is Level-1 PSD feasible?
    # Wait: First test whether the 1-orbit (1,1,1,3) + (2,2,2,3) + (3,3,3,3) [144 modes] or similar is LP-feasible!
    for name, olist in [
        ("full-wt34", [(1,1,1,3),(2,2,2,3),(3,3,3,3),(1,1,3,3),(2,2,3,3),(1,3,3,3),(2,3,3,3)]),
        ("no-zero-coord", [o for o in surv if 0 not in o]),
        ("with-1-zero", [o for o in surv if o.count(0) <= 1]),
    ]:
        kp = [i for o in olist for i in orbits[o]]
        r_test = linprog(np.zeros(len(kp)), A_eq=Emat[:, kp], b_eq=rhs, bounds=(0, 1.0), method='highs')
        print(f"    Subset {name:16s} ({len(kp):4d} modes): LP feasible={r_test.success}")

def test_fourier_level2_c7_1():
    """
    Verify on C_7^1 (FULL support, all 7 frequencies!) that adding the Level-2 (degree-2 word)
    left-multiplication constraint Q(a) * (sum_b omega^{b*s} Q(b)) = 0 in the tracial moment matrix
    immediately snaps max lambda from theta_7 = 3.317667 down to EXACT 3.000000!
    """
    print("\n=== 3. FULL-SUPPORT FOURIER Q(xi) LEVEL-2 TRACIAL SDP ON C_7^1 ===")
    # Words of length <= 2 in {Q_0, ..., Q_6} (with Q_i^2 = Q_i):
    # Basis B = [I] + [Q_i : i=0..6] + [Q_i Q_j : i != j] => size 1 + 7 + 42 = 50!
    # Wait: even smaller! By Z_7 shift symmetry of Q(xi) -> Q(xi + a), we can solve directly
    # with basis [I] + [Q_0..Q_6] + [Q_0 Q_1, ..., Q_0 Q_6] (size 14!) OR full 50x50!
    # Wait: check full 50x50 — 50x50 is TINY for CLARABEL (< 0.1s)!
    # Wait: in a tracial moment matrix M[u, v] = tau(u^* v):
    # For u = Q_i Q_j, u^* = Q_j Q_i.
    # For M indexed by words of length <= 2, entries tau(w) are words of length <= 4,
    # reduced cyclically and by Q_i^2 = Q_i!
    # Let's check Z_7-invariant full Level-2 on C_7^1!
    q = 7
    def canon(word):
        # Reduce adjacent duplicates cyclically, then pick lex-min cyclic rotation
        # AND note tau(w^*) = conj(tau(w)): if we work with REAL moment matrix (since Q_i can be chosen
        # conjugate-symmetric Q(-i) = Q(i)^T or just real symmetric? Wait: for C_7, real Q_i exist for alpha=3!),
        # let's keep COMPLEX Hermitian M (or real symmetric for reverse-invariant tau(w) = tau(w^rev))!
        # Wait: in a general tracial vN algebra, tau(Q_i Q_j Q_k) can be complex (tau(w^rev) = conj(tau(w))).
        # Let's reduce w by removing adjacent equal letters cyclically:
        w = list(word)
        changed = True
        while changed and len(w) > 0:
            changed = False
            # remove consecutive duplicates
            nw = [w[0]]
            for x in w[1:]:
                if x != nw[-1]:
                    nw.append(x)
                else:
                    changed = True
            w = nw
            if len(w) > 1 and w[0] == w[-1]:
                w.pop()
                changed = True
        if not w:
            return ()
        # Cyclic canonical representative
        n_w = len(w)
        rots = [tuple(w[k:] + w[:k]) for k in range(n_w)]
        # Also Z_7 shift invariance: xi -> xi + a mod 7 (exact by averaging direct sum over shifts!)
        shifted = []
        for r in rots:
            for a in range(q):
                shifted.append(tuple((x + a) % q for x in r))
        # Also sign flip xi -> -xi mod 7 (exact by direct sum!)
        all_sym = list(shifted)
        for r in shifted:
            all_sym.append(tuple((-x) % q for x in r))
        return min(all_sym)

    # Basis of words of length <= 2:
    basis = [()] + [(i,) for i in range(q)] + [(i, j) for i in range(q) for j in range(q) if i != j]
    nb = len(basis)
    # Note: with xi -> -xi AND reverse-conjugation, let's check if every word equals its reverse under Z_7 + flip!
    # Wait: for length <= 4, is every 4-tuple equivalent to its reverse under cyclic shift + Z_7 shift + sign flip?
    # E.g. (0,1,2,4) rev is (4,2,1,0) ~ (0,4,2,1) flip (0,3,5,6) shift+1 (1,4,6,0)~(0,1,4,6) != (0,1,2,4)!
    # So keep complex Hermitian! Map canonical word w to (canon(w), conj_flag) where we pair w with w^rev!
    var_map = {}
    def get_key(word):
        cw = canon(word)
        crev = canon(word[::-1])
        if cw <= crev:
            return cw, False  # value = re + i*im (if cw == crev, im = 0!)
        else:
            return crev, True  # value = re - i*im

    keys = set()
    entries = [[None]*nb for _ in range(nb)]
    for r, u in enumerate(basis):
        ustar = u[::-1]
        for c_idx, v in enumerate(basis):
            k, is_conj = get_key(ustar + v)
            keys.add(k)
            entries[r][c_idx] = (k, is_conj)
    keys = sorted(keys)
    k_to_id = {k: i for i, k in enumerate(keys)}
    self_rev = {k for k in keys if canon(k[::-1]) == k}
    print(f"  C_7^1 Fourier Level-2: basis={nb}, unique Z_7/flip-sym words={len(keys)} ({len(self_rev)} real)")

    # Build linear constraints:
    # For EVERY u of length <= 1 (i.e. I, Q_0..Q_6) and EVERY v of length <= 2 (wait: u* L_s v has length <= 4,
    # so for u, v of length <= 1, u^* L_s v has length <= 3! Even for u of length <= 2 and v = (), length <= 3!):
    # Actually: L_s = sum_{a=0}^6 omega^{a*s} Q_a = 0 for s=1,6; and L_0 = sum_a Q_a - (7/lam) I = 0!
    # In the moment matrix, L_s = 0 means for EVERY word w of length <= 3 (so w * Q_a has length <= 4),
    # tau(w * L_s) = 0!!
    # Let's check for ALL basis words w of length <= 2 (so tau(w * L_s) uses length <= 3) AND length 3?
    # Just use w = u^* v for all u of length <= 1, v of length <= 2 (length <= 3 -> w * Q_a has length <= 4, ALREADY IN keys!).
    # Wait: even simpler, test ALL pairs (u_idx, v_idx) where len(u)+len(v) <= 3? Just test all words w of length <= 3!
    # Wait: collect all unique canonical words w of length <= 3 that can be multiplied by Q_a and stay in `keys`!
    test_words = [()] + [(i,) for i in range(q)] + [(i, j) for i in range(q) for j in range(q) if i != j]
    # Also add representative length-3 words (0, i, j) -> by Z_7 shift that covers all length-3 words!
    for i in range(1, q):
        for j in range(q):
            if j != i and j != 0:
                test_words.append((0, i, j))
    # Filter to words whose product with every Q_a lands in `keys`
    valid_w = []
    for w in test_words:
        if all(get_key(w + (a,))[0] in k_to_id for a in range(q)):
            valid_w.append(w)

    omega = np.exp(2j * np.pi / q)

    def check_c7_l2(lam):
        mu = q / lam
        re_v = cp.Variable(len(keys))
        im_v = cp.Variable(len(keys))
        cons = [re_v[k_to_id[()]] == 1.0]
        for k in self_rev:
            cons.append(im_v[k_to_id[k]] == 0.0)
        # Build Mr, Mi (nb x nb)
        Mr_rows, Mi_rows = [], []
        for r in range(nb):
            rr, ri = [], []
            for c_idx in range(nb):
                k, is_conj = entries[r][c_idx]
                kid = k_to_id[k]
                rr.append(re_v[kid])
                ri.append(-im_v[kid] if is_conj else im_v[kid])
            Mr_rows.append(cp.hstack(rr))
            Mi_rows.append(cp.hstack(ri))
        Mr = cp.vstack(Mr_rows)
        Mi = cp.vstack(Mi_rows)
        cons.append(cp.bmat([[Mr, -Mi], [Mi, Mr]]) >> 0)

        # Operator equations tau(w * L_0) = 0 and tau(w * L_1) = 0 (s=1 and s=6)
        # Deduplicate linear equations on (re_v, im_v)!
        eq_mat = []
        for w in valid_w:
            # L_0: sum_a tau(w Q_a) - mu * tau(w) = 0
            row_r = np.zeros(2 * len(keys))
            row_i = np.zeros(2 * len(keys))
            kw, cw = get_key(w); kwid = k_to_id[kw]
            row_r[kwid] -= mu
            row_i[len(keys) + kwid] -= (-mu if cw else mu)
            for a in range(q):
                ka, ca = get_key(w + (a,)); kaid = k_to_id[ka]
                row_r[kaid] += 1.0
                row_i[len(keys) + kaid] += (-1.0 if ca else 1.0)
            eq_mat.extend([row_r, row_i])
            # L_1 (s=1): sum_a omega^a tau(w Q_a) = 0 (complex => 2 real eqs)
            for s_val in [1, 6]:
                rr = np.zeros(2 * len(keys))
                ri = np.zeros(2 * len(keys))
                for a in range(q):
                    ka, ca = get_key(w + (a,)); kaid = k_to_id[ka]
                    c_a = np.cos(2*np.pi*a*s_val/q)
                    s_a = np.sin(2*np.pi*a*s_val/q)
                    sgn = -1.0 if ca else 1.0
                    # (c_a + i s_a)(re + i sgn im) = (c_a re - s_a sgn im) + i (s_a re + c_a sgn im)
                    rr[kaid] += c_a
                    rr[len(keys) + kaid] += -s_a * sgn
                    ri[kaid] += s_a
                    ri[len(keys) + kaid] += c_a * sgn
                eq_mat.extend([rr, ri])
        E_eq = np.array(eq_mat)
        # Row-reduce via SVD to keep only independent eqs!
        U, S, Vt = np.linalg.svd(E_eq, full_matrices=False)
        rk = int(np.sum(S > 1e-10))
        E_ind = Vt[:rk]
        z = cp.hstack([re_v, im_v])
        cons.append(E_ind @ z == 0.0)
        prob = cp.Problem(cp.Minimize(0), cons)
        prob.solve(solver=cp.CLARABEL)
        return prob.status in ('optimal', 'optimal_inaccurate')

    lo, hi = 2.0, lovasz_theta(7)
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if check_c7_l2(mid): lo = mid
        else: hi = mid
    print(f"  Full-support Fourier Level-2 on C_7^1: max lambda = {0.5*(lo+hi):.8f} (exact alpha_tr = 3.00000000, theta_7 = {lovasz_theta(7):.8f})")

if __name__ == '__main__':
    exact_farkas_c7_2_and_3()
    test_z0_c7_4_psd()
    test_fourier_level2_c7_1()
