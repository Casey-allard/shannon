"""
Track A - Attack 1 (Deep):
1. Exact Galois / algebraic check of Z_0(C_7^n) commuting and non-commuting obstructions (n=1,2,3,4).
2. Exact Level-1 Tracial Moment SDP on Z_0(C_7^3) (both psd_only and with_2pt).
3. Exact FULL-SUPPORT (all q^n frequencies!) Fourier-Dual Q(xi) Level-1 SDP on:
   C_5^1, C_7^1, C_5^2 [Gate G1], C_7^2, C_5^3, G_27 [if Cayley: F_3^3!].
   Wait: G_27 IS a Cayley graph on Z_3^3 (Schlafli complement? Wait: check if G_27 is Cayley on F_3^3!).
4. Check which exact subset of constraints killed Z_0(C_7^2) (just G>=0? or G_ij <= G_0i? or G_0i+G_0j-G_ij <= 1?).
5. Check exact quantitative gap 1 - lambda / theta_7^2 vs off-Z_0 leakage epsilon!
"""
import numpy as np
import cvxpy as cp
from itertools import product

def lovasz_theta(q):
    return q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))

def galois_analysis_c7():
    print("=== 1. EXACT GALOIS CONJUGATE ANALYSIS OF Z_0(C_7^n) WEIGHTS ===")
    # k = 1, 2, 3 correspond to the three Galois embeddings of Q(cos(pi/7)):
    # c_m = cos(m*pi/7) for m=1, 2, 3? Actually cos(2*pi/7), cos(4*pi/7), cos(6*pi/7).
    # Standard embedding: theta = pi/7, beta0 = 1/(2 cos(pi/7)).
    # Embeddings send pi/7 -> 2*pi/7 -> 3*pi/7 (Wait: 2*pi/7 -> 4*pi/7 -> 6*pi/7 = -pi/7? Careful!).
    # Exact cyclotomic embeddings sigma_a: zeta_7 -> zeta_7^a for a in {1, 2, 3}.
    # Note cos(pi/7) = -cos(6*pi/7) = -(zeta^3 + zeta^{-3})/2.
    # Under sigma_a: cos(2*pi*k/7) -> cos(2*pi*k*a/7), and cos(pi/7) = -cos(6*pi/7) -> -cos(6*pi*a/7).
    for a in [1, 2, 3]:
        c_pi7 = -np.cos(6 * np.pi * a / 7)
        beta0 = 1.0 / (2.0 * c_pi7)
        Z0 = 1.0 + 2.0 * beta0
        Z1 = 1.0 + 2.0 * beta0 * np.cos(2 * np.pi * a / 7)
        Z2 = 1.0 + 2.0 * beta0 * np.cos(4 * np.pi * a / 7)
        Z3 = 1.0 + 2.0 * beta0 * np.cos(6 * np.pi * a / 7)
        u1 = Z1 / Z0
        u2 = Z2 / Z0
        print(f"  Embedding a={a}: beta0={beta0:+.8f}, u1={u1:+.8f}, u2={u2:+.8f}, Z3/Z0={Z3/Z0:+.2e}, beta0/u2={beta0/u2:+.8f}, 1+beta0={1+beta0:+.8f}")

    # Wait: Look at embedding a=2 and a=3!
    # Check whether ANY nonnegative integer combination sum_{a,b} n_{a,b} u1^a u2^b = beta0 is possible for ANY n!
    # In embedding a=3: check signs of u1, u2, beta0!
    print("  Check algebraic identities:")
    a = 1
    c_pi7 = -np.cos(6 * np.pi / 7)
    beta0 = 1.0 / (2.0 * c_pi7)
    u1 = (1 + 2 * beta0 * np.cos(2 * np.pi / 7)) / (1 + 2 * beta0)
    u2 = (1 + 2 * beta0 * np.cos(4 * np.pi / 7)) / (1 + 2 * beta0)
    print(f"    u1 = {u1:.12f}, 1/(2 cos(2pi/7))? no, 2 cos(2pi/7) = {2*np.cos(2*np.pi/7):.12f}, 1/(2cos(2pi/7))={1/(2*np.cos(2*np.pi/7)):.12f}")
    print(f"    u2 = {u2:.12f}, u1*u2 = {u1*u2:.12f}, beta0/u2 - (1+beta0) = {beta0/u2 - (1+beta0):.2e}")
    # Check small n for integer combinations sum_{i+j <= n-1} c_{ij} u1^i u2^j = beta0 (in ALL 3 embeddings simultaneously!)
    # Express 1, u1, u2, beta0 in Q-basis {1, beta0, beta0^2}!
    # Minimal poly of beta0 = 1/(2 cos(pi/7)): let x = 2 cos(pi/7), x^3 - x^2 - 2x + 1 = 0 => beta0^3 - 2 beta0^2 - beta0 + 1 = 0!
    print(f"    minpoly check beta0^3 - 2*beta0^2 - beta0 + 1 = {beta0**3 - 2*beta0**2 - beta0 + 1:.2e}")
    # Solve for u1, u2 in basis {1, beta0, beta0^2} using the 3 embeddings:
    Bmat = []
    u1v, u2v = [], []
    for aa in [1, 2, 3]:
        b = 1.0 / (-2.0 * np.cos(6 * np.pi * aa / 7))
        Z0 = 1.0 + 2.0 * b
        u1v.append((1.0 + 2.0 * b * np.cos(2 * np.pi * aa / 7)) / Z0)
        u2v.append((1.0 + 2.0 * b * np.cos(4 * np.pi * aa / 7)) / Z0)
        Bmat.append([1.0, b, b**2])
    Bmat = np.array(Bmat)
    c_u1 = np.linalg.solve(Bmat, u1v)
    c_u2 = np.linalg.solve(Bmat, u2v)
    print(f"    u1 in {{1, b, b^2}}: {np.round(c_u1, 6)}  (exact: 1 + b - b^2? check: {1 + beta0 - beta0**2:.12f} vs {u1:.12f})")
    print(f"    u2 in {{1, b, b^2}}: {np.round(c_u2, 6)}  (exact: 2b - b^2? check: {2*beta0 - beta0**2:.12f} vs {u2:.12f})")
    # WHOA! Let's check exact integer combinations for u1^i u2^j in Z[beta0]!

def ablation_z0_c7_2():
    """Find EXACTLY which minimal subset of 2-point constraints kills Z_0(C_7^2)!"""
    print("\n=== 2. ABLATION OF CONSTRAINTS KILLING Z_0(C_7^2) ===")
    q, n = 7, 2
    th = lovasz_theta(q)
    rhs0 = (q**n) / (th**n) - 1.0
    h = q // 2
    z0 = [xi for xi in product(range(q), repeat=n)
          if any(c != 0 for c in xi) and any(c == h or c == q - h for c in xi)]
    edges = [s for s in product([-1, 0, 1], repeat=n) if any(c != 0 for c in s)]
    m = len(z0)
    rows = []
    r0 = np.ones(m + 1); r0[0] = -rhs0; rows.append(r0)
    seen = set()
    for s in edges:
        neg_s = tuple(-c for c in s)
        if neg_s in seen: continue
        seen.add(s)
        rc = np.zeros(m + 1); rs = np.zeros(m + 1); rc[0] = 1.0
        for idx, xi in enumerate(z0):
            ang = 2.0 * np.pi * (sum(xi[d] * s[d] for d in range(n)) % q) / q
            rc[idx + 1] = np.cos(ang); rs[idx + 1] = np.sin(ang)
        rows.extend([rc, rs])
    A = np.array(rows)
    _, S, Vt = np.linalg.svd(A, full_matrices=True)
    rk = int(np.sum(S > 1e-10))
    N = Vt[rk:].T
    d = N.shape[1]

    for mode in ["psd_only", "G_ge_0_only", "G_ge_0_and_le_diag", "G_ge_0_and_union_le_1", "all_2pt"]:
        Y = cp.Variable((d, d), symmetric=True)
        G = N @ Y @ N.T
        cons = [Y >> 0, G[0, 0] == 1.0] + [G[i, i] == G[0, i] for i in range(1, m + 1)]
        if mode in ("G_ge_0_only", "G_ge_0_and_le_diag", "G_ge_0_and_union_le_1", "all_2pt"):
            cons.append(G >= 0.0)
        if mode in ("G_ge_0_and_le_diag", "all_2pt"):
            for i in range(1, m + 1):
                for j in range(i + 1, m + 1):
                    cons.append(G[i, j] <= G[0, i])
                    cons.append(G[i, j] <= G[0, j])
        if mode in ("G_ge_0_and_union_le_1", "all_2pt"):
            for i in range(1, m + 1):
                for j in range(i + 1, m + 1):
                    cons.append(G[0, i] + G[0, j] - G[i, j] <= 1.0)
        prob = cp.Problem(cp.Minimize(cp.trace(Y)), cons)
        prob.solve(solver=cp.CLARABEL)
        print(f"  Z_0(C_7^2) [{mode:22s}]: {prob.status}")

def test_z0_c7_3():
    """Test exact Level-1 SDP on Z_0(C_7^3) (m=217 modes, B_3 symmetry-reduced or full!)."""
    print("\n=== 3. EXACT LEVEL-1 TRACIAL MOMENT SDP ON Z_0(C_7^3) ===")
    # Note: Even WITHOUT symmetry reduction, let's check nullspace size!
    # m = 343 - 125 - 1 = 217, edges = 26 => 27 linear eqs, rank(A) = 26 => nullity = 192.
    #Wait: a 192x192 SDP with 217^2 = 47,000 scalar inequalities would be slow without B_3 symmetry!
    # WITH B_3 symmetry (order 48: sign flips + coordinate permutations):
    # First check: since the problem is convex and B_3-invariant, ANY feasible G can be averaged over B_3
    # to produce a B_3-invariant feasible G! (Both Y >> 0, G >= 0, G_ii = G_0i, G_ij <= G_0i, and
    # G_0i + G_0j - G_ij <= 1 are ALL CONVEX and B_3-INVARIANT!)
    # WAIT A SECOND! That's 100% EXACT (zero relaxation loss!):
    # Feasible(full) <=> Feasible(B_3-invariant)!
    # Even better: let's check G >= 0 ONLY (just LP on columns p_eta!) FIRST!
    # Wait: our 10-line hand proof on Z_0(C_7^2) showed:
    # For EVERY eta with tau(Q(eta)) > 0, the single column p_eta(xi) = G(xi, eta)/G(0, eta) satisfies:
    #   p >= 0, supp(p) subset Z_0, p(0) = 1, p(eta) = 1, sum_xi omega^{xi.s} p(xi) = 0 on E!
    # THAT IS A TINY 217-VARIABLE LINEAR PROGRAM (ONE PER B_3-ORBIT OF Z_0(C_7^3)!)!
    # Let's solve max p(eta) over that LP for EVERY B_3-orbit of Z_0(C_7^3) AND Z_0(C_7^2)!!
    for n in [2, 3]:
        q = 7
        h = 3
        z0 = [xi for xi in product(range(q), repeat=n)
              if any(c != 0 for c in xi) and any(c == h or c == q - h for c in xi)]
        edges = [s for s in product([-1, 0, 1], repeat=n) if any(c != 0 for c in s)]
        m = len(z0)
        # Build real edge matrix Emat: Emat @ p = -rhs_e (where p[0] = 1 fixed)
        rows = []
        rhs = []
        seen = set()
        for s in edges:
            neg_s = tuple(-c for c in s)
            if neg_s in seen: continue
            seen.add(s)
            rc = np.zeros(m); rs = np.zeros(m)
            for idx, xi in enumerate(z0):
                ang = 2.0 * np.pi * (sum(xi[d] * s[d] for d in range(n)) % q) / q
                rc[idx] = np.cos(ang); rs[idx] = np.sin(ang)
            rows.append(rc); rhs.append(-1.0)
            rows.append(rs); rhs.append(0.0)
        Emat = np.array(rows)
        rhs = np.array(rhs)
        # Orbits of Z_0(C_7^n) under B_n:
        orbits = {}
        for idx, xi in enumerate(z0):
            o = tuple(sorted([min(c, 7 - c) for c in xi]))
            orbits.setdefault(o, []).append(idx)
        print(f"\n  LP max p(eta) on Lovasz face Z_0(C_7^{n}) (p>=0, p(0)=1, p_hat|_E=0):")
        print(f"  (ANY orbit with max p(eta) < 1 is FORCED TO HAVE Q(eta) == 0 IN EVERY TRACIAL vN ALGEBRA!)")
        surviving_orbits = []
        from scipy.optimize import linprog
        for o, idxs in sorted(orbits.items()):
            target_idx = idxs[0]
            c_obj = np.zeros(m)
            c_obj[target_idx] = -1.0  # maximize p[target_idx]
            res = linprog(c_obj, A_eq=Emat, b_eq=rhs, bounds=(0, None), method='highs')
            max_val = -res.fun if res.success else -1.0
            status = "KILLED (Q=0)!" if max_val < 1.0 - 1e-7 else "SURVIVES (>=1)"
            if max_val >= 1.0 - 1e-7:
                surviving_orbits.append(o)
            print(f"    Orbit {str(o):12s} (size {len(idxs):3d}): max p(eta) = {max_val:.8f}  --> {status}")

        # NOW ITERATE! Set Q(eta) = 0 on ALL killed orbits and re-run LP on surviving orbits!
        print(f"  Iterative pruning on Z_0(C_7^{n}) (setting killed orbits to 0):")
        alive = set(range(m))
        killed_orbits = set()
        for it in range(10):
            changed = False
            for o, idxs in sorted(orbits.items()):
                if o in killed_orbits:
                    continue
                target_idx = idxs[0]
                bounds = [(0, None) if i in alive else (0, 0) for i in range(m)]
                c_obj = np.zeros(m); c_obj[target_idx] = -1.0
                res = linprog(c_obj, A_eq=Emat, b_eq=rhs, bounds=bounds, method='highs')
                if not res.success:
                    print(f"    Iter {it+1}: LP INFEASIBLE! ENTIRE FACE Z_0(C_7^{n}) KILLED BY PURE LP PRUNING!")
                    alive = set()
                    changed = True
                    break
                max_val = -res.fun
                if max_val < 1.0 - 1e-7:
                    killed_orbits.add(o)
                    for i in idxs: alive.discard(i)
                    print(f"    Iter {it+1}: Orbit {str(o):12s} max p(eta) = {max_val:.8f} < 1 --> KILLED!")
                    changed = True
            if not alive or not changed:
                break
        if alive:
            rem_orbs = sorted(set(orbits.keys()) - killed_orbits)
            print(f"    Surviving orbits after LP pruning: {rem_orbs} ({len(alive)} modes)")
            # Also check with p <= 1 (since tau(Q_xi Q_eta)/tau(Q_eta) <= 1 ALWAYS!)
            print(f"  Re-testing with p(xi) <= 1 (exact universal bound tau(Q_xi Q_eta) <= tau(Q_eta)!):")
            alive2 = set(range(m))
            killed2 = set()
            for it in range(10):
                changed = False
                for o, idxs in sorted(orbits.items()):
                    if o in killed2: continue
                    target_idx = idxs[0]
                    bounds = [(0, 1.0) if i in alive2 else (0, 0) for i in range(m)]
                    c_obj = np.zeros(m); c_obj[target_idx] = -1.0
                    res = linprog(c_obj, A_eq=Emat, b_eq=rhs, bounds=bounds, method='highs')
                    if not res.success:
                        print(f"    [0<=p<=1] Iter {it+1}: LP INFEASIBLE! ENTIRE FACE Z_0(C_7^{n}) KILLED!")
                        alive2 = set(); changed = True; break
                    max_val = -res.fun
                    if max_val < 1.0 - 1e-7:
                        killed2.add(o)
                        for i in idxs: alive2.discard(i)
                        print(f"    [0<=p<=1] Iter {it+1}: Orbit {str(o):12s} max p(eta) = {max_val:.8f} < 1 --> KILLED!")
                        changed = True
                if not alive2 or not changed:
                    break
            if alive2:
                rem2 = sorted(set(orbits.keys()) - killed2)
                print(f"    [0<=p<=1] Surviving orbits: {rem2} ({len(alive2)} modes)")
                # Check if 0<=p<=1 is even feasible on surviving modes!
                bounds = [(0, 1.0) if i in alive2 else (0, 0) for i in range(m)]
                res = linprog(np.zeros(m), A_eq=Emat, b_eq=rhs, bounds=bounds, method='highs')
                print(f"    [0<=p<=1] Feasibility on surviving modes: {res.success}")

def full_support_q_level1(q, n, use_2pt=True, force_commuting=False):
    """
    FULL-SUPPORT (ALL q^n frequencies!) Fourier-Dual Q(xi) Level-1 Tracial SDP!
    Variables: symmetric G of size (N+1) x (N+1) indexed by {I} U Z_q^n!
    Wait: G[0,0] = 1, G[0, xi] = G[xi, xi] = tau(Q(xi)) in [0, 1].
    Linear relations:
      (1) sum_xi Q(xi) = (q^n / lambda) * I  <=>  sum_xi G[j, xi] = (q^n / lambda) G[j, 0] for all j.
          WAIT: let mu = q^n / lambda! Then G[j, 0] * mu = sum_xi G[j, xi] is BILINEAR in (mu, G)
          UNLESS we rescale G_tilde := (1/mu) G? No, G[0,0] = 1 and G[i,i] = G[0,i] is quadratic in scale!
          WAIT: Even simpler — BISECT on lambda (or set fixed mu = q^n / lambda and test feasibility,
          OR maximize sum_xi G[0, xi]?? NO, for fixed mu it's a pure linear constraint!).
          Actually wait: let H = mu * G? No, let's check:
          In the original normalization:
          - sum_xi Q(xi) = mu * I  (where mu = q^n / lambda, we want to MINIMIZE mu = MAXIMIZE lambda!)
          - For fixed mu, A(mu) @ G == 0 is LINEAR in G!
          So binary search on mu (20 iterations = 6 digits precision, each SDP takes 0.05s on C_7^2)!
    """
    verts = list(product(range(q), repeat=n))
    N = len(verts)
    edges = [s for s in product([-1, 0, 1], repeat=n) if any(c != 0 for c in s)]

    # Build edge rows (independent of mu!): 0 * I + sum_xi omega^{xi.s} Q(xi) = 0
    # Wait: for full support, Q(0) is NOT necessarily I! It's just another projection Q(0)!
    # Basis is [I, Q(v_0), Q(v_1), ..., Q(v_{N-1})], size N+1!
    e_rows = []
    seen = set()
    for s in edges:
        neg_s = tuple(-c for c in s)
        if neg_s in seen: continue
        seen.add(s)
        rc = np.zeros(N + 1); rs = np.zeros(N + 1)
        for idx, xi in enumerate(verts):
            ang = 2.0 * np.pi * (sum(xi[d] * s[d] for d in range(n)) % q) / q
            rc[idx + 1] = np.cos(ang); rs[idx + 1] = np.sin(ang)
        e_rows.extend([rc, rs])
    E_mat = np.array(e_rows)

    def check_feasible(lam):
        mu = (q**n) / lam
        r0 = np.ones(N + 1); r0[0] = -mu
        A = np.vstack([r0, E_mat])
        _, S, Vt = np.linalg.svd(A, full_matrices=True)
        rk = int(np.sum(S > 1e-10))
        Null = Vt[rk:].T
        d = Null.shape[1]
        Y = cp.Variable((d, d), symmetric=True)
        G = Null @ Y @ Null.T
        cons = [Y >> 0, G[0, 0] == 1.0]
        for i in range(1, N + 1):
            cons.append(G[i, i] == G[0, i])
        if use_2pt:
            cons.append(G >= 0.0)
            # Vectorized 2-pt bounds: G[1:,1:] <= diag_row, G[1:,1:] <= diag_col, diag_i + diag_j - G_ij <= 1
            diag_v = G[0, 1:]
            # Broadcasting in CVXPY:
            Dmat = cp.vstack([diag_v for _ in range(N)])
            cons.append(G[1:, 1:] <= Dmat)
            cons.append(G[1:, 1:] <= Dmat.T)
            cons.append(Dmat + Dmat.T - G[1:, 1:] <= 1.0)
        prob = cp.Problem(cp.Minimize(cp.trace(Y)), cons)
        try:
            prob.solve(solver=cp.CLARABEL)
            return prob.status in ('optimal', 'optimal_inaccurate')
        except Exception:
            prob.solve(solver=cp.SCS, eps=1e-8, max_iters=20000)
            return prob.status in ('optimal', 'optimal_inaccurate')

    th = lovasz_theta(q) ** n
    # Binary search for max lambda in [1.0, th]
    lo, hi = 1.0, th
    # Quick check at th
    if check_feasible(th - 1e-7):
        return th
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if check_feasible(mid):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

if __name__ == '__main__':
    galois_analysis_c7()
    ablation_z0_c7_2()
    test_z0_c7_3()
    print("\n=== 4. FULL-SUPPORT FOURIER-DUAL Q(xi) LEVEL-1 MAX LAMBDA ===")
    for (q, n) in [(5, 1), (7, 1), (5, 2), (7, 2)]:
        lam_psd = full_support_q_level1(q, n, use_2pt=False)
        lam_2pt = full_support_q_level1(q, n, use_2pt=True)
        th = lovasz_theta(q) ** n
        print(f"  C_{q}^{n}: theta={th:.6f} | Q-Level1(PSD)={lam_psd:.6f} | Q-Level1(2pt)={lam_2pt:.6f} | ratio={lam_2pt/th:.6f}")
