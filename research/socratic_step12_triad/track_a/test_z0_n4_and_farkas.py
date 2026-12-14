"""
Track A - Attack 1 (Part 2):
1. Test Z_0(C_7^n) LP pruning for n = 2, 3, 4 (and C_5^2, C_5^3 as Gate G1!).
2. Extract EXACT Farkas dual certificates for Z_0(C_7^2) and Z_0(C_7^3).
3. Quantitative stability test: allow off-Z_0 leakage sum_{xi not in Z_0} Z_hat(xi) p(xi) = delta * (7/th)^n
   (corresponding to lambda = theta^n / (1 + delta)!), and compute the EXACT MINIMUM delta_min(n)
   needed for ANY projection family with Q(0) = I (i.e. p_eta(eta) = 1) to survive LP pruning!
   Check how lambda_max(n)^{1/n} = theta / (1 + delta_min(n))^{1/n} scales with n = 1, 2, 3, 4!
"""
import numpy as np
from scipy.optimize import linprog
from itertools import product

def lovasz_theta(q):
    return q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))

def z1_hat(q):
    beta0 = 1.0 / (2.0 * np.cos(np.pi / q))
    vals = np.array([1.0 + 2.0 * beta0 * np.cos(2.0 * np.pi * k / q) for k in range(q)])
    vals[np.abs(vals) < 1e-13] = 0.0
    return vals

def test_z0_pruning(q, n, use_upper_1=False):
    h = q // 2
    z0 = [xi for xi in product(range(q), repeat=n)
          if any(c != 0 for c in xi) and any(c == h or c == q - h for c in xi)]
    edges = [s for s in product([-1, 0, 1], repeat=n) if any(c != 0 for c in s)]
    m = len(z0)
    # Build real cos/sin edge matrix Emat @ p = rhs
    rows = []
    rhs = []
    seen = set()
    z0_arr = np.array(z0, dtype=np.int32)  # (m, n)
    for s in edges:
        neg_s = tuple(-c for c in s)
        if neg_s in seen: continue
        seen.add(s)
        s_arr = np.array(s, dtype=np.int32)
        dots = (z0_arr @ s_arr) % q
        angs = (2.0 * np.pi / q) * dots
        rows.append(np.cos(angs)); rhs.append(-1.0)
        rows.append(np.sin(angs)); rhs.append(0.0)
    Emat = np.array(rows)
    rhs = np.array(rhs)

    orbits = {}
    for idx, xi in enumerate(z0):
        o = tuple(sorted([min(c, q - c) for c in xi]))
        orbits.setdefault(o, []).append(idx)

    ub = 1.0 if use_upper_1 else None
    print(f"\n=== Z_0(C_{q}^{n}) LP PRUNING (m={m} modes, {len(rows)} real eqs, {len(orbits)} orbits, ub={ub}) ===")
    alive = set(range(m))
    killed = set()
    for it in range(15):
        newly_killed = []
        max_vals = {}
        infeas = False
        for o, idxs in sorted(orbits.items()):
            if o in killed:
                continue
            target = idxs[0]
            bounds = [(0.0, ub) if i in alive else (0.0, 0.0) for i in range(m)]
            c_obj = np.zeros(m); c_obj[target] = -1.0
            res = linprog(c_obj, A_eq=Emat, b_eq=rhs, bounds=bounds, method='highs')
            if not res.success:
                print(f"  Iter {it+1}: LP INFEASIBLE on orbit {o}! ENTIRE FACE Z_0(C_{q}^{n}) KILLED!")
                infeas = True
                break
            mv = -res.fun
            max_vals[o] = mv
            if mv < 1.0 - 1e-6:
                newly_killed.append((o, mv))
        if infeas:
            return "KILLED", it + 1, killed, {}
        if it == 0:
            surv0 = [(o, v) for o, v in max_vals.items() if v >= 1.0 - 1e-6]
            kill0 = [(o, v) for o, v in max_vals.items() if v < 1.0 - 1e-6]
            print(f"  Iter 1 summary: {len(kill0)} orbits killed, {len(surv0)} orbits survive initially")
            if len(orbits) <= 25:
                for o, v in sorted(max_vals.items()):
                    print(f"    {str(o):14s} (sz {len(orbits[o]):4d}): max p = {v:.6f} {'<-- KILL' if v < 1-1e-6 else ''}")
        else:
            print(f"  Iter {it+1}: killed {len(newly_killed)} more orbits: {[(o, round(v,5)) for o,v in newly_killed[:8]]}")
        if not newly_killed:
            break
        for o, _ in newly_killed:
            killed.add(o)
            for i in orbits[o]:
                alive.discard(i)
    # Final feasibility check on remaining alive modes
    bounds = [(0.0, ub) if i in alive else (0.0, 0.0) for i in range(m)]
    res = linprog(np.zeros(m), A_eq=Emat, b_eq=rhs, bounds=bounds, method='highs')
    rem_orbs = sorted(set(orbits.keys()) - killed)
    if not res.success:
        print(f"  FINAL CHECK: INFEASIBLE! ENTIRE FACE Z_0(C_{q}^{n}) KILLED!")
        return "KILLED", it + 1, killed, {}
    print(f"  SURVIVES! {len(rem_orbs)} orbits ({len(alive)} modes) remain feasible: {rem_orbs[:10]}")
    return "SURVIVES", it + 1, killed, {o: max_vals[o] for o in rem_orbs if o in max_vals}

def inspect_c7_4_commuting_and_farkas():
    """
    If Z_0(C_7^4) survives LP pruning, test:
    (a) Exact max tau(Q) or Level-1 B_4-invariant SDP on surviving orbits of Z_0(C_7^4)?
    (b) Does Z_0(C_7^4) contain an actual 0-1 commuting subset S? (Check via CP-SAT or MILP!)
    """
    pass

def test_off_face_stability(q, n):
    """
    CRITICAL SCALING TEST (Attack 1b — escaping or hitting p_F -> 0):
    Suppose {Q(xi)} on ALL q^n frequencies satisfies Q(0) = I (Wait: OR general Q(eta) with
    p_eta(Delta) = tau(Q(eta+Delta) Q(eta)) / tau(Q(eta))).
    Wait: For a balanced solution with Q(0) = I (or if we ask: what is the MAXIMUM lambda
    such that there exists a SINGLE column p >= 0 on ALL q^n frequencies with p(0) = 1,
    sum_xi omega^{xi.s} p(xi) = 0 on E, sum_xi p(xi) = q^n / lambda, AND p(eta) = 1 for
    AT LEAST ONE eta in supp(p) \ {0}, OR rather: EVERY eta in supp(p) has such a p_eta with
    p_eta(eta) = 1 AND sum_xi p_eta(xi) = q^n / lambda!!).
    HOLD EVERYTHING!! READ THAT AGAIN!!
    In Theorem 11.1 (with Q(0) = I — wait, NOT assuming Q(0) = I? No, WITH Q(0) = I OR WITHOUT?):
    Wait: WITHOUT assuming Q(0) = I, we ONLY know p_eta(0) = 1, NOT p_eta(eta) = 1!
    (Because p_eta(Delta) = tau(Q(eta+Delta) Q(eta)) / tau(Q(eta)) has p_eta(0) = 1, and at
    Delta = -eta it is tau(Q(0) Q(eta)) / tau(Q(eta)) = 1 ONLY IF Q(0) = I!)
    HOWEVER, IF Q(0) = I (which holds iff sum_x V_x has full rank... wait: Q(0) = I means
    (1/lambda) sum_x M(x) = I_b, i.e., EVERY vector in C^b is an eigenvector of M with freq 0!
    Wait: does a classical independent set I have Q(0) = I?!
    CHECK!! For a classical IS I of size alpha, Q(xi) = (1/alpha) |v_xi><v_xi| has RANK 1 in M_alpha(C)!
    So Q(0) = (1/alpha) J_alpha has RANK 1, NOT I_alpha!!
    Q(0) = I_b ONLY happens when lambda = theta_q^n AND supp(Q) subset Z_0, OR for a linear subgroup H
    restricted to b = 1!)

    Still, let's compute the EXACT stability threshold delta_min(n) for the Q(0) = I (linear/near-Z_0)
    regime: what is max lambda such that iterative LP pruning on ALL q^n frequencies (with sum p = q^n/lambda,
    p >= 0, p(0) = 1, p_hat|_E = 0, and requiring p_eta(eta) = 1 for every active eta) stays FEASIBLE!
    Let's test for n = 1, 2, 3 on C_7!
    """
    print(f"\n=== OFF-FACE STABILITY TEST FOR Q(0)=I FAMILY ON C_{q}^{n} ===")
    verts = list(product(range(q), repeat=n))
    N = len(verts)
    verts_arr = np.array(verts, dtype=np.int32)
    edges = [s for s in product([-1, 0, 1], repeat=n) if any(c != 0 for c in s)]
    rows = []
    rhs_e = []
    seen = set()
    for s in edges:
        neg_s = tuple(-c for c in s)
        if neg_s in seen: continue
        seen.add(s)
        s_arr = np.array(s, dtype=np.int32)
        angs = (2.0 * np.pi / q) * ((verts_arr @ s_arr) % q)
        rows.append(np.cos(angs)); rhs_e.append(0.0)
        rows.append(np.sin(angs)); rhs_e.append(0.0)
    # Add p[0] = 1 and sum(p) = mu
    r_p0 = np.zeros(N); r_p0[0] = 1.0
    r_sum = np.ones(N)
    A_base = np.vstack([rows, r_p0, r_sum])

    orbits = {}
    for idx, xi in enumerate(verts):
        if idx == 0: continue
        o = tuple(sorted([min(c, q - c) for c in xi]))
        orbits.setdefault(o, []).append(idx)

    def check_lam(lam):
        mu = (q**n) / lam
        b_eq = np.array(rhs_e + [1.0, mu])
        alive = set(range(N))
        killed = set()
        for it in range(15):
            newly = []
            for o, idxs in sorted(orbits.items()):
                if o in killed: continue
                target = idxs[0]
                bounds = [(0.0, 1.0) if i in alive else (0.0, 0.0) for i in range(N)]
                c_obj = np.zeros(N); c_obj[target] = -1.0
                res = linprog(c_obj, A_eq=A_base, b_eq=b_eq, bounds=bounds, method='highs')
                if not res.success:
                    return False, killed
                if -res.fun < 1.0 - 1e-6:
                    newly.append(o)
            if not newly:
                break
            for o in newly:
                killed.add(o)
                for i in orbits[o]: alive.discard(i)
        bounds = [(0.0, 1.0) if i in alive else (0.0, 0.0) for i in range(N)]
        res = linprog(np.zeros(N), A_eq=A_base, b_eq=b_eq, bounds=bounds, method='highs')
        return res.success, killed

    th = lovasz_theta(q) ** n
    lo, hi = 1.0, th
    if check_lam(th - 1e-7)[0]:
        print(f"  C_{q}^{n}: survives all the way to theta = {th:.6f}!")
        return th
    for _ in range(22):
        mid = 0.5 * (lo + hi)
        ok, _ = check_lam(mid)
        if ok: lo = mid
        else: hi = mid
    lam_star = 0.5 * (lo + hi)
    print(f"  C_{q}^{n}: theta^n = {th:.6f} | max Q(0)=I LP-pruning lambda = {lam_star:.6f} | root = {lam_star**(1/n):.6f} (vs theta_1 = {lovasz_theta(q):.6f}) | delta = {th/lam_star - 1:.6f}")
    return lam_star

if __name__ == '__main__':
    # Gate G1 controls
    test_z0_pruning(5, 2, use_upper_1=True)
    test_z0_pruning(5, 3, use_upper_1=True)
    # C_7^n Lovasz face Z_0(C_7^n)
    test_z0_pruning(7, 2, use_upper_1=False)
    test_z0_pruning(7, 3, use_upper_1=False)
    test_z0_pruning(7, 4, use_upper_1=False)
    test_z0_pruning(7, 4, use_upper_1=True)
    # Off-face stability for Q(0)=I family
    test_off_face_stability(5, 2)
    test_off_face_stability(7, 1)
    test_off_face_stability(7, 2)
    test_off_face_stability(7, 3)
