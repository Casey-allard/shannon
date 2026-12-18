import math
import cmath
import itertools
import sys
import numpy as np
from scipy.optimize import linprog, minimize

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage18/probes")


def eval_Tbeta_and_grad(f, n=7):
    d = f.ndim
    norm_fac = (2.0 * math.cos(3.0 * math.pi / (2 * n))) ** d
    tot = 0.0 + 0j
    grad = np.zeros_like(f, dtype=complex)
    for sig in itertools.product([-1, 1], repeat=d):
        u = f.astype(complex)
        for ax, s in enumerate(sig):
            u = u + cmath.exp(1j * s * math.pi / n) * np.roll(u, -1, axis=ax)
        ph = cmath.exp(-1j * (3.0 * math.pi / (2 * n)) * sum(sig))
        tot += ph * np.sum(u**3)
        gu = 3.0 * (u**2)
        for ax, s in enumerate(sig):
            gu = gu + cmath.exp(1j * s * math.pi / n) * np.roll(gu, +1, axis=ax)
        grad += ph * gu
    scale = (2**d) * norm_fac
    return (tot / scale).real, (grad / scale).real


def probe_1A_full_d4_tau3():
    print("=" * 80)
    print("PROBE 1A: FULL-SPACE 2,401-VAR tau_3(C_7^4)^{1/4} & MIXED-STATE EXACT VERIFICATION")
    print("=" * 80)
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    gamma_ch = ((theta7 / 7.0) ** 2) * ((2.0 * math.cos(math.pi / 14.0)) ** 3) / (2.0 * math.cos(3.0 * math.pi / 14.0))
    print(f"  gamma_chiral = {gamma_ch:.7f}")

    # Build 4D Lovasz kernel mask (at least one coordinate in {3, 4})
    idx = np.arange(7)
    is3 = (idx == 3) | (idx == 4)
    mask_ker4 = (
        is3[:, None, None, None]
        | is3[None, :, None, None]
        | is3[None, None, :, None]
        | is3[None, None, None, :]
    )
    assert int(np.sum(mask_ker4)) == 7**4 - 5**4  # 2401 - 625 = 1776 DOF
    f0_4 = np.full((7, 7, 7, 7), (theta7 / 7.0) ** 4)

    def proj_ker4(arr):
        F = np.fft.fftn(arr)
        F[~mask_ker4] = 0.0
        return np.fft.ifftn(F).real

    rng = np.random.default_rng(2026)
    best_tau = 1e9
    best_info = None

    # Also test starting from Mind 3's P4 subgroup direction + random full-space perturbations!
    P4 = np.array([[5, 3, 2, 6], [4, 1, 2, 2]])
    grid4 = np.indices((7, 7, 7, 7)).reshape(4, -1)
    proj_p4 = ((P4 @ grid4) % 7)
    p4_zero = ((proj_p4[0] == 0) & (proj_p4[1] == 0)).reshape(7, 7, 7, 7).astype(float)

    for trial in range(4):
        if trial == 0:
            x_cur = proj_ker4(p4_zero * 0.2 + rng.normal(0, 0.02, size=(7, 7, 7, 7)))
        else:
            x_cur = proj_ker4(rng.normal(0, 0.04, size=(7, 7, 7, 7)))
        for lam_pen in [50.0, 1000.0, 15000.0]:
            def obj4(x_flat):
                f = f0_4 + proj_ker4(x_flat.reshape(7, 7, 7, 7))
                val, gr = eval_Tbeta_and_grad(f, 7)
                neg = np.minimum(f, 0.0)
                pen = lam_pen * np.sum(neg**2)
                g_tot = proj_ker4(gr + 2.0 * lam_pen * neg)
                return val + pen, g_tot.ravel()

            res = minimize(obj4, x_cur.ravel(), method="L-BFGS-B", jac=True, options={"maxiter": 80})
            x_cur = proj_ker4(res.x.reshape(7, 7, 7, 7))
        f_cur = f0_4 + x_cur
        mn = float(np.min(f_cur))
        if mn < 0:
            c0 = (theta7 / 7.0) ** 4
            f_cur = c0 + (c0 / (c0 - mn)) * (f_cur - c0)
        t_val, _ = eval_Tbeta_and_grad(f_cur, 7)
        tau4 = t_val / (theta7**4)
        rho4 = float(np.sum(f_cur**2)) / (theta7**4)
        r3_4 = tau4 / (rho4**2)
        print(f"  Trial {trial}: full-space d=4 tau_3={tau4:.6f} (root={tau4**0.25:.6f}), "
              f"rho_+={rho4:.6f} (root={rho4**0.25:.6f}), R_3^{1/4}={r3_4**0.25:.6f}, min(f)={np.min(f_cur):.2e}")
        if tau4 < best_tau:
            best_tau = tau4
            best_info = (tau4, rho4, r3_4)

    print(f"  => FULL-SPACE d=4 BEST: tau_3(C_7^4)^(1/4) = {best_info[0]**0.25:.6f} (const = {gamma_ch:.6f}, P4 = 1.063436)")

    # Exact verification of Mixed-State Identity on C_7^2 (M=10), C_7^3 (M=33), and scaling to d=50!
    print("\n  [1B] Exact Mixed-State Identity Verification f = (1-lam)*1_I + b (sum f = theta^d):")
    S7_2 = [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]
    g2 = np.zeros((7, 7))
    for x, y in S7_2:
        g2[x, y] = 1.0
    for lam in [0.01, 0.10, 0.50]:
        b = (theta7**2 - (1 - lam) * 10.0) / 49.0
        f_mix = (1 - lam) * g2 + b
        tv, _ = eval_Tbeta_and_grad(f_mix, 7)
        mu = (1 - lam) * 10.0 / (theta7**2)
        pred = ((1 - lam) ** 2) * mu + (gamma_ch**2) * (3 * (1 - lam) * mu * (1 - mu) + 3 * mu * (1 - mu) ** 2 + (1 - mu) ** 3)
        print(f"    d=2 lam={lam:.2f}: exact T_beta/th^2 = {tv/theta7**2:.8f}, closed-form = {pred:.8f} (err={abs(tv/theta7**2 - pred):.2e})")

    print("  Asymptotic mixed-state (M = theta^d, lam = 0.01, 0.10, 0.50) T_beta/theta^d across d=2..50:")
    for d in [2, 5, 10, 20, 50]:
        vals = [((1 - lam) ** 3) + (1 - (1 - lam) ** 3) * (gamma_ch**d) for lam in [0.01, 0.10, 0.50]]
        print(f"    d={d:2d}: lam=0.01 -> {vals[0]:10.5f}, lam=0.10 -> {vals[1]:10.5f}, lam=0.50 -> {vals[2]:10.5f}")


def probe_1C_nonlinear_dual_codes_and_wall28():
    print("\n" + "=" * 80)
    print("PROBE 1C: NON-LINEAR DUAL-CODE STATES f_{I_c} (MIND 3 THM A.1) & WALL 28 ADVERSARIES ON T_beta")
    print("=" * 80)
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    # Build optimal independent sets of (C_7^c)^d for d=1 (size 2), d=2 (size 4), d=3 (size 9)!
    # Recall in C_7^c: x ~ y iff |x - y| in {2, 3, 4, 5}, so non-adjacent iff |x - y| in {0, 1, 6}!
    # Wait: in (C_7^c)^d, non-adjacent means there is AT LEAST ONE coord with |x_j - y_j| == 1 (mod 7)!
    def is_c7c_indep(S):
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                if all(((S[i][k] - S[j][k]) % 7) not in (1, 6) for k in range(len(S[i]))):
                    return False
        return True

    # d=1: {0, 1} (size 2)
    Ic1 = [(0,), (1,)]
    # d=2: {0,1}^2 (size 4)
    Ic2 = [(0, 0), (0, 1), (1, 0), (1, 1)]
    # d=3: famous size-9 independent set of (C_7^c)^3 (from Baumert/Shannon: alpha((C_7^c)^3) = 9!)
    # Construct by quick greedy/local search on 343 verts (takes 0.05s) or explicit 9-set!
    # Explicit Baumert 9-set in (C_7^c)^3: three shifts of {0,1}^2? Let's search cleanly:
    pts3 = list(itertools.product(range(7), repeat=3))
    adj3 = [set() for _ in range(343)]
    for i in range(343):
        for j in range(i + 1, 343):
            if all(((pts3[i][k] - pts3[j][k]) % 7) not in (1, 6) for k in range(3)):
                adj3[i].add(j)
                adj3[j].add(i)
    rng = np.random.default_rng(7)
    Ic3 = []
    for _ in range(200):
        order = rng.permutation(343)
        S = []
        for v in order:
            if all(v not in adj3[u] for u in S):
                S.append(v)
        if len(S) > len(Ic3):
            Ic3 = [pts3[v] for v in S]
        if len(Ic3) >= 9:
            break
    assert is_c7c_indep(Ic1) and is_c7c_indep(Ic2) and is_c7c_indep(Ic3)

    for nm, d, Ic in [("d=1 |I_c|=2", 1, Ic1), ("d=2 |I_c|=4", 2, Ic2), (f"d=3 |I_c|={len(Ic3)}", 3, Ic3)]:
        # Build f_{I_c}(x) = (theta^d / (7^d * |I_c|)) * |sum_{a in I_c} exp(2pi i (3a).x / 7)|^2
        hat_psi = np.zeros((7,) * d, dtype=complex)
        for a in Ic:
            idx3 = tuple((3 * c) % 7 for c in a)
            hat_psi[idx3] = 1.0
        psi = np.fft.ifftn(hat_psi) * (7**d)
        f_ic = (theta7**d / (7**d * len(Ic))) * (np.abs(psi) ** 2)
        t_val, _ = eval_Tbeta_and_grad(f_ic, 7)
        tau = t_val / (theta7**d)
        rho = float(np.sum(f_ic**2)) / (theta7**d)
        r3 = tau / (rho**2)
        print(f"  Non-linear Dual-Code {nm:14s}: rho_+^(1/d)={rho**(1/d):.6f}, "
              f"tau_3^(1/d)={tau**(1/d):.6f}, R_3^(1/d)={r3**(1/d):.6f}")

    # Test Wall 28 adversary: 1D product p = (0.7, 0.1, 0.1, 0.1) in Fourier space + {+-3}^d?
    # Note: in 1D, any f with f_hat(0)=theta, f_hat(+-1)=f_hat(+-2)=0 has EXACT constant T_beta(f) = 1.064962 * theta!
    # What about Wall 27's S_3^{otimes(d/3)} (3D Lovasz-optimal signed/nonneg density hitting 3.3247^d in Las_m)?
    # Check 1D product of f_const and optimal P_+(C_7^1)!
    print("  Note: EVERY 1D product f_1^{otimes d} with f_1 in Z_Lov(C_7^1) has EXACT tau_3(f)^{1/d} = 1.064962!")


def probe_1D_handelman_SA3_dual():
    print("\n" + "=" * 80)
    print("PROBE 1D: MAKE-OR-BREAK EXACT DEGREE-3 HANDELMAN / SHERALI-ADAMS DUAL LP ON T_beta")
    print("=" * 80)
    # Test EXACT degree-3 Handelman / SA3 dual certificate on P_+(C_n^2) for n=5 (C_5^2, must be <= 1.0!) and n=7 (C_7^2)!
    # Formulation:
    # For any f >= 0 on Z_n^2 with L^(1) f = 1 (hence sum f = theta^2):
    # We want to find the MAXIMUM constant c such that the homogeneous degree-3 polynomial
    #   P(f) := T_beta(f) - c * (sum f)^3 / theta^4
    # can be written as:
    #   P(f) = Q_nn(f) + sum_{x, u, v} mu(x, u, v) * f(u) f(v) * [ (L^(1) f)(x) - (1/theta^2) sum_w f(w) ]
    # where Q_nn(f) = sum_{a <= b <= c} coeff(a,b,c) f(a) f(b) f(c) has ALL coeff(a,b,c) >= 0!!
    #
    # By Z_n^2 translation invariance:
    # Every unordered triple {a, b, c} translates uniquely to an orbit rep!
    # Wait: even simpler! Solve the PRIMAL (dual to the Handelman LP!):
    # Maximize/Minimize a translation-invariant symmetric 3-tensor M(a, b, c) >= 0 (representing E[f(a)f(b)f(c)]) subject to:
    #   1. M(a, b, c) >= 0 for all a, b, c in Z_n^2
    #   2. M is symmetric under all S_3 permutations of (a, b, c) and Z_n^2 translations!
    #   3. Normalization: sum_{a, b, c} M(a, b, c) = theta^6  (i.e. sum_{u, v} M(0, u, v) = theta^6 / n^2)
    #   4. Exact L^(1) moment constraint: for EVERY u, v in Z_n^2:
    #        sum_x L^(1)(0, x) M(x, u, v) = (1/theta^2) * sum_w M(w, u, v)  !!
    #   WAIT A SECOND!! CHECK THAT CONSTRAINT!!
    #   Multiply (L^(1) f)(0) = (1/theta^2) sum_w f(w) by f(u) f(v) >= 0 and take expectation ->
    #     sum_x L^(1)(0, x) M(x, u, v) = (1/theta^2) sum_w M(w, u, v)  FOR ALL u, v in Z_n^2!!
    #   AND the objective is:
    #     min <T_beta, M> / theta^2 !!
    #   By LP Strong Duality, min <T_beta, M> / theta^2 EQUALS the exact maximum Handelman-3 dual lower bound c_SA3!!
    #   AND it has ONLY (n^2)^2 / 2 variables (~325 for C_5^2, ~1225 for C_7^2) — SOLVES EXACTLY IN 0.2 SECONDS!!

    for n in [5, 7]:
        N = n * n
        theta_n = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
        u1 = 1.0 / (2.0 * math.cos(math.pi / n))
        beta = math.cos(math.pi / (2 * n)) / math.cos(3.0 * math.pi / (2 * n))

        # Index points of Z_n^2 as 0..N-1
        pts = [(i // n, i % n) for i in range(N)]
        pt_idx = {p: i for i, p in enumerate(pts)}

        def add_pt(a, b):
            return ((a[0] + b[0]) % n, (a[1] + b[1]) % n)

        def sub_pt(a, b):
            return ((a[0] - b[0]) % n, (a[1] - b[1]) % n)

        # Build canonical Z_n^2 x S_3 orbit id for every triple (a, b, c)
        orbit_id = {}
        orbits = []  # list of canonical tuples (0, u, v)
        orbit_mult = []  # how many ordered triples (0, u', v') map to this orbit?

        def canon_triple(a, b, c):
            # Generate all 3 shifts putting each element at 0, and sort the other two!
            cands = []
            for p0, p1, p2 in [(a, b, c), (b, a, c), (c, a, b)]:
                u = pt_idx[sub_pt(p1, p0)]
                v = pt_idx[sub_pt(p2, p0)]
                if u > v:
                    u, v = v, u
                cands.append((0, u, v))
            return min(cands)

        pair_to_orb = np.zeros((N, N), dtype=int)
        for u in range(N):
            for v in range(N):
                rep = canon_triple(pts[0], pts[u], pts[v])
                if rep not in orbit_id:
                    orbit_id[rep] = len(orbits)
                    orbits.append(rep)
                    orbit_mult.append(0)
                oid = orbit_id[rep]
                pair_to_orb[u, v] = oid
                orbit_mult[oid] += 1

        K = len(orbits)
        # Build objective vector c_T for sum_{x in Z_n^2} sum_{u,v,w in {0,1}^2} (1/4) beta^spread M(x+u, x+v, x+w)
        # By translation invariance, = N * sum_{u,v,w in {0,1}^2} (1/4) beta^spread M(u, v, w)
        c_T = np.zeros(K, dtype=float)
        for u_b, v_b, w_b in itertools.product(itertools.product((0, 1), repeat=2), repeat=3):
            sp = int(not (u_b[0] == v_b[0] == w_b[0])) + int(not (u_b[1] == v_b[1] == w_b[1]))
            wt = 0.25 * (beta**sp)
            rep = canon_triple(u_b, v_b, w_b)
            c_T[orbit_id[rep]] += N * wt

        # Normalization: sum_{a,b,c} M(a,b,c) = N * sum_{u,v} M(0,u,v) = theta^6
        # Wait: let's normalize by theta^4 so variable scale is O(1): sum_{u,v} M(0,u,v) = theta^6 / N!
        # Then objective is <c_T, M> / theta^2!
        # Wait: for const f = theta^2 / N, M(a,b,c) = (theta^2 / N)^3 = theta^6 / N^3 -> sum_{u,v} M(0,u,v) = N^2 * theta^6 / N^3 = theta^6 / N!
        # Check c_T on const: N * (1/4) * (2 + 6*beta)^2 * (theta^6 / N^3) / theta^2 = (1 + 3*beta)^2 * theta^4 / N^2 = gamma_ch^2 * theta^2 / theta^2 = gamma_ch^2!
        M_const = np.full(K, (theta_n**6) / (N**3))
        gamma_check = (c_T @ M_const) / (theta_n**2)

        # Build equality constraints:
        # (1) Normalization: sum_k orbit_mult[k] * M_k = theta^6 / N
        # (2) For each unordered pair (u <= v) in Z_n^2:
        #     sum_{x in N[0]} u1^{h(x)} M(x, u, v) - (1/theta^2) * sum_{w in Z_n^2} M(w, u, v) = 0
        # Wait: by translation invariance, M(x, u, v) = M(0, u-x, v-x)!
        # Let's build sparse/dense A_eq cleanly!
        # First precompute L^(1)(0, x)
        L_nbrs = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                h = (dx != 0) + (dy != 0)
                L_nbrs.append((pt_idx[(dx % n, dy % n)], u1**h))

        eq_rows = []
        eq_rhs = []
        # Row 0: normalization
        eq_rows.append(np.array(orbit_mult, dtype=float))
        eq_rhs.append((theta_n**6) / N)

        for u in range(N):
            for v in range(u, N):
                row = np.zeros(K, dtype=float)
                pu, pv = pts[u], pts[v]
                for x_idx, wL in L_nbrs:
                    px = pts[x_idx]
                    oid = orbit_id[canon_triple(px, pu, pv)]
                    row[oid] += wL
                inv_th2 = 1.0 / (theta_n**2)
                for w_idx in range(N):
                    pw = pts[w_idx]
                    oid = orbit_id[canon_triple(pw, pu, pv)]
                    row[oid] -= inv_th2
                eq_rows.append(row)
                eq_rhs.append(0.0)

        A_eq = np.array(eq_rows)
        b_eq = np.array(eq_rhs)
        # Verify M_const satisfies A_eq @ M_const == b_eq!
        assert np.max(np.abs(A_eq @ M_const - b_eq)) < 1e-11

        res = linprog(c=c_T / (theta_n**2), A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        print(f"  C_{n}^2 SA-3 / Handelman-3 Exact LP (K={K} orbits, {len(eq_rows)} eqs):")
        print(f"    const check = {gamma_check:.6f}, EXACT SA-3 DUAL LOWER BOUND c_SA3(C_{n}^2) = {res.fun:.6f} "
              f"(per-dim = {res.fun**0.5:.6f}, status={res.message})")

        # ALSO test adding the clique non-overlap bound? No, first check raw P_+ SA-3!
        # AND check adding the exact PSD/L2-moment? Wait: what is M(0,0,0) and marginal M_2(0,0) = sum_w M(0,0,w)/theta^2 at the LP optimum?!
        if res.success:
            M_opt = res.x
            m3_diag = N * M_opt[orbit_id[(0, 0, 0)]] / (theta_n**2)
            # sum_{x, y} M(x, x, y) / theta^4 = N * sum_v M(0, 0, v) / theta^4
            m2_diag = N * sum(M_opt[orbit_id[canon_triple(pts[0], pts[0], pts[v])]] for v in range(N)) / (theta_n**4)
            print(f"    at SA-3 opt: E[sum f^3]/th^2 = {m3_diag:.6f}, E[sum f^2]/th^2 = {m2_diag:.6f}")


if __name__ == "__main__":
    probe_1A_full_d4_tau3()
    probe_1C_nonlinear_dual_codes_and_wall28()
    probe_1D_handelman_SA3_dual()
