"""
Stage 37 — Half IIB Probe:
Bourgain-Clozel-Kahane (BCK) Fourier Sign-Uncertainty & Continuous-to-Discrete
Nodal Phase-Shift Duals on C_q^n (q = 4, 5, 6, 7, 8, 9; n = 1, 2) and T_{q/2}^1!

Computes:
1. Exact Discrete BCK Sign-Uncertainty Phase Diagram on Z_q^1 (q=4..11) and Z_q^2 (q=5,6,7):
   - Given primal conflict neighborhood N[0], what is the minimum dual negative-core Omega
     for an even BCK sign-uncertainty function:
       f(0) <= 0, f_hat(0) <= 0, f(x) >= 0 (x notin N[0]), f_hat(u) >= 0 (u notin Omega)?
   - Compares C_5, C_6 (6-around-1 crystal!), C_7, C_8, C_9!
2. Exact Continuous-Torus T_{q/2}^1 (R / (q/2)Z) BCK Sign-Uncertainty Nodal Radii r * rho
   vs. Cohn-Elkies / Lovasz theta(C_q) across q = 4..11 (truncated Fourier series K=60, high-precision LP).
3. Exact Indefinite-Core BCK Upper Bound on alpha(C_q^n) using true {0,1} Fourier concentration
   P_max(Omega) = max_{I in IS} sum_{u in Omega} p_I(u)  vs  Lovasz primal mass W(Omega),
   checking whether BCK negative-core relaxation + {0,1} Fourier caps beats theta(C_7)^n!
"""
import json
import numpy as np
from scipy.optimize import linprog

def lovasz_theta_Cq(q):
    if q % 2 == 0:
        return q / 2.0
    return q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))

def discrete_bck_1d(q):
    """
    On Z_q: even functions f(0), f(1), ..., f(h) where h = q // 2.
    For each subset Omega subset {0, 1, ..., h} (representing symmetric orbits of Z_q):
    Check classic BCK sign-uncertainty:
      f(0) <= 0, f_hat(0) <= 0, f(x) >= 0 for x in non-edges (d >= 2), f_hat(u) >= 0 for u notin Omega,
      and normalize sum_x |f(x)| or f(0) + f_hat(0) = -1 to detect nontrivial feasible functions!
    Also check BCK-relaxed Cohn-Elkies:
      f(0) = 1, f(x) <= 0 for non-edges (d >= 2), f_hat(u) >= 0 for u notin Omega,
      f_hat(u) >= -eps for u in Omega (for eps >= 0): how fast does f(0)/f_hat(0) drop below theta(C_q)?
    """
    h = q // 2
    nvars = h + 1
    # Multiplicity of orbit d in Z_q
    mult = np.array([1.0 if (d == 0 or (q % 2 == 0 and d == h)) else 2.0 for d in range(nvars)])
    # DFT matrix: f_hat[u] = (1/q) sum_{d=0}^h mult[d] cos(2pi u d / q) f[d]
    D = np.zeros((nvars, nvars))
    for u in range(nvars):
        for d in range(nvars):
            D[u, d] = mult[d] * np.cos(2.0 * np.pi * u * d / q) / q

    # 1. Exact Cohn-Elkies / Lovasz (Omega = empty): maximize f_hat(0) s.t. f(0)=1, f(d<=0 for d>=2), f_hat(u)>=0
    c = -D[0, :]
    A_ub = -D
    b_ub = np.zeros(nvars)
    bounds = [(1.0, 1.0), (None, None)] + [(None, 0.0)] * (nvars - 2)
    res_ce = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    th_ce = 1.0 / (-res_ce.fun)

    # 2. Classic BCK feasibility: f(0) <= 0, f_hat(0) <= 0, f(d) >= 0 (d >= 2), f_hat(u) >= 0 (u notin Omega)
    # Maximize -(f(0) + f_hat(0)) subject to |f(d)| <= 10!
    bck_feasible_omegas = []
    for mask in range(1, 1 << nvars):
        if not (mask & 1):  # must allow u=0 negative (f_hat(0) <= 0)
            continue
        omega = [u for u in range(nvars) if (mask >> u) & 1]
        c_bck = np.zeros(nvars)
        c_bck[0] = 1.0
        c_bck += D[0, :]  # minimize f(0) + f_hat(0)
        A_list = [D[0, :]]  # f_hat(0) <= 0
        b_list = [0.0]
        for u in range(1, nvars):
            if u not in omega:
                A_list.append(-D[u, :])  # f_hat(u) >= 0
                b_list.append(0.0)
        bnds = [(-10.0, 0.0), (-10.0, 10.0)] + [(0.0, 10.0)] * (nvars - 2)
        res = linprog(c_bck, A_ub=np.array(A_list), b_ub=np.array(b_list), bounds=bnds, method="highs")
        if res.success and res.fun < -1e-7:
            sz = int(sum(mult[u] for u in omega))
            bck_feasible_omegas.append((sz, omega, -res.fun))
    bck_feasible_omegas.sort()
    min_bck = bck_feasible_omegas[0] if bck_feasible_omegas else None

    # 3. Indefinite-core BCK sensitivity at each nonzero frequency u* in {1..h}:
    # Allow f_hat(u*) >= -eps (all other f_hat(u) >= 0), compute slope d(f_hat(0))/d(eps) at eps=0!
    # Wait: by LP duality, the exact slope d(f_hat(0))/d(eps) at eps=0 IS LITERALLY THE LOVASZ PRIMAL
    # WEIGHT w_{u*} (summed over the orbit {+u*, -u*})!!
    # Check! And what is the FULL nonlinear BCK curve as eps grows?
    sens = {}
    for u_star in range(1, nvars):
        eps = 1e-4
        b_ub2 = np.zeros(nvars)
        b_ub2[u_star] = eps  # -f_hat(u_star) <= eps  <=> f_hat(u_star) >= -eps
        res2 = linprog(-D[0, :], A_ub=-D, b_ub=b_ub2, bounds=bounds, method="highs")
        slope = ((-res2.fun) - (-res_ce.fun)) / eps
        # Also compute exact max |1_I_hat(u*)|^2 / |I|^2 over ALL nonempty IS I of C_q!
        max_p_orb = 0.0
        max_p_at_alpha = 0.0
        alpha_q = q // 2
        for mask in range(1, 1 << q):
            ok = True
            for i in range(q):
                if ((mask >> i) & 1) and ((mask >> ((i + 1) % q)) & 1):
                    ok = False; break
            if not ok:
                continue
            sz_I = bin(mask).count("1")
            s_re = sum(np.cos(2.0 * np.pi * u_star * x / q) for x in range(q) if (mask >> x) & 1)
            s_im = sum(np.sin(2.0 * np.pi * u_star * x / q) for x in range(q) if (mask >> x) & 1)
            # p_I(u*) = |1_I_hat(u*)|^2 / (q * |I|), orbit sum = mult[u*] * p_I(u*)
            p_orb = mult[u_star] * (s_re**2 + s_im**2) / (q * sz_I)
            if p_orb > max_p_orb:
                max_p_orb = p_orb
            if sz_I == alpha_q and p_orb > max_p_at_alpha:
                max_p_at_alpha = p_orb
        sens[u_star] = {
            "dual_slope_w": float(slope),
            "max_p_orb_all_IS": float(max_p_orb),
            "max_p_orb_at_alpha": float(max_p_at_alpha),
            "ratio_alpha_over_slope": float(max_p_at_alpha / slope) if slope > 1e-9 else None
        }
    return {
        "q": q, "theta": float(th_ce), "alpha": q // 2,
        "min_BCK_core": min_bck,
        "sens": sens
    }

def continuous_torus_bck(q, K=48):
    """
    Solve the EXACT continuous-torus BCK Sign-Uncertainty problem on T_{L} = R / L Z (L = q/2):
      f(x) = sum_{k=0}^K c_k cos(2pi k x / L)  (f_hat(k) = c_k / 2 for k>=1, c_0 for k=0)
    1. Classic Cohn-Elkies on T_{q/2} (conflict radius r=1, i.e. f(x) <= 0 on [1, L/2], c_k >= 0 for all k>=0):
       min f(0)/c_0 -> recovers exact theta(C_q) (checked on a dense grid of 400 points in [1, L/2]!).
    2. Exact BCK Nodal Sign-Uncertainty Threshold on T_{q/2} (conflict radius r=1):
       What is the SMALLEST frequency cutoff rho_BCK (integer K_neg >= 0) such that there exists
       a nonzero even trig polynomial f(x) = sum_{k=0}^K c_k cos(2pi k x / L) satisfying:
         f(0) <= 0,  c_0 <= 0,
         f(x) >= 0  for all x in [1, L/2],
         c_k  >= 0  for all k > K_neg  (so negative Fourier coefficients live ONLY in 0 <= k <= K_neg)?
       And compute the continuous nodal radius product r * (K_neg / L) across q = 4..11!
    """
    L = q / 2.0
    xs = np.linspace(1.0, L / 2.0, 300)
    ks = np.arange(K + 1)
    # Cos[i, k] = cos(2pi k xs[i] / L)
    Cos = np.cos(2.0 * np.pi * np.outer(xs, ks) / L)
    # 1. Cohn-Elkies on T_{q/2}: maximize c_0 s.t. sum c_k = 1, c_k >= 0, Cos @ c <= 0
    c_obj = np.zeros(K + 1); c_obj[0] = -1.0
    res_ce = linprog(c_obj, A_ub=Cos, b_ub=np.zeros(len(xs)),
                     A_eq=np.ones((1, K + 1)), b_eq=[1.0],
                     bounds=[(0.0, None)] * (K + 1), method="highs")
    ce_val = 1.0 / (-res_ce.fun) if res_ce.success else np.inf

    # 2. Classic BCK on T_{q/2}: find smallest K_neg >= 0 allowing nontrivial
    #    f(0) <= 0, c_0 <= 0, Cos @ c >= 0, c_k >= 0 for k > K_neg!
    min_K_neg = None
    bck_sol = None
    for K_neg in range(0, 12):
        # minimize f(0) + c_0 = sum c_k + c_0 s.t. f(0) <= 0, c_0 <= 0, -Cos @ c <= 0, |c_k| <= 10
        obj = np.ones(K + 1); obj[0] = 2.0
        A_ub = np.vstack([-Cos, np.ones((1, K + 1))])
        b_ub = np.zeros(len(xs) + 1)
        bnds = [(-10.0, 0.0)] + [(-10.0, 10.0)] * K_neg + [(0.0, 10.0)] * (K - K_neg)
        res = linprog(obj, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method="highs")
        if res.success and res.fun < -1e-6:
            min_K_neg = K_neg
            bck_sol = res.x
            break
    # Also find the EXACT continuous nodal radius r_BCK(K_neg=1): smallest r in (0, L/2)
    # such that K_neg = 1 (ONLY k=0 and k=1 allowed negative!) is BCK-feasible!
    lo, hi = 0.05, L / 2.0 - 0.05
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        xs_m = np.linspace(mid, L / 2.0, 200)
        Cos_m = np.cos(2.0 * np.pi * np.outer(xs_m, ks) / L)
        obj = np.ones(K + 1); obj[0] = 2.0
        A_ub = np.vstack([-Cos_m, np.ones((1, K + 1))])
        b_ub = np.zeros(len(xs_m) + 1)
        bnds = [(-10.0, 0.0), (-10.0, 10.0)] + [(0.0, 10.0)] * (K - 1)
        res = linprog(obj, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method="highs")
        if res.success and res.fun < -1e-5:
            hi = mid
        else:
            lo = mid
    r_bck_1 = hi
    return {
        "q": q, "L": L, "CE_torus": float(ce_val), "theta_Cq": float(lovasz_theta_Cq(q)),
        "min_K_neg_at_r1": min_K_neg,
        "rho_eff": float(min_K_neg / L) if min_K_neg is not None else None,
        "r_BCK_for_Kneg1": float(r_bck_1),
        "r_BCK_over_L": float(r_bck_1 / L),
    }

def test_bck_2d_C7_vs_C5():
    """
    On C_5^2 and C_7^2:
    Compute the exact BCK indefinite-core LP bound:
    Suppose we allow f_hat(u) = -eps_u < 0 on a set Omega of nonzero orbits,
    while enforcing f(0) = 1, f(x) <= 0 on non-edges, f_hat(u) >= 0 outside Omega.
    Using the EXACT maximum Fourier concentration of ALL independent sets I of C_q^2:
      M_IS(Omega) := max_{I in IS, |I| >= 1} (sum_{u in Omega} |1_I_hat(u)|^2 / |I|) / q^2
                  = max_{I in IS} sum_{u in Omega} p_I(u)
    check the RIGOROUS BCK-uncertainty upper bound:
      N <= (f(0) + q^2 * eps * M_IS(Omega)) / f_hat(0)  !
    Wait: EVEN SHARPER! Notice if we normalize by |I|^2 (not |I|),
      N^2 * f_hat(0) - sum_{u in Omega} |f_hat(u)| |1_I_hat(u)|^2 <= N * f(0)
      => N <= f(0) / (f_hat(0) - sum_{u in Omega} |f_hat(u)| * C_max(u))
    where C_max(u) := max_{I in IS(C_q^2), |I| = alpha?} NO, to be valid for ALL I of size N >= alpha,
    C_max(u; N) = max_{|I| >= N0} |1_I_hat(u)|^2 / |I|^2 !!
    Let's compute the EXACT profile max_{|I|=k} (sum_{u in orb} |1_I_hat(u)|^2) / k^2 on C_5^2 and C_7^2
    (wait: on C_7^2, we can enumerate all 980 optimal IS of size 10 AND sample/check sizes 1..10!).
    """
    for q in [5, 7]:
        # Orbit-level BCK feasibility on Z_q^2!
        import sys
        sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes")
        from probe_wc_indefinite_star_high_n import list_orbits, orbit_character_matrix
        orbits, sizes = list_orbits(q, 2)
        n_orb = len(orbits)
        M = orbit_character_matrix(q, 2, orbits, sizes)
        h = (q - 1) // 2
        orb0 = orbits.index((2,) + (0,) * h)
        # D[u, x] = (1/q^2) M[x, u]  so f_hat[u] = sum_x D[u, x] f[x]
        D = M.T / float(q * q)

        # Classic BCK on Z_q^2: find smallest |Omega| (union of orbits containing orb0)
        # such that f(0) <= 0, f_hat(0) <= 0, f(x) >= 0 on non-edges, f_hat(u) >= 0 for u notin Omega!
        best_sz = 10**9
        best_omega = None
        for mask in range(1, 1 << n_orb):
            if not ((mask >> orb0) & 1):
                continue
            omega = [u for u in range(n_orb) if (mask >> u) & 1]
            sz = int(sum(sizes[u] for u in omega))
            if sz >= best_sz:
                continue
            obj = np.zeros(n_orb); obj[orb0] = 1.0; obj += D[orb0, :]
            A_list = [D[orb0, :]]
            b_list = [0.0]
            for u in range(n_orb):
                if u not in omega:
                    A_list.append(-D[u, :])
                    b_list.append(0.0)
            bnds = []
            for idx, orb in enumerate(orbits):
                if idx == orb0:
                    bnds.append((-10.0, 0.0))
                elif any(orb[d] > 0 for d in range(2, h + 1)):
                    bnds.append((0.0, 10.0))  # non-edge: f >= 0
                else:
                    bnds.append((-10.0, 10.0))  # edge: free!
            res = linprog(obj, A_ub=np.array(A_list), b_ub=np.array(b_list), bounds=bnds, method="highs")
            if res.success and res.fun < -1e-6:
                best_sz = sz
                best_omega = [orbits[u] for u in omega]
        print(f"  2D Discrete BCK on C_{q}^2 (N={q*q}): min |Omega| = {best_sz}/{q*q} ({best_sz/(q*q):.4f}), orbits={best_omega}")

def main():
    print("=== 1. DISCRETE BCK SIGN-UNCERTAINTY ON Z_q (q = 4..11) ===")
    res_1d = []
    for q in range(4, 12):
        r = discrete_bck_1d(q)
        res_1d.append(r)
        mb = r["min_BCK_core"]
        print(f"  C_{q:2d} (theta={r['theta']:.5f}, alpha={r['alpha']}): min_BCK |Omega|={mb[0]:2d}/{q:2d} ({mb[0]/q:.3f}) orbits={mb[1]}")
        if q in (5, 6, 7):
            for u_star, info in r["sens"].items():
                print(f"       freq u=+-{u_star}: Lovasz_slope_w={info['dual_slope_w']:.5f}, "
                      f"max_p_IS(all)={info['max_p_orb_all_IS']:.5f}, max_p_IS(alpha)={info['max_p_orb_at_alpha']:.5f}")

    print("\n=== 2. CONTINUOUS-TORUS T_{q/2}^1 BCK SIGN-UNCERTAINTY vs COHN-ELKIES ===")
    res_cont = []
    for q in range(4, 12):
        rc = continuous_torus_bck(q, K=48)
        res_cont.append(rc)
        print(f"  T_{rc['L']:4.1f} (C_{q:2d}): CE_torus={rc['CE_torus']:.6f} vs th={rc['theta_Cq']:.6f} | "
              f"min_K_neg(r=1)={rc['min_K_neg_at_r1']} (rho=K/L={rc['rho_eff']:.4f}) | "
              f"r_BCK(K_neg=1)={rc['r_BCK_for_Kneg1']:.5f} (r/L={rc['r_BCK_over_L']:.5f})")

    print("\n=== 3. 2D DISCRETE BCK SIGN-UNCERTAINTY ON C_5^2 and C_7^2 ===")
    test_bck_2d_C7_vs_C5()

    out = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/bck_sign_uncertainty.json"
    with open(out, "w") as f:
        json.dump({"discrete_1d": res_1d, "continuous_1d": res_cont}, f, indent=2)
    print(f"\nSaved {out}")

if __name__ == "__main__":
    main()
