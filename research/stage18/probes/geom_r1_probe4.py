import math
import cmath
import itertools
import numpy as np
from scipy.optimize import minimize


def test_scale_invariant_R3_eta():
    print("=" * 80)
    print("PROBE 4: SCALE-INVARIANT CHIRAL-CUBIC TRADE-OFF min_{f>=0} R_3(f) * eta_Lov(f)^kappa")
    print("=" * 80)
    rng = np.random.default_rng(123)

    for n in [5, 7]:
        theta_n = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
        u1 = 1.0 / (2.0 * math.cos(math.pi / n))
        beta = math.cos(math.pi / (2 * n)) / math.cos(3.0 * math.pi / (2 * n))
        lam1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / n) for k in range(n)])
        print(f"\n=== Cycle C_{n} (theta={theta_n:.6f}, beta={beta:.6f}) ===")

        def eval_R3_eta_and_grad(f, kappa):
            d = f.ndim
            # Compute T_beta(f) = avg_sigma e^{-3i*sum(sig)*pi/(2n)} * sum (D_{+sig} f)^3 / (2 cos(3pi/2n))^d
            norm_fac = (2.0 * math.cos(3.0 * math.pi / (2 * n))) ** d
            tot = 0.0 + 0j
            gT = np.zeros_like(f, dtype=complex)
            for sig in itertools.product([-1, 1], repeat=d):
                u = f.astype(complex)
                for ax, s in enumerate(sig):
                    u = u + cmath.exp(1j * s * math.pi / n) * np.roll(u, -1, axis=ax)
                ph = cmath.exp(-1j * (3.0 * math.pi / (2 * n)) * sum(sig))
                tot += ph * np.sum(u**3)
                gu = 3.0 * (u**2)
                for ax, s in enumerate(sig):
                    gu = gu + cmath.exp(1j * s * math.pi / n) * np.roll(gu, +1, axis=ax)
                gT += ph * gu
            scale = (2**d) * norm_fac
            T = (tot / scale).real
            gT = (gT / scale).real

            s1 = float(np.sum(f))
            s2 = float(np.sum(f**2))
            R3 = (T * s1) / (s2**2)

            # eta_Lov(f) = theta^d * <f, L^(1) f> / s1^2
            lam_d = lam1
            for _ in range(d - 1):
                lam_d = np.multiply.outer(lam_d, lam1)
            F = np.fft.fftn(f)
            Lf = np.fft.ifftn(F * lam_d).real
            qL = float(np.sum(f * Lf))
            eta = (theta_n**d) * qL / (s1**2)

            # log objective = log(R3) + kappa * log(eta)
            # = log(T) + (1 - 2*kappa)*log(s1) - 2*log(s2) + kappa*log(qL) + kappa*d*log(theta_n)
            log_val = math.log(R3) + kappa * math.log(eta)
            grad = gT / T + (1.0 - 2.0 * kappa) / s1 - 4.0 * f / s2 + (2.0 * kappa / qL) * Lf
            return log_val, grad, R3, eta

        for d in ([1, 2] if n == 5 else [1, 2, 3]):
            shape = (n,) * d
            N = n**d
            # Also report genuine optimal IS value!
            if n == 5 and d == 1:
                alpha_d = 2
            elif n == 5 and d == 2:
                alpha_d = 5
            elif n == 7 and d == 1:
                alpha_d = 3
            elif n == 7 and d == 2:
                alpha_d = 10
            else:
                alpha_d = 33
            iso_eta = (theta_n**d) / alpha_d

            for kappa in [0.5, 1.0, 2.0]:
                best = (1e9, 0.0, 0.0)
                # Optimize over f = exp(y) (strictly positive, smooth!) or f >= 0 with L-BFGS-B
                # Use f = x^2 (unconstrained, smooth, allows exact zeros!)
                n_trials = 6 if d <= 2 else 3
                for tr in range(n_trials):
                    if tr == 0:
                        # Start near constant + noise
                        x0 = np.ones(N) + rng.normal(0, 0.3, size=N)
                    else:
                        x0 = rng.normal(0, 1.0, size=N)
                    def obj_sq(x):
                        f = (x**2).reshape(shape) + 1e-12
                        lv, gr, _, _ = eval_R3_eta_and_grad(f, kappa)
                        return lv, (gr.ravel() * (2.0 * x))
                    res = minimize(obj_sq, x0, method="L-BFGS-B", jac=True, options={"maxiter": 250})
                    f_opt = (res.x**2).reshape(shape) + 1e-12
                    lv, _, r3, et = eval_R3_eta_and_grad(f_opt, kappa)
                    if lv < best[0]:
                        best = (lv, r3, et)
                val_min = math.exp(best[0])
                implied_ub = theta_n / (val_min ** (1.0 / (kappa * d)))
                print(f"  C_{n}^{d} (alpha={alpha_d:2d}, IS eta={iso_eta:.4f}) kappa={kappa:.1f}: "
                      f"min(R3*eta^k)={val_min:.6f} (per-dim={val_min**(1/d):.6f}), "
                      f"at R3={best[1]:.5f}, eta={best[2]:.5f} => implied Theta UB = {implied_ub:.6f} (vs theta={theta_n:.6f})")


def test_multidepth_cascade_d3():
    print("\n" + "=" * 80)
    print("PROBE 4B: MULTI-DEPTH SOLITON-CASCADE LOVASZ HEADROOM & d=3 K_3(S) MIN DET")
    print("=" * 80)
    # Check d=3 minimum nonzero |det| of 4 independent vertices in {0,1,2,3}^3 (K_3(S) tetrahedra!)
    pts3 = list(itertools.product(range(4), repeat=3))
    # Build independence graph on {0,1,2,3}^3 (64 vertices!)
    non_adj = [set() for _ in range(64)]
    for i in range(64):
        for j in range(i + 1, 64):
            if max(abs(pts3[i][k] - pts3[j][k]) for k in range(3)) >= 2:
                non_adj[i].add(j)
                non_adj[j].add(i)
    # Enumerate 4-cliques in non_adj (= independent 4-sets in {0,1,2,3}^3)
    dets3 = set()
    cnt4 = 0
    for i in range(64):
        ni = [j for j in non_adj[i] if j > i]
        for j in ni:
            nij = [k for k in ni if k > j and k in non_adj[j]]
            for k in nij:
                nijk = [l for l in nij if l > k and l in non_adj[k]]
                for l in nijk:
                    cnt4 += 1
                    a, b, c, d_pt = pts3[i], pts3[j], pts3[k], pts3[l]
                    M = np.array([
                        [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
                        [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
                        [d_pt[0] - a[0], d_pt[1] - a[1], d_pt[2] - a[2]],
                    ], dtype=int)
                    det = abs(int(round(np.linalg.det(M))))
                    if det > 0:
                        dets3.add(det)
    print(f"  d=3 K_3(S) independent tetrahedra in {{0,1,2,3}}^3: total={cnt4}, "
          f"MIN nonzero |det| = {min(dets3)}, MAX = {max(dets3)}, small vals = {sorted(dets3)[:12]}")


if __name__ == "__main__":
    test_scale_invariant_R3_eta()
    test_multidepth_cascade_d3()
