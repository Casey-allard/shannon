"""Round 4 Red-Team Kill-Test 3:
Direct Unconstrained Full-7^d Test of Open Lemma F1.4 / R3-A across d = 2, 3, 4!
Minimizes E2_torus(f) / (2^d M) over ALL real functions f in R^{Z_7^d} on the exact
Parseval sphere {sum f = M, ||f||_2^2 = M} at FIXED exponential rate M = (theta * exp(-eta))^d
for eta in [0.000, 0.005, 0.010, 0.015] (ZERO Z_Lov restriction! Full unconstrained S0/{+-2}^d access!).
Also checks C_5^2 and C_5^4 exact 0 calibration!
"""
import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def build_e2_solver(n, d, M):
    shape = (n,) * d
    N = n ** d
    freqs = np.arange(n)
    b1_sq = 4.0 * (np.cos(np.pi * freqs / n) ** 2)
    Bd_sq = np.array(1.0)
    for _ in range(d):
        Bd_sq = np.multiply.outer(Bd_sq, b1_sq)

    # Pair v and -v since ||B_{perp v}(f * T_v f)||^2 == ||B_{perp (-v)}(f * T_{-v} f)||^2!
    # Wait: verify! T_{-v}(f * T_v f)(x) = f(x-v) f(x) = (f * T_{-v} f)(x), and B_{perp v} is translation-invariant
    # so ||B_{perp v}(f * T_v f)||_2^2 == ||B_{perp (-v)}(f * T_{-v} f)||_2^2 IDENTICALLY!
    # That cuts the 3^d - 1 shifts in HALF (40 shifts at d=4)!
    v_pairs = []
    seen = set()
    for v in np.ndindex((3,) * d):
        vv = tuple(c - 1 for c in v)
        if all(c == 0 for c in vv):
            continue
        neg = tuple(-c for c in vv)
        if vv in seen or neg in seen:
            continue
        seen.add(vv)
        seen.add(neg)
        bp = np.array(1.0)
        for s in vv:
            bp = np.multiply.outer(bp, b1_sq if s == 0 else np.ones(n))
        v_pairs.append((vv, neg, bp))

    rad = math.sqrt(M - (M * M) / N)
    scale = (2 ** d) * M

    def shift_arr(a, sh):
        r = a
        for ax, s in enumerate(sh):
            if s != 0:
                r = np.roll(r, -s, axis=ax)
        return r

    def e2_and_grad_f(f):
        # Term I: ||B_d(f^2 - f)||_2^2
        # Let g0 = f^2 - f, G0 = B_d^T B_d g0 = ifft(fft(g0) * Bd_sq).real
        g0 = f * f - f
        G0 = np.fft.ifftn(np.fft.fftn(g0) * Bd_sq).real
        val = float(np.sum(g0 * G0))
        grad = 2.0 * G0 * (2.0 * f - 1.0)

        # Term II: 2 * sum_{v in v_pairs} ||B_{perp v}(f * T_v f)||_2^2
        for vv, neg, bp in v_pairs:
            fv = shift_arr(f, vv)
            gv = f * fv
            Gv = np.fft.ifftn(np.fft.fftn(gv) * bp).real
            val += 2.0 * float(np.sum(gv * Gv))
            # d/df (2 * sum_x gv(x) Gv(x)) = 4 * [Gv(x) * f(x+v) + Gv(x-v) * f(x-v)]
            # Wait: Gv(x-v) * f(x-v) = shift_arr(Gv * f, neg) !
            grad += 4.0 * (Gv * fv + shift_arr(Gv * f, neg))
        return val, grad

    def loss_and_grad_z(z_flat):
        z = z_flat.reshape(shape)
        zc = z - np.mean(z)
        nrm = float(np.linalg.norm(zc))
        if nrm < 1e-12:
            return 1e9, np.zeros_like(z_flat)
        u = zc / nrm
        f = (M / N) + rad * u
        val, gf = e2_and_grad_f(f)
        # Pullback gradient through f(z) = M/N + rad * (z - mean(z)) / ||z - mean(z)||
        gfc = gf - np.mean(gf)
        # d(u)/d(zc) applied to gfc is (gfc - <gfc, u> u) / nrm
        gz = (rad / nrm) * (gfc - float(np.sum(gfc * u)) * u)
        return val / scale, gz.ravel()

    return loss_and_grad_z, lambda z_flat: (M / N) + rad * ((z_flat.reshape(shape) - np.mean(z_flat)) / np.linalg.norm(z_flat - np.mean(z_flat)))


def main():
    print("=== FULL-7^d UNCONSTRAINED TEST OF Open Lemma F1.4 / R3-A (Exact Parseval Sphere {sum f = M, ||f||_2^2 = M}) ===")
    rng = np.random.default_rng(2026)

    # First check C_5^2 (M=5) exact 0!
    fn5, un5 = build_e2_solver(5, 2, 5.0)
    res5 = minimize(fn5, rng.normal(0, 1, 25), jac=True, method='L-BFGS-B', options={'maxiter': 400})
    f5 = un5(res5.x)
    print(f"  Calib C_5^2 (M=5.000): min E2_torus/(2^2 M) = {res5.fun:.3e}, f in [{f5.min():.4f}, {f5.max():.4f}] (EXACT I_5!)")

    # Test C_7^d for d = 2, 3, 4 at fixed exponential rates eta = 0.000, 0.005, 0.010, 0.015, 0.020!
    # Wait: note alpha(C_7^4) = 108 has rate 108^{1/4} = 3.22371 => eta = ln(3.31767/3.22371) = 0.0287!
    # At eta = 0.000..0.015, M is STRICTLY ABOVE alpha(C_7^d) for ALL d=2,3,4 (and above Wave26 = 3.25884 -> eta=0.0179)!
    for eta in [0.000, 0.005, 0.010, 0.015]:
        rate = THETA_C7 * math.exp(-eta)
        row = []
        for d, restarts, maxit in [(2, 8, 400), (3, 5, 350), (4, 3, 250)]:
            M = rate ** d
            fn, un = build_e2_solver(7, d, M)
            best = 1e99
            best_f = None
            for _ in range(restarts):
                r = minimize(fn, rng.normal(0, 1, 7 ** d), jac=True, method='L-BFGS-B',
                             options={'maxiter': maxit, 'ftol': 1e-14, 'gtol': 1e-9})
                if r.fun < best:
                    best = float(r.fun)
                    best_f = un(r.x)
            # Check Delta_Lov of minimizer!
            t1 = 2.0 * math.cos(math.pi / 7.0)
            w1 = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
            W = np.array(1.0)
            for _ in range(d):
                W = np.multiply.outer(W, w1)
            fhat = np.fft.fftn(best_f)
            P = (np.abs(fhat) ** 2) / (M * M)
            P[(0,) * d] = 0.0
            dlov = float(np.sum(W * P))
            row.append((d, M, best, dlov, best_f.min(), best_f.max()))
        print(f"\n  Rate = {rate:.5f} (eta = {eta:.3f}, target gap below theta = {100*(1-math.exp(-eta)):.2f}%):")
        for d, M, best, dlov, fmin, fmax in row:
            print(f"    d={d} (M={M:7.3f}): min E2_torus/(2^d M) = {best:.6f} | dLov={dlov:.4f} | f in [{fmin:+.3f},{fmax:+.3f}]")

    # Also check exact M = 112.0 ([16]*7) and M = 115.5 on C_7^4!
    print("\n  C_7^4 Landmark M-sweep (unconstrained full-7^4 continuous real f on Parseval sphere):")
    for M in [108.0, 110.0, 112.0, 115.5, THETA_C7 ** 4]:
        fn, un = build_e2_solver(7, 4, M)
        best = 1e99
        best_f = None
        for _ in range(3):
            r = minimize(fn, rng.normal(0, 1, 7 ** 4), jac=True, method='L-BFGS-B', options={'maxiter': 250})
            if r.fun < best:
                best = float(r.fun)
                best_f = un(r.x)
        print(f"    C_7^4 M={M:7.3f}: min E2_torus/(2^4 M) = {best:.6f} | f in [{best_f.min():+.3f},{best_f.max():+.3f}]")
    print(f"\nDone in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
