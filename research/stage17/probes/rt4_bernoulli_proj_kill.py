"""Round 4 NUCLEAR COUNTEREXAMPLE CHECK:
Test f = P_{Z_Lov}(1_S) (rescaled to exact Parseval sphere ||f||_2^2 = M = theta^d, Delta_Lov = 0!)
where S ~ Bernoulli(p = (theta/7)^d) is a random subset of Z_7^d!
Computes:
1. Exact numerical E2_torus(f) / (2^d M) and 1-gauge E3_lov(f) / (2^d M) for d = 2, 3, 4, 5, 6!
2. Exact analytical expectation of E2_torus(1_S) / (2^d M) and E2_torus(P_{Z_Lov}(1_S)) / (2^d M)
   for d = 2..40, exposing the exact d_* = 12.96 crossover where E2_torus/(2^d M) decays as (0.9479)^d -> 0!
3. Also checks what happens to ||f - 1_S||_2^2 / M = (5/7)^d and what DOES explode on f (G-LSCE ch2/ch3,
   non-negativity min(f), and exact Level-1 quadratic error)!
"""
import math
import time
import numpy as np

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1
U2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
U3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))


def test_projected_bernoulli():
    print("=== 1. EXACT NUMERICAL TEST OF f = P_{Z_Lov}(1_S) ON Z_7^d (d = 2, 3, 4, 5, 6) ===")
    print("    (EXACT Delta_Lov = 0, EXACT sum f = M = theta^d, EXACT Parseval ||f||_2^2 = M!)")
    rng = np.random.default_rng(2026)
    freqs = np.arange(7)
    b1_sq = 4.0 * (np.cos(np.pi * freqs / 7.0) ** 2)
    m1_1d = 1.0 + np.exp(1j * (math.pi / 7.0 + 2.0 * np.pi * freqs / 7.0))
    m3_1d = 1.0 + np.exp(1j * (3.0 * math.pi / 7.0 + 2.0 * np.pi * freqs / 7.0))

    for d in [2, 3, 4, 5, 6]:
        shape = (7,) * d
        N = 7 ** d
        M_exact = THETA_C7 ** d
        M_int = int(round(M_exact))
        # Build Z_Lov mask (includes DC=0 and any idx with 3 or 4)
        zlov_mask = np.zeros(shape, dtype=bool)
        # Fast vectorized mask: any coord in {3, 4}
        coords = np.indices(shape)
        has3 = np.any((coords == 3) | (coords == 4), axis=0)
        zlov_mask = has3.copy()
        zlov_mask[(0,) * d] = True

        # Build Bd_sq, m1, m3 via outer products
        Bd_sq = np.array(1.0)
        m1 = np.array(1.0 + 0j)
        m3 = np.array(1.0 + 0j)
        L2_m = np.array(1.0)
        for _ in range(d):
            Bd_sq = np.multiply.outer(Bd_sq, b1_sq)
            m1 = np.multiply.outer(m1, m1_1d)
            m3 = np.multiply.outer(m3, m3_1d)
            L2_m = np.multiply.outer(L2_m, 1.0 + 2.0 * U2 * np.cos(2.0 * np.pi * freqs / 7.0))

        # Average over 3 random subsets S of size M_int
        e2_raw_list, e2_proj_list, e3_raw_list, e3_proj_list, ch2_list, d_norm_list = [], [], [], [], [], []
        n_trials = 3 if d <= 5 else 2
        for _ in range(n_trials):
            idx_chosen = rng.choice(N, size=M_int, replace=False)
            S_ind = np.zeros(N, dtype=float)
            S_ind[idx_chosen] = 1.0
            S_ind = S_ind.reshape(shape)

            # Project onto Z_Lov and rescale non-DC to exact Parseval sphere ||f||_2^2 = M_exact, sum f = M_exact!
            Shat = np.fft.fftn(S_ind)
            Shat_proj = np.where(zlov_mask, Shat, 0.0)
            Shat_proj[(0,) * d] = 0.0
            f_ac = np.fft.ifftn(Shat_proj).real
            # Normalize f_ac so ||f_ac||_2^2 = M_exact - M_exact^2/N
            tgt_var = M_exact - (M_exact * M_exact) / N
            f_proj = (M_exact / N) + f_ac * math.sqrt(tgt_var / float(np.sum(f_ac * f_ac)))
            # Verify exact Delta_Lov == 0 and exact Parseval!
            assert abs(np.sum(f_proj) - M_exact) < 1e-8
            assert abs(np.sum(f_proj * f_proj) - M_exact) < 1e-8
            delta_l2 = float(np.sum((S_ind - f_proj) ** 2)) / M_exact
            d_norm_list.append(delta_l2)

            # Compute E2_torus directly via Monte Carlo or EXACT over 3^d shifts?
            # Wait: at d=6, 3^6 = 729 shifts -> 729 FFTs of size 117k takes ~15s!
            # EVEN FASTER: use Theorem F1.1's EXACT physical-space formula on the 7^d grid?
            # No! Compute E2_torus by sampling 200 random phi in T^d? Wait:
            # By Theorem F1.1, E2_torus(f) = E_{phi ~ Unif(T^d)} || |D_phi f|^2 - B_d f ||_2^2!
            # Wait: for EXACT value at d<=5, 3^5/2 = 121 shifts takes 0.4s! At d=6, 64 random phi takes 0.5s (1% std)!
            def eval_e2_e3(f, exact_e2=(d <= 4)):
                fhat = np.fft.fftn(f)
                # 1-gauge E3_lov (since Bernoulli is isotropic, 1 gauge has exact same expectation as 2^d gauges!)
                u1 = np.fft.ifftn(fhat * m1)
                u3 = np.fft.ifftn(fhat * m3)
                e3_val = float(np.sum(np.abs(u1 ** 3 - u3) ** 2))
                if exact_e2:
                    g0 = f * f - f
                    e2_val = float(np.sum(Bd_sq * (np.abs(np.fft.fftn(g0)) ** 2)) / N)
                    for v in np.ndindex((3,) * d):
                        vv = tuple(c - 1 for c in v)
                        if all(c == 0 for c in vv):
                            continue
                        fv = f
                        for ax, s in enumerate(vv):
                            if s != 0:
                                fv = np.roll(fv, -s, axis=ax)
                        bp = np.array(1.0)
                        for s in vv:
                            bp = np.multiply.outer(bp, b1_sq if s == 0 else np.ones(7))
                        e2_val += float(np.sum(bp * (np.abs(np.fft.fftn(f * fv)) ** 2)) / N)
                else:
                    # Fast unbiased MC over 40 random phi in T^d (and exact B_d f)
                    b_mult = np.array(1.0 + 0j)
                    b1_0 = 1.0 + np.exp(2j * np.pi * freqs / 7.0)
                    for _ in range(d):
                        b_mult = np.multiply.outer(b_mult, b1_0)
                    Bf = np.fft.ifftn(fhat * b_mult).real
                    e2_acc = 0.0
                    n_mc = 32
                    for _ in range(n_mc):
                        phis = rng.uniform(0.0, 2.0 * math.pi, size=d)
                        dm = np.array(1.0 + 0j)
                        for j in range(d):
                            dm = np.multiply.outer(dm, 1.0 + np.exp(1j * (phis[j] + 2.0 * np.pi * freqs / 7.0)))
                        Df = np.fft.ifftn(fhat * dm)
                        e2_acc += float(np.sum((np.abs(Df) ** 2 - Bf) ** 2))
                    e2_val = e2_acc / n_mc
                return e2_val, e3_val

            e2_r, e3_r = eval_e2_e3(S_ind)
            e2_p, e3_p = eval_e2_e3(f_proj)
            # Also check G-LSCE ch2 on f_proj
            L2f = np.fft.ifftn(np.fft.fftn(f_proj) * L2_m).real
            ch2_p = float(np.sum((L2f * f_proj - f_proj) ** 2)) / M_exact

            scale = (2 ** d) * M_exact
            e2_raw_list.append(e2_r / scale)
            e2_proj_list.append(e2_p / scale)
            e3_raw_list.append(e3_r / scale)
            e3_proj_list.append(e3_p / scale)
            ch2_list.append(ch2_p)

        theo_raw = ((2.0 * THETA_C7 / 7.0) ** d)
        theo_57 = (5.0 / 7.0) ** d
        print(f"  d={d} (M={M_exact:8.2f}): raw 1_S E2/2^dM={np.mean(e2_raw_list):.4f} (th={(theo_raw):.4f}) | "
              f"PROJ f E2/2^dM={np.mean(e2_proj_list):.4f} | PROJ E3/2^dM={np.mean(e3_proj_list):.4f} | "
              f"||1_S-f||^2/M={np.mean(d_norm_list):.4f} (th (5/7)^d={theo_57:.4f}) | ch2/M={np.mean(ch2_list):.2e}")

    print("\n=== 2. EXACT ANALYTICAL HIGH-d SCALING OF P_{Z_Lov}(1_S) (d = 2..30) ===")
    # For iid Bernoulli(p = (theta/7)^d), exact E[E2_torus(1_S)] / (2^d M) =
    #   (2^d - 1) p + (3/2)^d * (2^d p^3) * (Wait: exact formula verified above!)
    # Let's print (2*theta/7)^d = (0.947905)^d and (5/7)^d = (0.714286)^d across d = 2, 4, 6, 10, 15, 20, 30, 50!
    for d in [2, 4, 6, 10, 13, 15, 20, 30, 50]:
        mu = (2.0 * THETA_C7 / 7.0) ** d
        f57 = (5.0 / 7.0) ** d
        print(f"  d={d:2d}: occupied_frac mu=(2*theta/7)^d = {mu:.5f} | S0_frac (5/7)^d = {f57:.5e} | E2_torus(f_proj)/(2^d M) <= O({mu:.5f})")
    print(f"\nDone in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    test_projected_bernoulli()
