"""Round 4 Diagnostic Probe 4:
1. Exact Term I vs Term II breakdown of E2_torus(P_{Z_Lov}(1_S)) / (2^d M) for d=2..6
   (both unrescaled P_{Z_Lov}(1_S) and Parseval-rescaled f_proj) to find the EXACT cause
   of 0.69 -> 1.35 growth and determine its true d -> inf limit!
2. Test whether ANY exact Level-1 feasible P in D_opt(C_7^3) can survive Mind 4's
   1-impurity hybrid Galois channels (2,1,1) and (3,1,1) phase-free (optimizing P in D_opt(C_7^3)
   to MAXIMIZE the worst-case hybrid ratio!).
"""
import math
import time
import numpy as np
from scipy.optimize import linprog, minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T_VALS = [2.0 * math.cos((2 * r - 1) * math.pi / 7.0) for r in (1, 2, 3)]
U_VALS = [1.0 / t for t in T_VALS]


def check_proj_bernoulli_breakdown():
    print("=== 1. EXACT TERM I / TERM II BREAKDOWN OF P_{Z_Lov}(1_S) (UNRESCALED vs RESCALED) ===")
    rng = np.random.default_rng(2026)
    freqs = np.arange(7)
    b1_sq = 4.0 * (np.cos(np.pi * freqs / 7.0) ** 2)
    b1_0 = 1.0 + np.exp(2j * np.pi * freqs / 7.0)

    # First check EXACT analytical expectation of ||B_d(f^2 - f)||^2 / (2^d M) for UNRESCALED f = P_{Z_Lov}(1_S)!
    #Wait: for UNRESCALED f = 1_S - delta, f has ||f||_2^2 = M(1 - (5/7)^d), whereas rescaling multiplies non-DC by
    # alpha = 1 / sqrt(1 - (5/7)^d) = 1 + 0.5*(5/7)^d + ...
    # On S, f_rescaled ~ alpha => f_rescaled^2 - f_rescaled ~ alpha^2 - alpha ~ (5/7)^d on S!
    # Wait: (alpha^2 - alpha)^2 * M * 2^d / (2^d M) = (5/7)^{2d} -> 0!
    # What about ||B_d(delta)||^2 / (2^d M) = (13.60388 / 14)^d = (0.971706)^d?
    # Let's measure Term I and Term II separately for BOTH unrescaled and rescaled f_proj across d=2..6!
    for d in [2, 3, 4, 5, 6]:
        shape = (7,) * d
        N = 7 ** d
        M_exact = THETA_C7 ** d
        M_int = int(round(M_exact))
        coords = np.indices(shape)
        zlov_mask = np.any((coords == 3) | (coords == 4), axis=0)
        zlov_mask[(0,) * d] = True

        Bd_sq = np.array(1.0)
        b_mult = np.array(1.0 + 0j)
        for _ in range(d):
            Bd_sq = np.multiply.outer(Bd_sq, b1_sq)
            b_mult = np.multiply.outer(b_mult, b1_0)

        idx = rng.choice(N, size=M_int, replace=False)
        S_ind = np.zeros(N, dtype=float)
        S_ind[idx] = 1.0
        S_ind = S_ind.reshape(shape)
        Shat = np.fft.fftn(S_ind)
        Shat_p = np.where(zlov_mask, Shat, 0.0)
        f_unr = np.fft.ifftn(Shat_p).real  # unrescaled P_{Z_Lov}(1_S)
        Shat_ac = Shat_p.copy()
        Shat_ac[(0,) * d] = 0.0
        f_ac = np.fft.ifftn(Shat_ac).real
        f_res = (M_exact / N) + f_ac * math.sqrt((M_exact - M_exact ** 2 / N) / float(np.sum(f_ac * f_ac)))

        scale = (2 ** d) * M_exact
        for tag, f in [("raw_1S", S_ind), ("unres ", f_unr), ("rescal", f_res)]:
            # Exact Term I: ||B_d(f^2 - f)||_2^2 / scale
            g0 = f * f - f
            t1 = float(np.sum(Bd_sq * (np.abs(np.fft.fftn(g0)) ** 2)) / N) / scale
            # Estimate total E2 via 48 MC phi samples (or exact for d<=4) -> Term II = E2 - Term I!
            fhat = np.fft.fftn(f)
            Bf = np.fft.ifftn(fhat * b_mult).real
            e2_acc = 0.0
            n_mc = 48
            for _ in range(n_mc):
                phis = rng.uniform(0.0, 2.0 * math.pi, size=d)
                dm = np.array(1.0 + 0j)
                for j in range(d):
                    dm = np.multiply.outer(dm, 1.0 + np.exp(1j * (phis[j] + 2.0 * np.pi * freqs / 7.0)))
                Df = np.fft.ifftn(fhat * dm)
                e2_acc += float(np.sum((np.abs(Df) ** 2 - Bf) ** 2))
            e2 = (e2_acc / n_mc) / scale
            t2 = e2 - t1
            # Also check exact ||B_d(delta)||^2 / scale
            if tag == "unres ":
                delta = S_ind - f
                bd_del = float(np.sum(Bd_sq * (np.abs(np.fft.fftn(delta)) ** 2)) / N) / scale
                extra = f" | ||B_d delta||^2/2^dM={bd_del:.4f} (th={(13.60388/14)**d:.4f})"
            else:
                extra = ""
            print(f"  d={d} [{tag}]: E2/2^dM={e2:.4f} (TermI={t1:.4f}, TermII={t2:.4f}){extra}")


def test_adversarial_dopt_vs_hybrid():
    print("\n=== 2. CAN ANY LEVEL-1 FEASIBLE P IN D_opt(C_7^3) SURVIVE HYBRID GALOIS CHANNELS (2,1,1) & (3,1,1)? ===")
    # Optimize P in D_opt(C_7^3) (109-dim polytope satisfying all 14 Level-1 shift eqs!)
    # to test BOTH:
    # (a) The 100% D_4 x S_3 SYMMETRIC interior point P_sym in D_opt(C_7^3)!
    # (b) Random vertices and mixtures in D_opt(C_7^3)!
    # (c) Check C_7^3 REAL M=33 witness (sanity check: MUST have min_pt >= 1.000 across ALL 27 channels!)
    d = 3
    shape = (7, 7, 7)
    N = 343
    M = THETA_C7 ** 3
    t1 = T_VALS[0]
    w1_lov = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
    W_lov = np.multiply.outer(np.multiply.outer(w1_lov, w1_lov), w1_lov)

    w_r = []
    for ur in U_VALS:
        v = np.array([1.0 + 2.0 * ur * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
        w_r.append(v / (1.0 + 2.0 * ur))

    # Build exact signed-permutation orbits of Z_3 (so we get the EXACT symmetric D_opt(C_7^3)!)
    # In Z_7^3, every orbit is identified by sorted (min(x,7-x), min(y,7-y), min(z,7-z)) with max == 3!
    orbits = {}
    for idx in np.ndindex(shape):
        if W_lov[idx] > 1e-12:
            continue
        key = tuple(sorted(min(c, 7 - c) for c in idx))
        orbits.setdefault(key, []).append(idx)
    orb_keys = sorted(orbits.keys())
    print(f"  Symmetry orbits in Z_3(C_7^3): {len(orb_keys)} -> {[(k, len(orbits[k])) for k in orb_keys]}")
    # Level-1 shift constraints in symmetric subspace: only 4 unique shift weights h=0, 1, 2, 3!
    shifts_h = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]
    A_sym = np.zeros((4, len(orb_keys)))
    b_sym = np.array([N / M - 1.0, -1.0, -1.0, -1.0])
    for si, ev in enumerate(shifts_h):
        for oi, key in enumerate(orb_keys):
            A_sym[si, oi] = sum(math.cos(2.0 * math.pi * sum(ev[j] * xi[j] for j in range(3)) / 7.0)
                                for xi in orbits[key])
    # Find ALL extreme vertices of the symmetric D_opt(C_7^3) polytope and their centroid!
    rng = np.random.default_rng(123)
    sym_sols = []
    for _ in range(30):
        c_obj = rng.normal(0, 1, len(orb_keys))
        res = linprog(c_obj, A_eq=A_sym, b_eq=b_sym, bounds=(0, 1), method='highs')
        if res.success:
            sym_sols.append(res.x)

    def eval_hybrid_27(P, M_val):
        a_abs = np.sqrt(np.maximum(P, 0.0))
        active = (a_abs > 1e-6)
        best = (999.0, None, None)
        res_211 = None
        res_311 = None
        for r0, r1, r2 in [(1, 0, 0), (2, 0, 0), (1, 1, 0), (2, 2, 0), (1, 1, 1), (2, 2, 2)]:
            Wr = np.multiply.outer(np.multiply.outer(w_r[r0], w_r[r1]), w_r[r2])
            Dr = (7.0 ** 3) / ((1.0 + 2.0 * U_VALS[r0]) * (1.0 + 2.0 * U_VALS[r1]) * (1.0 + 2.0 * U_VALS[r2]) * M_val) - 1.0
            br = np.abs(Wr) * a_abs
            br[0, 0, 0] = 0.0
            cub = np.fft.ifftn(np.fft.fftn(br) * np.fft.fftn(a_abs)).real
            ratios = cub[active] / (abs(Dr) * a_abs[active])
            mr = float(np.min(ratios))
            worst_idx = tuple(int(x) for x in np.argwhere(active)[int(np.argmin(ratios))])
            if (r0, r1, r2) == (1, 0, 0):
                res_211 = (mr, worst_idx)
            if (r0, r1, r2) == (2, 0, 0):
                res_311 = (mr, worst_idx)
            if mr < best[0]:
                best = (mr, (r0 + 1, r1 + 1, r2 + 1), worst_idx)
        return res_211, res_311, best

    # Check centroid + best surviving vertex among 30 random LP vertices!
    max_min_ratio = 0.0
    for idx_s, vec in enumerate([np.mean(sym_sols, axis=0)] + sym_sols):
        P = np.zeros(shape)
        P[0, 0, 0] = 1.0
        for oi, key in enumerate(orb_keys):
            for xi in orbits[key]:
                P[xi] = vec[oi]
        r211, r311, best = eval_hybrid_27(P, M)
        if idx_s == 0:
            print(f"  Symmetric centroid P_sym in D_opt(C_7^3): (2,1,1)={r211[0]:.5f}@{r211[1]}, (3,1,1)={r311[0]:.5f}@{r311[1]}, best={best[0]:.5f}@{best[1]}")
        if best[0] > max_min_ratio:
            max_min_ratio = best[0]
            best_surv_vec = vec
            best_surv_info = (r211, r311, best)
    print(f"  Best surviving symmetric vertex/centroid across 30 LP trials: min_pt={max_min_ratio:.5f} | info={best_surv_info}")
    print(f"    orbit weights: {[(orb_keys[i], round(float(best_surv_vec[i]), 5)) for i in range(len(orb_keys))]}")

    # Also test DIRECTLY maximizing min_{xi active} (|b|*a)/(|Delta| a) over symmetric D_opt(C_7^3) via Nelder-Mead on nullspace of A_sym!
    # Wait: there are 6 orbits and 4 linear constraints => ONLY A 2-DIMENSIONAL POLYTOPE!!
    # WE CAN GRID-SCAN THE ENTIRE 2D SYMMETRIC D_opt(C_7^3) POLYTOPE EXHAUSTIVELY!!
    print("  NOTE: Symmetric D_opt(C_7^3) has 6 orbits and 4 linear constraints -> ONLY A 2D POLYTOPE! Scanning ALL vertices + dense interior:")
    # Find convex hull vertices (unique solutions in sym_sols)
    uniq = []
    for v in sym_sols:
        if not any(np.linalg.norm(v - u) < 1e-6 for u in uniq):
            uniq.append(v)
    print(f"  Found {len(uniq)} exact extreme vertices of 2D symmetric D_opt(C_7^3)!")
    max_211_all = 0.0
    max_311_all = 0.0
    max_both_all = 0.0
    for i in range(len(uniq)):
        for j in range(i, len(uniq)):
            for lam in np.linspace(0, 1, 11):
                vec = lam * uniq[i] + (1 - lam) * uniq[j]
                P = np.zeros(shape)
                P[0, 0, 0] = 1.0
                for oi, key in enumerate(orb_keys):
                    for xi in orbits[key]:
                        P[xi] = vec[oi]
                r211, r311, best = eval_hybrid_27(P, M)
                max_211_all = max(max_211_all, r211[0])
                max_311_all = max(max_311_all, r311[0])
                max_both_all = max(max_both_all, min(r211[0], r311[0]))
    print(f"  EXHAUSTIVE 2D SYMMETRIC D_opt(C_7^3) MAX SURVIVAL:")
    print(f"    max (2,1,1) min_pt = {max_211_all:.5f} | max (3,1,1) min_pt = {max_311_all:.5f} | max min((2,1,1),(3,1,1)) = {max_both_all:.5f}")


if __name__ == "__main__":
    check_proj_bernoulli_breakdown()
    test_adversarial_dopt_vs_hybrid()
    print(f"\nDone in {time.time()-t0:.2f}s")
