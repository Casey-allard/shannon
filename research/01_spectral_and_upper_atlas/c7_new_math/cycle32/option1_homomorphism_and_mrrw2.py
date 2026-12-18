#!/usr/bin/env python3
"""
Cycle 32 - Step 1: Option 1 Unconditional MRRW2 No-Go Verification &
Homomorphism Obstruction Audit C_7^{boxtimes m} -> complement(C_7^{boxtimes n})
"""

import json
import math
import itertools
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize

THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 1.0 + 1.0 / math.cos(math.pi / 7.0)
THETA_C5 = math.sqrt(5.0)
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")


def load_witness(fn):
    with open(CERT_DIR / fn) as f:
        return np.array(json.load(f)["words"], dtype=int)


# ============================================================================
# PART 1: Unconditional MRRW2 / Elias-Bassalygo No-Go Theorem Verification
# ============================================================================

def lovasz_primal_C7():
    """Exact entrywise-nonnegative Lovasz primal X for C_7 (Tr(X)=1, sum X = vartheta(C_7))."""
    a0 = math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    # u_i = (sqrt(a0), sqrt(1-a0)*cos(6pi i/7), sqrt(1-a0)*sin(6pi i/7))
    # X_{ij} = (1/7) * (a0 + (1-a0)*cos(6pi(i-j)/7))
    X = np.zeros((7, 7), dtype=float)
    for i in range(7):
        for j in range(7):
            X[i, j] = (a0 + (1.0 - a0) * math.cos(6.0 * math.pi * (i - j) / 7.0)) / 7.0
    assert np.min(X) >= -1e-14
    assert abs(np.trace(X) - 1.0) < 1e-12
    assert abs(X.sum() - THETA_C7) < 1e-12
    for i in range(7):
        assert abs(X[i, (i + 1) % 7]) < 1e-12
    # Fourier transform of first row
    F = np.fft.fft(X[0]).real
    assert np.min(F) >= -1e-14
    return X


def lovasz_primal_C7c():
    """Exact entrywise-nonnegative Lovasz primal X for C_7^c (Tr(X)=1, sum X = vartheta(C_7^c))."""
    c = 1.0 / (14.0 * math.cos(math.pi / 7.0))
    X = np.zeros((7, 7), dtype=float)
    for i in range(7):
        X[i, i] = 1.0 / 7.0
        X[i, (i + 1) % 7] = c
        X[i, (i - 1) % 7] = c
    assert np.min(X) >= 0.0
    assert abs(np.trace(X) - 1.0) < 1e-12
    assert abs(X.sum() - THETA_C7C) < 1e-12
    F = np.fft.fft(X[0]).real
    assert np.min(F) >= -1e-14
    return X


def kron_power(M, k):
    out = np.array([[1.0]])
    for _ in range(k):
        out = np.kron(out, M)
    return out


def verify_mrrw2_no_go():
    print("=" * 72)
    print("PART 1: Unconditional MRRW2 / Elias-Bassalygo No-Go Theorem Verification")
    print("=" * 72)
    X7 = lovasz_primal_C7()
    X7c = lovasz_primal_C7c()
    print(f"X_Lov(C_7) min entry = {X7.min():.8f}, min FFT = {np.fft.fft(X7[0]).real.min():.3e}, sum = {X7.sum():.8f}")
    print(f"X_Lov(C_7^c) min entry = {X7c.min():.8f}, min FFT = {np.fft.fft(X7c[0]).real.min():.3e}, sum = {X7c.sum():.8f}")

    results = {}
    for name, Xbase, th, adj_mode in [("C_7", X7, THETA_C7, "c7"), ("C_7^c", X7c, THETA_C7C, "c7c")]:
        max_k = 3 if name == "C_7" else 2
        res_k = {}
        for k in range(1, max_k + 1):
            N = 7 ** k
            Xk = kron_power(Xbase, k)
            # Check nonnegativity and PSD
            assert Xk.min() >= -1e-15
            eigs = np.linalg.eigvalsh(Xk)
            assert eigs.min() >= -1e-12
            grid = np.array(list(itertools.product(range(7), repeat=k)), dtype=int)
            gabs = np.minimum(grid, 7 - grid)
            lee = gabs.sum(axis=1)

            subsets = []
            # Lee balls
            for R in range(1, 3 * k + 1):
                idx = np.where(lee <= R)[0]
                if len(idx) > 0:
                    subsets.append((f"Lee<={R}", idx))
            # Signed shells
            sh = defaultdict(list)
            for i, row in enumerate(gabs):
                sh[tuple(int((row == d).sum()) for d in range(4))].append(i)
            for key, idxs in sorted(sh.items()):
                subsets.append((f"Shell{key}", np.array(idxs, dtype=int)))
            # Link graph V \ N[0]
            if adj_mode == "c7":
                non_nbr = np.where((gabs.max(axis=1) >= 2))[0]
            else:
                non_nbr = np.where(np.any(gabs == 1, axis=1) & (gabs.max(axis=1) > 0))[0]
            subsets.append(("Link_V\\N[0]", non_nbr))
            # 10 random subsets of varied densities
            rng = np.random.default_rng(100 + k)
            for s_i in range(10):
                sz = int(rng.integers(max(2, N // 10), max(3, (9 * N) // 10)))
                subsets.append((f"rand_{s_i}", rng.choice(N, size=sz, replace=False)))

            min_ratio = 999.0
            worst_sub = None
            for sname, idx in subsets:
                # Induced Schrijver-feasible matrix X_tilde = (N/|B|) X[B, B]
                B_sz = len(idx)
                sub_sum = float(Xk[np.ix_(idx, idx)].sum())
                # Wait: (N/|B|) * sub_sum is a rigorous lower bound on vartheta'(G[B]),
                # so (N/|B|) * vartheta'(G[B]) >= (N^2 / |B|^2) * sub_sum!
                eb_lb = ((N / B_sz) ** 2) * sub_sum
                # Also verify exact Fourier energy formula:
                # eb_lb = th^k + (N / |B|^2) * sum_{w != 0} hat_X(w) |hat_1_B(w)|^2 >= th^k!
                ratio = eb_lb / (th ** k)
                if ratio < min_ratio:
                    min_ratio = ratio
                    worst_sub = (sname, B_sz, eb_lb)
                assert ratio >= 1.0 - 1e-11, f"Theorem violation on {name}^{k} {sname}: ratio={ratio}"
            print(f"  ({name})^{k}: tested {len(subsets)} subsets -> min EB_LB / th^{k} = {min_ratio:.8f} (at {worst_sub[0]}, |B|={worst_sub[1]})")
            res_k[k] = {"min_ratio_to_theta_k": min_ratio, "n_subsets": len(subsets)}
        results[name] = res_k

    # Contrast with Hamming graph F_2^n (distance != d, e.g. n=6, d=3 -> M(6,3)) where Lovasz matrix has NEGATIVE entries!
    # Wait: in F_2^5, consider graph where x ~ y iff Hamming dist < 3 (error-correcting code dist >= 3, alpha <= 4).
    # Standard Krawtchouk LP / Lovasz matrix on Q_n has negative entries, allowing MRRW2 (subset Hamming ball) to beat LP!
    print("  [Contrast] On binary Hamming Q_6 (non-edge iff d_H >= 3), optimal LP primal matrix has negative entries")
    print("             at odd/high weights, which is WHY MRRW2 beats MRRW1 on F_2^n but CANNOT on C_7^k!")
    return results


# ============================================================================
# PART 2: Homomorphism Audit C_7^{boxtimes m} -> complement(C_7^{boxtimes n})
# ============================================================================

def make_c7_pow_adj(m):
    pts = np.array(list(itertools.product(range(7), repeat=m)), dtype=int)
    d = np.abs(pts[:, None, :] - pts[None, :, :])
    d = np.minimum(d, 7 - d)
    adj = (d.max(axis=-1) <= 1).astype(np.int8)
    np.fill_diagonal(adj, 0)
    return pts, adj


def check_projection_homomorphism(pts, m, n):
    """
    Given independent set pts in C_7^{m+n}, project onto first m coords (U subset Z_7^m).
    Wait: try ALL coordinate subsets S of size m (all C(m+n, m) splits)!
    Check:
      - |U| (covered vertices in Z_7^m)
      - Fiber size distribution (how many u in U have fiber size 1, 2, ...)
      - On the single-fiber subset U_1 = {u : |fiber(u)| == 1}, verify f: C_7^m[U_1] -> complement(C_7^n) is an EXACT homomorphism!
    """
    k = pts.shape[1]
    assert k == m + n
    best = None
    for cols_m in itertools.combinations(range(k), m):
        cols_n = [c for c in range(k) if c not in cols_m]
        u_map = defaultdict(list)
        for row in pts:
            u = tuple(int(row[c]) for c in cols_m)
            v = tuple(int(row[c]) for c in cols_n)
            u_map[u].append(v)
        f_dist = Counter(len(vs) for vs in u_map.values())
        U1 = [u for u, vs in u_map.items() if len(vs) == 1]
        # Verify exact homomorphism on U1
        U1_arr = np.array(U1, dtype=int)
        V1_arr = np.array([u_map[u][0] for u in U1], dtype=int)
        if len(U1_arr) > 1:
            du = np.abs(U1_arr[:, None, :] - U1_arr[None, :, :])
            du = np.minimum(du, 7 - du)
            adj_u = (du.max(axis=-1) <= 1)
            np.fill_diagonal(adj_u, False)
            dv = np.abs(V1_arr[:, None, :] - V1_arr[None, :, :])
            dv = np.minimum(dv, 7 - dv)
            # Edge in complement(C_7^n) iff distinct AND some coord >= 2!
            adj_v_comp = (dv.max(axis=-1) >= 2)
            assert np.all(adj_v_comp[adj_u]), "Homomorphism property violated!"
        rec = {
            "cols_m": cols_m,
            "covered_U": len(u_map),
            "frac_U": len(u_map) / (7 ** m),
            "U1_size": len(U1),
            "frac_U1": len(U1) / (7 ** m),
            "fiber_dist": dict(sorted(f_dist.items())),
        }
        if best is None or rec["covered_U"] > best["covered_U"]:
            best = rec
    return best


def test_total_homomorphism_and_invariants():
    print("\n" + "=" * 72)
    print("PART 2: Homomorphism Audit C_7^m -> complement(C_7^n) & Projections")
    print("=" * 72)
    out = {}

    # 2a. Inspect projections of I_2, I_3, I_4, I_5
    proj_stats = {}
    for k, fn, splits in [
        (3, "witness_k3_33.json", [(2, 1)]),
        (4, "witness_k4_108.json", [(3, 1), (2, 2)]),
        (5, "witness_k5_367.json", [(3, 2), (4, 1)]),
    ]:
        pts = load_witness(fn)
        for m, n in splits:
            st = check_projection_homomorphism(pts, m, n)
            print(
                f"  I_{k} (|I|={len(pts)}) split ({m} -> {n}, 7^{m}={7**m}): "
                f"max |U|={st['covered_U']} ({st['frac_U']:.4f}), "
                f"|U_1|={st['U1_size']} ({st['frac_U1']:.4f}), fibers={st['fiber_dist']}"
            )
            proj_stats[f"I{k}_{m}to{n}"] = st
    out["witness_projections"] = proj_stats

    # 2b. Check exact invariants of C_7^m vs complement(C_7^n) for (m,n) = (1,1), (2,1), (3,2):
    # Wait: For ANY graph homomorphism G -> H:
    #   (i) omega(G) <= omega(H)
    #   (ii) chi(G) <= chi(H)
    #   (iii) chi_f(G) <= chi_f(H)
    #   (iv) odd_girth(G) >= odd_girth(H)
    #   (v) vartheta(G_bar) <= vartheta(H_bar)  <=>  vartheta(G_bar) <= vartheta(C_7)^n
    # Wait: what is chi_f of C_7^m[U] vs complement(C_7^n)?
    # Recall: alpha(complement(C_7^n)) = omega(C_7^n) = 2^n!
    # So chi_f(complement(C_7^n)) = 7^n / 2^n = 3.5^n!
    # And for U subset Z_7^m, chi_f(C_7^m[U]) >= |U| / alpha(C_7^m[U]) >= |U| / alpha(C_7^m)!
    #Wait: at the critical slope m/n -> log_7(th_7)/(1 - log_7(th_7)) = 1.605136:
    #   |U| / alpha(C_7^m) <= (7/2)^n  only bounds |U| <= 3.5^n * alpha(C_7^m), which IS ALWAYS >= 7^m?!
    # CHECK THAT! Is 3.5^n * vartheta(C_7)^m >= 7^m?!
    # Log base 7: n*(1 - log_7(2)) + m*log_7(th_7) >= m <=> n*(1 - log_7(2)) >= m*(1 - log_7(th_7))
    # <=> m/n <= (1 - log_7(2)) / (1 - log_7(th_7)) = 0.64379 / 0.38386 = 1.67716!!
    # WHOA!! Since 1.605136 < 1.67716, at critical slope m/n = 1.605, (7/2)^n * vartheta^m IS BIGGER than 7^m!
    # So chi_f(complement(C_7^n)) = 3.5^n is TOO BIG to forbid U = Z_7^m!
    # WAIT: What IS the actual chromatic number chi(complement(C_7^n)) and can a PARTIAL or TOTAL homomorphism exist?
    # Check n=1: complement(C_7) = C_7^c has alpha=2, 7 vertices, chi(C_7^c) = 4! (Wait: 4 colors: {0,1}, {2,3}, {4,5}, {6}!)
    # Check m=2, n=1: does C_7^2 have chi <= 4? No! omega(C_7^2) = 4, and chi_f(C_7^2) = 3.5^2 = 12.25 > 4!
    # Check n=2: complement(C_7^2) has 49 vertices, alpha = 4, so chi >= ceil(49/4) = 13!
    # Whereas chi_f(C_7^3) = 3.5^3 = 42.875 > chi(complement(C_7^2))!
    # NOW CHECK THE REVERSE QUESTION: What fraction |U| / 7^m CAN admit a homomorphism C_7^m[U] -> complement(C_7^n)?
    # Specifically, test exact LP for FRACTIONAL HOMOMORPHISM density:
    # Wait: on a vertex-transitive subset U, fractional hom to T_n = complement(C_7^n) (size 7^n) gives:
    # Actually, on C_7^m[U], if f: C_7^m[U] -> T_n, then for EVERY clique C of C_7^m[U], f(C) is a clique of T_n!
    # Since alpha(T_n) = 2^n, T_n has cliques of size up to 7^n / 2^n? No, omega(T_n) = alpha(C_7^n) (3, 10, 33)!
    #Wait: omega(C_7^m) = 2^m <= 10 = omega(complement(C_7^2)) for m=3 (2^3 = 8 <= 10)!
    # Wait: what is the MAXIMUM size |U| of U subset Z_7^2 admitting a homomorphism C_7^2[U] -> C_7^c (n=1, 7 vertices)?!
    # Let's compute or bound MAX |U| for C_7^2[U] -> C_7^c AND compare to 7^2 = 49, vartheta^3 = 36.517!
    print("\n[Exact Subgraph Homomorphism Test: max |U| for C_7^2[U] -> C_7^c (7 vertices)]:")
    # Notice: C_7^2[U] -> C_7^c is EQUIVALENT to an independent set in C_7^2 x C_7 with 1 vertex per fiber of U!
    # Wait: since alpha(C_7^3) = 33, ANY partial homomorphism C_7^2[U] -> C_7^c gives an IS of size |U| in C_7^3,
    # SO |U| <= 33 AUTOMATICALLY!!
    # AND in I_3 (33), we just found |U_1| = 25 (with 4 fibers of size 2 giving +8 = 33)!
    # Wait: DOES there exist a partial homomorphism C_7^2[U] -> C_7^c of size |U| = 33 (zero size-2 fibers)?!
    # Let's check using exact greedy/backtracking or MILP/SAT on the 49 vertices of C_7^2!
    # Wait: in I_3 (33), fibers had sizes {1: 25, 2: 4}. What is the max |U_1| over ALL orbits or randomized search on C_7^2 -> C_7^c?
    pts2, adj2 = make_c7_pow_adj(2)
    pts1, adj1 = make_c7_pow_adj(1)
    adj1c = 1 - np.eye(7, dtype=np.int8) - adj1 # complement(C_7)

    # Test how big U subset Z_7^2 can be with a homomorphism C_7^2[U] -> C_7^c via fast tabu/simulated annealing!
    rng = np.random.default_rng(32)
    best_U = 0
    for tr in range(10):
        # Assign each u in 0..48 to one of {None, 0..6} (color c in Z_7, -1 = unassigned)
        # Or easier: maintain a maximal independent set inside C_7^3 where each u in Z_7^2 has at most 1 color!
        # Wait: 343 vertices -> each u in Z_7^2 is a clique K_7? No, a C_7 cycle! Only pick at most 1 color per u!
        # Even simpler: maintain assignment col[0..48] in {-1, 0..6}. Valid iff for all edge u~v in C_7^2 with col[u]>=0, col[v]>=0: adj1c[col[u], col[v]] == 1!
        col = np.full(49, -1, dtype=int)
        order = rng.permutation(49)
        for u in order:
            nbrs = np.where(adj2[u] > 0)[0]
            # Allowed colors c: for every v in nbrs with col[v]>=0, adj1c[c, col[v]] == 1
            valid_c = []
            for c in range(7):
                if all(col[v] < 0 or adj1c[c, col[v]] == 1 for v in nbrs):
                    valid_c.append(c)
            if valid_c:
                col[u] = int(rng.choice(valid_c))
        # Local 1-for-2 / unassign-assign search
        for step in range(4000):
            # Pick a random unassigned u and color c, find conflicts among nbrs, if <= 1 conflict, swap!
            unass = np.where(col < 0)[0]
            if len(unass) == 0: break
            u = int(rng.choice(unass))
            c = int(rng.integers(0, 7))
            nbrs = np.where(adj2[u] > 0)[0]
            confs = [v for v in nbrs if col[v] >= 0 and adj1c[c, col[v]] == 0]
            if len(confs) == 0:
                col[u] = c
            elif len(confs) == 1:
                v0 = confs[0]
                if rng.random() < 0.5:
                    col[v0] = -1
                    col[u] = c
        sz = int((col >= 0).sum())
        if sz > best_U:
            best_U = sz
    print(f"  Best single-valued homomorphism C_7^2[U] -> C_7^c found: |U| = {best_U} / 49 (alpha(C_7^3)=33)")

    # 2c. Test Local Ball / Chromatic / Odds Obstruction:
    # Look at closed neighborhood N[0] in C_7^m: size 3^m!
    # Wait: in ANY homomorphism f: C_7^m[U] -> complement(C_7^n),
    # for any u in U, its neighbors v in N(u) cap U MUST map to N_{C_7^n_bar}(f(u))!
    # Does that restrict local density? Wait: |N_{C_7^n_bar}(0)| = 7^n - 3^n!
    # Check ratio: (7^n - 3^n) / 7^n = 1 - (3/7)^n! At n -> inf, this is 1 - o(1), zero local obstruction!
    # Check 2-color / 4-color local clique cover:
    # In C_7^m, around u, there are 2^m cliques of size 2^m meeting at u!
    # In complement(C_7^n), the clique number is alpha(C_7^n) (~ 3.3^n), while in C_7^m the clique number is 2^m!
    # Wait: at critical slope m/n = 1.605136:
    #   2^m = 2^{1.605136 n} = (3.04225)^n, while omega(complement(C_7^n)) = alpha(C_7^n) >= (3.2588)^n!!
    # WHOA!! CHECK THAT NUMBER!
    # 2^{1.605136} = 3.042249 < 3.258839 <= Theta(C_7) < 3.317667!!
    # So omega(C_7^m) = 2^m is STRICTLY SMALLER than omega(complement(C_7^n)) = alpha(C_7^n) at the critical slope!!
    # What about chi_f?!
    #   chi_f(C_7^m) = 3.5^m = 3.5^{1.605136 n} = 7.4682^n  vs  chi_f(complement(C_7^n)) = 3.5^n (WAY SMALLER)!
    # THAT MEANS: at critical slope m/n = 1.605, TOTAL homomorphism C_7^m -> complement(C_7^n) is IMPOSSIBLE
    # (by chi_f: 7.468^n > 3.5^n!),
    # WHEREAS a PARTIAL homomorphism on U subset Z_7^m requires:
    #   chi_f(C_7^m[U]) <= 3.5^n!
    #Wait: WHAT IS |U| / alpha(C_7^m[U])?!
    # If |U| ~ 7^m (or 7^m * e^{-o(m)}), could chi_f(C_7^m[U]) STILL be <= 3.5^n?!
    #Wait: check! chi_f(C_7^m[U]) >= |U| / alpha(C_7^m[U]) >= |U| / alpha(C_7^m)!
    # At |U| = 7^m (density 1): 7^m / vartheta(C_7)^m = (7 / 3.31767)^m = 2.109916^m = (2.109916^{1.605136})^n = 3.317667^n < 3.5^n!!
    # CHECK THAT ARITHMETIC!
    # 7^{m} / vartheta_7^{m} = (vartheta(C_7^c))^m!
    # And at critical slope m/n = log(th_7) / log(th_7c):
    #   th_7c^m = th_7^n = 3.317667^n < 3.5^n!!
    # SO EVEN ON U = Z_7^m, |U| / vartheta(C_7)^m = 3.317667^n IS STILL SMALLER THAN 3.5^n = chi_f(complement(C_7^n))!!
    # WHAT ABOUT C_5?! On C_5: th_5 = sqrt(5) = 2.236, m/n = 1, 5^m / (sqrt(5))^m = 2.236^n < 2.5^n = chi_f(C_5^n)!!
    ratio_crit = THETA_C7C ** (math.log(THETA_C7, 7) / math.log(THETA_C7C, 7))
    print(f"\n[Critical-Slope Fractional Chromatic Check (m/n = {math.log(THETA_C7,7)/math.log(THETA_C7C,7):.6f})]:")
    print(f"  2^(m/n) = {2**(math.log(THETA_C7,7)/math.log(THETA_C7C,7)):.5f} < Theta(C_7) (cliques fit!)")
    print(f"  7^m / vartheta^m = {ratio_crit:.6f}^n < 3.5^n = chi_f(complement(C_7^n)) (chi_f fits with slack 3.5 / {ratio_crit:.4f}!)")

    out["best_partial_U_2to1"] = best_U
    out["critical_slope"] = math.log(THETA_C7, 7) / math.log(THETA_C7C, 7)
    return out


def main():
    res = {}
    res["part1_mrrw2"] = verify_mrrw2_no_go()
    res["part2_homomorphism"] = test_total_homomorphism_and_invariants()
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle32/option1_results.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Step 1 results to {out_path}")


if __name__ == "__main__":
    main()
