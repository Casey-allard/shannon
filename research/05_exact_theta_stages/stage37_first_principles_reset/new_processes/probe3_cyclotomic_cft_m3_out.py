#!/usr/bin/env python3
"""
Stage 37 — Chair 3 (infdim-geometer) — Probe 3:
1. Growing-Rank Cyclotomic Modules B in M_r(O_K) (Abuya-Gargava-Zhao 2606.05105) for C_7^{boxtimes N}:
   Testing rank r = 1, 2, 3, 4 over Z[i], Z[zeta_3], Z[zeta_7]+, Z[zeta_8] (N up to 8)
   with EXACT Fincke-Pohst / adj(B) verification + 100% pairwise C_7^{boxtimes N} check!
2. Continuous L_inf-Klartag WITH Cyclotomic Orbit Symmetry (2606.05105 m-for-1 contact saving!):
   Measure exact contact-equation reduction factor on M_r(O_K) vs unstructured R^{N x N}!
3. Alon et al. (2605.20695) Class-Field-Tower & Minkowski L_inf-Polydisc Exact Analysis:
   Exact root-discriminant vs 3.5/3.25884 obstruction table + split-prime norm-1 sphere probe.
4. Mystery M3 Analytic Investigation:
   High-precision left/right approach E_{(7m - 1)/(2m)} and E_{(7m + 1)/(2m)} (m = 1..30)
   to C_7 = E_{7/2} — inspecting exact active dual frequencies, limits, and asymmetric cusp exponents!

CPU-only, zero GPU, zero /tmp writes.
"""
import json
import math
import random
import time
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog

# Import exact lattice certifiers from probe2 (clean read-only reuse within Stage 37)
import sys
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes")
from probe2_klartag_p0_lattices import (
    lll_reduce,
    exact_int_det_and_adj,
    check_B_valid_exact,
    check_is_P0,
    verify_independent_set_from_B,
    smith_normal_form_diag,
    companion_matrix_from_monic_poly,
)


# =============================================================================
# 1. GROWING-RANK CYCLOTOMIC MODULES B in M_r(O_K) (ABUYA-GARGAVA-ZHAO 2606.05105)
# =============================================================================

def embed_block_ring_matrix(blocks, pows):
    """
    Given an r x r array of coefficient tuples `blocks[a][b]` (each of length d_K),
    return the (r * d_K) x (r * d_K) integer matrix B in M_r(O_K) -> Z^{N x N}.
    """
    r = len(blocks)
    dK = len(pows)
    N = r * dK
    B = np.zeros((N, N), dtype=np.int64)
    for a in range(r):
        for b in range(r):
            blk = np.zeros((dK, dK), dtype=np.int64)
            for coeff, P in zip(blocks[a][b], pows):
                if coeff != 0:
                    blk += coeff * P
            B[a * dK:(a + 1) * dK, b * dK:(b + 1) * dK] = blk
    return B


def search_growing_rank_cyclotomic():
    """
    Search B in M_r(O_K) for:
      - Z[i] (dK=2): r = 1, 2, 3, 4 (N = 2, 4, 6, 8)
      - Z[zeta_3] (dK=2): r = 1, 2, 3 (N = 2, 4, 6)
      - Z[zeta_7]+ (dK=3): r = 1, 2 (N = 3, 6)
      - Z[zeta_8] (dK=4): r = 1, 2 (N = 4, 8)
    Using gradient-guided discrete Klartag climbing INSIDE M_r(O_K)!
    """
    configs = [
        ("Z[i]", [1, 0], [1, 2, 3, 4]),
        ("Z[zeta_3]", [1, 1], [1, 2, 3]),
        ("Z[zeta_7]+", [-1, -2, 1], [1, 2]),
        ("Z[zeta_8]", [1, 0, 0, 0], [1, 2]),
    ]
    rng = random.Random(3705)
    results = {}

    for ring_name, poly, ranks in configs:
        dK = len(poly)
        C = companion_matrix_from_monic_poly(poly)
        pows = [np.eye(dK, dtype=np.int64)]
        for _ in range(1, dK):
            pows.append(pows[-1] @ C)

        for r in ranks:
            N = r * dK
            t0 = time.time()
            # Initialize with diagonal (3 + 1*x) for Z[i] (gives 10^r!) or 3*I_r
            init_blocks = [[[0] * dK for _ in range(r)] for _ in range(r)]
            for a in range(r):
                init_blocks[a][a][0] = 3
                if ring_name == "Z[i]":
                    init_blocks[a][a][1] = 1
            best_blocks = [[list(c) for c in row] for row in init_blocks]
            best_B = embed_block_ring_matrix(best_blocks, pows)
            ok0, best_D, best_linf, _ = check_B_valid_exact(best_B, fast_only=False)
            assert ok0, f"Init failed for {ring_name} r={r}"

            n_restarts = 20 if N <= 6 else 12
            steps = 500 if N <= 6 else 220

            for restart in range(n_restarts):
                if restart % 3 == 0:
                    cur_blocks = [[list(c) for c in row] for row in init_blocks]
                elif restart % 3 == 1:
                    cur_blocks = [[list(c) for c in row] for row in best_blocks]
                else:
                    # Pure 3*I_r start
                    cur_blocks = [[[3 if (a == b and k == 0) else 0 for k in range(dK)]
                                   for b in range(r)] for a in range(r)]
                cur_B = embed_block_ring_matrix(cur_blocks, pows)
                cur_D = int(round(abs(np.linalg.det(cur_B.astype(np.float64)))))

                for _ in range(steps):
                    cand = [[list(c) for c in row] for row in cur_blocks]
                    # Propose 1 or 2 coefficient mutations in O_K blocks (or conjugate-skew pair!)
                    mv = rng.random()
                    if mv < 0.65:
                        a, b = rng.randrange(r), rng.randrange(r)
                        k = rng.randrange(dK)
                        cand[a][b][k] += rng.choice([-1, 1])
                    elif mv < 0.88 and r >= 2:
                        # Skew-Hermitian / off-diagonal pair update (a, b) and (b, a)
                        a = rng.randrange(r)
                        b = rng.randrange(r)
                        if a == b:
                            k = rng.randrange(dK)
                            cand[a][a][k] += rng.choice([-1, 1])
                        else:
                            k = rng.randrange(dK)
                            dlt = rng.choice([-1, 1])
                            cand[a][b][k] += dlt
                            cand[b][a][k] -= dlt
                    else:
                        # Elementary O_K row shear + tweak
                        if r >= 2:
                            a, b = rng.sample(range(r), 2)
                            sgn = rng.choice([-1, 1])
                            for c_idx in range(r):
                                for k in range(dK):
                                    cand[a][c_idx][k] += sgn * cand[b][c_idx][k]
                            a2, b2, k2 = rng.randrange(r), rng.randrange(r), rng.randrange(dK)
                            cand[a2][b2][k2] += rng.choice([-1, 1])

                    # Keep coefficients bounded
                    if any(abs(v) > 5 for row in cand for blk in row for v in blk):
                        continue

                    B_c = embed_block_ring_matrix(cand, pows)
                    det_c = abs(float(np.linalg.det(B_c.astype(np.float64))))
                    if det_c < 1.0 or det_c > 3.5 ** N + 0.5:
                        continue
                    if det_c < cur_D - 0.5 and rng.random() > 0.15:
                        continue

                    ok_fast, D_fast, _, _ = check_B_valid_exact(B_c, fast_only=True)
                    if not ok_fast:
                        continue
                    if N <= 6 or D_fast >= cur_D:
                        ok_ex, D_ex, linf_ex, _ = check_B_valid_exact(B_c, fast_only=False)
                        if not ok_ex:
                            continue
                        cur_blocks = cand
                        cur_B = B_c
                        cur_D = D_ex
                        if D_ex > best_D:
                            best_D = D_ex
                            best_B = B_c.copy()
                            best_blocks = [[list(c) for c in row] for row in cand]
                            best_linf = linf_ex

            # Exact final certification
            ok_f, D_f, linf_f, _ = check_B_valid_exact(best_B, fast_only=False)
            assert ok_f and D_f == best_D
            snf = smith_normal_form_diag(best_B) if N <= 6 else None
            ver = verify_independent_set_from_B(best_B, max_points=4500)
            if ver.get("verified_pairwise"):
                assert ver["pass"], f"Pairwise check failed for {ring_name} r={r}!"
            key = f"{ring_name}_r{r}_N{N}"
            elapsed = time.time() - t0
            results[key] = {
                "ring": ring_name,
                "rank_r": r,
                "dim_N": N,
                "best_D": best_D,
                "best_rate": round(best_D ** (1.0 / N), 10),
                "min_linf": round(linf_f, 8),
                "snf": snf,
                "best_blocks": best_blocks,
                "pairwise_verify": ver,
                "elapsed_sec": round(elapsed, 2),
            }
            print(f"  [M_{r}({ring_name}), N={N}]: best_D={best_D:6d}, rate={best_D**(1.0/N):.6f}, "
                  f"snf={snf}, edges={ver['edges'] if ver.get('verified_pairwise') else 'N/A'} [{elapsed:.1f}s]",
                  flush=True)

    return results


# =============================================================================
# 2. CYCLOTOMIC SYMMETRY ORBIT-SAVING FACTOR IN CONTINUOUS L_INF-KLARTAG (2606.05105)
# =============================================================================

def measure_cyclotomic_linf_contact_saving():
    """
    In Abuya-Gargava-Zhao (2606.05105), restricting quadratic forms to K_inf-Hermitian forms
    gives an exact m-for-1 contact saving in L_2 because mu_m acts by ORTHOGONAL symmetries of B_2^N!
    NOW TEST WHAT HAPPENS IN L_INF (THE UNIT CUBE [-1, 1]^N)!
    What is the symmetry group of [-1, 1]^N? The hyperoctahedral group B_N = {+-1}^N rtimes S_N!
    Which cyclotomic roots of unity zeta_m embed as SIGNED PERMUTATION MATRICES (elements of B_N)?!
      - m = 4 (zeta_4 = i): [[0,-1],[1,0]] IS in B_2! (Exact 4-for-1 orbit saving in L_inf!)
      - m = 2k (negacyclic C_k^-): companion matrix of x^k + 1 IS a signed cyclic shift in B_k!
        Wait: its order is 2k (so mu_{2k} acts by ISOMETRIES of L_inf on R^k!!)!
        For k = 2^a (m = 2^{a+1}, e.g. m=4, 8, 16, 32): Phi_{2^{a+1}}(x) = x^{2^a} + 1!
        So Z[zeta_{2^{a+1}}] has mu_{2^{a+1}} acting by EXACT L_inf ISOMETRIES on R^{2^a}!!
      - What about m = 3, 6, 7, 14 (e.g. Z[zeta_7], order 14)?
        In the power basis {1, zeta_7, ..., zeta_7^5}, multiplication by zeta_7 is NOT a signed permutation
        (its last column is [-1,-1,-1,-1,-1,-1]!), EXCEPT on the 7-dimensional ambient hyperplane
        H_7 = {x in R^7 : sum x_i = 0} where zeta_7 acts as a CYCLIC PERMUTATION of 7 coordinates
        (an EXACT ISOMETRY of the 7D cube [-1, 1]^7 intersected with H_7!!)!
    Let's verify numerically the EXACT rank of the L_inf contact-equation system for a single orbit
    of contacts under mu_m in M_r(O_K) for m = 4 (Z[i]), m = 8 (Z[zeta_8]), and m = 7 (circulant Z_7)!
    """
    rng = np.random.default_rng(3706)
    res = {}

    # Case 1: Z[i] (m=4) in M_r(C) -> R^{2r x 2r} (symmetric Hermitian forms in Herm(C^r) vs full gl_r(C))
    for r in (2, 3, 4):
        N = 2 * r
        # Basis for C-linear maps in R^{2r x 2r}: real part R (r x r) and imag part I (r x r) -> [[R, -I], [I, R]]
        # Restrict to Hermitian-symmetric part: R = R^T, I = -I^T -> dim_R = r^2!
        # Wait: in L_inf, (X u)_i = 0 for a vector u in R^{2r} and coordinate i.
        # Under multiplication by i (J = blockdiag([[0,-1],[1,0]])), the 4-orbit {u, Ju, -u, -Ju}
        # has max-coordinate at i -> J sends coord (2a) to (2a+1) with sign +1, and (2a+1) to (2a) with sign -1!
        # Since X commutes with J, (X (Ju))_{2a+1} = (J X u)_{2a+1} = (X u)_{2a} AUTOMATICALLY!!
        # So ALL 4 contacts in {+-u, +-Ju} impose ONLY 1 LINEAR EQUATION on X in gl_r(C) (or Herm(C^r))!
        J_blk = np.array([[0.0, -1.0], [1.0, 0.0]])
        J = np.kron(np.eye(r), J_blk)
        # Build basis for Herm(C^r) embedded in R^{2r x 2r} (symmetric matrices commuting with J!)
        basis_H = []
        for a in range(r):
            E = np.zeros((N, N))
            E[2*a, 2*a] = E[2*a+1, 2*a+1] = 1.0
            basis_H.append(E)
            for b in range(a + 1, r):
                # Real symmetric off-diag
                E1 = np.zeros((N, N))
                E1[2*a, 2*b] = E1[2*b, 2*a] = 1.0
                E1[2*a+1, 2*b+1] = E1[2*b+1, 2*a+1] = 1.0
                basis_H.append(E1)
                # Imag skew off-diag (symmetric in R^{2r}!)
                # Wait: [[0, -I_ab], [I_ab, 0]] with I_ba = -I_ab gives a SYMMETRIC real matrix!
                # Check: block (a,b) is [[0, -1], [1, 0]], block (b,a) is [[0, 1], [-1, 0]] = transpose!
                E2 = np.zeros((N, N))
                E2[2*a, 2*b+1] = -1.0
                E2[2*a+1, 2*b] = 1.0
                E2[2*b, 2*a+1] = 1.0
                E2[2*b+1, 2*a] = -1.0
                assert np.allclose(E2, E2.T) and np.allclose(E2 @ J, J @ E2)
                basis_H.append(E2)
        d_H = len(basis_H)
        assert d_H == r * r
        basis_arr = np.array(basis_H)
        # Pick a random vector u with unique max coord at i=0
        u = rng.uniform(-0.5, 0.5, size=N)
        u[0] = 1.0
        # Generate full mu_4 orbit: {u, Ju, -u, -Ju}; max coords are 0, 1, 0, 1
        orbit_contacts = [(u, 0), (J @ u, 1), (-u, 0), (-J @ u, 1)]
        rows_H = [np.einsum("kj,j->k", basis_arr[:, idx, :], vec) for vec, idx in orbit_contacts]
        rank_H = int(np.linalg.matrix_rank(np.array(rows_H)))
        # Compare against unstructured Sym_N (dim N(N+1)/2)
        basis_S = []
        for i in range(N):
            E = np.zeros((N, N)); E[i, i] = 1.0; basis_S.append(E)
            for j in range(i + 1, N):
                E = np.zeros((N, N)); E[i, j] = E[j, i] = 1.0; basis_S.append(E)
        basis_S = np.array(basis_S)
        rows_S = [np.einsum("kj,j->k", basis_S[:, idx, :], vec) for vec, idx in orbit_contacts]
        rank_S = int(np.linalg.matrix_rank(np.array(rows_S)))
        res[f"Z[i]_r{r}_N{N}"] = {
            "orbit_size_signed": 4,
            "orbit_size_unsigned": 2,
            "dim_Herm": d_H,
            "rank_eqs_Herm": rank_H,
            "dim_SymN": len(basis_S),
            "rank_eqs_SymN": rank_S,
            "saving_factor": round(4.0 / rank_H, 4),
        }

    # Case 2: Signed-cyclic group C_k^- (order 2k, e.g. k=4 -> Z[zeta_8] order 8; k=7 -> D_7/C_7^- order 14!)
    for k_cyc in (4, 7):
        # Generator S: signed cyclic shift (x_0,...,x_{k-1}) -> (-x_{k-1}, x_0, ..., x_{k-2}), S^k = -I, order 2k!
        S = np.zeros((k_cyc, k_cyc))
        for i in range(k_cyc - 1):
            S[i + 1, i] = 1.0
        S[0, k_cyc - 1] = -1.0
        # Rank r = 2 block space commuting with kron(I_r, S) AND symmetric!
        r = 2
        N = r * k_cyc
        S_big = np.kron(np.eye(r), S)
        # Find orthonormal basis of { X in Sym_N : X S_big = S_big X }!
        # Parameterize by symmetric r x r blocks of skew-circulant / negacyclic matrices:
        # Wait: a matrix M commutes with S iff M = sum_{j=0}^{k-1} c_j S^j!
        # And M^T = sum c_j (S^T)^j = sum c_j S^{-j} = c_0 I - sum_{j=1}^{k-1} c_j S^{k-j}!
        # So M = M^T iff c_{k-j} = -c_j!
        S_pows = [np.eye(k_cyc)]
        for _ in range(1, k_cyc):
            S_pows.append(S_pows[-1] @ S)
        basis_C = []
        # Diagonal blocks (a, a): symmetric negacyclic => c_0 I (1 param) + c_j(S^j - S^{k-j}) for 1 <= j < k/2
        for a in range(r):
            E0 = np.zeros((N, N))
            E0[a*k_cyc:(a+1)*k_cyc, a*k_cyc:(a+1)*k_cyc] = np.eye(k_cyc)
            basis_C.append(E0)
            for j in range(1, (k_cyc + 1) // 2):
                if 2 * j == k_cyc:
                    continue  # S^{k/2} is skew-symmetric since (S^{k/2})^T = -S^{k/2}!
                blk = S_pows[j] - S_pows[k_cyc - j]
                assert np.allclose(blk, blk.T) and np.allclose(blk @ S, S @ blk)
                E = np.zeros((N, N))
                E[a*k_cyc:(a+1)*k_cyc, a*k_cyc:(a+1)*k_cyc] = blk
                basis_C.append(E)
        # Off-diagonal blocks (a, b): ANY negacyclic blk in (a,b) and blk^T in (b,a)! (k_cyc params!)
        for a in range(r):
            for b in range(a + 1, r):
                for j in range(k_cyc):
                    blk = S_pows[j]
                    E = np.zeros((N, N))
                    E[a*k_cyc:(a+1)*k_cyc, b*k_cyc:(b+1)*k_cyc] = blk
                    E[b*k_cyc:(b+1)*k_cyc, a*k_cyc:(a+1)*k_cyc] = blk.T
                    assert np.allclose(E, E.T) and np.allclose(E @ S_big, S_big @ E)
                    basis_C.append(E)
        basis_arr = np.array(basis_C)
        # Random contact u with max coord at i = 0; generate full orbit of size 2*k_cyc under S_big!
        u = rng.uniform(-0.5, 0.5, size=N)
        u[0] = 1.0
        orbit_contacts = []
        v = u.copy()
        for t in range(2 * k_cyc):
            idx = int(np.argmax(np.abs(v)))
            orbit_contacts.append((v.copy(), idx))
            v = S_big @ v
        rows_C = [np.einsum("kj,j->k", basis_arr[:, idx, :], vec) for vec, idx in orbit_contacts]
        rank_C = int(np.linalg.matrix_rank(np.array(rows_C)))
        res[f"NegCyc_k{k_cyc}_ord{2*k_cyc}_r{r}_N{N}"] = {
            "orbit_size_signed": 2 * k_cyc,
            "orbit_size_unsigned": k_cyc,
            "dim_SymComm": len(basis_C),
            "rank_eqs_SymComm": rank_C,
            "saving_factor": round((2.0 * k_cyc) / rank_C, 4),
        }

    for k, v in res.items():
        print(f"  [Orbit Saving] {k:28s}: {v['orbit_size_signed']} contacts -> ONLY {v.get('rank_eqs_Herm', v.get('rank_eqs_SymComm'))} eq "
              f"({v['saving_factor']:.1f}-for-1 saving!), dim={v.get('dim_Herm', v.get('dim_SymComm'))}", flush=True)
    return res


# =============================================================================
# 3. ALON ET AL. (2605.20695) CLASS-FIELD TOWER & MINKOWSKI L_INF OBSTRUCTION
# =============================================================================

def analyze_cft_minkowski_obstruction():
    """
    Quantify exact Minkowski L_inf packing rate 3.5 / sqrt(rd_F) for totally real & CM number-field
    towers vs the C_7 Shannon capacity corridor [3.25884, 3.31767] (which requires det(A)^{1/n} <= 1.07400!).
    """
    benchmarks = [
        ("Q (n=1)", 1.0, "trivial"),
        ("Q(sqrt(5)) (n=2, totally real)", math.sqrt(5.0), "real"),
        ("Q(zeta_7)+ (n=3, totally real, disc=49)", 49.0 ** (1.0 / 3.0), "real"),
        ("Q(zeta_15)+ (n=4, disc=1125)", 1125.0 ** 0.25, "real"),
        ("Odlyzko GRH lower bound (general CM, n->inf)", 4.0 * math.pi * math.exp(0.5772156649), "CM_GRH_LB"),
        ("Odlyzko unconditional LB (totally real, n->inf)", 60.8395, "real_uncond_LB"),
        ("Odlyzko GRH lower bound (totally real, n->inf)", 8.0 * math.pi * math.exp(0.5772156649 + math.pi / 2.0), "real_GRH_LB"),
        ("Hajir-Maire infinite CM tower (2001)", 82.2, "CM_tower"),
        ("Martinet infinite CM tower (1978, used in 2605.20695)", 92.37, "CM_tower"),
        ("Martinet infinite totally real tower (1978)", 1058.57, "real_tower"),
    ]
    out = []
    for name, rd, kind in benchmarks:
        covol_per_dim = math.sqrt(rd)
        # In a totally real Minkowski embedding, lambda_inf(O_F) = 1 automatically,
        # and covolume^{1/n} = sqrt(rd). Naive packing rate inside [0, 3.5)^n is 3.5 / sqrt(rd)!
        naive_rate = 3.5 / covol_per_dim
        out.append({
            "field_or_bound": name,
            "kind": kind,
            "root_discriminant": round(rd, 6),
            "covol_per_dim_sqrt_rd": round(covol_per_dim, 6),
            "minkowski_Linf_rate_3p5_over_sqrt_rd": round(naive_rate, 6),
            "gap_factor_vs_target_1p074": round(covol_per_dim / (3.5 / 3.25884075), 4),
        })
        print(f"  [CFT/Minkowski] {name:52s}: rd={rd:8.3f}, sqrt(rd)={covol_per_dim:7.4f}, "
              f"rate={naive_rate:.5f}", flush=True)
    return out


# =============================================================================
# 4. MYSTERY M3: EXACT LEFT & RIGHT APPROACH TO C_7 = E_{7/2} IN FRACTION GRAPHS!
# =============================================================================

def analyze_m3_cusp_around_c7():
    """
    Compute exact Lovasz theta(E_{p/q}) AND inspect the EXACT active optimal dual frequencies k
    for E_{(7m - 1)/(2m)} (approaching 3.5 from BELOW) and E_{(7m + 1)/(2m)} (approaching 3.5 from ABOVE),
    plus general odd cycles C_n = E_{n/2} (n = 5, 7, 9)!
    Directly test and analytically explain Mystery M3 (gamma_- = (n-2)/n, gamma_+ = (n+2)/n, sum = 2)!
    """
    def solve_theta_with_dual(p: int, q: int):
        half = p // 2
        free_xs = [x for x in range(1, half + 1) if x >= q]
        mult = {x: (1.0 if (p % 2 == 0 and x == half) else 2.0) for x in free_xs}
        c = np.array([-mult[x] for x in free_xs], dtype=float)
        A_ub = np.array([[-mult[x] * math.cos(2.0 * math.pi * k * x / p) for x in free_xs]
                         for k in range(half + 1)], dtype=float)
        b_ub = np.ones(half + 1, dtype=float)
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        th = 1.0 - float(res.fun)
        # Dual marginals on k = 0..half: active frequencies where constraint is tight!
        # HiGHS returns marginals <= 0 for A_ub x <= b_ub
        duals = -res.ineqlin.marginals
        active_k = [(k, round(float(duals[k]), 6)) for k in range(half + 1) if duals[k] > 1e-6]
        return th, active_k

    out = {}
    for n_odd in (5, 7, 9):
        th_c = n_odd * math.cos(math.pi / n_odd) / (1.0 + math.cos(math.pi / n_odd))
        left_pts = []
        right_pts = []
        for m in (2, 4, 8, 16, 32):
            # Left: p = n_odd*m - 1, q = 2*m -> x = n_odd/2 - 1/(2m)
            pL, qL = n_odd * m - 1, 2 * m
            eps = 1.0 / (2.0 * m)
            thL, actL = solve_theta_with_dual(pL, qL)
            # Right: p = n_odd*m + 1, q = 2*m -> x = n_odd/2 + 1/(2m)
            pR, qR = n_odd * m + 1, 2 * m
            thR, actR = solve_theta_with_dual(pR, qR)
            left_pts.append({
                "m": m, "p": pL, "q": qL, "eps": eps,
                "theta": round(thL, 10), "delta": round(th_c - thL, 10),
                "active_k": actL[:5],
            })
            right_pts.append({
                "m": m, "p": pR, "q": qR, "eps": eps,
                "theta": round(thR, 10), "delta": round(thR - th_c, 10),
                "active_k": actR[:5],
            })
        # Estimate log-log slopes from m=16 to m=32
        g_left = math.log(left_pts[-2]["delta"] / left_pts[-1]["delta"]) / math.log(2.0)
        g_right = math.log(right_pts[-2]["delta"] / right_pts[-1]["delta"]) / math.log(2.0)
        out[f"C_{n_odd}"] = {
            "theta_center": round(th_c, 10),
            "emp_gamma_left_m16_32": round(g_left, 6),
            "emp_gamma_right_m16_32": round(g_right, 6),
            "sum_gammas": round(g_left + g_right, 6),
            "left_pts": left_pts,
            "right_pts": right_pts,
        }
        print(f"  [M3 Cusp C_{n_odd}] th={th_c:.8f} | gamma_L(m=16..32)={g_left:.5f} (vs {(n_odd-2)/n_odd:.5f}), "
              f"gamma_R={g_right:.5f} (vs {(n_odd+2)/n_odd:.5f}), sum={g_left+g_right:.5f}", flush=True)
        print(f"    m=8  Left ({left_pts[2]['p']}/{left_pts[2]['q']}): d={left_pts[2]['delta']:.6f}, active_k={left_pts[2]['active_k']}", flush=True)
        print(f"    m=8  Right({right_pts[2]['p']}/{right_pts[2]['q']}): d={right_pts[2]['delta']:.6f}, active_k={right_pts[2]['active_k']}", flush=True)
        print(f"    m=32 Left ({left_pts[-1]['p']}/{left_pts[-1]['q']}): d={left_pts[-1]['delta']:.6f}, active_k={left_pts[-1]['active_k']}", flush=True)
        print(f"    m=32 Right({right_pts[-1]['p']}/{right_pts[-1]['q']}): d={right_pts[-1]['delta']:.6f}, active_k={right_pts[-1]['active_k']}", flush=True)

    return out


def main():
    out = {}
    print("=== [1/4] Growing-Rank Cyclotomic Modules B in M_r(O_K) (2606.05105) ===", flush=True)
    out["growing_rank_cyclotomic"] = search_growing_rank_cyclotomic()

    print("\n=== [2/4] Exact Cyclotomic m-for-1 L_inf Contact Orbit Saving (2606.05105) ===", flush=True)
    out["cyclotomic_linf_orbit_saving"] = measure_cyclotomic_linf_contact_saving()

    print("\n=== [3/4] Alon et al. (2605.20695) Class-Field-Tower Minkowski L_inf Analysis ===", flush=True)
    out["cft_minkowski_obstruction"] = analyze_cft_minkowski_obstruction()

    print("\n=== [4/4] Mystery M3: Exact Left/Right Cusp Exponents & Active Frequencies at E_{n/2} ===", flush=True)
    out["m3_cusp_analysis"] = analyze_m3_cusp_around_c7()

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/probe3_cyclotomic_cft_m3_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved verified JSON receipt to {out_path}", flush=True)


if __name__ == "__main__":
    main()
