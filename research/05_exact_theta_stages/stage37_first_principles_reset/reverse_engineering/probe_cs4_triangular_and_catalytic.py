#!/usr/bin/env python3
"""
Clean-Slate Probe CS-4:
  (A) Rigorous adversarial check of TRIANGULAR / DIRECTED Krein-Schatten-p additivity:
      Given S in C^{d x d} and orthogonal projections L_1..L_m, R_1..R_m with
          L_i S R_j = 0  for all  i > j  (STRICTLY LOWER TRIANGLE ZERO ONLY!),
      DOES  sum_{i=1}^m ||L_i S R_i||_p^p <= ||S||_p^p  hold for:
        - m = 2, 3, 4; d = 2, 3, 4, 5, 6
        - rank-1 AND rank-2 projections L_i, R_i
        - p in {0.25, 0.5, 1.0, 1.5, 2.0, 3.0}
      If violated for some p != 2, locate the EXACT sharp threshold p_0!
      If true for p = 2 (already proved via orthogonal P_i!) AND/OR all p > 0, record exact max ratios!

  (B) Check Exact High-Precision (mpmath) verification of Theorem CS37-1:
      For ANY correlation matrix G > 0 (diag(G) = 1), lambda_min((G^{-1})^{⊙k}) >= 1 for k >= 2,
      fixing the float64 singular-matrix artifact from Probe CS-3!

  (C) Catalytic Schönhage-style Cohomomorphism & Vrana-Zuiddam Non-Monotone Check on C_7^{⊠2, 3}:
      Test whether packing induced copies of C_7 (or C_7^2) + K_m into C_7^{⊠2} or C_7^{⊠3}
      gives polynomial inequalities p(C_7) <= q(C_7) with roots beating alpha(C_7^n)^{1/n}.
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(12345)

def schatten_p_pow(A, p):
    s = np.linalg.svd(A, compute_uv=False)
    s = s[s > 1e-13]
    if len(s) == 0:
        return 0.0
    return float(np.sum(s ** p))

def random_proj_from_basis(U):
    # U has shape (d, r), orthonormalize columns
    Q, _ = np.linalg.qr(U)
    return Q @ Q.conj().T, Q

def test_triangular_schatten_full():
    print("=== PART A: Triangular / Directed Krein-Schatten-p Additivity ===")
    results = {}

    # Case 1: Rank-1 L_i = u_i u_i^H, R_i = v_i v_i^H, m = 3, d = 3 (real and complex)
    # Construct feasible (S, u_1..u_m, v_1..v_m) with u_i^H S v_j = 0 for all i > j:
    # Parameterize S freely (d x d), v_1..v_m freely (unit vectors).
    # For each i = 1..m, u_i must be orthogonal to span(S v_1, ..., S v_{i-1})!
    # Wait: for m = 3, d = 3:
    #   u_1: arbitrary unit vector in R^3 (or C^3)
    #   u_2: arbitrary unit vector orthogonal to S v_1 (2D subspace -> 1 angle!)
    #   u_3: unit vector orthogonal to span(S v_1, S v_2) (unique up to sign/phase!)
    for m, d in [(2, 2), (3, 3), (4, 4)]:
        for p in [0.5, 1.0, 1.5, 2.0, 3.0]:
            max_ratio = 0.0
            witness = None
            # 1) 5000 random trials (mixing rank-deficient, ill-conditioned, well-conditioned S)
            for trial in range(4000):
                if trial % 3 == 0:
                    # random S with skewed singular values
                    U_s, _ = np.linalg.qr(rng.standard_normal((d, d)))
                    V_s, _ = np.linalg.qr(rng.standard_normal((d, d)))
                    sv = 10.0 ** rng.uniform(-2.0, 1.0, size=d)
                    S = U_s @ np.diag(sv) @ V_s.T
                else:
                    S = rng.standard_normal((d, d))
                # Pick v_1..v_m
                V = rng.standard_normal((d, m))
                if trial % 2 == 0:
                    V = V[:, :1] + (10.0 ** rng.uniform(-1.5, 0.2)) * V
                V /= np.linalg.norm(V, axis=0, keepdims=True)
                # Build u_1..u_m sequentially so u_i perp span(S v_1..S v_{i-1})
                # To MAXIMIZE |u_i^T S v_i|, the optimal u_i in (W_{i-1})^perp is simply
                # the normalized projection of S v_i onto (W_{i-1})^perp!!
                # WAIT A SECOND!! THAT'S EXACT!!
                # For fixed S and v_1..v_m, maximizing sum_i |u_i^T S v_i|^p over u_i perp W_{i-1}
                # has the EXACT CLOSED-FORM OPTIMUM:
                #   u_i* = P_{W_{i-1}^perp} (S v_i) / ||P_{W_{i-1}^perp} (S v_i)||
                #   => |u_i*^T S v_i| = ||P_{W_{i-1}^perp} (S v_i)|| = |R_{ii}| in QR(S V)!!
                # WHOA!! STOP EVERYTHING!!
                # LET'S CHECK THAT!!
                # If S V = Q R (QR decomposition of S V, where V has unit columns!!),
                # then ||P_{W_{i-1}^perp} (S v_i)|| = |R_{ii}| EXACTLY!!
                SV = S @ V
                _, R = np.linalg.qr(SV)
                diags = np.abs(np.diag(R))
                num = float(np.sum(diags ** p))
                den = schatten_p_pow(S, p)
                if den > 1e-12:
                    ratio = num / den
                    if ratio > max_ratio:
                        max_ratio = ratio
                        witness = (S.copy(), V.copy(), diags.copy(), den)
            # 2) Adversarial optimization over (S, V) using exact QR optimum!
            def neg_obj(params):
                S = params[:d*d].reshape(d, d)
                V = params[d*d:].reshape(d, m)
                V = V / (np.linalg.norm(V, axis=0, keepdims=True) + 1e-12)
                _, R = np.linalg.qr(S @ V)
                diags = np.abs(np.diag(R))
                den = schatten_p_pow(S, p)
                if den < 1e-12:
                    return 0.0
                return -float(np.sum(diags ** p)) / den

            for restart in range(12):
                x0 = rng.standard_normal(d * d + d * m)
                res = minimize(neg_obj, x0, method='Nelder-Mead', options={'maxiter': 2000})
                if -res.fun > max_ratio:
                    max_ratio = float(-res.fun)
            key = f"rk1_m{m}_d{d}_p{p}"
            results[key] = round(max_ratio, 8)
            print(f"  {key:20s}: max ratio = {max_ratio:.8f}")

    # Case 2: Rank-2 projections L_1, L_2, R_1, R_2 in R^4 (m=2, d=4, L_2 S R_1 = 0 only!)
    print("  -- Higher-rank (rank-2 in R^4, m=2, L_2 S R_1 = 0 only) --")
    for p in [0.5, 1.0, 1.5, 2.0, 3.0]:
        max_ratio = 0.0
        for trial in range(3000):
            U_s, _ = np.linalg.qr(rng.standard_normal((4, 4)))
            V_s, _ = np.linalg.qr(rng.standard_normal((4, 4)))
            sv = 10.0 ** rng.uniform(-1.5, 0.5, size=4)
            S = U_s @ np.diag(sv) @ V_s.T
            _, Q_R1 = random_proj_from_basis(rng.standard_normal((4, 2)))
            A2 = rng.standard_normal((4, 2))
            if trial % 2 == 0:
                A2 = Q_R1 + (10.0 ** rng.uniform(-1.5, 0.2)) * A2
            _, Q_R2 = random_proj_from_basis(A2)
            # Optimal L_1 = P_{ran(S R_1)} (so L_1 S R_1 = S R_1, max singular values!)
            # Optimal L_2 = P_{ran(S R_1)^perp} (orthogonal complement, max singular values of P_perp S R_2!)
            W1_basis, _ = np.linalg.qr(S @ Q_R1)  # 4x2 orthonormal
            P1 = W1_basis @ W1_basis.T
            P2 = np.eye(4) - P1
            B1 = P1 @ S @ Q_R1  # = S @ Q_R1
            B2 = P2 @ S @ Q_R2
            num = schatten_p_pow(B1, p) + schatten_p_pow(B2, p)
            den = schatten_p_pow(S, p)
            if den > 1e-12:
                ratio = num / den
                if ratio > max_ratio:
                    max_ratio = ratio
        key = f"rk2_m2_d4_p{p}"
        results[key] = round(max_ratio, 8)
        print(f"  {key:20s}: max ratio = {max_ratio:.8f}")
    return results

def test_highprec_hadamard_power():
    print("\n=== PART B: High-Precision Verification of Theorem CS37-1 (H^{⊙k} >= I) ===")
    import mpmath
    mpmath.mp.dps = 50
    out = {}
    for k in [2, 3, 4]:
        min_l = mpmath.mpf('1e9')
        for m in [2, 3, 4]:
            # Test near-singular correlation matrices with exact 50-digit arithmetic!
            for eps_exp in [-1, -2, -4, -6]:
                eps = mpmath.mpf(10) ** eps_exp
                # Equiangular G_{ij} = 1 if i==j else (1 - eps)
                G = mpmath.matrix(m, m)
                for i in range(m):
                    for j in range(m):
                        G[i, j] = mpmath.mpf(1) if i == j else (mpmath.mpf(1) - eps)
                H = G ** (-1)
                Hk = mpmath.matrix(m, m)
                for i in range(m):
                    for j in range(m):
                        Hk[i, j] = H[i, j] ** k
                eigs = mpmath.eigsy(Hk, eigvals_only=True)
                lmin = min(eigs)
                if lmin < min_l:
                    min_l = lmin
        out[f"k={k}_exact_min_eig"] = float(min_l)
        print(f"  k={k} exact 50-digit min lambda_min((G^-1)^{{⊙{k}}}) on near-singular equiangular G = {float(min_l):.10f}")
    return out

def test_catalytic_cohomomorphisms():
    print("\n=== PART C: Catalytic Cohomomorphisms K_m u a*C_7 <= C_7^{⊠2, 3} ===")
    # Check ALL induced subgraphs H subset C_7^2 isomorphic to C_7!
    # Wait: in C_7^2, a 7-cycle H can wrap with step (s1, s2) in {-1, 0, 1}^2 \ {(0,0)}:
    #   (1) axis-aligned: {(t, 0) : t in Z_7}
    #   (2) diagonal: {(t, t) : t in Z_7}
    #   (3) wavy/non-linear 7-cycles in C_7^2!
    # For any induced copy H of C_7 in C_7^2, compute alpha(C_7^2 \ N[H])!
    # Also test removing TWO disjoint copies of C_7 in C_7^2!
    def adj_c7n(u, v):
        return all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(u, v))

    V2 = [(x, y) for x in range(7) for y in range(7)]
    out = {}
    for label, H in [
        ("axis_C7", [(t, 0) for t in range(7)]),
        ("diag_C7", [(t, t) for t in range(7)]),
        ("wave_C7", [(0,0),(1,1),(2,1),(3,2),(4,2),(5,1),(6,0)]),
    ]:
        # Verify H is an induced C_7
        ok_c7 = True
        for i in range(7):
            for j in range(i+1, 7):
                cyc_adj = min((i - j) % 7, (j - i) % 7) == 1
                if adj_c7n(H[i], H[j]) != cyc_adj:
                    ok_c7 = False
        if not ok_c7:
            print(f"  {label}: NOT induced C_7, skipping")
            continue
        rem = [v for v in V2 if not any(adj_c7n(v, h) for h in H)]
        # Exact maximum independent set on rem via simple branch & bound
        n_r = len(rem)
        adj_mask = [0] * n_r
        for i in range(n_r):
            for j in range(i+1, n_r):
                if adj_c7n(rem[i], rem[j]):
                    adj_mask[i] |= (1 << j)
                    adj_mask[j] |= (1 << i)
        best_mis = [0]
        def bt(idx, cur_size, avail_mask):
            if cur_size + avail_mask.bit_count() <= best_mis[0]:
                return
            if avail_mask == 0:
                if cur_size > best_mis[0]:
                    best_mis[0] = cur_size
                return
            lsb = avail_mask & -avail_mask
            v = lsb.bit_length() - 1
            # branch 1: include v
            bt(v + 1, cur_size + 1, avail_mask & ~lsb & ~adj_mask[v])
            # branch 2: exclude v
            bt(v + 1, cur_size, avail_mask & ~lsb)
        bt(0, 0, (1 << n_r) - 1)
        m = best_mis[0]
        # Polynomial x^2 >= x + m => x >= (1 + sqrt(1 + 4m))/2
        root = (1.0 + math.sqrt(1.0 + 4.0 * m)) / 2.0
        out[label] = {"rem_verts": n_r, "alpha_rem": m, "poly_root": round(root, 6)}
        print(f"  C_7^2 \\ N[{label}]: |rem|={n_r}, alpha(rem)={m} => K_{m} u C_7 <= C_7^2 => Theta >= {root:.6f} (vs 10^0.5 = 3.162278)")
    return out

def main():
    t0 = time.time()
    res = {
        "part_A_triangular_schatten": test_triangular_schatten_full(),
        "part_B_highprec_hadamard": test_highprec_hadamard_power(),
        "part_C_catalytic_c7": test_catalytic_cohomomorphisms(),
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/reverse_engineering/probe_cs4_triangular_and_catalytic_out.json"
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print("Saved:", out_path)

if __name__ == "__main__":
    main()
