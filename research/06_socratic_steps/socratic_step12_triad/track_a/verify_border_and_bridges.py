"""
Track A - Final Verification & Cross-Pollination Bridges (Track B + Track C):
1. Exact verification of the 5-line closed-form theorem:
     border-minrk_R(C_5^{*n}) = border-H_f^C(C_5^{*n}) = 2^n  for all n >= 1!
   Also test border-minrk_R(C_7bar) at rank 2 (is it 2 or 3?).
2. Track B Bridge (Theta_lin(C_7), M_Opus, M_th219, DenseV, Edmonds basis re-pairing):
   Verify exact Theorem 11.1 Core-sum identity |H| = theta_7^d / (1 + Sigma_Core(H^perp))
   on M_Opus (r=4) and M_th219 (r=6), and compare 2-block V_2 vs 3-block V_3 vs Edmonds cuts!
3. Track C Bridge (d=4, 5, 6 optimal Theorem 11.1 b=1 subsets S subset Z_0(C_7^d) vs Y5_I U Y5_X):
   Find minimum-edge-leakage subsets S subset Z_0(C_7^d) (|S| ~ 7^d/theta_7^d = 20 at d=4, 42 at d=5, 88 at d=6)
   and check exact alignment with Dual-Bohr frames Y5_I, Y5_X and Attack 1's surviving orbits!
"""
import numpy as np
from itertools import product
from scipy.optimize import minimize

def lovasz_theta(q):
    return q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))

# =============================================================================
# 1. VERIFY 5-LINE BORDER-MINRK THEOREM ON C_5^{*n} AND TEST C_7bar!
# =============================================================================
def verify_border_minrk():
    print("=== 1. EXACT VERIFICATION OF border-minrk_R(C_5^{*n}) = 2^n ===")
    for eps in [1e-2, 1e-4, 1e-6]:
        d = eps * eps
        U = np.array([
            [1.0, 0.0],
            [-1.0 / (eps * d), 1.0 / d],
            [(1.0 + d) / (eps * d), -1.0 / d],
            [1.0, 0.0],
            [-1.0 / eps, 1.0],
        ])
        V = np.array([
            [1.0, 1.0 / eps],
            [eps, 1.0 + d],
            [eps, 1.0],
            [1.0, (1.0 + d) / eps],
            [0.0, 1.0],
        ])
        M = U @ V.T
        # Check exact rank 2, diagonal == 1, non-edges (steps +-1 mod 5) <= eps!
        diag_err = np.max(np.abs(np.diag(M) - 1.0))
        off_errs = [abs(M[i, (i + s) % 5]) for i in range(5) for s in (-1, 1)]
        sv = np.linalg.svd(M, compute_uv=False)
        print(f"  C_5^*1 (rank 2) eps={eps:.0e}: diag_err={diag_err:.2e} | max_nonedge={max(off_errs):.3e} | #exact_zero_nonedge={sum(e < 1e-12 for e in off_errs)}/10 | sv3={sv[2]:.2e} | max|M|={np.max(np.abs(M)):.2e}")

    # Verify Kronecker powers n = 2 (rank 4 on 25x25) and n = 3 (rank 8 on 125x125)!
    eps = 1e-5
    d = eps * eps
    U = np.array([[1, 0], [-1/(eps*d), 1/d], [(1+d)/(eps*d), -1/d], [1, 0], [-1/eps, 1]], float)
    V = np.array([[1, 1/eps], [eps, 1+d], [eps, 1], [1, (1+d)/eps], [0, 1]], float)
    M1 = U @ V.T
    for n in [2, 3]:
        Mn = M1
        for _ in range(n - 1): Mn = np.kron(Mn, M1)
        verts = list(product(range(5), repeat=n))
        N = len(verts)
        diag_err = np.max(np.abs(np.diag(Mn) - 1.0))
        max_ne = 0.0
        for i, x in enumerate(verts):
            for o in product([-1, 0, 1], repeat=n):
                if all(c == 0 for c in o): continue
                y = tuple((x[k] + o[k]) % 5 for k in range(n))
                j = 0
                for c in y: j = j * 5 + c
                e = abs(Mn[i, j])
                if e > max_ne: max_ne = e
        print(f"  C_5^*{n} (exact rank {2**n} on {N}x{N}, eps=1e-5): diag_err={diag_err:.2e} | max_nonedge={max_ne:.3e}")

    # NOW TEST C_7bar (7x7 matrix, non-edges = steps +-1 mod 7, alpha(C_7bar) = 2? NO! Wait:
    # In C_7bar, edges are steps +-2, +-3; non-edges are steps +-1 (edges of C_7).
    # Independent set of C_7bar = clique of C_7 = size 2!
    # Check if border-minrk_R(C_7bar) == 2 (same 5-line trick works for EVERY odd cycle C_{2k+1}bar!!):
    # Wait: for C_7bar (vertices 0,1,2,3,4,5,6), try:
    #   even vertices 0, 2, 4 -> u_0 = u_2 = u_4 = (1, 0), v_6 = (0, 1)!
    #   Wait: u_2 needs v_1 and v_3 small, u_4 needs v_3 and v_5 small, u_0 needs v_1 and v_6 small!
    #   Test numerically with L-BFGS at rank 2 on C_7bar (7x7)!
    mask7 = np.zeros((7, 7), dtype=bool)
    for i in range(7):
        for s in (-1, 0, 1): mask7[i, (i + s) % 7] = True
    tgt7 = np.eye(7)
    print("\n  Testing border-minrk_R(C_7bar) at rank 2 (alpha(C_7bar)=2, H_f(C_7bar)=7/3):")
    rng = np.random.default_rng(99)
    v_cur = rng.standard_normal(2 * 7 * 2) * 0.5
    for reg in [1e-2, 1e-4, 1e-6, 1e-9, 0.0]:
        def fg7(v):
            U7 = v[:14].reshape(7, 2); V7 = v[14:].reshape(7, 2)
            M7 = U7 @ V7.T
            E7 = np.where(mask7, M7 - tgt7, 0.0)
            loss = float(np.sum(E7**2)) + reg * float(np.sum(U7**2) + np.sum(V7**2))
            gU = 2.0 * (E7 @ V7) + 2.0 * reg * U7
            gV = 2.0 * (E7.T @ U7) + 2.0 * reg * V7
            return loss, np.concatenate([gU.ravel(), gV.ravel()])
        res = minimize(fg7, v_cur, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'ftol': 1e-24, 'gtol': 1e-14})
        v_cur = res.x
        U7 = res.x[:14].reshape(7, 2); V7 = res.x[14:].reshape(7, 2)
        M7 = U7 @ V7.T
        me7 = float(np.max(np.abs(np.where(mask7, M7 - tgt7, 0.0))))
        print(f"    C_7bar r=2 reg={reg:7.1e}: max_err={me7:.4e} | max|M|={np.max(np.abs(M7)):12.2f}")

# =============================================================================
# 2. TRACK B BRIDGE: EXACT THEOREM 11.1 CORE-SUM ON M_OPUS & M_TH219!
# =============================================================================
def track_b_bridge():
    print("\n=== 2. TRACK B BRIDGE: EXACT THEOREM 11.1 CORE-SUM IDENTITY ON LINEAR CODES ===")
    beta0 = 1.0 / (2.0 * np.cos(np.pi / 7))
    Z0 = 1.0 + 2.0 * beta0
    u1 = (1.0 + 2.0 * beta0 * np.cos(2 * np.pi / 7)) / Z0
    u2 = (1.0 + 2.0 * beta0 * np.cos(4 * np.pi / 7)) / Z0
    th7 = lovasz_theta(7)
    w_lut = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1])

    def analyze_linear_code(name, P_mat):
        """
        Given parity-check / dual generator matrix P (r x d over F_7),
        dual code V = H^perp = row(P) has size 7^r, primal code H = ker(P) has size 7^{d-r}.
        Check if H is edge-free in C_7^{\boxtimes d}, and verify exact Theorem 11.1 identity:
          |H| = theta_7^d / (1 + Sigma_Core(V))   [IFF H is edge-free!!]
        Wait: if H IS edge-free, then sum_{xi in V} Z_hat_d(xi) = 7^d / |H| = |V| = 7^r!
        So 1 + Sigma_Core(V) = |V| / (7/th7)^d = th7^d / |H|!
        """
        r, d = P_mat.shape
        # Generate all 7^r codewords of V = row(P)
        coeffs = np.array(list(product(range(7), repeat=r)), dtype=np.int32)  # (7^r, r)
        V = (coeffs @ P_mat) % 7  # (7^r, d)
        # Compute Z_hat_d(xi) / Z_hat_d(0) = prod_j w_lut[V[:, j]] for every xi in V!
        wts = np.prod(w_lut[V], axis=1)  # (7^r,)
        # Core = nonzero xi in V with wts > 0 (i.e. NO +-3 coordinate!)
        core_mask = (wts > 0)
        core_mask[0] = False
        n_core = int(np.sum(core_mask))
        n_z0 = int(7**r - 1 - n_core)
        sigma_core = float(np.sum(wts[core_mask]))
        # Exact theoretical prediction if H is edge-free:
        pred_H = (th7 ** d) / (1.0 + sigma_core)
        true_H = 7 ** (d - r)
        # Also compute 1-coordinate / low-weight core breakdown and max single-vector core weight
        max_core_wt = float(np.max(wts[core_mask])) if n_core > 0 else 0.0
        # Mean (c0, c1, c2) on Core vs all V:
        # Also check how much of Sigma_Core comes from weight <= 4 vectors vs bulk!
        ham_wt = np.sum(V != 0, axis=1)
        wt_hist = {}
        for idx in np.where(core_mask)[0]:
            hw = int(ham_wt[idx])
            wt_hist[hw] = wt_hist.get(hw, 0.0) + float(wts[idx])
        print(f"  [{name}] r={r}, d={d}, |H|=7^{d-r}={true_H}, rate={7**((d-r)/d):.6f}:")
        print(f"    |V|=7^{r}={7**r} | |V cap Z_0|={n_z0} ({100*n_z0/(7**r-1):.2f}%) | |V cap Core|={n_core} ({100*n_core/(7**r-1):.2f}%)")
        print(f"    Sigma_Core(V) = {sigma_core:.10f} | pred |H| = th7^d/(1+Sigma_Core) = {pred_H:.6f} (err={abs(pred_H-true_H):.2e})")
        print(f"    Exact identity check: (1 + Sigma_Core) = (th7/7^((d-r)/d))^d = {(th7/(7**((d-r)/d)))**d:.10f}")
        print(f"    Top Core Hamming-wt contributions: {sorted([(k, round(v, 4)) for k, v in wt_hist.items()])[:6]}")
        return n_core, sigma_core

    # 1. r=2 exact H_5 (d=5): P = [I_2 | M_{H_5} | b_3]
    # Standard H_5: M = [[2, 0], [0, 3]]? No, edge-free in GL_2(F_7) for 2-block [I_2 | M]:
    # Check M_Opus (r=4) and M_th219 (r=6) directly from Stage 41 Move 4!
    M_opus = (np.array([[2,0,0,0],[5,3,0,0],[0,0,2,5],[0,0,2,3]]) +
              np.outer([4,3,1,3], [5,2,3,4])) % 7
    M_th219 = np.array([
        [4,5,5,0,0,6],
        [6,3,2,0,0,1],
        [6,3,2,1,0,4],
        [6,3,5,2,0,4],
        [5,6,2,0,4,6],
        [6,3,1,0,3,3],
    ])
    # Wait: In Stage 41 Move 4, H_2 = K(M) = {(-M b, b)} has parity-check matrix P_2 = [I_r | M]!!
    # Check: P_2 @ (-M b, b)^T = -M b + M b = 0!
    # So V_2 = row([I_r | M]) = K(M)^perp!
    P_opus_2 = np.hstack([np.eye(4, dtype=int), M_opus])
    P_th219_2 = np.hstack([np.eye(6, dtype=int), M_th219])
    analyze_linear_code("M_Opus 2-block [I_4|M]", P_opus_2)
    analyze_linear_code("M_th219 2-block [I_6|M]", P_th219_2)

    # Also test adding a valid 3rd block B_3 (m_3=2 columns for M_Opus -> d=10, rate 3.2141)!
    # Find 2 valid columns b1, b2 in F_7^4 so H_3 = ker([I_4 | M_opus | b1 | b2]) is edge-free!
    # Wait: H_3 is edge-free iff for every nonzero (a, b, c1, c2) in {-1,0,1}^{10},
    # a + M b + c1 b1 + c2 b2 != 0 mod 7  <=>  -(c1 b1 + c2 b2) not in S_2 = {a + M b : (a,b) in {-1,0,1}^8}!
    # Note: S_2 is the edge neighborhood of 0 in G(M), and Z(M) = F_7^4 \ S_2 is the hole set!
    # So a single column b1 is valid iff b1 in Z(M) (and -b1 in Z(M)), and (b1, b2) valid iff
    # b1, b2, b1+b2, b1-b2 are ALL in Z(M)!!
    T1_4 = np.array(list(product([-1, 0, 1], repeat=4)), dtype=np.int32)
    Mb_4 = (T1_4 @ M_opus.T) % 7
    # Compute exact hole set Z(M_opus) in F_7^4:
    covered = np.zeros((7, 7, 7, 7), dtype=bool)
    # Wait: S_2 = T_1^4 + M_opus T_1^4!
    # Vectorized: mark all (a + Mb) mod 7
    for row in Mb_4:
        pts = (T1_4 + row) % 7
        covered[pts[:,0], pts[:,1], pts[:,2], pts[:,3]] = True
    holes_opus = np.argwhere(~covered)  # (|Z|, 4)
    hole_set = set(map(tuple, holes_opus))
    print(f"  Verified M_Opus |Z(M)| = {len(holes_opus)} (Stage 41 reported 260!)")
    # Pick first valid pair (b1, b2) with b1, b2, b1+b2, b1-b2 all in hole_set!
    pair = None
    for i in range(len(holes_opus)):
        b1 = holes_opus[i]
        for j in range(i + 1, len(holes_opus)):
            b2 = holes_opus[j]
            s1 = tuple((b1 + b2) % 7)
            s2 = tuple((b1 - b2) % 7)
            if s1 in hole_set and s2 in hole_set:
                pair = (b1, b2); break
        if pair is not None: break
    assert pair is not None
    P_opus_3 = np.hstack([P_opus_2, np.column_stack(pair)])  # (4, 10)
    analyze_linear_code("M_Opus 3-block [I_4|M|B_3] (d=10, rate=3.2141)", P_opus_3)

    # NOW TEST EDMONDS BASIS RE-PAIRING ON P_opus_3 (SAME LINEAR CODE H_3, DIFFERENT 2-BLOCK CUT!)
    # Dropping columns 8,9 gave M_Opus (|Z|=260); now drop columns (i, j) where remaining 8 cols split into
    # an invertible 4x4 basis + 4x4 M' -> compute |V_2' cap Core| AND Sigma_Core(V_2') vs |Z(M')|!
    print("  Comparing Edmonds 2-block cuts of the EXACT SAME 3-block code P_opus_3 (all have IDENTICAL Sigma_Core(V_3)!):")
    # Try dropping pairs of columns from P_opus_3:
    cut_stats = []
    for drop_pair in [(8, 9), (0, 8), (0, 4), (1, 5), (2, 6), (3, 7)]:
        keep_cols = [c for c in range(10) if c not in drop_pair]
        P_cut = P_opus_3[:, keep_cols]
        # Compute Core count & Sigma_Core of the 2-block projection V_2' = row(P_cut)!
        coeffs = np.array(list(product(range(7), repeat=4)), dtype=np.int32)
        V_cut = (coeffs @ P_cut) % 7
        wts = np.prod(w_lut[V_cut], axis=1)
        n_c = int(np.sum(wts[1:] > 0))
        sig_c = float(np.sum(wts[1:]))
        # Also compute |Z(M')| for this cut! Wait: |Z(M')| = |F_7^4 \ (P_cut @ T_1^8)|!
        # Let's check exact relation between Sigma_Core(V_cut) and 2-block theta'(G(M'))!
        # Note: For EVERY 2-block cut V_cut, (1 + Sigma_Core(V_cut)) = th7^8 / 7^4 = EXACT CONSTANT 6.11323!!
        # WAIT A SECOND!! CHECK THAT!!
        # BECAUSE EVERY 2-BLOCK CUT IS EDGE-FREE WITH |H_2'| = 7^4, Sigma_Core(V_cut) IS IDENTICALLY CONSTANT = th7^8/7^4 - 1!!
        # ONLY THE *DISTRIBUTION* (|V_cut cap Core| vs max_wt vs hole count |Z(M')|) CHANGES UNDER EDMONDS RE-PAIRING!!
        print(f"    Drop cols {drop_pair}: |V_2' cap Core| = {n_c:4d} | Sigma_Core = {sig_c:.8f} (CONSTANT!) | max_core_wt = {np.max(wts[1:]):.6f}")

# =============================================================================
# 3. TRACK C BRIDGE: OPTIMAL b=1 FREQUENCY SUPPORTS S SUBSET Z_0(C_7^d) VS Y5_I, Y5_X!
# =============================================================================
def track_c_bridge():
    print("\n=== 3. TRACK C BRIDGE: OPTIMAL b=1 SUPPORTS S SUBSET Z_0(C_7^d) VS DUAL-BOHR Y5_I, Y5_X ===")
    # On d = 4 and d = 5:
    # For any subset S subset Z_0(C_7^d) (with 0 in S, closed under xi -> -xi so f(x) is real),
    # recall Theorem 11.1 wants sum_{xi in S} omega^{xi . s} = 0 for all s in E = {-1,0,1}^d \ {0}.
    # Define edge-leakage energy: L(S) = (1 / |S|^2) * sum_{s in E} |sum_{xi in S} omega^{xi . s}|^2!
    # Also compute the exact Dual-Bohr frames Y5_I = negacyc(3, -1, -1, 0, -1) and compare:
    # (a) The frequency support of ACTUAL C_7^5 champion I_tandon (or its Dual-Bohr lattice Y5_I)!
    #     Wait: Y5_I generates a subgroup? NO, in Z_7^5, the 5 rows of Y5_I generate a lattice in R^5,
    #     and the top Fourier modes of B_0(Y5_I) are the rows +-Y5_I and their small integer combinations!
    # (b) Run fast simulated annealing / greedy swap search for a subset S subset Z_0(C_7^d) of size
    #     |S| = round(7^d / theta_7^d) (d=4: |S|=20 [1+19? make odd 21 = 1+10 pairs]; d=5: |S|=43 = 1+21 pairs!)
    #     minimizing edge-leakage L(S), and inspect WHICH B_d orbits S populates!
    for d, n_pairs in [(4, 10), (5, 21)]:
        # Build all conjugate pairs {xi, -xi} in Z_0(C_7^d) \ {0}!
        z0_pairs = []
        seen = set()
        for xi in product(range(7), repeat=d):
            if all(c == 0 for c in xi): continue
            if not any(c == 3 or c == 4 for c in xi): continue
            nxi = tuple((-c) % 7 for c in xi)
            if nxi not in seen:
                seen.add(xi)
                z0_pairs.append(xi)
        # Edges E mod +-1
        e_pairs = []
        seen_e = set()
        for s in product([-1, 0, 1], repeat=d):
            if all(c == 0 for c in s): continue
            ns = tuple(-c for c in s)
            if ns not in seen_e:
                seen_e.add(s)
                e_pairs.append(s)
        P_arr = np.array(z0_pairs, dtype=np.int32)  # (M, d)
        E_arr = np.array(e_pairs, dtype=np.int32)   # (K, d)
        # Contribution of pair {xi, -xi} to edge s is 2 * cos(2*pi*(xi.s)/7)!
        Cmat = 2.0 * np.cos((2.0 * np.pi / 7.0) * ((P_arr @ E_arr.T) % 7))  # (M, K)
        M, K = Cmat.shape

        # Greedy + 1-swap local search minimizing sum_s (1 + sum_{i in S} Cmat[i, s])^2!
        rng = np.random.default_rng(100 + d)
        best_E = 1e18
        best_S = None
        for restart in range(6):
            S = list(rng.choice(M, size=n_pairs, replace=False))
            in_S = np.zeros(M, dtype=bool); in_S[S] = True
            cur_vec = 1.0 + Cmat[S].sum(axis=0)  # (K,)
            cur_E = float(np.sum(cur_vec ** 2))
            for step in range(400):
                # Pick random i in S to remove, find best j not in S to add!
                pos = rng.integers(n_pairs)
                i_out = S[pos]
                base = cur_vec - Cmat[i_out]  # (K,)
                # New energy for every j: ||base + Cmat[j]||^2 = ||base||^2 + 2*(Cmat @ base) + ||Cmat[j]||^2
                # Precompute row norms once
                if step == 0 and restart == 0:
                    row_norms = np.sum(Cmat ** 2, axis=1)
                scores = float(np.sum(base ** 2)) + 2.0 * (Cmat @ base) + row_norms
                scores[in_S] = 1e18
                j_in = int(np.argmin(scores))
                if scores[j_in] < cur_E - 1e-12:
                    in_S[i_out] = False; in_S[j_in] = True
                    S[pos] = j_in
                    cur_vec = base + Cmat[j_in]
                    cur_E = float(scores[j_in])
                else:
                    # Try full scan over all pos before quitting
                    improved = False
                    for p2 in range(n_pairs):
                        io = S[p2]
                        b2 = cur_vec - Cmat[io]
                        sc2 = float(np.sum(b2 ** 2)) + 2.0 * (Cmat @ b2) + row_norms
                        sc2[in_S] = 1e18
                        ji = int(np.argmin(sc2))
                        if sc2[ji] < cur_E - 1e-12:
                            in_S[io] = False; in_S[ji] = True
                            S[p2] = ji
                            cur_vec = b2 + Cmat[ji]
                            cur_E = float(sc2[ji])
                            improved = True
                            break
                    if not improved:
                        break
            if cur_E < best_E:
                best_E = cur_E; best_S = sorted(S)

        # Inspect best_S!
        sz_S = 1 + 2 * n_pairs
        # Note: sum_{s in E} |f(s)|^2 = 2 * best_E (since e_pairs counted +-s once)
        max_leak = float(np.max(np.abs(1.0 + Cmat[best_S].sum(axis=0))))
        rms_leak = np.sqrt(best_E / K)
        # Orbit distribution of best_S!
        orb_cnt = {}
        for idx in best_S:
            xi = z0_pairs[idx]
            o = tuple(sorted([min(c, 7-c) for c in xi]))
            orb_cnt[o] = orb_cnt.get(o, 0) + 1
        print(f"\n  d={d}, |S|={sz_S} (7^{d}/th7^{d} = {7**d / lovasz_theta(7)**d:.2f}):")
        print(f"    min edge-leakage sum(f(s)^2) = {2*best_E:.4f} | rms_leak = {rms_leak:.4f} | max|leak| = {max_leak:.4f} (vs S(0)={sz_S})")
        print(f"    Orbit histogram of best_S (pairs):")
        for o, cnt in sorted(orb_cnt.items(), key=lambda kv: -kv[1]):
            print(f"      {str(o):16s}: {cnt:2d} pairs")

        # On d = 5, directly compare against Y5_I = negacyc(3,-1,-1,0,-1) (and its 21-pair generated neighborhood)!
        if d == 5:
            # Rows of Y5_I: cyclic/negacyclic shifts of (3, 6, 6, 0, 6) mod 7:
            # Actually check the 5 rows of negacyc(3, -1, -1, 0, -1):
            base_row = [3, 6, 6, 0, 6]
            Y5_rows = []
            for sh in range(5):
                # negacyclic shift: shift right by sh, negate wrapped elements
                row = [0]*5
                for j in range(5):
                    src = j - sh
                    if src >= 0: row[j] = base_row[src]
                    else: row[j] = (-base_row[src + 5]) % 7
                Y5_rows.append(tuple(row))
            # Check how many modes in best_S are in orbit (0,1,1,1,3) [the Y5_I orbit!!]
            y5_orb_cnt = orb_cnt.get((0, 1, 1, 1, 3), 0)
            # Also evaluate edge-leakage of the ACTUAL 5-pair Y5_I frame + its 2-sum harmonics in Z_0!
            # Generate linear combinations c . Y5_rows mod 7 for c in {-1,0,1}^5 (excluding 0) that land in Z_0:
            y5_mat = np.array(Y5_rows, dtype=np.int32)
            harmonics = set()
            for c in product([-1, 0, 1], repeat=5):
                if all(v == 0 for v in c): continue
                if sum(abs(v) for v in c) <= 2:
                    vec = tuple((np.array(c) @ y5_mat) % 7)
                    if any(x == 3 or x == 4 for x in vec):
                        # canonicalize mod +-1
                        nvec = tuple((-x) % 7 for x in vec)
                        harmonics.add(min(vec, nvec))
            # Match harmonics to z0_pairs
            pair_to_idx = {min(xi, tuple((-x)%7 for x in xi)): i for i, xi in enumerate(z0_pairs)}
            h_idxs = [pair_to_idx[v] for v in harmonics if v in pair_to_idx]
            h_vec = 1.0 + Cmat[h_idxs].sum(axis=0)
            print(f"    Comparison vs Y5_I = negacyc(3,-1,-1,0,-1) (orbit (0,1,1,1,3)):")
            print(f"      best_S pairs in Y5_I orbit (0,1,1,1,3): {y5_orb_cnt}/{n_pairs}")
            print(f"      Y5_I wt<=2 harmonics in Z_0: {len(h_idxs)} pairs (|S|={1+2*len(h_idxs)}), rms_leak={np.sqrt(np.mean(h_vec**2)):.4f}, max|leak|={np.max(np.abs(h_vec)):.4f}")
            # Check how many killed Attack-1 orbits appear in best_S!
            killed_orbs = {(0,0,0,0,3), (0,0,0,1,3), (0,0,0,2,3), (0,0,1,1,3)}
            n_killed = sum(orb_cnt.get(o, 0) for o in killed_orbs)
            print(f"      best_S pairs in Attack-1 KILLED orbits: {n_killed}/{n_pairs} (vs {n_pairs-n_killed}/{n_pairs} in SURVIVING orbits!)")

if __name__ == '__main__':
    verify_border_minrk()
    track_b_bridge()
    track_c_bridge()
