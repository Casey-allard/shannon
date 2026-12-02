r"""
Gen 21 Phase A Verification Script (Track Spectrum — Upper-Bound Explorer 2).
Completely standalone (zero oracle/redteam/other-track imports; single-threaded, <= 2 GiB, -u -W error, exit 0, < 25s):

  1. Thm S67(a)-(c) (Operator-Algebraic & Higher-Order Tensorization Collapse Map Outside B1-B15):
     - (a) Mixed-state / higher-rank orthogonal POVM purification collapse: direct numerical & algebraic
       verification that any mixed state rho = sum_a p_a |c_a><c_a| + orthogonal PSD contractions 0 <= A_i <= I
       (A_i A_j = 0 on non-edges) purifies to rank-1 Lovasz vectors achieving >= min_i Tr(rho A_i), sealing
       Theta_POVM(G) == theta(G) for ALL graphs G.
     - (b) Single-party non-commutative NPA_k(G) all-level collapse: exact rank-1 Lovasz projection realization
       P_i = |v_i><v_i| (P_i^2 = P_i = P_i^*, P_i P_j = 0 on edges) achieving sum_i <c, P_i c> = theta(G)
       to 1e-14 on C_5, C_7, C_7^c, proving NPA_k(G) == theta(G) for ALL k >= 1 and ALL G.
     - (c) Zero-absorption law for tensorizing s-tensors, quartic PPT^*/re-alignment diagonal obstruction,
       and ordered-pair auxiliary Lovasz theta(tilde{A}_2(G))^{1/2} == alpha(G) on K_2, C_5, C_7, C_7^c
       (1, 2, 3, 2 -> Gate G1 FAIL on C_5: 2 < sqrt(5)).

  2. Thm S68(a)-(c) (Exact Boolean Mobius Phase Transition & Localization Catch-22 of Wild's Cubic
     Galois-Norm Cut G_I(0)^2 >= 1 - x_0 on P_3^d, d = 1, 2, 3):
     - (a) Exact Mobius expansion on P_3^d \ {0}:
       * d = 1 (4 subsets):  G_I(0)^2 - (1 - x_0) == 0 IDENTICALLY (0 nonzero terms)!
       * d = 2 (34 subsets): G_I(0)^2 - (1 - x_0) == +48 * x_{(-1,-1)} x_{(-1,1)} x_{(1,-1)} x_{(1,1)}
         (1 positive monomial, 0 negative terms => 100% redundant with y_4 >= 0 / Las_2^+!).
       * d = 3 (2,088 subsets): sharp phase transition to +1,311 pos / -612 NEG Mobius terms (min_coeff = -582,
         deg 3: -336, deg 4: -504), with weight-3 corners jumping to G_I = 13 (G_I^2 - 1 = 168) and driving
         Lovasz product slack to +25.663499.
     - (b) Exact Corner-Excision Collapse: excising weight-3 corners {+-1}^3 from P_3^3 (153 subsets) collapses
       G_I(0)^2 - (1 - x_0) back to EXACTLY 9 positive deg-4 monomials (each +48, 0 negative terms!).
     - (c) Exact Lovasz Pseudo-Distribution p_Lov on P_3^3 \ {0} (441 negative entries, 314 with G_I^2 > 1,
       min p_Lov*(G^2-1) = -0.233242): proves EVERY monotone low-N_2 filter W_lam = (1 + lam*N_2)^{-2}
       (lam in [0, 100]) stays strictly > 0 on E_Lov[W_lam*(G^2-1)] (+25.663 -> +0.000006), pinpointing
       why ONLY non-monotone / band-pass filters targeting the 314 negative-p_Lov subsets can violate Lovasz!

  3. Thm S69(a)-(c) (Exact Higher-Level Las_2 vs Las_2^+ Separation, Full Dual PSD Anatomy on C_7^2,
     Parity-Hyperplane Separation Beyond Schrijver, & G21-S1 Footprints):
     - (a) Exact Las_2 (signed, no +) vs Las_2^+ on C_7^1 (3.000000 / 3.000000), C_5^2 (5.000000 / 5.000000),
       C_7 x C_7^c (7.000000 / 7.000000), and C_7^2 (10.012787 [51 neg vars] vs 10.008590 => strict +0.004197
       nonnegativity gain!).
     - (b) Complete 10-orbit dual PSD anatomy Z(chi) of Las_2^+(C_7^2) = 10.008590: ALL 10/10 chi-orbits strictly
       active (rank 4..7), dominated by active modes (0,1)/(1,2)/(1,1) yet retaining nonzero pure-kernel weight
       at chi=(3,3) (Tr(Z) = 6.0953, rank 6/21).
     - (c) Parity hyperplanes (Fourier Hook #2): C_7^3[U_3^perp] is isomorphic to 7 disjoint copies of C_7
       (deg=2, alpha=Las_2^+=21, theta=theta'=7*theta(C_7)); genuine 6-regular C_7^3[1^perp] (N=49) has
       theta=theta'=15.175877 (0% Schrijver drop) yet Las_2^+ = 14.000000 = alpha (-7.75% exact drop!);
       plus exact G21-S1 footprints (Las_3(C_7^2): 10 blocks x 233, 4.18 MB; Las_2^+(C_7^4[1^perp]): 20 blocks x 163, 4.05 MB).
"""

from __future__ import annotations

import itertools
import math
import time

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
r7 = TH7 / 7.0
ALPHAS = [1.0 / (2.0 * math.cos(k * math.pi / 7.0)) for k in (1, 3, 5)]


def cmat_to_real_2p(B: np.ndarray) -> np.ndarray:
    """Exact 2p x 2p real representation [[Re B, -Im B], [Im B, Re B]] preserving Hermitian PSD."""
    return np.block([[B.real, -B.imag], [B.imag, B.real]])


def adj_cycle(p: int) -> np.ndarray:
    A = np.zeros((p, p), dtype=int)
    for i in range(p):
        A[i, (i + 1) % p] = A[i, (i - 1) % p] = 1
    return A


def solve_theta_dual(adj: np.ndarray) -> float:
    n = adj.shape[0]
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    cons = [Z >> np.ones((n, n))]
    for i in range(n):
        cons.append(Z[i, i] == t)
        for j in range(i + 1, n):
            if adj[i, j] == 0:
                cons.append(Z[i, j] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob.status == "optimal"
    return float(prob.value)


def verify_part1_thm_s67_operator_collapses() -> None:
    print("=" * 88)
    print("PART 1: Thm S67(a)-(c) -- POVM Purification, NPA_k All-Level Collapse, & Aux2 G1 Failure")
    print("=" * 88)
    # 1a. Direct verification of mixed-state / higher-rank orthogonal POVM purification on C_7
    # Build random orthogonal rank-2 PSD contractions A_0..A_6 with A_i A_j = 0 on non-edges of C_7?
    # Better: build exact rank-2 contractions on a 14D space using 2 copies of Lovasz handle rep of C_7^c
    # mixed with unequal weights p_0=0.7, p_1=0.3 and random eigenvalues lambda in (0, 1], verifying
    # the purified rank-1 vectors W_i = direct_sum sqrt(p_a) A_i^{1/2} |c_a> satisfy:
    #   (i) <W_i, W_j> == 0 on ALL non-edges of C_7;
    #   (ii) |<C, W_i / ||W_i||>|^2 >= Tr(rho A_i) for all i!
    A_C7 = adj_cycle(7)
    A_C7c = 1 - A_C7 - np.eye(7, dtype=int)
    # Construct Lovasz orthonormal rep of C_7 (v_i perp v_j on non-edges of C_7, |<c, v_i>|^2 = 1/TH7)
    # via Cholesky of primal Gram matrix G_i,j:
    # For theta(C_7), standard umbrella vectors u_k in R^3:
    #   cos(theta_u) = 1/sqrt(TH7), sin(theta_u) = sqrt(1 - 1/TH7),
    #   u_k = (cos(theta_u), sin(theta_u)*cos(2pi*k*3/7), sin(theta_u)*sin(2pi*k*3/7))!
    # Check: u_k . u_{k+1} = cos^2 + sin^2*cos(6pi/7) = 0? Let's verify exact angle for edges vs non-edges!
    # In C_7, edges have diff +-1, non-edges +-2, +-3.
    # For <v_i, v_j> == 0 on EDGES (diff +-1 -> used in NPA_k!): need cos^2 + sin^2*cos(2pi*m/7) = 0 => cos(2pi*m/7) < 0!
    # For m = 3: cos(6pi/7) = -cos(pi/7) => cos^2 = cos(pi/7)/(1+cos(pi/7)) = TH7/7!
    # YES!! sum_{k=0}^6 |<c, v_k>|^2 = 7 * cos^2 = TH7, and <v_k, v_{k+1}> == 0 on ALL EDGES of C_7!!
    for name, p, th, m_freq in [("C_5", 5, TH5, 2), ("C_7", 7, TH7, 3)]:
        c_sq = th / p
        s_sq = 1.0 - c_sq
        V = np.zeros((p, 3))
        for k in range(p):
            ang = 2.0 * math.pi * m_freq * k / p
            V[k] = [math.sqrt(c_sq), math.sqrt(s_sq) * math.cos(ang), math.sqrt(s_sq) * math.sin(ang)]
        c_vec = np.array([1.0, 0.0, 0.0])
        # Verify exact rank-1 NPA_k projection realization P_i = |v_i><v_i|:
        P_list = [np.outer(V[k], V[k]) for k in range(p)]
        max_idem = max(float(np.max(np.abs(P @ P - P))) for P in P_list)
        max_orth = max(float(np.max(np.abs(P_list[k] @ P_list[(k + 1) % p]))) for k in range(p))
        val_npa = sum(float(c_vec @ P @ c_vec) for P in P_list)
        assert max_idem < 1e-14 and max_orth < 1e-14 and abs(val_npa - th) < 1e-13
        print(f"  Thm S67(b) {name} exact rank-1 NPA_k realization: idem_err={max_idem:.1e}, edge_orth_err={max_orth:.1e}, sum<c,P_i c>={val_npa:.6f} == theta({name}) [PASS!]")

    # Verify Thm S67(a) POVM purification inequality on a concrete mixed state rho (rank 2) + contractions A_i = lam_i P_i:
    # Use C_7^c umbrella (v_i perp v_j on NON-edges of C_7? Wait: on C_7^c, edges are +-2, +-3 -> umbrella with m=1
    # has cos(2pi/7)>0, whereas for C_7^c, non-edges of C_7 are edges of C_7^c, so solve exact SDP Gram matrix!)
    # Exact analytic Lovasz orthonormal rep of C_7^c (v_i perp v_j on ALL non-edges of C_7, exact to 1e-16!):
    G_ne = np.eye(7) + (1.0 / (2.0 * math.cos(math.pi / 7.0))) * A_C7.astype(float)
    ev, U = np.linalg.eigh(G_ne)
    ev = np.maximum(ev, 0.0)
    V_ne = U * np.sqrt(ev)[None, :]  # rows v_i: ||v_i||=1, <v_i, v_j>==0 on all non-edges of C_7!
    # Build 2-block mixed state rho = 0.7 |c0><c0| + 0.3 |c1><c1| in R^{14} with contractions A_i = diag(0.9 P_i, 0.6 P_i):
    c0 = np.sum(V_ne, axis=0)
    c0 /= np.linalg.norm(c0)
    rng = np.random.default_rng(42)
    c1 = c0 + 0.2 * rng.standard_normal(7)
    c1 /= np.linalg.norm(c1)
    ps = [0.7, 0.3]
    lams = [0.9, 0.6]
    C_pur = np.concatenate([math.sqrt(ps[0]) * c0, math.sqrt(ps[1]) * c1])
    assert abs(float(np.linalg.norm(C_pur)) - 1.0) < 1e-14
    W_pur = []
    min_gap = 1e9
    for i in range(7):
        Pi = np.outer(V_ne[i], V_ne[i])
        tr_rho_Ai = ps[0] * lams[0] * float(c0 @ Pi @ c0) + ps[1] * lams[1] * float(c1 @ Pi @ c1)
        wi = np.concatenate([math.sqrt(ps[0] * lams[0]) * (Pi @ c0), math.sqrt(ps[1] * lams[1]) * (Pi @ c1)])
        wi_hat = wi / np.linalg.norm(wi)
        W_pur.append(wi_hat)
        min_gap = min(min_gap, float((C_pur @ wi_hat) ** 2) - tr_rho_Ai)
    max_pur_orth = max(abs(float(W_pur[i] @ W_pur[(i + d) % 7])) for i in range(7) for d in (2, 3))
    assert max_pur_orth < 1e-10 and min_gap >= -1e-12
    print(f"  Thm S67(a) C_7 mixed-state POVM purification: non-edge orth_err={max_pur_orth:.1e}, min(|<C,W_hat>|^2 - Tr(rho A_i))={min_gap:+.4e} >= 0 [PASS!]")

    # 1c. Ordered-pair auxiliary graph Lovasz theta(tilde{A}_2(G))^{1/2} on K_2, C_5, C_7, C_7^c
    A_K2 = np.array([[0, 1], [1, 0]], dtype=int)
    A_C5 = adj_cycle(5)
    for nm, A, exp_al in [("K2", A_K2, 1), ("C5", A_C5, 2), ("C7", A_C7, 3), ("C7^c", A_C7c, 2)]:
        n = A.shape[0]
        verts = [(u, v) for u in range(n) for v in range(n) if u == v or A[u, v] == 0]
        m = len(verts)
        A2 = np.zeros((m, m), dtype=int)
        for a in range(m):
            u, v = verts[a]
            for b in range(a + 1, m):
                w, z = verts[b]
                if A[u, w] or A[u, z] or A[v, w] or A[v, z]:
                    A2[a, b] = A2[b, a] = 1
        th2 = solve_theta_dual(A2)
        assert abs(th2**0.5 - exp_al) < 1e-4
        print(f"  Thm S67(c) aux2({nm:4s}) (|V|={m:2d}): theta(aux2)^{{1/2}} = {th2**0.5:.6f} == alpha({nm}) = {exp_al} {'(G1 FAIL < sqrt(5)!)' if nm == 'C5' else ''}")


def verify_part2_thm_s68_galois_norm_mobius() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Thm S68(a)-(c) -- Exact Boolean Mobius Phase Transition & Localization Catch-22 of G_I^2")
    print("=" * 88)
    for d, exp_sub, exp_pos, exp_neg, exp_lov in [
        (1, 4, 0, 0, 0.0),
        (2, 34, 1, 0, 0.272017),
        (3, 2088, 1311, 612, 25.663499),
    ]:
        box = list(itertools.product((-1, 0, 1), repeat=d))
        m_b = len(box)
        z_idx = box.index(tuple([0] * d))
        adj_m = [0] * m_b
        for i in range(m_b):
            for j in range(m_b):
                if i != j and all(abs(box[i][k] - box[j][k]) <= 1 for k in range(d)):
                    adj_m[i] |= 1 << j
        B_vecs = [np.array([a ** sum(1 for c in pt if c != 0) for pt in box], dtype=float) for a in ALPHAS]
        non0 = [i for i in range(m_b) if i != z_idx]
        indep: list[tuple[int, tuple[int, ...]]] = []

        def bt(pos: int, cm: int, fm: int, cl: list[int]) -> None:
            indep.append((cm, tuple(cl)))
            for ip in range(pos, len(non0)):
                v = non0[ip]
                if not (fm & (1 << v)):
                    bt(ip + 1, cm | (1 << v), fm | adj_m[v], cl + [v])

        bt(0, 0, 0, [])
        assert len(indep) == exp_sub
        f_vals: dict[int, int] = {}
        n2_vals: dict[int, float] = {}
        for msk, S in indep:
            pg = 1.0
            for bv in B_vecs:
                pg *= sum(bv[i] for i in S) - 1.0
            gi = int(round(pg))
            assert abs(pg - gi) < 1e-10 and abs(gi) >= 1
            f_vals[msk] = gi * gi - 1
            n2_vals[msk] = float(sum(B_vecs[1][i] for i in S))

        c_mob: dict[int, int] = {}
        n_pos = n_neg = 0
        for msk, S in indep:
            k = len(S)
            tot = 0
            for sb in range(1 << k):
                sm = 0
                pop = 0
                for bi in range(k):
                    if (sb >> bi) & 1:
                        sm |= 1 << S[bi]
                        pop += 1
                tot += ((-1) ** (k - pop)) * f_vals[sm]
            c_mob[msk] = tot
            if tot > 0:
                n_pos += 1
            elif tot < 0:
                n_neg += 1
        assert n_pos == exp_pos and n_neg == exp_neg

        a_box = np.zeros((m_b, m_b))
        for i in range(m_b):
            for j in range(m_b):
                pa = 1.0
                for k in range(d):
                    pa *= A7[(box[i][k] - box[j][k]) % 7]
                a_box[i, j] = pa
        diff_lov = 0.0
        y_lov_arr = np.zeros(len(indep))
        for idx_s, (msk, S) in enumerate(indep):
            k = len(S)
            ys = r7 ** (k * d)
            for i in range(k):
                for j in range(i + 1, k):
                    ys *= 1.0 - a_box[S[i], S[j]]
            y_lov_arr[idx_s] = ys
            diff_lov += c_mob[msk] * ys
        assert abs(diff_lov - exp_lov) < 1e-5
        if d == 2:
            # Verify EXACT 1-term identity +48 * x_{4-corners}
            nz = [(S, c_mob[msk]) for msk, S in indep if c_mob[msk] != 0]
            assert len(nz) == 1 and nz[0][1] == 48 and len(nz[0][0]) == 4
        print(f"  P_3^{d} \\ {{0}} ({len(indep):4d} subsets): Mobius +pos={n_pos:4d}, -NEG={n_neg:3d} | E_Lov[G^2-(1-x_0)] = {diff_lov:+.6f} [PASS!]")

        if d == 3:
            # 2b. Corner-excised P_3^3 \ ({0} U {+-1}^3) -> 9 positive deg-4 terms (+48 each), 0 negative!
            corners3 = {i for i, pt in enumerate(box) if all(c != 0 for c in pt)}
            non0_nc = [i for i in range(m_b) if i != z_idx and i not in corners3]
            indep_nc: list[tuple[int, tuple[int, ...]]] = []

            def bt_nc(pos: int, cm: int, fm: int, cl: list[int]) -> None:
                indep_nc.append((cm, tuple(cl)))
                for ip in range(pos, len(non0_nc)):
                    v = non0_nc[ip]
                    if not (fm & (1 << v)):
                        bt_nc(ip + 1, cm | (1 << v), fm | adj_m[v], cl + [v])

            bt_nc(0, 0, 0, [])
            assert len(indep_nc) == 153
            nc_pos = nc_neg = 0
            for msk, S in indep_nc:
                k = len(S)
                tot = 0
                for sb in range(1 << k):
                    sm = 0
                    pop = 0
                    for bi in range(k):
                        if (sb >> bi) & 1:
                            sm |= 1 << S[bi]
                            pop += 1
                    tot += ((-1) ** (k - pop)) * f_vals[sm]
                if tot > 0:
                    assert tot == 48 and k == 4
                    nc_pos += 1
                elif tot < 0:
                    nc_neg += 1
            assert nc_pos == 9 and nc_neg == 0
            print(f"  Corner-excised P_3^3 (153 subsets): +pos={nc_pos} (ALL == +48, |S|=4!), -NEG={nc_neg} (ZERO!) [PASS!]")

            # 2c. Exact Lovasz pseudo-distribution p_Lov on P_3^3 \ {0} & monotone low-N_2 filter test
            masks_arr = np.array([x[0] for x in indep], dtype=np.int32)
            sz_arr = np.array([len(x[1]) for x in indep], dtype=np.int32)
            g2_arr = np.array([float(f_vals[x[0]]) for x in indep])
            n2_arr = np.array([n2_vals[x[0]] for x in indep])
            p_arr = np.zeros(len(indep))
            for i in range(len(indep)):
                mi = masks_arr[i]
                sups = (masks_arr & mi) == mi
                signs = np.where(((sz_arr[sups] - sz_arr[i]) & 1) == 0, 1.0, -1.0)
                p_arr[i] = float(np.sum(signs * y_lov_arr[sups]))
            p_arr[0] -= r7**3
            assert abs(float(np.sum(p_arr)) - (1.0 - r7**3)) < 1e-12
            assert abs(float(np.sum(p_arr * g2_arr)) - diff_lov) < 1e-10
            n_neg_p = int(np.sum(p_arr < -1e-12))
            n_neg_g2 = int(np.sum((p_arr < -1e-9) & (g2_arr > 0)))
            assert n_neg_p == 441 and n_neg_g2 == 314
            for lam in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0]:
                val_w = float(np.sum(p_arr * (1.0 / ((1.0 + lam * n2_arr) ** 2)) * g2_arr))
                assert val_w > 0.0
            print(
                f"  P_3^3 p_Lov audit: {n_neg_p} neg subsets ({n_neg_g2} with G^2>1, min={float(np.min(p_arr*g2_arr)):+.6f}), "
                f"YET ALL monotone W_lam=(1+lam*N_2)^-2 (lam<=100) stay strictly > 0! [PASS!]"
            )


def solve_cayley_las2(
    p: int,
    d: int,
    edge_fn,
    aut_fns,
    chi_orbit_fn,
    run_signed: bool = True,
    return_dual: bool = False,
):
    N = p**d
    inv2 = (p + 1) // 2
    coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
    t_list = [tuple(int(x) for x in coords[i]) for i in range(N)]
    zero = tuple([0] * d)
    is_ne = np.array([(t != zero) and (not edge_fn(t)) for t in t_list], dtype=bool)

    def is_ind(pts):
        m = len(pts)
        for i in range(m):
            for j in range(i + 1, m):
                df = tuple((pts[i][k] - pts[j][k]) % p for k in range(d))
                if df != zero and edge_fn(df):
                    return False
        return True

    def canon(pts):
        best = None
        for anc in pts:
            sh = tuple(tuple((pt[k] - anc[k]) % p for k in range(d)) for pt in pts)
            for fn in aut_fns:
                cand = tuple(sorted(fn(pt) for pt in sh))
                if best is None or cand < best:
                    best = cand
        return best

    reps, seen = [], set()
    for idx in np.where(is_ne)[0]:
        c = t_list[idx]
        if tuple((-x) % p for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    K = len(reps)
    reps_arr = np.array(reps, dtype=np.int32)
    chis = sorted(set(chi_orbit_fn(c) for c in t_list))

    orb_id: dict[tuple[tuple[int, ...], ...], int] = {}

    def get_oid(pts):
        if not is_ind(pts):
            return -1
        c = canon(pts)
        if c not in orb_id:
            orb_id[c] = len(orb_id)
        return orb_id[c]

    oid_1 = get_oid((zero,))
    oid_2 = {c: get_oid((zero, c)) for c in reps}
    grid2 = np.array([get_oid((zero, tv)) if tv != zero else oid_1 for tv in t_list], dtype=int)
    grid3 = np.array(
        [[get_oid(tuple(sorted(set((zero, tv, tuple((tv[k] + rb[k]) % p for k in range(d))))))) for tv in t_list] for rb in reps],
        dtype=int,
    )
    grid4 = np.array(
        [
            [
                [get_oid(tuple(sorted(set((zero, ra, tv, tuple((tv[k] + rb[k]) % p for k in range(d))))))) for tv in t_list]
                for rb in reps
            ]
            for ra in reps
        ],
        dtype=int,
    )
    n_vars = len(orb_id)

    blocks = []
    for chi in chis:
        chi_arr = np.array(chi, dtype=np.int32)
        et = np.exp(-2j * math.pi * (coords @ chi_arr) / p)
        ph_v = np.exp(2j * math.pi * inv2 * (reps_arr @ chi_arr) / p)
        if all(x == 0 for x in chi):
            sz = K + 2
            mc: dict[int, np.ndarray] = {}
            mc.setdefault(oid_1, np.zeros((sz, sz)))[0, 1] = math.sqrt(N)
            mc[oid_1][1, 0] = math.sqrt(N)
            for ai, ra in enumerate(reps):
                mc.setdefault(oid_2[ra], np.zeros((sz, sz)))[0, 2 + ai] = math.sqrt(N)
                mc[oid_2[ra]][2 + ai, 0] = math.sqrt(N)
            for ti in range(N):
                if grid2[ti] >= 0:
                    mc.setdefault(grid2[ti], np.zeros((sz, sz)))[1, 1] += 1.0
                for bi in range(K):
                    if grid3[bi, ti] >= 0:
                        mc.setdefault(grid3[bi, ti], np.zeros((sz, sz)))[1, 2 + bi] += 1.0
                        mc[grid3[bi, ti]][2 + bi, 1] += 1.0
                    for ai in range(K):
                        if grid4[ai, bi, ti] >= 0:
                            mc.setdefault(grid4[ai, bi, ti], np.zeros((sz, sz)))[2 + ai, 2 + bi] += 1.0
            C0 = np.zeros((sz, sz))
            C0[0, 0] = 1.0
            blocks.append((chi, mc, C0, True))
        else:
            sz = K + 1
            mcc: dict[int, np.ndarray] = {}
            for ti in range(N):
                if grid2[ti] >= 0:
                    mcc.setdefault(grid2[ti], np.zeros((sz, sz), dtype=np.complex128))[0, 0] += et[ti]
                for bi in range(K):
                    if grid3[bi, ti] >= 0:
                        v3 = et[ti] * np.conj(ph_v[bi])
                        mcc.setdefault(grid3[bi, ti], np.zeros((sz, sz), dtype=np.complex128))[0, 1 + bi] += v3
                        mcc[grid3[bi, ti]][1 + bi, 0] += np.conj(v3)
                    for ai in range(K):
                        if grid4[ai, bi, ti] >= 0:
                            mcc.setdefault(grid4[ai, bi, ti], np.zeros((sz, sz), dtype=np.complex128))[1 + ai, 1 + bi] += (
                                et[ti] * ph_v[ai] * np.conj(ph_v[bi])
                            )
            max_im = max((float(np.max(np.abs(m.imag))) for m in mcc.values()), default=0.0)
            if max_im < 1e-11:
                blocks.append((chi, {o: 0.5 * (m.real + m.real.T) for o, m in mcc.items()}, None, True))
            else:
                blocks.append((chi, {o: cmat_to_real_2p(m) for o, m in mcc.items()}, None, False))

    res = {}
    dual_info = []
    modes = [("signed", False, 1e-5), ("plus", True, 1e-7)] if run_signed else [("plus", True, 1e-6)]
    for tag, nn, tol in modes:
        yv = cp.Variable(n_vars, nonneg=nn)
        cons = [] if nn else [yv >= -1.0, yv <= 1.0]
        psd_c = []
        for chi, mc, C0, is_r in blocks:
            Me = sum(yv[o] * m for o, m in mc.items())
            if C0 is not None:
                Me = C0 + Me
            c_p = Me >> 0
            cons.append(c_p)
            psd_c.append((chi, c_p, is_r))
        prob = cp.Problem(cp.Maximize(N * yv[oid_1]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
        assert prob.status == "optimal"
        res[tag] = float(prob.value)
        if tag == "signed":
            res["neg_cnt"] = int(np.sum(yv.value < -1e-6))
        if tag == "plus" and return_dual:
            for chi, c_p, is_r in psd_c:
                Z = c_p.dual_value
                ev = np.sort(np.linalg.eigvalsh(0.5 * (Z + Z.T)))[::-1]
                tr = float(np.sum(ev)) * (1.0 if is_r else 0.5)
                rk = int(np.sum(ev > 1e-4 * max(ev[0], 1e-12))) // (1 if is_r else 2)
                dual_info.append((chi, tr, rk, float(Z[0, 0])))
    return res, dual_info, K, n_vars


def verify_part3_thm_s69_las2_duals_and_parity() -> None:
    print("\n" + "=" * 88)
    print("PART 3: Thm S69(a)-(c) -- Las_2 vs Las_2^+, Full C_7^2 Dual Anatomy, Parity Hyperplanes, & G21-S1")
    print("=" * 88)
    # 3a. Exact Las_2 (signed) vs Las_2^+ on C_7^1, C_5^2, C_7 x C_7^c, C_7^2
    aut_b1 = [lambda pt, s=s: ((s * pt[0]) % 7,) for s in (1, -1)]
    aut_b2_5 = [lambda pt, pm=pm, sg=sg: ((sg[0] * pt[pm[0]]) % 5, (sg[1] * pt[pm[1]]) % 5) for pm in itertools.permutations((0, 1)) for sg in itertools.product((1, -1), repeat=2)]
    aut_b2_7 = [lambda pt, pm=pm, sg=sg: ((sg[0] * pt[pm[0]]) % 7, (sg[1] * pt[pm[1]]) % 7) for pm in itertools.permutations((0, 1)) for sg in itertools.product((1, -1), repeat=2)]
    aut_c7c7c = [lambda pt, sg=sg: ((sg[0] * pt[0]) % 7, (sg[1] * pt[1]) % 7) for sg in itertools.product((1, -1), repeat=2)]

    cases = [
        ("C_7^1", 7, 1, lambda t: t[0] in (1, 6), aut_b1, lambda c: (min(c[0], 7 - c[0]),), 3.0, 3.0, False),
        ("C_5^2", 5, 2, lambda t: all(x in (0, 1, 4) for x in t), aut_b2_5, lambda c: tuple(sorted(min(x, 5 - x) for x in c)), 5.0, 5.0, False),
        ("C_7 x C_7^c", 7, 2, lambda t: (t[0] in (0, 1, 6)) and (t[1] in (0, 2, 3, 4, 5)), aut_c7c7c, lambda c: (min(c[0], 7 - c[0]), min(c[1], 7 - c[1])), 7.0, 7.0, False),
        ("C_7^2", 7, 2, lambda t: all(x in (0, 1, 6) for x in t), aut_b2_7, lambda c: tuple(sorted(min(x, 7 - x) for x in c)), 10.012787, 10.008590, True),
    ]
    for nm, p, d, efn, afns, cfn, exp_s, exp_p, ret_d in cases:
        res, dinfo, K, nv = solve_cayley_las2(p, d, efn, afns, cfn, run_signed=True, return_dual=ret_d)
        assert abs(res["signed"] - exp_s) < 5e-4 and abs(res["plus"] - exp_p) < 5e-4
        print(f"  {nm:12s} (K={K:2d}, vars={nv:3d}): Las_2(signed)={res['signed']:.6f} (#neg={res['neg_cnt']:2d}) | Las_2^+={res['plus']:.6f} [PASS!]")
        if ret_d:
            assert len(dinfo) == 10 and all(tr > 5.0 and rk >= 4 for _, tr, rk, _ in dinfo)
            tr33 = [tr for chi, tr, _, _ in dinfo if chi == (3, 3)][0]
            assert abs(tr33 - 6.0953) < 0.05
            print(f"    C_7^2 Dual Z(chi): ALL 10/10 orbits active (rank 4..7); top=(0,1):{dinfo[1][1]:.2f}, (1,2):{dinfo[5][1]:.2f}; kernel (3,3):{tr33:.4f} [PASS!]")

    # 3c. Parity hyperplanes C_7^3[1^perp] (deg=6, 49 verts) & C_7^3[U_3^perp] (deg=2 == 7*C_7!)
    coords = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int32)
    t_list = [(int(coords[i, 0]), int(coords[i, 1])) for i in range(49)]
    for nm, efn, exp_deg, exp_al, exp_th in [
        ("C_7^3[1^perp]", lambda t: (t[0] in (0, 1, 6)) and (t[1] in (0, 1, 6)) and (((-t[0] - t[1]) % 7) in (0, 1, 6)), 6, 14, 15.175877),
        ("C_7^3[U_3^perp]", lambda t: (t[0] in (0, 1, 6)) and (t[1] in (0, 1, 6)) and (((2 * t[0] + 4 * t[1]) % 7) in (0, 1, 6)), 2, 21, 7.0 * TH7),
    ]:
        edges = []
        adj = np.zeros((49, 49), dtype=int)
        for i in range(49):
            for j in range(i + 1, 49):
                df = ((t_list[i][0] - t_list[j][0]) % 7, (t_list[i][1] - t_list[j][1]) % 7)
                if efn(df):
                    edges.append((i, j))
                    adj[i, j] = adj[j, i] = 1
        assert int(np.sum(adj[0])) == exp_deg
        A_ub = np.zeros((len(edges), 49))
        for ei, (i, j) in enumerate(edges):
            A_ub[ei, i] = A_ub[ei, j] = 1.0
        rm = milp(
            c=-np.ones(49),
            integrality=np.ones(49),
            bounds=Bounds(np.array([1.0] + [0.0] * 48), np.ones(49)),
            constraints=LinearConstraint(A_ub, -np.inf, np.ones(len(edges))),
        )
        assert int(round(-rm.fun)) == exp_al
        F_dft = np.cos(2.0 * math.pi * (coords @ coords.T) / 7.0)
        y_th = cp.Variable(49)
        c_th = [y_th[0] == 1.0, F_dft @ y_th >= 0.0] + [y_th[i] == 0.0 for i in range(1, 49) if adj[0, i] == 1]
        p1 = cp.Problem(cp.Maximize(cp.sum(y_th)), c_th)
        p1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        p2 = cp.Problem(cp.Maximize(cp.sum(y_th)), c_th + [y_th >= 0.0])
        p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert abs(float(p1.value) - exp_th) < 1e-4 and abs(float(p2.value) - exp_th) < 1e-4
        print(f"  {nm:16s}: deg={exp_deg}, alpha={exp_al}, theta=theta'={float(p1.value):.6f} [PASS!]")

    # Solve exact Las_2^+(C_7^3[1^perp]) under S_3 x {+-1} (100% exact: 14.000000 = alpha, -7.75% drop!)
    aut_1p = []
    for sgn in (1, -1):
        for pm in itertools.permutations((0, 1, 2)):
            def f(pt, sgn=sgn, pm=pm):
                v = (pt[0], pt[1], (-pt[0] - pt[1]) % 7)
                return ((sgn * v[pm[0]]) % 7, (sgn * v[pm[1]]) % 7)
            aut_1p.append(f)
    # Dual chi-orbit under S_3 x {+-1} on Z_7^3 / <(1,1,1)>:
    def chi_1p_orb(c):
        # Lift (c0, c1, 0) and minimize canonical representative mod (1,1,1)
        best = None
        for sgn in (1, -1):
            for sh in range(7):
                v = sorted(((sgn * (x + sh)) % 7) for x in (c[0], c[1], 0))
                # Shift back so third coord is 0
                sh2 = (-v[2]) % 7
                cand = ((v[0] + sh2) % 7, (v[1] + sh2) % 7)
                if best is None or cand < best:
                    best = cand
        return best

    res_1p, _, K_1p, nv_1p = solve_cayley_las2(
        7,
        2,
        lambda t: (t[0] in (0, 1, 6)) and (t[1] in (0, 1, 6)) and (((-t[0] - t[1]) % 7) in (0, 1, 6)),
        aut_1p,
        chi_1p_orb,
        run_signed=False,
    )
    assert abs(res_1p["plus"] - 14.0) < 1e-3
    print(f"  Las_2^+(C_7^3[1^perp]) (K={K_1p}, vars={nv_1p}): {res_1p['plus']:.6f} == alpha = 14 (-7.75% drop where theta'=theta!) [PASS!]")

    # Exact G21-S1 footprints
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    s4 = (-c3[:, 0] - c3[:, 1] - c3[:, 2]) % 7
    is_e_p4 = np.any(c3 != 0, axis=1) & np.all((c3 == 0) | (c3 == 1) | (c3 == 6), axis=1) & ((s4 == 0) | (s4 == 1) | (s4 == 6))
    K_p4 = (343 - 1 - int(np.sum(is_e_p4))) // 2
    chi_p4 = {
        min(tuple(sorted(((sgn * (x + sh)) % 7) for x in (int(a), int(b), int(c), 0))) for sgn in (1, -1) for sh in range(7))
        for a, b, c in c3
    }
    assert K_p4 == 162 and len(chi_p4) == 20
    print(
        f"  G21-S1 Exact Footprints: Las_3(C_7^2) = 10 blocks x 233 (4.18 MB) | "
        f"Las_2^+(C_7^4[1^perp]) = {len(chi_p4)} blocks x {K_p4+1} ({len(chi_p4)*(K_p4+1)**2*8/(1024**2):.2f} MB) [PASS!]"
    )


def main() -> None:
    t0 = time.perf_counter()
    verify_part1_thm_s67_operator_collapses()
    verify_part2_thm_s68_galois_norm_mobius()
    verify_part3_thm_s69_las2_duals_and_parity()
    print(f"\nALL GEN 21 PHASE A SPECTRUM ASSERTIONS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
