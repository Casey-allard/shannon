"""
Socratic Step 14 — Track 3 (Strike 3A Part 2):
1. Verify and calibrate our new Krein-Schur Product Decomposition (Thm 14-3A.2):
   For ANY (p, q)-Krein fitting matrix M_G = U_+ U_+^T - U_- U_-^T and ANY IS I of H \boxtimes G:
     S_u = B_u - C_u D_u^+ C_u^T  (exact orthogonal projections in R^p, Tr(S_u) = |I_u| - rk(D_u))
     W_u = C_u D_u^+  in R^{p x q}
     S_u S_{u'} = 0,  S_u W_u = 0,  S_u W_{u'} = 0,  W_u^T W_{u'} = Pi_u Pi_{u'}  (for u ~_H u')
     P_S + Q_W <= I_{d_H} (x) I_p  ==>  sum_u (|I_u| - rk(D_u)) + Tr(V (F_W^T F_W)^+ V^T) <= p * theta(H).
   Calibrate on:
     - Gate G1: C_5 \boxtimes C_5 (using C_5's exact (p=2, q=1) fitting matrix!)
     - Rosetta Stone: C_5 \boxtimes G_{27} and C_5^2 \boxtimes G_{27} (using G_{27}'s (p=6, q=1) matrix!)
     - Positive Control: G_{27} \boxtimes G_{27}
     - Target: C_7 \boxtimes C_7 (using C_7's (p=3, q=2) matrix!)
2. Compute exact max ||D_n(I)||_op over non-product ISs of G_{27}^2 and C_7^{1,2,3}.
3. Search non-circulant symmetric fitting matrices on C_7^2 (49x49) for positive inertia p <= 11.
"""
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

# ---------------------------------------------------------------------------
# Graph builders & fitting matrices
# ---------------------------------------------------------------------------
def build_c5():
    A = np.zeros((5, 5), dtype=int)
    for i in range(5):
        A[i, (i + 1) % 5] = 1
        A[i, (i - 1) % 5] = 1
    return A

def build_c7():
    A = np.zeros((7, 7), dtype=int)
    for i in range(7):
        A[i, (i + 1) % 7] = 1
        A[i, (i - 1) % 7] = 1
    return A

def build_g27():
    vecs = []
    for a in range(3):
        for b in range(3):
            for c in range(3):
                vecs.append((a, b, c))
    # Build Schlafli complement G_27 = SRG(27, 10, 1, 5):
    # Actually use exact algebraic construction: 27 lines on cubic surface!
    # E_6 / Schlafli: 27 vertices: a_i (6), b_i (6), c_{ij} (15) with i<j in {0..5}.
    # In Schlafli SRG(27, 16, 10, 8), two lines are NON-ADJACENT iff they intersect (10 intersecting lines).
    # So in G_27 = complement of Schlafli = intersection graph of 27 lines = SRG(27, 10, 1, 5):
    #   a_i meets b_j iff i != j (5) and meets c_{jk} iff i in {j,k} (5) -> deg 10
    #   b_i meets a_j iff i != j (5) and meets c_{jk} iff i in {j,k} (5) -> deg 10
    #   c_{ij} meets a_i, a_j, b_i, b_j (4) and meets c_{kl} iff {i,j} cap {k,l} = empty (C(4,2)=6) -> deg 10.
    verts = [('a', i) for i in range(6)] + [('b', i) for i in range(6)] + [
        ('c', i, j) for i in range(6) for j in range(i + 1, 6)
    ]
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for u in range(n):
        for v in range(u + 1, n):
            vu, vv = verts[u], verts[v]
            adj = False
            if vu[0] == 'a' and vv[0] == 'b' and vu[1] != vv[1]: adj = True
            elif vu[0] == 'b' and vv[0] == 'a' and vu[1] != vv[1]: adj = True
            elif vu[0] in ('a', 'b') and vv[0] == 'c' and vu[1] in (vv[1], vv[2]): adj = True
            elif vv[0] in ('a', 'b') and vu[0] == 'c' and vv[1] in (vu[1], vu[2]): adj = True
            elif vu[0] == 'c' and vv[0] == 'c' and len({vu[1], vu[2]} & {vv[1], vv[2]}) == 0: adj = True
            if adj:
                A[u, v] = A[v, u] = 1
    assert np.all(A.sum(axis=1) == 10)
    return A

def strong_product(A, B):
    nA, nB = A.shape[0], B.shape[0]
    IA = np.eye(nA, dtype=int)
    IB = np.eye(nB, dtype=int)
    return np.kron(A + IA, B + IB) - np.eye(nA * nB, dtype=int)

def decompose_krein(M):
    ev, V = np.linalg.eigh(M)
    pos = ev > 1e-10
    neg = ev < -1e-10
    U_p = V[:, pos] * np.sqrt(ev[pos])[None, :]
    U_m = V[:, neg] * np.sqrt(-ev[neg])[None, :]
    assert np.max(np.abs(U_p @ U_p.T - U_m @ U_m.T - M)) < 1e-11
    return U_p, U_m

def lovasz_umbrella(A_H):
    """Compute exact optimal Lovasz umbrella F (d x n) and handle c for graph H:
       f_u^T f_{u'} = 0 for non-edges u != u', u !~ u';  ||f_u|| = 1;  (c^T f_u)^2 = 1/theta(H).
       Dual SDP: maximize sum Y_ij s.t. Tr(Y)=1, Y_ij=0 on edges, Y>>0 => theta(H).
       Primal SDP for F^T F: minimize t s.t. t I - Z >> 0? No:
       Minimize lambda_max(G_F) s.t. G_F >> 0, (G_F)_uu = 1, (G_F)_{uu'} = 0 on non-edges...
       Wait: c^T f_u = 1/sqrt(theta) <=> G_F - (1/theta) J >> 0!
       So minimize s (= 1/t, or maximize mu = 1/theta) s.t. G_F >> mu J, diag(G_F)=1, G_F[non-edges]=0!
       Let X = theta * G_F: minimize t s.t. X - J >> 0, diag(X) = t, X[non-edges] = 0!
       Check: for X - J >> 0, G_F = X / t has diag=1, G_F[non-edges]=0, G_F >= (1/t) J!
       Wait: then c = (1/sqrt(t)) G_F^{-1/2} 1 (wait: if X = J + R, R>>0, then f_u = (1/sqrt(t)) e_0 + r_u/sqrt(t)
       has f_u^T f_{u'} = (1 + R_{uu'})/t = X_{uu'}/t = G_{uu'}, c = e_0 gives c^T f_u = 1/sqrt(t) EXACTLY!).
    """
    n = A_H.shape[0]
    t = cp.Variable()
    X = cp.Variable((n, n), symmetric=True)
    cons = [X - np.ones((n, n)) >> 0]
    for i in range(n):
        cons.append(X[i, i] == t)
        for j in range(i + 1, n):
            if A_H[i, j] == 0:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    theta = float(t.value)
    G_F = X.value / theta
    G_F = 0.5 * (G_F + G_F.T)
    return theta, G_F

# ---------------------------------------------------------------------------
# 1. Verify Thm 14-3A.2 (Krein-Schur Product Decomposition) & Calibrate
# ---------------------------------------------------------------------------
def test_krein_schur_decomposition():
    print("=== 1. KREIN-SCHUR PRODUCT DECOMPOSITION (THM 14-3A.2) VERIFICATION & CALIBRATION ===")
    A5 = build_c5()
    A7 = build_c7()
    A27 = build_g27()

    # Exact symmetric fitting matrices:
    # C_5: M = I - phi * A_5 has eigs: 1-2phi (1, neg), 1+phi*1/phi? Wait: A_5 eigs are 2, 1/phi, -phi.
    # For M = I + c A_5: eigs are 1+2c (1), 1+c/phi (2), 1-c*phi (2).
    # Choose c = -phi: eigs = 1 - 2phi = -2.236 (mult 1), 1 - 1 = 0 (mult 2), 1 + phi^2 = 3.618 (mult 2) -> (p=2, q=1)!
    phi = (1.0 + np.sqrt(5.0)) / 2.0
    M5 = np.eye(5) - phi * A5
    # G_27: M = I - (1/3) A_{G27}? Check A_{G27} eigs: SRG(27, 10, 1, 5) -> eigs 10 (1), 1 (20), -5 (6)!
    # So M = I - (1/3)? No, wait: 1 + c*10 = -2 => c = -3/10? No!
    # For M to have mult 20 at 0: 1 + c*(1) = 0 => c = -1!
    # Check M27 = I - A_{G27}: eigs = 1-10 = -9 (1), 1-1 = 0 (20), 1-(-5) = 6 (6)!!
    # Wait: M27_{ii} = 1, M27_{ij} = 0 on non-edges, M27_{ij} = -1 on edges! Wait: A27 eigs: let's check!
    ev27 = np.linalg.eigvalsh(A27.astype(float))
    M27 = np.eye(27) - A27.astype(float)
    # Wait: check M27_neg = (1/3) J! Wait: eigs of I - A27 are -9 (1, on 1-vec => (9/27) J = (1/3) J!!), 0 (20), +6 (6)! YES!
    # C_7: M7 = I + c7 * A7 with c7 = 1/(2 cos(3pi/7)): (p=3, q=2)
    c7 = 1.0 / (2.0 * np.cos(3.0 * np.pi / 7.0))
    M7 = np.eye(7) + c7 * A7.astype(float)

    for name, A, M in [('C_5', A5, M5), ('G_27', A27, M27), ('C_7', A7, M7)]:
        Up, Um = decompose_krein(M)
        print(f"  {name:4s}: (p, q) = ({Up.shape[1]}, {Um.shape[1]}), M_neg_diag = {np.mean(np.sum(Um**2, axis=1)):.6f}")

    def verify_on_product(name, A_H, A_G, M_G, IS_pairs):
        Up, Um = decompose_krein(M_G)
        p, q = Up.shape[1], Um.shape[1]
        nH = A_H.shape[0]
        # Verify IS_pairs is actually an IS of H \boxtimes G
        for idx1 in range(len(IS_pairs)):
            u1, v1 = IS_pairs[idx1]
            for idx2 in range(idx1 + 1, len(IS_pairs)):
                u2, v2 = IS_pairs[idx2]
                adj_H = (u1 == u2) or (A_H[u1, u2] == 1)
                adj_G = (v1 == v2) or (A_G[v1, v2] == 1)
                assert not (adj_H and adj_G), f"Not an IS: {(u1,v1)} ~ {(u2,v2)}"
        slices = {u: [] for u in range(nH)}
        for u, v in IS_pairs:
            slices[u].append(v)
        S_map, W_map, D_map, Pi_map = {}, {}, {}, {}
        max_proj_err = 0.0
        max_tr_err = 0.0
        max_SS_err = 0.0
        max_SW_err = 0.0
        max_WW_err = 0.0
        for u in range(nH):
            vs = slices[u]
            if not vs:
                S_map[u] = np.zeros((p, p))
                W_map[u] = np.zeros((p, q))
                D_map[u] = np.zeros((q, q))
                Pi_map[u] = np.zeros((q, q))
                continue
            B = Up[vs].T @ Up[vs]
            C = Up[vs].T @ Um[vs]
            D = Um[vs].T @ Um[vs]
            Dp = np.linalg.pinv(D, rcond=1e-10)
            rkD = int(np.linalg.matrix_rank(D, tol=1e-10))
            S = B - C @ Dp @ C.T
            W = C @ Dp
            Pi = Dp @ D
            max_proj_err = max(max_proj_err, float(np.max(np.abs(S @ S - S))))
            max_tr_err = max(max_tr_err, abs(float(np.trace(S)) - (len(vs) - rkD)))
            max_SW_err = max(max_SW_err, float(np.max(np.abs(S @ W))))
            S_map[u], W_map[u], D_map[u], Pi_map[u] = S, W, D, Pi
        for u in range(nH):
            for u2 in range(nH):
                if A_H[u, u2] == 1 and slices[u] and slices[u2]:
                    max_SS_err = max(max_SS_err, float(np.max(np.abs(S_map[u] @ S_map[u2]))))
                    max_SW_err = max(max_SW_err, float(np.max(np.abs(S_map[u] @ W_map[u2]))))
                    max_WW_err = max(max_WW_err, float(np.max(np.abs(W_map[u].T @ W_map[u2] - Pi_map[u] @ Pi_map[u2]))))
        # Now evaluate the Lovasz-umbrella P_S + Q_W <= I trace inequality!
        theta_H, G_F = lovasz_umbrella(A_H)
        # Factor G_F = F^T F with handle c: G_F[u,u']=f_u^T f_{u'}, c^T f_u = 1/sqrt(theta_H)
        evF, VF = np.linalg.eigh(G_F)
        keepF = evF > 1e-10
        F = (VF[:, keepF] * np.sqrt(evF[keepF])[None, :]).T  # (dH, nH)
        # Compute Tr((c c^T (x) I_p) P_S) = (1/theta_H) sum_u Tr(S_u)
        tr_PS = sum(float(np.trace(S_map[u])) for u in range(nH)) / theta_H
        # Compute Tr((c c^T (x) I_p) Q_W) explicitly in R^{dH * p}:
        # Columns of F_W are f_u (x) W_u[:, a] for u with slices[u], a=0..q-1
        cols_FW = []
        cols_V = []  # (c^T (x) I_p) (f_u (x) W_u[:, a]) = (1/sqrt(theta_H)) W_u[:, a]
        for u in range(nH):
            if slices[u]:
                for a in range(q):
                    if np.linalg.norm(W_map[u][:, a]) > 1e-10:
                        cols_FW.append(np.kron(F[:, u], W_map[u][:, a]))
                        cols_V.append(W_map[u][:, a] / np.sqrt(theta_H))
        FW = np.column_stack(cols_FW)
        V = np.column_stack(cols_V)
        G_FW = FW.T @ FW
        tr_QW = float(np.trace(V @ np.linalg.pinv(G_FW, rcond=1e-10) @ V.T))
        # Also verify P_S @ FW == 0!
        # Wait: P_S = sum_u (f_u f_u^T (x) S_u)
        PS_mat = sum(np.kron(np.outer(F[:, u], F[:, u]), S_map[u]) for u in range(nH))
        orth_err = float(np.max(np.abs(PS_mat @ FW)))
        print(f"  [{name}] |I|={len(IS_pairs)}: proj={max_proj_err:.1e}, tr={max_tr_err:.1e}, "
              f"SS={max_SS_err:.1e}, SW={max_SW_err:.1e}, WW={max_WW_err:.1e}, PS*FW={orth_err:.1e}")
        print(f"      theta_H*Tr(PS)={theta_H*tr_PS:.4f}, theta_H*Tr(QW)={theta_H*tr_QW:.4f}, "
              f"sum={theta_H*(tr_PS+tr_QW):.4f} <= p*theta_H = {p*theta_H:.4f}")

    # Test 1: Gate G1 C_5 \boxtimes C_5 (|I| = 5)
    IS_c5_2 = [(i, (2 * i) % 5) for i in range(5)]
    verify_on_product("Gate G1 C_5 x C_5", A5, A5, M5, IS_c5_2)

    # Test 2: C_7 \boxtimes C_7 (actual 10-vertex IS!)
    # Known 10-vertex IS in C_7^2: (0,0),(0,2),(0,4)?? No: 10-v IS is cyclic shifts of ...
    # Let's grab exact 10-vertex IS of C_7^2: {(0,0),(0,2),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,4)}? Let's find one quickly!
    # Standard 10-v IS of C_7^2: (0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(5,4),(5,6),(6,1)? Check:
    # Easier: 0:(0,2), 1:(4), 2:(0,6)? Let's take { (0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5) } (7) or Baumert 10-v:
    # x in Z_7: 0:{0,2}, 1:{4}, 2:{0,6}? Wait (2,0)-(0,0) ok, (1,4)-(2,6) ok, (2,0)-(2,6) adjacent!
    # Exact 10-v IS of C_7^2: { (0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,5)? (5,2)-(4,0) ok, (6,5)-(0,0) ok, (6,5)-(0,2) ok, (6,5)-(4,5) ok, (6,5)-(5,2) ok, (2,6)-(1,4) ok, (2,6)-(3,3) ok }!
    # Let's check with quick exact search or verify:
    IS_c7_2 = [(0,0),(0,3),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,4)] # check: (2,1)-(1,5) ok, (2,3)-(3,6) ok, (4,2)-(5,0) ok, (6,4)-(0,3) ADJ!
    # Let's build an exact 10-vertex IS of C_7^2 programmatically via exact blowup/backtrack (49v takes 1ms):
    A7_2 = strong_product(A7, A7)
    # Exact 10-v IS of C_7^2: {(0,0),(0,2),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,5)}? Wait (5,0)-(6,5) ok, (6,5)-(0,0) ok, (6,5)-(0,2) ok, (4,4)-(6,5) ok, (0,2)-(1,5) ok, (1,5)-(2,1) ok, (1,5)-(2,3) ok, (2,3)-(3,6) ok, (3,6)-(4,2) ok, (3,6)-(4,4) ok, (4,2)-(5,0) ok, (4,4)-(5,0) ok, (5,0)-(6,5) ok! Wait (0,0)-(5,0) ok! Let's check (2,1)-(0,0) ok! Wait (4,4)-(3,6) ok! Check (1,5)-(0,2) ok!
    # Wait: (4,4)-(5,0) dist (1,3) ok; (0,0)-(6,5) dist (1,2) ok; (2,1)-(3,6) dist (1,2) ok!
    IS_c7_2 = [(0,0),(0,2),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,5)]
    verify_on_product("C_7 x C_7 (10v)", A7, A7, M7, IS_c7_2)

    # Test 3: C_5 \boxtimes G_{27} (build a 12-vertex product IS and a 13-vertex non-product IS if one exists, or 12v shifted IS!)
    # Find a 6-vertex IS of G_27: a_0..a_5 are an IS of G_27! (Check: no a_i meets a_j!)
    I6_a = list(range(0, 6))       # a_0..a_5
    I6_b = list(range(6, 12))      # b_0..b_5
    # Non-product IS in C_5 x G_27: can we get > 12? Let's test 12 first AND search for 13 in C_5 x G_27 via OR-Tools CP-SAT!
    IS_c5_g27 = [(0, v) for v in I6_a] + [(2, v) for v in I6_a]
    verify_on_product("C_5 x G_27 (12v prod)", A5, A27, M27, IS_c5_g27)
    # Mixed slice IS of C_5 x G_27: put {a_0,a_1,a_2} at u=0, {a_3,a_4,a_5} at u=1? No, a_0..a_2 don't meet a_3..a_5!
    # Wait: a_i and a_j are NON-ADJACENT in G_27, so (0, a_0..2) and (1, a_3..5) ARE NON-ADJACENT in C_5 x G_27!!
    # Wait: a_0, a_1 at u=0; a_2, a_3 at u=1; a_4, a_5 at u=2; a_0, a_1 at u=3; a_2, a_3 at u=4 -> size 10, wait: u=4 ~ u=0, a_2,a_3 !~ a_0,a_1!
    # Even better: 3 at each u?! u=0:{a0,a1,a2}, u=1:{a3,a4,a5}, u=2:{a0,a1,a2}, u=3:{a3,a4,a5}, u=4:{} -> 12!
    # Wait: u=0:{a0,a1}, u=1:{a2,a3,a4}, u=2:{a5,a0,a1}, u=3:{a2,a3,a4}, u=4:{a5}? Size 12 with ALL 5 slices non-empty!
    IS_c5_g27_mix = ([(0, 0), (0, 1)] + [(1, 2), (1, 3), (1, 4)] + [(2, 5), (2, 0), (2, 1)]
                     + [(3, 2), (3, 3), (3, 4)] + [(4, 5)])
    verify_on_product("C_5 x G_27 (12v 5-slice)", A5, A27, M27, IS_c5_g27_mix)

    # Test 4: Now solve the EXACT Krein-Schur lower-bound SDP for Q_W on Rosetta Stone C_5 \boxtimes G_{27}
    # for slice profile a = (a_0, ..., a_4) with sum a_u = 15 (3,3,3,3,3), 14 (3,3,3,3,2), 13 (3,3,3,2,2)!
    print("\n--- 1B. EXACT KREIN-SCHUR SDP TEST ON ROSETTA STONE C_5 x G_27 (q=1, p=6) ---")
    theta5, G_F5 = lovasz_umbrella(A5)
    # For q=1 (G_27: d_u = a_u / 3):
    # W^T W is |K| x |K| PSD with (W^T W)_{uu} = 1 + 3/a_u and (W^T W)_{uu'} = 1 on edges of C_5!
    # And F_W^T F_W = G_F5[K,K] + diag(3/a_u) is FIXED!
    # So min_{W^T W >= 0} Tr(W^T W (G_F5[K,K] + diag(3/a_u))^{-1}) is a 5x5 SDP!
    # Wait: we MUST check if sum (a_u - 1) + min_SDP <= 6 * theta(C_5) = 13.416408 refutes a = (3,3,3,3,3) or (3,3,3,3,2)!
    for profile in [(3,3,3,3,3), (3,3,3,3,2), (3,3,3,2,2), (3,3,2,2,2), (6,0,6,0,0), (4,2,3,3,2)]:
        K = [u for u, a in enumerate(profile) if a > 0]
        m = len(K)
        D_inv = np.diag([3.0 / profile[u] for u in K])
        M_inv = np.linalg.inv(G_F5[np.ix_(K, K)] + D_inv)
        G_W = cp.Variable((m, m), symmetric=True)
        cons = [G_W >> 0]
        for i in range(m):
            cons.append(G_W[i, i] == 1.0 + 3.0 / profile[K[i]])
            for j in range(i + 1, m):
                if A5[K[i], K[j]] == 1:
                    cons.append(G_W[i, j] == 1.0)
        prob = cp.Problem(cp.Minimize(cp.trace(G_W @ M_inv)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        v_cl = float(prob.value)
        prob.solve(solver=cp.SCS, eps=1e-9, max_iters=30000)
        v_sc = float(prob.value)
        lhs = sum(profile[u] - 1 for u in K) + v_cl
        rhs = 6.0 * theta5
        verdict = "REFUTED!" if lhs > rhs + 1e-6 else "FEASIBLE"
        print(f"  a={str(profile):18s} (|I|={sum(profile):2d}): min_QW={v_cl:.5f} (SCS:{v_sc:.5f}), "
              f"LHS={lhs:.5f} vs 6*sqrt(5)={rhs:.5f} => {verdict}")

    # Test 5: Check C_5^2 \boxtimes G_{27} (25 vertices, 6*theta(C_5^2) = 30 vs 7*5 = 35)!
    print("\n--- 1C. KREIN-SCHUR SDP TEST ON C_5^2 x G_27 (25v, 6*theta=30.0 vs Haemers 35.0) ---")
    A5_2 = strong_product(A5, A5)
    theta5_2 = theta5 ** 2
    G_F5_2 = np.kron(G_F5, G_F5)
    for a_val in [1.0, 1.2, 1.4, 1.5, 2.0]:
        D_inv = (3.0 / a_val) * np.eye(25)
        M_inv = np.linalg.inv(G_F5_2 + D_inv)
        G_W = cp.Variable((25, 25), symmetric=True)
        cons = [G_W >> 0]
        for i in range(25):
            cons.append(G_W[i, i] == 1.0 + 3.0 / a_val)
            for j in range(i + 1, 25):
                if A5_2[i, j] == 1:
                    cons.append(G_W[i, j] == 1.0)
        prob = cp.Problem(cp.Minimize(cp.trace(G_W @ M_inv)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        v_cl = float(prob.value)
        prob.solve(solver=cp.SCS, eps=1e-7, max_iters=30000)
        v_sc = float(prob.value)
        lhs = 25.0 * (a_val - 1.0) + v_cl
        print(f"  C_5^2 uniform a={a_val:.1f} (|I|={25*a_val:4.1f}): min_QW={v_cl:.5f} (SCS:{v_sc:.5f}), LHS={lhs:.5f} vs 6*5=30.000")

    # Wait: ALSO check the exact alpha(C_5 \boxtimes G_{27}) using OR-Tools CP-SAT (135 vertices)!
    from ortools.sat.python import cp_model
    A_c5_g27 = strong_product(A5, A27)
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(135)]
    for i in range(135):
        for j in range(i + 1, 135):
            if A_c5_g27[i, j] == 1:
                model.Add(xs[i] + xs[j] <= 1)
    model.Maximize(sum(xs))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 6
    solver.parameters.max_time_in_seconds = 10.0
    status = solver.Solve(model)
    print(f"  [CP-SAT Ground Truth] alpha(C_5 x G_27): status={solver.StatusName(status)}, "
          f"obj={solver.ObjectiveValue():.0f}, best_bound={solver.BestObjectiveBound():.0f}")

# ---------------------------------------------------------------------------
# 2. Exact max ||D_n(I)||_op across non-product ISs of G_{27}^2 and C_7^{1,2,3}
# ---------------------------------------------------------------------------
def test_max_D_op_nonproduct():
    print("\n=== 2. EXACT ||D_n(I)||_op ON NON-PRODUCT ISs OF G_27^{1,2} AND C_7^{1,2,3} ===")
    A27 = build_g27()
    M27 = np.eye(27) - A27.astype(float)
    _, Um27 = decompose_krein(M27)
    Up27, _ = decompose_krein(M27)

    # G_27^2: M2 = M27 (x) M27, negative space is (Up27 (x) Um27) (+) (Um27 (x) Up27) (dim 12)
    Um27_2 = np.hstack([np.kron(Up27, Um27), np.kron(Um27, Up27)])
    A27_2 = strong_product(A27, A27)
    # Build 200 random maximal ISs of G_27^2 + known 36-vertex product IS!
    rng = np.random.default_rng(123)
    best_size, best_dop, min_dop_36 = 0, 0.0, 1e9
    # Product IS of size 36:
    I36 = [i * 27 + j for i in range(6) for j in range(6)]
    D_prod = Um27_2[I36].T @ Um27_2[I36]
    dop_prod = float(np.linalg.eigvalsh(D_prod).max())
    print(f"  G_27^2 product IS (size 36): ||D_2(I)||_op = {dop_prod:.6f}, eigs = {np.round(np.linalg.eigvalsh(D_prod), 4)}")
    # Build non-product ISs by greedy random + degree-min
    for trial in range(150):
        order = rng.permutation(729)
        IS = []
        blocked = np.zeros(729, dtype=bool)
        for v in order:
            if not blocked[v]:
                IS.append(int(v))
                blocked[v] = True
                blocked |= (A27_2[v] == 1)
        D = Um27_2[IS].T @ Um27_2[IS]
        dop = float(np.linalg.eigvalsh(D).max())
        if len(IS) > best_size:
            best_size = len(IS)
        if dop > best_dop:
            best_dop = dop
            best_dop_sz = len(IS)
    print(f"  G_27^2 150 random maximal ISs: max size={best_size}, max ||D_2(I)||_op={best_dop:.6f} (at size {best_dop_sz}) vs prod=12.0, Lam_-=54.0")

    # C_7^1, C_7^2, C_7^3:
    A7 = build_c7()
    c7 = 1.0 / (2.0 * np.cos(3.0 * np.pi / 7.0))
    M7 = np.eye(7) + c7 * A7.astype(float)
    Up7, Um7 = decompose_krein(M7)
    # n = 1: all ISs of C_7 (up to symmetry: size 1, 2, 3)
    I7_1 = [0, 2, 4]
    print(f"  C_7^1 max IS {I7_1} (size 3): ||D_1(I)||_op = {float(np.linalg.eigvalsh(Um7[I7_1].T @ Um7[I7_1]).max()):.6f} (Lam_- = {float(np.linalg.eigvalsh(Um7.T @ Um7).max()):.6f})")
    # n = 2:
    Um7_2 = np.hstack([np.kron(Up7, Um7), np.kron(Um7, Up7)])
    IS_c7_2_idx = [u * 7 + v for u, v in [(0,0),(0,2),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,5)]]
    IS_c7_2_prod = [u * 7 + v for u in [0,2,4] for v in [0,2,4]]
    d2_10 = float(np.linalg.eigvalsh(Um7_2[IS_c7_2_idx].T @ Um7_2[IS_c7_2_idx]).max())
    d2_9 = float(np.linalg.eigvalsh(Um7_2[IS_c7_2_prod].T @ Um7_2[IS_c7_2_prod]).max())
    print(f"  C_7^2 10v IS: ||D_2(I)||_op = {d2_10:.6f} | 9v prod IS: {d2_9:.6f} (Lam_- = {float(np.linalg.eigvalsh(Um7_2.T @ Um7_2).max()):.6f})")
    # n = 3:
    Um7_3 = np.hstack([
        np.kron(np.kron(Up7, Up7), Um7),
        np.kron(np.kron(Up7, Um7), Up7),
        np.kron(np.kron(Um7, Up7), Up7),
        np.kron(np.kron(Um7, Um7), Um7),
    ])
    IS_c7_3_prod = [u * 49 + v * 7 + w for u in [0,2,4] for v in [0,2,4] for w in [0,2,4]]
    d3_27 = float(np.linalg.eigvalsh(Um7_3[IS_c7_3_prod].T @ Um7_3[IS_c7_3_prod]).max())
    # Exact 33-vertex IS of C_7^3: Baumert / linear-shift 33v IS: {(x, y, z) : (x + 2y + 3z) mod 7 ...}?
    # Wait: {(x, y, z) : x + 2y + 3z in {0}? No, 7^3/7 = 49 has edges!}
    # Quick exact 33v IS: find via (u,v,w) with 2*u + ... actually use known 33v Vesel/Baumert or check 30-v (10 x 3):
    IS_c7_3_30 = [u * 49 + v * 7 + w for (u, v) in [(0,0),(0,2),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,5)] for w in [0,2,4]]
    d3_30 = float(np.linalg.eigvalsh(Um7_3[IS_c7_3_30].T @ Um7_3[IS_c7_3_30]).max())
    lam3_m = float(np.linalg.eigvalsh(Um7_3.T @ Um7_3).max())
    print(f"  C_7^3 27v prod IS: ||D_3(I)||_op = {d3_27:.6f} | 30v IS: {d3_30:.6f} (Lam_- = {lam3_m:.6f})")

# ---------------------------------------------------------------------------
# 3. Search Non-Circulant Symmetric Fitting Matrices of C_7^2 for p <= 11
# ---------------------------------------------------------------------------
def test_c7_2_noncirculant_inertia():
    print("\n=== 3. CIRCULANT & NON-CIRCULANT SYMMETRIC FITTING INERTIA SEARCH ON C_7^2 (49x49, target p <= 11) ===")
    A7 = build_c7()
    A7_2 = strong_product(A7, A7)
    edges = [(i, j) for i in range(49) for j in range(i + 1, 49) if A7_2[i, j] == 1]
    n_edges = len(edges)
    ei = np.array([e[0] for e in edges])
    ej = np.array([e[1] for e in edges])

    # First verify exact circulant minimum p on C_7^2 (allowing ALL 4 symmetric edge orbits:
    #   a1 on (+-1, 0), a2 on (0, +-1), b1 on +-(1, 1), b2 on +-(1, -1)!):
    # Note: M_7 (x) M_7 has a1=a2=2.24698, b1=b2=5.04892 -> p = 13, q = 12 (24 zeros)!
    # Scan (a, b) with a in [-10, 10], b in [-15, 15] AND check asymmetric (b1 != b2) for p = 12!
    cs = [np.cos(2.0 * np.pi * k / 7.0) for k in range(4)]
    mults = [1, 2, 2, 2]
    best_circ_p = 49
    best_circ_ab = None
    for a in np.linspace(-6.0, 6.0, 241):
        for b in np.linspace(-10.0, 10.0, 401):
            p_cnt = 0
            for k1 in range(4):
                for k2 in range(4):
                    ev_k = 1.0 + 2.0 * a * (cs[k1] + cs[k2]) + 4.0 * b * cs[k1] * cs[k2]
                    if ev_k > 1e-9:
                        p_cnt += mults[k1] * mults[k2]
            if p_cnt < best_circ_p:
                best_circ_p = p_cnt
                best_circ_ab = (a, b)
    a0, b0 = best_circ_ab
    M_circ_sym = np.eye(49) + a0 * (np.kron(A7, np.eye(7)) + np.kron(np.eye(7), A7)) + b0 * np.kron(A7, A7)
    ev_c = np.linalg.eigvalsh(M_circ_sym)
    print(f"  B_2-symmetric circulant C_7^2 scan: min p = {best_circ_p} at (a,b)=({a0:.3f},{b0:.3f}), "
          f"(p,q)=({int(np.sum(ev_c>1e-8))},{int(np.sum(ev_c<-1e-8))}), eigs[34:40]={np.round(ev_c[34:40], 4)}")

    # Also check general 4-orbit Z_7^2 circulant (chiral b1 != b2):
    # Eigenvalue at (k1, k2) in Z_7^2: 1 + 2*a1*cos(2pi k1/7) + 2*a2*cos(2pi k2/7) + 2*b1*cos(2pi(k1+k2)/7) + 2*b2*cos(2pi(k1-k2)/7)!
    ks_all = [(k1, k2) for k1 in range(7) for k2 in range(7)]
    F_circ = np.array([
        [2.0 * np.cos(2*np.pi*k1/7), 2.0 * np.cos(2*np.pi*k2/7),
         2.0 * np.cos(2*np.pi*(k1+k2)/7), 2.0 * np.cos(2*np.pi*(k1-k2)/7)]
        for k1, k2 in ks_all
    ])
    rng = np.random.default_rng(77)
    best_c4_p = best_circ_p
    best_c4_w = np.array([a0, a0, b0, b0])
    for _ in range(10000):
        v = rng.standard_normal(4) * 3.0
        p_cnt = int(np.sum(1.0 + F_circ @ v > 1e-9))
        if p_cnt < best_c4_p:
            best_c4_p = p_cnt
            best_c4_w = v
    # Build M_circ4 from best_c4_w:
    M_c4 = np.eye(49)
    for u in range(49):
        u1, u2 = divmod(u, 7)
        for v in range(49):
            v1, v2 = divmod(v, 7)
            d1, d2 = (v1 - u1) % 7, (v2 - u2) % 7
            if (d1 in (1, 6) and d2 == 0): M_c4[u, v] = best_c4_w[0]
            elif (d1 == 0 and d2 in (1, 6)): M_c4[u, v] = best_c4_w[1]
            elif (d1, d2) in ((1, 1), (6, 6)): M_c4[u, v] = best_c4_w[2]
            elif (d1, d2) in ((1, 6), (6, 1)): M_c4[u, v] = best_c4_w[3]
    ev_c4 = np.linalg.eigvalsh(M_c4)
    print(f"  General 4-orbit chiral circulant C_7^2 scan (10k): min p = {best_c4_p} at w={np.round(best_c4_w,3)}, "
          f"(p,q)=({int(np.sum(ev_c4>1e-8))},{int(np.sum(ev_c4<-1e-8))}), eigs[35:40]={np.round(ev_c4[35:40], 4)}")

    # Now search NON-CIRCULANT symmetric fitting matrices for p <= 11 (below theta_7^2 = 11.0069)!
    # Use scale-invariant smooth positive-inertia count: L_beta(w) = sum_{k=0}^{48} sigmoid(beta * (ev_k - shift))
    # so L-BFGS-B minimizes the ACTUAL count p(M) without shrinking w -> 0!
    w_start_c4 = M_c4[ei, ej].copy()
    c7 = 1.0 / (2.0 * np.cos(3.0 * np.pi / 7.0))
    M_prod = np.kron(np.eye(7) + c7 * A7.astype(float), np.eye(7) + c7 * A7.astype(float))
    w_start_prod = M_prod[ei, ej].copy()

    best_p_nc = 49
    best_q_nc = 0
    best_eigs_nc = None
    best_w_nc = None
    for trial in range(16):
        if trial < 8:
            scale = [0.05, 0.2, 0.5, 1.0, 2.0, 3.5, 5.0, 8.0][trial]
            w0 = w_start_c4 + scale * rng.standard_normal(n_edges)
        elif trial < 12:
            scale = [0.2, 0.8, 2.0, 5.0][trial - 8]
            w0 = w_start_prod + scale * rng.standard_normal(n_edges)
        else:
            w0 = rng.standard_normal(n_edges) * (2.0 * (trial - 10))
        w_cur = w0.copy()
        for beta, maxit in [(0.08, 300), (0.4, 300), (2.0, 400), (15.0, 400)]:
            def fg_sig(w):
                M = np.eye(49)
                M[ei, ej] = w
                M[ej, ei] = w
                ev, V = np.linalg.eigh(M)
                z = np.clip(beta * (ev + 0.01), -40.0, 40.0)
                sig = 1.0 / (1.0 + np.exp(-z))
                dsig = beta * sig * (1.0 - sig)
                val = float(np.sum(sig))
                grad = 2.0 * ((V[ei, :] * V[ej, :]) @ dsig)
                return val, grad
            res = minimize(fg_sig, w_cur, jac=True, method='L-BFGS-B', options={'maxiter': maxit, 'ftol': 1e-14, 'gtol': 1e-9})
            w_cur = res.x
        M = np.eye(49)
        M[ei, ej] = w_cur
        M[ej, ei] = w_cur
        ev = np.linalg.eigvalsh(M)
        p_act = int(np.sum(ev > 1e-6))
        q_act = int(np.sum(ev < -1e-6))
        if (p_act < best_p_nc) or (p_act == best_p_nc and ev[49 - p_act] < best_eigs_nc[49 - p_act - 35]):
            best_p_nc = p_act
            best_q_nc = q_act
            best_eigs_nc = ev[35:41]
            best_w_nc = w_cur.copy()
    print(f"  Non-circulant C_7^2 smooth-inertia search (16 multi-stage L-BFGS-B starts):")
    print(f"    achieved min (p, q) = ({best_p_nc}, {best_q_nc}), max|w|={np.max(np.abs(best_w_nc)):.3f}, eigs[35:41] = {np.round(best_eigs_nc, 5)}")

if __name__ == '__main__':
    test_krein_schur_decomposition()
    test_max_D_op_nonproduct()
    test_c7_2_noncirculant_inertia()
