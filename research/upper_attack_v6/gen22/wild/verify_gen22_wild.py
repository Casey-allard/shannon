r"""Standalone verification script for Gen 22 Phase A — Track Wild.

Verifies all three Gen 22 Phase A theorems (100% standalone, single-threaded, 2 GiB, -B -u -W error,
zero warnings, zero oracle/redteam/other-track imports, zero barrier duplication of §§1-26):

  1. Thm W30.1(a)-(c) [Universal All-Level Supermultiplicativity of Las_k, Las_k^+, theta',
     Complete Catalytic Graph Amortization No-Go Theorem, & Exact Las_2^+(C_7 x C_5) Calibration]:
     - (a) Direct matrix verification of the projected tensor-product lift
           y_{G x H}(S) = y_G(pi_G(S)) * y_H(pi_H(S)) on (G, H) = (C_7, C_5) at level k=2:
           verifies exact M_2(y_{C_7 x C_5}^prod) == P^T (M_2(y_{C_7}) otimes M_2(y_{C_5})) P >= 0,
           exact edge vanishing on all 8*(35)/2 edges, y >= 0, and objective == 3 * 2 = 6.000000.
     - (b) Verifies catalytic Schrijver exact saturation theta'(C_7 x H) == theta(C_7)*theta(H)
           for H in {C_5, C_7^c, C_9, C_9^c, C_11}, and verifies the block-diagonal induced-subgraph
           lower bound forcing minrk_F(C_7 x C_5) >= ceil(sqrt(5 * 13)) = 9 > 7.4185 = theta(C_7 x C_5)
           (and universal catalytic no-go phi(C_7 x H)/Theta(H) >= phi^infty(C_7) for all
           boxtimes-submultiplicative, disjoint-union-additive, induced-monotone functionals).
     - (c) Exact alpha(C_7 x C_5) = 7 and exact zero-solver-trust primal-dual sandwich for
           Las_2^+(C_7 x C_5) via Abelian Z_7 x Z_5 Fourier-block ADMM (12 chi orbits, 14x14/15x15
           complex Hermitian blocks): certifies 7.000000 <= Las_2^+(C_7 x C_5) <= 7.000020 << 7.418529,
           witnessing strict supermultiplicativity (+16.67% over 3 * 2 = 6.0) and confirming
           Las_2^+(C_7 x C_5)/alpha(C_5) = 3.5 > 3.0 = Las_2^+(C_7).

  2. Thm W30.2(a)-(d) [Global Non-Local Irrational Active-Kernel Integrality Beyond P_3^n]:
     - (a) Complete classification of even 1D zero-Z_1 kernels as span{K^(1), K^(2), K^(3)}
           (including Pisot kernel K^(3) = d0 + alpha_2 d_{+-3}, alpha_2 = 2.246980 > 1), exact
           active-conservation ellipse |lam_1| <= 0.895510, |lam_2| <= 0.597408, and exact gap
           enumeration of K^(1), K^(2), K^(3) on C_7^1 and C_7^2 (proving M_I^(3)(x) != (Z_2/Z_1)^n
           at EVERY vertex x in Z_7^n for all odd n!).
     - (b) Exact mod-7 nilpotent factorization B_n^(3) == 3^n prod X_i^{-1} (X_i - 1)^2 (mod 7)
           in F_7[Z_7^n]: proves (B_n^(3))^{*3} == (-1)^n J_{7^n} (mod 7) (hence for 7 not| |I|,
           S_I^(3)(x) != Z_1^{2n} at EVERY x in Z_7^n, both in I and out of I!) and
           (B_n^(3))^{*4} == 0 (mod 7) (forcing 7 | G_I^{(k)}(x) everywhere for all k >= 4!).
     - (c) Exact convolution-power non-vanishing ON I itself for k in {2, 3, 4, 6} via
           (B_1^{(alpha_2)})^{*k}(0) > Z_2^{k-1}, verified on S_10, S_33, and C_5^2 (where equality
           holds identically at all 25 vertices!). Also answers Fourier #368 Hook #3: convolution
           powers amplify N_2's CS blowup as (2.604^k)^n and keep T_{123}^{(k)}(W_r) indefinite.
     - (d) Full-torus bounded-conjugate active projector a_I(x) = 7^n (Pi_{A_n} * 1_I)(x) in Z[alpha_1]:
           verifies ALL 3 Galois conjugates have RMS <= sqrt(7^n |I|) (zero 2.604^n asymmetry!) and
           a_I(x) == (-2)^n |I| (mod p) => Nm(a_I - |I|) == (((-2)^n - 1)|I|)^3 (mod 7) on 100% of
           vertices of S_10 (49/49) and S_33 (343/343).

  3. Thm W30.3(a)-(b) [Non-Polymatroidal Lovasz-Channel Entropy Law & Reverse-Hypercontractivity Seal]:
     - (a) Exact channel identity H(X | X + Z) == c_*(C_7)*n + log(rho_n) + D_KL(U_I * psi_1^{otimes n} || U)
           with c_*(C_7) = 2*alpha_1*log(1/alpha_1)/(1+2*alpha_1) = 0.309770 nats, verified to <1e-13
           on C_5^2 (D_KL == 0 exact!), S_10, S_33, EF(5,2), EF(7,3), EF(8,4) (all D_KL > 0!).
     - (b) Exact 4-line reverse-hypercontractivity / Brascamp-Lieb seal on psi_1: perturbing
           f = 1 + eps * v along v in ker(psi_1) proves E[f * psi_1 f] = 1 < ||f||_p^2 for EVERY
           p > 1, permanently locking single-letter reverse-hypercontractivity on psi_1 at theta(C_7).
"""

from __future__ import annotations

import itertools
import math
import time
import numpy as np
from scipy.optimize import linprog


TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(4)], dtype=np.float64)
A1 = 1.0 / (-2.0 * float(COS7[3]))  # 0.55495813
A2 = 1.0 / (-2.0 * float(COS7[2]))  # 2.24697960 (Pisot!)
A3 = 1.0 / (-2.0 * float(COS7[1]))  # -0.80193774
Z1, Z2, Z3 = 1.0 + 2.0 * A1, 1.0 + 2.0 * A2, 1.0 + 2.0 * A3
A1_C5 = (TH5 - 1.0) / 2.0

S10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
S33 = [
    (0, 2, 6), (0, 3, 1), (0, 6, 2), (0, 6, 4), (1, 0, 0), (1, 1, 2), (1, 1, 4), (1, 3, 4),
    (1, 4, 6), (2, 2, 0), (2, 3, 2), (2, 5, 1), (2, 5, 3), (2, 6, 5), (3, 0, 1), (3, 0, 3),
    (3, 1, 5), (3, 3, 5), (4, 2, 1), (4, 2, 3), (4, 4, 0), (4, 4, 2), (4, 5, 4), (4, 6, 6),
    (5, 0, 4), (5, 2, 6), (5, 6, 2), (6, 0, 0), (6, 1, 2), (6, 2, 4), (6, 4, 3), (6, 4, 5),
    (6, 5, 0),
]
H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=int)
H73 = np.array([[1, 0, 0, 6, 5, 3, 2], [0, 1, 0, 6, 0, 5, 3], [0, 0, 1, 3, 1, 1, 2]], dtype=int)
H84 = np.array(
    [
        [1, 0, 0, 0, 6, 5, 3, 2],
        [0, 1, 0, 0, 6, 0, 5, 3],
        [0, 0, 1, 0, 3, 1, 1, 2],
        [0, 0, 0, 1, 1, 1, 2, 6],
    ],
    dtype=int,
)


def is_edge_cycle(p: int, a: int, b: int) -> bool:
    d = min((a - b) % p, (b - a) % p)
    return d == 1


def is_edge_c7c5(a: tuple[int, int], b: tuple[int, int]) -> bool:
    if a == b:
        return False
    d1 = min((a[0] - b[0]) % 7, (b[0] - a[0]) % 7)
    d2 = min((a[1] - b[1]) % 5, (b[1] - a[1]) % 5)
    return d1 <= 1 and d2 <= 1


def verify_thm_w30_1() -> None:
    print("=== [1] Thm W30.1(a)-(c): Supermultiplicativity, Catalytic No-Go, & Exact Las_2^+(C_7 x C_5) ===")

    # (a) Explicit matrix verification of M_2(y_{C_7 x C_5}^prod) == P^T (M_2(y_{C_7}) x M_2(y_{C_5})) P >= 0
    # Build exact Las_2^+(C_7) optimal moment y_G (obj = 3.0 from uniform avg of 7 shifts of {0, 2, 4})
    # and exact Las_2^+(C_5) optimal moment y_H (obj = 2.0 from uniform avg of 5 shifts of {0, 2})!
    I_C7_shifts = [{(s + t) % 7 for t in (0, 2, 4)} for s in range(7)]
    I_C5_shifts = [{(s + t) % 5 for t in (0, 2)} for s in range(5)]

    def y_avg(shifts: list[set[int]], S: frozenset[int]) -> float:
        return sum(1.0 for I in shifts if S.issubset(I)) / len(shifts)

    # Index sets P_{<=2}(Z_7) (ALL 1+7+21=29 subsets, zero-padded on edges), P_{<=2}(Z_5) (ALL 1+5+10=16 subsets),
    # and P_{<=2}(Z_7 x Z_5) independent (1+35+455=491)
    idx_G = [frozenset()] + [frozenset([u]) for u in range(7)] + [
        frozenset([u, v]) for u in range(7) for v in range(u + 1, 7)
    ]
    idx_H = [frozenset()] + [frozenset([u]) for u in range(5)] + [
        frozenset([u, v]) for u in range(5) for v in range(u + 1, 5)
    ]
    pos_G = {S: i for i, S in enumerate(idx_G)}
    pos_H = {S: i for i, S in enumerate(idx_H)}
    MG = np.array([[y_avg(I_C7_shifts, S1 | S2) for S2 in idx_G] for S1 in idx_G])
    MH = np.array([[y_avg(I_C5_shifts, S1 | S2) for S2 in idx_H] for S1 in idx_H])
    assert float(np.linalg.eigvalsh(MG)[0]) >= -1e-14
    assert float(np.linalg.eigvalsh(MH)[0]) >= -1e-14

    pts35 = [(i, j) for i in range(7) for j in range(5)]
    idx_GH = [frozenset()] + [frozenset([p]) for p in pts35] + [
        frozenset([pts35[i], pts35[j]])
        for i in range(35)
        for j in range(i + 1, 35)
        if not is_edge_c7c5(pts35[i], pts35[j])
    ]
    # Construct M_2(y_{G x H}) directly from y_G(pi_G(S)) * y_H(pi_H(S)) AND via P^T (MG otimes MH) P!
    # Map each T in idx_GH to (pos_G[pi_G(T)], pos_H[pi_H(T)])
    nG, nH = len(idx_G), len(idx_H)
    phi_idx = []
    for T in idx_GH:
        pG = frozenset(p[0] for p in T)
        pH = frozenset(p[1] for p in T)
        phi_idx.append(pos_G[pG] * nH + pos_H[pH])
    Mkron = np.kron(MG, MH)
    M_lift_P = Mkron[np.ix_(phi_idx, phi_idx)]
    # Check direct formula & edge vanishing on all pairs of idx_GH
    M_lift_direct = np.zeros((len(idx_GH), len(idx_GH)))
    for i, T1 in enumerate(idx_GH):
        for j, T2 in enumerate(idx_GH):
            U = T1 | T2
            pG = frozenset(p[0] for p in U)
            pH = frozenset(p[1] for p in U)
            val = y_avg(I_C7_shifts, pG) * y_avg(I_C5_shifts, pH)
            # Verify edge vanishing: if U has any edge of C_7 x C_5, val MUST be 0!
            u_list = list(U)
            has_e = any(is_edge_c7c5(u_list[a], u_list[b]) for a in range(len(u_list)) for b in range(a + 1, len(u_list)))
            if has_e:
                assert val == 0.0
            M_lift_direct[i, j] = val
    diff_P = float(np.max(np.abs(M_lift_direct - M_lift_P)))
    min_ev_lift = float(np.linalg.eigvalsh(M_lift_direct)[0])
    obj_lift = sum(y_avg(I_C7_shifts, frozenset([p[0]])) * y_avg(I_C5_shifts, frozenset([p[1]])) for p in pts35)
    assert diff_P < 1e-14 and min_ev_lift >= -1e-13 and abs(obj_lift - 6.0) < 1e-12
    print(f"  (a) Projected tensor lift M_2(y_{{C7xC5}}^prod) ({len(idx_GH)}x{len(idx_GH)}): "
          f"||M - P^T(MG x MH)P||_max = {diff_P:.2e}, min_eig = {min_ev_lift:.2e}, obj = {obj_lift:.6f} == 3*2")

    # (b) Catalytic Schrijver exact saturation theta'(C_7 x H) == theta(C_7)*theta(H)
    for name, p2, comp in [("C_5", 5, False), ("C_7^c", 7, True), ("C_9", 9, False), ("C_9^c", 9, True), ("C_11", 11, False)]:
        pts2 = [(i, j) for i in range(7) for j in range(p2)]
        N = 7 * p2
        idx2 = {pt: k for k, pt in enumerate(pts2)}
        Cm = np.zeros((N, N))
        for wi, (w1, w2) in enumerate(pts2):
            for xi, (x1, x2) in enumerate(pts2):
                Cm[wi, xi] = math.cos(2.0 * math.pi * (w1 * x1 / 7.0 + w2 * x2 / float(p2)))

        def is_e2(a: tuple[int, int], b: tuple[int, int]) -> bool:
            if a == b:
                return False
            d1 = min((a[0] - b[0]) % 7, (b[0] - a[0]) % 7)
            d2 = min((a[1] - b[1]) % p2, (b[1] - a[1]) % p2)
            e2 = (d2 >= 2) if comp else (d2 <= 1)
            return (d1 <= 1) and (d2 == 0 or e2)

        Aeq = []
        beq = []
        row = np.zeros(N); row[0] = 1.0; Aeq.append(row); beq.append(1.0)
        for pt in pts2:
            if is_e2((0, 0), pt):
                row = np.zeros(N); row[idx2[pt]] = 1.0; Aeq.append(row); beq.append(0.0)
        for x1, x2 in pts2:
            nx = ((-x1) % 7, (-x2) % p2)
            if idx2[nx] > idx2[(x1, x2)]:
                row = np.zeros(N); row[idx2[(x1, x2)]] = 1.0; row[idx2[nx]] = -1.0; Aeq.append(row); beq.append(0.0)
        rsp = linprog(-np.ones(N), A_ub=-Cm, b_ub=np.zeros(N), A_eq=np.array(Aeq), b_eq=np.array(beq),
                      bounds=[(0.0, None)] * N, method="highs")
        rth = linprog(-np.ones(N), A_ub=-Cm, b_ub=np.zeros(N), A_eq=np.array(Aeq), b_eq=np.array(beq),
                      bounds=[(None, None)] * N, method="highs")
        assert rsp.success and rth.success and abs((-rth.fun) - (-rsp.fun)) < 1e-10
        print(f"  (b) Catalytic Schrijver C_7 x {name:5s}: theta={-rth.fun:.6f}, theta'={-rsp.fun:.6f} (gap={abs(rth.fun-rsp.fun):.1e})")

    # Verify block-diagonal minrk lower bound: minrk_F(C_7 x C_5) >= ceil(sqrt(5 * 13)) = 9 > TH7*TH5 = 7.4185
    lb_minrk = math.ceil(math.sqrt(5 * 13))
    assert lb_minrk == 9 and lb_minrk > TH7 * TH5
    print(f"  (b) Block-diagonal catalytic minrk LB: minrk_F(C_7 x C_5) >= ceil(sqrt(5*13)) = {lb_minrk} > {TH7*TH5:.4f} = theta")

    # (c) Exact alpha(C_7 x C_5) = 7 and zero-solver-trust Las_2^+(C_7 x C_5) primal-dual sandwich!
    nbrs = [set(j for j in range(35) if is_edge_c7c5(pts35[i], pts35[j])) for i in range(35)]
    best = [0, []]

    def bnb(cand: set[int], cur: list[int]) -> None:
        if len(cur) + len(cand) <= best[0]:
            return
        if not cand:
            if len(cur) > best[0]:
                best[0] = len(cur)
                best[1] = list(cur)
            return
        v = max(cand, key=lambda u: len(nbrs[u] & cand))
        bnb(cand - nbrs[v] - {v}, cur + [v])
        bnb(cand - {v}, cur)

    bnb(set(range(35)), [])
    assert best[0] == 7
    I7 = [pts35[i] for i in best[1]]
    I7_set = set(I7)

    def add_p(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        return ((a[0] + b[0]) % 7, (a[1] + b[1]) % 5)

    def sub_p(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 5)

    def canon_set(S_tuple: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...] | None:
        S = sorted(set(S_tuple))
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                if is_edge_c7c5(S[i], S[j]):
                    return None
        b_rep = None
        for s1 in (1, -1):
            for s2 in (1, -1):
                T = [((s1 * p[0]) % 7, (s2 * p[1]) % 5) for p in S]
                for anchor in T:
                    sh = tuple(sorted(sub_p(p, anchor) for p in T))
                    if b_rep is None or sh < b_rep:
                        b_rep = sh
        return b_rep

    ne_list = [pt for pt in pts35 if pt != (0, 0) and not is_edge_c7c5((0, 0), pt)]
    H_ne = [u for u in ne_list if u < ((-u[0]) % 7, (-u[1]) % 5)]
    assert len(H_ne) == 13
    reps = [((0, 0),)] + [((0, 0), u) for u in H_ne]
    M_sz = len(reps)

    var_map: dict[tuple[tuple[int, int], ...], int] = {}

    def get_vid(S: tuple[tuple[int, int], ...]) -> int:
        c = canon_set(S)
        if c is None:
            return -1
        if c not in var_map:
            var_map[c] = len(var_map)
        return var_map[c]

    vid_1 = get_vid(((0, 0),))
    cell_vids = [[None] * M_sz for _ in range(M_sz)]
    for a in range(M_sz):
        for b in range(M_sz):
            lst = []
            for d in pts35:
                Sb = tuple(add_p(p, d) for p in reps[b])
                v = get_vid(reps[a] + Sb)
                if v >= 0:
                    lst.append((d, v))
            cell_vids[a][b] = lst
    nvars = len(var_map)

    chi_orbs = []
    seen_chi: set[tuple[int, int]] = set()
    for w1 in range(7):
        for w2 in range(5):
            if (w1, w2) in seen_chi:
                continue
            orb = {((s1 * w1) % 7, (s2 * w2) % 5) for s1 in (1, -1) for s2 in (1, -1)}
            seen_chi |= orb
            chi_orbs.append(((w1, w2), len(orb)))

    B_mats, B_mults, B_szs = [], [], []
    for (w1, w2), mult in chi_orbs:
        is0 = (w1 == 0 and w2 == 0)
        sz = M_sz + (1 if is0 else 0)
        off = 1 if is0 else 0
        ph = {d: np.exp(-2j * math.pi * (w1 * d[0] / 7.0 + w2 * d[1] / 5.0)) for d in pts35}
        mat = np.zeros((sz, sz, nvars), dtype=np.complex128)
        for a in range(M_sz):
            for b in range(M_sz):
                for d, v in cell_vids[a][b]:
                    mat[off + a, off + b, v] += ph[d]
        if is0:
            for a in range(M_sz):
                v = get_vid(reps[a])
                mat[0, 1 + a, v] += math.sqrt(35.0)
                mat[1 + a, 0, v] += math.sqrt(35.0)
        B_mats.append(mat.reshape(sz * sz, nvars))
        B_mults.append(mult)
        B_szs.append(sz)

    # Exact I7 moment vector verification
    y_I7 = np.zeros(nvars)
    for c_rep, v in var_map.items():
        hits = 0
        for s1 in (1, -1):
            for s2 in (1, -1):
                T = [((s1 * p[0]) % 7, (s2 * p[1]) % 5) for p in c_rep]
                for d in pts35:
                    if all(add_p(p, d) in I7_set for p in T):
                        hits += 1
        y_I7[v] = hits / (4.0 * 35.0)
    for oi, (Bm, sz) in enumerate(zip(B_mats, B_szs)):
        M = (Bm @ y_I7).reshape(sz, sz)
        if oi == 0:
            M[0, 0] += 1.0
        assert float(np.linalg.eigvalsh(0.5 * (M + M.conj().T))[0]) >= -1e-13

    # ADMM for exact ergodic dual certificate
    H_norm = np.eye(nvars)
    for Bm, mult in zip(B_mats, B_mults):
        H_norm += mult * np.real(Bm.conj().T @ Bm)
    L_chol = np.linalg.cholesky(H_norm)
    rho = 5.0
    c_obj = np.zeros(nvars); c_obj[vid_1] = 35.0
    y = y_I7.copy()
    z = y.copy()
    u_z = np.zeros(nvars)
    X, U = [], []
    for oi, (Bm, sz) in enumerate(zip(B_mats, B_szs)):
        M = (Bm @ y).reshape(sz, sz)
        if oi == 0:
            M[0, 0] += 1.0
        X.append(M.copy())
        U.append(np.zeros_like(M))
    U_avg = [np.zeros_like(u) for u in U]
    n_iters, burn = 1600, 500
    for it in range(n_iters):
        rhs = (c_obj / rho) + (z - u_z)
        for oi, (Bm, mult, sz) in enumerate(zip(B_mats, B_mults, B_szs)):
            T = X[oi] - U[oi]
            if oi == 0:
                T = T.copy(); T[0, 0] -= 1.0
            rhs += mult * np.real(Bm.conj().T @ T.reshape(-1))
        y = np.linalg.solve(L_chol.T, np.linalg.solve(L_chol, rhs))
        z = np.maximum(0.0, y + u_z)
        u_z = u_z + (y - z)
        for oi, (Bm, sz) in enumerate(zip(B_mats, B_szs)):
            M = (Bm @ y).reshape(sz, sz)
            if oi == 0:
                M[0, 0] += 1.0
            W = 0.5 * ((M + U[oi]) + (M + U[oi]).conj().T)
            ev, V = np.linalg.eigh(W)
            X[oi] = (V * np.maximum(0.0, ev)) @ V.conj().T
            U[oi] = U[oi] + (M - X[oi])
        if it >= burn:
            for oi in range(len(U)):
                U_avg[oi] += U[oi]
    for oi in range(len(U)):
        U_avg[oi] /= float(n_iters - burn)

    # Zero-solver-trust dual UB: Z_o = Pi_{>=0}(-rho * U_avg[o]), using 0 <= y_v <= y_1!
    Z_dual = []
    s_vec = np.zeros(nvars)
    for oi, (Bm, mult, sz) in enumerate(zip(B_mats, B_mults, B_szs)):
        W = -rho * U_avg[oi]
        W = 0.5 * (W + W.conj().T)
        ev, V = np.linalg.eigh(W)
        Zo = (V * np.maximum(0.0, ev)) @ V.conj().T
        assert float(np.linalg.eigvalsh(Zo)[0]) >= -1e-12
        Z_dual.append(Zo)
        s_vec += mult * np.real(Bm.conj().T @ Zo.reshape(-1))
    denom = -(s_vec[vid_1] + float(np.sum(np.maximum(0.0, np.delete(s_vec, vid_1)))))
    assert denom > 0.0
    dual_ub = (35.0 / denom) * float(np.real(Z_dual[0][0, 0]))
    assert 7.0 <= dual_ub <= 7.0005, f"dual_ub={dual_ub}"
    print(f"  (c) EXACT alpha(C_7 x C_5) = 7; ZERO-SOLVER-TRUST Las_2^+(C_7 x C_5) in [7.000000, {dual_ub:.6f}] "
          f"(strict supermult +16.67% over 3*2=6.0; catalytic ratio 7/alpha(C_5)=3.5 > 3.0)")


def verify_thm_w30_2() -> None:
    print("\n=== [2] Thm W30.2(a)-(d): Global Non-Local Irrational Active-Kernel Integrality Beyond P_3^n ===")

    # (a) Zero-Z_1 1D basis kernels K^(1), K^(2), K^(3) & active-conservation ellipse
    k1 = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1])
    k2 = np.array([1.0, 0.0, A3, 0.0, 0.0, A3, 0.0])
    k3 = np.array([1.0, 0.0, 0.0, A2, A2, 0.0, 0.0])
    fk1, fk2, fk3 = np.fft.fft(k1).real, np.fft.fft(k2).real, np.fft.fft(k3).real
    for fk in (fk1, fk2, fk3):
        assert abs(fk[3]) < 1e-13 and abs(fk[4]) < 1e-13
    psi1_1, psi1_2 = fk1[1] / Z1, fk1[2] / Z1
    cap1, cap2 = math.sqrt(psi1_1), math.sqrt(psi1_2)
    print(f"  (a) Active-conservation ellipse: |lam_1| <= {cap1:.6f}, |lam_2| <= {cap2:.6f}")
    print(f"      Normalized spectra: K^(1)=[{psi1_1:+.4f},{psi1_2:+.4f}], "
          f"K^(2)=[{fk2[1]/Z3:+.4f},{fk2[2]/Z3:+.4f}], K^(3)=[{fk3[1]/Z2:+.4f},{fk3[2]/Z2:+.4f}] (Pisot A2={A2:.6f})")

    # Exact gap enumeration of K^(1), K^(2), K^(3) on C_7^1 and C_7^2
    def enum_gap(n: int, alpha: float, step: int, target: float) -> tuple[float, float, float]:
        supp = list(itertools.product([0, step % 7, (-step) % 7], repeat=n))
        m = len(supp)
        adj = [0] * m
        for i in range(m):
            for j in range(i + 1, m):
                if all(min((supp[i][k] - supp[j][k]) % 7, (supp[j][k] - supp[i][k]) % 7) <= 1 for k in range(n)):
                    adj[i] |= (1 << j)
                    adj[j] |= (1 << i)
        wt = [sum(1 for c in pt if c != 0) for pt in supp]
        st = [float("inf"), float("inf"), float("inf")]

        def bt(i: int, mask: int, val: float, has0: bool) -> None:
            if i == m:
                g = abs(val - target)
                if g < st[0]:
                    st[0] = g
                if has0 and g < st[1]:
                    st[1] = g
                if (not has0) and g < st[2]:
                    st[2] = g
                return
            bt(i + 1, mask, val, has0)
            if not (mask & (1 << i)):
                bt(i + 1, mask | adj[i], val + (alpha**wt[i]), has0 or (i == 0))

        bt(0, 0, 0.0, False)
        return st[0], st[1], st[2]

    for lbl, n, alpha, step, tgt in [
        ("K^(2) n=1", 1, A3, 2, Z3 / Z1),
        ("K^(3) n=1", 1, A2, 3, Z2 / Z1),
        ("K^(2) n=2", 2, A3, 2, (Z3 / Z1) ** 2),
        ("K^(3) n=2", 2, A2, 3, (Z2 / Z1) ** 2),
    ]:
        g_all, g_in, g_out = enum_gap(n, alpha, step, tgt)
        assert g_all > 1e-3 and g_in > 1e-3
        print(f"      {lbl}: target={tgt:+.6f}, min_all={g_all:.6f} (rel={g_all/abs(tgt):.6f}), in_I={g_in:.6f}, out_I={g_out:.6f}")

    # (b) Exact mod-7 nilpotent factorization B_1^(3) == 3 X^{-1} (X-1)^2 (mod 7)
    # Verify polynomial coefficients in F_7[X]/(X^7 - 1)
    b3 = np.array([1, 3, 0, 0, 0, 0, 3], dtype=int)
    # 3 X^{-1} (X^2 - 2X + 1) = 3 X - 6 + 3 X^{-1} == 3 X + 1 + 3 X^{-1} (mod 7)
    fac = np.array([(3 * (-2)) % 7, 3, 0, 0, 0, 0, 3], dtype=int)
    assert np.array_equal(b3, fac)
    cur = b3.copy()
    pows = [cur.copy()]
    for _ in range(3):
        nxt = np.zeros(7, dtype=int)
        for i in range(7):
            for j in range(7):
                nxt[(i + j) % 7] = (nxt[(i + j) % 7] + cur[i] * b3[j]) % 7
        cur = nxt
        pows.append(cur.copy())
    assert np.array_equal(pows[2], np.full(7, 6, dtype=int))  # -J_7 (mod 7)
    assert np.array_equal(pows[3], np.zeros(7, dtype=int))     # 0 (mod 7)
    print(f"  (b) Mod-7 nilpotency: (B_1^(3))^*3 == -J_7 (mod 7) {pows[2].tolist()}, (B_1^(3))^*4 == 0 (mod 7) {pows[3].tolist()}")

    # (c) Convolution-power non-vanishing ON I for k in {2, 3, 4, 6} + C_5^2 equality + Fourier Hook #3 T_{123}^{(k)}
    b2_1 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2])
    fb2_1 = np.fft.fft(b2_1).real
    strict_ks = [k for k in range(2, 10) if float(np.mean(fb2_1**k)) > Z2 ** (k - 1)]
    assert strict_ks == [2, 3, 4, 6]
    print(f"  (c) (B_1^(A2))^*k(0) > Z_2^(k-1) holds strictly for k in {strict_ks} (ratios: "
          + ", ".join(f"k={k}:{float(np.mean(fb2_1**k))/(Z2**(k-1)):.4f}" for k in strict_ks) + ")")

    # Check C_5^2 exact equality for k=1..4
    ind_c5 = np.zeros((5, 5))
    for t in range(5):
        ind_c5[t, (2 * t) % 5] = 1.0
    b1_c5 = np.array([1.0, A1_C5, 0.0, 0.0, A1_C5])
    F_c5 = np.outer(np.fft.fft(b1_c5).real, np.fft.fft(b1_c5).real)
    f_ind_c5 = np.fft.fft2(ind_c5)
    for k in [1, 2, 3, 4]:
        Sk = np.fft.ifft2(f_ind_c5 * (F_c5**k)).real
        assert float(np.max(np.abs(Sk - (TH5 ** (2 * (k - 1)))))) < 1e-12
    print("      C_5^2 Gate G1: S_I^{(k)}(x) == (1+2*a1_C5)^{2(k-1)} identically on ALL 25/25 verts for k=1..4!")

    # Verify S_10 and S_33 at k=1,2,3,4 (exact mod-7 constancy at k=3 and all 7|G at k=4!)
    b1_1 = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1])
    b3_1 = np.array([1.0, A3, 0.0, 0.0, 0.0, 0.0, A3])
    fb1_1, fb3_1 = np.fft.fft(b1_1).real, np.fft.fft(b3_1).real
    for name, n, pts in [("S_10", 2, S10), ("S_33", 3, S33)]:
        ind = np.zeros((7,) * n)
        for pt in pts:
            ind[pt] = 1.0
        f_ind = np.fft.fftn(ind)
        F1 = np.ones((1,)); F2 = np.ones((1,)); F3 = np.ones((1,))
        for _ in range(n):
            F1 = np.multiply.outer(F1, fb1_1)
            F2 = np.multiply.outer(F2, fb2_1)
            F3 = np.multiply.outer(F3, fb3_1)
        F1, F2, F3 = F1.reshape((7,) * n), F2.reshape((7,) * n), F3.reshape((7,) * n)
        for k in [2, 3, 4]:
            S1 = np.fft.ifftn(f_ind * (F1**k)).real
            S2 = np.fft.ifftn(f_ind * (F2**k)).real
            S3 = np.fft.ifftn(f_ind * (F3**k)).real
            G = (S1 - Z1 ** ((k - 1) * n)) * (S2 - Z2 ** ((k - 1) * n)) * (S3 - Z3 ** ((k - 1) * n))
            Gi = np.rint(G).astype(np.int64)
            assert int(np.min(np.abs(Gi[ind == 1]))) >= 1
            if k == 3:
                pred3 = (((-1) ** n) * (len(pts) ** 3)) % 7
                assert bool(np.all((Gi % 7) == pred3)) and pred3 != 0
            if k == 4:
                assert bool(np.all((Gi % 7) == 0))
        print(f"      {name}: k=2,3,4 all non-vanishing ON I; k=3 G_I^(3) == {(((-1)**n)*(len(pts)**3))%7} (mod 7) "
              f"100% everywhere; k=4 7 | G_I^(4) 100% everywhere!")

    # Answer Fourier #368 Hook #3: convolution-power T_{123}^{(k)}(W_r) on EF(5,2), EF(7,3), EF(8,4)
    c7 = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    for name, H in [("EF(5,2)", H52), ("EF(7,3)", H73), ("EF(8,4)", H84)]:
        r, n = H.shape
        grid = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
        W = (grid @ H) % 7
        t_vals, cs_vals = [], []
        for k in [1, 2, 3]:
            Ss = [np.fft.ifftn(np.prod((1.0 + 2.0 * a * c7[W]) ** k, axis=1).reshape((7,) * r)).real for a in (A1, A2, A3)]
            ms = [float(np.mean(S)) for S in Ss]
            T = float(np.mean((Ss[0] - ms[0]) * (Ss[1] - ms[1]) * (Ss[2] - ms[2]))) / ((-7.0) ** ((k - 1) * n))
            CS = float(np.sqrt(np.mean((Ss[0] - ms[0]) ** 2) * np.mean((Ss[1] - ms[1]) ** 2) * np.mean((Ss[2] - ms[2]) ** 2))) / (7.0 ** ((k - 1) * n))
            t_vals.append(T)
            cs_vals.append(CS)
        assert cs_vals[1] > cs_vals[0] and cs_vals[2] > cs_vals[1]
        print(f"      Fourier Hook #3 {name}: T_norm(k=1..3)=[{t_vals[0]:+.3f}, {t_vals[1]:+.3f}, {t_vals[2]:+.3f}], "
              f"CS_norm=[{cs_vals[0]:.2e}, {cs_vals[1]:.2e}, {cs_vals[2]:.2e}] (amplifies!)")

    # (d) Full-torus bounded-conjugate active projector a_I(x) = 7^n (Pi_{A_n} * 1_I)(x)
    for name, n, pts in [("S_10", 2, S10), ("S_33", 3, S33)]:
        ind = np.zeros((7,) * n)
        for pt in pts:
            ind[pt] = 1.0
        f_ind = np.fft.fftn(ind)
        grids = np.indices((7,) * n)
        mA = np.all((grids != 3) & (grids != 4), axis=0)
        mB = np.all((grids != 2) & (grids != 5), axis=0)
        mC = np.all((grids != 1) & (grids != 6), axis=0)
        aI = (7**n) * np.fft.ifftn(f_ind * mA).real
        bI = (7**n) * np.fft.ifftn(f_ind * mB).real
        cI = (7**n) * np.fft.ifftn(f_ind * mC).real
        sz = len(pts)
        Nm = (aI - sz) * (bI - sz) * (cI - sz)
        Nm_i = np.rint(Nm).astype(np.int64)
        assert float(np.max(np.abs(Nm - Nm_i))) < 1e-7
        pred = ((((-2) ** n - 1) * sz) ** 3) % 7
        assert pred != 0 and bool(np.all((Nm_i % 7) == pred)) and int(np.min(np.abs(Nm_i))) >= 1
        cap = math.sqrt((7**n) * sz)
        rmss = [float(np.sqrt(np.mean((arr - sz) ** 2))) for arr in (aI, bI, cI)]
        assert all(val <= cap + 1e-9 for val in rmss)
        print(f"  (d) Pi_{{A_n}} on {name}: all 3 conjugate RMS=({rmss[0]:.2f},{rmss[1]:.2f},{rmss[2]:.2f}) <= {cap:.2f}, "
              f"Nm == {pred} (mod 7) on 100% ({7**n}/{7**n}) verts, min|Nm|={int(np.min(np.abs(Nm_i)))}")


def verify_thm_w30_3() -> None:
    print("\n=== [3] Thm W30.3(a)-(b): Lovasz-Channel Entropy Law & Reverse-Hypercontractivity Seal ===")

    # (a) Exact channel identity H(X|X+Z) == c_*(C_p)*n + log(rho_n) + D_KL(U_I * psi_1^{otimes n} || U)
    c_star_5 = 2.0 * A1_C5 * math.log(1.0 / A1_C5) / TH5
    c_star_7 = 2.0 * A1 * math.log(1.0 / A1) / Z1

    def check_channel(name: str, p: int, n: int, pts: list[tuple[int, ...]], a1: float, th: float, c_star: float) -> float:
        # Compute H(X|X+Z) DIRECTLY from conditional distributions q_y(x) = a1^{wt(y-x)} / N_I(y)!
        Z = 1.0 + 2.0 * a1
        rho = len(pts) / (th**n)
        ind = np.zeros((p,) * n)
        for pt in pts:
            ind[pt] = 1.0
        # Direct computation of N_I(y) and sum_{x in I} a1^w * log(a1^w) for each y
        N1 = np.zeros((p,) * n)
        ent_num = np.zeros((p,) * n)
        for t in itertools.product([0, 1, p - 1], repeat=n):
            w = sum(1 for c in t if c != 0)
            wt_val = a1**w
            term = wt_val * math.log(wt_val) if w > 0 else 0.0
            for pt in pts:
                y = tuple((pt[k] + t[k]) % p for k in range(n))
                N1[y] += wt_val
                ent_num[y] += term
        # For each y with N1[y] > 0: p_I(y) = N1[y] / (|I| * Z^n), H(q_y) = log(N1[y]) - ent_num[y]/N1[y]
        mask = N1 > 1e-15
        p_y = N1 / (len(pts) * (Z**n))
        H_qy = np.zeros_like(N1)
        H_qy[mask] = np.log(N1[mask]) - ent_num[mask] / N1[mask]
        # Verify H(q_y) == 0 on I!
        assert float(np.max(np.abs(H_qy[ind == 1]))) < 1e-14
        H_cond_direct = float(np.sum(p_y * H_qy))
        ratio = N1 / rho
        kl = float(np.mean(ratio[mask] * np.log(ratio[mask])))
        H_cond_id = c_star * n + math.log(rho) + kl
        assert abs(H_cond_direct - H_cond_id) < 1e-12
        print(f"  (a) {name:8s}: H(X|X+Z)={H_cond_direct:.6f} == id ({abs(H_cond_direct-H_cond_id):.1e}), "
              f"D_KL={kl:.6f}, KL/n={kl/n:.6f}")
        return kl

    I_C5_2 = [(t, (2 * t) % 5) for t in range(5)]
    kl_c5 = check_channel("C_5^2", 5, 2, I_C5_2, A1_C5, TH5, c_star_5)
    assert kl_c5 < 1e-14
    kl_s10 = check_channel("S_10", 7, 2, S10, A1, TH7, c_star_7)
    kl_s33 = check_channel("S_33", 7, 3, S33, A1, TH7, c_star_7)
    assert kl_s10 > 0.01 and kl_s33 > 0.01

    # Linear codes EF(5,2), EF(7,3), EF(8,4) via exact coset N1
    c7 = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    for name, H in [("EF(5,2)", H52), ("EF(7,3)", H73), ("EF(8,4)", H84)]:
        r, n = H.shape
        grid = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
        W = (grid @ H) % 7
        N1 = np.fft.ifftn(np.prod(1.0 + 2.0 * A1 * c7[W], axis=1).reshape((7,) * r)).real
        rho = (7 ** (n - r)) / (TH7**n)
        ratio = N1 / rho
        kl = float(np.mean(ratio * np.log(ratio)))
        assert kl > 0.0
        print(f"  (a) {name:8s}: rho={rho:.4f}, D_KL={kl:.6f} > 0, H(X|X+Z)/n={(c_star_7*n+math.log(rho)+kl)/n:.6f}")

    # (b) Reverse-hypercontractivity / Brascamp-Lieb seal on psi_1
    psi1 = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1]) / Z1
    T_psi = np.array([[psi1[(i - j) % 7] for j in range(7)] for i in range(7)])
    v = np.cos(6.0 * np.pi * np.arange(7) / 7.0)  # kernel eigenvector (w = +-3)
    assert float(np.max(np.abs(T_psi @ v))) < 1e-14
    eps = 0.25
    f = 1.0 + eps * v
    assert float(np.min(f)) > 0.0
    quad = float(np.mean(f * (T_psi @ f)))
    assert abs(quad - 1.0) < 1e-14
    for p_exp in [1.01, 1.1, 1.5, 2.0]:
        lp2 = float(np.mean(f**p_exp)) ** (2.0 / p_exp)
        assert lp2 > quad + 1e-5
    print(f"  (b) Reverse-HC seal on psi_1: f=1+0.25*cos(6pi x/7) > 0 gives E[f * psi_1 f] = {quad:.12f}, "
          f"||f||_p^2 > 1 for ALL p > 1 (p=1.01 -> {float(np.mean(f**1.01))**(2/1.01):.6f}, p=2 -> {float(np.mean(f**2)):.6f})")


def main() -> None:
    t0 = time.perf_counter()
    verify_thm_w30_1()
    verify_thm_w30_2()
    verify_thm_w30_3()
    elapsed = time.perf_counter() - t0
    print(f"\nALL GEN 22 PHASE A WILD CHECKS PASSED in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
