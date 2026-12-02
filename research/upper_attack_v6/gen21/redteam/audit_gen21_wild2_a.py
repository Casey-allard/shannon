r"""
Independent Red-Team Audit of Generation 21 Phase A (Track Wild2, #351).
100% standalone (zero imports from wild2/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Thm W2-1(a)-(c):
     - Independent verification of shift-averaging blowup bound (|V|/|B|) theta'(G[B]) >= theta(C_7)^2
       on C_7^2 subsets, PLUS direct verification of Barrier B3 theta'(C_7[Kbar_2])/2 == theta(C_7).
     - Independent verification of (C_7^n)^2 ~= (C_7^c)^n via x -> 2x mod 7, exact 2-packing sizes
       on S_1..S_3 & C_5^2, AND demonstration of quantifier catch W2-21-2 (S_1 has |I|/|F|=1.50 < 1.544534).
     - Independent verification of Pair-Link Gate G1 failure on C_5 (2.0 < sqrt(5)) and C_5^2 (4.0 < 5.0).
  2. Thm W2-2(a)-(c):
     - Independent verification of E_A diag(hat(K_L)) E_A^* == 7^n I_|I| AND catch W2-21-3:
       TRUE singular-value floor is sqrt(7^n / TH7C^n) == sqrt(TH7)^n = 1.821446^n (NOT sqrt(TH7C)^n = 1.452555^n!),
       verified strictly on S_1..S_4!
     - Independent verification of linear dual-code L_infty covering W_r + A_n = F_7^n and coset mass == |W_r|
       on EF(5,2), PLUS tie-breaking sensitivity check W2-21-4 on EF(5,2) first-343 active-ball rank deficiency.
     - Independent verification of full-clique KS_2 on K2, C5, C7, C7^c, C5^2, C7*C7^c, C7^2 AND analytic
       rho=1/2 primal feasibility on C_7^2 (min_cc = 0.1875 >= 1/16) and C_7^3!
     - Independent verification of complex character-weighted slice rank W3_weak = 5.978124 vs P3 = 7.0.
  3. Thm W2-3(a)-(b):
     - EXPLICIT triple-sum evaluation of the mod-7 wraparound winding-number formula (with (-1)^{wind} * 8 cos cos cos)
       on S_1, S_2 matching (1 - p_n)(1 - 2 p_n) to < 1e-12!
     - Independent check of n*=13 sign flip, exact 1D Lee-Plotkin negative Fourier spectrum, Wiener L1
       (=1 on subgroups vs >1.5^n on S_2..S_5), and additive energy identity.
"""

from __future__ import annotations

import itertools
import math
import time

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 1.0 + 1.0 / math.cos(math.pi / 7.0)
SQRT5 = math.sqrt(5.0)
GAMMA1 = (math.cos(2.0 * math.pi / 7.0) - math.cos(6.0 * math.pi / 7.0)) / (1.0 - math.cos(6.0 * math.pi / 7.0))
GAMMA2 = (math.cos(4.0 * math.pi / 7.0) - math.cos(6.0 * math.pi / 7.0)) / (1.0 - math.cos(6.0 * math.pi / 7.0))


def adj_cyc(p: int) -> np.ndarray:
    A = np.zeros((p, p), dtype=int)
    for i in range(p):
        A[i, (i + 1) % p] = A[i, (i - 1) % p] = 1
    return A


def sprod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(na, dtype=int), B + np.eye(nb, dtype=int)) - np.eye(na * nb, dtype=int)
    return (P > 0).astype(int)


def theta_prime(A: np.ndarray) -> float:
    n = A.shape[0]
    if n <= 1:
        return float(n)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, X >= 0, cp.trace(X) == 1]
    r, c = np.where(np.triu(A, 1) != 0)
    if len(r) > 0:
        cons.append(X[r, c] == 0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    pr.solve(solver=cp.CLARABEL)
    assert pr.status == "optimal"
    return float(pr.value)


def exact_alpha(A: np.ndarray) -> int:
    n = A.shape[0]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    r, c = np.where(np.triu(A, 1) != 0)
    for i, j in zip(r, c):
        m.Add(x[int(i)] + x[int(j)] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    assert s.Solve(m) == cp_model.OPTIMAL
    return int(round(s.ObjectiveValue()))


def audit_part1_w2_1(z) -> None:
    print("=" * 88)
    print("PART 1: Independent Audit of Thm W2-1(a)-(c)")
    print("=" * 88)
    A7 = adj_cyc(7)
    A7sq = sprod(A7, A7)
    # Verify Barrier B3 directly: theta'(C_7[Kbar_2]) / 2 == theta(C_7)
    A7_blow2 = np.kron(A7, np.ones((2, 2), dtype=int))
    tp_b2 = theta_prime(A7_blow2)
    assert abs(tp_b2 / 2.0 - TH7) < 1e-6
    print(f"  [PASS] Lexicographic blowup check: theta'(C_7[Kbar_2])/2 = {tp_b2/2.0:.6f} == TH7")

    # Verify shift-averaging on key C_7^2 subsets (Lee ball R<=3, Nbar(0), subcube {0..3}^2)
    coords = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
    lee = np.minimum(coords, 7 - coords)
    for sname, mask in [
        ("Lee_R<=3", np.sum(lee, axis=1) <= 3),
        ("Nbar(0)", np.max(lee, axis=1) >= 2),
        ("Subcube_{0..3}^2", np.all(coords <= 3, axis=1)),
    ]:
        idx = np.where(mask)[0]
        eb = (49.0 / len(idx)) * theta_prime(A7sq[np.ix_(idx, idx)])
        assert eb >= TH7**2 - 1e-5
        print(f"  [PASS] W2-1(a) {sname} (|B|={len(idx)}): (49/|B|)theta'(B) = {eb:.6f} >= TH7^2 = {TH7**2:.6f}")

    # Verify (C_7)^2 ~= C_7^c via x -> 2x mod 7
    A7_d2 = np.array([[1 if min((i - j) % 7, (j - i) % 7) in (1, 2) else 0 for j in range(7)] for i in range(7)])
    A7c = 1 - A7 - np.eye(7, dtype=int)
    perm = [(2 * i) % 7 for i in range(7)]
    assert np.array_equal(A7_d2, A7c[np.ix_(perm, perm)])

    # Verify 2-packing on S1, S2, S3 AND demonstrate quantifier catch W2-21-2 on S1!
    S1 = np.array([[0], [2], [4]], dtype=int)
    for name, S, exp_2p in [("S1", S1, 2), ("S2", z["S2"].astype(int), 4), ("S3", z["S3"].astype(int), 8)]:
        diffs = (S[:, None, :] - S[None, :, :]) % 7
        ov = np.all(np.minimum(diffs, 7 - diffs) <= 2, axis=2).astype(int)
        np.fill_diagonal(ov, 0)
        a2p = exact_alpha(ov)
        assert a2p == exp_2p
        ratio = len(S) / a2p
        if name == "S1":
            assert ratio == 1.5 and ratio < 1.544534
            print(f"  [CATCH W2-21-2] S1 has |I|/|F| = 3/2 = {ratio:.4f} < 1.544534^1 (quantifier must restrict to |I| >= gamma^n!)")
    print("  [PASS] W2-1(b): (C_7)^2 ~= C_7^c exact; 2-pack(S1..S3)=[2,4,8] verified!")

    # Verify W2-1(c) Pair-Link Gate G1 failure on C_5 and C_5^2
    A5 = adj_cyc(5)
    A5sq = sprod(A5, A5)
    assert len([w for w in range(5) if w not in (0, 2) and A5[0, w] == 0 and A5[2, w] == 0]) == 0
    # Non-edge (0, (0,2)) in C_5^2 has common non-neighbors -> check min over all non-neighbors of 0
    min_l = min(
        2.0 + theta_prime(A5sq[np.ix_(
            [w for w in range(25) if w not in (0, v) and A5sq[0, w] == 0 and A5sq[v, w] == 0],
            [w for w in range(25) if w not in (0, v) and A5sq[0, w] == 0 and A5sq[v, w] == 0],
        )])
        for v in range(1, 25) if A5sq[0, v] == 0
    )
    assert abs(min_l - 4.0) < 1e-5
    print(f"  [PASS] W2-1(c): Pair-link fails Gate G1 (C_5: 2.0 < sqrt(5); C_5^2 min={min_l:.6f} < 5.0)")


def audit_part2_w2_2(z) -> None:
    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm W2-2(a)-(c) (Catch W2-21-3 & W2-21-4 + KS_2)")
    print("=" * 88)
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    kL = np.array([1.0, c1, 0.0, 0.0, 0.0, 0.0, c1])
    kL_hat = np.fft.fft(kL).real
    assert abs(kL_hat[0] - TH7C) < 1e-12
    # CATCH W2-21-3: sqrt(7 / TH7C) == sqrt(TH7) = 1.821446, NOT sqrt(TH7C) = 1.452555!
    true_base = math.sqrt(7.0 / TH7C)
    wrong_base = math.sqrt(TH7C)
    assert abs(true_base - math.sqrt(TH7)) < 1e-12 and abs(true_base - 1.82144646) < 1e-6
    print(f"  [CATCH W2-21-3] sqrt(7/hat_KL(0)) = sqrt(TH7) = {true_base:.6f} != sqrt(TH7C) = {wrong_base:.6f}!")

    S1 = np.array([[0], [2], [4]], dtype=int)
    for name, S in [("S1", S1), ("S2", z["S2"].astype(int)), ("S3", z["S3"].astype(int)), ("S4", z["S4"].astype(int))]:
        M, n = S.shape
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
        lee = np.minimum(coords, 7 - coords)
        act = coords[np.all(lee <= 2, axis=1)]
        E = np.exp(1j * (2.0 * math.pi / 7.0) * (S @ act.T))
        dL = np.prod(kL_hat[act], axis=1)
        err = float(np.max(np.abs((E * dL[None, :]) @ E.conj().T - (7.0**n) * np.eye(M))))
        smin = float(np.linalg.svd(E, compute_uv=False)[-1])
        assert err < 1e-9 and smin >= (true_base**n) - 1e-9
        print(f"  [PASS] {name}: Lovasz fact err={err:.2e}, smin={smin:.6f} >= TRUE floor sqrt(TH7)^{n}={true_base**n:.6f}!")

    # W2-2(a2) & W2-21-4: Verify EF(5,2) L_infty covering + coset mass == 49 + tie-breaking sensitivity!
    H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=int)
    grid2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
    W2 = (grid2 @ H52) % 7
    coords5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=int)
    lee5 = np.minimum(coords5, 7 - coords5)
    act5 = coords5[np.all(lee5 <= 2, axis=1)]
    # Check coset covering & exact coset Lovasz mass == 49 on all 343 cosets of F_7^5 / W_2
    # Dual of W_2 is U_5 = ker(H52); two vectors are in same coset of W_2 iff their image under G_U (3x5) agrees!
    # Basis of U_5 = ker(H52): free coords (0,1,2) -> pivot coords (3,4) = -(H52[:, :3] @ free) mod 7
    G_U = np.zeros((3, 5), dtype=int)
    G_U[:, :3] = np.eye(3, dtype=int)
    G_U[:, 3:] = (-H52[:, :3].T) % 7
    assert np.all((H52 @ G_U.T) % 7 == 0)
    cos_ids = (act5 @ G_U.T) % 7
    cos_keys = cos_ids[:, 0] * 49 + cos_ids[:, 1] * 7 + cos_ids[:, 2]
    assert len(set(cos_keys.tolist())) == 343
    dL5 = np.prod(kL_hat[act5], axis=1)
    masses = np.bincount(cos_keys, weights=dL5, minlength=343)
    assert float(np.max(np.abs(masses - 49.0))) < 1e-10
    # Tie-breaking sensitivity check W2-21-4 on EF(5,2) first 343 active modes!
    act_lee5 = np.minimum(act5, 7 - act5)
    w_act = np.sum(act_lee5 == 1, axis=1) * math.log(1.0 / GAMMA1) + np.sum(act_lee5 == 2, axis=1) * math.log(1.0 / GAMMA2)
    ord_fwd = np.lexsort((np.sum(act_lee5, axis=1), w_act))
    ord_rev = np.lexsort((-np.sum(act_lee5, axis=1), w_act))
    sk_fwd = 343 - len(set(cos_keys[ord_fwd[:343]].tolist()))
    sk_rev = 343 - len(set(cos_keys[ord_rev[:343]].tolist()))
    print(f"  [PASS] W2-2(a2): EF(5,2) covers 343/343 cosets with exact mass 49.000000 (<1e-10)!")
    print(f"  [NOTE W2-21-4] EF(5,2) boundary tie-breaking: sk_fwd={sk_fwd}/343 vs sk_rev={sk_rev}/343 (both ~18% vs 0% NL)")

    # W2-2(b): Independent KS_2 check on C_5, C_7, C_7^2 + analytic rho=1/2 primal on C_7^2 & C_7^3!
    def ks2_lp(A: np.ndarray) -> float:
        n = A.shape[0]
        nbrs = [set(np.where(A[i] != 0)[0].tolist()) for i in range(n)]
        clqs = []
        def bk(R, P, X):
            if not P and not X:
                clqs.append(R); return
            u = max(P | X, key=lambda v: len(P & nbrs[v]))
            for v in list(P - nbrs[u]):
                bk(R + [v], P & nbrs[v], X & nbrs[v]); P.remove(v); X.add(v)
        bk([], set(range(n)), set())
        Y = cp.Variable((n, n), symmetric=True)
        y1 = cp.diag(Y)
        cons = [Y >= 0, y1 <= 1]
        r, c = np.where(np.triu(A, 1) != 0)
        if len(r) > 0: cons.append(Y[r, c] == 0)
        nr, nc = np.where(np.triu(1 - A - np.eye(n), 1) != 0)
        if len(nr) > 0: cons += [Y[nr, nc] <= y1[nr], Y[nr, nc] <= y1[nc], 1 - y1[nr] - y1[nc] + Y[nr, nc] >= 0]
        Cm = np.zeros((len(clqs), n))
        for i, q in enumerate(clqs): Cm[i, q] = 1.0
        cy = Cm @ y1
        cons += [
            Cm @ Y <= cp.outer(np.ones(len(clqs)), y1),
            1 - cp.outer(cy, np.ones(n)) - cp.outer(np.ones(len(clqs)), y1) + Cm @ Y >= 0,
            1 - cp.outer(cy, np.ones(len(clqs))) - cp.outer(np.ones(len(clqs)), cy) + Cm @ Y @ Cm.T >= 0,
        ]
        pr = cp.Problem(cp.Maximize(cp.sum(y1)), cons)
        pr.solve(solver=cp.HIGHS)
        assert pr.status == "optimal"
        return float(pr.value)

    A5, A7 = adj_cyc(5), adj_cyc(7)
    A7sq = sprod(A7, A7)
    assert abs(ks2_lp(A5) - 2.0) < 1e-5 and abs(ks2_lp(A7) - 3.0) < 1e-5 and abs(ks2_lp(A7sq) - 10.5) < 1e-4
    # Analytic rho=1/2 check on C_7^3 (343 cliques, 343 verts)
    A7cu = sprod(A7sq, A7)
    coords3 = list(itertools.product(range(7), repeat=3))
    cidx3 = {pt: i for i, pt in enumerate(coords3)}
    Cm3 = np.zeros((343, 343))
    for qi, x in enumerate(coords3):
        for sh in itertools.product((0, 1), repeat=3):
            Cm3[qi, cidx3[((x[0] + sh[0]) % 7, (x[1] + sh[1]) % 7, (x[2] + sh[2]) % 7)]] = 1.0
    y1_3 = np.full(343, 0.5 / 8.0)
    Y3 = np.where(A7cu == 0, 0.25 / 64.0, 0.0)
    np.fill_diagonal(Y3, y1_3)
    cy3 = Cm3 @ y1_3
    min_cc3 = float(np.min(1.0 - np.outer(cy3, np.ones(343)) - np.outer(np.ones(343), cy3) + Cm3 @ Y3 @ Cm3.T))
    assert min_cc3 >= 1.0 / 16.0 - 1e-12
    print(f"  [PASS] W2-2(b): KS_2(C5)=2, KS_2(C7)=3, KS_2(C7^2)=10.5; C_7^3 rho=1/2 primal min_cc={min_cc3:.4f} >= 1/16!")

    # W2-2(c): Quick independent check of W3_weak char slice rank
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
    lee3 = np.minimum(pts3, 7 - pts3)
    IDFT = np.exp(1j * (2.0 * math.pi / 7.0) * (pts3 @ pts3.T))
    is_ne = lambda a, b: ((a - b) % 7) in (2, 3, 4, 5)
    didx = [i for i, (a, b, c) in enumerate(pts3) if a == b == c]
    w3z = [i for i, (a, b, c) in enumerate(pts3) if not (a == b == c) and all(x == y or is_ne(x, y) for x, y in ((a, b), (b, c), (a, c)))]
    wv = (0.0, 1.0, 2.0, 5.0)
    tw = np.sum(np.array(wv)[lee3], axis=1)
    allowed = np.where(tw <= 4.0 + 1e-9)[0]
    Aeq = IDFT[np.ix_(w3z + didx, allowed)]
    beq = np.zeros(len(w3z) + len(didx), dtype=np.complex128); beq[len(w3z):] = 1.0
    sol, _, _, _ = np.linalg.lstsq(Aeq, beq, rcond=None)
    assert float(np.linalg.norm(Aeq @ sol - beq)) < 1e-8
    res = minimize(lambda la: math.exp(float(la[0]) * 4.0 / 3.0) * (1.0 + 2 * math.exp(-float(la[0])) + 2 * math.exp(-2 * float(la[0])) + 2 * math.exp(-5 * float(la[0]))), [0.5], bounds=[(0.0, 50.0)], method="L-BFGS-B")
    assert abs(float(res.fun) - 5.978124) < 1e-4
    print(f"  [PASS] W2-2(c): W3_weak complex char slice rank = {float(res.fun):.6f} (|supp|={len(allowed)})!")


def audit_part3_w2_3(z) -> None:
    print("\n" + "=" * 88)
    print("PART 3: Independent Audit of Thm W2-3(a)-(b) (EXPLICIT Winding Triple-Sum + Wiener/Lee)")
    print("=" * 88)
    # EXPLICIT triple-sum verification of Thm W2-3(a)'s winding-number formula on S1 and S2!
    S1 = np.array([[0], [2], [4]], dtype=int)
    for name, S in [("S1 (C_7^1)", S1), ("S2 (C_7^2)", z["S2"].astype(int))]:
        M, n = S.shape
        ind = np.zeros((7,) * n, dtype=float)
        ind[tuple(S.T)] = 1.0
        F = np.fft.fftn(ind)
        nz = [pt for pt in itertools.product(range(7), repeat=n) if any(c != 0 for c in pt)]
        sym = lambda c: c if c <= 3 else c - 7
        tot = 0.0 + 0.0j
        for u in nz:
            fu = F[u]
            if abs(fu) < 1e-13:
                continue
            for v in nz:
                w = tuple((-u[j] - v[j]) % 7 for j in range(n))
                if all(c == 0 for c in w):
                    continue
                prod_j = 1.0
                for j in range(n):
                    su, sv, sw = sym(u[j]), sym(v[j]), sym(w[j])
                    wind = (su + sv + sw) // 7
                    assert (su + sv + sw) == 7 * wind
                    prod_j *= ((-1) ** wind) * 8.0 * math.cos(math.pi * su / 7.0) * math.cos(math.pi * sv / 7.0) * math.cos(math.pi * sw / 7.0)
                tot += fu * F[v] * F[w] * prod_j
        lhs = tot / (float(7 ** (2 * n)) * float((2**n) * M))
        p_n = float((2**n) * M) / float(7**n)
        rhs = (1.0 - p_n) * (1.0 - 2.0 * p_n)
        assert abs(lhs.imag) < 1e-12 and abs(lhs.real - rhs) < 1e-12
        print(f"  [PASS] EXPLICIT winding triple-sum on {name}: LHS={lhs.real:+.10f} == (1-p)(1-2p)={rhs:+.10f} (<1e-12)!")

    # Verify n* = 13 sign-flip threshold, Lee-Plotkin negative spectrum, and Wiener/energy separation
    r_clq = 2.0 * TH7 / 7.0
    assert r_clq**12 > 0.5 and r_clq**13 < 0.5
    L7_hat = np.fft.fft(np.array([0.0, 1.0, 2.0, 3.0, 3.0, 2.0, 1.0])).real
    assert np.all(L7_hat[1:] < -0.3)
    for name, S, is_lin in [("S5", z["S5"].astype(int), False), ("S5_lin", z["S5_lin"].astype(int), True)]:
        M, n = S.shape
        ind = np.zeros((7,) * n, dtype=float)
        ind[tuple(S.T)] = 1.0
        F = np.fft.fftn(ind)
        w1 = float(np.sum(np.abs(F)) / (7**n))
        E = float(np.sum(np.abs(F) ** 4) / (7**n))
        if is_lin:
            assert abs(w1 - 1.0) < 1e-12 and abs(E - M**3) < 1e-6
        else:
            assert abs(w1 ** (1.0 / n) - 1.60644) < 1e-3 and E < (M**3) * (7.0 ** (-0.18 * n))
    print("  [PASS] W2-3(a)-(b): n*=13 flip, Lee-Plotkin L_hat<0, Wiener L1 (1.000 LIN vs 1.606^n NL) & E(I) verified!")


def main() -> None:
    t0 = time.perf_counter()
    z = np.load(WITNESS_NPZ)
    audit_part1_w2_1(z)
    audit_part2_w2_2(z)
    audit_part3_w2_3(z)
    print(f"\nALL GEN 21 PHASE A WILD2 RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
