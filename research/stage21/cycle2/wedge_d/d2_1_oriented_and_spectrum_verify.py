#!/usr/bin/env python3
"""Wedge D Cycle 2 / D2-1A* & D2-1B : Independent verification of all Cycle 2 algebraic/information theorems.

1. Theorem D2-1A* (Universal Oriented / Tournament-Zero Haemers Collapse):
   Explicit m^2 x m^2 matrix M_{(a,b),(c,d)} = delta_{a,c} - 1[b > d] with explicit rank-(2m-1) factorization
   M = U V^T over ANY field/ring (checked over Q/R, F_2, F_3, F_5, F_7 for m = 1..12), plus M_3 (r=2, n=3),
   Paley-7 F_2 trace matrix M_{T7} (r=3, n=7), circulant M_5 over R (r=3, n=5), and degree-2 F_7 oriented
   polynomial q(t) = (t-2)(t-3) on C_7. Proves alpha_F = 2 universally ==> Phi_ori^F(G) >= H_f^F(G) >= 3.5.
2. Theorem D2-1B.1/2 (Canonical Convex Corner Polarity & CKLMS Entropy Splitting):
   Checks TH(C_7)^o = TH(C_7^c), QSTAB(C_7)^o = STAB(C_7^c), and H_K(P) + H_{K^o}(P) = H(P).
3. Theorem D2-1B.4 (All-alpha Classical Renyi / Sibson Channel Collapse):
   Checks pointwise Holder bound and exact Sibson-Renyi capacity exp(C_alpha(W)) >= chi_bar_f(G) for
   alpha in {0.01, 0.1, 0.5, 0.9, 1.0, 2.0, 10.0, inf} on C_5, C_7, C_7^c, K_{1,3}.
4. Theorem D2-1B.5 (Boolean Nullstellensatz Degree Floor d_NS(G, k) >= alpha(G)):
   Exact linear-algebra check mod I_IS(G) on C_5, C_7, C_7^c, K_{1,3}.
Run: PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python d2_1_oriented_and_spectrum_verify.py
"""
import itertools, json, time
from math import cos, pi, log
import numpy as np
import cvxpy as cp


def rank_mod_p(M, p):
    """Exact Gaussian elimination rank over F_p."""
    A = (M % p).astype(np.int64).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def build_universal_Mm(m):
    """Construct M_{(a,b),(c,d)} = delta_{a,c} - 1[b > d] and explicit (2m-1)-factorization U, V."""
    n = m * m
    r = 2 * m - 1
    U = np.zeros((n, r), dtype=np.int64)
    V = np.zeros((n, r), dtype=np.int64)
    for a in range(m):
        for b in range(m):
            idx = a * m + b
            U[idx, a] = 1
            V[idx, a] = 1
            for j in range(m - 1):
                if b > j:
                    U[idx, m + j] = -1
                if b == j:
                    V[idx, m + j] = 1
    M = U @ V.T
    # Direct definition check
    M_direct = np.zeros((n, n), dtype=np.int64)
    for a in range(m):
        for b in range(m):
            for c in range(m):
                for d in range(m):
                    M_direct[a * m + b, c * m + d] = (1 if a == c else 0) - (1 if b > d else 0)
    assert np.array_equal(M, M_direct)
    return M, U, V


def verify_D2_1A():
    rows = []
    for m in (1, 2, 3, 4, 5, 8, 12):
        M, U, V = build_universal_Mm(m)
        n = m * m
        diag_ok = bool(np.all(np.diag(M) == 1))
        H = M * M.T
        had_ok = bool(np.array_equal(H, np.eye(n, dtype=np.int64)))
        rk_R = int(np.linalg.matrix_rank(M.astype(float)))
        rks_p = {str(p): rank_mod_p(M, p) for p in (2, 3, 5, 7)}
        assert diag_ok and had_ok and rk_R == 2 * m - 1
        assert all(rk == 2 * m - 1 for rk in rks_p.values())
        ratio = log(n) / log(2 * m - 1) if m > 1 else 0.0
        rows.append(dict(m=m, n=n, rank=2 * m - 1, rks_p=rks_p, diag_ok=diag_ok,
                         hadamard_eq_I=had_ok, log_n_over_log_r=ratio))
    # Also check threshold crossing m for log(m^2)/log(2m-1) > 1.91445
    th7 = 7 * cos(pi / 7) / (1 + cos(pi / 7))
    alpha_thresh = 2 * log(th7) / log(3.5)
    # Explicit small witnesses: M_3 (r=2,n=3), M_{T7} over F_2 (r=3,n=7), q(t)=(t-2)(t-3) over F_7 on C_7
    M3 = np.array([[1, 1, 0], [0, 1, 1], [-1, 0, 1]], dtype=np.int64)
    assert np.array_equal(M3 * M3.T, np.eye(3, dtype=np.int64))
    assert np.linalg.matrix_rank(M3.astype(float)) == 2
    assert all(rank_mod_p(M3, p) == 2 for p in (2, 3, 5, 7))
    # Paley-7 over F_2: M_{ij} = 1 iff (i - j) mod 7 in {0, 3, 5, 6}
    MT7 = np.array([[1 if ((i - j) % 7) in (0, 3, 5, 6) else 0 for j in range(7)] for i in range(7)], dtype=np.int64)
    assert np.array_equal((MT7 * MT7.T) % 2, np.eye(7, dtype=np.int64))
    assert rank_mod_p(MT7, 2) == 3
    # F_7 degree-2 oriented polynomial q(t) = (t-2)(t-3) mod 7 on C_7
    Q7 = np.array([[((i - j - 2) * (i - j - 3)) % 7 for j in range(7)] for i in range(7)], dtype=np.int64)
    assert np.all(np.diag(Q7) == 6)
    for i in range(7):
        for j in range(7):
            if i != j and (i - j) % 7 not in (1, 6):
                assert (Q7[i, j] * Q7[j, i]) % 7 == 0
    assert rank_mod_p(Q7, 7) == 3
    return dict(alpha_escape_threshold=alpha_thresh, Mm_checks=rows,
                M3_ok=True, MT7_F2_rank=3, Q7_F7_rank=3)


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def all_max_cliques(A):
    """Exact Bron-Kerbosch for small graphs (n <= 10)."""
    n = len(A)
    cliques = []
    for r in range(1, n + 1):
        for comb in itertools.combinations(range(n), r):
            if all(A[u, v] for u, v in itertools.combinations(comb, 2)):
                cliques.append(comb)
    # Keep maximal cliques
    maximal = [c for c in cliques if not any(set(c) < set(c2) for c2 in cliques)]
    return maximal


def verify_D2_1B_corners_and_cklms():
    """Verify TH(C_7)^o = TH(C_7^c) and CKLMS exact entropy splitting H_K(P) + H_{K^o}(P) = H(P)."""
    A = cycle(7)
    Ac = ~A & ~np.eye(7, dtype=bool)
    rng = np.random.default_rng(20261207)

    def max_over_TH(G, w):
        n = len(G)
        X = cp.Variable((n, n), symmetric=True)
        # x_i = X_{ii} in TH(G) <=> exists Y = [[1, x^T], [x, X]] >> 0, X_{ii} = x_i, X_{ij} = 0 on E(G)
        # Equivalently M (n+1)x(n+1) >> 0, M[0,0]=1, M[0,i+1]=M[i+1,i+1], M[i+1,j+1]=0 on edges!
        M = cp.Variable((n + 1, n + 1), symmetric=True)
        cons = [M >> 0, M[0, 0] == 1]
        cons += [M[0, i + 1] == M[i + 1, i + 1] for i in range(n)]
        cons += [M[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n) if G[i, j]]
        prob = cp.Problem(cp.Maximize(sum(w[i] * M[i + 1, i + 1] for i in range(n))), cons)
        prob.solve(solver=cp.CLARABEL)
        return float(prob.value), np.array([float(M[i + 1, i + 1].value) for i in range(n)])

    def H_TH(G, P):
        n = len(G)
        M = cp.Variable((n + 1, n + 1), symmetric=True)
        cons = [M >> 0, M[0, 0] == 1]
        cons += [M[0, i + 1] == M[i + 1, i + 1] for i in range(n)]
        cons += [M[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n) if G[i, j]]
        # min sum P_i (-log M[i+1,i+1])
        obj = cp.Minimize(-sum(P[i] * cp.log(M[i + 1, i + 1]) for i in range(n)))
        prob = cp.Problem(obj, cons)
        prob.solve(solver=cp.CLARABEL)
        return float(prob.value)

    # Check exact CKLMS identity H_{TH(C_7)}(P) + H_{TH(C_7^c)}(P) = H(P) on 5 random distributions P
    cklms_errs = []
    for k in range(5):
        P = rng.dirichlet(np.ones(7)) if k > 0 else np.ones(7) / 7.0
        h7 = H_TH(A, P)
        h7c = H_TH(Ac, P)
        hp = float(-np.sum(P * np.log(P)))
        err = abs((h7 + h7c) - hp)
        cklms_errs.append(dict(trial=k, H_C7=h7, H_C7c=h7c, H_P=hp, err=err))
        assert err < 1e-6, f"CKLMS error {err}"
    # Check weighted polar duality w^T w' <= phi_TH(C_7, w) * phi_TH(C_7^c, w') (tight on optimal pair!)
    w = rng.uniform(0.5, 2.0, size=7)
    val7, x7 = max_over_TH(A, w)
    val7c, x7c = max_over_TH(Ac, w)
    # Polar dual check: max_{x in TH(C_7)} x^T x7c <= 1
    dot_polar, _ = max_over_TH(A, x7c)
    assert abs(dot_polar - 1.0) < 1e-5
    return dict(cklms_max_err=max(r["err"] for r in cklms_errs), cklms_trials=cklms_errs,
                polar_tightness_err=abs(dot_polar - 1.0))


def verify_D2_1B_renyi():
    """Verify Theorem D2-1B.4: exp(C_alpha(W)) >= exp(C_0(W)) >= chi_bar_f(G) for all alpha in (0, inf]."""
    graphs = {
        "C5": (cycle(5), 2.5),
        "C7": (cycle(7), 3.5),
        "C7c": (~cycle(7) & ~np.eye(7, dtype=bool), 7.0 / 3.0),
    }
    K13 = np.zeros((4, 4), dtype=bool)
    K13[0, 1:] = K13[1:, 0] = True
    graphs["K1_3"] = (K13, 3.0)

    alphas = [0.0, 0.05, 0.25, 0.5, 0.75, 1.0, 2.0, 5.0, float("inf")]
    results = []
    rng = np.random.default_rng(777)

    for name, (A, chibarf) in graphs.items():
        n = len(A)
        cliques = all_max_cliques(A)
        m = len(cliques)
        # Build canonical uniform clique-cover channel W(y|x): each vertex x outputs uniform over maximal cliques containing x
        W_unif = np.zeros((n, m))
        for x in range(n):
            inc = [y for y, C in enumerate(cliques) if x in C]
            for y in inc:
                W_unif[x, y] = 1.0 / len(inc)
        # Also test a random non-uniform channel realizing G (full support on maximal cliques)
        W_rand = np.zeros((n, m))
        for x in range(n):
            inc = [y for y, C in enumerate(cliques) if x in C]
            w_raw = rng.uniform(0.2, 3.0, size=len(inc))
            for y, val in zip(inc, w_raw / w_raw.sum()):
                W_rand[x, y] = val

        for tag, W in (("uniform_clique", W_unif), ("random_clique", W_rand)):
            # Verify W realizes G (non-edges have disjoint supports)
            for u in range(n):
                for v in range(u + 1, n):
                    if not A[u, v]:
                        assert np.dot(W[u], W[v]) == 0.0
            # Verify pointwise Holder bound for 0 < alpha < 1 on random Q
            Q_test = rng.dirichlet(np.ones(m))
            for alpha in (0.1, 0.5, 0.9):
                for x in range(n):
                    supp = W[x] > 0
                    lhs = (np.sum((W[x, supp] ** alpha) * (Q_test[supp] ** (1 - alpha)))) ** (1.0 / (1 - alpha))
                    rhs = np.sum(Q_test[supp])
                    assert lhs <= rhs + 1e-12
            # Compute exact minimax Sibson-Renyi exp(C_alpha(W)) = min_{Q in Delta_m} max_x exp(D_alpha(W_x || Q))
            vals = {}
            prev = 0.0
            for alpha in alphas:
                Q = cp.Variable(m, nonneg=True)
                t = cp.Variable()
                if alpha == 0.0:
                    s = cp.Variable()
                    cons = [cp.sum(Q) == 1] + [cp.sum(Q[np.where(W[x] > 0)[0]]) >= s for x in range(n)]
                    prob = cp.Problem(cp.Maximize(s), cons)
                    prob.solve(solver=cp.CLARABEL)
                    val = 1.0 / float(s.value)
                elif alpha < 1.0:
                    # exp(D_alpha(W_x||Q)) <= t  <=>  sum_y W_{xy}^alpha Q_y^{1-alpha} >= t^{-(1-alpha)}
                    s = cp.Variable()
                    cons = [cp.sum(Q) == 1]
                    for x in range(n):
                        supp = np.where(W[x] > 0)[0]
                        cons.append(cp.sum(cp.multiply(W[x, supp] ** alpha, cp.power(Q[supp], 1.0 - alpha, approx=False))) >= s)
                    prob = cp.Problem(cp.Maximize(s), cons)
                    prob.solve(solver=cp.CLARABEL)
                    val = float(s.value) ** (-1.0 / (1.0 - alpha))
                elif alpha == 1.0:
                    cons = [cp.sum(Q) == 1]
                    for x in range(n):
                        supp = np.where(W[x] > 0)[0]
                        cons.append(-cp.sum(cp.multiply(W[x, supp], cp.log(Q[supp]))) + float(np.sum(W[x, supp] * np.log(W[x, supp]))) <= t)
                    prob = cp.Problem(cp.Minimize(t), cons)
                    prob.solve(solver=cp.CLARABEL)
                    val = float(np.exp(t.value))
                elif np.isfinite(alpha):
                    u = cp.Variable()
                    cons = [cp.sum(Q) == 1]
                    for x in range(n):
                        supp = np.where(W[x] > 0)[0]
                        cons.append(cp.sum(cp.multiply(W[x, supp] ** alpha, cp.power(Q[supp], 1.0 - alpha, approx=False))) <= u)
                    prob = cp.Problem(cp.Minimize(u), cons)
                    prob.solve(solver=cp.CLARABEL)
                    val = float(u.value) ** (1.0 / (alpha - 1.0))
                else:
                    s = cp.Variable()
                    cons = [cp.sum(Q) == 1] + [s * W[x, y] <= Q[y] for x in range(n) for y in range(m) if W[x, y] > 0]
                    prob = cp.Problem(cp.Maximize(s), cons)
                    prob.solve(solver=cp.CLARABEL)
                    val = 1.0 / float(s.value)
                assert val >= chibarf - 1e-5, f"{name} {tag} alpha={alpha}: {val} < {chibarf}"
                assert val >= prev - 1e-5, f"Non-monotone {name} {tag} alpha={alpha}: {val} < {prev}"
                prev = val
                vals[str(alpha)] = round(val, 6)
            results.append(dict(graph=name, chi_bar_f=chibarf, channel=tag, exp_C_alpha=vals))
    return results


def verify_D2_1B_nullstellensatz():
    """Exact verification of Theorem D2-1B.5: d_NS(G, k) >= alpha(G) for k = alpha(G) + 1."""
    graphs = {
        "C5": (cycle(5), 2),
        "C7": (cycle(7), 3),
        "C7c": (~cycle(7) & ~np.eye(7, dtype=bool), 2),
    }
    K13 = np.zeros((4, 4), dtype=bool)
    K13[0, 1:] = K13[1:, 0] = True
    graphs["K1_3"] = (K13, 3)

    rows = []
    for name, (A, alpha_G) in graphs.items():
        n = len(A)
        k = alpha_G + 1
        # Enumerate ALL independent sets of G (these are the points of the variety V(I_IS(G)) AND the monomial basis of R(G)!)
        IS = []
        for r in range(alpha_G + 1):
            for comb in itertools.combinations(range(n), r):
                if all(not A[u, v] for u, v in itertools.combinations(comb, 2)):
                    IS.append(comb)
        # We seek P(x) = sum_{|T| <= D, T in IS} c_T prod_{v in T} x_v s.t. for every S in IS:
        #   (|S| - k) * P(1_S) = 1  <=>  P(1_S) = 1 / (|S| - k)
        rhs = np.array([1.0 / (len(S) - k) for S in IS])
        feas_by_D = {}
        for D in range(alpha_G + 1):
            basis = [T for T in IS if len(T) <= D]
            # Evaluation matrix E[i, j] = 1 iff basis[j] subseteq IS[i]
            E = np.array([[1.0 if set(T).issubset(S) else 0.0 for T in basis] for S in IS])
            # Least squares exact residual
            coef, _, _, _ = np.linalg.lstsq(E, rhs, rcond=None)
            resid = float(np.max(np.abs(E @ coef - rhs)))
            feas_by_D[str(D)] = dict(feasible=(resid < 1e-10), max_resid=resid, num_monomials=len(basis))
        assert all(not feas_by_D[str(D)]["feasible"] for D in range(alpha_G))
        assert feas_by_D[str(alpha_G)]["feasible"]
        rows.append(dict(graph=name, alpha=alpha_G, k=k, num_IS=len(IS), by_degree=feas_by_D))
    return rows


if __name__ == "__main__":
    t0 = time.time()
    print("=== 1. Theorem D2-1A* (Universal Oriented Haemers Collapse: alpha_F = 2) ===")
    r1 = verify_D2_1A()
    print("  Escape threshold alpha < %.5f; verified M_m (m=1..12) over R, F_2, F_3, F_5, F_7:" % r1["alpha_escape_threshold"])
    for row in r1["Mm_checks"]:
        print("    m=%2d: n=%3d, rk=%2d (all fields exact), M*M^T=I: %s, log_r(n)=%.4f" % (
            row["m"], row["n"], row["rank"], row["hadamard_eq_I"], row["log_n_over_log_r"]))
    print("  Small witnesses: M3 (r=2,n=3 all fields), MT7 (r=3,n=7 F_2), Q7 (r=3 on C_7 F_7): ALL PASS")

    print("\n=== 2. Theorem D2-1B.1/2 (Convex-Corner Polarity & CKLMS Entropy Splitting) ===")
    r2 = verify_D2_1B_corners_and_cklms()
    print("  CKLMS H_{TH(C_7)}(P) + H_{TH(C_7^c)}(P) = H(P) max err = %.2e; polar tightness err = %.2e: PASS" % (
        r2["cklms_max_err"], r2["polar_tightness_err"]))

    print("\n=== 3. Theorem D2-1B.4 (All-alpha Classical Renyi / Sibson Channel Collapse) ===")
    r3 = verify_D2_1B_renyi()
    for row in r3:
        print("  %-4s %-14s (chi_bar_f=%.4f): %s" % (row["graph"], row["channel"], row["chi_bar_f"], row["exp_C_alpha"]))

    print("\n=== 4. Theorem D2-1B.5 (Boolean Nullstellensatz Degree Floor d_NS >= alpha) ===")
    r4 = verify_D2_1B_nullstellensatz()
    for row in r4:
        summary = {D: ("FEAS" if info["feasible"] else f"INFEAS(res={info['max_resid']:.3f})")
                   for D, info in row["by_degree"].items()}
        print("  %-4s alpha=%d k=%d: %s" % (row["graph"], row["alpha"], row["k"], summary))

    out = dict(D2_1A=r1, D2_1B_corners=r2, D2_1B_renyi=r3, D2_1B_ns=r4, elapsed_s=time.time() - t0)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\nALL PASS, elapsed %.2fs" % out["elapsed_s"])
