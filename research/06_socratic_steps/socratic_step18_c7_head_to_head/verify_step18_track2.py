"""Zero-shared-code independent verifier for Socratic Step 18 Track 2 (Global Duals).

Imports ZERO code from Track 2 scripts and independently certifies:
  - Theorem 2A-1 (PSD principal-minor / Schatten-theta collapse >= vartheta(G))
  - Theorem 2A-2 (Diagonal sign-averaging, OR-product trap, SymPy permanent & S_3 immanant kills)
  - Theorem 2B-1 & 2B-2 (F_7 Hilbert function, min_deg(P|_B=0), CLP threshold, Lovasz isometry U_I^* U_I = I)
  - Theorem 2C-1 (SymPy exact Sigma_q B_q = 2 I_q, det(B_q)=2, + standalone HIGHS Void-Schrijver snap at n=4)
"""
from __future__ import annotations

import itertools
import math

import cvxpy as cp
import numpy as np
import sympy as sp
from ortools.sat.python import cp_model


def check_thm_2a1() -> None:
    print("=== [1/4] Independent Audit: Theorem 2A-1 (PSD Fitting Matrix Spectral Ceiling & Schatten-theta) ===")
    # Build C_5, C_7, C_7^c, G_27 adjacency matrices
    def cycle_adj(q: int, comp: bool = False) -> np.ndarray:
        A = np.zeros((q, q))
        for i in range(q):
            for j in range(q):
                if i == j:
                    continue
                is_edge = min((i - j) % q, (j - i) % q) == 1
                if (not comp and is_edge) or (comp and not is_edge):
                    A[i, j] = 1.0
        return A

    # G_27 = srg(27, 10, 1, 5)
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    A27 = np.zeros((27, 27))
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            a, b = (u, v) if u[0] <= v[0] else (v, u)
            adj = (
                (a[0] == "a" and b[0] == "b" and a[1] != b[1])
                or (a[0] in ("a", "b") and b[0] == "c" and a[1] in (b[1], b[2]))
                or (a[0] == "c" and b[0] == "c" and len({a[1], a[2]} & {b[1], b[2]}) == 0)
            )
            if adj:
                A27[i, j] = 1.0

    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    targets = [
        ("C_5", cycle_adj(5, False), math.sqrt(5.0), math.sqrt(5.0)),
        ("C_7", cycle_adj(7, False), th7, 7.0 / th7),
        ("C_7^c", cycle_adj(7, True), 7.0 / th7, th7),
        ("G_27", A27, 9.0, 3.0),
    ]
    for name, A, th_g, th_gbar in targets:
        n = A.shape[0]
        M = cp.Variable((n, n), symmetric=True)
        lam = cp.Variable()
        cons = [M >> 0, lam * np.eye(n) - M >> 0]
        for i in range(n):
            cons.append(M[i, i] == 1.0)
            for j in range(i + 1, n):
                if A[i, j] == 0.0:
                    cons.append(M[i, j] == 0.0)
        # Note: we want MAX lambda_max(M) over PSD fitting M! Wait: lambda_max is convex, so maximize via
        # maximizing 1^T M 1 / n (by vertex-transitivity, optimal M is Aut(G)-invariant with top eig along 1!)
        prob = cp.Problem(cp.Maximize(cp.sum(M) / n), [c for c in cons if c is not cons[1]])
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        lmax = float(np.max(np.linalg.eigvalsh(M.value)))
        assert abs(lmax - th_gbar) < 1e-7, f"{name}: lmax={lmax} vs {th_gbar}"
        # Check min_{theta in (0,1]} Tr(M^theta) >= th_g
        ev = np.maximum(np.linalg.eigvalsh(M.value), 0.0)
        ev_pos = ev[ev > 1e-9]
        min_tr = min(float(np.sum(ev_pos ** th)) for th in np.linspace(0.01, 1.0, 200))
        assert min_tr >= th_g - 1e-6
        print(f"  [PASS] {name}: max_lmax(M)={lmax:.6f} == th(G^c)={th_gbar:.6f}, min Tr(M^th)={min_tr:.4f} >= th(G)={th_g:.4f}")


def check_thm_2a2() -> None:
    print("=== [2/4] Independent Audit: Theorem 2A-2 (Sign-Avg, OR-Trap, SymPy Permanent & S_3 Immanant) ===")
    # 1. SymPy K_2 permanent non-submultiplicativity
    M2 = sp.Matrix([[1, sp.I], [sp.I, 1]])
    assert sp.expand(M2[0, 0]*M2[1, 1] + M2[0, 1]*M2[1, 0]) == 0  # per(M2) == 0
    M4 = sp.kronecker_product(M2, M2)
    # Check 2x2 principal submatrix on rows/cols [0, 3]: [[1, -1], [-1, 1]] -> per = 1 + 1 = 2!
    sub2 = M4.extract([0, 3], [0, 3])
    assert sp.expand(sub2[0, 0]*sub2[1, 1] + sub2[0, 1]*sub2[1, 0]) == 2

    # 2. SymPy K_3 S_3-immanant (2,1) (character chi(e)=2, chi(transp)=0, chi(3-cyc)=-1)
    w = sp.exp(2 * sp.I * sp.pi / 3)
    M3 = sp.Matrix([[1, w, w], [w, 1, w], [w, w, 1]])
    def imm21(A):
        # 2*a00*a11*a22 - a01*a12*a20 - a02*a10*a21
        return sp.simplify(2*A[0, 0]*A[1, 1]*A[2, 2] - A[0, 1]*A[1, 2]*A[2, 0] - A[0, 2]*A[1, 0]*A[2, 1])
    assert imm21(M3) == 0
    M9 = sp.kronecker_product(M3, M3)
    # Principal submatrix on (0,0)=0, (0,1)=1, (1,2)=5
    sub3 = M9.extract([0, 1, 5], [0, 1, 5])
    val_imm = abs(complex(imm21(sub3).evalf()))
    assert abs(val_imm - 2.0 * math.sqrt(3.0)) < 1e-10, f"Expected 2*sqrt(3), got {val_imm}"

    # 3. Diagonal sign-averaging E_D[D M D] == I_5
    rng = np.random.default_rng(1802)
    M_rand = rng.standard_normal((5, 5))
    np.fill_diagonal(M_rand, 1.0)
    avg = np.zeros((5, 5))
    for signs in itertools.product([-1.0, 1.0], repeat=5):
        D = np.diag(signs)
        avg += D @ M_rand @ D
    avg /= 32.0
    assert float(np.max(np.abs(avg - np.eye(5)))) < 1e-15

    # 4. OR-product trap on X_5 kron X_5 restricted to C_5^2 optimal 5-IS
    X5 = np.array([[1 if min((i - j) % 5, (j - i) % 5) != 1 else 0 for j in range(5)] for i in range(5)])
    X25 = np.kron(X5, X5)
    is5 = [a * 5 + (2 * a) % 5 for a in range(5)]
    sub_is = X25[np.ix_(is5, is5)]
    assert int(np.sum(sub_is == 1)) == 5 and int(np.sum(sub_is == 0)) == 20
    print(f"  [PASS] SymPy per(M2)=0 vs per(sub2(M2^2))=2; imm21(M3)=0 vs |imm21(sub3(M3^2))|={val_imm:.6f}; X5^2 on 5-IS has 20/25 zeros")


def check_thm_2b() -> None:
    print("=== [3/4] Independent Audit: Theorems 2B-1 & 2B-2 (Hilbert fn, min_deg, CLP, Lovasz Isometry) ===")
    # 1. Exact CLP threshold alpha_* for Z_7^n where dim V_D < vartheta_7^n
    # Generating function of degree distribution on {0..6}^n is ((1 - t^7)/(1 - t))^n.
    # Rate rho_7(alpha) = inf_{t in (0,1)} (1 + t + ... + t^6) / t^{6*alpha}.
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    def rho7(alpha: float) -> float:
        # minimize log(sum_{k=0}^6 t^k) - 6*alpha*log(t) over t in (0, 1)
        ts = np.linspace(1e-4, 0.9999, 50000)
        vals = (1.0 + ts + ts**2 + ts**3 + ts**4 + ts**5 + ts**6) / (ts ** (6.0 * alpha))
        return float(np.min(vals))
    assert abs(rho7(1.0 / 3.0) - 6.1562) < 1e-3
    assert rho7(0.12640) < th7 + 1e-3 and rho7(0.12650) > th7 - 1e-3

    # 2. Exact F_7 Hilbert function of C_7^2 I_10 & min_deg(P|_B = 0)
    m = cp_model.CpModel()
    xv = {(a, b): m.NewBoolVar(f"x_{a}_{b}") for a in range(7) for b in range(7)}
    for a in range(7):
        for b in range(7):
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    if (da, db) > (0, 0):
                        m.Add(xv[(a, b)] + xv[((a + da) % 7, (b + db) % 7)] <= 1)
    m.Maximize(sum(xv.values()))
    sol = cp_model.CpSolver()
    sol.parameters.num_search_workers = 1
    sol.parameters.random_seed = 42
    assert sol.Solve(m) == cp_model.OPTIMAL
    i10 = sorted([pt for pt, var in xv.items() if sol.Value(var) == 1])
    assert len(i10) == 10

    def rank_mod7(mat: np.ndarray) -> int:
        A = mat.copy() % 7
        rows, cols = A.shape
        rk = 0
        for c in range(cols):
            piv = next((r for r in range(rk, rows) if A[r, c] != 0), None)
            if piv is None:
                continue
            A[[rk, piv]] = A[[piv, rk]]
            inv = pow(int(A[rk, c]), -1, 7)
            A[rk] = (A[rk] * inv) % 7
            for r in range(rows):
                if r != rk and A[r, c] != 0:
                    A[r] = (A[r] - A[r, c] * A[rk]) % 7
            rk += 1
        return rk

    hilb = []
    for d in range(4):
        mons = [(e0, e1) for e0 in range(7) for e1 in range(7) if e0 + e1 <= d]
        E = np.array([[(pow(x, e0, 7) * pow(y, e1, 7)) % 7 for e0, e1 in mons] for x, y in i10], dtype=np.int64)
        hilb.append(rank_mod7(E))
    assert hilb[:3] == [1, 3, 6] and hilb[3] in (9, 10), f"Unexpected Hilbert fn {hilb}"

    # Check min degree of nonzero P in F_7[x,y] vanishing on B = Z_7^2 \ I_10 (rank of eval on B < #mons)
    B_pts = sorted(set(itertools.product(range(7), repeat=2)) - set(i10))
    min_deg_supp = None
    for d in range(13):
        mons = [(e0, e1) for e0 in range(7) for e1 in range(7) if e0 + e1 <= d]
        EB = np.array([[(pow(x, e0, 7) * pow(y, e1, 7)) % 7 for e0, e1 in mons] for x, y in B_pts], dtype=np.int64)
        if rank_mod7(EB) < len(mons):
            min_deg_supp = d
            break
    assert min_deg_supp == 9, f"Expected min_deg=9 on C_7^2, got {min_deg_supp}"

    # 3. Theorem 2B-2: Exact Lovasz isometry U_I^* U_I == I_{|I|} on C_7^2 I_10 AND Gate G1 keyed-flat C_5^4
    def verify_isometry(q: int, d: int, pts: list[tuple[int, ...]]) -> float:
        c = [math.cos(2.0 * math.pi * k / q) for k in range(q)]
        cmin = min(c)
        th = -q * cmin / (1.0 - cmin)
        w1 = [(c[k] - cmin) / (1.0 - cmin) for k in range(q)]
        core_vals = [k for k in range(q) if w1[k] > 1e-12]
        xis = np.array(list(itertools.product(core_vals, repeat=d)), dtype=np.int64)
        ws = np.array([math.prod(w1[int(v)] for v in xi) for xi in xis], dtype=np.float64)
        P = np.array(pts, dtype=np.int64)
        U = (np.sqrt(ws / (th ** d))[:, None]) * np.exp(-2j * np.pi * ((xis @ P.T) % q) / q)
        return float(np.max(np.abs(U.conj().T @ U - np.eye(len(pts)))))

    err_c72 = verify_isometry(7, 2, i10)
    s_key = [0, 0, 1, 0, 2]
    kf_c54 = [(a, (2 * a) % 5, b, (2 * b + s_key[a]) % 5) for a in range(5) for b in range(5)]
    err_kf = verify_isometry(5, 4, kf_c54)
    assert err_c72 < 1e-13 and err_kf < 1e-13
    print(f"  [PASS] rho7(1/3)={rho7(1/3):.4f}; C_7^2 Hilbert={hilb}, min_deg(P|_B=0)={min_deg_supp}; U_I^*U_I err: C7^2={err_c72:.1e}, KF-C5^4={err_kf:.1e}")


def check_thm_2c1() -> None:
    print("=== [4/4] Independent Audit: Theorem 2C-1 (SymPy Sigma_q B_q = 2 I_q & HIGHS Void-Schrijver Snap) ===")
    for q in (5, 7):
        B = sp.Matrix(q, q, lambda y, x: 1 if (y - x) % q in (0, 1) else 0)
        Sig = sp.Matrix(q, q, lambda x, y: (-1) ** ((x - y) % q))
        assert Sig * B == 2 * sp.eye(q), f"Sigma_{q} B_{q} != 2 I"
        assert Sig * sp.ones(q, 1) == sp.ones(q, 1), f"Sigma_{q} 1 != 1"
        assert B.det() == 2, f"det(B_{q}) != 2"

    # Standalone Void-Schrijver LP on C_7^n (n = 1, 2, 3, 4) using B_n-orbit reduction!
    # Variables: g_j = tau(P_0 P_a) / tau(P_0) for B_n-orbit j of a in Z_7^n (g_0 = 1, g|_E = 0, g >= 0, g_hat >= 0)
    # Wait: tau(F_0 F_a) = sum_{u, v in {0,1}^n} tau(P_{-u} P_{a-v}) = tau(P_0) * sum_{u,v in {0,1}^n} g(a + u - v)!
    # Since tau(P_0) = lam / 7^n and p_F = 2^n * tau(P_0) = (2^n / 7^n) lam:
    # G_W(a) = 1 - 2 p_F + tau(F_0 F_a) >= 0  <==>  7^n / lam - 2^{n+1} + sum_{u,v in {0,1}^n} g(a + u - v) >= 0!
    # Wait: let x_j = lam * g_j / 7^n (= tau(P_0 P_a)!!). Then x_0 = lam / 7^n, maximize 7^n * x_0 (= lam) subject to:
    #   x_j >= 0, x|_E = 0, x_hat >= 0,
    #   (Normalization) sum_{a in Z_7^n} x(a) <= x_0 * lam? No: in Schrijver, tau(P_0) = x_0 and sum_a tau(P_0 P_a) >= ...
    #   Wait: in standard Schrijver primal (with y(a) = tau(P_0 P_a) / tau(P_0)^2? No, with z(a) = (7^n/lam) * (tau(P_0 P_a) / tau(P_0))):
    #   Let z(a) = tau(P_0 P_a) / tau(P_0) in [0, 1], z(0) = 1, z|_E = 0, z_hat >= 0, and alpha <= sum_a z(a) = z_hat(0) (= lam)!
    #   Wait: check tau(P_0) = lam / 7^n = z_hat(0) / 7^n!
    #   Then p_F = (2/7)^n * z_hat(0), and tau(F_0 F_a) = (z_hat(0) / 7^n) * sum_{u,v in {0,1}^n} z(a + u - v)
    #   Wait: tau(F_0 F_a) is QUADRATIC in z if we multiply z_hat(0) * z(a)!
    #   LINEARIZE with y(a) := tau(P_0 P_a) = (lam / 7^n) z(a)!!
    #   Check ALL constraints in y(a) = tau(P_0 P_a):
    #     - y(0) = tau(P_0) = lam / 7^n  ==>  objective = maximize 7^n * y(0) = lam!
    #     - y(a) >= 0, y|_E = 0, y_hat >= 0 (PSD of moment matrix!)
    #     - Cauchy-Schwarz / sum_x P_x = lam I  ==>  y_hat(0) = sum_a y(a) = tau(P_0 * lam I) = lam * y(0) = 7^n y(0)^2!
    #       Wait: in Schrijver, instead of quadratic y_hat(0) = 7^n y(0)^2, fix lam (bisect) or substitute y_hat(0) = lam * y(0)
    #       with y(0) = lam / 7^n FIXED -> wait: at FIXED lam, y(0) = lam/7^n AND sum_a y(a) = lam^2/7^n IS 100% LINEAR!!
    #     - AND G_W(a) = 1 - 2 * 2^n * y(0) + sum_{u,v in {0,1}^n} y(a + u - v) >= 0 IS 100% LINEAR!!
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    expected_vs = {1: 3.184623, 2: 10.724544, 3: 36.344888, 4: th7 ** 4}
    for n in (1, 2, 3, 4):
        orbs = {}
        for x in itertools.product(range(7), repeat=n):
            canon = tuple(sorted(min(v, 7 - v) for v in x))
            orbs.setdefault(canon, []).append(x)
        keys = sorted(orbs.keys())
        m = len(keys)
        k2i = {k: j for j, k in enumerate(keys)}
        sizes = np.array([len(orbs[k]) for k in keys], dtype=np.float64)
        F = np.zeros((m, m), dtype=np.float64)
        for i, ki in enumerate(keys):
            rep = np.array(ki, dtype=np.int64)
            for j, kj in enumerate(keys):
                pts = np.array(orbs[kj], dtype=np.int64)
                F[i, j] = float(np.sum(np.cos(2.0 * np.pi * ((pts @ rep) % 7) / 7.0)))
        edge_idx = [j for j, k in enumerate(keys) if any(v > 0 for v in k) and max(k) <= 1]
        # Precompute box-overlap row for each orbit rep a: sum_{u,v in {0,1}^n} y(a + u - v)
        # Note u - v in {-1, 0, 1}^n with multiplicity 2^{n - wt(d)}!
        box_diffs = []
        for d in itertools.product([-1, 0, 1], repeat=n):
            wt = sum(1 for c in d if c != 0)
            box_diffs.append((d, float(2 ** (n - wt))))
        W_mat = np.zeros((m, m), dtype=np.float64)
        for i, ki in enumerate(keys):
            for d, mult in box_diffs:
                pt = tuple((ki[t] + d[t]) % 7 for t in range(n))
                canon = tuple(sorted(min(v, 7 - v) for v in pt))
                W_mat[i, k2i[canon]] += mult

        def is_feasible(lam: float, eq_mode: bool = False) -> bool:
            y = cp.Variable(m, nonneg=True)
            cons = [
                y[0] == lam / (7.0 ** n),
                (sizes @ y == (lam * lam) / (7.0 ** n)) if eq_mode else (sizes @ y >= (lam * lam) / (7.0 ** n)),
                F @ y >= 0.0,
                1.0 - (2.0 ** (n + 1)) * y[0] + W_mat @ y >= 0.0,
            ]
            for j in edge_idx:
                cons.append(y[j] == 0.0)
            p = cp.Problem(cp.Minimize(0), cons)
            p.solve(solver=cp.HIGHS)
            return p.status == cp.OPTIMAL

        lo, hi = 1.0, (th7 ** n) + 0.05
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            if is_feasible(mid, eq_mode=False):
                lo = mid
            else:
                hi = mid
        val = 0.5 * (lo + hi)
        assert abs(val - expected_vs[n]) < 1e-4, f"C_7^{n}: expected {expected_vs[n]}, got {val}"
        if n == 4:
            # Verify even strict equality sum_a tau(P_0 P_a) == lam^2 / 7^4 snaps identically to th7^4!
            assert is_feasible(th7 ** 4 - 1e-6, eq_mode=True), "Equality mode failed to snap at n=4"
        print(f"  [PASS] SymPy det(B_5)=det(B_7)=2 & Void-Schrijver(C_7^{n}) = {val:.6f} (root={val**(1/n):.6f}, th^{n}={th7**n:.6f})")


def main() -> None:
    check_thm_2a1()
    check_thm_2a2()
    check_thm_2b()
    check_thm_2c1()
    print("\nALL 4/4 INDEPENDENT ZERO-SHARED-CODE AUDITS FOR TRACK 2 PASSED WITH 0 ERRORS!")


if __name__ == "__main__":
    main()
