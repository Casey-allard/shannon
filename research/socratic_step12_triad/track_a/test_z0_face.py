"""
Track A - Attack 1: Exact Analysis of Theorem 11.1 on the Lovasz Face Z_0(C_q^n).
Exact universal Level-1 Tracial Moment constraints for ANY (possibly non-commuting!) projections
{Q_i} in ANY tracial von Neumann algebra (M, tau):
  - G_{ij} = tau(Q_i Q_j) = tau(Q_i Q_j Q_i) is ALWAYS REAL, SYMMETRIC, PSD, and >= 0!
  - G_{00} = 1, G_{ii} = G_{0i} = tau(Q_i) in [0, 1].
  - Universal non-commutative 2-point bounds: 0 <= G_{ij} <= min(G_{0i}, G_{0j}) and G_{0i} + G_{0j} - G_{ij} <= 1.
  - Linear edge relations: A_real @ G == 0, equivalently G = N Y N^T with Y >> 0 real symmetric.
"""
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize
from itertools import product

def lovasz_theta(q):
    return q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))

def get_z0_modes(q, n):
    h = q // 2
    z0 = [xi for xi in product(range(q), repeat=n)
          if any(c != 0 for c in xi) and any(c == h or c == q - h for c in xi)]
    edges = [s for s in product([-1, 0, 1], repeat=n) if any(c != 0 for c in s)]
    return z0, edges

def build_real_A_and_nullspace(q, n):
    th = lovasz_theta(q)
    rhs0 = (q**n) / (th**n) - 1.0
    z0, edges = get_z0_modes(q, n)
    m = len(z0)
    rows = []
    # s = 0: -rhs0 * I + sum Q_i = 0
    r0 = np.ones(m + 1, dtype=float)
    r0[0] = -rhs0
    rows.append(r0)
    # Pair s and -s into cos and sin rows (100% exact real equivalent of A @ G = 0 for real G)
    seen = set()
    for s in edges:
        neg_s = tuple(-c for c in s)
        if neg_s in seen:
            continue
        seen.add(s)
        rc = np.zeros(m + 1, dtype=float)
        rs = np.zeros(m + 1, dtype=float)
        rc[0] = 1.0
        rs[0] = 0.0
        for idx, xi in enumerate(z0):
            ang = 2.0 * np.pi * (sum(xi[d] * s[d] for d in range(n)) % q) / q
            rc[idx + 1] = np.cos(ang)
            rs[idx + 1] = np.sin(ang)
        rows.append(rc)
        rows.append(rs)
    A = np.array(rows)
    U, S, Vt = np.linalg.svd(A, full_matrices=True)
    rk = int(np.sum(S > 1e-10))
    N = Vt[rk:].T  # (m+1, nullity) real orthonormal columns, A @ N == 0
    return A, N, z0, edges, rhs0

def safe_solve(prob):
    for slv in [cp.CLARABEL, cp.SCS]:
        try:
            if slv == cp.SCS:
                prob.solve(solver=slv, eps=1e-10, max_iters=30000)
            else:
                prob.solve(solver=slv)
            if prob.status not in ('solver_error', None):
                return prob.status, str(slv)
        except Exception:
            continue
    return 'error', 'none'

def solve_level1(q, n, use_2pt_ineq=True):
    A, N, z0, edges, rhs0 = build_real_A_and_nullspace(q, n)
    m = len(z0)
    d = N.shape[1]
    Y = cp.Variable((d, d), symmetric=True)
    G = N @ Y @ N.T
    cons = [Y >> 0, G[0, 0] == 1.0]
    for i in range(1, m + 1):
        cons.append(G[i, i] == G[0, i])
    if use_2pt_ineq:
        cons.append(G >= 0.0)
        for i in range(1, m + 1):
            for j in range(i + 1, m + 1):
                cons.append(G[i, j] <= G[0, i])
                cons.append(G[i, j] <= G[0, j])
                cons.append(G[0, i] + G[0, j] - G[i, j] <= 1.0)
    prob = cp.Problem(cp.Minimize(cp.trace(Y)), cons)
    st, slv = safe_solve(prob)
    if st in ('optimal', 'optimal_inaccurate') and Y.value is not None:
        Gval = N @ Y.value @ N.T
        res = np.max(np.abs(A @ Gval))
        diag = np.diag(Gval)[1:]
        err_diag = np.max(np.abs(diag - Gval[0, 1:]))
        me = np.linalg.eigvalsh(Y.value).min()
        return st, slv, res, err_diag, me, diag, Gval, rhs0
    return st, slv, None, None, None, None, None, rhs0

def run_level1_suite():
    print("=== EXACT UNIVERSAL LEVEL-1 TRACIAL MOMENT SDP ON Z_0(C_q^n) ===")
    for (q, n) in [(7, 1), (5, 2), (7, 2)]:
        for use_2pt in [False, True]:
            st, slv, res, ed, me, diag, Gval, rhs0 = solve_level1(q, n, use_2pt_ineq=use_2pt)
            tag = "with_2pt" if use_2pt else "psd_only"
            if diag is not None:
                print(f"C_{q}^{n} [{tag:8s}]: {st}({slv}) | sum={diag.sum():.6f} (tgt {rhs0:.6f}) | lin_res={res:.2e} | diag_err={ed:.2e} | min_eig={me:.2e} | range=[{diag.min():.4f}, {diag.max():.4f}]")
            else:
                print(f"C_{q}^{n} [{tag:8s}]: {st}({slv}) | tgt={rhs0:.6f}")

def run_c7_2_diagnostics():
    q, n = 7, 2
    A, N, z0, edges, rhs0 = build_real_A_and_nullspace(q, n)
    m = len(z0)
    d = N.shape[1]
    print(f"\n=== Z_0(C_7^2) DETAILED GEOMETRY (m={m}, rank(A)={m+1-d}, nullity={d}, rhs0={rhs0:.8f}) ===")
    orbits = {}
    for idx, xi in enumerate(z0):
        o = tuple(sorted([min(c, 7 - c) for c in xi]))
        orbits.setdefault(o, []).append(idx + 1)

    Y = cp.Variable((d, d), symmetric=True)
    G = N @ Y @ N.T
    cons = [Y >> 0, G[0, 0] == 1.0, G >= 0.0]
    for i in range(1, m + 1):
        cons.append(G[i, i] == G[0, i])
        for j in range(i + 1, m + 1):
            cons.append(G[i, j] <= G[0, i])
            cons.append(G[i, j] <= G[0, j])
            cons.append(G[0, i] + G[0, j] - G[i, j] <= 1.0)

    for name, idxs in sorted(orbits.items()):
        avg = cp.sum([G[0, i] for i in idxs]) / len(idxs)
        p1 = cp.Problem(cp.Minimize(avg), cons); st1, sl1 = safe_solve(p1)
        p2 = cp.Problem(cp.Maximize(avg), cons); st2, sl2 = safe_solve(p2)
        print(f"  Orbit {name} (sz {len(idxs)}): avg tau(Q) in [{p1.value:.6f} ({st1}), {p2.value:.6f} ({st2})]")

    # Test pure {0, +-3}^2 (8 modes)!
    cons_p3 = cons + [G[0, i] == 0.0 for o in [(1, 3), (2, 3)] for i in orbits[o]]
    p_p3 = cp.Problem(cp.Minimize(cp.trace(Y)), cons_p3)
    st_p3, sl_p3 = safe_solve(p_p3)
    print(f"  Pure {{0, +-3}}^2 (8 modes, no mixed): {st_p3} ({sl_p3})")
    if st_p3 in ('optimal', 'optimal_inaccurate') and Y.value is not None:
        G_p3 = N @ Y.value @ N.T
        print(f"    -> tau_axis={G_p3[0, orbits[(0,3)][0]]:.6f}, tau_pure3={G_p3[0, orbits[(3,3)][0]]:.6f}, min_eig={np.linalg.eigvalsh(Y.value).min():.2e}")
        # Print submatrix of G_p3 on the 9 modes {0} U {0,+-3}^2!
        sub = [0] + orbits[(0, 3)] + orbits[(3, 3)]
        print("    Submatrix G on {0, axis(4), pure3(4)}:")
        print(np.round(G_p3[np.ix_(sub, sub)], 4))

    # Also test WITHOUT 2-pt inequalities on pure {0, +-3}^2
    cons_p3_raw = [Y >> 0, G[0, 0] == 1.0] + [G[i, i] == G[0, i] for i in range(1, m + 1)] + [G[0, i] == 0.0 for o in [(1, 3), (2, 3)] for i in orbits[o]]
    p_p3r = cp.Problem(cp.Minimize(cp.trace(Y)), cons_p3_raw)
    st_p3r, sl_p3r = safe_solve(p_p3r)
    print(f"  Pure {{0, +-3}}^2 (PSD only, no 2pt): {st_p3r} ({sl_p3r})")

def run_direct_matrix_search():
    """Direct Grassmannian L-BFGS search for non-commuting projections Q(xi) in M_b(C) on Z_0(C_7^2)."""
    q, n = 7, 2
    th = lovasz_theta(q)
    rhs0 = (q**n) / (th**n) - 1.0
    z0, edges = get_z0_modes(q, n)
    m = len(z0)
    omega = np.exp(2j * np.pi / q)

    P = np.zeros((len(edges) + 1, m), dtype=complex)
    rhs = np.zeros(len(edges) + 1, dtype=complex)
    P[0, :] = 1.0
    rhs[0] = rhs0
    for ei, s in enumerate(edges):
        rhs[ei + 1] = -1.0
        for idx, xi in enumerate(z0):
            dot = sum(xi[d] * s[d] for d in range(n)) % q
            P[ei + 1, idx] = omega ** dot

    print("\n=== DIRECT NON-COMMUTING PROJECTION MATRIX SEARCH ON Z_0(C_7^2) ===")
    pure_idx = [i for i, xi in enumerate(z0) if all(c in (0, 3, 4) for c in xi)]

    def search_fixed_ranks(label, active_idx, b, ranks, seeds=3, maxiter=600):
        P_act = P[:, active_idx]
        sizes = [b * r for r in ranks]
        dim_vec = 2 * sum(sizes)
        I_b = np.eye(b, dtype=complex)

        def unpack(v):
            Xs = []
            pos = 0
            for r in ranks:
                sz = b * r
                re = v[pos:pos+sz].reshape(b, r)
                im = v[pos+sz:pos+2*sz].reshape(b, r)
                Xs.append(re + 1j * im)
                pos += 2 * sz
            return Xs

        def loss_and_grad(v):
            Xs = unpack(v)
            Qs = []
            invs = []
            for X in Xs:
                r = X.shape[1]
                if r == 0:
                    Qs.append(np.zeros((b, b), dtype=complex))
                    invs.append(None)
                elif r == b:
                    Qs.append(I_b)
                    invs.append(None)
                else:
                    Gmat = X.conj().T @ X + 1e-12 * np.eye(r)
                    Ginv = np.linalg.inv(Gmat)
                    Qs.append(X @ Ginv @ X.conj().T)
                    invs.append(Ginv)
            Qstack = np.array(Qs)
            R = np.tensordot(P_act, Qstack, axes=([1], [0]))
            for k in range(len(rhs)):
                R[k] -= rhs[k] * I_b
            loss = float(np.sum(np.abs(R)**2).real) / b

            M = np.tensordot(P_act.conj().T, R, axes=([1], [0]))
            H = M + np.conj(np.swapaxes(M, 1, 2))
            grads = []
            for j, X in enumerate(Xs):
                r = X.shape[1]
                if r == 0 or r == b:
                    g = np.zeros_like(X)
                else:
                    g = (2.0 / b) * ((I_b - Qs[j]) @ (H[j] @ (X @ invs[j])))
                grads.append(g.real.ravel())
                grads.append(g.imag.ravel())
            return loss, np.concatenate(grads)

        best_loss = 1e9
        best_R0, best_Re = 1e9, 1e9
        for sd in range(seeds):
            rng = np.random.default_rng(700 + sd * 97 + b * 13)
            v0 = rng.standard_normal(dim_vec)
            res = minimize(loss_and_grad, v0, jac=True, method='L-BFGS-B',
                           options={'maxiter': maxiter, 'ftol': 1e-15, 'gtol': 1e-11})
            if res.fun < best_loss:
                best_loss = res.fun
                Xs = unpack(res.x)
                Qs = []
                for X in Xs:
                    r = X.shape[1]
                    if r == 0: Qs.append(np.zeros((b,b), dtype=complex))
                    elif r == b: Qs.append(I_b)
                    else:
                        U, _, _ = np.linalg.svd(X, full_matrices=False)
                        Qs.append(U @ U.conj().T)
                Qstack = np.array(Qs)
                R = np.tensordot(P_act, Qstack, axes=([1], [0]))
                for k in range(len(rhs)):
                    R[k] -= rhs[k] * I_b
                best_R0 = np.linalg.norm(R[0], 'fro') / np.sqrt(b)
                best_Re = np.max([np.linalg.norm(R[k], 'fro') / np.sqrt(b) for k in range(1, len(rhs))])
        tr_floor = abs(sum(ranks) - b * rhs0) / b
        print(f"  {label:20s} b={b:2d} sum_r={sum(ranks):3d} (tr_floor={tr_floor:.5f}) | loss={best_loss:.6e} | R0={best_R0:.5f} | maxRe={best_Re:.5f}")

    # Test A: 8-mode pure {0, +-3}^2
    beta0 = 1.0 / (2.0 * np.cos(np.pi / 7))
    print("--- Test A: 8 modes {0, +-3}^2 ---")
    for b in [4, 7, 10, 14, 20]:
        ranks = [int(round(b * beta0)) if 0 in z0[idx] else int(round(b * beta0**2)) for idx in pure_idx]
        search_fixed_ranks("pure8", pure_idx, b, ranks, seeds=3, maxiter=500)

    # Test B: Full 24 modes of Z_0(C_7^2) with uniform/balanced ranks!
    print("--- Test B: Full 24 modes of Z_0(C_7^2) (uniform spread) ---")
    for b in [3, 5, 7, 9, 11, 13, 17, 22]:
        target_sum = int(round(b * rhs0))
        ranks = [target_sum // m] * m
        for k in range(target_sum % m):
            ranks[k] += 1
        search_fixed_ranks("all24_unif", list(range(m)), b, ranks, seeds=3, maxiter=500)

    # Test C: Gate G1 control C_5^2 (should hit 0.0000 at b=1 on subgroup!)
    print("--- Test C: Control C_5^2 (all 16 modes, b=4, target sum_r=16) ---")
    th5 = lovasz_theta(5)
    rhs0_5 = 25.0 / (th5**2) - 1.0  # 4.0
    z0_5, edges_5 = get_z0_modes(5, 2)
    m5 = len(z0_5)
    om5 = np.exp(2j * np.pi / 5)
    P5 = np.zeros((len(edges_5) + 1, m5), dtype=complex)
    rhs5 = np.zeros(len(edges_5) + 1, dtype=complex)
    P5[0, :] = 1.0; rhs5[0] = rhs0_5
    for ei, s in enumerate(edges_5):
        rhs5[ei + 1] = -1.0
        for idx, xi in enumerate(z0_5):
            P5[ei + 1, idx] = om5 ** ((xi[0]*s[0] + xi[1]*s[1]) % 5)
    # Check subgroup S = {(1,2),(2,4),(3,1),(4,3)} at b=1!
    S_idx = [i for i, xi in enumerate(z0_5) if (2*xi[0] - xi[1]) % 5 == 0]
    Q_sub = np.zeros(m5)
    for i in S_idx: Q_sub[i] = 1.0
    err_c5 = np.max(np.abs(P5 @ Q_sub - rhs5))
    print(f"  C_5^2 subgroup S={len(S_idx)} modes at b=1: max_err = {err_c5:.2e}")

if __name__ == '__main__':
    run_level1_suite()
    run_c7_2_diagnostics()
    run_direct_matrix_search()
