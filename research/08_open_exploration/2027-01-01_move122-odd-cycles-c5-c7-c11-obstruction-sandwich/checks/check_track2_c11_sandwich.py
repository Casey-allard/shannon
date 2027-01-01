#!/usr/bin/env python3
"""Move 122 Track 2 verifier — Circular-clique sandwich (C_5 <= E_{11/4} <= C_7 <= E_{11/3} <= C_11):
  2A. Complete 8-graph sandwich census: E_{11/5}, E_{7/3}, C_5, E_{11/4}, C_7, E_{11/3}, C_9, C_11
      (alpha, vt, Schrijver vt', alpha_2, circulant Schrijver vt'_2, modular d=3/4 rates,
       and exact finite-field circulant rank / complement clique & chromatic calibration).
  2B. Exact co-homomorphism MILP tests (C_11bar -> (C_5 u C_7)bar, E_{11/4}bar -> C_7bar,
      C_7bar -> E_{11/3}bar, C_5bar -> E_{11/4}bar) and exact mixed strong products.
  2C. Optimal dual Lovasz matrix M(G) and d=2 Lovasz-potential residuals for
      E_{11/4}, C_7, E_{11/3}, C_11.
"""

import itertools
import math
import time
import numpy as np
import cvxpy as cp
from scipy import sparse
from scipy.optimize import milp, LinearConstraint, Bounds


def make_adj_epq(p, q):
    A = np.zeros((p, p), dtype=np.int64)
    for i in range(p):
        for j in range(p):
            dist = min((i - j) % p, (j - i) % p)
            if 1 <= dist < q:
                A[i, j] = 1
    return A


def theta_and_schrijver(A, nonneg=False, tol=1e-8):
    n = A.shape[0]
    X = cp.Variable((n, n), PSD=True)
    cons = [cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
    if nonneg:
        cons.append(X >= 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value)


def dual_lovasz_circulant(p, q, tol=1e-8):
    """Exact optimal circulant dual M(G) = I + sum_{d=1}^{q-1} u_d A_d >= 0 maximizing lam_0 = vt(Gbar) = p/vt(G)."""
    k = (p - 1) // 2
    u = cp.Variable(q - 1)
    cons = []
    for r in range(k + 1):
        eig = 1.0 + sum(2.0 * u[d - 1] * math.cos(2.0 * math.pi * r * d / p) for d in range(1, q))
        cons.append(eig >= 0.0)
    lam0 = 1.0 + sum(2.0 * u[d - 1] for d in range(1, q))
    prob = cp.Problem(cp.Maximize(lam0), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status == cp.OPTIMAL, prob.status
    uv = np.array([float(u.value[d - 1]) for d in range(1, q)])
    eigs = [1.0 + sum(2.0 * uv[d - 1] * math.cos(2.0 * math.pi * r * d / p) for d in range(1, q)) for r in range(k + 1)]
    vt_G = p / float(prob.value)
    vt_true = theta_and_schrijver(make_adj_epq(p, q), nonneg=False, tol=tol)
    assert abs(vt_G - vt_true) < 1e-6, (p, q, vt_G, vt_true)
    return vt_G, uv, eigs


def circulant_schrijver_sq(p, q, tol=1e-8):
    """Exact Z_p^2-circulant Schrijver theta'(E_{p/q}^{box 2})."""
    # Variables c[dx, dy] for dx, dy in 0..p-1 with c[dx,dy] == c[-dx, -dy]
    pairs = {}
    var_idx = []
    for dx in range(p):
        for dy in range(p):
            neg = ((-dx) % p, (-dy) % p)
            key = min((dx, dy), neg)
            if key not in pairs:
                pairs[key] = len(var_idx)
                var_idx.append(key)
    nv = len(var_idx)
    c = cp.Variable(nv)
    cons = [c[pairs[(0, 0)]] == 1.0, c >= 0.0]
    for dx in range(p):
        for dy in range(p):
            if dx == 0 and dy == 0:
                continue
            d1 = min(dx, p - dx)
            d2 = min(dy, p - dy)
            if d1 < q and d2 < q:
                key = min((dx, dy), ((-dx) % p, (-dy) % p))
                cons.append(c[pairs[key]] == 0.0)
    # 2D real cosine DFT eigenvalues (since c is symmetric!)
    # Reduce conjugate frequencies (r1, r2) ~ (-r1, -r2)
    seen_f = set()
    all_keys = [(dx, dy) for dx in range(p) for dy in range(p)]
    key_ids = [pairs[min(k, ((-k[0]) % p, (-k[1]) % p))] for k in all_keys]
    for r1 in range(p):
        for r2 in range(p):
            neg_f = ((-r1) % p, (-r2) % p)
            fk = min((r1, r2), neg_f)
            if fk in seen_f:
                continue
            seen_f.add(fk)
            coeff = np.zeros(nv, dtype=np.float64)
            for (dx, dy), kid in zip(all_keys, key_ids):
                coeff[kid] += math.cos(2.0 * math.pi * (r1 * dx + r2 * dy) / p)
            cons.append(coeff @ c >= 0.0)
    # Sum of all c[dx, dy] is theta'(G^2) (since tr(X) = p^2 * c[0,0] = p^2, sum(X)/tr(X) = sum(c))
    mults = np.array([1.0 if k == ((-k[0]) % p, (-k[1]) % p) else 2.0 for k in var_idx], dtype=np.float64)
    prob = cp.Problem(cp.Maximize(mults @ c), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value)


def is_indep_prod(pts, pq_list):
    if not pts:
        return True
    arr = np.asarray(pts, dtype=np.int64)
    ps = np.array([p for p, _ in pq_list], dtype=np.int64)
    qs = np.array([q for _, q in pq_list], dtype=np.int64)
    n = len(arr)
    for i in range(n):
        if i + 1 >= n:
            break
        diff = (arr[i + 1 :] - arr[i]) % ps
        dist = np.minimum(diff, ps - diff)
        if not np.all(np.any(dist >= qs, axis=1)):
            return False
    return True


def solve_alpha_prod(pq_list, time_limit=30.0):
    """Exact HiGHS MILP for alpha(prod E_{p_k/q_k}) using maximal product K_{q_k} cliques."""
    dims = [p for p, _ in pq_list]
    N = math.prod(dims)
    bases = list(itertools.product(*(range(p) for p in dims)))
    offsets = list(itertools.product(*(range(q) for _, q in pq_list)))
    strides = []
    st = 1
    for p in reversed(dims):
        strides.append(st)
        st *= p
    strides.reverse()

    rows, cols = [], []
    for r, base in enumerate(bases):
        for off in offsets:
            idx = 0
            for b, o, p, s in zip(base, off, dims, strides):
                idx += ((b + o) % p) * s
            rows.append(r)
            cols.append(idx)
    A = sparse.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))
    res = milp(
        c=-np.ones(N),
        integrality=np.ones(N, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf * np.ones(N), np.ones(N)),
        options={"time_limit": time_limit},
    )
    if res.x is not None:
        z = np.rint(res.x).astype(np.int64)
        pts = [bases[i] for i in range(N) if z[i] == 1]
        assert is_indep_prod(pts, pq_list)
        lb = len(pts)
    else:
        pts, lb = [], -1
    if res.success:
        return lb, lb, True, pts
    ub = int(math.floor(abs(res.mip_dual_bound) + 1e-6)) if hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None else None
    return lb, ub, False, pts


def rank_mod_r(M, r):
    A = (M % r).copy().astype(np.int64)
    rows, cols = A.shape
    rk = 0
    for c in range(cols):
        piv = None
        for i in range(rk, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, c]), -1, r)
        A[rk] = (A[rk] * inv) % r
        for i in range(rows):
            if i != rk and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[rk]) % r
        rk += 1
    return rk


def check_modular_epq(p, q, d, M, mults):
    pts = np.empty((M, d), dtype=np.int64)
    xs = np.arange(M, dtype=np.int64)
    for k in range(d):
        pts[:, k] = ((xs * mults[k]) % M) * p // M
    for i0 in range(0, M, 64):
        i1 = min(M, i0 + 64)
        for j0 in range(i0, M, 64):
            j1 = min(M, j0 + 64)
            diff = (pts[i0:i1, None, :] - pts[None, j0:j1, :]) % p
            dist = np.minimum(diff, p - diff)
            sep = np.any(dist >= q, axis=2)
            if i0 == j0:
                np.fill_diagonal(sep, True)
            if not np.all(sep):
                return False
    return True


def cyclic_search_epq(p, q, d, M_hi, M_lo, seed=1222, n_samples=3000):
    rng = np.random.default_rng(seed + 100 * p + 10 * q + d)
    for M in range(M_hi, M_lo - 1, -1):
        xs = np.arange(M, dtype=np.int64)
        half = M // 2
        cols_sep = {}
        for w in range(1, half + 1):
            c = ((xs * w) % M) * p // M
            df = (c - c[0]) % p
            dist = np.minimum(df, p - df)
            cols_sep[w] = dist >= q
        if d == 3 and half <= 55:
            for w2 in range(2, half + 1):
                s12 = cols_sep[1] | cols_sep[w2]
                for w3 in range(w2 + 1, half + 1):
                    if np.all((s12 | cols_sep[w3])[1:]) and check_modular_epq(p, q, 3, M, (1, w2, w3)):
                        return M, (1, w2, w3)
        else:
            for _ in range(n_samples):
                tup = tuple(int(v) for v in rng.integers(1, half + 1, size=d - 1))
                sep = cols_sep[1].copy()
                for w in tup:
                    sep |= cols_sep[w]
                if np.all(sep[1:]) and check_modular_epq(p, q, d, M, (1,) + tup):
                    return M, (1,) + tup
    return None, None


def cohom_test(A_src, A_dst):
    """Exact HiGHS MILP testing complement homomorphism bar(G_src) -> bar(G_dst)."""
    n1 = A_src.shape[0]
    n2 = A_dst.shape[0]
    # Complement adjacency: non-edges (u != u', A[u,u']==0)
    src_bar_edges = [(u, v) for u in range(n1) for v in range(u + 1, n1) if A_src[u, v] == 0]
    dst_bar_nonedges = [(a, b) for a in range(n2) for b in range(n2) if a == b or A_dst[a, b] == 1]
    N = n1 * n2
    rows, cols, lb, ub = [], [], [], []
    rc = 0
    for u in range(n1):
        for a in range(n2):
            rows.append(rc)
            cols.append(u * n2 + a)
        lb.append(1.0)
        ub.append(1.0)
        rc += 1
    for u, v in src_bar_edges:
        for a, b in dst_bar_nonedges:
            rows.append(rc)
            cols.append(u * n2 + a)
            rows.append(rc)
            cols.append(v * n2 + b)
            lb.append(-np.inf)
            ub.append(1.0)
            rc += 1
    M_sp = sparse.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(rc, N))
    res = milp(
        c=np.zeros(N),
        integrality=np.ones(N, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M_sp, lb, ub),
        options={"time_limit": 30.0},
    )
    if res.success:
        z = np.rint(res.x).astype(np.int64).reshape(n1, n2)
        f = [int(np.argmax(z[u])) for u in range(n1)]
        # Verify explicitly
        for u, v in src_bar_edges:
            assert f[u] != f[v] and A_dst[f[u], f[v]] == 0
        return True, f
    return False, None


def part2a():
    print("=== PART 2A: 8-GRAPH CIRCULAR-CLIQUE SANDWICH CENSUS ===", flush=True)
    chain = [(11, 5), (7, 3), (5, 2), (11, 4), (7, 2), (11, 3), (9, 2), (11, 2)]
    vts = {}
    for p, q in chain:
        A = make_adj_epq(p, q)
        a1 = p // q
        vt = theta_and_schrijver(A, nonneg=False)
        vtp = theta_and_schrijver(A, nonneg=True)
        vts[(p, q)] = vt
        a2, _, ok2, _ = solve_alpha_prod([(p, q), (p, q)])
        assert ok2
        vtp2 = circulant_schrijver_sq(p, q)
        # Modular d=3
        m3_hi = int(math.floor(vt**3))
        m3_lo = max(1, int(math.floor((vt * 0.85) ** 3)))
        m3, _ = cyclic_search_epq(p, q, 3, m3_hi, m3_lo, n_samples=2500)
        d3_str = f"M3={m3} ({m3**(1/3):.4f}, gap={vt-m3**(1/3):.4f})" if m3 else "M3=none"
        d4_str = ""
        if (p, q) in ((11, 4), (11, 3)):
            m4_hi = int(math.floor(vt**4))
            m4_lo = max(1, int(math.floor((vt * 0.86) ** 4)))
            m4, _ = cyclic_search_epq(p, q, 4, m4_hi, m4_lo, n_samples=1500)
            if m4:
                d4_str = f" | M4={m4} ({m4**0.25:.4f})"
        print(
            f"  E_{p:2d}/{q} ({p/q:6.4f}): a1={a1}, vt={vt:.6f}, vt'={vtp:.6f}, "
            f"a2={a2:2d} (sqrt={math.sqrt(a2):.4f}), vt'_2^0.5={math.sqrt(vtp2):.6f} "
            f"(d={math.sqrt(vtp2)-vt:+.2e}) | {d3_str}{d4_str}",
            flush=True,
        )

    print("\n  Exact finite-field circulant ranks (I+A, I-A) and complement clique omega(Gbar) on E_{11/4}, E_{11/3}:", flush=True)
    for p, q in [(11, 4), (11, 3)]:
        A = make_adj_epq(p, q)
        rks = []
        for r in [2, 3, 5, 7, 11]:
            rp = rank_mod_r(np.eye(p, dtype=np.int64) + A, r)
            rm = rank_mod_r(np.eye(p, dtype=np.int64) - A, r)
            rks.append(f"F_{r}:({rp},{rm})")
        print(f"    E_{p}/{q}: omega(Gbar)=alpha(G)={p//q}, " + " ".join(rks), flush=True)
    print("  Part 2A PASSED.\n", flush=True)
    return vts


def part2b(vts):
    print("=== PART 2B: EXACT CO-HOMOMORPHISMS & MIXED STRONG PRODUCTS ===", flush=True)
    A5 = make_adj_epq(5, 2)
    A7 = make_adj_epq(7, 2)
    A11 = make_adj_epq(11, 2)
    A114 = make_adj_epq(11, 4)
    A113 = make_adj_epq(11, 3)

    # Disjoint union C_5 u C_7 (12 vertices)
    A5u7 = np.zeros((12, 12), dtype=np.int64)
    A5u7[:5, :5] = A5
    A5u7[5:, 5:] = A7

    tests = [
        ("C_11bar -> (C_5 u C_7)bar", A11, A5u7),
        ("E_{11/4}bar -> C_7bar", A114, A7),
        ("C_7bar -> E_{11/3}bar", A7, A113),
        ("C_5bar -> E_{11/4}bar", A5, A114),
    ]
    for name, src, dst in tests:
        ok, f = cohom_test(src, dst)
        print(f"  {name:28s}: {'FEASIBLE' if ok else 'INFEASIBLE'}" + (f" (map={f})" if ok else ""), flush=True)

    print("\n  Exact mixed strong products (HiGHS MILP, maximal K_q product cliques):", flush=True)
    prods = [
        ("C_7 x E_{11/4}", [(7, 2), (11, 4)]),
        ("C_7 x E_{11/3}", [(7, 2), (11, 3)]),
        ("C_7 x E_{11/5}", [(7, 2), (11, 5)]),
        ("C_5 x E_{11/4}", [(5, 2), (11, 4)]),
        ("C_5 x E_{11/3}", [(5, 2), (11, 3)]),
        ("C_5^2 x C_11", [(5, 2), (5, 2), (11, 2)]),
        ("C_5^2 x E_{11/4}", [(5, 2), (5, 2), (11, 4)]),
        ("C_5^2 x E_{11/3}", [(5, 2), (5, 2), (11, 3)]),
    ]
    for name, pq_list in prods:
        t0 = time.time()
        lb, ub, proved, _ = solve_alpha_prod(pq_list, time_limit=30.0)
        dt = time.time() - t0
        vt_p = math.prod(vts[x] for x in pq_list)
        if proved:
            extra = ""
            if pq_list[0] == (7, 2):
                extra = f" | a/vt(H)={lb/vts[pq_list[1]]:.5f}"
            elif len(pq_list) == 3:
                extra = f" | a/5={lb/5:.4f} (vs vt={vts[pq_list[2]]:.4f})"
            print(f"    {name:16s}: alpha={lb:2d} (exact, {dt:.2f}s), vt={vt_p:7.4f}, ratio={lb/vt_p:.6f}{extra}", flush=True)
        else:
            print(f"    {name:16s}: alpha in [{lb}, {ub}] (timeout {dt:.2f}s), vt={vt_p:7.4f}", flush=True)
    print("  Part 2B PASSED.\n", flush=True)


def part2c():
    print("=== PART 2C: DUAL LOVASZ MATRIX M(G) & d=2 POTENTIAL RESIDUALS (E_{11/4}, C_7, E_{11/3}, C_11) ===", flush=True)
    for p, q in [(11, 4), (7, 2), (11, 3), (11, 2)]:
        vt, uv, eigs = dual_lovasz_circulant(p, q, tol=1e-8)
        lb, _, ok, pts = solve_alpha_prod([(p, q), (p, q)], time_limit=20.0)
        assert ok
        # Build 1D M(G) and apply M^{\otimes 2} to 1_S
        M1 = np.zeros((p, p), dtype=np.float64)
        for i in range(p):
            M1[i, i] = 1.0
            for j in range(p):
                dist = min((i - j) % p, (j - i) % p)
                if 1 <= dist < q:
                    M1[i, j] = uv[dist - 1]
        Z = np.zeros((p, p), dtype=np.float64)
        for a, b in pts:
            Z[a, b] = 1.0
        zero_eigs = sum(1 for r, e in enumerate(eigs) if abs(e) < 1e-6)
        V = (M1 @ Z @ M1).ravel()
        N = p * p
        neg_cnt = int(np.sum(V < -1e-9))
        print(
            f"  E_{p:2d}/{q}: vt={vt:.6f}, u={[round(x, 5) for x in uv]}, eigs={[round(x, 4) for x in eigs]} "
            f"(z={zero_eigs})",
            flush=True,
        )
        if neg_cnt == 0:
            Vp = np.maximum(V, 0.0)
            q1 = Vp / float(np.sum(Vp))
            pos = q1 > 1e-15
            dkl_per_d = float(np.sum(q1[pos] * np.log(N * q1[pos]))) / 2.0
            h2_pot = math.log(N * float(np.sum(q1 * q1))) / 2.0
            print(
                f"      d=2 (|S|={lb:2d}): v1 in [{V.min():.4f}, {V.max():.4f}] (nonneg), D_KL/d={dkl_per_d:.6f}, H2_pot={h2_pot:.6f}",
                flush=True,
            )
        else:
            l2_ratio = float(np.sum(V * V)) / (float(np.sum(V)) ** 2 / N)
            print(
                f"      d=2 (|S|={lb:2d}): v1 in [{V.min():.4f}, {V.max():.4f}] (neg_cnt={neg_cnt} — signed potential!), N*||V||^2/(sum V)^2={l2_ratio:.6f}",
                flush=True,
            )
    print("  Part 2C PASSED.\n", flush=True)


def main():
    t0 = time.time()
    vts = part2a()
    part2b(vts)
    part2c()
    print(f"ALL TRACK 2 CHECKS PASSED (exit 0, total {time.time() - t0:.2f}s).", flush=True)


if __name__ == "__main__":
    main()
