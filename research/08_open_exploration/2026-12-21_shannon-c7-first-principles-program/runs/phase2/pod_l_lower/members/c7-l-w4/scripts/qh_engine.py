#!/usr/bin/env python3
"""Phase-2 exact engine for the eight 49-vertex quotient graphs
Q_H = Cay(Z7^2, S_H), H = <(1,b,c)>, bc=+-1 mod 7.

Reconstruction, exact alpha by integer bitset counting, MILP cross-check,
theta SDP (CLARABEL), rational dual certificate (exact Fraction LDL^T),
linear-isomorphism search in GL(2,7), Q_H^2 independence/lift checks.
"""
import itertools
from fractions import Fraction as F

import numpy as np

P = 7
LINES = [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5)
         if (b * c) % 7 in (1, 6)]
VERTS2 = list(itertools.product(range(P), repeat=2))
IDX2 = {v: i for i, v in enumerate(VERTS2)}


def reduce_line(x, B):
    """Coset label in Z7^2 (unique representative with first coordinate 0):
    (x0,x1,x2) -> (x1-x0*b, x2-x0*c)."""
    c0 = int(x[0]) % P
    return ((int(x[1]) - c0 * int(B[1])) % P,
            (int(x[2]) - c0 * int(B[2])) % P)


def quotient_S(B):
    assert tuple(B) in LINES
    S = sorted({reduce_line(x, B) for x in itertools.product((6, 0, 1), repeat=3)
                if any(v != 0 for v in x)})
    return S


def build_QH(B):
    S = quotient_S(B)
    Sset = set(S)
    edges = []
    adj = [0] * 49
    for i in range(49):
        vi = VERTS2[i]
        for j in range(i + 1, 49):
            vj = VERTS2[j]
            d = ((vj[0] - vi[0]) % P, (vj[1] - vi[1]) % P)
            if d in Sset:
                edges.append((i, j))
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return {"B": tuple(B), "S": S, "S_size": len(S), "edges": edges, "adj": adj}


def symmetry_checks(B):
    S = quotient_S(B)
    Sset = set(S)
    return {
        "size": len(S),
        "no_zero": (0, 0) not in Sset,
        "symmetric": all(((-a) % P, (-b) % P) in Sset for a, b in S),
        "all_in_range": all(0 <= a < P and 0 <= b < P for a, b in S),
    }


# --------------------------------------------------------- exact alpha counts
def count_independent_k(adj, n, k, cache=None):
    if cache is None:
        cache = {}
    if k == 0:
        return 1
    key = (0, 0)  # sentinel not used
    # use lru via dict on (allowed,k)
    def rec(allowed, need):
        if need == 0:
            return 1
        kk = (allowed, need)
        if kk in cache:
            return cache[kk]
        total = 0
        a = allowed
        while a:
            lb = a & -a
            v = lb.bit_length() - 1
            a ^= lb
            total += rec(a & ~adj[v], need - 1)
        cache[kk] = total
        return total

    return rec((1 << n) - 1, k)


def find_independent_set(adj, n, k, start=0):
    """Exact backtracking witness of an independent set of size k."""
    allowed0 = ((1 << n) - 1) & ~((1 << start) - 1)
    chosen = []

    def rec(allowed, need):
        if need == 0:
            return True
        a = allowed
        while a:
            lb = a & -a
            v = lb.bit_length() - 1
            a ^= lb
            chosen.append(v)
            if rec(a & ~adj[v], need - 1):
                return True
            chosen.pop()
        return False

    if rec(allowed0, k):
        return chosen[:]
    return None


def exact_alpha_and_counts(adj, n=49, kmax=6):
    counts = {}
    for k in range(kmax + 1):
        cache = {}
        counts[str(k)] = count_independent_k(adj, n, k, cache)
    alpha = max(k for k in range(kmax + 1) if counts[str(k)] > 0)
    witness = find_independent_set(adj, n, alpha)
    return {"counts_independent_k": counts, "alpha": alpha,
            "witness_indices": witness,
            "witness_words": [list(VERTS2[i]) for i in witness] if witness else None}


def mwis_milp_edges(n, edges, time_limit=20.0):
    import highspy
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    for i in range(n):
        h.addVariable(lb=0.0, ub=1.0, obj=-1.0, type=highspy.HighsVarType.kInteger)
    INF = -highspy.kHighsInf
    for a, b in edges:
        h.addRow(INF, 1.0, 2, np.array([a, b], dtype=np.int32),
                 np.array([1.0, 1.0], dtype=np.float64))
    h.run()
    info = h.getInfo()
    vals = list(h.getSolution().col_value)
    sel = [i for i, v in enumerate(vals) if v > 0.5]
    ok = all(not ((a in sel) and (b in sel)) for a, b in edges)
    return {"solver_status": str(h.getModelStatus()),
            "objective_max": float(-h.getObjectiveValue()),
            "mip_gap": float(info.mip_gap),
            "selected_size": len(sel), "selected_indices": sel,
            "independent_verified": ok}


# --------------------------------------------------------- spectra and iso
def numeric_spectrum(edges, n=49):
    A = np.zeros((n, n))
    for a, b in edges:
        A[a, b] = A[b, a] = 1.0
    ew = np.linalg.eigvalsh(A)
    vals = []
    for x in ew:
        if vals and abs(x - vals[-1][0]) < 1e-7:
            vals[-1][1] += 1
        else:
            vals.append([float(x), 1])
    return {"eigenvalues_groups": vals, "all_eigenvalues": [float(x) for x in ew],
            "trace": float(ew.sum()), "row_sum_26_present": any(abs(v - 26.0) < 1e-9 for v in ew)}


def all_gl2():
    mats = []
    for a in range(P):
        for b in range(P):
            for c in range(P):
                for d in range(P):
                    if (a * d - b * c) % P != 0:
                        mats.append((a, b, c, d))
    return mats


GL2 = all_gl2()


def linear_equiv_check(Si_set, Sj_set, limit=None):
    """Find GL(2,7) matrices M with M(Si)=Sj and count all."""
    found = []
    for M in GL2:
        a, b, c, d = M
        img = {((a * x + b * y) % P, (c * x + d * y) % P) for x, y in Si_set}
        if img == Sj_set:
            found.append(M)
            if limit and len(found) >= limit:
                break
    return found


# -------------------------------------------------------------- theta SDP
def theta_sdp(n, edges, weights=None, solver="CLARABEL"):
    import cvxpy as cp
    if weights is None:
        weights = [1] * n
    edges = sorted(set((min(a, b), max(a, b)) for a, b in edges if a != b))
    Z = cp.Variable((n + 1, n + 1), symmetric=True)
    c0 = (Z[0, 0] == 1)
    ci = [Z[i, i] == Z[0, i] for i in range(1, n + 1)]
    ce = [Z[a + 1, b + 1] == 0 for a, b in edges]
    obj = cp.sum(cp.multiply(np.array([0.0] + [float(x) for x in weights]),
                             cp.diag(Z)))
    prob = cp.Problem(cp.Maximize(obj), [Z >> 0, c0] + ci + ce)
    val = prob.solve(solver=solver, verbose=False)
    Zv = np.asarray(Z.value, dtype=float)
    Zsym = 0.5 * (Zv + Zv.T)
    eigZ = np.linalg.eigvalsh(Zsym)
    res00 = abs(float(Zv[0, 0]) - 1.0)
    resdiag = max([abs(float(Zv[i, i]) - float(Zv[0, i])) for i in range(1, n + 1)] or [0.0])
    resedge = max([abs(float(Zv[a + 1, b + 1])) for a, b in edges] or [0.0])
    y0 = float(c0.dual_value)
    yi = [float(c.dual_value) for c in ci]
    ye = [float(c.dual_value) for c in ce]
    S = np.zeros((n + 1, n + 1))
    S[0, 0] += y0
    for i in range(1, n + 1):
        y = yi[i - 1]
        S[i, i] += y
        S[0, i] -= y / 2.0
        S[i, 0] -= y / 2.0
    for (a, b), y in zip(edges, ye):
        S[a + 1, b + 1] += y / 2.0
        S[b + 1, a + 1] += y / 2.0
    for i in range(1, n + 1):
        S[i, i] -= float(weights[i - 1])
    return {
        "status": str(prob.status), "solver": solver,
        "value_primal": float(val), "dual_y0": y0,
        "primal_min_eig_Z": float(eigZ[0]), "primal_max_eig_Z": float(eigZ[-1]),
        "residual_Z00_minus_1": res00,
        "residual_max_Zii_minus_Z0i": resdiag,
        "residual_max_edge_Zij": resedge,
        "dual_slack_min_eig_numeric": float(np.linalg.eigvalsh(S)[0]),
        "n": n, "n_edges": len(edges),
        "_yi": yi, "_ye": ye,
    }


def exact_psd_fraction(Mmat):
    """Exact Fraction LDL^T PSD test."""
    n = len(Mmat)
    A = [[F(Mmat[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                raise ValueError("not symmetric")
    for k in range(n):
        d = A[k][k]
        if d < 0:
            return False
        if d == 0:
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    return False
            continue
        for i in range(k + 1, n):
            aik = A[i][k]
            if aik != 0:
                fac = aik / d
                for j in range(k + 1, n):
                    A[i][j] -= fac * A[k][j]
    return True


def rational_dual_certificate(n, edges, eps=1e-5, den=10 ** 8, exact_store=False):
    """Solve the dual SDP with strict margin eps, rationalise y with
    limit_denominator(den), rebuild rational S and exactly check S>=0."""
    import cvxpy as cp
    edges = sorted(set((min(a, b), max(a, b)) for a, b in edges if a != b))
    N = n + 1
    y0 = cp.Variable()
    yi = cp.Variable(n)
    ye = cp.Variable(len(edges))
    mats = []
    vars = []
    A0 = np.zeros((N, N))
    A0[0, 0] = 1.0
    mats.append(A0)
    vars.append(y0)
    for i in range(1, N):
        A = np.zeros((N, N))
        A[i, i] = 1.0
        A[0, i] = -0.5
        A[i, 0] = -0.5
        mats.append(A)
        vars.append(yi[i - 1])
    for k, (a, b) in enumerate(edges):
        A = np.zeros((N, N))
        A[a + 1, b + 1] = 0.5
        A[b + 1, a + 1] = 0.5
        mats.append(A)
        vars.append(ye[k])
    S_expr = sum(v * m for v, m in zip(vars, mats))
    C = np.zeros((N, N))
    for i in range(1, N):
        C[i, i] = 1.0
    prob = cp.Problem(cp.Minimize(y0), [S_expr - C >> eps * np.eye(N)])
    prob.solve(solver="CLARABEL", verbose=False)
    y0v = float(y0.value)
    yiv = [float(x) for x in yi.value]
    yev = [float(x) for x in ye.value]
    y0q = F(y0v).limit_denominator(den)
    yiq = [F(x).limit_denominator(den) for x in yiv]
    yeq = [F(x).limit_denominator(den) for x in yev]
    Sm = [[F(0) for _ in range(N)] for _ in range(N)]
    Sm[0][0] += y0q
    for i in range(1, N):
        y = yiq[i - 1]
        Sm[i][i] += y
        Sm[0][i] -= y / 2
        Sm[i][0] -= y / 2
    for k, (a, b) in enumerate(edges):
        y = yeq[k]
        Sm[a + 1][b + 1] += y / 2
        Sm[b + 1][a + 1] += y / 2
    for i in range(1, N):
        Sm[i][i] -= 1
    psd = exact_psd_fraction(Sm)
    out = {
        "eps_margin": eps, "denominator_limit": den,
        "dual_numeric_y0": y0v,
        "rational_y0_numerator": str(y0q.numerator),
        "rational_y0_denominator": str(y0q.denominator),
        "rational_y0_float": float(y0q),
        "exact_PSD_of_rational_S": psd,
        "n": n, "n_edges": len(edges),
    }
    if exact_store:
        out["rational_S"] = [[str(x) for x in row] for row in Sm]
    return out


# ------------------------------------------------------------- Q_H^2 helpers
def S0(B):
    return set(quotient_S(B)) | {(0, 0)}


def verify_independent_QH2(W, B):
    """W: list of 4-tuples (x1,x2,y1,y2) in Z7^4 = G x G.
    Independent in Q_H^2 iff for every pair not both differences in S0."""
    S0set = S0(B)
    W = [tuple(int(x) % P for x in w) for w in W]
    for i in range(len(W)):
        for j in range(i + 1, len(W)):
            a, b = W[i], W[j]
            d1 = ((a[0] - b[0]) % P, (a[1] - b[1]) % P)
            d2 = ((a[2] - b[2]) % P, (a[3] - b[3]) % P)
            if d1 in S0set and d2 in S0set:
                return {"independent": False, "bad_pair": [i, j],
                        "diff1": d1, "diff2": d2}
    return {"independent": True, "n": len(W), "pairs_checked": len(W) * (len(W) - 1) // 2}


def lift_QH2_to_C76(W, B, verify_direct=False):
    """Lift each Q_H^2 vertex (g1,g2) to the coset product H-coset x H-coset
    in Z7^6: 49 words per quotient vertex. Optionally verify all pairs exactly."""
    assert tuple(B) in LINES
    lifted = set()
    for w in W:
        q1 = (int(w[0]) % P, int(w[1]) % P)
        q2 = (int(w[2]) % P, int(w[3]) % P)
        for t1 in range(P):
            a = tuple(((t1 * B[k]) + (0 if k == 0 else q1[k - 1])) % P for k in range(3))
            for t2 in range(P):
                b = tuple(((t2 * B[k]) + (0 if k == 0 else q2[k - 1])) % P for k in range(3))
                lifted.add(a + b)
    L = sorted(lifted)
    out = {"n_quotient_words": len(W), "lifted_size": len(L),
           "expected_size": 49 * len(W), "size_ok": len(L) == 49 * len(W)}
    if verify_direct:
        bad = 0
        for i in range(len(L)):
            a = L[i]
            for j in range(i + 1, len(L)):
                b = L[j]
                if all(((a[k] - b[k]) % P) in (0, 1, 6) for k in range(6)):
                    bad += 1
                    break
            if bad:
                break
        out["direct_pair_conflicts"] = bad
        out["lifted_is_code"] = bad == 0
    return out
