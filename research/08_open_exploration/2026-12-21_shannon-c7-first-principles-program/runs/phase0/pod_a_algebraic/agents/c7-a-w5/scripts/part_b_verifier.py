#!/usr/bin/env python3
"""c7-a-w5 Part B independent verifier.

Exactly verifies:
  alpha(C5)=2, alpha(C5^2)=5, alpha(C7)=3, alpha(C7^2)=10, alpha(C7^3)=33
  (explicit zero-conflict witnesses + independent upper bounds);
  vartheta(C5)=sqrt5, vartheta(C7)=7cos(pi/7)/(1+cos(pi/7)), vartheta(G27)=9
  (CLARABEL SDP + exact spectral/closed-form methods);
  minrank(G27) <= 7 (rank over Q, rank mod primes, explicit rational factorization);
  explicit size-10 witness in C7^2 and size-33 witness in C7^3.

Writes a JSON receipt when --out PATH is given. Deterministic. No writes outside
the worker directory. Python: CUDA_VISIBLE_DEVICES="" python3 -B -W error script.py
"""
import sys, json, math, time, itertools
from collections import defaultdict
from fractions import Fraction
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix


# ----------------------------------------------------------------------------
# graph constructors / basic helpers
# ----------------------------------------------------------------------------
def build_cycle(q):
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_g27():
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10) and np.all(A2[A == 1] == 1)
    nonadj = (A == 0) & (~np.eye(n, dtype=bool))
    assert np.all(A2[nonadj] == 5)
    return verts, A


def strong_product(A, B):
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = (np.kron(A + IA, B + IB) > 0).astype(np.int8)
    n = A.shape[0] * B.shape[0]
    P = P - np.eye(n, dtype=np.int8)
    return P


def strong_power(A, n):
    P = A.copy()
    for _ in range(n - 1):
        P = strong_product(P, A)
    return P


def coords_from_index(i, q, n):
    return tuple((i // (q ** (n - 1 - k))) % q for k in range(n))


def verify_independent_coords(coords, A, q):
    n = len(coords[0]) if coords else 0
    # convert coords to indices via lexicographic base-q encoding
    idx = []
    for pt in coords:
        v = 0
        for c in pt:
            v = v * q + c
        idx.append(v)
    if len(set(idx)) != len(idx):
        return False, -1
    conf = 0
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            if A[idx[a], idx[b]] == 1:
                conf += 1
    return conf == 0, conf


# Explicit witnesses (found/checked independently; C7^3 witness is the
# re-verified 33-coordinate set recorded in the prior operation_c7_crash
# d3_33code_sa_results.json max_0 entry, here written explicitly and verified).
WITNESSES = {
    "C5": [(0,), (3,)],
    "C5^2": [(0, 2), (1, 0), (2, 3), (3, 1), (4, 4)],
    "C7": [(0,), (3,), (5,)],
    "C7^2": [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)],
    "C7^3": [(0, 0, 3), (0, 2, 2), (0, 4, 6), (0, 6, 6), (1, 1, 0), (1, 1, 5),
             (1, 3, 4), (1, 4, 1), (1, 5, 3), (1, 6, 1), (2, 1, 2), (2, 3, 6),
             (2, 5, 5), (3, 0, 4), (3, 0, 6), (3, 2, 4), (3, 3, 1), (3, 4, 3),
             (3, 5, 0), (3, 6, 2), (4, 1, 1), (4, 2, 6), (4, 4, 5), (5, 0, 6),
             (5, 1, 3), (5, 3, 2), (5, 4, 0), (5, 5, 2), (5, 6, 4), (6, 0, 1),
             (6, 2, 0), (6, 2, 5), (6, 4, 4)],
}


# ----------------------------------------------------------------------------
# exact alpha for small graphs
# ----------------------------------------------------------------------------
def milp_alpha_with_witness(A):
    n = A.shape[0]
    iu = np.triu_indices(n, 1)
    mask = A[iu] == 1
    edges = np.stack([iu[0][mask], iu[1][mask]], axis=1)
    m = edges.shape[0]
    M = coo_matrix((np.ones(2 * m), (np.repeat(np.arange(m), 2), edges.reshape(-1))),
                   shape=(m, n)).tocsr()
    res = milp(c=-np.ones(n), constraints=LinearConstraint(M, -np.inf * np.ones(m), np.ones(m)),
               integrality=np.ones(n), bounds=Bounds(0, 1))
    if not res.success:
        raise RuntimeError(res.message)
    val = int(round(-res.fun))
    sol = [int(i) for i in np.where(res.x > 0.5)[0]]
    return val, sol


def cycle_indep_subset_counts(q):
    """Exact independent-set counts by size for C_q (enumerate 2^q masks)."""
    counts = defaultdict(int)
    for mask in range(1 << q):
        bits = [i for i in range(q) if (mask >> i) & 1]
        ok = all(((a - b) % q) not in (1, q - 1) for a, b in itertools.combinations(bits, 2))
        if ok:
            counts[len(bits)] += 1
    return dict(counts)


def square_indep_counts_row_dp(q):
    """Exact independent-set counts by size for C_q^2, by row transfer DP over
    the q rows of C_q (29 row states for q=7, 11 for q=5)."""
    row_states = []
    for m in range(1 << q):
        ok = True
        for i in range(q):
            if (m >> i) & 1 and (m >> ((i + 1) % q)) & 1:
                ok = False
                break
        if not ok:
            continue
        nbr = 0
        for i in range(q):
            if (m >> i) & 1:
                for d in (-1, 0, 1):
                    nbr |= 1 << ((i + d) % q)
        row_states.append((m, nbr, m.bit_count()))
    nr = len(row_states)
    compat = [[j for j in range(nr) if (row_states[i][1] & row_states[j][0]) == 0] for i in range(nr)]
    total = defaultdict(int)
    for r0 in range(nr):
        dp = {(r0, row_states[r0][2]): 1}
        for _r in range(1, q):
            nd = defaultdict(int)
            for (prev, sz), c in dp.items():
                for nxt in compat[prev]:
                    nd[(nxt, sz + row_states[nxt][2])] += c
            dp = nd
        for (last, sz), c in dp.items():
            if r0 in compat[last]:
                total[sz] += c
    return dict(total)


# ----------------------------------------------------------------------------
# vartheta
# ----------------------------------------------------------------------------
def vartheta_sdp(A, solver="CLARABEL"):
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges):
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        prob.solve(solver=solver, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    except Exception:
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=solver)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("SDP status " + str(prob.status))
    return float(prob.value), float(np.linalg.eigvalsh(X.value).min()), float(abs(np.trace(X.value) - 1))


def hoffman_spectral_value(A):
    """For regular vertex-transitive graphs: n*(-lambda_min)/(d-lambda_min)
    (equals vartheta for the calibration graphs; exact closed-form cross-check)."""
    n = A.shape[0]
    d = float(A.sum(axis=1)[0])
    assert np.all(A.sum(axis=1) == d)
    lam = np.linalg.eigvalsh(A.astype(float))
    lmin = float(lam.min())
    return n * (-lmin) / (d - lmin), lmin


# ----------------------------------------------------------------------------
# minrank(G27) <= 7, two independent exact methods
# ----------------------------------------------------------------------------
def rank_mod_prime(M, p):
    A = [[int(x) % p for x in row] for row in M]
    n = len(A)
    m = len(A[0])
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if A[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(n):
            if i != r and A[i][c] % p != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(m)]
        r += 1
        if r == n:
            break
    return r


def rank_fraction(M):
    A = [[Fraction(int(x)) for x in row] for row in M]
    n = len(A)
    m = len(A[0])
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(n):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(m)]
        r += 1
        if r == n:
            break
    return r


def rational_nullspace_basis_cols(M):
    """Return pivot column indices of M over Q using Fraction elimination."""
    A = [[Fraction(int(x)) for x in row] for row in M]
    n = len(A)
    m = len(A[0])
    pivots = []
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(n):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(m)]
        pivots.append(c)
        r += 1
        if r == n:
            break
    return pivots


def solve_rational(B, b):
    """Solve B x = b exactly (B n x r full column rank) via Gauss-Jordan on
    augmented [B | b]; requires unique solution."""
    n = len(B)
    r = len(B[0])
    A = [[Fraction(int(B[i][j])) for j in range(r)] + [Fraction(int(b[i]))] for i in range(n)]
    row = 0
    for c in range(r):
        piv = None
        for i in range(row, n):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            raise RuntimeError("singular basis")
        A[row], A[piv] = A[piv], A[row]
        inv = 1 / A[row][c]
        A[row] = [x * inv for x in A[row]]
        for i in range(n):
            if i != row and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[row][j] for j in range(r + 1)]
        row += 1
    # verify consistency of remaining rows
    for i in range(r, n):
        if A[i][r] != 0:
            raise RuntimeError("inconsistent system")
    return [A[i][r] for i in range(r)]


def rank_factorization_exact(M):
    """Explicit exact factorization M = B X with B (n x r) columns of M and
    X (r x m) rational. Certifies rank <= r constructively."""
    piv = rational_nullspace_basis_cols(M)
    r = len(piv)
    n = len(M)
    m = len(M[0])
    B = [[M[i][j] for j in piv] for i in range(n)]
    X = []
    for j in range(m):
        col = [M[i][j] for i in range(n)]
        x = solve_rational(B, col)
        X.append(x)
    # verify M == B @ X exactly (Fraction)
    ok = True
    for i in range(n):
        for j in range(m):
            v = sum(Fraction(B[i][k]) * X[j][k] for k in range(r))
            if v != Fraction(M[i][j]):
                ok = False
    return r, piv, ok


# ----------------------------------------------------------------------------
# exact alpha(C7^3) upper bound: structural reduction + exhaustive transfer
# ----------------------------------------------------------------------------
def alpha_c73_upper_proof(verbose=True):
    t_all = time.time()
    q = 7
    # --- enumerate independent sets of C7^2 of sizes 4,5,6,9,10 via row DP ---
    row_states = []
    for m in range(1 << q):
        ok = True
        for i in range(q):
            if (m >> i) & 1 and (m >> ((i + 1) % q)) & 1:
                ok = False
                break
        if not ok:
            continue
        nbr = 0
        for i in range(q):
            if (m >> i) & 1:
                for d in (-1, 0, 1):
                    nbr |= 1 << ((i + d) % q)
        row_states.append((m, nbr, m.bit_count()))
    nr = len(row_states)
    compat = [[j for j in range(nr) if (row_states[i][1] & row_states[j][0]) == 0] for i in range(nr)]
    buckets = {s: [] for s in (4, 5, 6, 9, 10)}

    def rec(r, r0, prev, cur, sz):
        if r == 7:
            if r0 in compat[prev] and sz in buckets:
                buckets[sz].append(cur)
            return
        for nxt in compat[prev]:
            nsz = sz + row_states[nxt][2]
            if nsz <= 10:
                rec(r + 1, r0, nxt, cur | (row_states[nxt][0] << (7 * r)), nsz)

    for r0 in range(nr):
        s0 = row_states[r0][2]
        if s0 <= 3:
            rec(1, r0, r0, row_states[r0][0], s0)
    counts = {k: len(v) for k, v in buckets.items()}
    assert counts == {4: 63553, 5: 229908, 6: 486668, 9: 81095, 10: 980}, counts
    if verbose:
        print("  C7^2 IS counts", counts, "time", round(time.time() - t_all, 1), flush=True)

    sets4, sets5, sets6, sets9, sets10 = (buckets[k] for k in (4, 5, 6, 9, 10))

    def subsets_of_size(mask, k):
        el = [i for i in range(49) if (mask >> i) & 1]
        for comb in itertools.combinations(el, k):
            s = 0
            for i in comb:
                s |= 1 << i
            yield s

    # --- profile classification ---
    profiles34 = []
    for s in itertools.product(range(11), repeat=7):
        if all(s[i] + s[(i + 1) % 7] <= 10 for i in range(7)) and sum(s) >= 34:
            profiles34.append(s)
    p34 = [s for s in profiles34 if sum(s) == 34]
    p35 = [s for s in profiles34 if sum(s) == 35]
    reps = [(4, 6, 4, 6, 4, 6, 4), (5, 5, 5, 5, 5, 5, 4),
            (6, 4, 5, 5, 5, 5, 4), (6, 4, 6, 4, 5, 5, 4)]
    dihedral = lambda s: {s[i:] + s[:i] for i in range(7)} | {s[::-1][i:] + s[::-1][:i] for i in range(7)}
    orbit = set()
    for rp in reps:
        orbit |= dihedral(rp)
    assert set(p34) == orbit and p35 == [(5,) * 7], (len(p34), len(orbit), p35)

    # --- adjacency maps for 10-bands and restricted 9-bands ---
    adj10_46 = defaultdict(list)
    adj10_55 = defaultdict(list)
    for B in sets10:
        for S in subsets_of_size(B, 4):
            u, v = S, B ^ S
            adj10_46[u].append(v)
            adj10_46[v].append(u)
        for S in subsets_of_size(B, 5):
            u, v = S, B ^ S
            adj10_55[u].append(v)
            adj10_55[v].append(u)
    v5_in10 = set(adj10_55.keys())
    adj9_4 = defaultdict(list)
    for m9 in sets9:
        for u4 in subsets_of_size(m9, 4):
            v5 = m9 ^ u4
            if v5 in v5_in10:
                adj9_4[u4].append(v5)
    adj9_5 = defaultdict(list)
    for u4, lst in adj9_4.items():
        for v5 in lst:
            adj9_5[v5].append(u4)
    if verbose:
        print("  adjacency maps built; v5_in10", len(v5_in10), "time", round(time.time() - t_all, 1), flush=True)

    def shift49(m, dx, dy):
        nm = 0
        for i in range(49):
            if (m >> i) & 1:
                nm |= 1 << (7 * ((i // 7 + dx) % 7) + ((i % 7 + dy) % 7))
        return nm

    def trans_reps(iterable):
        seen = set()
        reps = []
        for u in iterable:
            if u in seen:
                continue
            reps.append(u)
            for dx in range(7):
                for dy in range(7):
                    seen.add(shift49(u, dx, dy))
        return reps

    # --- M=35: five_adj (5-subsets paired in a 10-set), no closed odd walk <=7 ---
    t0 = time.time()
    five_adj = defaultdict(set)
    for m in sets10:
        el = [i for i in range(49) if (m >> i) & 1]
        for comb in itertools.combinations(el, 5):
            a = 0
            for i in comb:
                a |= 1 << i
            b = m ^ a
            five_adj[a].add(b)
            five_adj[b].add(a)
    nodes = list(five_adj.keys())
    assert len(nodes) == 60760 and sum(len(v) for v in five_adj.values()) // 2 == 123480
    odd_walk3 = odd_walk5 = odd_walk7 = 0
    for v in nodes:
        R1 = five_adj[v]
        R2 = set()
        for u in R1:
            R2 |= five_adj[u]
        R3 = set()
        for u in R2:
            R3 |= five_adj[u]
        R4 = set()
        for u in R3:
            R4 |= five_adj[u]
        if R1 & R2:
            odd_walk3 += 1
        if R2 & R3:
            odd_walk5 += 1
        if R3 & R4:
            odd_walk7 += 1
    m35_ok = (odd_walk3 == 0 and odd_walk5 == 0 and odd_walk7 == 0)
    if verbose:
        print("  M=35 five_adj", len(nodes), "vertices; closed odd walks 3/5/7:",
              odd_walk3, odd_walk5, odd_walk7, "time", round(time.time() - t0, 1), flush=True)

    # --- M=34 exhaustive transfer over four dihedral patterns ---
    v6_list = [u for u in adj10_46 if u.bit_count() == 6]
    r4 = trans_reps(adj9_4.keys())
    r6 = trans_reps(v6_list)

    def acc(adjdict, S):
        out = set()
        for x in S:
            out.update(adjdict[x])
        return out

    # P1 (6,4,6,4,6,4,4): one 8-band
    adj49 = [0] * 49
    for i in range(49):
        x, y = i // 7, i % 7
        m = 0
        for j in range(49):
            a, b = j // 7, j % 7
            if i != j and ((a - x) % 7) in (0, 1, 6) and ((b - y) % 7) in (0, 1, 6):
                m |= 1 << j
        adj49[i] = m
    closed49 = [adj49[i] | (1 << i) for i in range(49)]
    ALL49 = (1 << 49) - 1

    def closed_union(mask):
        u = 0
        for i in range(49):
            if (mask >> i) & 1:
                u |= closed49[i]
        return u

    def indep_k(allowed, k):
        res = []

        def rec2(cand, kk, cur):
            if kk == 0:
                res.append(cur)
                return
            while cand:
                lsb = cand & -cand
                cand ^= lsb
                v = lsb.bit_length() - 1
                rec2(cand & ~closed49[v], kk - 1, cur | lsb)
        rec2(allowed, k, 0)
        return res

    t0 = time.time()
    c1 = 0
    for u6 in r6:
        F3 = set()
        for a4 in adj10_46[u6]:
            for z6 in adj10_46[a4]:
                for w4 in adj10_46[z6]:
                    F3.add(w4)
        if not F3:
            continue
        B3 = set()
        for i6 in adj10_46[u6]:
            allowed = ALL49 ^ closed_union(i6)
            for i5 in indep_k(allowed, 4):
                for i4 in adj10_46[i5]:
                    B3.update(adj10_46[i4])
        if F3 & B3:
            c1 += 1
    p1_time = round(time.time() - t0, 1)
    if verbose:
        print("  M=34 P1 (6,4,6,4,6,4,4) hits", c1, "time", p1_time, flush=True)

    # P2 (5,5,5,5,5,5,4), start at the 4-slice
    t0 = time.time()
    c2 = 0
    for u4 in r4:
        cur = set(adj9_4[u4])
        for _ in range(4):
            cur = acc(adj10_55, cur)
            if not cur:
                break
        hit = False
        for x in cur:
            for y in adj10_55[x]:
                if u4 in adj9_5.get(y, ()):
                    hit = True
                    break
            if hit:
                break
        if hit:
            c2 += 1
    p2_time = round(time.time() - t0, 1)
    if verbose:
        print("  M=34 P2 (5^6,4) hits", c2, "time", p2_time, flush=True)

    # P3 (6,4,5,5,5,5,4)
    t0 = time.time()
    c3 = 0
    for u6 in r6:
        A = set()
        for u4 in adj10_46[u6]:
            A.update(adj9_4.get(u4, ()))
        if not A:
            continue
        cur = A
        for _ in range(3):
            cur = acc(adj10_55, cur)
            if not cur:
                break
        if cur & A:
            c3 += 1
    p3_time = round(time.time() - t0, 1)
    if verbose:
        print("  M=34 P3 (6,4,5^4,4) hits", c3, "time", p3_time, flush=True)

    # P4 (6,4,6,4,5,5,4)
    t0 = time.time()
    c4 = 0
    for u6 in r6:
        s4 = adj10_46[u6]
        sideA = set()
        for a4 in s4:
            for z6 in adj10_46[a4]:
                for w4 in adj10_46[z6]:
                    sideA.update(adj9_4.get(w4, ()))
        if not sideA:
            continue
        sideB = set()
        for b4 in s4:
            for v5 in adj9_4.get(b4, ()):
                sideB.update(adj10_55[v5])
        if sideA & sideB:
            c4 += 1
    p4_time = round(time.time() - t0, 1)
    if verbose:
        print("  M=34 P4 (6,4,6,4,5,5,4) hits", c4, "time", p4_time, flush=True)

    total_time = round(time.time() - t_all, 1)
    upper33 = (m35_ok and c1 == c2 == c3 == c4 == 0)
    return {
        "alpha_c73_upper_le_33": bool(upper33),
        "slice_trap": "if |I|>=34 then every slice size s_t is in {4,5,6} (s_t<=3 => remaining P6 x C7^2 <= 3*10=30 => |I|<=33; adjacent union <=10)",
        "profiles_sum_ge_34": {"count_sum_35": len(p35), "count_sum_34": len(p34),
                                "dihedral_reps": reps},
        "c7sq_indep_set_counts": counts,
        "M35_five_adj": {"vertices": len(nodes), "edges": 123480,
                         "odd_closed_walk3_vertices": odd_walk3,
                         "odd_closed_walk5_vertices": odd_walk5,
                         "odd_closed_walk7_vertices": odd_walk7,
                         "no_odd_closed_walk_le7": bool(m35_ok)},
        "M34_transfer_hits": {"P1": c1, "P2": c2, "P3": c3, "P4": c4,
                              "all_zero": bool(c1 == c2 == c3 == c4 == 0)},
        "timings_s": {"P1": p1_time, "P2": p2_time, "P3": p3_time, "P4": p4_time, "total": total_time},
    }


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------
def main():
    receipt = {"agent": "c7-a-w5", "role": "independent Part B verifier", "status": "running"}
    print("=== Part B independent verifier (c7-a-w5) ===", flush=True)

    A5 = build_cycle(5)
    A7 = build_cycle(7)
    _, A27 = build_g27()
    A5_2 = strong_power(A5, 2)
    A7_2 = strong_power(A7, 2)
    A7_3 = strong_power(A7, 3)
    graphs = {"C5": (A5, 5, 1), "C5^2": (A5_2, 5, 2), "C7": (A7, 7, 1),
              "C7^2": (A7_2, 7, 2), "C7^3": (A7_3, 7, 3)}

    # --- exact witnesses ---
    print("[1] explicit independent-set witnesses", flush=True)
    wrec = {}
    for name, (A, q, n) in graphs.items():
        pts = WITNESSES[name]
        ok, conf = verify_independent_coords(pts, A, q)
        # also verify coords lie in Z_q^n
        assert all(len(p) == n and all(0 <= c < q for c in p) for p in pts)
        wrec[name] = {"size": len(pts), "zero_conflict": bool(ok), "conflicts": conf,
                      "coords": [list(p) for p in pts]}
        print(" ", name, "witness size", len(pts), "conflicts", conf, flush=True)
        assert ok, name
    receipt["witnesses"] = wrec

    # --- exact alpha small powers: two independent methods ---
    print("[2] exact alpha(C5), alpha(C5^2), alpha(C7), alpha(C7^2)", flush=True)
    alpha_rec = {}
    # direct row-independent enumeration for C5,C7; row DP for squares
    c5_counts = cycle_indep_subset_counts(5)
    c7_counts = cycle_indep_subset_counts(7)
    c5sq_counts = square_indep_counts_row_dp(5)
    c7sq_counts = square_indep_counts_row_dp(7)
    enum_alpha = {
        "C5": max(k for k, v in c5_counts.items() if v > 0),
        "C5^2": max(k for k, v in c5sq_counts.items() if v > 0),
        "C7": max(k for k, v in c7_counts.items() if v > 0),
        "C7^2": max(k for k, v in c7sq_counts.items() if v > 0),
    }
    for name in ["C5", "C5^2", "C7", "C7^2"]:
        A = graphs[name][0]
        val, sol = milp_alpha_with_witness(A)
        coords = [coords_from_index(i, graphs[name][1], graphs[name][2]) for i in sol]
        alpha_rec[name] = {
            "exact_alpha_enumeration": enum_alpha[name],
            "exact_alpha_milp": val,
            "agree": enum_alpha[name] == val,
            "witness_size": len(WITNESSES[name]),
        }
        print(" ", name, "enum", enum_alpha[name], "MILP", val, "witness",
              len(WITNESSES[name]), "counts_by_size",
              {str(k): v for k, v in sorted((c5_counts if name == "C5" else c5sq_counts if name == "C5^2" else c7_counts if name == "C7" else c7sq_counts).items())} if name in ("C5^2", "C7^2") else "", flush=True)
        assert enum_alpha[name] == val == len(WITNESSES[name])
    assert enum_alpha == {"C5": 2, "C5^2": 5, "C7": 3, "C7^2": 10}
    receipt["alpha_exact"] = alpha_rec
    receipt["independence_polynomial_counts"] = {
        "C5": {str(k): v for k, v in sorted(c5_counts.items())},
        "C5^2": {str(k): v for k, v in sorted(c5sq_counts.items())},
        "C7": {str(k): v for k, v in sorted(c7_counts.items())},
        "C7^2": {str(k): v for k, v in sorted(c7sq_counts.items())},
    }

    # --- alpha(C7^3)=33 ---
    print("[3] exact alpha(C7^3)=33: witness + exhaustive upper bound", flush=True)
    w33 = len(WITNESSES["C7^3"])
    assert w33 == 33
    import io, contextlib
    t0 = time.time()
    c73 = alpha_c73_upper_proof(verbose=True)
    assert c73["alpha_c73_upper_le_33"]
    c73["witness_size"] = w33
    c73["alpha_c73_exact"] = 33
    c73["time_total_s"] = round(time.time() - t0, 1)
    receipt["alpha_c73"] = c73
    print("  alpha(C7^3)=33 verified: witness 33 + upper bound <=33; time", c73["time_total_s"], flush=True)

    # --- vartheta ---
    print("[4] vartheta(C5), vartheta(C7), vartheta(G27)", flush=True)
    vrec = {}
    closed = {"C5": math.sqrt(5.0),
              "C7": 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
              "G27": 9.0}
    for name, A in [("C5", A5), ("C7", A7), ("G27", A27)]:
        val, mineig, trerr = vartheta_sdp(A)
        hoff, lmin = hoffman_spectral_value(A)
        vrec[name] = {
            "vartheta_sdp_CLARABEL": val,
            "closed_form": closed[name],
            "abs_diff_sdp_closed": abs(val - closed[name]),
            "hoffman_spectral_formula": hoff,
            "adjacency_lambda_min": lmin,
            "abs_diff_sdp_spectral": abs(val - hoff),
            "X_min_eig": mineig,
            "X_trace_err": trerr,
        }
        print(" ", name, "SDP", val, "closed", closed[name], "diff", abs(val - closed[name]),
              "spectral", hoff, flush=True)
        assert abs(val - closed[name]) < 1e-5
        assert abs(val - hoff) < 1e-5
    receipt["vartheta"] = vrec

    # --- minrank(G27) <= 7 ---
    print("[5] minrank(G27) <= 7 by two independent exact methods", flush=True)
    M = np.eye(27, dtype=int) - A27.astype(int)
    r_eig = int(np.linalg.matrix_rank(M.astype(float)))
    r_frac = rank_fraction(M.tolist())
    ranks_mod = {str(p): rank_mod_prime(M.tolist(), p) for p in [2, 3, 5, 7, 11]}
    r_fac, piv, fac_ok = rank_factorization_exact(M.tolist())
    mrec = {
        "matrix": "M = I - A(G27) (Haemers fitting matrix: nonzero diagonal, zero on edges)",
        "rank_numpy_svd": r_eig,
        "rank_exact_Q": r_frac,
        "rank_mod_primes": ranks_mod,
        "exact_rank_factorization_rank": r_fac,
        "exact_factorization_M_eq_BX": bool(fac_ok),
        "pivot_columns": piv,
        "minrank_upper_bound": int(r_frac),
        "haemers_conclusion": "alpha(G27^n) <= rank(M^{tensor n}) <= 7^n hence Theta(G27) <= 7",
    }
    print(" ", json.dumps(mrec, indent=2), flush=True)
    assert r_eig == r_frac == r_fac == 7 and fac_ok
    assert all(v <= 7 for v in ranks_mod.values())
    receipt["minrank_G27"] = mrec

    receipt["status"] = "PASS"
    if "--out" in sys.argv:
        path = sys.argv[sys.argv.index("--out") + 1]
        with open(path, "w") as f:
            json.dump(receipt, f, indent=2)
        print("wrote", path)
    print("=== ALL PART B CHECKS PASS ===", flush=True)


if __name__ == "__main__":
    main()
