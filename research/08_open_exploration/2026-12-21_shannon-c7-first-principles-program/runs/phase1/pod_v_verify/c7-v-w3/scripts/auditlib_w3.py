#!/usr/bin/env python3
"""c7-v-w3 independent adversarial-audit core (stand-alone, zero shared code).

Provides:
  * exact rational enclosures for vartheta(C5)=sqrt(5) and
    vartheta(C7)=7c/(1+c), c=cos(pi/7)  (root of x^3+7x^2-49x+49 in (3,4));
  * exact small-graph library (C5, C7, G27 = SRG(27,10,1,5) on the 27 lines),
    strong products, exact independent-set verification;
  * exact alpha() by HiGHS MILP (scipy.optimize.milp) + witness re-check;
  * exact rank over Q (Fraction Gaussian elimination);
  * LOVASZ theta by cvxpy/CLARABEL (diagnostic only; exact values cross-checked);
  * fitting-tensor predicates and restriction/additivity/multiplicativity law
    testers for candidate tensor spectral points phi.

Pinned: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction as F

# ----------------------------------------------------------------------------
# 1. Exact rational intervals
# ----------------------------------------------------------------------------

def poly_eval(coeffs, x):
    """coeffs high->low, exact evaluation at Fraction x."""
    acc = F(0)
    for c in coeffs:
        acc = acc * x + c
    return acc


def isolate_unique_root(coeffs, lo, hi, bits=180):
    """Bisection for a polynomial with a unique root in [lo,hi] where the
    polynomial changes sign.  Returns (lo,hi) Fractions, width <= 2^-bits.
    Uniqueness is NOT assumed by the bisection; the caller must certify it
    separately (monotonicity / derivative sign report is printed in calibrate).
    """
    lo, hi = F(lo), F(hi)
    flo, fhi = poly_eval(coeffs, lo), poly_eval(coeffs, hi)
    assert flo != 0 and fhi != 0 and (flo < 0 < fhi or fhi < 0 < flo), (flo, fhi)
    target = F(1, 2 ** bits)
    while hi - lo > target:
        mid = (lo + hi) / 2
        fm = poly_eval(coeffs, mid)
        if fm == 0:
            return mid, mid
        if (fm < 0) == (flo < 0):
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
    return lo, hi


def sqrt5_bracket(bits=180):
    return isolate_unique_root([1, 0, -5], 2, 3, bits)


def theta_c7_bracket(bits=180):
    # theta(C7) = 7 c/(1+c), c=cos(pi/7); theta is the root of
    #   q(x) = x^3 + 7x^2 - 49x + 49
    # in (3,4).  q' = 3x^2+14x-49 > 0 on [3,4] (q'(3)=20), so the root is
    # unique there.  Sign: q(3)=-8<0, q(4)=29>0.
    return isolate_unique_root([1, 7, -49, 49], 3, 4, bits)


def frac_to_decimal_str(x: F, digits: int = 40) -> str:
    """Rounded decimal string of a Fraction (diagnostic)."""
    sign = "-" if x < 0 else ""
    x = abs(x)
    ip = x.numerator // x.denominator
    rem = x - ip
    out = []
    for _ in range(digits):
        rem *= 10
        d = rem.numerator // rem.denominator
        out.append(str(d))
        rem -= d
    return sign + str(ip) + "." + "".join(out)


# ----------------------------------------------------------------------------
# 2. Graph library
# ----------------------------------------------------------------------------

def cycle_adj(q):
    adj = [0] * q
    for i in range(q):
        adj[i] |= 1 << ((i + 1) % q)
        adj[i] |= 1 << ((i - 1) % q)
    return adj


def g27_adj():
    """Haemers G27 = complement of Schlafli = SRG(27,10,1,5) on the 27 lines.

    Lines: a_0..a_5, b_0..b_5, c_ij (0<=i<j<6).  Two lines are adjacent iff
    they intersect (c_ij with c_kl intersect when {i,j} cap {k,l} = empty).
    """
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [
        ("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    n = len(verts)
    assert n == 27
    adj = [0] * n
    for u in range(n):
        for v in range(n):
            if u == v:
                continue
            x, y = verts[u], verts[v]
            if x[0] == "a" and y[0] == "a":
                hit = False
            elif x[0] == "b" and y[0] == "b":
                hit = False
            elif {x[0], y[0]} == {"a", "b"}:
                hit = x[1] != y[1]
            elif x[0] in ("a", "b") and y[0] == "c":
                hit = x[1] in (y[1], y[2])
            elif y[0] in ("a", "b") and x[0] == "c":
                hit = y[1] in (x[1], x[2])
            else:
                hit = len({x[1], x[2]} & {y[1], y[2]}) == 0
            if hit:
                adj[u] |= 1 << v
    return verts, adj


def adj_to_matrix(adj):
    n = len(adj)
    return [[1 if (adj[i] >> j) & 1 else 0 for j in range(n)] for i in range(n)]


def strong_product_adj(a, b):
    na, nb = len(a), len(b)
    adj = [0] * (na * nb)
    for i in range(na):
        for j in range(nb):
            u = i * nb + j
            m = 0
            for i2 in range(na):
                for j2 in range(nb):
                    if (i2, j2) == (i, j):
                        continue
                    if (i2 == i or (a[i] >> i2) & 1) and (j2 == j or (b[j] >> j2) & 1):
                        m |= 1 << (i2 * nb + j2)
            adj[u] = m
    return adj


def strong_power_adj(adj, n):
    assert n >= 1
    out = adj
    for _ in range(n - 1):
        out = strong_product_adj(out, adj)
    return out


def verify_independent(adj, sel):
    """Exact zero-conflict test. Returns (ok, first_conflict_or_None)."""
    s = set(sel)
    assert len(s) == len(sel), "duplicate vertices"
    for i in sel:
        m = adj[i]
        for j in sel:
            if i != j and (m >> j) & 1:
                return False, (i, j)
    return True, None


# ----------------------------------------------------------------------------
# 3. Exact alpha (MILP) + exact rank
# ----------------------------------------------------------------------------

def alpha_milp(adj, time_limit=300.0):
    """Exact maximum independent set via HiGHS (scipy.optimize.milp)."""
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    n = len(adj)
    rows, cols, data = [], [], []
    r = 0
    for i in range(n):
        m = adj[i] >> (i + 1)
        j = i + 1
        while m:
            if m & 1:
                rows += [r, r]
                cols += [i, j]
                data += [1.0, 1.0]
                r += 1
            m >>= 1
            j += 1
    import scipy.sparse as sp
    A = coo_matrix((data, (rows, cols)), shape=(r, n)).tocsr()
    res = milp(c=-np.ones(n), integrality=np.ones(n),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    if res.x is None:
        return None, None, res.status, res.message
    x = np.rint(res.x).astype(int)
    sel = [int(i) for i in range(n) if x[i]]
    return int(sum(x)), sel, res.status, res.message


def rank_mod_q(M):
    """Exact rank of an integer/Fraction matrix over Q via Fraction elimination."""
    A = [[F(x) for x in row] for row in M]
    rows, cols = len(A), len(A[0]) if A else 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


# ----------------------------------------------------------------------------
# 4. Lovasz theta (diagnostic SDP, CLARABEL)
# ----------------------------------------------------------------------------

def theta_sdp(adj, solver="CLARABEL"):
    import cvxpy as cp
    import numpy as np
    n = len(adj)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if (adj[i] >> j) & 1:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver, tol_gap_abs=1e-10, tol_gap_rel=1e-10,
               tol_feas=1e-10, verbose=False)
    return float(prob.value), prob.status


# ----------------------------------------------------------------------------
# 5. Fitting-tensor predicates (order 3; works for any order via tuples)
# ----------------------------------------------------------------------------

def is_closed_clique(adj, tup):
    """True iff every pair in tup is equal or adjacent (reflexive clique)."""
    k = len(tup)
    for a in range(k):
        for b in range(a + 1, k):
            if tup[a] != tup[b] and not ((adj[tup[a]] >> tup[b]) & 1):
                return False
    return True


def allowed_support(adj, order):
    """All tuples in V^order that are closed cliques."""
    n = len(adj)
    return [t for t in itertools.product(range(n), repeat=order) if is_closed_clique(adj, t)]


def normalize_tensor(T):
    """Accept dict, numpy array, or nested list -> dict[(i,j,k)] -> value."""
    if isinstance(T, dict):
        return dict(T)
    import numpy as np
    A = np.asarray(T)
    out = {}
    for idx in np.ndindex(A.shape):
        v = A[idx]
        if isinstance(v, (int, float, complex)):
            if v != 0:
                out[idx] = v
        else:
            if v != 0:
                out[idx] = v
    return out


def check_fitting(T, adj, order=3):
    """Adversarial fitting check.

    Returns dict with support violations, zero diagonal entries, off-diagonal
    allowed support count, exact structural classification flags.
    """
    D = normalize_tensor(T)
    n = len(adj)
    bad = []
    for idx, v in D.items():
        if len(idx) != order:
            bad.append((idx, "wrong order"))
            continue
        if v != 0 and not is_closed_clique(adj, idx):
            bad.append((idx, v))
    diag_zero = [i for i in range(n) if D.get((i,) * order, 0) == 0]
    offdiag = [(idx, v) for idx, v in D.items() if len(set(idx)) > 1 and v != 0]
    allowed = allowed_support(adj, order)
    allowed_on_diag = [t for t in allowed if len(set(t)) == 1]
    allowed_off = [t for t in allowed if len(set(t)) > 1]
    support_allowed_off = sum(1 for t in allowed_off if t in D) if order <= 3 and n <= 8 else None
    # classification
    vals = set(D.values())
    all_equal_off = None
    if order == 3 and n <= 8:
        present = [D.get(t) for t in allowed_off]
        all_equal_off = (len(set(present)) == 1 and present[0] != 0)
    symmetric = None
    if order == 3 and n <= 8:
        symmetric = all(D.get((i, j, k), 0) == D.get((j, i, k), 0) == D.get((i, k, j), 0)
                        for (i, j, k) in itertools.product(range(n), repeat=3))
    diag_vals = [D.get((i,) * order, 0) for i in range(n)]
    return {
        "order": order,
        "n_vertices": n,
        "fitting": (len(bad) == 0 and len(diag_zero) == 0),
        "support_violations": bad[:10],
        "n_support_violations": len(bad),
        "diag_zero_vertices": diag_zero,
        "n_nonzero_entries": len(D),
        "n_offdiag_entries": len(offdiag),
        "allowed_entries": len(allowed),
        "allowed_offdiag_entries": len(allowed_off),
        "support_offdiag_present_of_allowed": support_allowed_off,
        "all_equal_offdiag_values": all_equal_off,
        "values_on_allowed_equal_up_to_scale": all_equal_off,
        "symmetric_under_leg_permutations": symmetric,
        "diagonal_values": [str(v) for v in diag_vals],
        "is_scaled_clique_tensor": bool(all_equal_off and len(set(diag_vals)) == 1 and diag_vals[0] != 0),
        "is_diagonal_tensor": len(offdiag) == 0,
    }


# ----------------------------------------------------------------------------
# 6. Tensor operations on sparse dicts (order 3 by default, general k)
# ----------------------------------------------------------------------------

def tensor_product(A, B, dimsB=None, order=3):
    """Sparse (grouped-leg) tensor product of two order-`order` tensors.

    The product lives on (V_1 (x) W_1) (x) ... (x) (V_k (x) W_k); we encode the
    pair (i_l, j_l) at leg l as integer i_l*dimsB[l] + j_l when dimsB is given.
    (This is the tensor product used in Strassen's spectral-point axioms.)
    """
    out = {}
    for ia, va in A.items():
        for ib, vb in B.items():
            if dimsB is None:
                idx = ia + ib
            else:
                idx = tuple(ia[l] * dimsB[l] + ib[l] for l in range(order))
            out[idx] = out.get(idx, 0) + va * vb
    return {k: v for k, v in out.items() if v != 0}


def tensor_power(T, dims, n):
    """Grouped-leg n-th tensor power. dims = per-leg dimensions of T."""
    if n == 1:
        return dict(T), tuple(dims)
    cur, curdims = dict(T), tuple(dims)
    for _ in range(n - 1):
        cur = tensor_product(cur, T, dimsB=dims, order=len(dims))
        curdims = tuple(curdims[l] * dims[l] for l in range(len(dims)))
    return cur, curdims


def simple_tensor(v1, v2, v3):
    out = {}
    for i, a in enumerate(v1):
        if a == 0:
            continue
        for j, b in enumerate(v2):
            if b == 0:
                continue
            for k, c in enumerate(v3):
                if c == 0:
                    continue
                out[(i, j, k)] = a * b * c
    return out


def tensor_scale(T, lam):
    return {k: v * lam for k, v in T.items() if v * lam != 0}


def flattening_matrix(T, dims, cut):
    """Matrix of the flattening across bipartition `cut` (tuple of leg ids on
    the left).  Returns list of lists (exact entries)."""
    import itertools
    left = list(cut)
    right = [l for l in range(len(dims)) if l not in left]
    rows = 1
    for l in left:
        rows *= dims[l]
    cols = 1
    for l in right:
        cols *= dims[l]
    M = [[0] * cols for _ in range(rows)]
    # mixed-radix encoding
    for idx, v in T.items():
        r = 0
        for l in left:
            r = r * dims[l] + idx[l]
        c = 0
        for l in right:
            c = c * dims[l] + idx[l]
        M[r][c] += v
    return M


def matrix_rank_exact(M):
    return rank_mod_q(M)


def tensor_direct_sum(A, B, nA, nB=None, order=3):
    """Block direct sum on disjoint blocks: support in A-block or B-block only."""
    out = dict(A)
    for idx, v in B.items():
        new = tuple((x + nA) for x in idx)
        out[new] = v
    return out


def restrict_tensor(T, maps):
    """Apply separate linear map per leg: T'(i1..ik)=sum_j prod_l maps[l][i_l][j_l] T(j).

    maps[l][i][j] is a matrix (out_dim x in_dim) with Fraction/int entries.
    """
    order = len(maps)
    # For each leg, build sparse transformed tensor
    cur = dict(T)
    for leg in range(order):
        M = maps[leg]
        out_dim = len(M)
        new = {}
        for idx, v in cur.items():
            j = idx[leg]
            for i in range(out_dim):
                m = M[i][j]
                if m != 0:
                    nidx = idx[:leg] + (i,) + idx[leg + 1:]
                    new[nidx] = new.get(nidx, 0) + m * v
        cur = {k: val for k, val in new.items() if val != 0}
        # substitute back; note: further legs use indices of the current leg positions
    return cur


def diagonal_tensor(d, order=3):
    return {(i,) * order: F(1) for i in range(d)}
