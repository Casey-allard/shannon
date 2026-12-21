"""Core exact tools for C7-fitting tensors on V = Z/7.

Conventions
-----------
* A d-tensor is a dict (or numpy array) indexed by tuples in (Z/7)^d.
* C7 has edges {v, v+1 mod 7}; it is triangle-free, so cliques are of size 1 or 2.
* A tensor is C7-fitting iff T(v,...,v) != 0 for all v and T(v_1,...,v_d) = 0
  whenever {v_1,...,v_d} is not a clique (i.e. contains two distinct non-adjacent values).
* All exact rank computations are over Q (Fractions) or F_p (integers mod p).
"""
import sys
sys.dont_write_bytecode = True
from fractions import Fraction
from itertools import product
import numpy as np

P = 7
VERT = list(range(P))


def adj(a, b):
    d = (a - b) % P
    return d == 1 or d == 6


def is_clique(vals):
    """True iff the set of values is a clique of C7 (size 1 or 2 adjacent)."""
    s = set(v % P for v in vals)
    if len(s) == 1:
        return True
    if len(s) == 2:
        a, b = tuple(s)
        return adj(a, b)
    return False


def allowed_tuples(d):
    """All length-d tuples whose value set is a clique of C7.
    Count: 7 + 7*(2^d - 2) = 7(2^d - 1)."""
    out = []
    for t in product(range(P), repeat=d):
        if is_clique(t):
            out.append(t)
    return out


def support_mask(d):
    m = np.zeros((P,) * d, dtype=bool)
    for t in allowed_tuples(d):
        m[t] = True
    return m


def index_support(d):
    """List of allowed flat indices (base-7) for order d."""
    idx = []
    for t in product(range(P), repeat=d):
        if is_clique(t):
            n = 0
            for v in t:
                n = n * P + v
            idx.append(n)
    return sorted(idx)


def flat(t):
    n = 0
    for v in t:
        n = n * P + v
    return n


def unflat(n, d):
    t = []
    for _ in range(d):
        t.append(n % P)
        n //= P
    return tuple(reversed(t))


def tensor_from_dict(d, entries):
    A = np.zeros((P,) * d, dtype=object)
    for t, v in entries.items():
        A[t] = v
    return A


def to_list(T):
    return np.asarray(T, dtype=object)


def nonzero_diag(T, d):
    for v in range(P):
        if T[(v,) * d] == 0:
            return False
    return True


def is_fitting(T, d):
    """Exact fitting check for a numpy object/int array of shape (7,)*d."""
    if not nonzero_diag(T, d):
        return False
    for t in product(range(P), repeat=d):
        if not is_clique(t) and T[t] != 0:
            return False
    return True


# ---------------------------------------------------------------- ranks ----

def rank_mod(mat, p):
    """Rank of an integer/rational matrix (list of rows of ints, or numpy int) over F_p."""
    A = np.array(mat, dtype=object) if not isinstance(mat, np.ndarray) else mat
    if A.ndim == 1:
        A = A.reshape(1, -1)
    m, n = A.shape
    rows = []
    for i in range(m):
        row = []
        for x in A[i]:
            if isinstance(x, Fraction):
                row.append((x.numerator % p) * pow(x.denominator % p, p - 2, p) % p)
            else:
                row.append(int(x) % p)
        rows.append(row)
    r = 0
    pivcols = []
    for col in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][col] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][col] % p, p - 2, p)
        pivrow = [(x * inv) % p for x in rows[r]]
        rows[r] = pivrow
        for i in range(m):
            if i != r and rows[i][col] % p:
                f = rows[i][col] % p
                ri = rows[i]
                rows[i] = [(ri[j] - f * pivrow[j]) % p for j in range(n)]
        pivcols.append(col)
        r += 1
        if r == m:
            break
    return r


def rank_Q(mat):
    """Exact rank over Q using Fraction Gaussian elimination."""
    A = np.asarray(mat, dtype=object)
    if A.ndim == 1:
        A = A.reshape(1, -1)
    m, n = A.shape
    rows = [[Fraction(x) for x in A[i]] for i in range(m)]
    r = 0
    for col in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pivval = rows[r][col]
        rows[r] = [x / pivval for x in rows[r]]
        for i in range(m):
            if i != r and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [rows[i][j] - f * rows[r][j] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def rank_int_bareiss(mat, tol_rows=None):
    """Exact rank over Q of an integer matrix via fraction-free Gaussian elimination.
    Each row update uses row <- pivval*row - a*pivrow, then divides by the gcd of the
    row entries (exact, keeps integers small).  No fractions are used."""
    from math import gcd
    from functools import reduce
    A = np.asarray(mat, dtype=object)
    if A.ndim == 1:
        A = A.reshape(1, -1)
    from math import lcm
    m, n = A.shape
    rows = []
    for i in range(m):
        row0 = A[i]
        den = 1
        for x in row0:
            if isinstance(x, Fraction):
                den = lcm(den, x.denominator)
        rows.append([int(x * den) if isinstance(x, Fraction) else int(x) for x in row0])
    r = 0
    for col in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        rr = rows[r]
        pivval = rr[col]
        for i in range(r + 1, m):
            ri = rows[i]
            a = ri[col]
            if a != 0:
                newrow = [pivval * ri[j] - a * rr[j] for j in range(n)]
                g = reduce(gcd, (abs(x) for x in newrow if x != 0), 0)
                if g > 1:
                    newrow = [x // g for x in newrow]
                rows[i] = newrow
        r += 1
        if r == m:
            break
    return r


# --------------------------------------------------------- flattenings -----

def flatten_matrix(T, d, left):
    """Matrix with rows indexed by tuples on `left`, cols indexed by the rest.
    `left` is an iterable of factor positions in increasing order."""
    left = tuple(sorted(left))
    rest = tuple(i for i in range(d) if i not in left)
    A = np.asarray(T, dtype=object)
    nL = P ** len(left)
    nR = P ** len(rest)
    M = np.zeros((nL, nR), dtype=object)
    for t in product(range(P), repeat=d):
        val = A[t]
        if val == 0:
            continue
        i = 0
        for k in left:
            i = i * P + t[k]
        j = 0
        for k in rest:
            j = j * P + t[k]
        M[i, j] += val
    return M


def all_nontrivial_cuts(d):
    """Canonical representative cuts: subsets S containing factor 0 (and not all)."""
    cuts = []
    for mask in range(1, 1 << d):
        if not (mask & 1):
            continue
        S = tuple(i for i in range(d) if mask >> i & 1)
        if len(S) == d:
            continue
        cuts.append(S)
    return cuts


def flattening_ranks(T, d, method="bareiss", primes=(2, 3, 5, 7, 11, 13, 101)):
    """Ranks of all distinct (up to transpose) nontrivial flattenings.
    Returns dict canonical-key -> rank. For each cut we take the smaller side as left
    to keep matrix tiny. We compute over Q (bareiss or fractions) and mod primes."""
    A = np.asarray(T, dtype=object)
    out = {}
    for S in all_nontrivial_cuts(d):
        comp = tuple(i for i in range(d) if i not in S)
        key = S if len(S) <= len(comp) else comp
        if key in out:
            continue
        M = flatten_matrix(A, d, key)
        # quick zero check
        nz = any(M[i, j] != 0 for i in range(M.shape[0]) for j in range(M.shape[1]))
        if not nz:
            out[key] = 0
            continue
        if method == "fractions":
            rq = rank_Q(M)
        elif method == "bareiss":
            rq = rank_int_bareiss(M)
        else:
            rq = None
        modr = {p: rank_mod(M, p) for p in primes}
        out[key] = {"Q": rq, "mod": modr}
    return out


# --------------------------------------------------------- spectra --------

def density_matrix(M, real=False):
    """Return singular values of the flattening matrix M (numpy float)."""
    A = np.asarray([[complex(x) if not real else float(x) for x in row] for row in M])
    if np.iscomplexobj(A):
        s = np.linalg.svd(A, compute_uv=False)
        return s
    return np.linalg.svd(A.astype(float), compute_uv=False)


def entropy(svs, base=2):
    """Shannon entropy of squared singular values (normalized)."""
    p = np.asarray(svs, dtype=float) ** 2
    tot = p.sum()
    if tot <= 0:
        return 0.0
    p = p / tot
    p = p[p > 1e-15]
    return float(-(p * np.log(p)).sum() / np.log(base))
