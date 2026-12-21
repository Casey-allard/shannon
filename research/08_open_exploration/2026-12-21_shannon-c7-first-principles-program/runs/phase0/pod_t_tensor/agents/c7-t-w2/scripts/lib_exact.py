"""Exact linear-algebra / C7-fitting-tensor utilities for c7-t-w2.

All ranks are computed over Q (exact integer Bareiss / Fraction elimination)
and over F_p by modular Gaussian elimination.  No floating point is used in
any rank claim (floats appear only for entropy diagnostics).
"""
import sys, itertools, math
from fractions import Fraction
sys.dont_write_bytecode = True

N = 7
PRIMES = [2, 3, 5, 7, 11, 13]


# ---------------------------------------------------------------------------
#  C7 support
# ---------------------------------------------------------------------------
def is_clique_tuple(tup, n=N):
    """True iff the set of entries of tup is a clique of C7 (size <= 2, adjacent)."""
    vs = set(tup)
    if len(vs) == 1:
        return True
    if len(vs) == 2:
        a, b = tuple(vs)
        d = (a - b) % n
        return d == 1 or d == n - 1
    return False


def allowed_tuples(d, n=N):
    """All d-tuples in Z_n^d whose support is a clique of C_n (including diagonal)."""
    out = [t for t in itertools.product(range(n), repeat=d) if is_clique_tuple(t, n)]
    return out


def validate_fitting(T, d, n=N, field_zero=0):
    """Exact check: diagonal all nonzero and every non-clique entry zero."""
    bad_zero = 0
    bad_diag = 0
    for t in itertools.product(range(n), repeat=d):
        v = T[t]
        if len(set(t)) == 1:
            if v == field_zero:
                bad_diag += 1
        elif not is_clique_tuple(t, n):
            if v != field_zero:
                bad_zero += 1
    return bad_diag == 0 and bad_zero == 0, bad_diag, bad_zero


# ---------------------------------------------------------------------------
#  Ranks
# ---------------------------------------------------------------------------
def rank_mod_p(M, p):
    """Gaussian elimination over F_p.  M is a list-of-lists or 2-D numpy array of ints."""
    if hasattr(M, "tolist"):
        M = M.tolist()
    rows = len(M)
    if rows == 0:
        return 0
    cols = len(M[0])
    a = []
    for row in M:
        rr = []
        for x in row:
            if isinstance(x, Fraction):
                rr.append((x.numerator % p) * pow(x.denominator % p, p - 2, p) % p)
            else:
                rr.append(int(x) % p)
        a.append(rr)
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if a[i][c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], p - 2, p)
        pr = a[r]
        if inv != 1:
            pr = [(x * inv) % p for x in pr]
            a[r] = pr
        for i in range(r + 1, rows):
            f = a[i][c]
            if f:
                ai = a[i]
                for j in range(c, cols):
                    ai[j] = (ai[j] - f * pr[j]) % p
        r += 1
        if r == rows:
            break
    return r


def rank_Q(M, max_exact_dim=None):
    """Exact rank over Q via Fraction Gaussian elimination.  Returns int."""
    if hasattr(M, "tolist"):
        M = M.tolist()
    rows = len(M)
    if rows == 0:
        return 0
    cols = len(M[0])
    # fast path: if all entries ints use bareiss-like fraction-free elimination on rows
    A = [[Fraction(x) for x in row] for row in M]
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        for i in range(r + 1, rows):
            f = A[i][c]
            if f != 0:
                f = f / pv
                Ai = A[i]
                for j in range(c, cols):
                    Ai[j] -= f * A[r][j]
        r += 1
        if r == rows:
            break
    return r


def rank_int_bareiss(M):
    """Exact rank over Q of an integer matrix by fraction-free Bareiss elimination."""
    if hasattr(M, "tolist"):
        M = M.tolist()
    rows = len(M)
    if rows == 0:
        return 0
    cols = len(M[0])
    if any(isinstance(x, Fraction) for row in M for x in row):
        Mi, _ = _clear_denoms(M)
        M = Mi
    A = [[int(x) for x in row] for row in M]
    rank = 0
    prev = 1
    for c in range(cols):
        piv = None
        for i in range(rank, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != rank:
            A[rank], A[piv] = A[piv], A[rank]
        pv = A[rank][c]
        for i in range(rank + 1, rows):
            f = A[i][c]
            if f != 0:
                Ai = A[i]
                Ar = A[rank]
                for j in range(c, cols):
                    Ai[j] = (pv * Ai[j] - f * Ar[j]) // prev
            # zero out vanished column
        prev = pv
        rank += 1
        if rank == rows:
            break
    return rank


def rank_field(M, field):
    """field == 'Q' or an int prime."""
    if field == "Q":
        return rank_int_bareiss(M)
    return rank_mod_p(M, field)


def _clear_denoms(M):
    """Scale a rational matrix by a common positive denominator to an integer matrix."""
    from math import gcd
    lcm = 1
    has_frac = False
    for row in M:
        for x in row:
            if isinstance(x, Fraction):
                has_frac = True
                lcm = lcm * x.denominator // gcd(lcm, x.denominator)
    if not has_frac:
        return [[int(x) for x in row] for row in M], 1
    return [[int(x * lcm) for x in row] for row in M], lcm


def rank_all_fields(M, primes=PRIMES):
    Mi, lcm = _clear_denoms(M)
    out = {"Q": rank_int_bareiss(Mi)}
    for p in primes:
        if lcm % p == 0:
            # reduce rational entries directly
            a = []
            for row in M:
                a.append([0 if x == 0 else (int(x.numerator) * pow(int(x.denominator), p - 2, p)) % p
                          for x in row])
            out[str(p)] = rank_mod_p(a, p)
        else:
            out[str(p)] = rank_mod_p(Mi, p)
    return out


# ---------------------------------------------------------------------------
#  Flattenings
# ---------------------------------------------------------------------------
def cut_subsets(d):
    """All nonempty proper subsets S of range(d), canonicalised S < complement."""
    n = 1 << d
    out = []
    for mask in range(1, n - 1):
        comp = (n - 1) ^ mask
        if mask < comp:
            out.append(tuple(i for i in range(d) if (mask >> i) & 1))
    return out


def cut_name(S, d):
    comp = tuple(i for i in range(d) if i not in S)
    return "".join(map(str, S)) + "|" + "".join(map(str, comp))


def flatten(T, S, d):
    """Flatten tensor along cut S | S^c.

    T: numpy array shape (N,)*d with integer entries (or nested).
    Returns matrix with rows indexed by assignments to S, cols by assignments to S^c,
    both in lexicographic (itertools.product) order.
    """
    import numpy as np
    T = np.asarray(T)
    comp = tuple(i for i in range(d) if i not in S)
    S = tuple(S)
    rows = list(itertools.product(range(N), repeat=len(S)))
    cols = list(itertools.product(range(N), repeat=len(comp)))
    M = np.empty((len(rows), len(cols)), dtype=object)
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            idx = [0] * d
            for k, pos in enumerate(S):
                idx[pos] = r[k]
            for k, pos in enumerate(comp):
                idx[pos] = c[k]
            M[i, j] = T[tuple(idx)]
    return M.tolist()


def flatten_all(T, d, primes=PRIMES):
    """Ranks of all distinct cuts over Q and primes."""
    out = {}
    for S in cut_subsets(d):
        M = flatten(T, S, d)
        out[cut_name(S, d)] = rank_all_fields(M, primes)
    return out


def flatten_name_list(d):
    return [cut_name(S, d) for S in cut_subsets(d)]


# ---------------------------------------------------------------------------
#  Koszul flattenings (for 3-tensors, A=B=C=F^7)
# ---------------------------------------------------------------------------
def koszul_matrix(T, p, mode=0):
    """T^{wedge p}_A : Lambda^p A (x) B* -> Lambda^{p+1} A (x) C, T in A(x)B(x)C."""
    import numpy as np
    T = np.asarray(T, dtype=object)
    if mode != 0:
        T = np.moveaxis(T, mode, 0)
    n = T.shape[0]
    subs_p = list(itertools.combinations(range(n), p))
    subs_p1 = list(itertools.combinations(range(n), p + 1))
    idx_p1 = {s: i for i, s in enumerate(subs_p1)}
    ncols = len(subs_p) * n
    nrows = len(subs_p1) * n
    M = [[0] * ncols for _ in range(nrows)]
    for iI, I in enumerate(subs_p):
        Iset = set(I)
        for b in range(n):
            col = iI * n + b
            for a in range(n):
                if a in Iset:
                    continue
                J = tuple(sorted(I + (a,)))
                sign = -1 if (sum(1 for t in I if t > a) % 2) else 1
                r0 = idx_p1[J] * n
                for c in range(n):
                    v = T[a][b][c]
                    if v:
                        M[r0 + c][col] += sign * int(v)
    return M


def koszul_data(T, primes=PRIMES, exact_Q=True):
    """Koszul ranks/denominators and the certified border-rank lower bound."""
    n = T.shape[0]
    out = {"by_p": {}, "lower_bound": 0}
    for p in range(0, n - 1):
        K = koszul_matrix(T, p)
        denom = math.comb(n - 1, p)
        rec = {"shape": [len(K), len(K[0])], "denom": denom, "ranks": {}}
        if exact_Q:
            rec["ranks"]["Q"] = rank_int_bareiss(K)
        for pr in primes:
            rec["ranks"][str(pr)] = rank_mod_p(K, pr)
        best_here = 0
        for v in rec["ranks"].values():
            best_here = max(best_here, int(math.ceil(v / denom)))
        rec["lb"] = best_here
        out["by_p"][str(p)] = rec
        out["lower_bound"] = max(out["lower_bound"], best_here)
    return out


# ---------------------------------------------------------------------------
#  Entropy diagnostics (floats only for this)
# ---------------------------------------------------------------------------
def flattening_entropies(T, d):
    """Entropy (bits) of rho_S = M_S M_S^T / tr for every distinct cut."""
    import numpy as np
    Tf = np.asarray(T, dtype=float)
    out = {}
    for S in cut_subsets(d):
        M = np.array(flatten(Tf, S, d), dtype=float)
        rho = M @ M.T
        tr = np.trace(rho)
        if tr <= 0:
            out[cut_name(S, d)] = 0.0
            continue
        w = np.linalg.eigvalsh((rho + rho.T) / (2 * tr))
        w = np.maximum(w, 0.0)
        w = w[w > 1e-14]
        w = w / w.sum()
        out[cut_name(S, d)] = float(-np.sum(w * np.log2(w)))
    return out


# ---------------------------------------------------------------------------
#  Fitting tensors (numpy object/int arrays)
# ---------------------------------------------------------------------------
def zero_tensor(d, n=N):
    import numpy as np
    return np.zeros((n,) * d, dtype=object)


def tensor_from_fn(fn, d, n=N):
    """Build integer tensor from fn(tuple)->int for all allowed tuples, zero elsewhere."""
    import numpy as np
    T = np.zeros((n,) * d, dtype=object)
    for t in allowed_tuples(d, n):
        v = fn(t)
        if v != 0:
            T[t] = int(v)
    return T


def tensor_diag(d, n=N):
    return tensor_from_fn(lambda t: 1 if len(set(t)) == 1 else 0, d, n)


def tensor_clique(d, n=N):
    return tensor_from_fn(lambda t: 1, d, n)


def _cover_cliques(n=N, singleton=6):
    s = singleton % n
    verts = [(s + i) % n for i in range(1, n)]
    cliques = []
    for i in range(0, n - 1, 2):
        cliques.append((verts[i], verts[i + 1]))
    cliques.append((s,))
    return cliques


def tensor_clique_cover(d, n=N, singleton=6):
    cliques = _cover_cliques(n, singleton)
    def fn(t):
        for c in cliques:
            if set(t) <= set(c):
                return 1
        return 0
    return tensor_from_fn(fn, d, n)


def tensor_edge_sum(d, n=N):
    """sum over the n edges {v,v+1} of 1_{e}^{otimes d}  (diag = 2)."""
    def fn(t):
        return 1 if len(set(t)) <= 2 else 0
    return tensor_from_fn(fn, d, n)


def tensor_symmetric_d3(a, b):
    """Fully S3-symmetric fitting d=3 tensor.

    a[v] = value on type-A words (one v, two v+1): T(v,v+1,v+1)=a[v].
    b[v] = value on type-B words (two v, one v+1): T(v,v,v+1)=b[v].
    Diagonal fixed to 1.
    """
    def fn(t):
        ss = set(t)
        if len(ss) == 1:
            return 1
        x, y = tuple(ss)
        # find the v with edge {x,y} = {v, v+1} mod N
        if (x + 1) % N == y:
            v = x
        else:
            v = y
        cnt_v = t.count(v)
        if cnt_v == 2:
            return int(b[v])
        else:
            return int(a[v])
    return tensor_from_fn(fn, 3)


def normalize_diag(T, d, field="Q"):
    """Scale mode 0 by 1/T(v,..,v) to make diagonal 1 (exact rationals if needed)."""
    import numpy as np
    n = T.shape[0]
    out = np.array(T, dtype=object)
    for v in range(n):
        val = T[(v,) * d]
        if val == 0:
            raise ValueError("zero diagonal")
        idx = [slice(None)] * d
        idx[0] = v
        for t in allowed_tuples(d, n):
            if t[0] != v:
                continue
            if field == "Q":
                out[t] = Fraction(int(T[t]), int(val))
            else:
                out[t] = (int(T[t]) * pow(int(val), field - 2, field)) % field
    return out
