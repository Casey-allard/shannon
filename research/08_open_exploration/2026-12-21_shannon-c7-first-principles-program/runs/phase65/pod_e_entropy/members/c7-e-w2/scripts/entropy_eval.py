#!/usr/bin/env python3
"""Independent exact evaluator for rank-d hitting subspaces K <= F_7^n (n <= 15).

Definitions (natural logarithms):
  u = 1/(2 cos(pi/7)), u_1 = u.
  D(K) = { d in {-1,0,1}^n : d K^T = 0 mod 7 },  p_d = u^{wt(d)} / Z.
  At each prefix depth i=0..n-1, group D by first i+1 coordinates;
  C_node = sum_{d in node} p_d^2 / (sum_{d in node} p_d)^2 (conditional collision).
  C_full = sum_d p_d^2.
  E_a = sum_d p_d wt(d), target = E_a * log(1/u).
  R2    = sum_i E[ -log C_i ] - target
  R_phi = sum_i E[ phi(C_i) ] - target, phi(C)=min entropy of 7-symbol law with collision C.
  R_J   = -sum_i E[ log C_i ] - target
  R_full= -log(C_full) - target
  HminusL = sum_i E[H(Y_i | prefix)] - target.

Everything here is written independently from prior phase scripts (only standard
math/numpy).  MITM splits the 15 coordinates 7+8 for D extraction.
"""
import itertools
import math
import numpy as np

P = 7
U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U)

_COEFF_CACHE = {}

def coeffs_nonzero(d):
    if d not in _COEFF_CACHE:
        arr = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int16)[1:]
        _COEFF_CACHE[d] = arr
    return _COEFF_CACHE[d]


def phi_exact(C):
    """Exact two-valued extremizer computation of phi(C) on a 7-letter alphabet."""
    C = float(C)
    if C <= 1.0 / 7.0 + 1e-15:
        return math.log(7.0)
    if C >= 1.0 - 1e-15:
        return 0.0
    best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12:
            h = math.log(m) if m > 1 else 0.0
            if h < best:
                best = h
        for k in range(1, m):
            l = m - k
            v = m * C - 1.0
            if v < -1e-14:
                continue
            v = max(v, 0.0)
            d = math.sqrt(v / (k * l))
            a = (1.0 - k * d) / m
            b = a + d
            if a < -1e-12 or b > 1.0 + 1e-12:
                continue
            a = max(a, 0.0)
            b = min(b, 1.0)
            h = 0.0
            if b > 0.0:
                h -= k * b * math.log(b)
            if a > 0.0:
                h -= l * a * math.log(a)
            if h < best:
                best = h
    if best == float("inf"):
        best = -math.log(C) if C > 0 else 0.0
    return best


def make_phi_cached(tol=1e-13):
    """Fast phi with caching rounded to `tol` (default 1e-13, error << 1e-12)."""
    cache = {}
    def f(C):
        key = round(float(C), 13)
        val = cache.get(key)
        if val is None:
            val = phi_exact(C)
            cache[key] = val
        return val
    return f


def rref_mod7(rows):
    """RREF over F7. Returns (rows_tuple, pivots_tuple) or None if rank deficient."""
    M = [[int(x) % 7 for x in r] for r in rows]
    nr = len(M)
    nc = len(M[0]) if nr else 0
    piv = []
    r = 0
    for c in range(nc):
        pr = None
        for i in range(r, nr):
            if M[i][c] != 0:
                pr = i
                break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = pow(M[r][c], 5, 7)
        M[r] = [(x * iv) % 7 for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % 7 for j in range(nc)]
        piv.append(c)
        r += 1
        if r == nr:
            break
    if r != nr:
        return None
    return tuple(tuple(row) for row in M), tuple(piv)


def rank_mod7(rows):
    rr = rref_mod7(rows)
    return 0 if rr is None else len(rr[0])


def hitting_bad(K, chunk=20000):
    """Count nonzero coefficient vectors a in F7^d with no coordinate of aK in {3,4}."""
    Karr = np.array(K, dtype=np.int16)
    d = len(K)
    co = coeffs_nonzero(d)
    bad = 0
    for s in range(0, len(co), chunk):
        V = (co[s:s + chunk] @ Karr) % 7
        bad += int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))
    return bad


def signed_kernel_mitm(K):
    """Return list of (signed_tuple, weight), with signed entries in {-1,0,1}, all d in D(K).
    Includes zero vector. Split n//2 + (n-n//2) coordinates, syndromes in F7^d matched to zero.
    """
    Kmod = np.array([[int(x) % 7 for x in row] for row in K], dtype=np.int16)
    d = Kmod.shape[0]
    n = Kmod.shape[1]
    n1 = n // 2
    n2 = n - n1
    def enumerate_half(k, cols):
        arr = np.array(list(itertools.product((0, 1, -1), repeat=k)), dtype=np.int8)
        mod = np.where(arr == -1, 6, arr).astype(np.int16)
        Kpart = Kmod[:, cols]
        syn = (mod.astype(np.int32) @ Kpart.T.astype(np.int32)) % 7
        pw = [7 ** (d - 1 - i) for i in range(d)]
        code = np.zeros(len(arr), dtype=np.int64)
        for i in range(d):
            code += syn[:, i].astype(np.int64) * pw[i]
        wt = (arr != 0).sum(axis=1).astype(np.int8)
        return arr, code, wt
    Larr, Lcode, Lwt = enumerate_half(n1, list(range(n1)))
    Rarr, Rcode, Rwt = enumerate_half(n2, list(range(n1, n)))
    # key on right: (-syn) mod7 so that Lsyn == key
    # decode Rcode digits to negative mod7
    Rneg = np.zeros(len(Rarr), dtype=np.int64)
    tmp = Rcode.copy()
    for i in range(d - 1, -1, -1):
        dig = tmp % 7
        tmp //= 7
        Rneg += ((-dig) % 7).astype(np.int64) * (7 ** (d - 1 - i))
    buckets = {}
    for j, key in enumerate(Rneg.tolist()):
        buckets.setdefault(int(key), []).append(j)
    out = []
    for i, key in enumerate(Lcode.tolist()):
        js = buckets.get(int(key))
        if js is None:
            continue
        la = Larr[i].tolist()
        lw = int(Lwt[i])
        for j in js:
            ra = Rarr[j].tolist()
            wt = lw + int(Rwt[j])
            out.append((tuple(la + ra), U ** wt))
    return out


def sequential_stats(D, n=15, order=None, phi_func=phi_exact):
    """Evaluate exact sequential R2/Rphi/RJ/Rfull/HminusL on D list[(signed_tuple,weight)].
    If order is provided, permute coordinates: new coordinate j = old coordinate order[j].
    """
    if order is not None:
        D = [(tuple(d[i] for i in order), w) for d, w in D]
    leaves = [(d, float(w)) for d, w in D]
    Z = sum(w for _, w in leaves)
    q = [w / Z for _, w in leaves]
    Ea = sum(qi * sum(1 for x in d if x != 0) for qi, (d, w) in zip(q, leaves))
    target = Ea * LN1U
    Cfull = sum(qi * qi for qi in q)
    EC = [0.0] * n
    Elog = [0.0] * n
    Ephi = [0.0] * n
    EH = [0.0] * n

    def rec(idxs, depth, den, prob):
        if depth >= n:
            return
        groups = {}
        gweights = {}
        for j in idxs:
            key = leaves[j][0][depth]
            w = leaves[j][1]
            groups.setdefault(key, []).append(j)
            gweights[key] = gweights.get(key, 0.0) + w
        C = 0.0
        H = 0.0
        for key, w in gweights.items():
            p = w / den
            C += p * p
            if p > 0.0:
                H -= p * math.log(p)
        EC[depth] += prob * C
        Elog[depth] += prob * (-math.log(C))
        Ephi[depth] += prob * phi_func(C)
        EH[depth] += prob * H
        if depth < n - 1:
            for key, ids in groups.items():
                w = gweights[key]
                rec(ids, depth + 1, w, prob * (w / den))
    rec(list(range(len(leaves))), 0, Z, 1.0)
    return {
        "D_size": len(leaves),
        "Z": Z,
        "E_a": Ea,
        "target": target,
        "C_full": Cfull,
        "EC": EC,
        "Elog": Elog,
        "Ephi": Ephi,
        "EH": EH,
        "R2": sum(Elog) - target,
        "R_phi": sum(Ephi) - target,
        "R_J": -sum(math.log(x) for x in EC) - target,
        "R_full": -math.log(Cfull) - target,
        "HminusL": sum(EH) - target,
    }


def evaluate(K, n=15, check_hit=True, phi_func=phi_exact, order=None):
    """Full independent evaluation of a raw 5x15 generator K."""
    rr = rref_mod7(K)
    if rr is None:
        return {"rank_ok": False}
    R, piv = rr
    bad = hitting_bad(R) if check_hit else None
    D = signed_kernel_mitm(R)
    st = sequential_stats(D, n=n, order=order, phi_func=phi_func)
    st.update({
        "rank_ok": True,
        "rank": len(R),
        "pivots": list(piv),
        "hitting_bad": bad,
        "hitting_ok": (bad == 0) if bad is not None else None,
        "K_rref": [list(r) for r in R],
    })
    return st


BASELINE_K15 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
BASELINE_K15 = [r + [0, 0, 0] for r in BASELINE_K15] + [[0] * 12 + [1, 2, 3]]
