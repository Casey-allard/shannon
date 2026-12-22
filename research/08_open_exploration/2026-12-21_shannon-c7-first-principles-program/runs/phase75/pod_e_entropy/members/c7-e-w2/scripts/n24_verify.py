#!/usr/bin/env python3
r"""c7-e-w2 Phase75: independent construction + exact verification of
n24 = n21 D7633 (rank7) oplus line(1,2,3) (rank1).

Standalone implementation (does not import any peer library).

Sections
  A  structure: block_diag, F7 RREF, rank/pivots, exact hitting brute over
     all 7^8-1 = 5764800 nonzero codewords.
  B  D exact: direct independent 12+12 MITM on n24; independent 10+11 MITM
     on n21; {-1,0,1}^3 enumeration of line; lexicographic set equality
     D24 == D21 x D3; box/kernel/uniqueness checks; exact weight histograms
     (+ optional full F7^8 dense DP weight histogram).
  C  float64 trie: two independent implementations (numpy prefix-code trie
     and pure-Python dict trie) for n24, n21, line; full product-D metrics
     Rphi/R2/RJ/Rfull/H-L/Ea/target/Z/Cfull; additive/multiplicative checks.
  D  high-precision Decimal (prec 80) trie: full D24 and both factors;
     additive identities and comparison against float64.
  E  comparison against old n24 record and brief expectations.

Outputs (all under ../outputs/): 01..06 JSON + final_summary.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from decimal import Decimal, getcontext, localcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

P = 7
U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U)

# ---------------------------------------------------------------------------
# Input pinned verbatim in PHASE75_BRIEF.md (Phase74 w2 final n21 D7633).
# ---------------------------------------------------------------------------
K21 = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 4, 0, 2, 0, 1, 5, 0, 0, 0, 3, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 3, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 5, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 4, 3, 0, 4, 0, 0, 6, 0, 2, 0, 6, 0, 1],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 3, 0, 0],
]
LINE_ROW = [1, 2, 3]

BRIEF = {
    "n21": {
        "Rphi": 0.9606797317418057,
        "Rphi_dec80": "0.9606797317418040396411121408238187008414296847184380401800204474696411",
        "R2": 0.6198393001165323, "RJ": 0.43623425454101294,
        "Rfull": -0.4941434901343822, "Ea": 7.539485984017253,
        "target": 4.43972136265206, "Cfull": 0.01934003706397179,
        "Z": 7.832192218161073, "D": 7633, "rank": 7,
        "pivots": [0, 1, 2, 3, 4, 5, 13], "bad": 0, "nonzero": 823542,
    },
    "line": {
        "Rphi": 0.1524906629536505, "R2": 0.08125121108865302,
        "RJ": 0.08125121108865302, "Rfull": 0.08125121108865302,
        "HminusL": 0.2940346353704522, "Z": 1.341830377654359,
        "D": 3, "rank": 1, "pivots": [0], "bad": 0, "nonzero": 6,
    },
    "n24_expected": {
        "Rphi": 1.113170394695,
        "R2": 0.7010905112051853, "RJ": 0.5174854656296651,
        "Rfull": -0.4128922790457292, "HminusL": 2.3522770829636175,
        "Ea": 8.30373394712845, "target": 4.88975840965778,
        "Cfull": 0.01136835, "Z": 10.50947344195660,
        "D": 22899, "rank": 8, "pivots": [0, 1, 2, 3, 4, 5, 13, 21],
        "bad": 0, "nonzero": 5764800,
    },
    "n24_old": {
        "Rphi": 1.1169961080014525, "R2": 0.6929631464546269,
        "RJ": 0.5174412455217761, "Rfull": -0.3179634361563171,
        "HminusL": 2.3522770829636181, "Ea": 8.1302349818002639,
        "target": 4.7875913568376651, "Cfull": 0.0114515759524865,
        "Z": 10.5094734419566045, "D": 22759, "rank": 8,
        "pivots": [0, 1, 2, 3, 5, 9, 18, 19], "bad": 0,
        "nonzero": 5764800,
    },
}


def save_json(name, obj):
    path = OUT / name
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, sort_keys=False)
    return str(path)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Decimal):
        return format(o, "f")
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ===========================================================================
# A. F7 structure / hitting
# ===========================================================================
def rref_mod7(K):
    M = [[int(v) % P for v in row] for row in K]
    ncols = len(M[0])
    piv = []
    r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(M)) if M[i][c]), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], P - 2, P)
        M[r] = [(v * inv) % P for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % P for j in range(ncols)]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def hitting_brute(K, chunk=300_000):
    R, piv = rref_mod7(K)
    r = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int64)
    total = P ** r
    bad_all = 0
    bad_nonzero = 0
    hit_nonzero = 0
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        t = idx.copy()
        dig = np.empty((en - st, r), dtype=np.int64)
        for j in range(r - 1, -1, -1):
            dig[:, j] = t % P
            t //= P
        V = (dig @ A) % P
        hit = np.any((V == 3) | (V == 4), axis=1)
        bad_all += int(np.sum(~hit))
        nz = idx != 0
        bad_nonzero += int(np.sum((~hit) & nz))
        hit_nonzero += int(np.sum(hit & nz))
    return {
        "rank": r, "n": n, "pivots": piv, "total_words": total,
        "nonzero_words": total - 1, "bad_nonzero": bad_nonzero,
        "bad_including_zero": bad_all, "hit_nonzero": hit_nonzero,
        "hitting_ok": bad_nonzero == 0, "exhaustive": True,
    }


# ===========================================================================
# B. Exact D constructions
# ===========================================================================
def box_vectors(n):
    total = 3 ** n
    idx = np.arange(total, dtype=np.int64)
    out = np.empty((total, n), dtype=np.int8)
    t = idx.copy()
    for j in range(n - 1, -1, -1):
        out[:, j] = (t % 3).astype(np.int8) - 1
        t //= 3
    return out


def mitm_D(K, split):
    """Exact D = {d in {-1,0,1}^n : K d^T = 0 mod 7} by split MITM."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    boxL = box_vectors(split)
    boxR = box_vectors(n - split)
    synL = (boxL.astype(np.int64) @ K[:, :split].T) % P
    synR = (boxR.astype(np.int64) @ K[:, split:].T) % P
    pw = (P ** np.arange(r)).astype(np.int64)
    keyL = synL @ pw
    keyR = ((-synR) % P) @ pw
    oL = np.argsort(keyL, kind="stable")
    oR = np.argsort(keyR, kind="stable")
    sL = keyL[oL]
    sR = keyR[oR]
    uL, stL, ctL = np.unique(sL, return_index=True, return_counts=True)
    uR, stR, ctR = np.unique(sR, return_index=True, return_counts=True)
    common, il, ir = np.intersect1d(uL, uR, return_indices=True)
    na = ctL[il].astype(np.int64)
    nb = ctR[ir].astype(np.int64)
    counts = na * nb
    total = int(counts.sum())
    grp = np.repeat(np.arange(len(common), dtype=np.int64), counts)
    starts = np.cumsum(counts) - counts
    pos = np.arange(total, dtype=np.int64) - np.repeat(starts, counts)
    nbg = nb[grp]
    aoff = pos // nbg
    boff = pos % nbg
    Aidx = oL[stL[il][grp] + aoff]
    Bidx = oR[stR[ir][grp] + boff]
    D = np.hstack([boxL[Aidx], boxR[Bidx]]).astype(np.int8)
    # groups with no match contribute nothing
    matched = counts > 0
    return D, {
        "split": [int(split), int(n - split)],
        "box_left": int(len(boxL)), "box_right": int(len(boxR)),
        "distinct_syndromes_left": int(len(uL)),
        "distinct_syndromes_right": int(len(uR)),
        "common_syndrome_keys": int(len(common)),
        "matched_keys": int(matched.sum()),
        "pair_count": total,
    }


def sort_rows(D):
    A = np.ascontiguousarray(D, dtype=np.int8)
    v = A.view(np.dtype((np.void, A.dtype.itemsize * A.shape[1]))).ravel()
    order = np.argsort(v, kind="stable")
    return A[order]


def D_digest(D):
    A = sort_rows(D)
    h = hashlib.sha256()
    h.update(A.tobytes())
    h.update(str(A.shape).encode())
    return h.hexdigest()


def weight_hist(wt):
    vals, cnts = np.unique(np.asarray(wt), return_counts=True)
    return {int(k): int(c) for k, c in zip(vals, cnts)}


def weight_hist_dp_dense(K, verbose=False):
    """Independent exact weight histogram via dense DP over F7^rank."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    G = P ** r
    pw = np.array([P ** i for i in range(r)], dtype=np.int64)
    codes = np.arange(G, dtype=np.int64)
    digits = np.empty((r, G), dtype=np.int8)
    x = codes.copy()
    for i in range(r):
        digits[i] = (x % P).astype(np.int8)
        x //= P
    dp = np.zeros((n + 1, G), dtype=np.float64)
    dp[0, 0] = 1.0
    t0 = time.time()
    for j in range(n):
        col = K[:, j].astype(np.int64)
        cminus = ((digits.astype(np.int64) - col[:, None]) % P).T @ pw
        cplus = ((digits.astype(np.int64) + col[:, None]) % P).T @ pw
        wmax = min(j + 1, n)
        for w in range(wmax, 0, -1):
            dp[w] += dp[w - 1][cminus] + dp[w - 1][cplus]
        if verbose and (j + 1) % 4 == 0:
            print(f"    DP col {j+1}/{n} {time.time()-t0:.1f}s", flush=True)
    out = {}
    for w in range(n + 1):
        v = float(dp[w, 0])
        if v > 0:
            iv = int(round(v))
            assert abs(v - iv) < 1e-6, (w, v)
            out[w] = iv
    return out


# ===========================================================================
# C. float64 trie metrics (two independent implementations)
# ===========================================================================
def phi_scalar(C):
    C = float(C)
    if C >= 1.0:
        return 0.0
    if C <= 1.0 / 7.0:
        return math.log(7.0)
    best = float("inf")
    for m in range(2, 8):
        V = C - 1.0 / m
        if V < -1e-14:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            l = m - k
            db = math.sqrt(V * l / (k * m))
            da = math.sqrt(V * k / (l * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            if a < -1e-12:
                continue
            a = max(0.0, a)
            ent = -k * b * math.log(b) - (l * a * math.log(a) if a > 0 else 0.0)
            if ent < best:
                best = ent
    return best


_phi_vec_cache = {}


def phi_vec(C):
    C = np.asarray(C, dtype=np.float64)
    key = C.tobytes()
    hit = _phi_vec_cache.get(key)
    if hit is not None:
        return hit
    best = np.full(C.shape, np.inf)
    for m in range(2, 8):
        for k in range(1, m):
            l = m - k
            V = C - 1.0 / m
            ok = V >= -1e-14
            Vp = np.maximum(V, 0.0)
            b = 1.0 / m + np.sqrt(Vp * l / (k * m))
            a = 1.0 / m - np.sqrt(Vp * k / (l * m))
            ok &= a >= -1e-12
            a2 = np.maximum(a, 0.0)
            sa = np.where(a2 > 0, a2, 1.0)
            ent = -k * b * np.log(b) - l * np.where(a2 > 0, a2 * np.log(sa), 0.0)
            best = np.where(ok, np.minimum(best, ent), best)
    best = np.where(C >= 1.0, 0.0, best)
    best = np.where(C <= 1.0 / 7.0, math.log(7.0), best)
    _phi_vec_cache[key] = best
    return best


def trie_numpy(D, wt):
    D = np.asarray(D, dtype=np.int8)
    N, n = D.shape
    wt = np.asarray(wt, dtype=np.int64)
    w = U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    cf = float(np.dot(p, p))
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    nodes = np.zeros(n, dtype=np.int64)
    code = np.zeros(N, dtype=np.int64)
    uniq_prev = None
    mass_prev = None
    for L in range(n):
        code = code * 3 + (D[:, L].astype(np.int64) + 1)
        uniq, inv = np.unique(code, return_inverse=True)
        mass = np.bincount(inv, weights=p, minlength=len(uniq)).astype(np.float64)
        if L == 0:
            parent_mass = np.array([1.0])
            par_idx = np.zeros(len(uniq), dtype=np.int64)
        else:
            pc = uniq // 3
            par_idx = np.searchsorted(uniq_prev, pc)
            assert np.all(uniq_prev[par_idx] == pc)
            parent_mass = mass_prev
        ratio2 = (mass / parent_mass[par_idx]) ** 2
        C = np.bincount(par_idx, weights=ratio2, minlength=len(parent_mass)).astype(np.float64)
        EC[L] = float(np.sum(parent_mass * C))
        EL[L] = float(np.sum(parent_mass * (-np.log(C))))
        EP[L] = float(np.sum(parent_mass * phi_vec(C)))
        nodes[L] = len(uniq)
        code = uniq[inv]
        uniq_prev = uniq
        mass_prev = mass
    return {
        "D": int(N), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "H": H, "lnZ": math.log(Z), "C_full": cf, "HminusL": H - target,
        "R_phi": float(EP.sum() - target), "R2": float(EL.sum() - target),
        "R_J": float(-np.log(EC).sum() - target),
        "R_full": float(-math.log(cf) - target),
        "EC": EC.tolist(), "EL": EL.tolist(), "EP": EP.tolist(),
        "nodes": nodes.tolist(), "total_nodes": int(nodes.sum()),
    }


def trie_scalar(D, wt):
    """Pure-Python dict prefix trie (independent of the numpy path)."""
    D = np.asarray(D, dtype=np.int8)
    N, n = D.shape
    wt = np.asarray(wt, dtype=np.int64)
    W = U ** wt.astype(np.float64)
    Z = float(W.sum())
    p = W / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * LN1U
    cf = float(np.dot(p, p))
    H = float(-sum(float(q) * math.log(float(q)) for q in p if q > 0))
    lev = [dict() for _ in range(n + 1)]
    for d, pr in zip(D.tolist(), p.tolist()):
        for L in range(n + 1):
            key = tuple(d[:L])
            lev[L][key] = lev[L].get(key, 0.0) + pr
    EC = [0.0] * n
    EL = [0.0] * n
    EP = [0.0] * n
    nodes = []
    for i in range(n):
        child = {}
        for ch, cm in lev[i + 1].items():
            child.setdefault(ch[:i], []).append(cm)
        nodes.append(len(child))
        for par, m in lev[i].items():
            if m <= 0:
                continue
            ms = child.get(par, [])
            C = sum((cm / m) ** 2 for cm in ms)
            if C < 1.0 / 7.0:
                C = 1.0 / 7.0
            if C > 1.0:
                C = 1.0
            EC[i] += m * C
            EL[i] += m * (-math.log(C))
            EP[i] += m * phi_scalar(C)
    return {
        "D": int(N), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "H": H, "lnZ": math.log(Z), "C_full": cf, "HminusL": H - target,
        "R_phi": float(sum(EP) - target), "R2": float(sum(EL) - target),
        "R_J": float(sum(-math.log(x) for x in EC) - target),
        "R_full": float(-math.log(cf) - target),
        "EC": EC, "EL": EL, "EP": EP, "nodes": nodes,
    }


STAT_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


# ===========================================================================
# D. Decimal trie
# ===========================================================================
def _dec_pi(prec):
    old = getcontext().prec
    getcontext().prec = prec + 14

    def atan_inv(x):
        x = Decimal(x)
        x2 = x * x
        term = Decimal(1) / x
        total = term
        k = 1
        sign = -1
        eps = Decimal(10) ** (-(prec + 10))
        while True:
            term = term / x2
            k += 2
            add = term / k
            if abs(add) < eps:
                break
            total += sign * add
            sign = -sign
        return total

    pi = 16 * atan_inv(5) - 4 * atan_inv(239)
    getcontext().prec = old
    return pi


_DEC_CONST = {}


def dec_constants(prec):
    if prec in _DEC_CONST:
        return _DEC_CONST[prec]
    old = getcontext().prec
    getcontext().prec = prec + 12
    pi = _dec_pi(prec + 12)
    x = pi / Decimal(7)
    x2 = x * x
    term = Decimal(1)
    total = Decimal(1)
    nn = 0
    eps = Decimal(10) ** (-(prec + 10))
    while True:
        nn += 1
        term = -term * x2 / Decimal((2 * nn - 1) * (2 * nn))
        total += term
        if abs(term) < eps:
            break
    cosv = total
    u = Decimal(1) / (2 * cosv)
    ln1u = (Decimal(1) / u).ln()
    getcontext().prec = old
    _DEC_CONST[prec] = (pi, cosv, u, ln1u)
    return _DEC_CONST[prec]


_PHI_DEC = {}


def phi_dec(C, prec):
    key = (str(C), prec)
    hit = _PHI_DEC.get(key)
    if hit is not None:
        return hit
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / 7:
        _PHI_DEC[key] = ln7
        return ln7
    if C >= 1:
        _PHI_DEC[key] = Decimal(0)
        return Decimal(0)
    best = None
    # Every trie conditional has at most 3 children, so C >= 1/3 and the
    # exact extremizer uses m in {2,3}; fall back to 2..7 for C < 1/3.
    ms = (2, 3) if C >= Decimal(1) / 3 - Decimal(10) ** (-(prec - 6)) else range(2, 8)
    for m in ms:
        V = C - Decimal(1) / m
        if V < -Decimal(10) ** (-(prec - 6)):
            continue
        if V < 0:
            V = Decimal(0)
        for k in range(1, m):
            l = m - k
            bb = Decimal(1) / m + (V * l / (k * m)).sqrt()
            aa = Decimal(1) / m - (V * k / (l * m)).sqrt()
            if aa < -Decimal(10) ** (-(prec - 8)) or bb <= 0:
                continue
            if aa < 0:
                aa = Decimal(0)
            H = Decimal(0)
            if bb > 0:
                H -= k * bb * bb.ln()
            if aa > 0:
                H -= l * aa * aa.ln()
            if best is None or H < best:
                best = H
    if best is None:
        best = -C.ln()
    _PHI_DEC[key] = best
    return best


def trie_decimal(D, wt, prec=80):
    old = getcontext().prec
    getcontext().prec = prec
    try:
        pi, cosv, u, ln1u = dec_constants(prec)
        D = np.asarray(D, dtype=np.int8)
        N, n = D.shape
        wt = np.asarray(wt, dtype=np.int64)
        wts = wt.tolist()
        maxw = int(wt.max()) if N else 0
        upow = [Decimal(1)]
        for _ in range(2 * maxw):
            upow.append(upow[-1] * u)
        rows = [bytes((int(x) + 1) for x in D[i]) for i in range(N)]
        Z = sum((upow[w] for w in wts), Decimal(0))
        Ea = sum((upow[w] * w for w in wts), Decimal(0)) / Z
        target = Ea * ln1u
        cnum = sum((upow[2 * w] for w in wts), Decimal(0))
        Cfull = cnum / (Z * Z)
        H = -sum(((upow[w] / Z) * ((upow[w] / Z).ln()) for w in wts), Decimal(0))
        parent_mass = {0: Z}
        pcodes = [0] * N
        EP = []
        EL = []
        EC = []
        nodes = []
        for lev in range(n):
            child = {}
            for i in range(N):
                c = pcodes[i] * 3 + rows[i][lev]
                pcodes[i] = c
                child[c] = child.get(c, Decimal(0)) + upow[wts[i]]
            bypar = {}
            for c, m in child.items():
                bypar.setdefault(c // 3, []).append(m)
            ep = Decimal(0)
            el = Decimal(0)
            ec = Decimal(0)
            for par, ms in bypar.items():
                M = parent_mass[par]
                pi_ = M / Z
                s2 = sum((m * m for m in ms), Decimal(0))
                C = s2 / (M * M)
                if C < Decimal(1) / 7:
                    C = Decimal(1) / 7
                if C > 1:
                    C = Decimal(1)
                if C == 1:
                    ec += pi_
                    continue
                ep += pi_ * phi_dec(C, prec)
                el += pi_ * (-C.ln())
                ec += pi_ * C
            EP.append(ep)
            EL.append(el)
            EC.append(ec)
            nodes.append(len(child))
            parent_mass = child
        Rphi = sum(EP, Decimal(0)) - target
        R2 = sum(EL, Decimal(0)) - target
        RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
        Rfull = -Cfull.ln() - target
        return {
            "prec": prec, "D": N, "n": n,
            "pi": pi, "cos_pi_over_7": cosv, "u": u, "ln1u": ln1u,
            "Z": Z, "Ea": Ea, "target": target, "H": H, "C_full": Cfull,
            "R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "HminusL": H - target, "lnZ": Z.ln(),
            "EP": EP, "EL": EL, "EC": EC,
            "nodes": nodes, "total_nodes": int(sum(nodes)),
        }
    finally:
        getcontext().prec = old


# ===========================================================================
# main
# ===========================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-dp", action="store_true")
    ap.add_argument("--skip-decimal", action="store_true")
    ap.add_argument("--prec", type=int, default=80)
    args = ap.parse_args()
    t_all = time.time()
    checks = []

    def check(cid, ok, detail=""):
        checks.append({"id": cid, "pass": bool(ok), "detail": str(detail)})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)

    # ---------------- A. structure ----------------
    K24 = [row + [0, 0, 0] for row in K21] + [[0] * 21 + LINE_ROW]
    K24a = np.array(K24, dtype=np.int64) % P
    K21a = np.array(K21, dtype=np.int64) % P
    KA = np.array([[1, 2, 3]], dtype=np.int64) % P
    R24, piv24 = rref_mod7(K24)
    R21, piv21 = rref_mod7(K21)
    RL, pivL = rref_mod7(KA)
    check("input_shape_8x24", K24a.shape == (8, 24), str(K24a.shape))
    check("n24_rank8", len(R24) == 8, f"rank={len(R24)}")
    check("n24_pivots", piv24 == [0, 1, 2, 3, 4, 5, 13, 21], str(piv24))
    check("n24_is_canonical_RREF", R24 == K24, "RREF(K24)==K24")
    check("n21_rank7_pivots", len(R21) == 7 and piv21 == [0, 1, 2, 3, 4, 5, 13],
          f"rank={len(R21)} piv={piv21}")
    check("line_rank1_pivot0", len(RL) == 1 and pivL == [0], f"piv={pivL}")
    check("literal_block_diag_n21_padded_plus_line",
          all(K24[i][:21] == K21[i] and K24[i][21:] == [0, 0, 0] for i in range(7))
          and K24[7] == [0] * 21 + LINE_ROW,
          "7 n21 rows padded [+0,0,0] plus [0^21,1,2,3]")
    print("  hitting brute n24 ...", flush=True)
    t = time.time()
    hit24 = hitting_brute(K24)
    t_hit = time.time() - t
    check("n24_hitting_bad0_of_5764800",
          hit24["bad_nonzero"] == 0 and hit24["nonzero_words"] == 5764800
          and hit24["hit_nonzero"] == 5764800,
          json.dumps(hit24))
    t = time.time()
    hit21 = hitting_brute(K21)
    check("n21_hitting_bad0_of_823542",
          hit21["bad_nonzero"] == 0 and hit21["nonzero_words"] == 823542,
          json.dumps(hit21))
    secA = {
        "n24": {"input": "n21 D7633 oplus line(1,2,3)", "K": K24,
                "RREF": R24, "pivots": piv24, "rank": len(R24),
                "hitting_brute": {**hit24, "elapsed_sec": round(t_hit, 3)},
                "sha256_K_json": hashlib.sha256(json.dumps(K24).encode()).hexdigest()},
        "n21": {"K": K21, "pivots": piv21, "rank": len(R21),
                "hitting_brute": hit21},
        "line": {"K": KA.tolist(), "pivots": pivL, "rank": len(RL)},
    }
    save_json("01_structure_hitting.json", clean(secA))

    # ---------------- B. D exact ----------------
    print("  MITM n24 12+12 ...", flush=True)
    t = time.time()
    D24, info24 = mitm_D(K24a, 12)
    t_mitm24 = time.time() - t
    print("  MITM n21 10+11 ...", flush=True)
    t = time.time()
    D21, info21 = mitm_D(K21a, 10)
    t_mitm21 = time.time() - t
    box3 = box_vectors(3)
    D3 = box3[(box3.astype(np.int64) @ np.array([1, 2, 3])) % P == 0].astype(np.int8)
    D3 = sort_rows(D3)
    check("n24_MITM_D22899", len(D24) == 22899, f"|D|={len(D24)} info={info24}")
    check("n21_MITM_D7633", len(D21) == 7633, f"|D|={len(D21)} info={info21}")
    check("line_D3", len(D3) == 3, f"D3={D3.tolist()}")
    # Cartesian product D21 x D3, factor order columns [n21 coords][line coords]
    prod = np.empty((len(D21), len(D3), 24), dtype=np.int8)
    prod[:, :, :21] = D21[:, None, :]
    prod[:, :, 21:] = D3[None, :, :]
    Dprod = prod.reshape(len(D21) * len(D3), 24)
    s24 = sort_rows(D24)
    sprod = sort_rows(Dprod)
    eq = bool(np.array_equal(s24, sprod))
    check("D24_equals_D21_x_D3_sets", eq,
          f"|D24|={len(D24)} |prod|={len(Dprod)} lexicographic_equal={eq}")
    # containment/integrity
    syn24 = (D24.astype(np.int64) @ K24a.T) % P
    synprod = (Dprod.astype(np.int64) @ K24a.T) % P
    check("D24_all_in_kernel_F7", bool(np.all(syn24 == 0)),
          f"nonzero syndrome rows={int(np.any(syn24!=0,axis=1).sum())}")
    check("Dprod_all_in_kernel_F7", bool(np.all(synprod == 0)))
    check("D24_entries_in_minus1_0_1", bool(np.all((D24 >= -1) & (D24 <= 1))))
    check("D24_rows_unique", len(np.unique(s24.view(np.dtype((np.void, 24))).ravel())) == len(D24))
    wt24 = (D24 != 0).sum(axis=1).astype(np.int64)
    wt21 = (D21 != 0).sum(axis=1).astype(np.int64)
    wt3 = (D3 != 0).sum(axis=1).astype(np.int64)
    hist24 = weight_hist(wt24)
    hist21 = weight_hist(wt21)
    hist3 = weight_hist(wt3)
    # convolution of factor histograms
    hcon = {}
    for w1, c1 in hist21.items():
        for w3_, c3 in hist3.items():
            hcon[w1 + w3_] = hcon.get(w1 + w3_, 0) + c1 * c3
    check("weight_hist_equals_factor_convolution", hist24 == hcon,
          f"sum={sum(hist24.values())} hist={hist24}")
    dp_hist = None
    t_dp = None
    if not args.skip_dp:
        print("  dense DP over F7^8 weight histogram ...", flush=True)
        t = time.time()
        dp_hist = weight_hist_dp_dense(K24, verbose=True)
        t_dp = time.time() - t
        check("DP_weight_hist_matches_MITM", dp_hist == hist24,
              f"DP sum={sum(dp_hist.values())} elapsed={t_dp:.1f}s")
    secB = {
        "D24_mitm_12_12": {**info24, "elapsed_sec": round(t_mitm24, 3)},
        "D21_mitm_10_11": {**info21, "elapsed_sec": round(t_mitm21, 3)},
        "D3_enumeration": D3.tolist(),
        "D24_size": int(len(D24)), "D21_size": int(len(D21)), "D3_size": int(len(D3)),
        "D24_equals_D21_times_D3": eq,
        "D24_lex_digest_sha256": D_digest(D24),
        "Dprod_lex_digest_sha256": D_digest(Dprod),
        "D21_lex_digest_sha256": D_digest(D21),
        "weight_hist_D24": hist24, "weight_hist_D21": hist21,
        "weight_hist_D3": hist3,
        "weight_hist_sum": int(sum(hist24.values())),
        "weight_hist_equals_convolution": hist24 == hcon,
        "DP_weight_hist_D24": dp_hist,
        "DP_elapsed_sec": None if t_dp is None else round(t_dp, 2),
    }
    save_json("02_D_exact.json", clean(secB))

    # ---------------- C. float64 stats ----------------
    print("  float64 trie stats ...", flush=True)
    stats = {}
    for name, D, wt in [("n24", D24, wt24), ("n21", D21, wt21), ("line", D3, wt3)]:
        t = time.time()
        st_np = trie_numpy(D, wt)
        t_np = time.time() - t
        t = time.time()
        st_sc = trie_scalar(D, wt)
        t_sc = time.time() - t
        md = max(abs(st_np[k] - st_sc[k]) for k in
                 ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"])
        md_lvl = max(max(abs(a - b) for a, b in zip(st_np[kk], st_sc[kk]))
                     for kk in ["EC", "EL", "EP"])
        check(f"{name}_trie_numpy_equals_scalar", md < 1e-10 and md_lvl < 1e-10,
              f"metric_maxdiff={md:.3e} level_maxdiff={md_lvl:.3e}")
        stats[name] = {"numpy": st_np, "scalar": st_sc,
                       "maxdiff_numpy_scalar": md,
                       "timings": {"numpy_sec": round(t_np, 3), "scalar_sec": round(t_sc, 3)}}
    st24 = stats["n24"]["numpy"]
    st21 = stats["n21"]["numpy"]
    stL = stats["line"]["numpy"]
    add = {}
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
        add[k] = {"n24_full": st24[k], "n21_plus_line": st21[k] + stL[k],
                  "diff": st24[k] - (st21[k] + stL[k])}
    # additive quantities: logarithms of multiplicative ones
    add["lnZ"] = {"n24_full": math.log(st24["Z"]),
                  "n21_plus_line": math.log(st21["Z"]) + math.log(stL["Z"]),
                  "diff": math.log(st24["Z"]) - (math.log(st21["Z"]) + math.log(stL["Z"]))}
    add["lnCfull"] = {"n24_full": math.log(st24["C_full"]),
                      "n21_plus_line": math.log(st21["C_full"]) + math.log(stL["C_full"]),
                      "diff": math.log(st24["C_full"]) - (math.log(st21["C_full"]) + math.log(stL["C_full"]))}
    add["Z_product"] = {"n24_full": st24["Z"], "Z21_times_Zline": st21["Z"] * stL["Z"],
                        "reldiff": st24["Z"] / (st21["Z"] * stL["Z"]) - 1.0}
    add["Cfull_product"] = {"n24_full": st24["C_full"],
                            "C21_times_Cl": st21["C_full"] * stL["C_full"],
                            "reldiff": st24["C_full"] / (st21["C_full"] * stL["C_full"]) - 1.0}
    max_add = max(abs(add[k]["diff"]) for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "lnZ", "lnCfull"])
    check("float64_additivity", max_add < 1e-10,
          f"max|full-(n21+line)|={max_add:.3e} over additive metrics incl lnZ,lnCfull")
    check("float64_Z_multiplicative", abs(add["Z_product"]["reldiff"]) < 1e-12,
          f"reldiff={add['Z_product']['reldiff']:.3e}")
    check("float64_Cfull_multiplicative", abs(add["Cfull_product"]["reldiff"]) < 1e-12,
          f"reldiff={add['Cfull_product']['reldiff']:.3e}")
    # brief expectations
    exp = BRIEF["n24_expected"]
    dev = {
        "R_phi": st24["R_phi"] - exp["Rphi"],
        "R2": st24["R2"] - exp["R2"],
        "R_J": st24["R_J"] - exp["RJ"],
        "R_full": st24["R_full"] - exp["Rfull"],
        "HminusL": st24["HminusL"] - exp["HminusL"],
        "Ea": st24["Ea"] - exp["Ea"],
        "target": st24["target"] - exp["target"],
        "Z": st24["Z"] - exp["Z"],
        "C_full": st24["C_full"] - exp["Cfull"],
    }
    check("brief_expectation_Rphi_within_1e-9", abs(dev["R_phi"]) < 1e-9, f"diff={dev['R_phi']:.3e}")
    check("brief_expectation_others_within_1e-6",
          all(abs(v) < 1e-6 for k, v in dev.items() if k != "R_phi"),
          json.dumps({k: f"{v:.3e}" for k, v in dev.items()}))
    # n21 / line expectations
    dev21 = {k: st21[k] - BRIEF["n21"][kk] for k, kk in
             [("R_phi", "Rphi"), ("R2", "R2"), ("R_J", "RJ"), ("R_full", "Rfull"),
              ("Ea", "Ea"), ("target", "target"), ("C_full", "Cfull"), ("Z", "Z")]}
    check("n21_matches_brief", all(abs(v) < 1e-9 for v in dev21.values()),
          json.dumps({k: f"{v:.3e}" for k, v in dev21.items()}))
    devL = {k: stL[k] - BRIEF["line"][kk] for k, kk in
            [("R_phi", "Rphi"), ("R2", "R2"), ("R_J", "RJ"), ("R_full", "Rfull"),
             ("HminusL", "HminusL"), ("Z", "Z")]}
    check("line_matches_brief", all(abs(v) < 1e-12 for v in devL.values()),
          json.dumps({k: f"{v:.3e}" for k, v in devL.items()}))
    secC = {
        "stats": {name: {"numpy": {k: v for k, v in stats[name]["numpy"].items()},
                         "scalar": {k: v for k, v in stats[name]["scalar"].items()},
                         "maxdiff_numpy_scalar": stats[name]["maxdiff_numpy_scalar"],
                         "timings": stats[name]["timings"]}
                  for name in stats},
        "additivity": add, "max_additive_abs_diff": max_add,
        "brief_expected": exp, "brief_deviation_float64": dev,
        "brief_deviation_n21": dev21, "brief_deviation_line": devL,
    }
    save_json("03_stats_float_additivity.json", clean(secC))

    # ---------------- D. Decimal ----------------
    secD = {"prec": args.prec}
    if not args.skip_decimal:
        print(f"  Decimal{args.prec} trie stats ...", flush=True)
        dec = {}
        for name, D, wt in [("n24", D24, wt24), ("n21", D21, wt21), ("line", D3, wt3)]:
            t = time.time()
            dd = trie_decimal(D, wt, prec=args.prec)
            dt = time.time() - t
            print(f"    {name}: total_nodes={dd['total_nodes']} ({dt:.1f}s)", flush=True)
            dec[name] = {"stats": dd, "elapsed_sec": round(dt, 2)}
        keysD = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
        dec_summary = {}
        for name in ["n24", "n21", "line"]:
            dd = dec[name]["stats"]
            dec_summary[name] = {
                "total_nodes": dd["total_nodes"],
                "elapsed_sec": dec[name]["elapsed_sec"],
                "values": {k: format(dd[k], "f") for k in keysD + ["H", "lnZ"]},
                "float_values": {k: float(dd[k]) for k in keysD + ["H", "lnZ"]},
                "pi": format(dd["pi"], "f"), "cos_pi_over_7": format(dd["cos_pi_over_7"], "f"),
                "u": format(dd["u"], "f"), "ln1u": format(dd["ln1u"], "f"),
            }
        d24 = dec["n24"]["stats"]
        d21 = dec["n21"]["stats"]
        dL = dec["line"]["stats"]
        dec_add = {}
        max_da = Decimal(0)
        # All arithmetic below must run at the target precision (the default
        # Decimal context is 28 digits).
        with localcontext() as ctx:
            ctx.prec = args.prec + 8
            for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
                diff = d24[k] - (d21[k] + dL[k])
                dec_add[k] = {"n24_full": format(d24[k], "f"),
                              "n21_plus_line": format(d21[k] + dL[k], "f"),
                              "diff": format(diff, "f"),
                              "abs_diff_float": float(abs(diff))}
                max_da = max(max_da, abs(diff))
            for k, fk in [("lnZ", "Z"), ("lnCfull", "C_full")]:
                lhs = d24[fk].ln()
                rhs = d21[fk].ln() + dL[fk].ln()
                diff = lhs - rhs
                dec_add[k] = {"n24_full": format(lhs, "f"), "n21_plus_line": format(rhs, "f"),
                              "diff": format(diff, "f"), "abs_diff_float": float(abs(diff))}
                max_da = max(max_da, abs(diff))
            zprod = d21["Z"] * dL["Z"]
            cprod = d21["C_full"] * dL["C_full"]
            dec_add["Z_product"] = {"n24_full": format(d24["Z"], "f"),
                                    "Z21_times_Zline": format(zprod, "f"),
                                    "diff": format(d24["Z"] - zprod, "f"),
                                    "abs_diff_float": float(abs(d24["Z"] - zprod))}
            dec_add["Cfull_product"] = {"n24_full": format(d24["C_full"], "f"),
                                        "C21_times_Cl": format(cprod, "f"),
                                        "diff": format(d24["C_full"] - cprod, "f"),
                                        "abs_diff_float": float(abs(d24["C_full"] - cprod))}
            check("decimal80_additivity", max_da < Decimal(10) ** (-(args.prec - 10)),
                  f"max|full-(n21+line)|={format(max_da, '.3e')}")
            check("decimal80_Z_multiplicative",
                  abs(d24["Z"] - zprod) < Decimal(10) ** (-(args.prec - 10)),
                  f"diff={format(d24['Z'] - zprod, '.3e')}")
            check("decimal80_Cfull_multiplicative",
                  abs(d24["C_full"] - cprod) < Decimal(10) ** (-(args.prec - 10)),
                  f"diff={format(d24['C_full'] - cprod, '.3e')}")
            b21 = Decimal(BRIEF["n21"]["Rphi_dec80"])
            dif_b21 = abs(d21["R_phi"] - b21)
            check("decimal80_n21_Rphi_matches_brief_Decimal80",
                  dif_b21 < Decimal(10) ** (-(args.prec - 12)),
                  f"diff={format(dif_b21, '.3e')}")
        # Decimal vs float64
        max_dec_fl = 0.0
        for k in keysD:
            max_dec_fl = max(max_dec_fl, abs(float(d24[k]) - st24[k]))
        check("decimal80_matches_float64_n24", max_dec_fl < 1e-12,
              f"max|Decimal80 - float64|={max_dec_fl:.3e}")
        # Decimal vs brief pinned n21 Decimal80 string and line/n24 ranges
        secD.update({
            "summary": dec_summary,
            "additivity": dec_add,
            "max_additive_abs_diff": format(max_da, "f"),
            "float_vs_decimal_max_abs_diff": max_dec_fl,
            "brief_n21_Decimal80_abs_diff": format(dif_b21, "f"),
        })
    save_json("04_stats_decimal.json", clean(secD))

    # ---------------- E. old n24 comparison ----------------
    old = BRIEF["n24_old"]
    newc = {
        "R_phi": st24["R_phi"], "R2": st24["R2"], "R_J": st24["R_J"],
        "R_full": st24["R_full"], "HminusL": st24["HminusL"], "Ea": st24["Ea"],
        "target": st24["target"], "C_full": st24["C_full"], "Z": st24["Z"],
    }
    comp = {}
    old_map = {"R_phi": "Rphi", "R2": "R2", "R_J": "RJ", "R_full": "Rfull",
               "HminusL": "HminusL", "Ea": "Ea", "target": "target",
               "C_full": "Cfull", "Z": "Z"}
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]:
        ok = old[old_map[k]]
        comp[k] = {"new": newc[k], "old": ok, "new_minus_old": newc[k] - ok,
                   "rel": (newc[k] - ok) / abs(ok) if ok != 0 else None}
    oldr = old["Rphi"]
    oldR2 = old["R2"]
    oldRJ = old["RJ"]
    oldRfull = old["Rfull"]
    oldHL = old["HminusL"]
    oldZ = old["Z"]
    check("new_Rphi_beats_old_n24", newc["R_phi"] < oldr,
          f"new={newc['R_phi']!r} old={oldr!r} delta={newc['R_phi']-oldr:.12e}")
    impr = oldr - newc["R_phi"]
    check("Rphi_improvement_matches_brief_003825713306",
          abs(impr - 0.003825713306) < 1e-9, f"improvement={impr!r}")
    check("new_R2_worse_than_old", newc["R2"] > oldR2,
          f"new-old={newc['R2']-oldR2:.12e}")
    check("new_RJ_worse_than_old", newc["R_J"] > oldRJ,
          f"new-old={newc['R_J']-oldRJ:.12e}")
    check("new_Rfull_more_negative_than_old", newc["R_full"] < oldRfull,
          f"new-old={newc['R_full']-oldRfull:.12e}")
    check("new_D_larger_than_old_D", 22899 > old["D"], f"new_D=22899 old_D={old['D']}")
    check("HminusL_Z_unchanged_from_old", abs(newc["HminusL"] - oldHL) < 1e-12
          and abs(newc["Z"] - oldZ) < 1e-10,
          f"dHminusL={newc['HminusL']-oldHL:.3e} dZ={newc['Z']-oldZ:.3e}")
    secE = {
        "new_n24": {**newc, "D": 22899, "rank": 8, "pivots": piv24,
                    "bad": 0, "nonzero": 5764800},
        "old_n24_brief": old,
        "comparison": comp,
        "Rphi_improvement_old_minus_new": impr,
        "pareto_note": ("Rphi (and Rfull) improve; R2 worsens by "
                        f"{newc['R2']-oldR2:.12e} and R_J worsens by "
                        f"{newc['R_J']-oldRJ:.12e}; so the new n24 record is "
                        "not a simultaneous improvement in all metrics."),
        "D_change": {"new": 22899, "old": old["D"], "delta": 22899 - old["D"]},
    }
    save_json("05_old_n24_comparison.json", clean(secE))

    all_pass = all(c["pass"] for c in checks)
    summary = {
        "member": "c7-e-w2", "phase": 75, "role": "independent validation",
        "construction": "n24 = n21 D7633 (rank7) oplus line(1,2,3) (rank1), block_diag",
        "n24": {**newc, "D": 22899, "rank": 8, "pivots": piv24,
                "bad": 0, "nonzero_words": 5764800},
        "n24_hex": {k: float(newc[k]).hex() for k in newc},
        "n21": {k: st21[k] for k in STAT_KEYS + ["D"]},
        "line": {k: stL[k] for k in STAT_KEYS + ["D"]},
        "all_pass": all_pass,
        "n_checks": len(checks), "n_pass": sum(1 for c in checks if c["pass"]),
        "checks": checks,
        "decimal_summary": secD.get("summary", {}).get("n24", {}),
        "decimal_additivity": secD.get("additivity", {}),
        "old_n24": old,
        "Rphi_improvement_old_minus_new": impr,
        "elapsed_sec": round(time.time() - t_all, 2),
    }
    save_json("final_summary.json", clean(summary))
    save_json("06_checks.json", clean({"checks": checks, "all_pass": all_pass,
                                      "n_checks": len(checks),
                                      "n_pass": sum(1 for c in checks if c["pass"])}))
    print(f"DONE all_pass={all_pass} pass={sum(1 for c in checks if c['pass'])}/{len(checks)} "
          f"Rphi={newc['R_phi']!r} R2={newc['R2']!r} RJ={newc['R_J']!r} "
          f"Rfull={newc['R_full']!r} D={len(D24)} elapsed={time.time()-t_all:.1f}s")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
