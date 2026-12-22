#!/usr/bin/env python3
"""Shared exact n9 rank-3 utilities for Phase 87 w1 (p87-w1).

Adapted from the verified Phase-86 n12_lib86.py.  Adds canonical RREF,
cached exact evaluation, high-precision Decimal statistics, transposed hit
masks, and a direct 3^9 signed-kernel scan.
"""
from __future__ import annotations
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import fast9 as F

K9 = [
    [1, 0, 4, 3, 5, 1, 0, 6, 0],
    [0, 1, 2, 0, 0, 4, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
]
INV7 = [0, 1, 4, 5, 2, 3, 6]
N = 9
R = 3
P = 7

# Converged Decimal200 baseline R_phi (prec 80/120/160/200 agree on all shown
# digits; see outputs/01_baseline.json).
BASELINE_RPHI_DECIMAL_STR = (
    "0.429682791149130039462831578363108253811694013088059108811935619521"
    "964501169219093112049073147566708084059751129642507280438237699844"
    "109111031982514198653843197042021855225223152765278087349579883904"
    "63127550643"
)
BASELINE_R2_DECIMAL_STR = (
    "0.261451487651481126671171644344234342559060024804810365721678407421"
    "669228592897570283530724529072233680442012158283688037925247335321"
    "195382556608793589103106424534864456929238087394508303124961631702"
    "33787196433"
)
BASELINE_RJ_DECIMAL_STR = (
    "0.202629573137668253262914144376376527412717732164944777476417079139"
    "748557751560595554773371659553747848294029269786771604105291913908"
    "027386606346239506351004291645457229029097686556240724681566744175"
    "42724604350"
)
BASELINE_RFULL_DECIMAL_STR = (
    "-0.047144442520558181734816903589146928545150395619442959578264598314"
    "573203227528391308114557881279773855872176478595170799030542516795"
    "615366466408293131821071681077489372791241972943332012451504314164"
    "30926368075"
)


def rref_key(K, n=9, r=3):
    """Canonical RREF rows as tuples, or (None, None) if rank < r."""
    A = [[int(x) % 7 for x in row] for row in K]
    if len(A) != r:
        raise ValueError("expected exactly r rows")
    rank = 0
    piv = []
    for c in range(n):
        pr = -1
        for i in range(rank, r):
            if A[i][c]:
                pr = i
                break
        if pr < 0:
            continue
        if pr != rank:
            A[rank], A[pr] = A[pr], A[rank]
        row = A[rank]
        inv = INV7[row[c]]
        if inv != 1:
            row = [(x * inv) % 7 for x in row]
            A[rank] = row
        for i in range(r):
            if i == rank:
                continue
            f = A[i][c]
            if f:
                ai = A[i]
                A[i] = [(ai[j] - f * row[j]) % 7 for j in range(n)]
        piv.append(c)
        rank += 1
        if rank == r:
            break
    if rank < r:
        return None, None
    return tuple(tuple(x) for x in A), tuple(piv)


def key_to_list(key):
    return [[int(x) for x in row] for row in key]


def col_masks(hm, K, n=9, r=3):
    out = []
    for j in range(n):
        v = 0
        p = 1
        for i in range(r):
            v += int(K[i][j]) * p
            p *= 7
        out.append(hm.masks[v])
    return out


class Eval87:
    """Cached exact evaluator: RREF -> hitting masks -> signed kernel -> trie stats."""

    def __init__(self, build_hm=True):
        self.fe = F.FastEval()
        self.hm = F.HittingMasks() if build_hm else None
        self.cache = {}
        self.counts = {"proposals": 0, "rank_fail": 0, "hit_fail": 0,
                       "hit_pass": 0, "cache_hit": 0, "evals": 0}
        self.eval_seconds = 0.0

    def eval_K(self, K, check_hit=True):
        self.counts["proposals"] += 1
        if check_hit:
            if self.hm is not None:
                A = [[int(x) % 7 for x in row] for row in K]
                union = 0
                for j in range(len(A[0])):
                    v = 0
                    p = 1
                    for i in range(len(A)):
                        v += A[i][j] * p
                        p *= 7
                    union |= self.hm.masks[v]
                bad = self.hm.nbits - union.bit_count()
            else:
                bad = 1
            if bad:
                self.counts["hit_fail"] += 1
                return None, {"ok": False, "reason": "hitting", "bad": bad}
        key, piv = rref_key(K)
        if key is None:
            self.counts["rank_fail"] += 1
            return None, {"ok": False, "reason": "rank"}
        if key in self.cache:
            rec = self.cache[key]
            if rec is None:
                self.counts["hit_fail"] += 1
                return None, {"ok": False, "reason": "hitting", "key": key}
            self.counts["cache_hit"] += 1
            return rec, {"ok": True, "key": key, "cached": True}
        t = time.time()
        r = self.fe.eval_key(key)
        self.eval_seconds += time.time() - t
        self.counts["evals"] += 1
        self.counts["hit_pass"] += 1
        rec = {"K": key, "pivots": piv, "bad": 0,
               "D": int(r["D_size"]), "R_phi": float(r["R_phi"]),
               "R2": float(r["R2"]), "R_J": float(r["R_J"]),
               "R_full": float(r["R_full"]), "HminusL": float(r["HminusL"]),
               "Ea": float(r["Ea"]), "target": float(r["target"]),
               "C_full": float(r["C_full"]), "Z": float(r["Z"])}
        self.cache[key] = rec
        return rec, {"ok": True, "key": key, "cached": False}

    def eval_order(self, key, order):
        r = self.fe.eval_key(key, order=order)
        return r


def sanitize(rec):
    if rec is None:
        return None
    out = {}
    for k, v in rec.items():
        if isinstance(v, tuple):
            out[k] = [list(x) if isinstance(x, (tuple, list)) else int(x) for x in v]
        elif isinstance(v, (np.floating, np.integer)):
            out[k] = v.item()
        else:
            out[k] = v
    out["pivots"] = [int(x) for x in rec.get("pivots", [])]
    out["K"] = [[int(x) for x in row] for row in rec["K"]]
    for k in ("D",):
        if k in out:
            out[k] = int(out[k])
    return out


# ---------------------------------------------------------------------------
# High-precision Decimal evaluator (same definitions as Phase-86 validator)
# ---------------------------------------------------------------------------
def dec_pi(prec=90):
    getcontext().prec = prec + 10

    def atan_inv(n):
        x = Decimal(1) / Decimal(n)
        x2 = x * x
        term = x
        s = x
        k = 1
        eps = Decimal(10) ** (-(prec + 8))
        while True:
            term = -term * x2
            add = term / Decimal(2 * k + 1)
            if abs(add) < eps:
                break
            s += add
            k += 1
        return s

    return Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)


def dec_cos(x, prec=90):
    term = Decimal(1)
    s = term
    k = 1
    eps = Decimal(10) ** (-(prec + 8))
    while True:
        term = -term * x * x / Decimal((2 * k - 1) * (2 * k))
        if abs(term) < eps:
            break
        s += term
        k += 1
    return s


def dec_consts(prec=90):
    getcontext().prec = prec + 10
    pi = dec_pi(prec)
    cos7 = dec_cos(pi / Decimal(7), prec)
    u1 = Decimal(1) / (Decimal(2) * cos7)
    ln1u = (Decimal(1) / u1).ln()
    return u1, ln1u, pi


def phi_dec(C):
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / Decimal(7):
        return ln7
    if C >= Decimal(1):
        return Decimal(0)
    m = 7
    for mm in range(2, 8):
        if C >= Decimal(1) / Decimal(mm):
            m = mm
            break
    V = Decimal(m) * C - Decimal(1)
    if V < 0:
        V = Decimal(0)
    d = (V / Decimal(m - 1)).sqrt()
    a = (Decimal(1) - Decimal(m - 1) * d) / Decimal(m)
    if a < 0:
        a = Decimal(0)
    b = a + d
    if b > 1:
        b = Decimal(1)
    ent = Decimal(0)
    if b > 0:
        ent -= Decimal(m - 1) * b * b.ln()
    if a > 0:
        ent -= a * a.ln()
    return ent


def decimal_stats(K, order=None, prec=80, D_override=None, wt_override=None):
    """High-precision R_phi/R2/R_J/R_full and constants from the D multiset."""
    if order is None:
        order = list(range(9))
    u1, ln1u, pi = dec_consts(prec)
    key, piv = rref_key(K)
    if D_override is not None:
        D = D_override
        wt = wt_override
    else:
        D, wt = F.build_D_rref(key, 9)
    Da = D[:, order]
    n = 9
    m = len(D)
    W = [u1 ** int(w) for w in wt]
    Z = sum(W, Decimal(0))
    pr = [w / Z for w in W]
    Ea = sum((p * Decimal(int(w)) for p, w in zip(pr, wt)), Decimal(0))
    target = Ea * ln1u
    Cfull = sum((p * p for p in pr), Decimal(0))
    lev = [dict() for _ in range(n + 1)]
    lev[0][()] = Decimal(1)
    for d, p in zip(Da, pr):
        for L in range(1, n + 1):
            keyL = tuple(int(x) for x in d[:L])
            lev[L][keyL] = lev[L].get(keyL, Decimal(0)) + p
    EP = [Decimal(0)] * n
    EL = [Decimal(0)] * n
    EC = [Decimal(0)] * n
    for i in range(n):
        child = {}
        for ch, cm in lev[i + 1].items():
            child.setdefault(ch[:i], []).append(cm)
        for par, mp in lev[i].items():
            C = sum(((cm / mp) ** 2 for cm in child.get(par, [])), Decimal(0))
            if C < Decimal(1) / Decimal(7):
                C = Decimal(1) / Decimal(7)
            if C > 1:
                C = Decimal(1)
            EC[i] += mp * C
            EL[i] += mp * (-C.ln())
            EP[i] += mp * phi_dec(C)
    R2 = sum(EL, Decimal(0)) - target
    Rphi = sum(EP, Decimal(0)) - target
    RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
    Rfull = -Cfull.ln() - target
    return {"R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "Ea": Ea, "target": target, "Z": Z, "C_full": Cfull,
            "D_size": m, "pivots": list(piv), "prec": prec}


def dec_to_str(d, digits=130):
    return format(d, "f")


def direct_signed_kernel(K, chunk=2 ** 16):
    """Independent direct scan of all 3^9 signed vectors against K d^T = 0."""
    A = np.asarray(K, dtype=np.int16) % 7
    n = A.shape[1]
    total = 3 ** n
    out = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        raw = np.empty((en - st, n), dtype=np.int8)
        t = idx.copy()
        for j in range(n):
            raw[:, j] = (t % 3 - 1).astype(np.int8)
            t //= 3
        prod = (raw.astype(np.int16) @ A.T) % 7
        mask = np.all(prod == 0, axis=1)
        out.append(raw[mask])
    D = np.vstack(out)
    wt = (D != 0).sum(axis=1).astype(np.int16)
    return D, wt


def transpose_masks(hm):
    """trans[word] is a 343-bit int: bit v set iff hm.masks[v] hits word."""
    nv = 7 ** 3
    nw = hm.nbits
    out = [0] * nw
    for w in range(nw):
        bits = 0
        for v in range(nv):
            if (hm.masks[v] >> w) & 1:
                bits |= (1 << v)
        out[w] = bits
    return out


def allowed_bits(trans, badmask):
    """Intersection of trans[word] over set bits of badmask (allowed column v)."""
    x = badmask
    acc = None
    while x:
        lsb = x & -x
        idx = lsb.bit_length() - 1
        x ^= lsb
        ai = trans[idx]
        acc = ai if acc is None else (acc & ai)
        if acc == 0:
            return 0
    return 0 if acc is None else acc


def pick_set_bit(bits, rng):
    """Uniform random set-bit index of a nonnegative int, or None."""
    cnt = bits.bit_count()
    if cnt == 0:
        return None
    k = rng.randrange(cnt)
    pos = 0
    x = bits
    mask = (1 << 64) - 1
    while x:
        chunk = x & mask
        c = chunk.bit_count()
        if k < c:
            y = chunk
            while True:
                lsb = y & -y
                if k == 0:
                    return pos + lsb.bit_length() - 1
                k -= 1
                y ^= lsb
        k -= c
        x >>= 64
        pos += 64
    return None


def bits_to_list(bits):
    out = []
    x = bits
    while x:
        lsb = x & -x
        out.append(lsb.bit_length() - 1)
        x ^= lsb
    return out
