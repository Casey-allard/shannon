#!/usr/bin/env python3
"""Phase 96 c7-e-w5 independent PTC audit library (multi-column U).

Own implementation built on the Phase-95 w5 audit libraries copied into
this directory (audit_lib.py / dec_fast.py / p95_lib.py), extended with:

  * exact Z(s) constancy proof for hitting factors via the algebraic
    integer relation u^3 = 2u^2 + u - 1 (u = 1/(2 cos(pi/7)));
  * full-syndrome count DP and the exact N12/N21 MITM coset engines;
  * general F2 mixing K_new = [[U, K_A], [K_B, 0]] (y = B block first,
    x = A block last), D_new = {(y,x): y in D_B, K_A x = -U y};
  * exact Decimal prefix-trie mixture metrics for arbitrary U using the
    independently audited hitting-coset metrics of K_A:
        p_B(y) = u^{wt(y)} / Z_B,   s(y) = -U y mod 7
        R_phi(new) = R_phi_B + sum_y p_B(y) R_phi_A(s(y))
        R2(new)    = R2_B    + sum_y p_B(y) R2_A(s(y))
        RJ(new)    = RJ_B    + sum_y p_B(y) RJ_A(s(y))
        Ea(new)    = Ea_B    + sum_y p_B(y) Ea_A(s(y))
        C_full(new) = sum_y p_B(y)^2 C_full_A(s(y))
        target = Ea(new) ln(1/u); R_full = -ln C_full(new) - target.
  * exact additive min-plus DP propagation.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

import audit_lib as L
import dec_fast as F
import p95_lib as P95

P = 7
PREC = 230
PREC_HI = 300

# ---------------------------------------------------------------------------
# pinned factor matrices (all from Phase 94/95 briefs; read-only references)
# ---------------------------------------------------------------------------
K3 = [[1, 2, 3]]
K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]


def _mod7(K):
    return [[int(v) % P for v in r] for r in K]


def encode7(S):
    """Little-endian base-7 syndrome code (row 0 least significant)."""
    S = np.asarray(S, dtype=np.int64) % P
    out = np.zeros(S.shape[0], dtype=np.int64)
    mul = 1
    for j in range(S.shape[1]):
        out += S[:, j] * mul
        mul *= P
    return out


def decode7(code, r):
    code = int(code)
    return [((code // (P ** j)) % P) for j in range(r)]


def rref_key(R):
    return hashlib.sha256(json.dumps([[int(v) for v in r] for r in R]).encode()).hexdigest()[:16]


def fmt(d):
    return format(d, "f")


# ---------------------------------------------------------------------------
# factor matrices / D sets
# ---------------------------------------------------------------------------
def get_factors():
    """Return dict of pinned factor kernels and RREF/rank/pivots."""
    raw = {
        "n3": K3, "n6": K6,
        "n9": P95.K9_KORDER_ROWS,
        "n12": L.K12_D153,
        "n15": L.K15_D563,
        "n18": P95.K18_D2069_ROWS,
        "n21": P95.K21_ROWS,
    }
    raw["n24"] = P95.blockdiag([raw["n21"], raw["n3"]])
    raw["n27"] = P95.blockdiag([raw["n18"], raw["n9"]])
    raw["n30"] = _mod7(P95.K30_NEW_ROWS)  # Phase94 coset-mixing baseline
    fac = {}
    for name, K in raw.items():
        K = _mod7(K)
        R, piv = L.rref_mod7(K)
        fac[name] = {
            "name": name, "K": K, "K_rref": R, "rank": len(R),
            "pivots": piv, "n": len(K[0]),
            "is_rref": R == K, "key16": rref_key(R),
            "nrows_raw": len(K),
        }
    return fac


def build_D_sets(fac, verbose=True):
    """Independently rebuild D for every pinned factor."""
    t0 = time.time()
    D = {}
    # small factors via MITM
    for name in ("n3", "n6", "n9", "n12", "n15", "n18", "n21"):
        R = fac[name]["K_rref"]
        D[name] = L.build_D_mitm(R)
        if verbose:
            print(f"[D] {name}: {len(D[name])} ({time.time()-t0:.1f}s)", flush=True)
    # n24 = blockdiag(n21, n3)
    D24 = product_D(D["n21"], D["n3"])
    D["n24"] = D24
    # n27 = blockdiag(n18, n9)
    D27 = product_D(D["n18"], D["n9"])
    D["n27"] = D27
    if verbose:
        print(f"[D] n24: {len(D24)}  n27: {len(D27)} ({time.time()-t0:.1f}s)", flush=True)
    # n30 = [[U0, K21],[K9,0]] y-first; cosets of K21 at 0, +/- t*
    eng = N21CosetEngine(fac["n21"]["K_rref"])
    tstar = np.array(P95.TSTAR, dtype=np.int64) % P
    codes = {"zero": 0, "plus": int(encode7(tstar[None, :])[0]),
             "minus": int(encode7(((-tstar) % P)[None, :])[0])}
    cos = {c: eng.coset_from_code(codes[c])[0] for c in codes}
    y5 = D["n9"][:, 5].astype(np.int64)
    blocks = []
    for i in range(len(D["n9"])):
        cls = "zero" if y5[i] == 0 else ("plus" if y5[i] == 1 else "minus")
        Cc = cos[cls]
        blk = np.empty((len(Cc), 30), dtype=np.int8)
        blk[:, :9] = D["n9"][i][None, :]
        blk[:, 9:] = Cc
        blocks.append(blk)
    D30 = np.vstack(blocks)
    D["n30"] = D30
    if verbose:
        print(f"[D] n30: {len(D30)} ({time.time()-t0:.1f}s)", flush=True)
    return D, cos, codes


def product_D(DA, DB):
    """Rows concatenated: DA block first, DB block second."""
    DA = np.asarray(DA, dtype=np.int8)
    DB = np.asarray(DB, dtype=np.int8)
    m, na = DA.shape
    k, nb = DB.shape
    out = np.empty((m * k, na + nb), dtype=np.int8)
    out[:, :na] = np.repeat(DA, k, axis=0)
    out[:, na:] = np.tile(DB, (m, 1))
    return out


# ---------------------------------------------------------------------------
# coset engines
# ---------------------------------------------------------------------------
class N12CosetEngine:
    """Full box grouping by K12 syndrome (3^12 = 531441 rows)."""

    def __init__(self, K):
        self.K = np.asarray(K, dtype=np.int64) % P
        self.r = self.K.shape[0]
        self.n = self.K.shape[1]
        T = L.box_vectors(self.n, dtype=np.int8)
        self.T = T
        self.wt = (T != 0).sum(axis=1).astype(np.int16)
        S = (T.astype(np.int64) @ self.K.T) % P
        self.code = encode7(S).astype(np.int64)
        order = np.argsort(self.code, kind="stable")
        self.order = order
        uq, starts, cnts = np.unique(self.code[order], return_index=True,
                                     return_counts=True)
        self.UQ = uq
        self.starts = starts
        self.cnts = cnts
        self.size = P ** self.r

    def coset_from_code(self, code):
        code = int(code)
        i = int(np.searchsorted(self.UQ, code))
        if i >= len(self.UQ) or self.UQ[i] != code:
            return np.zeros((0, self.n), dtype=np.int8), np.zeros(0, dtype=np.int16)
        st, c = int(self.starts[i]), int(self.cnts[i])
        idx = self.order[st:st + c]
        return self.T[idx].copy(), self.wt[idx].astype(np.int16).copy()


class N21CosetEngine:
    """MITM coset builder for K21 (split coords 10 + 11)."""

    def __init__(self, K, nL=10):
        self.K = np.asarray(K, dtype=np.int64) % P
        self.r = self.K.shape[0]
        self.n = self.K.shape[1]
        self.nL = int(nL)
        self.nR = self.n - self.nL
        self.TL = L.box_vectors(self.nL, dtype=np.int8)
        self.TR = L.box_vectors(self.nR, dtype=np.int8)
        self.WL = (self.TL != 0).sum(axis=1).astype(np.int16)
        self.WR = (self.TR != 0).sum(axis=1).astype(np.int16)
        SL = (self.TL.astype(np.int64) @ self.K[:, :self.nL].T) % P
        SR = (self.TR.astype(np.int64) @ self.K[:, self.nL:].T) % P
        self.SL = SL
        self.kL = encode7(SL).astype(np.int64)
        self.kR = encode7(SR).astype(np.int64)
        self.orderR = np.argsort(self.kR, kind="stable")
        self.skR = self.kR[self.orderR]
        # digits of kL (row0 least significant)
        sh = 7 ** np.arange(self.r, dtype=np.int64)
        self.kL_digits = (self.kL[:, None] // sh[None, :]) % 7
        self.sh = sh
        self.nLrows = len(self.TL)

    def code_to_digits(self, code):
        return (int(code) // self.sh) % 7

    def coset_from_code(self, code):
        td = self.code_to_digits(code)
        need = ((td[None, :] - self.kL_digits) % 7)
        nk = (need * self.sh[None, :]).sum(axis=1)
        lo = np.searchsorted(self.skR, nk, "left")
        hi = np.searchsorted(self.skR, nk, "right")
        cnt = (hi - lo).astype(np.int64)
        total = int(cnt.sum())
        if total == 0:
            return np.zeros((0, self.n), dtype=np.int8), np.zeros(0, dtype=np.int16)
        repL = np.repeat(np.arange(self.nLrows, dtype=np.int64), cnt)
        cum = np.cumsum(cnt) - cnt
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
        idxR = np.repeat(lo, cnt) + within
        rowsR = self.orderR[idxR]
        out = np.empty((total, self.n), dtype=np.int8)
        out[:, :self.nL] = self.TL[repL]
        out[:, self.nL:] = self.TR[rowsR]
        wt = (self.WL[repL].astype(np.int32) + self.WR[rowsR].astype(np.int32)).astype(np.int16)
        return out, wt

    def coset_from_vec(self, tvec):
        tvec = (np.asarray(tvec, dtype=np.int64) % P).reshape(1, -1)
        return self.coset_from_code(int(encode7(tvec)[0]))


def make_engine(fac, name):
    if name == "n12":
        return N12CosetEngine(fac["n12"]["K_rref"])
    if name == "n21":
        return N21CosetEngine(fac["n21"]["K_rref"])
    raise ValueError(f"no fast coset engine for {name}")


# ---------------------------------------------------------------------------
# exact Z(s) constancy proof by algebraic integer DP
# ---------------------------------------------------------------------------
def _roll_syndrome(arr, v, r):
    """out[s] = arr[s - v] componentwise, little-endian syndrome code."""
    out = arr
    for j in range(r):
        shift = int(v[j]) % P
        if shift:
            out = np.roll(out, shift, axis=r - 1 - j)
    return out


def z_triple_dp(K, check_const=True):
    """Exact Z(s) = sum_{x in box, Kx=s} u^{wt(x)} as triple (a,b,c) with
    u^3 = 2u^2 + u - 1, i.e. Z = a + b u + c u^2. int64 arithmetic.

    Returns (constant_triple_or_None, max_abs_coeff, all_equal, entries).
    """
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    shape = (P,) * r
    a = np.zeros(shape, dtype=np.int64)
    b = np.zeros(shape, dtype=np.int64)
    c = np.zeros(shape, dtype=np.int64)
    a[tuple([0] * r)] = 1
    for j in range(n):
        v = K[:, j]
        pa = _roll_syndrome(a, v, r)
        pb = _roll_syndrome(b, v, r)
        pc = _roll_syndrome(c, v, r)
        ma = _roll_syndrome(a, -v, r)
        mb = _roll_syndrome(b, -v, r)
        mc = _roll_syndrome(c, -v, r)
        # T(a,b,c) = (-c, a+c, b+2c) for multiplication by u
        na = a - pc - mc
        nb = b + pa + pc + ma + mc
        nc = c + pb + 2 * pc + mb + 2 * mc
        a, b, c = na.astype(np.int64), nb.astype(np.int64), nc.astype(np.int64)
    mx = max(int(np.max(np.abs(a))), int(np.max(np.abs(b))), int(np.max(np.abs(c))))
    af, bf, cf = a.ravel(), b.ravel(), c.ravel()
    all_eq = bool(np.all(af == af[0]) and np.all(bf == bf[0]) and np.all(cf == cf[0]))
    triple = (int(af[0]), int(bf[0]), int(cf[0])) if all_eq else None
    return triple, mx, all_eq


def counts_dp(K):
    """Exact coset sizes # {x in box: Kx=s} for all syndromes via DP."""
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    shape = (P,) * r
    a = np.zeros(shape, dtype=np.int64)
    a[tuple([0] * r)] = 1
    for j in range(n):
        v = K[:, j]
        a = (a + _roll_syndrome(a, v, r) + _roll_syndrome(a, -v, r)).astype(np.int64)
    return a.reshape(-1)


def z_decimal(triple, u, prec=230):
    old = getcontext().prec
    getcontext().prec = prec + 15
    try:
        a, b, c = triple
        z = Decimal(int(a)) + Decimal(int(b)) * u + Decimal(int(c)) * u * u
        return +z
    finally:
        getcontext().prec = old


# ---------------------------------------------------------------------------
# coset metrics
# ---------------------------------------------------------------------------
def coset_metrics(engine, code, prec=PREC, want_float=True):
    """Exact Decimal230/300 metrics of one coset C(s)."""
    rows, wt = engine.coset_from_code(int(code))
    target = np.array(decode7(int(code), engine.r), dtype=np.int64)
    syn_ok = bool(np.all((rows.astype(np.int64) @ engine.K.T) % P == target[None, :])) if len(rows) else True
    in_box = bool(np.all((rows >= -1) & (rows <= 1)))
    old = getcontext().prec
    getcontext().prec = prec + 20
    try:
        td = F.trie_decimal_fast(rows, prec=prec, want_levels=False)
    finally:
        getcontext().prec = old
    out = {
        "code": int(code), "target": [int(v) for v in target],
        "size": int(len(rows)), "syndrome_exact": syn_ok, "in_box": in_box,
        "weight_hist": L.weight_hist(rows),
        "R_phi": td["R_phi"], "R2": td["R2"], "R_J": td["R_J"],
        "R_full": td["R_full"], "HminusL": td["HminusL"], "Ea": td["Ea"],
        "target_ln": td["target"], "Z": td["Z"], "C_full": td["C_full"],
        "H": td["H"],
    }
    if want_float:
        tf = L.trie_float(rows)
        out["float"] = {k: float(v) for k, v in tf.items() if not isinstance(v, dict)}
    return out


_DEC_METRIC_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                    "target_ln", "Z", "C_full", "H")


def metrics_to_jsonable(m):
    out = {}
    for k, v in m.items():
        if isinstance(v, Decimal):
            out[k] = fmt(v)
        elif k == "float":
            out[k] = {kk: float(vv) for kk, vv in v.items()
                      if isinstance(vv, (int, float))}
        elif isinstance(v, (np.integer,)):
            out[k] = int(v)
        else:
            out[k] = v
    return out


def metrics_from_jsonable(m):
    out = dict(m)
    for k in _DEC_METRIC_KEYS:
        if k in out and isinstance(out[k], str):
            out[k] = Decimal(out[k])
    return out


class CosetCache:
    """JSON-backed Decimal coset-metric cache keyed by A-name:code:prec."""

    def __init__(self, path):
        self.path = Path(path)
        if self.path.exists():
            self.data = json.loads(self.path.read_text())
        else:
            self.data = {}

    def key(self, name, code, prec):
        return f"{name}:{int(code)}:{int(prec)}"

    def get(self, name, code, prec):
        k = self.key(name, code, prec)
        v = self.data.get(k)
        return metrics_from_jsonable(v) if v is not None else None

    def put(self, name, code, prec, m):
        self.data[self.key(name, code, prec)] = metrics_to_jsonable(m)

    def save(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(self.data, indent=0))


def get_coset_metrics(cache, engine, name, code, prec=PREC, want_float=True):
    m = None
    if cache is not None:
        m = cache.get(name, code, prec)
    if m is None:
        m = coset_metrics(engine, code, prec=prec, want_float=want_float)
        if cache is not None:
            cache.put(name, code, prec, m)
    return m


# ---------------------------------------------------------------------------
# syndrome aggregation for arbitrary U
# ---------------------------------------------------------------------------
def syndrome_table(D_B, U):
    """Group y in D_B by s(y) = -U y mod 7 and weight wt(y).

    Returns dict code -> dict weight -> count, plus stats.
    """
    D_B = np.asarray(D_B, dtype=np.int8)
    U = np.asarray(U, dtype=np.int64) % P
    rA, nB = U.shape
    assert D_B.shape[1] == nB, (D_B.shape, U.shape)
    Y = (D_B.astype(np.int64) @ U.T) % P
    S = (-Y) % P
    codes = encode7(S)
    wt = (D_B != 0).sum(axis=1).astype(np.int64)
    maxw = nB
    key = codes * (maxw + 1) + wt
    uk, cnt = np.unique(key, return_counts=True)
    table = {}
    for kk, cc in zip(uk.tolist(), cnt.tolist()):
        code = kk // (maxw + 1)
        w = kk % (maxw + 1)
        table.setdefault(code, {})[w] = int(cc)
    return table, {"n_rows": int(len(D_B)), "n_distinct_syndromes": len(table),
                   "max_weight": int(wt.max()) if len(wt) else 0}


def decimal_u_powers(u, maxw):
    p = [Decimal(1)]
    for _ in range(maxw):
        p.append(p[-1] * u)
    return p


def mixture_decimal(Bmet, A_by_code, table, prec=PREC):
    """Exact Decimal mixture for K_new=[[U,K_A],[K_B,0]], y-first.

    Bmet: Decimal metrics dict of K_B (from dec_fast over D_B).
    A_by_code: dict syndrome code -> Decimal metrics of that K_A coset.
    table: dict code -> {weight: count} from syndrome_table.
    """
    old = getcontext().prec
    getcontext().prec = prec + 25
    try:
        pi, cosv, u, ln1u = L.dec_constants(prec + 25)
        ZB = Decimal(Bmet["Z"])
        maxw = max((max(ws) for ws in table.values()), default=0)
        upow = decimal_u_powers(u, max(maxw, 1))
        u2pow = [x * x for x in upow]

        Rphi = Decimal(Bmet["R_phi"])
        R2 = Decimal(Bmet["R2"])
        RJ = Decimal(Bmet["R_J"])
        Ea = Decimal(Bmet["Ea"])
        Cfull = Decimal(0)
        qsum = Decimal(0)
        Ztot = ZB * Decimal(A_by_code[next(iter(table))]["Z"])
        for code, wcounts in table.items():
            Am = A_by_code[code]
            qnum = sum((Decimal(cnt) * upow[w] for w, cnt in wcounts.items()),
                       Decimal(0))
            q = qnum / ZB
            qsum += q
            Rphi += q * Decimal(Am["R_phi"])
            R2 += q * Decimal(Am["R2"])
            RJ += q * Decimal(Am["R_J"])
            Ea += q * Decimal(Am["Ea"])
            s2 = sum((Decimal(cnt) * u2pow[w] for w, cnt in wcounts.items()),
                     Decimal(0))
            Cfull += (s2 / (ZB * ZB)) * Decimal(Am["C_full"])
        target = Ea * ln1u
        Rfull = -Cfull.ln() - target
        H = Ztot.ln() + target
        return {
            "prec": prec, "R_phi": +Rphi, "R2": +R2, "R_J": +RJ,
            "R_full": +Rfull, "Ea": +Ea, "target": +target,
            "Z": +Ztot, "C_full": +Cfull, "H": +H,
            "q_sum": +qsum,
            "identity_HminusL": fmt(H - target - Ztot.ln())[:40],
            "identity_Rfull": fmt(Rfull - (-Cfull.ln() - target))[:40],
        }
    finally:
        getcontext().prec = old


def additive_decimal(metrics_list, prec=PREC):
    """Exact additive (block-diagonal) metrics from factor metrics."""
    old = getcontext().prec
    getcontext().prec = prec + 25
    try:
        out = {}
        for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "H"):
            out[k] = sum((Decimal(m[k]) for m in metrics_list), Decimal(0))
        out["Z"] = Decimal(1)
        out["C_full"] = Decimal(1)
        for m in metrics_list:
            out["Z"] *= Decimal(m["Z"])
            out["C_full"] *= Decimal(m["C_full"])
        out["prec"] = prec
        return out
    finally:
        getcontext().prec = old


# ---------------------------------------------------------------------------
# additive propagation DP
# ---------------------------------------------------------------------------
def minplus(blockvals, NMAX=300):
    best = [None] * (NMAX + 1)
    comp = [None] * (NMAX + 1)
    best[0] = Decimal(0)
    comp[0] = []
    for N in range(1, NMAX + 1):
        for b in sorted(blockvals):
            v = blockvals[b]
            if N - b >= 0 and best[N - b] is not None:
                cand = best[N - b] + v
                if best[N] is None or cand < best[N]:
                    best[N] = cand
                    comp[N] = comp[N - b] + [b]
    return best, comp
