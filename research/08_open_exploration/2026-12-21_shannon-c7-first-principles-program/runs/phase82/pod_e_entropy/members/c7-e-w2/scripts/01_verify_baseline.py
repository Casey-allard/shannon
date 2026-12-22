#!/usr/bin/env python3
"""01_verify_baseline.py -- independent exact verification of the K24 baseline
(rank 8 x 24 over F7, RREF pivots [0,1,2,3,4,7,11,21], hitting bad 0/5,764,800,
D=23163, exact Decimal R_phi/R2/RJ/Rfull).  Writes outputs/00_baseline.json."""
from __future__ import annotations
import json, math, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"; OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import n24_lib as L

K24 = np.array([
 [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2,0,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0,0,0,0],
 [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5,0,0,0],
 [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0,0,0,0],
 [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]], dtype=np.int64)
BRIEF_DEC = ("1.0993884731217695325182000848493705487926461805725935132554908343673679353519"
             "896519476326619983465607")

def hitting_bad_scalar(K):
    """Pure-python pivot-reduced candidate enumeration, S^8 minus 0 (390624)."""
    import itertools
    K = [[int(x) % 7 for x in r] for r in K]
    piv = []
    r = 0
    # canonical RREF
    n, d = len(K[0]), len(K)
    for c in range(n):
        pr = next((i for i in range(r, d) if K[i][c]), None)
        if pr is None: continue
        K[r], K[pr] = K[pr], K[r]
        inv = pow(K[r][c], 5, 7)
        K[r] = [(v * inv) % 7 for v in K[r]]
        for i in range(d):
            if i != r and K[i][c]:
                f = K[i][c]
                K[i] = [(K[i][j] - f * K[r][j]) % 7 for j in range(n)]
        piv.append(c); r += 1
    npr = [c for c in range(n) if c not in piv]
    cols = [[K[i][c] for i in range(d)] for c in npr]
    S = (0, 1, 2, 5, 6)
    bad = 0
    for a in itertools.product(S, repeat=d):
        if not any(a): continue
        ok = False
        for col in cols:
            v = 0
            for i in range(d):
                v += a[i] * col[i]
            if (v % 7) in (3, 4):
                ok = True; break
        if not ok: bad += 1
    return bad


def decimal_phi(C, eps):
    LN7 = Decimal(7).ln()
    if C <= Decimal(1) / Decimal(7) + eps:
        return LN7
    if C >= Decimal(1) - eps:
        return Decimal(0)
    best = None
    for m in range(2, 8):
        dm = Decimal(m)
        for k in range(1, m):
            l = m - k
            v = dm * C - 1
            if v < -eps: continue
            if v < 0: v = Decimal(0)
            d = (v / Decimal(k * l)).sqrt()
            a = (Decimal(1) - Decimal(k) * d) / dm
            b = a + d
            if a < -eps or b > 1 + eps: continue
            if a < 0: a = Decimal(0)
            if b > 1: b = Decimal(1)
            H = Decimal(0)
            if b > 0: H -= Decimal(k) * b * b.ln()
            if a > 0: H -= Decimal(l) * a * a.ln()
            if best is None or H < best: best = H
    if best is None:
        best = -C.ln() if C > 0 else Decimal(0)
    return best


def decimal_stats(D, wt, prec=120, active=None):
    getcontext().prec = prec + 25
    x = Decimal(str(math.cos(math.pi / 7.0)))
    for _ in range(30):
        f = 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
        fp = 24 * x ** 2 - 8 * x - 4
        x = x - f / fp
    u = Decimal(1) / (2 * x)
    ln1u = -u.ln()
    eps = Decimal(10) ** (-(prec - 25))
    n = D.shape[1]
    cols = list(range(n)) if active is None else list(active)
    nn = len(cols)
    Ds = np.asarray(D, dtype=np.int8)
    wtv = np.asarray(wt, dtype=np.int64)
    upows = [Decimal(1)]
    for _ in range(n):
        upows.append(upows[-1] * u)
    ws = [upows[int(w)] for w in wtv]
    Z = sum(ws, Decimal(0))
    Ea = sum((ws[i] * Decimal(int(wtv[i])) for i in range(len(ws))), Decimal(0)) / Z
    target = Ea * ln1u
    Cfull = sum(((w / Z) ** 2 for w in ws), Decimal(0))
    Ephi = [Decimal(0)] * nn
    Eneg = [Decimal(0)] * nn
    EC = [Decimal(0)] * nn
    phicache = {}

    def rec(idxs, depth, den, prob):
        if depth >= nn: return
        groups = {}
        for j in idxs:
            key = int(Ds[j, cols[depth]])
            groups.setdefault(key, []).append(j)
        C = Decimal(0)
        gw = {}
        for key, ids in groups.items():
            w = sum((ws[j] for j in ids), Decimal(0))
            gw[key] = w
            p = w / den
            C += p * p
        EC[depth] += prob * C
        Eneg[depth] += prob * (-C.ln())
        Ephi[depth] += prob * decimal_phi(C, eps)
        if depth < nn - 1:
            for key, ids in groups.items():
                w = gw[key]
                rec(ids, depth + 1, w, prob * (w / den))

    rec(list(range(len(ws))), 0, Z, Decimal(1))
    RP = sum(Ephi, Decimal(0)) - target
    R2 = sum(Eneg, Decimal(0)) - target
    RJ = -sum((c.ln() for c in EC), Decimal(0)) - target
    RF = -Cfull.ln() - target
    return {"prec": prec, "n_active": nn, "u": str(u), "Z": str(Z), "E_a": str(Ea),
            "target": str(target), "C_full": str(Cfull),
            "R_phi": str(RP), "R2": str(R2), "R_J": str(RJ), "R_full": str(RF)}


def main():
    t0 = time.time()
    res = {"K": K24.tolist()}
    rr = L.rref_mod7(K24)
    res["rank"] = None if rr is None else len(rr[1])
    res["pivots"] = None if rr is None else list(map(int, rr[1]))
    res["rref_canonical"] = bool(rr is not None and np.array_equal(rr[0], K24))
    t = time.time(); bad = L.hitting_bad(K24); res["hitting_bad_pivot"] = int(bad)
    res["hitting_bad_full"] = int(L.hitting_bad_full(K24)); res["hitting_seconds"] = round(time.time() - t, 3)
    t = time.time(); res["hitting_bad_scalar"] = int(hitting_bad_scalar(K24)); res["hitting_scalar_seconds"] = round(time.time() - t, 3)
    t = time.time(); D, wt = L.buildD(K24); res["D_seconds"] = round(time.time() - t, 3)
    res["D"] = int(len(D)); res["nonzero_codewords"] = 7 ** 8 - 1
    hw = {}
    for w in wt.tolist():
        hw[str(int(w))] = hw.get(str(int(w)), 0) + 1
    res["weight_hist"] = hw
    t = time.time(); st = L.stats_from_D(D, wt); res["stats_seconds"] = round(time.time() - t, 3)
    res["float"] = {k: (float(st[k]) if isinstance(st[k], (float, np.floating)) else st[k])
                    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "E_a", "target", "C_full", "Z", "D")}
    res["EC"] = [float(x) for x in st["EC"]]
    active = [i for i, c in enumerate(st["EC"]) if c < 1.0 - 1e-15]
    res["active_cols"] = active
    t = time.time(); ds = decimal_stats(D, wt, prec=120, active=active); res["decimal_seconds"] = round(time.time() - t, 3)
    res["decimal120"] = ds
    rp = ds["R_phi"]
    # match length against the brief's pinned decimal string
    mlen = 0
    for a, b in zip(rp, BRIEF_DEC):
        if a != b: break
        mlen += 1
    res["brief_decimal_string"] = BRIEF_DEC
    res["brief_match_chars"] = mlen
    res["brief_decimal_exact_prefix_match"] = (rp[:mlen] == BRIEF_DEC[:mlen])
    res["seconds_total"] = round(time.time() - t0, 3)
    with open(OUT / "00_baseline.json", "w") as f:
        json.dump(res, f, indent=1)
    print("rank", res["rank"], "pivots", res["pivots"], "canonical", res["rref_canonical"])
    print("hitting bad pivot/full/scalar", res["hitting_bad_pivot"], res["hitting_bad_full"], res["hitting_bad_scalar"], "/", res["nonzero_codewords"])
    print("D", res["D"], "float R_phi", repr(res["float"]["R_phi"]))
    print("Decimal120 R_phi", rp[:130])
    print("brief match chars", mlen, "of", len(BRIEF_DEC))
    print("Decimal120 R2", ds["R2"][:60])
    print("Decimal120 RJ", ds["R_J"][:60])
    print("Decimal120 Rfull", ds["R_full"][:60])
    print("elapsed", res["seconds_total"], "decimal", res["decimal_seconds"])

if __name__ == "__main__":
    main()
