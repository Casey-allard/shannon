#!/usr/bin/env python3
"""p102-w5: independent baseline verification of D_B/Z/W/F2 structure + thresholds.

Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations
import json, sys, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_lib as A

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

res = {}
for tag in ["n21", "n24new", "n30new"]:
    B = A.load(tag)
    D = B["D"]
    wt = B["wt"]
    meta = A.meta()[tag]
    n = B["n"]
    # signed ternary entries
    vals = np.unique(D)
    signed = bool(set(int(v) for v in vals) <= {0, 1, 6})
    zero_row = bool(np.any((D == 0).all(axis=1)))
    # negation closure over pairs set
    neg = (-D.astype(np.int64)) % 7
    # fast negation check via dict of row hashes
    def hsh(M):
        M = np.ascontiguousarray(M.astype(np.int8))
        return [r.tobytes() for r in M]
    hs = set(hsh(D))
    neg_in = bool(all(x in hs for x in hsh(neg)))
    # weights equal count nonzero
    wt_ok = bool(np.array_equal(wt, (D != 0).sum(axis=1)))
    # rank and pivots
    Dm = np.ascontiguousarray(D.astype(np.int64) % 7)
    # rank via rref
    M = Dm.copy()
    piv = []
    r = 0
    for c in range(n):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + nz[0]
        if i != r:
            M[[r, i]] = M[[i, r]]
        inv = pow(int(M[r, c]), -1, 7)
        M[r] = (M[r] * inv) % 7
        for rr in range(M.shape[0]):
            if rr != r and M[rr, c]:
                M[rr] = (M[rr] - M[rr, c] * M[r]) % 7
        piv.append(c)
        r += 1
        if r == M.shape[0]:
            break
    rank = r
    piv_ok = bool([int(x) for x in meta["pivW"]] == piv)
    K = np.array(meta["K"], dtype=np.int64) % 7
    KD = (K @ Dm.T) % 7
    KD_zero = bool((KD == 0).all())
    Z = B["Z"]
    # exact Z via integer weight enumerator
    wtu, cnt = np.unique(wt, return_counts=True)
    Zexact_str = None
    try:
        from decimal import Decimal, getcontext
        getcontext().prec = 160
        pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745")
        x = pi / 7
        x2 = x * x
        s = Decimal(1); term = Decimal(1)
        for k in range(1, 100):
            term = term * (-x2) / Decimal((2 * k - 1) * (2 * k))
            s += term
            if abs(term) < Decimal(10) ** (-150):
                break
        u = Decimal(1) / (2 * s)
        Zex = sum(Decimal(int(c)) * (u ** int(w)) for w, c in zip(wtu, cnt))
        Zexact_str = str(Zex)
        Zrel = abs(Decimal(repr(Z)) - Zex) / Zex
    except Exception as e:  # pragma: no cover
        Zexact_str = f"ERR {e}"
        Zrel = None
    # coordinate p_+ over pivot chart t = e_j
    coord = []
    for j in range(rank):
        t = np.zeros(rank, dtype=np.int64); t[j] = 1
        d = A.distribution(tag, t)
        coord.append(dict(j=j, p_plus=d["p_plus"], p2=d["p2"], p3=d["p3"]))
    cbest = max(coord, key=lambda z: z["p_plus"])
    res[tag] = dict(n=n, D_size=int(D.shape[0]), rank=rank, dimW=rank,
                    meta_rankK=meta["rankK"], meta_dimW=meta["dimW"],
                    piv_ok=piv_ok, piv=[int(x) for x in piv],
                    signed_ternary=signed, unique_vals=[int(v) for v in vals],
                    zero_row=zero_row, neg_closed=neg_in, wt_ok=wt_ok,
                    KD_zero=KD_zero, Z_float=Z, Z_exact=Zexact_str,
                    Z_rel_err=repr(float(Zrel)) if Zrel is not None else None,
                    weight_enum={int(w): int(c) for w, c in zip(wtu, cnt)},
                    coord_best=cbest)
    print(tag, "D", D.shape, "rank", rank, "piv_ok", piv_ok, "signed", signed,
          "zero", zero_row, "neg", neg_in, "wt_ok", wt_ok, "KD0", KD_zero,
          "Z", repr(Z), "Zex", Zexact_str[:30], "Zrel", res[tag]["Z_rel_err"],
          "coord_best", cbest, flush=True)

# F2 block structure checks
# n24new: first 3 cols y, last 21 x.  y=0 rows -> x in D21; y=+-r -> coset x of +-t*.
D24 = A.load("n24new")["D"]; wt24 = A.load("n24new")["wt"]
D21 = A.load("n21")["D"]; wt21 = A.load("n21")["wt"]
D30 = A.load("n30new")["D"]; wt30 = A.load("n30new")["wt"]
def hsh(M):
    M = np.ascontiguousarray(M.astype(np.int8))
    return [r.tobytes() for r in M]
set21 = set(hsh(D21 % 7))
from collections import Counter
c3 = Counter(map(tuple, D24[:, :3].tolist()))
f2_24 = {}
for y, c in sorted(c3.items()):
    m = np.all(D24[:, :3] == np.array(y, dtype=np.int64), axis=1)
    X = D24[m][:, 3:] % 7
    inD21 = bool(all(x in set21 for x in hsh(X)))
    wts = Counter(wt24[m].tolist())
    f2_24[str(y)] = dict(rows=int(m.sum()), in_D21=inD21,
                         wt_min=int(wt24[m].min()), wt_max=int(wt24[m].max()),
                         wt_hist={int(k): int(v) for k, v in sorted(wts.items())})
print("n24new F2 blocks:", {k: (v["rows"], v["in_D21"], v["wt_min"], v["wt_max"]) for k, v in f2_24.items()}, flush=True)

# n30new: first 9 cols y, last 21 x.
c9 = Counter(map(tuple, D30[:, :9].tolist()))
f2_30 = {}
for y, c in c9.items():
    m = np.all(D30[:, :9] == np.array(y, dtype=np.int64), axis=1)
    X = D30[m][:, 9:] % 7
    inD21 = bool(all(x in set21 for x in hsh(X)))
    f2_30[str(y)] = dict(rows=int(m.sum()), in_D21=inD21,
                         wt_min=int(wt30[m].min()), wt_max=int(wt30[m].max()))
print("n30new distinct y patterns:", len(c9), "rows total", sum(v["rows"] for v in f2_30.values()),
      "y5 distribution rows:", {int(k): int(v) for k, v in Counter(D30[:, 5].tolist()).items()},
      "all x-in-D21?", all(v["in_D21"] for v in f2_30.values()), flush=True)
# y5 classes x-in-D21?
y5_classes = {}
for val in sorted(set(int(z) for z in D30[:, 5].tolist())):
    m = D30[:, 5] == val
    X = D30[m][:, 9:] % 7
    y5_classes[val] = dict(rows=int(m.sum()), x_in_D21=bool(all(x in set21 for x in hsh(X))),
                           wt_y_min=int(D30[m][:, :9].astype(int).__ne__(0).sum(axis=1).min()),
                           wt_y_max=int(D30[m][:, :9].astype(int).__ne__(0).sum(axis=1).max()))
print("n30new y5 classes:", y5_classes, flush=True)

# thresholds/gains constants
thr = dict(PSTAR=A.PSTAR_S, DELTA=A.DELTA, LOSS2=A.LOSS2, LOSS3=A.LOSS3)
# derive loss/penalty sanity: all positive, delta < p
thr_ok = dict(pstar=A.PSTAR, delta21=float(A.DELTA["n21"]), delta12=float(A.DELTA["n12"]),
              ratio_bound_n21=float(A.DELTA["n21"]) * A.PSTAR,
              ratio_bound_n12=float(A.DELTA["n12"]) * A.PSTAR,
              loss2_lt_delta={"n21": float(A.LOSS2["n21"]) > float(A.DELTA["n21"]),
                              "n12": float(A.LOSS2["n12"]) > float(A.DELTA["n12"])})
res["f2_n24new"] = f2_24
res["f2_n30new"] = dict(distinct_y=len(c9), y5_rows={int(k): int(v) for k, v in Counter(D30[:, 5].tolist()).items()},
                        y5_classes={str(k): v for k, v in y5_classes.items()},
                        all_x_in_D21=all(v["in_D21"] for v in f2_30.values()))
res["thresholds"] = thr_ok
(OUT / "01_baseline.json").write_text(json.dumps(res, indent=1, default=str))
print("WROTE 01_baseline.json", flush=True)
