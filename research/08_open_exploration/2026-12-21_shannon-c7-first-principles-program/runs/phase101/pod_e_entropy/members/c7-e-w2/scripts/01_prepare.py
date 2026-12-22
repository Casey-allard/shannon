#!/usr/bin/env python3
"""p101-w2 step 1: build independent coordinate/pair tables for
D_B (B=n21,n24new,n30new) from the Phase100 w2 D arrays.

W = span_F7(D_B); choose pivot columns of D_B as a coordinate chart:
the projection z = D[:, cols] is injective on W (rank d over F7).
Each negation pair +-y becomes one projective vector v in F7^d with
pair mass q = 2*u^wt(y)/Z.  For a functional t in F7^d,
   p_+(t) = sum_pairs q * [ <t,v> in {1,6} ].
"""
from __future__ import annotations
import json, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
RUNS = HERE.parents[4]  # .../runs
P100 = RUNS / "phase100" / "pod_e_entropy" / "members" / "c7-e-w2" / "outputs"
assert P100.exists(), P100
getcontext().prec = 120
U = Decimal("0.554958132087371191422194871006410481067288862470910089376025968205157535942905361850837894783854087302506")

# exact Z strings from Phase100 w2 consts
Z_STR = {
    "n21": "7.83219221816107049173674727921210151187119907629916824495646785547710994014629946839919354632212628529440",
    "n24new": "10.5094734419566001830",
    "n30new": "18.9223990204113230301",
}


def rref_pivots(M):
    """RREF of rows of M over F7 (int64, may be many rows). Return pivot columns."""
    A = np.array(M, dtype=np.int64) % 7
    nr, nc = A.shape
    r = 0
    piv = []
    for c in range(nc):
        if r >= nr:
            break
        idx = np.flatnonzero(A[r:, c])
        if len(idx) == 0:
            continue
        pr = r + int(idx[0])
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        A[r] = (A[r] * [0, 1, 4, 5, 2, 3, 6][int(A[r, c])]) % 7
        rows = np.flatnonzero(A[:, c]); rows = rows[rows != r]
        if len(rows):
            A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
        piv.append(int(c))
        r += 1
    return piv, r


def main():
    t0 = time.time()
    summary = {}
    for name in ["n21", "n24new", "n30new"]:
        D = np.load(P100 / f"D_{name}.npz")["D"].astype(np.int64) % 7
        wt = np.load(P100 / f"D_{name}.npz")["wt"].astype(np.int64)
        # signed representation in {-1,0,1} is what matters for weights, D mod7 values
        piv, rD = rref_pivots(D)
        d = rD
        z = D[:, piv].astype(np.int8)  # values are signed in D? D loaded mod7 -> 0..6
        # convert to signed: 4->-3,5->-2,6->-1
        zs = z.astype(np.int64)
        zs = np.where(zs > 3, zs - 7, zs).astype(np.int8)
        # rank of z is d
        _, rz = rref_pivots(zs)
        assert rz == d, (name, rz, d)
        assert D.shape[1] == {"n21": 21, "n24new": 24, "n30new": 30}[name]
        assert len(D) == {"n21": 7721, "n24new": 22755, "n30new": 355543}[name]
        # negation closure; build map from tuple signed
        sd = np.where(D > 3, D - 7, D).astype(np.int64)
        neg = (-sd) % 7
        sd_mod = sd % 7
        keys = {tuple(r): i for i, r in enumerate(sd_mod.tolist())}
        assert len(keys) == len(D)
        zero_idx = int(np.where(wt == 0)[0][0])
        assert np.all(sd[zero_idx] == 0)
        used = np.zeros(len(D), dtype=bool)
        used[zero_idx] = True
        pair_rows = []
        for i in range(len(D)):
            if used[i]:
                continue
            j = keys[tuple(int(v) for v in neg[i])]
            assert j != i and not used[j], (name, i, j)
            used[i] = used[j] = True
            # canonical: lexicographically larger signed row (or simply i<j)
            a, b = (i, j) if i < j else (j, i)
            pair_rows.append(a)
        pair_rows = np.array(pair_rows, dtype=np.int64)
        M = len(pair_rows)
        assert M == (len(D) - 1) // 2
        v = zs[pair_rows].astype(np.int64) % 7
        w = wt[pair_rows]
        # exact weight enumerator of pairs
        vals, cnt = np.unique(w, return_counts=True)
        pair_hist = {int(a): int(b) for a, b in zip(vals, cnt)}
        # floats: q = 2 u^w / Z
        Z = float(Z_STR[name]) if name == "n21" else float(sum(1 + 2 * sum(Decimal(int(c)) * U ** int(a) for a, c in zip(vals, cnt)) for _ in [0]))
        # exact Z recompute from pairs to be safe
        Z_dec = Decimal(1) + Decimal(2) * sum(Decimal(int(c)) * U ** int(a) for a, c in zip(vals, cnt))
        zstr = str(Z_dec)
        # verify given Z string prefix
        if name == "n21":
            assert zstr[:50] == Z_STR[name][:50], (zstr[:60], Z_STR[name][:60])
        Z = float(Z_dec)
        u_f = float(U)
        q = (2.0 * (u_f ** w.astype(np.float64))) / Z
        # float q for zero row mass separately
        q0 = 1.0 / Z
        # support sizes of v
        supp = (v != 0).sum(axis=1)
        sv, sc = np.unique(supp, return_counts=True)
        # mass by weight
        mass_by_w = {}
        for a, c in zip(vals.tolist(), cnt.tolist()):
            mass_by_w[int(a)] = float(Decimal(2 * c) * U ** a / Z_dec)
        rec = dict(name=name, n=D.shape[1], d=int(d), pivot_cols=[int(x) for x in piv],
                   D=int(len(D)), pairs=int(M), Z=zstr, u=str(U), q0=q0,
                   pair_mass_sum=float(q.sum()),
                   supp_hist={int(a): int(b) for a, b in zip(sv, sc)},
                   mass_by_w=mass_by_w,
                   wt_hist=pair_hist,
                   total_zero_mass=float(q0),
                   max_pair_mass=float(q.max()))
        summary[name] = rec
        np.savez_compressed(OUT / f"pairs_{name}.npz", v=v.astype(np.uint8),
                            w=w.astype(np.int16), q=q, piv=np.array(piv), pair_rows=pair_rows)
        # also save z for exact Decimal verification
        np.savez_compressed(OUT / f"zall_{name}.npz", z=zs, wt=wt.astype(np.int16))
        print(name, "d", d, "pairs", M, "Z", zstr[:40], "maxsupp", int(supp.max()),
              "mean supp", float(supp.mean()), "time", round(time.time() - t0, 2), flush=True)
        print("  supp hist", rec["supp_hist"], flush=True)
        print("  mass_by_w first", list(mass_by_w.items())[:10], flush=True)
    with open(OUT / "01_prepare.json", "w") as f:
        json.dump(summary, f, indent=1)
    print("done", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
