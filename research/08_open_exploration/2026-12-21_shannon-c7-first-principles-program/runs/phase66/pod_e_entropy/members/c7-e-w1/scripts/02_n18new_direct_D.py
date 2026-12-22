#!/usr/bin/env python3
r"""Independent full enumeration of D(n18new) = ker(K15new (+) line) cap {-1,0,1}^18
over all 3^18=387,420,489 vectors (no product shortcut), plus exact scalar-trie stats."""
from __future__ import annotations
import functools, json, math, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)

u1 = 1 / (2 * math.cos(math.pi / 7))
ln1u = math.log(1 / u1)


@functools.lru_cache(maxsize=None)
def phi(C):
    C = float(C)
    if C >= 1:
        return 0.0
    if C <= 1 / 7:
        return math.log(7)
    best = 1e9
    for m in range(2, 8):
        V = C - 1 / m
        if V < -1e-14:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            db = math.sqrt(V * (m - k) / (k * m))
            da = math.sqrt(V * k / ((m - k) * m))
            b = 1 / m + db
            a = 1 / m - da
            if a < -1e-12:
                continue
            a = max(0.0, a)
            ent = -k * b * math.log(b) - (m - k) * (a * math.log(a) if a > 0 else 0.0)
            if ent < best:
                best = ent
    return best


def rref(rows, n=None):
    if n is None:
        n = len(rows[0])
    A = [[int(v) % 7 for v in r] for r in rows if any(int(v) % 7 for v in r)]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] % 7), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c] % 7, 5, 7)
        A[r] = [(v * inv) % 7 for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % 7:
                f = A[i][c] % 7
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(n)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def trie_stats_ref(D, wt, n):
    W = u1 ** np.asarray(wt, float)
    Z = float(W.sum())
    p = W / Z
    mu = float(np.dot(p, wt))
    target = mu * ln1u
    lev = [dict() for _ in range(n + 1)]
    for d, pr in zip(D, p):
        for L in range(n + 1):
            key = tuple(int(x) for x in d[:L])
            lev[L][key] = lev[L].get(key, 0.0) + float(pr)
    EC = [0.0] * n
    EL = [0.0] * n
    EP = [0.0] * n
    for i in range(n):
        child = {}
        for ch, cm in lev[i + 1].items():
            child.setdefault(ch[:i], []).append(cm)
        for par, m in lev[i].items():
            if m <= 0:
                continue
            C = sum((cm / m) ** 2 for cm in child.get(par, []))
            EC[i] += m * C
            EL[i] += m * (-math.log(C))
            EP[i] += m * phi(C)
    cf = float(np.dot(p, p))
    return {
        "D_size": int(len(D)), "Z": Z, "Ea": mu, "target": target, "C_full": cf,
        "R2": float(sum(EL) - target), "R_phi": float(sum(EP) - target),
        "R_J": float(sum(-math.log(x) for x in EC) - target),
        "R_full": float(-math.log(cf) - target),
        "EC": [float(x) for x in EC],
        "max_dC": float(max(abs(c - e) for c, e in zip(EC, [0.0] * n))),
    }


K15new = [
    [1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0],
]
Kline = [[1, 2, 3]]
K = [r + [0, 0, 0] for r in K15new] + [[0] * 15 + Kline[0]]
R, piv = rref(K)
rk = len(R)
n = 18
print("rank", rk, "pivots", piv, flush=True)

T0 = time.time()
A = np.array(R, dtype=np.int16)
total = 3 ** n
CH = 2_000_000
out = []
checked = 0
for st in range(0, total, CH):
    en = min(st + CH, total)
    idx = np.arange(st, en, dtype=np.int64)
    raw = np.empty((en - st, n), dtype=np.int8)
    t = idx.copy()
    for j in range(n):
        raw[:, j] = (t % 3 - 1).astype(np.int8)
        t //= 3
    prod = (raw.astype(np.int16) @ A.T) % 7
    mask = np.all(prod == 0, axis=1)
    if mask.any():
        out.append(raw[mask].copy())
    checked += en - st
    if (st // CH) % 20 == 0:
        print(f"  scanned {checked}/{total} found {sum(len(o) for o in out)} elapsed {time.time()-T0:.1f}s", flush=True)
D = np.vstack(out)
wt = np.sum(D != 0, axis=1).astype(np.int64)
print("DIRECT n18new D =", len(D), "elapsed", time.time() - T0, "weights", np.bincount(wt).tolist(), flush=True)
st = trie_stats_ref(D, wt, n)
print("SCALAR TRIE n18new:", {k: st[k] for k in ["D_size", "Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full"]}, flush=True)

# compare against product script outputs
prod = json.loads((OUTDIR / "01_phase66_w1_products.json").read_text())
p18 = prod["products"]["n18new"]
cmp = {k: abs(st[k] - p18[k]) for k in ["D_size", "Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full"]}
print("diff vs 01:", cmp, flush=True)

res = {
    "name": "n18new direct full D enumeration over 3^18",
    "rank": rk, "pivots": piv, "vectors_scanned": checked, "D_size": int(len(D)),
    "D_weight_histogram": {str(i): int(c) for i, c in enumerate(np.bincount(wt))},
    "D_rows": D.tolist(),
    "stats": {k: st[k] for k in ["Z", "Ea", "target", "target", "C_full", "R_phi", "R2", "R_J", "R_full"]},
    "HminusL": math.log(st["Z"]),
    "diff_vs_product_script01": {k: float(v) for k, v in cmp.items()},
    "elapsed_seconds": time.time() - T0,
    "pass": (len(D) == 1617 and max(cmp[k] for k in ["D_size", "Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full"]) < 1e-11),
}
with open(OUTDIR / "02_n18new_direct_D.json", "w", encoding="utf-8") as f:
    json.dump(res, f, indent=2)
print("PASS" if res["pass"] else "FAIL", flush=True)
