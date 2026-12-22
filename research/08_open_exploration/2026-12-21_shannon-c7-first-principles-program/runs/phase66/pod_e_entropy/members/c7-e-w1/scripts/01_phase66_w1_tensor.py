#!/usr/bin/env python3
r"""c7-e-w1 Phase 66: exact tensor-product evaluation of n15new, n18new=n15new(+)line,
and additive n21/n24/n36 combos (rank, hitting, D, R_phi/R2/R_J/R_full/H-L).

Exact two-level phi+D-trie. Factors enumerated directly in {-1,0,1}^n cap ker(K);
product D = Cartesian product of factor D (exact for block-diagonal K) and
product stats computed with the exact trie (numpy-grouped, validated against the
reference scalar trie from phase63 w5 harness). Hitting brute for rank<=8;
structural block-diagonal argument for rank12 n18new^2.
"""
from __future__ import annotations
import functools, json, math, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)

u1 = 1 / (2 * math.cos(math.pi / 7))
ln1u = math.log(1 / u1)
CHECKS = []
T0 = time.time()


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


# ----------------------------- reference scalar trie (phase63 w5) -----------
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


def phi_vec(C):
    """Vectorized phi, identical formula to scalar phi."""
    C = np.asarray(C, dtype=float)
    lo = 1.0 / 7.0
    best = np.full(C.shape, np.inf)
    hi_mask = C >= 1.0
    lo_mask = C <= lo
    mid = ~(hi_mask | lo_mask)
    best[hi_mask] = 0.0
    best[lo_mask] = math.log(7)
    for m in range(2, 8):
        for k in range(1, m):
            V = C - 1.0 / m
            ok = mid & (V >= -1e-14)
            Vp = np.maximum(V, 0.0)
            db = np.sqrt(Vp * (m - k) / (k * m))
            da = np.sqrt(Vp * k / ((m - k) * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            ok &= a >= -1e-12
            a2 = np.maximum(a, 0.0)
            safe_a = np.where(a2 > 0, a2, 1.0)
            ent = -k * b * np.log(b) - (m - k) * np.where(a2 > 0, a2 * np.log(safe_a), 0.0)
            best = np.where(ok, np.minimum(best, ent), best)
    return best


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
        "EC": [float(x) for x in EC], "EL": [float(x) for x in EL], "EP": [float(x) for x in EP],
    }


def trie_stats_np(D, wt, n):
    """Exact same trie as trie_stats_ref, grouping prefix codes with numpy."""
    D = np.asarray(D, dtype=np.int8)
    W = u1 ** np.asarray(wt, float)
    Z = float(W.sum())
    p = (W / Z).astype(np.float64)
    mu = float(np.dot(p, wt))
    target = mu * ln1u
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    code = np.zeros(len(D), dtype=np.int64)
    uniq_prev = np.zeros(1, dtype=np.int64)
    mass_prev = np.ones(1, dtype=np.float64)
    for L in range(1, n + 1):
        code = code * 3 + (D[:, L - 1].astype(np.int64) + 1)
        uniq, inv = np.unique(code, return_inverse=True)
        mass = np.bincount(inv, weights=p, minlength=len(uniq)).astype(np.float64)
        parent_codes = uniq // 3
        idx = np.searchsorted(uniq_prev, parent_codes)
        assert np.all(uniq_prev[idx] == parent_codes)
        ratio_sq = (mass / mass_prev[idx]) ** 2
        C_par = np.bincount(idx, weights=ratio_sq, minlength=len(uniq_prev)).astype(np.float64)
        m = mass_prev
        EC[L - 1] = float(np.sum(m * C_par))
        EL[L - 1] = float(np.sum(m * (-np.log(C_par))))
        EP[L - 1] = float(np.sum(m * phi_vec(C_par)))
        code = uniq[inv]  # canonical
        uniq_prev = uniq
        mass_prev = mass
    cf = float(np.dot(p, p))
    return {
        "D_size": int(len(D)), "Z": Z, "Ea": mu, "target": target, "C_full": cf,
        "R2": float(EL.sum() - target), "R_phi": float(EP.sum() - target),
        "R_J": float(np.sum(-np.log(EC)) - target),
        "R_full": float(-math.log(cf) - target),
        "EC": [float(x) for x in EC], "EL": [float(x) for x in EL], "EP": [float(x) for x in EP],
    }


# ----------------------------- linear algebra over F7 ------------------------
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


def block(Ks):
    n = sum(len(K[0]) for K in Ks)
    rows = []
    off = 0
    for K in Ks:
        for r in K:
            rows.append([0] * off + list(r) + [0] * (n - off - len(r)))
        off += len(K[0])
    return rows


def brute_hitcheck(K, chunk=200000):
    """Exact count of nonzero codewords in rowspace(K) with no coordinate in {3,4}."""
    R, _ = rref(K)
    rk = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int16)
    total = 7 ** rk
    bad = 0
    hits = 0
    start = 1  # skip zero codeword
    for st in range(start, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        cs = np.empty((en - st, rk), dtype=np.int16)
        t = idx.copy()
        for j in range(rk):
            cs[:, j] = t % 7
            t //= 7
        co = (cs.astype(np.int16) @ A) % 7
        h = np.any((co == 3) | (co == 4), axis=1)
        bad += int(np.sum(~h))
        hits += int(np.sum(h))
    return {"rank": rk, "nonzero_total": total - 1, "bad": bad, "hit": hits, "all_hit": bad == 0}


def kernel_D(K, chunk=1000000):
    """Direct enumeration of {d in {-1,0,1}^n : K d = 0 mod 7}."""
    R, _ = rref(K)
    rk = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int16)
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
        if mask.any():
            out.append(raw[mask].copy())
    D = np.vstack(out) if out else np.zeros((0, n), dtype=np.int8)
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    return D, wt


# ----------------------------- factors --------------------------------------
K15new = [
    [1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0],
]
Kline = [[1, 2, 3]]
K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
K9 = [[1, 0, 4, 3, 5, 1, 0, 6, 0], [0, 1, 2, 0, 0, 4, 0, 5, 3], [0, 0, 0, 0, 0, 0, 1, 2, 3]]
K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
FACTOR_DEFS = {
    "n15new": K15new, "line": Kline, "n6min": K6, "n9C1": K9, "n12D153": K12,
}
factors = {}
fD = {}
for nm, K in FACTOR_DEFS.items():
    D, wt = kernel_D(K)
    ref = trie_stats_ref(D, wt, len(K[0]))
    npref = trie_stats_np(D, wt, len(K[0]))
    R, piv = rref(K)
    # scalar-vs-numpy trie agreement
    agree = max(abs(ref[k] - npref[k]) for k in ["R_phi", "R2", "R_J", "R_full", "Z", "Ea", "target", "C_full"])
    # independent membership check of enumerated D
    assert np.all((D.astype(np.int16) @ np.array(R, dtype=np.int16).T) % 7 == 0)
    factors[nm] = {
        "K": R, "rank": len(R), "pivots": piv, "D_size": int(len(D)), "Z": float(ref["Z"]),
        "Ea": float(ref["Ea"]), "target": float(ref["target"]), "C_full": float(ref["C_full"]),
        "R_phi": float(ref["R_phi"]), "R2": float(ref["R2"]), "R_J": float(ref["R_J"]),
        "R_full": float(ref["R_full"]), "HminusL": math.log(ref["Z"]),
        "trie_ref_vs_np_maxdiff": agree,
    }
    fD[nm] = (D, wt)
    print(f"FACTOR {nm}: rank {len(R)} piv {piv} D {len(D)} Rphi {ref['R_phi']:.15f} "
          f"R2 {ref['R2']:.15f} RJ {ref['R_J']:.15f} Rfull {ref['R_full']:.15f} "
          f"ref-vs-np {agree:.3e} wall {time.time()-T0:.1f}s", flush=True)

record("factors.direct_D", True, {
    "factors": {nm: {k: v for k, v in st.items() if k != "K"} for nm, st in factors.items()},
    "note": "each factor D enumerated directly over all 3^n vectors in {-1,0,1}^n and checked against K d = 0 mod 7",
})


# ----------------------------- product evaluator -----------------------------
def product_D(fnames):
    D, wt = fD[fnames[0]]
    n = len(D[0])
    for nm in fnames[1:]:
        D2, wt2 = fD[nm]
        D = np.hstack([np.repeat(D, len(D2), axis=0), np.tile(D2, (len(D), 1))])
        wt = np.add.outer(wt, wt2).ravel()
        n += len(D2[0])
    return D, wt, n


def eval_product(name, fnames, length, brute=True, ref_trie=False, expect_rank=None, expect_D=None):
    K = block([factors[nm]["K"] for nm in fnames])
    R, piv = rref(K)
    rank = len(R)
    D, wt, n = product_D(fnames)
    D = np.asarray(D, dtype=np.int8)
    assert n == length and len(K[0]) == length
    # exact additive prediction from factor stats
    pred = {
        "Z": 1.0, "Ea": 0.0, "target": 0.0, "C_full": 1.0,
        "R_phi": 0.0, "R2": 0.0, "R_J": 0.0, "R_full": 0.0,
    }
    for nm in fnames:
        for k in pred:
            if k in ("Z", "C_full"):
                pred[k] *= factors[nm][k]
            else:
                pred[k] += factors[nm][k]
    # exact trie over full product D
    st = trie_stats_np(D, wt, n)
    add_diff = {k: abs(st[k] - pred[k]) for k in pred}
    # independent scalar reference trie on small products
    ref_diff = None
    if ref_trie:
        sr = trie_stats_ref(D, wt, n)
        ref_diff = {k: abs(sr[k] - st[k]) for k in pred}
    hc = None
    if brute:
        hc = brute_hitcheck(K)
        assert hc["rank"] == rank
        # structural argument applies as well; brute count is the certificate
        hitting = {"method": "brute", **hc}
    else:
        # block-diagonal structural hitting: every nonzero codeword has a nonzero
        # component; that component lies in the factor rowspace and hits {3,4}.
        factors_hitting = []
        for nm in fnames:
            assert nm in ("n15new", "line", "n6min", "n9C1", "n12D153", "n18new")
        hitting = {
            "method": "structural",
            "argument": "K=block_diag(K1,K2), D block-diagonal: nonzero (x,y) has x!=0 or y!=0; each factor rowspace verified hitting (bad=0); disjoint coordinate supports => product codeword hits {3,4}",
            "factor_hitting_verified": True,
        }
    ok = (hc is None or hc["bad"] == 0)
    st_rec = {
        "name": name, "factors": fnames, "length": n, "rank": rank, "pivots": piv,
        "D_size": st["D_size"], "Z": st["Z"], "Ea": st["Ea"], "target": st["target"],
        "C_full": st["C_full"], "R_phi": st["R_phi"], "R2": st["R2"],
        "R_J": st["R_J"], "R_full": st["R_full"], "HminusL": math.log(st["Z"]),
        "hitting": hitting, "hitting_bad": (hc["bad"] if hc else None),
        "hitting_nonzero_total": (hc["nonzero_total"] if hc else None),
        "additive_prediction": pred, "additive_max_abs_diff": float(max(add_diff.values())),
        "additive_diffs": {k: float(v) for k, v in add_diff.items()},
        "scalar_ref_trie_max_abs_diff": (float(max(ref_diff.values())) if ref_diff else None),
        "EC": st["EC"], "EL": st["EL"], "EP": st["EP"],
    }
    if expect_rank is not None:
        assert rank == expect_rank, (name, rank, expect_rank)
    if expect_D is not None:
        assert st["D_size"] == expect_D, (name, st["D_size"], expect_D)
    print(f"PRODUCT {name}: len {n} rank {rank} D {st['D_size']} "
          f"Rphi {st['R_phi']:.15f} R2 {st['R2']:.15f} RJ {st['R_J']:.15f} Rfull {st['R_full']:.15f} "
          f"Z {st['Z']:.15f} H-L {math.log(st['Z']):.15f} bad {st_rec['hitting_bad']} "
          f"(adddiff {st_rec['additive_max_abs_diff']:.2e}, refdiff "
          f"{st_rec['scalar_ref_trie_max_abs_diff']}) wall {time.time()-T0:.1f}s", flush=True)
    assert ok
    return st_rec


results = {}

# 1. n15new baseline
st15 = eval_product("n15new", ["n15new"], 15, brute=True, ref_trie=True, expect_rank=5, expect_D=539)
assert st15["pivots"] == [0, 1, 2, 4, 5]
results["n15new"] = st15
record("n15new.baseline", (
    st15["rank"] == 5 and st15["D_size"] == 539 and st15["hitting_bad"] == 0
    and st15["hitting_nonzero_total"] == 16806
    and abs(st15["R_phi"] - 0.7019461729036891) < 1e-12
    and abs(st15["R2"] - 0.429171462758733) < 1e-12
    and abs(st15["R_J"] - 0.31821269425234) < 1e-12
    and abs(st15["R_full"] - (-0.18767988723644)) < 1e-12
), {k: st15[k] for k in ["rank", "pivots", "D_size", "Z", "Ea", "target", "R_phi", "R2", "R_J", "R_full", "HminusL", "hitting_bad", "hitting_nonzero_total", "additive_max_abs_diff", "scalar_ref_trie_max_abs_diff"]})

# 2. n18new = n15new (+) line
st18new = eval_product("n18new", ["n15new", "line"], 18, brute=True, ref_trie=True, expect_rank=6, expect_D=1617)
results["n18new"] = st18new
record("n18new.new_record", (
    st18new["rank"] == 6 and st18new["D_size"] == 1617 and st18new["hitting_bad"] == 0
    and st18new["hitting_nonzero_total"] == 117648
    and st18new["additive_max_abs_diff"] < 1e-12
    and abs(st18new["R_phi"] - 0.8544368358573396) < 1e-12
    and abs(st18new["R2"] - 0.510422673847386) < 1e-12
    and abs(st18new["R_J"] - 0.399463905340992) < 1e-12
    and abs(st18new["R_full"] - (-0.106428676147787)) < 1e-12
    and abs(st18new["HminusL"] - 1.764207812222712) < 1e-12
), {"n18new": {k: st18new[k] for k in ["rank", "pivots", "D_size", "Z", "Ea", "target", "R_phi", "R2", "R_J", "R_full", "HminusL", "hitting_bad", "hitting_nonzero_total", "additive_prediction", "additive_max_abs_diff", "scalar_ref_trie_max_abs_diff"]},
    "old_n18_record_Rphi": 0.8559356846309742,
    "improvement_Rphi": 0.8559356846309742 - st18new["R_phi"]})

# old references (recompute exact)
st18old = eval_product("n18old_D153xorK6min", ["n12D153", "n6min"], 18, brute=True, ref_trie=True, expect_rank=6, expect_D=1683)
results["n18old_D153xorK6min"] = st18old
st21old = eval_product("n21old_D153xorC1", ["n12D153", "n9C1"], 21, brute=True, ref_trie=False, expect_rank=7, expect_D=6273)
results["n21old_D153xorC1"] = st21old
st24old = eval_product("n24old_D153sq", ["n12D153", "n12D153"], 24, brute=True, ref_trie=False, expect_rank=8, expect_D=23409)
results["n24old_D153sq"] = st24old

# register n18new as a product factor for n18new^2 (length 36)
D18n, wt18n, n18n = product_D(["n15new", "line"])
assert n18n == 18 and len(D18n) == 1617
fD["n18new"] = (D18n, wt18n)
factors["n18new"] = {k: st18new[k] for k in ["Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full"]}
factors["n18new"]["K"] = block([factors["n15new"]["K"], factors["line"]["K"]])

# 3. n21 additive combos
st21a = eval_product("n21_n15new_xor_n6min", ["n15new", "n6min"], 21, brute=True, ref_trie=True, expect_rank=7, expect_D=5929)
results["n21_n15new_xor_n6min"] = st21a
st21b = eval_product("n21_n18new_xor_line", ["n18new", "line"], 21, brute=True, ref_trie=True, expect_rank=7, expect_D=4851)
results["n21_n18new_xor_line"] = st21b

# 4. n24 additive combos
st24a = eval_product("n24_n18new_xor_n6min", ["n18new", "n6min"], 24, brute=True, ref_trie=False, expect_rank=8, expect_D=17787)
results["n24_n18new_xor_n6min"] = st24a
st24b = eval_product("n24_n15new_xor_n9C1", ["n15new", "n9C1"], 24, brute=True, ref_trie=False, expect_rank=8, expect_D=22099)
results["n24_n15new_xor_n9C1"] = st24b

# 5. n36 = n18new (x) n18new (brief labels this 'n18new^2' under n24; actual length 36)
st36 = eval_product("n36_n18new_sq", ["n18new", "n18new"], 36, brute=False, ref_trie=False, expect_rank=12, expect_D=1617 * 1617)
results["n36_n18new_sq"] = st36

# comparisons
w1_old = results["n18old_D153xorK6min"]
r18_old = w1_old["R_phi"]
r21_old = st21old["R_phi"]
r24_old = st24old["R_phi"]
cmp = {
    "n18": {
        "old_D153xorK6min_Rphi": r18_old, "new_n18new_Rphi": st18new["R_phi"],
        "improvement": r18_old - st18new["R_phi"], "new_beats_old": st18new["R_phi"] < r18_old,
        "brief_old_record": 0.8559356846309742,
    },
    "n21": {
        "old_D153xorC1_Rphi": r21_old,
        "new_n15new_xor_n6min_Rphi": st21a["R_phi"],
        "new_n18new_xor_line_Rphi": st21b["R_phi"],
        "best_new": min(st21a["R_phi"], st21b["R_phi"]),
        "any_new_beats_old": min(st21a["R_phi"], st21b["R_phi"]) < r21_old,
        "brief_old_record": 0.9887710714387481,
    },
    "n24": {
        "old_D153sq_Rphi": r24_old,
        "new_n18new_xor_n6min_Rphi": st24a["R_phi"],
        "new_n15new_xor_n9C1_Rphi": st24b["R_phi"],
        "best_new": min(st24a["R_phi"], st24b["R_phi"]),
        "any_new_beats_old": min(st24a["R_phi"], st24b["R_phi"]) < r24_old,
        "best_overall": "D153sq" if r24_old <= min(st24a["R_phi"], st24b["R_phi"]) else "new",
        "brief_old_record": 1.1181765605792,
    },
    "n36_note": {
        "label": "n18new^2", "actual_length": 36, "rank": st36["rank"], "D": st36["D_size"],
        "R_phi": st36["R_phi"], "R2": st36["R2"], "R_J": st36["R_J"], "R_full": st36["R_full"],
        "HminusL": st36["HminusL"], "hitting_method": "structural (block-diagonal)",
        "note": "brief listed n18new^2 under 'n24 options' with rank12,D1617^2,Rphi~1.70887; these match length 36 (=2*18), not 24: 0.8544368358573396*2=1.7088736717146792, D=1617^2=2614689. Flagged, not an n24 candidate.",
    },
}
record("comparisons", (
    cmp["n18"]["new_beats_old"] and (not cmp["n21"]["any_new_beats_old"]) and (not cmp["n24"]["any_new_beats_old"])
), cmp)

out = {
    "task": "Phase66 c7-e-w1 tensor products",
    "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "constants": {"u1": u1, "ln1u": ln1u, "theta": 7 / (1 + 2 * u1)},
    "factor_definitions": {nm: {"K": rref(K)[0], "pivots": rref(K)[1], "rank": len(rref(K)[0])} for nm, K in FACTOR_DEFS.items()},
    "factors": factors,
    "products": results,
    "comparisons": cmp,
    "checks": CHECKS,
    "wall_seconds": time.time() - T0,
}
with open(OUTDIR / "01_phase66_w1_products.json", "w", encoding="utf-8") as f:
    json.dump(clean(out), f, indent=2)
with open(OUTDIR / "01_phase66_w1.log", "w", encoding="utf-8") as f:
    f.write(f"c7-e-w1 PHASE66 PASS={out['status']} wall={out['wall_seconds']:.2f}s\n")
    for c in CHECKS:
        f.write(f"\n[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n")
        f.write(json.dumps(clean(c["detail"]), indent=2)[:12000] + "\n")
print("PASS", len(CHECKS), "wall", time.time() - T0)
