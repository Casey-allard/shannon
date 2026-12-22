#!/usr/bin/env python3
r"""Phase 70 / Pod E / c7-e-w1: exact tensor products from n18 D2069.

Constructs via block_diag:
  K21 = K18(D2069) (+) K_line(1,2,3)   rank 7, D = 2069*3  = 6207
  K24 = K18(D2069) (+) K6min           rank 8, D = 2069*11 = 22759
and verifies, on the exact full product-D trie (not an additive shortcut):
  D size, rank, pivots, kernel membership, Cartesian exactness,
  R_phi, R2, R_J, R_full, Ea, target, C_full, Z, H-L,
  additivity vs independently evaluated factor stats (including EC/EL/EP),
  brute-force hitting over every nonzero rowspace coefficient
  (7^7-1 = 823542 and 7^8-1 = 5764800), plus the block-diagonal structural argument.

Factors are re-derived independently from the brief's canonical RREF rows by
exact free-variable enumeration of ker(K) cap {-1,0,1}^n (every in-kernel
{0,1,-1} vector is determined uniquely by its free coordinates over F7).

It also recomputes, in the same harness, the incumbent/old records:
  old n21 record (Phase68 w1) = n15(D563) (+) K6min     rank 7, D 6193
  old n24 record (Phase68 w1) = n15(D563) (+) n9(C1)    rank 8, D 23083
  old absolute n21            = n12(D153) (+) n9(C1)    rank 7, D 6273
  old absolute n24            = n12(D153) (+) n12(D153) rank 8, D 23409
and reports exact improvements/tradeoffs.

Reuses Phase68 w1 tensor evaluator (see tensor_lib.py provenance).
"""
from __future__ import annotations
import json
import math
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import tensor_lib as TL  # noqa: E402

u1, ln1u = TL.u1, TL.ln1u
CHECKS = []
T0 = time.time()


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": TL.clean(detail)})
    print(f"[{'PASS' if ok else 'FAIL'}] {cid}", flush=True)


# ---------------------------------- factors ---------------------------------
# n18 final D2069 (Phase69 w2 final; canonical RREF identity rows, pivots
# [0,1,2,3,5,9], D2069, hitting bad 0/117648).
K18 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
# block n3: line L=(1,2,3), rank1, D3
K_LINE = [[1, 2, 3]]
# block n6: K6 R_phi-min, rank2, D11
K6MIN = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
# incumbents (Phase68 w1 factor definitions, unchanged)
K15 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
K9 = [
    [1, 0, 4, 3, 5, 1, 0, 6, 0],
    [0, 1, 2, 0, 0, 4, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
]
K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]

BRIEF_FACTORS = {
    "n18_D2069": {
        "rank": 6, "pivots": [0, 1, 2, 3, 5, 9], "D": 2069, "nonzero_total": 117648,
        "stats": {
            "R_phi": 0.8201487036600299, "R2": 0.5210083565049737,
            "R_J": 0.3715502260715797, "R_full": -0.3661345472349429,
            "HminusL": 1.764207812222712, "Ea": 6.359843424194515,
            "target": 3.7450739710074648, "Z": 5.836946568352741,
            "C_full": 0.03408358381113028,
        },
    },
    "line_123": {
        "rank": 1, "pivots": [0], "D": 3, "nonzero_total": 6,
        "stats": {
            "R_phi": 0.1524906629536505, "R2": 0.08125121108865302,
            "R_J": 0.08125121108865302, "R_full": 0.08125121108865302,
            "HminusL": 0.2940346353704522, "Z": 1.341830377654359,
        },
    },
    "K6min": {
        "rank": 2, "pivots": [0, 1], "D": 11, "nonzero_total": 48,
        "stats": {
            "R_phi": 0.29684740434135826, "R2": 0.17195478994956326,
            "R_J": 0.14589101945006488, "R_full": 0.04817111107854677,
            "HminusL": 0.5880692707409045, "Z": 1.8005087623960396,
        },
    },
    # --- incumbent factors (values from Phase68 w1 verified outputs) ---
    "n15_D563": {
        "rank": 5, "pivots": [0, 1, 2, 5, 9], "D": 563, "nonzero_total": 16806,
        "stats": {
            "R_phi": 0.6874849560509868, "R2": 0.42503544806441464,
            "R_J": 0.30796384157479, "R_full": -0.2749749750577495,
            "HminusL": 1.4701731768522612, "Ea": 5.228641366336081,
            "target": 3.0789513795739736, "C_full": 0.0605687373390242,
            "Z": 4.349988393135243,
        },
    },
    "n9_C1": {
        "rank": 3, "pivots": [0, 1, 6], "D": 41, "nonzero_total": 342,
        "stats": {
            "R_phi": 0.42968279114913055, "R2": 0.2614514876514813,
            "R_J": 0.20262957313767127, "R_full": -0.047144442520557384,
            "HminusL": 0.8821039061113567, "Z": 2.4159773526158603,
        },
    },
    "n12_D153": {
        "rank": 4, "pivots": [0, 1, 2, 3], "D": 153, "nonzero_total": 2400,
        "stats": {
            "R_phi": 0.5590882802896195, "R2": 0.3340663669789712,
            "R_J": 0.2517945674526372, "R_full": -0.1444046802902026,
            "HminusL": 1.1761385414818089, "Ea": 4.029036883450887,
            "target": 2.372549157898806, "C_full": 0.10772813676838937,
            "Z": 3.241831803464918,
        },
    },
}
FACTOR_KEYS = {
    "n18_D2069": K18, "line_123": K_LINE, "K6min": K6MIN,
    "n15_D563": K15, "n9_C1": K9, "n12_D153": K12,
}

STAT_KEYS = ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z"]
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "Ea", "target"]


def rref_kernel_exact(K):
    """Exact enumeration of {d in {-1,0,1}^n : K d = 0 mod 7}.

    Over F7, RREF expresses every pivot coordinate uniquely as a linear
    combination of the free coordinates.  Enumerating all 3^(#free) tuples
    in {-1,0,1}^(#free) and retaining those whose induced pivot coordinates
    are all in {0,1,-1} (i.e. 0,1,6 mod 7) yields the entire kernel cap box,
    with no duplicates and no omissions.
    """
    R, piv = TL.rref(K)
    rk = len(R)
    n = len(R[0])
    free = [c for c in range(n) if c not in piv]
    F = len(free)
    total = 3 ** F
    A = np.array(R, dtype=np.int16 if False else np.int64)
    rows = []
    chunk = 500000
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        Xf = np.empty((en - st, F), dtype=np.int64)
        t = idx.copy()
        for j in range(F):
            Xf[:, j] = (t % 3) - 1
            t //= 3
        # pivot values mod 7: x[piv[i]] = - sum_j R[i, free[j]] * Xf[j]
        coef = A[:, free].astype(np.int64)  # (rk, F)
        pv = (-(Xf @ coef.T)) % 7  # (m, rk)
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if not ok.any():
            continue
        X = np.zeros((int(ok.sum()), n), dtype=np.int8)
        pv_ok = pv[ok]
        pv_signed = np.where(pv_ok == 6, -1, pv_ok).astype(np.int8)
        for i, c in enumerate(piv):
            X[:, c] = pv_signed[:, i]
        X[:, free] = Xf[ok].astype(np.int8)
        rows.append(X)
    D = np.vstack(rows) if rows else np.zeros((0, n), dtype=np.int8)
    return D, R, piv


# verify factor enumerator against the Phase68 direct 3^n enumeration
D_check = TL.kernel_D(K6MIN)
D_new, _, _ = rref_kernel_exact(K6MIN)
assert set(map(tuple, D_check.tolist())) == set(map(tuple, D_new.tolist()))

factors = {}
fD = {}
for nm, Kraw in FACTOR_KEYS.items():
    K = [[int(x) % 7 for x in r] for r in Kraw]
    R, piv = TL.rref(K)
    n = len(K[0])
    assert R == K, f"{nm} not in RREF"
    D, R2, piv2 = rref_kernel_exact(K)
    assert R2 == R and piv2 == piv
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    uniq = len(set(map(tuple, D.tolist())))
    Km = np.array(K, dtype=np.int16)
    membership_ok = bool(np.all((D.astype(np.int16) @ Km.T) % 7 == 0))
    entries_ok = bool(np.all(np.isin(D, [-1, 0, 1])))
    st_np = TL.trie_stats_np(D, wt, n)
    st_ref = TL.trie_stats_ref(D, wt, n)
    st_np["HminusL"] = math.log(st_np["Z"])
    st_ref["HminusL"] = math.log(st_ref["Z"])
    trie_diff = max(abs(st_np[k] - st_ref[k]) for k in STAT_KEYS + ["HminusL"])
    hc = TL.brute_hitcheck(K)
    brief = BRIEF_FACTORS[nm]
    brief_diffs = {}
    for k, v in brief.get("stats", {}).items():
        brief_diffs[k] = float(abs(st_np[k] - v))
    fac_rec = {
        "K": K, "n": n, "rank": len(R), "pivots": piv,
        "free_columns": [c for c in range(n) if c not in piv],
        "D": int(len(D)), "D_unique": int(uniq),
        "D_equals_brief_D": bool(len(D) == brief["D"] and uniq == brief["D"]),
        "kernel_membership_all_zero": membership_ok,
        "entries_in_minus1_0_1": entries_ok,
        "hit": hc,
        "stats": {k: st_np[k] for k in STAT_KEYS + ["HminusL", "EC", "EL", "EP"]},
        "stats_scalar_ref": {k: st_ref[k] for k in STAT_KEYS + ["HminusL"]},
        "trie_np_vs_scalar_max_abs_diff": float(trie_diff),
        "brief_expected": brief,
        "brief_abs_diffs": brief_diffs,
        "brief_max_abs_diff": float(max(brief_diffs.values())) if brief_diffs else None,
    }
    factors[nm] = fac_rec
    fD[nm] = (D, wt)
    print(f"FACTOR {nm}: rank {len(R)} piv {piv} D {len(D)} unique {uniq} "
          f"Rphi {st_np['R_phi']:.16f} R2 {st_np['R2']:.16f} RJ {st_np['R_J']:.16f} "
          f"Rfull {st_np['R_full']:.16f} H-L {st_np['HminusL']:.16f} "
          f"bad {hc['bad']}/{hc['nonzero_total']} refdiff {trie_diff:.2e} "
          f"briefdiff {max(brief_diffs.values()):.2e} t={time.time()-T0:.1f}s", flush=True)

ok_n18 = (factors["n18_D2069"]["rank"] == 6
          and factors["n18_D2069"]["pivots"] == [0, 1, 2, 3, 5, 9]
          and factors["n18_D2069"]["D"] == 2069
          and factors["n18_D2069"]["D_unique"] == 2069
          and factors["n18_D2069"]["kernel_membership_all_zero"]
          and factors["n18_D2069"]["hit"]["bad"] == 0
          and factors["n18_D2069"]["hit"]["nonzero_total"] == 117648
          and factors["n18_D2069"]["hit"]["hit"] == 117648
          and factors["n18_D2069"]["brief_max_abs_diff"] < 1e-12
          and factors["n18_D2069"]["trie_np_vs_scalar_max_abs_diff"] < 1e-11)
record("factor.n18_D2069", ok_n18,
       {k: factors["n18_D2069"][k] for k in
        ["rank", "pivots", "D", "D_unique", "hit", "brief_abs_diffs",
         "trie_np_vs_scalar_max_abs_diff"]})
ok_line = (factors["line_123"]["rank"] == 1 and factors["line_123"]["pivots"] == [0]
           and factors["line_123"]["D"] == 3 and factors["line_123"]["D_unique"] == 3
           and factors["line_123"]["hit"]["bad"] == 0
           and factors["line_123"]["hit"]["nonzero_total"] == 6
           and factors["line_123"]["brief_max_abs_diff"] < 1e-12
           and factors["line_123"]["trie_np_vs_scalar_max_abs_diff"] < 1e-12)
record("factor.line_123", ok_line,
       {k: factors["line_123"][k] for k in
        ["rank", "pivots", "D", "D_unique", "hit", "brief_abs_diffs",
         "trie_np_vs_scalar_max_abs_diff"]})
ok_k6 = (factors["K6min"]["rank"] == 2 and factors["K6min"]["pivots"] == [0, 1]
         and factors["K6min"]["D"] == 11 and factors["K6min"]["hit"]["bad"] == 0
         and factors["K6min"]["hit"]["nonzero_total"] == 48
         and factors["K6min"]["brief_max_abs_diff"] < 1e-12
         and factors["K6min"]["trie_np_vs_scalar_max_abs_diff"] < 1e-12)
record("factor.K6min", ok_k6,
       {k: factors["K6min"][k] for k in
        ["rank", "pivots", "D", "D_unique", "hit", "brief_abs_diffs",
         "trie_np_vs_scalar_max_abs_diff"]})
for nm, exp_rank, exp_D, exp_nonzero in [
    ("n15_D563", 5, 563, 16806),
    ("n9_C1", 3, 41, 342),
    ("n12_D153", 4, 153, 2400),
]:
    ok = (factors[nm]["rank"] == exp_rank and factors[nm]["D"] == exp_D
          and factors[nm]["D_unique"] == exp_D
          and factors[nm]["kernel_membership_all_zero"]
          and factors[nm]["hit"]["bad"] == 0
          and factors[nm]["hit"]["nonzero_total"] == exp_nonzero
          and factors[nm]["brief_max_abs_diff"] < 1e-11
          and factors[nm]["trie_np_vs_scalar_max_abs_diff"] < 1e-11)
    record(f"factor.{nm}_incumbent", ok,
           {k: factors[nm][k] for k in
            ["rank", "pivots", "D", "D_unique", "hit", "brief_abs_diffs",
             "trie_np_vs_scalar_max_abs_diff"]})


# ---------------------------------- products ---------------------------------
def build_product_D(fnames):
    D, wt = fD[fnames[0]]
    D = D.copy()
    wt = wt.copy()
    for nm in fnames[1:]:
        D2, wt2 = fD[nm]
        D = np.hstack([np.repeat(D, len(D2), axis=0), np.tile(D2, (len(D), 1))])
        wt = np.add.outer(wt, wt2).ravel()
    return D, wt


def eval_product(name, fnames, expect_rank, expect_D, expect_nonzero_total,
                 expect_brief=None, ref_trie=True):
    K = TL.block_diag([factors[nm]["K"] for nm in fnames])
    R, piv = TL.rref(K)
    rank = len(R)
    n = len(K[0])
    rref_equals_K = (R == K)
    D, wt = build_product_D(fnames)
    D = np.asarray(D, dtype=np.int8)
    wt = wt.astype(np.int64)
    Km = np.array(K, dtype=np.int16)
    membership_ok = bool(np.all((D.astype(np.int16) @ Km.T) % 7 == 0))
    entries_ok = bool(np.all(np.isin(D, [-1, 0, 1])))
    uniq = len(set(map(tuple, D.tolist())))
    if len(fnames) == 2:
        d1, d2 = fD[fnames[0]][0], fD[fnames[1]][0]
        cart = set()
        for a in map(tuple, d1.tolist()):
            for b in map(tuple, d2.tolist()):
                cart.add(a + b)
        cart_exact = (cart == set(map(tuple, D.tolist())))
    else:
        cart_exact = None

    st = TL.trie_stats_np(D, wt, n)
    st["HminusL"] = math.log(st["Z"])
    st_ref = TL.trie_stats_ref(D, wt, n) if ref_trie else None
    if st_ref is not None:
        st_ref["HminusL"] = math.log(st_ref["Z"])
        ref_diff = {k: float(abs(st[k] - st_ref[k])) for k in STAT_KEYS + ["HminusL"]}
        ref_max = max(ref_diff.values())
    else:
        ref_diff = None
        ref_max = None

    pred = {"Z": 1.0, "C_full": 1.0}
    for k in ADD_KEYS:
        pred[k] = 0.0
    pred["HminusL"] = 0.0
    for nm in fnames:
        fs = factors[nm]["stats"]
        pred["Z"] *= fs["Z"]
        pred["C_full"] *= fs["C_full"]
        pred["HminusL"] += fs["HminusL"]
        for k in ADD_KEYS:
            pred[k] += fs[k]
    add_diff = {k: float(abs(st[k] - pred[k])) for k in STAT_KEYS + ["HminusL"]}
    add_max = max(add_diff.values())
    eccat = {"EC": [], "EL": [], "EP": []}
    for nm in fnames:
        for k in eccat:
            eccat[k].extend(factors[nm]["stats"][k])
    coord_diff = {k: float(np.max(np.abs(np.asarray(st[k]) - np.asarray(eccat[k]))))
                  for k in eccat}

    hc = TL.brute_hitcheck(K)
    structural = {
        "argument": "K=block_diag(K1,K2): every nonzero (x,y) in rowspace has x!=0 or y!=0; "
                    "each factor rowspace is hitting (brute bad=0); disjoint coordinate supports "
                    "=> x's hit coordinates persist in (x,y)",
        "factor_hitting_bad": {nm: factors[nm]["hit"]["bad"] for nm in fnames},
        "applies": all(factors[nm]["hit"]["bad"] == 0 for nm in fnames),
    }

    brief_cmp = {}
    if expect_brief:
        brief_cmp = {k: float(abs(st[k] - v)) for k, v in expect_brief.items()}

    rec = {
        "name": name, "factors": fnames, "length": n, "rank": rank, "pivots": piv,
        "rref_equals_K": bool(rref_equals_K),
        "K_rows": K,
        "D": int(len(D)), "D_expected_product": int(np.prod([factors[nm]["D"] for nm in fnames])),
        "D_unique": int(uniq),
        "D_cartesian_exact": bool(cart_exact) if cart_exact is not None else None,
        "kernel_membership_all_zero": membership_ok,
        "entries_in_minus1_0_1": entries_ok,
        "stats": {k: st[k] for k in STAT_KEYS + ["HminusL", "EC", "EL", "EP"]},
        "stats_scalar_ref": ({k: st_ref[k] for k in STAT_KEYS + ["HminusL"]} if st_ref else None),
        "trie_np_vs_scalar_max_abs_diff": ref_max,
        "trie_np_vs_scalar_diffs": ref_diff,
        "additive_prediction": pred,
        "additive_diffs": add_diff,
        "additive_max_abs_diff": float(add_max),
        "coord_concat_max_abs_diff": coord_diff,
        "hitting_brute": hc,
        "hitting_structural": structural,
        "brief_predicted": expect_brief,
        "brief_abs_diffs": brief_cmp,
        "brief_max_abs_diff": (max(brief_cmp.values()) if brief_cmp else None),
    }
    print(f"PRODUCT {name}: len {n} factors {fnames} rank {rank} piv {piv} D {len(D)} "
          f"unique {uniq} Rphi {st['R_phi']:.16f} R2 {st['R2']:.16f} RJ {st['R_J']:.16f} "
          f"Rfull {st['R_full']:.16f} H-L {st['HminusL']:.16f} Z {st['Z']:.16f} "
          f"Ea {st['Ea']:.16f} target {st['target']:.16f} Cfull {st['C_full']:.16f} "
          f"bad {hc['bad']}/{hc['nonzero_total']} hit {hc['hit']} "
          f"refdiff {ref_max} adddiff {add_max:.2e} coorddiff {max(coord_diff.values()):.2e} "
          f"briefdiff {rec['brief_max_abs_diff']} t={time.time()-T0:.1f}s", flush=True)
    return rec


# brief-predicted new product stats (Phase70 brief additive predictions)
N21_NEW_BRIEF = {
    "R_phi": 0.9726393666136804, "R2": 0.6022595675936267,
    "R_J": 0.4528014371602317, "R_full": -0.2848833361462899,
    "HminusL": 2.058242447593164,
}
N24_NEW_BRIEF = {
    "R_phi": 1.1169961080013882, "R2": 0.692963146454537,
    "R_J": 0.5174412455216446, "R_full": -0.3179634361563961,
    "HminusL": 2.3522770829636165,
}
# old records (Phase68 w1 computed values; brief decimals)
OLD_N21_RECORD = 0.9843323603923544
OLD_N24_RECORD = 1.1171677472001766
OLD_N21_ABS = 0.9887710714387712
OLD_N24_ABS = 1.1181765605792942
OLD_N21_BRIEF = 0.9887710714387481
OLD_N24_BRIEF = 1.1181765605792

results = {}
st21 = eval_product("n21_n18_D2069_oplus_line", ["n18_D2069", "line_123"],
                    expect_rank=7, expect_D=6207, expect_nonzero_total=823542,
                    expect_brief=N21_NEW_BRIEF, ref_trie=True)
results["n21_new"] = st21
st24 = eval_product("n24_n18_D2069_oplus_K6min", ["n18_D2069", "K6min"],
                    expect_rank=8, expect_D=22759, expect_nonzero_total=5764800,
                    expect_brief=N24_NEW_BRIEF, ref_trie=True)
results["n24_new"] = st24
st21old = eval_product("n21_old_record_n15_D563_oplus_K6min", ["n15_D563", "K6min"],
                       expect_rank=7, expect_D=6193, expect_nonzero_total=823542,
                       ref_trie=True)
results["n21_old_record"] = st21old
st24old = eval_product("n24_old_record_n15_D563_oplus_n9_C1", ["n15_D563", "n9_C1"],
                       expect_rank=8, expect_D=23083, expect_nonzero_total=5764800,
                       ref_trie=True)
results["n24_old_record"] = st24old
st21abs = eval_product("n21_old_absolute_D153_oplus_n9_C1", ["n12_D153", "n9_C1"],
                       expect_rank=7, expect_D=6273, expect_nonzero_total=823542,
                       ref_trie=True)
results["n21_old_absolute"] = st21abs
st24abs = eval_product("n24_old_absolute_D153_oplus_D153", ["n12_D153", "n12_D153"],
                       expect_rank=8, expect_D=23409, expect_nonzero_total=5764800,
                       ref_trie=True)
results["n24_old_absolute"] = st24abs

# verify old-record reproductions against Phase68 w1 values
old_repro = {
    "n21_old_record_recomputed_R_phi": st21old["stats"]["R_phi"],
    "n21_old_record_brief": OLD_N21_RECORD,
    "n21_old_record_abs_diff": abs(st21old["stats"]["R_phi"] - OLD_N21_RECORD),
    "n24_old_record_recomputed_R_phi": st24old["stats"]["R_phi"],
    "n24_old_record_brief": OLD_N24_RECORD,
    "n24_old_record_abs_diff": abs(st24old["stats"]["R_phi"] - OLD_N24_RECORD),
    "n21_old_absolute_recomputed_R_phi": st21abs["stats"]["R_phi"],
    "n21_old_absolute_brief": OLD_N21_ABS,
    "n21_old_absolute_abs_diff": abs(st21abs["stats"]["R_phi"] - OLD_N21_ABS),
    "n21_old_absolute_vs_brief_abs_diff": abs(st21abs["stats"]["R_phi"] - OLD_N21_BRIEF),
    "n24_old_absolute_recomputed_R_phi": st24abs["stats"]["R_phi"],
    "n24_old_absolute_brief": OLD_N24_ABS,
    "n24_old_absolute_abs_diff": abs(st24abs["stats"]["R_phi"] - OLD_N24_ABS),
    "n24_old_absolute_vs_brief_abs_diff": abs(st24abs["stats"]["R_phi"] - OLD_N24_BRIEF),
}
record("old_records.reproduce", (
    old_repro["n21_old_record_abs_diff"] < 1e-12
    and old_repro["n24_old_record_abs_diff"] < 1e-12
    and old_repro["n21_old_absolute_abs_diff"] < 1e-12
    and old_repro["n24_old_absolute_abs_diff"] < 1e-12
), old_repro)


def product_checks(rec, expect_rank, expect_D, expect_nonzero_total, name):
    hc = rec["hitting_brute"]
    ok_struct = (rec["rank"] == expect_rank and rec["length"] == len(rec["K_rows"][0])
                 and rec["rref_equals_K"] and rec["D"] == expect_D and rec["D_unique"] == expect_D
                 and rec["D_expected_product"] == expect_D and rec["D_cartesian_exact"] is True
                 and rec["kernel_membership_all_zero"] and rec["entries_in_minus1_0_1"]
                 and rec["trie_np_vs_scalar_max_abs_diff"] is not None
                 and rec["trie_np_vs_scalar_max_abs_diff"] < 1e-11)
    record(f"product.{name}.structure_D_rank", ok_struct,
           {k: rec[k] for k in
            ["length", "rank", "pivots", "D", "D_unique", "D_cartesian_exact",
             "kernel_membership_all_zero", "trie_np_vs_scalar_max_abs_diff"]})
    ok_hit = (hc["rank"] == expect_rank and hc["nonzero_total"] == expect_nonzero_total
              and hc["bad"] == 0 and hc["all_hit"] and hc["hit"] == expect_nonzero_total
              and rec["hitting_structural"]["applies"])
    record(f"product.{name}.hitting_brute_all_{expect_nonzero_total}", ok_hit,
           {"brute": hc, "structural": rec["hitting_structural"]})
    ok_add = (rec["additive_max_abs_diff"] < 1e-11
              and max(rec["coord_concat_max_abs_diff"].values()) < 1e-11)
    record(f"product.{name}.additivity", ok_add,
           {"additive_diffs": rec["additive_diffs"],
            "coord_concat_max_abs_diff": rec["coord_concat_max_abs_diff"],
            "additive_prediction": rec["additive_prediction"]})
    if rec["brief_predicted"]:
        ok_brief = rec["brief_max_abs_diff"] < 1e-12
        record(f"product.{name}.brief_predicted", ok_brief,
               {"brief_abs_diffs": rec["brief_abs_diffs"]})


product_checks(st21, 7, 6207, 823542, "n21_new")
product_checks(st24, 8, 22759, 5764800, "n24_new")
product_checks(st21old, 7, 6193, 823542, "n21_old_record")
product_checks(st24old, 8, 23083, 5764800, "n24_old_record")
product_checks(st21abs, 7, 6273, 823542, "n21_old_absolute")
product_checks(st24abs, 8, 23409, 5764800, "n24_old_absolute")

new21 = st21["stats"]["R_phi"]
new24 = st24["stats"]["R_phi"]
old21 = st21old["stats"]["R_phi"]
old24 = st24old["stats"]["R_phi"]
OTHER = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]
improvements = {}
for tag, new_rec, old_rec, old_abs, old_abs_name in [
    ("n21", st21, st21old, st21abs, "n21_old_absolute_D153_oplus_n9_C1"),
    ("n24", st24, st24old, st24abs, "n24_old_absolute_D153_oplus_D153"),
]:
    ns, os_ = new_rec["stats"], old_rec["stats"]
    improvements[tag] = {
        "new_R_phi": ns["R_phi"],
        "old_record_R_phi": os_["R_phi"],
        "improvement_vs_old_record": os_["R_phi"] - ns["R_phi"],
        "new_beats_old_record": bool(ns["R_phi"] < os_["R_phi"]),
        "old_absolute_R_phi": old_abs["stats"]["R_phi"],
        "improvement_vs_old_absolute": old_abs["stats"]["R_phi"] - ns["R_phi"],
        "brief_predicted_new_R_phi": (N21_NEW_BRIEF if tag == "n21" else N24_NEW_BRIEF)["R_phi"],
        "abs_diff_new_vs_brief_prediction":
            abs(ns["R_phi"] - (N21_NEW_BRIEF if tag == "n21" else N24_NEW_BRIEF)["R_phi"]),
        "other_stats_new": {k: ns[k] for k in OTHER},
        "other_stats_old_record": {k: os_[k] for k in OTHER},
        "other_stats_old_absolute": {k: old_abs["stats"][k] for k in OTHER},
        "delta_new_minus_old_record": {k: ns[k] - os_[k] for k in OTHER},
        "delta_new_minus_old_absolute": {k: ns[k] - old_abs["stats"][k] for k in OTHER},
    }
record("improvements.n21_n24", (
    improvements["n21"]["new_beats_old_record"] and improvements["n24"]["new_beats_old_record"]
    and improvements["n21"]["abs_diff_new_vs_brief_prediction"] < 1e-12
    and improvements["n24"]["abs_diff_new_vs_brief_prediction"] < 1e-12
), improvements)

out = {
    "task": "Phase70 c7-e-w1: n21=n18(D2069) (+) line and n24=n18(D2069) (+) K6min exact tensor products",
    "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "constants": {"u1": u1, "ln1u": ln1u, "theta": TL.theta},
    "factor_definitions": FACTOR_KEYS,
    "factors": factors,
    "products": results,
    "old_record_reproduction": old_repro,
    "improvements": improvements,
    "checks": CHECKS,
    "wall_seconds": time.time() - T0,
}
with open(OUTDIR / "01_phase70_w1_products.json", "w", encoding="utf-8") as f:
    json.dump(TL.clean(out), f, indent=2)
with open(OUTDIR / "01_console.log", "w", encoding="utf-8") as f:
    f.write(f"c7-e-w1 PHASE70 status={out['status']} wall={out['wall_seconds']:.2f}s\n")
    for c in CHECKS:
        f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n")
print("STATUS", out["status"], "checks", len(CHECKS), "wall", round(out["wall_seconds"], 2),
      flush=True)
if out["status"] != "PASS":
    raise SystemExit(1)
