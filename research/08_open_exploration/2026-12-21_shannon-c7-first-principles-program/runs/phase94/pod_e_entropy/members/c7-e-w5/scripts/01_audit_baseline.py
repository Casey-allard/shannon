#!/usr/bin/env python3
"""Phase 94 c7-e-w5: independent full PTC audit of the n30 K30 baseline
(K30 = blockdiag(K21_D7721, K9_KORDER_D47), pinned in PHASE94_BRIEF).

Checks (own implementation in audit_lib.py + p94_lib.py; no peer code):
  * pinned rows shape/entries; K30 == blockdiag(K21 rows, K9 rows);
  * exact F7 RREF/rank/pivots: rank 10, RREF == K30, piv
    [0,1,2,3,4,7,11,21,23,25];
  * n9 factor: RREF rank3 piv [0,2,4], exhaustive hitting bad 0/342 two
    methods, D=47 by direct 3^9 box scan + MITM splits + syndrome DP all
    set-equal, float trie, Decimal180 trie;
  * n21 factor: RREF rank7 piv [0,1,2,3,4,7,11], exhaustive hitting bad
    0/823542 two methods, D=7721 by three MITM splits set-equal, D valid,
    float trie, Decimal180 trie;
  * n30 hitting: FULL brute over all 7^10-1=282,475,248 nonzero coefficient
    words against K30 (vectorized base-7 digits), flag bad_nonzero == 0;
    independent full factor-decomposition enumeration (F7^7 x F7^3 outer OR
    of factor hit masks) also bad nonzeros 0;
  * D30: exact Cartesian product D21 x D9 (362,887 rows) materialized in
    full, syndrome-zero/box/unique/zero-row checked against K30, weight
    histogram = convolution, lex digest == pinned b804b2de...; independent
    full-K30 MITM (split 15/15) built without assuming block structure,
    set-equal to the Cartesian product, same digest;
  * float64 trie over all 362,887 rows + independent pure-Python dict trie,
    compared with additive/multiplicative Decimal predictions of factors;
  * additive Decimal180 predictions from independently audited factor
    Decimal180 tries: all metrics compared with the pinned brief prefixes;
    R_phi / R2 positivity; lnZ and R_full identities; record equality;
  * interleaving invariance: order-preserving interleavings of the two
    factor coordinate blocks + swapped block order, full float trie each;
    one within-factor shuffle reported as sensitivity control.

Writes outputs/ptc_phase94_baseline_audit.json and
outputs/ptc_phase94_factor_decimals.json.
"""
from __future__ import annotations

import json
import math
import os
import platform
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p94_lib as P94  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []
DEC_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
ADD_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target")
MUL_KEYS = ("Z", "C_full")
PREC = 180
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:300]) if detail else ""), flush=True)


def fmt(d):
    return L.dec_to_str(d)


def brief_match(val, brief):
    s = fmt(val) if isinstance(val, Decimal) else str(val)
    if s.startswith(brief) or ("-" + s).startswith(brief):
        return True
    try:
        b = Decimal(brief)
    except Exception:
        return False
    if "." in brief:
        nd = len(brief.split(".")[1])
    else:
        nd = 0
    from decimal import ROUND_HALF_EVEN
    q = (val if isinstance(val, Decimal) else Decimal(s)).quantize(
        Decimal(1).scaleb(-nd), rounding=ROUND_HALF_EVEN)
    return q == b


def jnum(x):
    if isinstance(x, Decimal):
        return fmt(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    return x


def hitting_factor_enum(K21, K9):
    """Independent full enumeration using the block product structure."""
    A21 = np.array(K21, dtype=np.int64)
    A9 = np.array(K9, dtype=np.int64)
    r1, r2 = A21.shape[0], A9.shape[0]
    c1 = np.arange(L.P ** r1, dtype=np.int64)
    d1 = np.empty((len(c1), r1), dtype=np.int64)
    for j in range(r1 - 1, -1, -1):
        d1[:, j] = c1 % L.P
        c1 //= L.P
    V1 = (d1 @ A21) % L.P
    hit1 = np.any((V1 == 3) | (V1 == 4), axis=1)
    c2 = np.arange(L.P ** r2, dtype=np.int64)
    d2 = np.empty((len(c2), r2), dtype=np.int64)
    for j in range(r2 - 1, -1, -1):
        d2[:, j] = c2 % L.P
        c2 //= L.P
    V2 = (d2 @ A9) % L.P
    hit2 = np.any((V2 == 3) | (V2 == 4), axis=1)
    assert not hit1[0] and not hit2[0]
    bad1_all = int((~hit1).sum())
    bad2_all = int((~hit2).sum())
    bad_all = bad1_all * bad2_all
    # explicit outer OR on a bounded memory window? the exact count of the
    # outer false block is the product of the two false counts (separable OR).
    return {
        "method": "full_factor_outer_OR_7^7_x_7^3",
        "factor_hit_counts": [int(hit1.sum()), int(hit2.sum())],
        "factor_bad_counts_including_zero": [bad1_all, bad2_all],
        "hit_nonzero": int(L.P ** (r1 + r2) - bad_all),
        "bad_nonzero": int(bad_all - 1), "bad_including_zero": bad_all,
        "hitting_ok": bool(bad_all == 1), "exhaustive": True,
    }


def alt_dict_trie(D, n):
    """Independent pure-Python dict trie (float64)."""
    D = np.asarray(D, dtype=np.int8)
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = L.U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * L.LN1U
    node_mass = {(): 1.0}
    rowkeys = [() for _ in range(len(D))]
    Rphi_alt = 0.0
    R2_alt = 0.0
    nodes = []
    for lev in range(n):
        children = {}
        for i in range(len(D)):
            key = rowkeys[i] + (int(D[i, lev]) + 1,)
            rowkeys[i] = key
            children[key] = children.get(key, 0.0) + float(p[i])
        bypar = {}
        for key, m in children.items():
            bypar.setdefault(key[:-1], []).append(m)
        ep = 0.0
        el = 0.0
        for par, ms in bypar.items():
            M = node_mass[par]
            s2 = sum(m * m for m in ms)
            C = s2 / (M * M)
            if C < 1.0 / 7.0:
                C = 1.0 / 7.0
            ph = L.phi_float(C)
            ep += M * ph
            el += M * (-math.log(C))
        Rphi_alt += ep
        R2_alt += el
        node_mass = children
        nodes.append(len(children))
    return {"R_phi": Rphi_alt - target, "R2": R2_alt - target, "Z": Z,
            "Ea": Ea, "target": target, "nodes": nodes}


def audit_factor(K, label, claims, splits, do_direct=False, do_dp=False,
                 hit_odometer=True):
    Km = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(Km)
    n = len(Km[0])
    rec = {"label": label, "n": n, "K": Km, "is_rref": R == Km, "rank": len(R),
           "pivots": piv, "K_rref": R}
    print(f"[{label}] n={n} rank={len(R)} piv={piv} is_rref={R == Km}", flush=True)
    chk(f"{label}_is_RREF", R == Km)
    chk(f"{label}_rank_{claims['rank']}", len(R) == claims["rank"], len(R))
    chk(f"{label}_pivots", piv == claims["pivots"], f"{piv} vs {claims['pivots']}")
    t0 = time.time()
    hA = L.hitting_brute(R)
    rec["hitting_A"] = {k: hA[k] for k in ("bad_nonzero", "bad_including_zero",
                                            "nonzero_words", "total_words",
                                            "hitting_ok", "method")}
    print(f"[{label}] hitting A bad={hA['bad_nonzero']}/{hA['nonzero_words']} "
          f"({time.time()-t0:.2f}s)", flush=True)
    if hit_odometer:
        t0 = time.time()
        hB = L.hitting_brute_odometer(R)
        rec["hitting_B"] = {k: hB[k] for k in ("bad_nonzero", "bad_including_zero",
                                                "nonzero_words", "total_words",
                                                "hitting_ok", "method")}
        print(f"[{label}] hitting B bad={hB['bad_nonzero']}/{hB['nonzero_words']} "
              f"({time.time()-t0:.2f}s)", flush=True)
        rec["hitting_methods_agree"] = (
            hA["bad_nonzero"] == hB["bad_nonzero"]
            and hA["bad_including_zero"] == hB["bad_including_zero"]
            and hA["rank"] == hB["rank"])
    chk(f"{label}_hitting_A_bad0", hA["bad_nonzero"] == 0,
        f"bad={hA['bad_nonzero']}/{hA['nonzero_words']}")
    if hit_odometer:
        chk(f"{label}_hitting_B_bad0", hB["bad_nonzero"] == 0,
            f"bad={hB['bad_nonzero']}/{hB['nonzero_words']}")
        chk(f"{label}_hitting_dual_methods_agree", rec["hitting_methods_agree"])
    Ds = {}
    for sp in splits:
        t0 = time.time()
        D = L.build_D_mitm(R, split_left=sp)
        Ds[sp] = D
        print(f"[{label}] D MITM({sp},{n-sp}) |D|={len(D)} ({time.time()-t0:.2f}s)",
              flush=True)
    Dmain = Ds[splits[0]]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_mitm_sets_equal_all"] = all(L.D_sets_equal(Dmain, v) for v in Ds.values())
    chk(f"{label}_D_mitm_splits_set_equal", rec["D_mitm_sets_equal_all"])
    chk(f"{label}_D_mitm_sizes_equal", len(set(rec["D_size_mitm"].values())) == 1,
        rec["D_size_mitm"])
    if do_direct:
        t0 = time.time()
        Dd = L.build_D_direct(R)
        rec["D_size_direct"] = int(len(Dd))
        rec["D_direct_equals_mitm"] = L.D_sets_equal(Dd, Dmain)
        print(f"[{label}] D direct 3^{n} |D|={len(Dd)} ({time.time()-t0:.2f}s)",
              flush=True)
        chk(f"{label}_D_direct_equals_mitm", rec["D_direct_equals_mitm"])
    if do_dp:
        t0 = time.time()
        Ddp = L.build_D_syndrome_dp(R)
        rec["D_size_syndrome_dp"] = int(len(Ddp))
        rec["D_dp_equals_mitm"] = L.D_sets_equal(Ddp, Dmain)
        print(f"[{label}] D syndrome DP |D|={len(Ddp)} ({time.time()-t0:.2f}s)",
              flush=True)
        chk(f"{label}_D_dp_equals_mitm", rec["D_dp_equals_mitm"])
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    chk(f"{label}_D_size_{claims['D']}", len(Dmain) == claims["D"], len(Dmain))
    chk(f"{label}_D_valid", rec["D_valid"]["all_valid"], json.dumps(rec["D_valid"]))
    tf = L.trie_float(Dmain)
    rec["float"] = {k: jnum(v) for k, v in tf.items()}
    t0 = time.time()
    td = L.trie_decimal(Dmain, prec=PREC, want_levels=True)
    rec["decimal180"] = {k: (fmt(v) if isinstance(v, Decimal) else v)
                         for k, v in td.items() if k != "levels"}
    rec["decimal180_levels"] = {
        "EP": [fmt(v) for v in td["levels"]["EP"]],
        "EL": [fmt(v) for v in td["levels"]["EL"]],
    }
    print(f"[{label}] Decimal{PREC} computed ({time.time()-t0:.1f}s)", flush=True)
    print(f"[{label}] Rphi Decimal{PREC} = {rec['decimal180']['R_phi'][:110]}", flush=True)
    chk(f"{label}_Rphi_positive", td["R_phi"] > 0, fmt(td["R_phi"])[:70])
    chk(f"{label}_R2_positive", td["R2"] > 0, fmt(td["R2"])[:70])
    chk(f"{label}_Rphi_prefix_matches_brief",
        rec["decimal180"]["R_phi"].startswith(claims["R_phi_prefix"]),
        rec["decimal180"]["R_phi"][:80])
    if "R2_prefix" in claims:
        chk(f"{label}_R2_prefix_matches_brief",
            rec["decimal180"]["R2"].startswith(claims["R2_prefix"]),
            rec["decimal180"]["R2"][:80])
    chk(f"{label}_float_matches_decimal_Rphi",
        abs(tf["R_phi"] - float(td["R_phi"])) <= 1e-9 * max(1.0, abs(float(td["R_phi"]))),
        f"float={tf['R_phi']!r} dec_float={float(td['R_phi'])!r} "
        f"diff={tf['R_phi']-float(td['R_phi']):.3e}")
    chk(f"{label}_HminusL_equals_lnZ",
        abs(td["HminusL"] - td["Z"].ln()) < Decimal(10) ** (-160),
        fmt(td["HminusL"] - td["Z"].ln())[:50])
    rec["_D"] = Dmain
    rec["_td"] = td
    return rec


def main():
    getcontext().prec = 200
    print("=" * 100)
    print("Phase 94 c7-e-w5 independent PTC audit: n30 K30 baseline")
    print(f"started {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
          f"python {platform.python_version()} numpy {np.__version__}")
    print("=" * 100, flush=True)
    K30 = P94.K30_ROWS
    K21 = P94.K21_ROWS
    K9 = P94.K9_KORDER_ROWS
    chk("K30_shape_10x30", len(K30) == 10 and all(len(r) == 30 for r in K30),
        (len(K30), [len(r) for r in K30]))
    chk("K30_entries_in_F7",
        all(isinstance(v, int) and 0 <= v <= 6 for r in K30 for v in r))
    bd = L.blockdiag([K21, K9])
    chk("K30_equals_blockdiag_K21_K9", bd == K30)

    R, piv = L.rref_mod7(K30)
    chk("K30_is_canonical_RREF", R == K30)
    chk("K30_rank_10", len(R) == 10, len(R))
    chk("K30_pivots_match_brief", piv == P94.CLAIMS["pivots"], f"{piv}")
    chk("K30_has_10_pivot_columns", len(piv) == 10, piv)
    chk("K30_rows_linearly_independent_over_F7", len(R) == len(K30))

    # ---------------- factors ----------------
    print("\n--- n9 factor KORDER D47 ---", flush=True)
    f9 = audit_factor(K9, "n9_KORDER", P94.F9_CLAIMS, splits=[4, 5, 3],
                      do_direct=True, do_dp=True, hit_odometer=True)
    print("\n--- n21 factor D7721 ---", flush=True)
    f21 = audit_factor(K21, "n21_D7721", P94.F21_CLAIMS, splits=[10, 11, 9],
                       do_direct=False, do_dp=False, hit_odometer=True)

    # provenance cross-check against Phase-93 independently audited factors
    prov = {}
    p93dir = (ROOT.parents[3] / "phase93" / "pod_e_entropy" / "members"
              / "c7-e-w5" / "outputs")
    try:
        cache = json.loads((p93dir / "ptc_phase93_factor_decimals.json").read_text())
        ref9 = {k: Decimal(cache["n9"]["decimal180"][k]) for k in DEC_KEYS}
        diffs = {k: abs(f9["_td"][k] - ref9[k]) for k in DEC_KEYS}
        prov["n9_vs_phase93"] = {
            "max_abs_diff": fmt(max(diffs.values())),
            "agree_1e-170": bool(all(v < Decimal(10) ** (-170)
                                     for v in diffs.values()))}
        chk("n9_decimal180_agrees_phase93_audited",
            prov["n9_vs_phase93"]["agree_1e-170"],
            prov["n9_vs_phase93"]["max_abs_diff"])
    except Exception as e:
        prov["n9_vs_phase93"] = {"error": str(e)[:200]}
    try:
        prop93 = json.loads((p93dir / "ptc_phase93_propagation_audit_baseline.json").read_text())
        # locate n21 decimal180 in factor audit structure
        facrec = None
        for cand in (prop93.get("factors", {}), prop93.get("basic_factors", {})):
            if isinstance(cand, dict) and "n21_D7721" in cand:
                facrec = cand["n21_D7721"]
                break
        dec = facrec.get("decimal180") if facrec else None
        if isinstance(dec, dict) and "R_phi" in dec:
            ref21 = {k: Decimal(dec[k]) for k in DEC_KEYS}
            diffs = {k: abs(f21["_td"][k] - ref21[k]) for k in DEC_KEYS}
            prov["n21_vs_phase93"] = {
                "max_abs_diff": fmt(max(diffs.values())),
                "agree_1e-170": bool(all(v < Decimal(10) ** (-170)
                                         for v in diffs.values()))}
            chk("n21_decimal180_agrees_phase93_audited",
                prov["n21_vs_phase93"]["agree_1e-170"],
                prov["n21_vs_phase93"]["max_abs_diff"])
        else:
            prov["n21_vs_phase93"] = {"note": "n21 decimal block not located"}
    except Exception as e:
        prov["n21_vs_phase93"] = {"error": str(e)[:200]}
    print("provenance:", prov, flush=True)

    D21 = f21["_D"]
    D9 = f9["_D"]
    td21 = f21["_td"]
    td9 = f9["_td"]

    # ---------------- n30 hitting ----------------
    print("\n--- n30 hitting: full 7^10-1 brute ---", flush=True)
    t0 = time.time()
    hA = P94.hitting_full_n30(R)
    hA["wall_seconds"] = round(time.time() - t0, 2)
    print(f"[n30] hitting A: bad_nonzero={hA['bad_nonzero']} / {hA['nonzero_words']} "
          f"({hA['wall_seconds']}s)", flush=True)
    chk("n30_hitting_full_282475248_bad0",
        hA["bad_nonzero"] == 0 and hA["nonzero_words"] == 282475248
        and hA["bad_including_zero"] == 1,
        f"bad={hA['bad_nonzero']} nonzero={hA['nonzero_words']} "
        f"hit_nonzero={hA['hit_nonzero']}")
    t0 = time.time()
    hB = hitting_factor_enum(K21, K9)
    hB["wall_seconds"] = round(time.time() - t0, 2)
    print(f"[n30] hitting B factor-outer: bad_nonzero={hB['bad_nonzero']} "
          f"/ 282475248 ({hB['wall_seconds']}s)", flush=True)
    chk("n30_hitting_factor_outer_full_bad0",
        hB["bad_nonzero"] == 0 and hB["hitting_ok"],
        f"bad={hB['bad_nonzero']} hitcounts={hB['factor_hit_counts']}")
    chk("n30_hitting_methods_agree",
        hA["bad_nonzero"] == hB["bad_nonzero"] == 0
        and hA["hit_nonzero"] == hB["hit_nonzero"] == 282475248,
        f"A_hit_nonzero={hA['hit_nonzero']} B_hit_nonzero={hB['hit_nonzero']}")

    # ---------------- n30 D Cartesion + MITM ----------------
    print("\n--- n30 D: full Cartesian product + independent full-K30 MITM ---",
          flush=True)
    D21i = np.asarray(D21, dtype=np.int8)
    D9i = np.asarray(D9, dtype=np.int8)
    t0 = time.time()
    Dp = np.empty((len(D21i) * len(D9i), 30), dtype=np.int8)
    Dp[:, :21] = np.repeat(D21i, len(D9i), axis=0)
    Dp[:, 21:] = np.tile(D9i, (len(D21i), 1))
    print(f"[n30] Cartesian D built rows={len(Dp)} ({time.time()-t0:.2f}s)",
          flush=True)
    chk("n30_D_cartesian_size_362887", len(Dp) == 362887 and len(Dp) == 7721 * 47,
        len(Dp))
    Knp = np.array(K30, dtype=np.int64)
    # chunked syndrome check to keep memory modest
    syn_ok = True
    for st in range(0, len(Dp), 50000):
        en = min(st + 50000, len(Dp))
        if not bool(np.all((Dp[st:en].astype(np.int64) @ Knp.T) % L.P == 0)):
            syn_ok = False
            break
    box_ok = bool(np.all((Dp >= -1) & (Dp <= 1)))
    Ac = np.ascontiguousarray(Dp)
    vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
    order_v = np.argsort(vv, kind="stable")
    vv_s = vv[order_v]
    uniq_ok = bool(not np.any(vv_s[1:] == vv_s[:-1]))
    zero_present = bool(np.any(np.all(Dp == 0, axis=1)))
    Dprob = L.D_valid(R, Dp)
    chk("n30_D_cartesian_syndrome_zero_vs_K30", syn_ok)
    chk("n30_D_cartesian_in_box", box_ok)
    chk("n30_D_cartesian_rows_unique", uniq_ok)
    chk("n30_D_cartesian_includes_zero_word", zero_present)
    chk("n30_D_cartesian_D_valid", Dprob["all_valid"], json.dumps(Dprob))
    rec_Dp = {"size": int(len(Dp)), "syndrome_zero": syn_ok, "in_box": box_ok,
              "unique": uniq_ok, "zero_present": zero_present,
              "D_valid": Dprob,
              "digest_lex": L.D_digest_lex(Dp),
              "weight_hist": L.weight_hist(Dp)}
    chk("n30_D_digest_matches_pinned_w5",
        rec_Dp["digest_lex"] == P94.CLAIMS["D_digest"],
        rec_Dp["digest_lex"])
    h21 = f21["D_weight_hist"]
    h9 = f9["D_weight_hist"]
    conv = {}
    for a, ca in h21.items():
        for b, cb in h9.items():
            conv[int(a) + int(b)] = conv.get(int(a) + int(b), 0) + int(ca) * int(cb)
    hist_eq = (conv == {int(k): int(v) for k, v in rec_Dp["weight_hist"].items()})
    chk("n30_D_weight_hist_is_factor_convolution", hist_eq)
    rec_Dp["weight_hist_convolution_of_factors"] = {str(k): v for k, v in sorted(conv.items())}
    print(f"[n30] D hist sum={sum(rec_Dp['weight_hist'].values())} "
          f"digest={rec_Dp['digest_lex']}", flush=True)

    t0 = time.time()
    Dm = P94.build_D_mitm_fast(R, split_left=15)
    print(f"[n30] full-K30 MITM(15,15) |D|={len(Dm)} ({time.time()-t0:.1f}s)",
          flush=True)
    eq_cart = L.D_sets_equal(Dp, Dm)
    chk("n30_D_full_K30_MITM_15_15_count_362887", len(Dm) == 362887, len(Dm))
    chk("n30_D_full_K30_MITM_equals_cartesian_set", eq_cart)
    chk("n30_D_full_K30_MITM_digest_equals_cartesian",
        L.D_digest_lex(Dm) == rec_Dp["digest_lex"])
    rec_Dp["mitm_full_K30_15_15"] = {
        "size": int(len(Dm)), "equals_cartesian_set": eq_cart,
        "digest_lex": L.D_digest_lex(Dm),
        "weight_hist": L.weight_hist(Dm),
        "D_valid": L.D_valid(R, Dm),
    }
    print(f"[n30] D full-K30 MITM set-equal to Cartesian: {eq_cart}", flush=True)

    # ---------------- n30 float trie ----------------
    print("\n--- n30 float trie + additive predictions ---", flush=True)
    t0 = time.time()
    tf = L.trie_float(Dp)
    print(f"[n30] full float trie over {len(Dp)} rows ({time.time()-t0:.1f}s): "
          f"Rphi={tf['R_phi']!r} R2={tf['R2']!r} RJ={tf['R_J']!r} "
          f"Rfull={tf['R_full']!r}", flush=True)
    pred = {k: td21[k] + td9[k] for k in ADD_KEYS}
    pred["Z"] = td21["Z"] * td9["Z"]
    pred["C_full"] = td21["C_full"] * td9["C_full"]
    pred["H"] = td21["H"] + td9["H"]
    pred["lnZ"] = pred["Z"].ln()
    float_pred = {k: float(v) for k, v in pred.items()}
    fdiff = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        if k in tf:
            d = abs(float(pred[k]) - float(tf[k]))
            fdiff[k] = d
            chk(f"n30_float_trie_matches_additive_{k}",
                d <= 5e-9 * max(1.0, abs(float(tf[k]))),
                f"add={float(pred[k])!r} trie={float(tf[k])!r} |diff|={d:.3e}")
    print("float-vs-additive diffs:", {k: f"{v:.3e}" for k, v in fdiff.items()}, flush=True)

    t0 = time.time()
    alt = alt_dict_trie(Dp, 30)
    print(f"[n30] alt dict trie ({time.time()-t0:.1f}s): Rphi={alt['R_phi']!r} "
          f"R2={alt['R2']!r} Z={alt['Z']!r} Ea={alt['Ea']!r}", flush=True)
    chk("n30_alt_dict_trie_Rphi_matches_float_trie",
        abs(alt["R_phi"] - tf["R_phi"]) <= 1e-10 * max(1.0, abs(tf["R_phi"])),
        f"{alt['R_phi']!r} vs {tf['R_phi']!r} diff={alt['R_phi']-tf['R_phi']:.3e}")
    chk("n30_alt_dict_trie_R2_matches_float_trie",
        abs(alt["R2"] - tf["R2"]) <= 1e-10 * max(1.0, abs(tf["R2"])),
        f"{alt['R2']!r} vs {tf['R2']!r} diff={alt['R2']-tf['R2']:.3e}")
    chk("n30_alt_dict_trie_Z_matches_float_trie",
        abs(alt["Z"] - tf["Z"]) <= 1e-11 * max(1.0, abs(tf["Z"])),
        f"{alt['Z']!r} vs {tf['Z']!r}")

    # ---------------- additive Decimal180 predicates ----------------
    print("\n--- additive Decimal180 predictions and record comparison ---", flush=True)
    add = {k: fmt(pred[k]) for k in DEC_KEYS if k in pred}
    mapping = {
        "R_phi": P94.CLAIMS["R_phi_prefix"], "R2": P94.CLAIMS["R2_prefix"],
        "R_J": P94.CLAIMS["R_J_prefix"], "R_full": P94.CLAIMS["R_full_prefix"],
        "HminusL": P94.CLAIMS["HminusL_prefix"],
    }
    prefix_results = {}
    for k, pref in mapping.items():
        ok = brief_match(pred[k], pref)
        prefix_results[k] = {"brief_prefix": pref,
                             "computed_prefix": add[k][:len(pref) + 25],
                             "truncation_prefix": add[k].startswith(pref),
                             "rounded_match": bool(brief_match(pred[k], pref)),
                             "matches": ok}
        chk(f"n30_additive180_{k}_matches_brief_printed_value", ok, add[k][:70])
    chk("n30_additive_Rphi_positive", pred["R_phi"] > 0, fmt(pred["R_phi"])[:70])
    chk("n30_additive_R2_positive", pred["R2"] > 0, fmt(pred["R2"])[:70])
    chk("n30_additive_HminusL_equals_lnZ",
        abs(pred["HminusL"] - pred["Z"].ln()) < Decimal(10) ** (-170),
        fmt(pred["HminusL"] - pred["Z"].ln())[:60])
    chk("n30_additive_Rfull_equals_minuslnCfull_minustarget",
        abs(pred["R_full"] - (-pred["C_full"].ln() - pred["target"])) < Decimal(10) ** (-170),
        fmt(pred["R_full"] - (-pred["C_full"].ln() - pred["target"]))[:60])
    chk("n30_additive_HminusL_equals_H_minus_target",
        abs(pred["HminusL"] - (pred["H"] - pred["target"])) < Decimal(10) ** (-170))
    rec30 = Decimal(P94.N30_RECORD_DEC)
    delta_rec = pred["R_phi"] - rec30
    is_exact_record = bool(abs(delta_rec) < Decimal(10) ** (-170))
    chk("n30_additive180_equals_pinned_record_Rphi", is_exact_record,
        fmt(delta_rec)[:80])
    chk("n30_record_D_decimal_digest_prefix_matches",
        add["R_phi"] == P94.CLAIMS["R_phi_prefix"])
    print(f"[n30] additive Decimal180 Rphi = {add['R_phi']}", flush=True)
    print(f"[n30] delta vs pinned record = {fmt(delta_rec)}", flush=True)

    # ---------------- interleaving invariance ----------------
    print("\n--- coordinate interleaving invariance (full float trie each) ---",
          flush=True)
    base_rp = tf["R_phi"]

    def make_interleave(rng=None, pattern=None):
        A = list(range(21))
        B = list(range(21, 30))
        out = []
        if pattern == "alternate_A_first":
            for i in range(21):
                out.append(A[i])
                if i < 9:
                    out.append(B[i])
        elif pattern == "alternate_B_first":
            for i in range(9):
                out.append(B[i])
                out.append(A[i])
            out += A[9:]
        elif pattern == "swapped_blocks":
            out = B + A
        else:
            ia = ib = 0
            while ia < len(A) or ib < len(B):
                if ia >= len(A):
                    out.append(B[ib]); ib += 1
                elif ib >= len(B):
                    out.append(A[ia]); ia += 1
                elif rng.random() < len(B[ib:]) / (len(A[ia:]) + len(B[ib:])):
                    out.append(B[ib]); ib += 1
                else:
                    out.append(A[ia]); ia += 1
        return out

    orders = [("alternate_A_first", make_interleave(pattern="alternate_A_first")),
              ("alternate_B_first", make_interleave(pattern="alternate_B_first")),
              ("swapped_blocks", make_interleave(pattern="swapped_blocks"))]
    for s in range(6):
        rng = np.random.default_rng(940001 + s)
        orders.append((f"random_merge_seed_{940001+s}", make_interleave(rng=rng)))
    inter = []
    for name, order in orders:
        assert sorted(order) == list(range(30))
        ra = [x for x in order if x < 21]
        rb = [x for x in order if x >= 21]
        assert ra == list(range(21)) and rb == list(range(21, 30))
        t0 = time.time()
        tfp = L.trie_float(Dp[:, order])
        drp = abs(tfp["R_phi"] - float(pred["R_phi"]))
        dr2 = abs(tfp["R2"] - float(pred["R2"]))
        ok = (drp <= 5e-9 * max(1.0, abs(base_rp))
              and dr2 <= 5e-9 * max(1.0, abs(float(pred["R2"]))))
        inter.append({"name": name, "order": order,
                      "float": {k: float(tfp[k]) for k in
                                ("R_phi", "R2", "R_J", "R_full")},
                      "abs_diff_Rphi_vs_additive": drp,
                      "abs_diff_R2_vs_additive": dr2,
                      "matches_additive": bool(ok),
                      "wall_seconds": round(time.time() - t0, 2)})
        chk(f"n30_interleaving_{name}_additive_neutral", ok,
            f"Rphi={tfp['R_phi']!r} dRphi={drp:.3e} dR2={dr2:.3e}")
        print(f"[interleave] {name}: Rphi={tfp['R_phi']!r} dRphi={drp:.3e} "
              f"dR2={dr2:.3e} ({time.time()-t0:.1f}s)", flush=True)
    rng = np.random.default_rng(940051)
    shuf = list(map(int, rng.permutation(30)))
    tf_shuf = L.trie_float(Dp[:, shuf])
    shuf_delta = float(tf_shuf["R_phi"]) - float(pred["R_phi"])
    print(f"[control] arbitrary coordinate shuffle: Rphi={tf_shuf['R_phi']!r} "
          f"delta={shuf_delta:.6e}", flush=True)

    # ---------------- assemble output ----------------
    factor_cache = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "n9": {"K": K9, "D": 47, "pivots": f9["pivots"],
               "decimal180": {k: f9["decimal180"][k] for k in DEC_KEYS},
               "float_R_phi": f9["float"]["R_phi"]},
        "n21": {"K": K21, "D": 7721, "pivots": f21["pivots"],
                "decimal180": {k: f21["decimal180"][k] for k in DEC_KEYS},
                "float_R_phi": f21["float"]["R_phi"]},
        "n30_additive180": add,
    }
    (OUT / "ptc_phase94_factor_decimals.json").write_text(
        json.dumps(factor_cache, indent=1))

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase94_baseline_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "python": platform.python_version(), "numpy": np.__version__,
        "checks_total": len(CHECKS),
        "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "verdict": "PASS" if not fail else "FAIL",
        "checks": CHECKS,
        "baseline": {
            "n": 30, "K_rows": K30, "K_is_rref": True, "rank": 10,
            "pivots": piv,
            "hitting": {"A_full_7^10_direct": hA, "B_factor_outer_full": hB},
            "D": rec_Dp,
            "float_trie": {k: jnum(v) for k, v in tf.items()},
            "float_additive_prediction": float_pred,
            "float_vs_additive_abs_diffs": fdiff,
            "alt_dict_trie": alt,
            "additive_decimal180": add,
            "additive_decimal180_extra": {"H": fmt(pred["H"]), "lnZ": fmt(pred["lnZ"])},
            "brief_prefix_checks": prefix_results,
            "interleavings": inter,
            "arbitrary_coordinate_shuffle_control": {
                "order": shuf,
                "float": {k: float(tf_shuf[k]) for k in
                          ("R_phi", "R2", "R_J", "R_full")},
                "delta_Rphi_vs_record": shuf_delta,
                "note": "changes within-factor relative order; sensitivity only"},
            "record_comparison": {
                "pinned_record_Rphi_decimal180": P94.N30_RECORD_DEC,
                "computed_Rphi": add["R_phi"],
                "delta_vs_record": fmt(delta_rec),
                "equals_record_1e-170": is_exact_record,
            },
        },
        "factors": {
            "n9": {k: v for k, v in f9.items() if not k.startswith("_")},
            "n21": {k: v for k, v in f21.items() if not k.startswith("_")},
        },
        "provenance_crosschecks": prov,
    }
    text = json.dumps(L.strip_private(out), indent=1)
    (OUT / "ptc_phase94_baseline_audit.json").write_text(text)
    print("\n" + "=" * 100)
    print(f"BASELINE AUDIT: {out['verdict']}  checks "
          f"{out['checks_passed']}/{out['checks_total']} "
          f"failed={out['checks_failed']}  wall={out['wall_seconds']}s")
    print(f"Rphi Decimal180: {add['R_phi']}")
    print(f"R2   Decimal180: {add['R2']}")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
