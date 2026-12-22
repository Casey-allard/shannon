#!/usr/bin/env python3
"""Phase 93 c7-e-w5: independent full PTC audit of the n27 K27 baseline
(K27 = blockdiag(K18_D2069, K9_D47_KORDER), pinned in PHASE93_BRIEF).

Checks (own implementation in audit_lib.py; no peer code):
  * pinned rows shape/entries; K27 == blockdiag(K18 rows, K9 rows);
  * exact F7 RREF/rank/pivots: rank 9, RREF == K27, piv
    [0,1,2,3,5,9,18,20,22];
  * n18 factor: RREF rank6 piv [0,1,2,3,5,9], exhaustive hitting bad 0/117648
    by two independent enumerations (vectorized base-7 digits + pure-Python
    odometer), D=2069 by three MITM splits (9/9, 8/10, 10/8) set-equal,
    D valid, float trie, Decimal180 trie;
  * n9 factor: RREF rank3 piv [0,2,4], hitting bad 0/342 two methods, D=47
    by direct 3^9 box scan + MITM splits (4,5,3) + syndrome DP all set-equal,
    D valid, float trie, Decimal180 trie;
  * n27 hitting: FULL brute over all 7^9-1=40,353,606 nonzero coefficient
    words against K27 (vectorized base-7 digits), flag bad_nonzero == 0;
    independent full factor-decomposition enumeration
    (F7^6 x F7^3 outer OR of factor hit masks) also bad nonzeros 0;
  * D27: exact Cartesian product D18 x D9 (97,243 rows) materialized in full,
    syndrome-zero/box/unique/zero-row checked against K27, weight histogram =
    convolution, lex digest; independent full-K27 MITM (split 13/14) built
    without assuming block structure, set-equal to the Cartesian product;
  * float64 trie over all 97,243 rows + independent pure-Python dict trie,
    compared with additive/multiplicative Decimal predictions of factors;
  * direct Decimal80 trie over the full 97,243-row D27: all metrics compared
    with the Decimal180 additive/multiplicative predictions, and per-level
    EP/EL/EC/EH level-wise concat of factor Decimal80 tries;
  * interleaving invariance: 8 order-preserving interleavings of the two
    factor coordinate blocks + swapped block order, full float trie each,
    must equal additive within float rounding; one within-factor shuffle
    reported as sensitivity control;
  * record comparison: strictly lower than archived n27 n21(+)n6
    1.2437452145094772325434 by brief delta; matches brief prefixes.

Writes outputs/ptc_phase93_baseline_audit.json and outputs/ptc_phase93_factor_decimals.json.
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
import p93_lib as P93  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []
DEC_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
ADD_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target")
MUL_KEYS = ("Z", "C_full")
PREC = 180
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:300]) if detail else ""),
          flush=True)


def fmt(d):
    return L.dec_to_str(d)


def brief_match(val, brief):
    """True if val matches brief either as an exact truncation prefix or as
    a correctly rounded decimal at the brief's printed number of digits."""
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


def hitting_full_n27(R, chunk=16384):
    """Direct exhaustive hitting over all F7^9 coefficient words against K27."""
    r = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int64)
    total = L.P ** r
    bad_nz = 0
    bad_all = 0
    hit_words = 0
    t0 = time.time()
    for start in range(0, total, chunk):
        end = min(start + chunk, total)
        idx = np.arange(start, end, dtype=np.int64)
        x = idx.copy()
        dig = np.empty((end - start, r), dtype=np.int64)
        for j in range(r - 1, -1, -1):
            dig[:, j] = x % L.P
            x //= L.P
        V = (dig @ A) % L.P
        hit = np.any((V == 3) | (V == 4), axis=1)
        nh = int(np.sum(hit))
        hit_words += nh
        bad_all += (end - start) - nh
        bad_nz += int(np.sum((~hit) & (idx != 0)))
    return {
        "method": "full_base7_digits_vectorized_K27",
        "rank": r, "n": n, "total_words": int(total),
        "nonzero_words": int(total - 1), "hit_nonzero": int(hit_words),
        "bad_nonzero": int(bad_nz), "bad_including_zero": int(bad_all),
        "hitting_ok": bad_nz == 0, "exhaustive": True,
        "wall_seconds": round(time.time() - t0, 2),
    }


def hitting_factor_enum(K18, K9):
    """Independent full enumeration using the block product structure."""
    A18 = np.array(K18, dtype=np.int64)
    A9 = np.array(K9, dtype=np.int64)
    r1, r2 = A18.shape[0], A9.shape[0]
    c1 = np.arange(L.P ** r1, dtype=np.int64)
    d1 = np.empty((len(c1), r1), dtype=np.int64)
    for j in range(r1 - 1, -1, -1):
        d1[:, j] = c1 % L.P
        c1 //= L.P
    hit1 = np.any((((d1 @ A18) % L.P) == 3) | (((d1 @ A18) % L.P) == 4), axis=1)
    c2 = np.arange(L.P ** r2, dtype=np.int64)
    d2 = np.empty((len(c2), r2), dtype=np.int64)
    for j in range(r2 - 1, -1, -1):
        d2[:, j] = c2 % L.P
        c2 //= L.P
    hit2 = np.any((((d2 @ A9) % L.P) == 3) | (((d2 @ A9) % L.P) == 4), axis=1)
    bad = (~hit1)[:, None] & (~hit2)[None, :]
    bad_all = int(bad.sum())
    # identify the all-zero pair (c1=0 index 0, c2=0 index 0)
    assert not hit1[0] and not hit2[0]
    return {
        "method": "full_factor_outer_OR_7^6_x_7^3",
        "factor_hit_counts": [int(hit1.sum()), int(hit2.sum())],
        "hit_nonzero": int(L.P ** (r1 + r2) - bad_all),
        "bad_nonzero": int(bad_all - 1), "bad_including_zero": bad_all,
        "hitting_ok": bool(bad_all == 1), "exhaustive": True,
        "window_rows": int(bad.shape[0]), "window_cols": int(bad.shape[1]),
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
    # keep all high-precision Decimal arithmetic in main (residuals, comparisons)
    # at 200 digits; trie_decimal internally sets its own working precision.
    getcontext().prec = 200
    print("=" * 100)
    print("Phase 93 c7-e-w5 independent PTC audit: n27 K27 baseline")
    print(f"started {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} python {platform.python_version()} numpy {np.__version__}")
    print("=" * 100, flush=True)
    K27 = P93.K27_ROWS
    K18 = P93.K18_D2069_ROWS
    K9 = P93.K9_KORDER_ROWS
    chk("K27_shape_9x27", len(K27) == 9 and all(len(r) == 27 for r in K27),
        (len(K27), [len(r) for r in K27]))
    chk("K27_entries_in_F7", all(isinstance(v, int) and 0 <= v <= 6 for r in K27 for v in r))
    bd = L.blockdiag([K18, K9])
    chk("K27_equals_blockdiag_K18_K9", bd == K27)

    R, piv = L.rref_mod7(K27)
    chk("K27_is_canonical_RREF", R == K27)
    chk("K27_rank_9", len(R) == 9, len(R))
    chk("K27_pivots_match_brief", piv == P93.CLAIMS["pivots"], f"{piv}")
    chk("K27_has_9_pivot_columns", len(piv) == 9, piv)
    chk("K27_rows_linearly_independent_over_F7", len(R) == len(K27))

    # ---------------- factors ----------------
    print("\n--- n9 factor KORDER D47 ---", flush=True)
    f9 = audit_factor(K9, "n9_KORDER", P93.F9_CLAIMS, splits=[4, 5, 3],
                      do_direct=True, do_dp=True, hit_odometer=True)
    print("\n--- n18 factor D2069 ---", flush=True)
    f18 = audit_factor(K18, "n18_D2069", P93.F18_CLAIMS, splits=[9, 8, 10],
                       do_direct=False, do_dp=False, hit_odometer=True)

    # compare factor Decimal180 against Phase-90 audited values (provenance)
    p90dir = ROOT.parents[3] / "phase90" / "pod_e_entropy" / "members" / "c7-e-w5" / "outputs"
    prov = {}
    try:
        cache = json.loads((p90dir / "ptc_phase90_factor_decimals.json").read_text())
        ref18 = {k: Decimal(cache["n18"]["decimal"][k]) for k in DEC_KEYS}
        diffs = {k: abs(f18["_td"][k] - ref18[k]) for k in DEC_KEYS}
        prov["n18_vs_phase90"] = {"max_abs_diff": fmt(max(diffs.values())),
                                  "agree_1e-170": bool(all(v < Decimal(10) ** (-170)
                                                             for v in diffs.values()))}
        chk("n18_decimal180_agrees_phase90_audited",
            prov["n18_vs_phase90"]["agree_1e-170"], prov["n18_vs_phase90"]["max_abs_diff"])
    except Exception as e:  # provenance only
        prov["n18_vs_phase90"] = {"error": str(e)[:200]}
    try:
        b90 = json.loads((p90dir / "ptc_phase90_baseline_audit.json").read_text())
        # locate Decimal180 block
        d9src = b90.get("baseline", b90).get("decimal", {})
        if "180" in d9src:
            ref9 = {k: Decimal(d9src["180"][k]) for k in DEC_KEYS}
        else:
            ref9 = {k: Decimal(d9src[k]) for k in DEC_KEYS}
        diffs = {k: abs(f9["_td"][k] - ref9[k]) for k in DEC_KEYS}
        prov["n9_vs_phase90"] = {"max_abs_diff": fmt(max(diffs.values())),
                                 "agree_1e-170": bool(all(v < Decimal(10) ** (-170)
                                                            for v in diffs.values()))}
        chk("n9_decimal180_agrees_phase90_audited",
            prov["n9_vs_phase90"]["agree_1e-170"], prov["n9_vs_phase90"]["max_abs_diff"])
    except Exception as e:
        prov["n9_vs_phase90"] = {"error": str(e)[:200]}
    print("provenance:", prov, flush=True)

    D18 = f18["_D"]
    D9 = f9["_D"]
    td18 = f18["_td"]
    td9 = f9["_td"]

    # ---------------- n27 hitting ----------------
    print("\n--- n27 hitting: full 7^9-1 brute ---", flush=True)
    hA = hitting_full_n27(R)
    print(f"[n27] hitting A: bad_nonzero={hA['bad_nonzero']} / {hA['nonzero_words']} "
          f"({hA['wall_seconds']}s)", flush=True)
    chk("n27_hitting_full_40353606_bad0",
        hA["bad_nonzero"] == 0 and hA["nonzero_words"] == 40353606
        and hA["bad_including_zero"] == 1,
        f"bad={hA['bad_nonzero']} nonzero={hA['nonzero_words']} "
        f"hit_nonzero={hA['hit_nonzero']}")
    t0 = time.time()
    hB = hitting_factor_enum(K18, K9)
    hB["wall_seconds"] = round(time.time() - t0, 2)
    print(f"[n27] hitting B factor-outer: bad_nonzero={hB['bad_nonzero']} "
          f"/ 40353606 ({hB['wall_seconds']}s)", flush=True)
    chk("n27_hitting_factor_outer_full_bad0",
        hB["bad_nonzero"] == 0 and hB["hitting_ok"],
        f"bad={hB['bad_nonzero']} hitcounts={hB['factor_hit_counts']}")
    chk("n27_hitting_methods_agree",
        hA["bad_nonzero"] == hB["bad_nonzero"] == 0
        and hA["hit_nonzero"] == hB["hit_nonzero"] == 40353606,
        f"A_hit_nonzero={hA['hit_nonzero']} B_hit_nonzero={hB['hit_nonzero']}")

    # ---------------- n27 D ----------------
    print("\n--- n27 D: full Cartesian product + independent full-K27 MITM ---", flush=True)
    D18i = np.asarray(D18, dtype=np.int8)
    D9i = np.asarray(D9, dtype=np.int8)
    t0 = time.time()
    Dp = np.empty((len(D18i) * len(D9i), 27), dtype=np.int8)
    Dp[:, :18] = np.repeat(D18i, len(D9i), axis=0)
    Dp[:, 18:] = np.tile(D9i, (len(D18i), 1))
    print(f"[n27] Cartesian D built rows={len(Dp)} ({time.time()-t0:.2f}s)", flush=True)
    chk("n27_D_cartesian_size_97243", len(Dp) == 97243 and len(Dp) == 2069 * 47,
        len(Dp))
    Knp = np.array(K27, dtype=np.int64)
    syn_ok = bool(np.all((Dp.astype(np.int64) @ Knp.T) % L.P == 0))
    box_ok = bool(np.all((Dp >= -1) & (Dp <= 1)))
    Ac = np.ascontiguousarray(Dp)
    vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
    uniq_ok = bool(not np.any(np.sort(vv)[1:] == np.sort(vv)[:-1]))
    zero_present = bool(np.any(np.all(Dp == 0, axis=1))) if len(Dp) else False
    Dprob = L.D_valid(R, Dp)
    chk("n27_D_cartesian_syndrome_zero_vs_K27", syn_ok)
    chk("n27_D_cartesian_in_box", box_ok)
    chk("n27_D_cartesian_rows_unique", uniq_ok)
    chk("n27_D_cartesian_includes_zero_word", zero_present)
    chk("n27_D_cartesian_D_valid", Dprob["all_valid"], json.dumps(Dprob))
    rec_Dp = {"size": int(len(Dp)), "syndrome_zero": syn_ok, "in_box": box_ok,
              "unique": uniq_ok, "zero_present": zero_present,
              "D_valid": Dprob,
              "digest_lex": L.D_digest_lex(Dp),
              "weight_hist": L.weight_hist(Dp)}
    # weight hist must be convolution of factor hists
    h18 = f18["D_weight_hist"]
    h9 = f9["D_weight_hist"]
    conv = {}
    for a, ca in h18.items():
        for b, cb in h9.items():
            conv[int(a) + int(b)] = conv.get(int(a) + int(b), 0) + int(ca) * int(cb)
    hist_eq = (conv == {int(k): int(v) for k, v in rec_Dp["weight_hist"].items()})
    chk("n27_D_weight_hist_is_factor_convolution", hist_eq)
    rec_Dp["weight_hist_convolution_of_factors"] = {str(k): v for k, v in sorted(conv.items())}
    print(f"[n27] D hist sum={sum(rec_Dp['weight_hist'].values())} "
          f"digest={rec_Dp['digest_lex']}", flush=True)

    t0 = time.time()
    Dm = L.build_D_mitm(R, split_left=13)
    print(f"[n27] full-K27 MITM(13,14) |D|={len(Dm)} ({time.time()-t0:.1f}s)", flush=True)
    eq_cart = L.D_sets_equal(Dp, Dm)
    chk("n27_D_full_K27_MITM_13_14_count_97243", len(Dm) == 97243, len(Dm))
    chk("n27_D_full_K27_MITM_equals_cartesian_set", eq_cart)
    chk("n27_D_full_K27_MITM_digest_equals_cartesian",
        L.D_digest_lex(Dm) == rec_Dp["digest_lex"])
    rec_Dp["mitm_full_K27_13_14"] = {
        "size": int(len(Dm)), "equals_cartesian_set": eq_cart,
        "digest_lex": L.D_digest_lex(Dm),
        "weight_hist": L.weight_hist(Dm),
        "D_valid": L.D_valid(R, Dm),
    }
    print(f"[n27] D full-K27 MITM set-equal to Cartesian: {eq_cart}", flush=True)

    # ---------------- n27 float trie ----------------
    print("\n--- n27 float trie + additive predictions ---", flush=True)
    t0 = time.time()
    tf = L.trie_float(Dp)
    print(f"[n27] full float trie over {len(Dp)} rows ({time.time()-t0:.1f}s): "
          f"Rphi={tf['R_phi']!r} R2={tf['R2']!r} RJ={tf['R_J']!r} "
          f"Rfull={tf['R_full']!r}", flush=True)
    pred = {k: td18[k] + td9[k] for k in ADD_KEYS}
    pred["Z"] = td18["Z"] * td9["Z"]
    pred["C_full"] = td18["C_full"] * td9["C_full"]
    # H = HminusL + target (additive)
    pred["H"] = td18["H"] + td9["H"]
    pred["lnZ"] = pred["Z"].ln()
    float_pred = {k: float(v) for k, v in pred.items()}
    fdiff = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        if k in tf:
            d = abs(float(pred[k]) - float(tf[k]))
            fdiff[k] = d
            chk(f"n27_float_trie_matches_additive_{k}",
                d <= 5e-9 * max(1.0, abs(float(tf[k]))),
                f"add={float(pred[k])!r} trie={float(tf[k])!r} |diff|={d:.3e}")
    print("float-vs-additive diffs:", {k: f"{v:.3e}" for k, v in fdiff.items()}, flush=True)

    t0 = time.time()
    alt = alt_dict_trie(Dp, 27)
    print(f"[n27] alt dict trie ({time.time()-t0:.1f}s): Rphi={alt['R_phi']!r} "
          f"R2={alt['R2']!r} Z={alt['Z']!r} Ea={alt['Ea']!r}", flush=True)
    chk("n27_alt_dict_trie_Rphi_matches_float_trie",
        abs(alt["R_phi"] - tf["R_phi"]) <= 1e-10 * max(1.0, abs(tf["R_phi"])),
        f"{alt['R_phi']!r} vs {tf['R_phi']!r} diff={alt['R_phi']-tf['R_phi']:.3e}")
    chk("n27_alt_dict_trie_R2_matches_float_trie",
        abs(alt["R2"] - tf["R2"]) <= 1e-10 * max(1.0, abs(tf["R2"])),
        f"{alt['R2']!r} vs {tf['R2']!r} diff={alt['R2']-tf['R2']:.3e}")
    chk("n27_alt_dict_trie_Z_matches_float_trie",
        abs(alt["Z"] - tf["Z"]) <= 1e-11 * max(1.0, abs(tf["Z"])),
        f"{alt['Z']!r} vs {tf['Z']!r}")

    # ---------------- additive Decimal180 predicate checks ----------------
    print("\n--- additive Decimal180 predictions and record comparison ---", flush=True)
    add = {k: fmt(pred[k]) for k in DEC_KEYS if k in pred}
    # brief prefix / metric checks on additive prediction
    mapping = {
        "R_phi": P93.CLAIMS["R_phi_prefix"], "R2": P93.CLAIMS["R2_prefix"],
        "R_J": P93.CLAIMS["R_J_prefix"], "R_full": P93.CLAIMS["R_full_prefix"],
        "Ea": P93.CLAIMS["Ea_prefix"], "target": P93.CLAIMS["target_prefix"],
        "C_full": P93.CLAIMS["C_full_prefix"], "Z": P93.CLAIMS["Z_prefix"],
        "HminusL": P93.CLAIMS["HminusL_prefix"],
    }
    prefix_results = {}
    for k, pref in mapping.items():
        ok = brief_match(pred[k], pref)
        prefix_results[k] = {"brief_prefix": pref,
                             "computed_prefix": add[k][:len(pref) + 25],
                             "truncation_prefix": add[k].startswith(pref),
                             "rounded_match": bool(brief_match(pred[k], pref)),
                             "matches": ok}
        chk(f"n27_additive180_{k}_matches_brief_printed_value", ok, add[k][:70])
    chk("n27_additive_Rphi_positive", pred["R_phi"] > 0, fmt(pred["R_phi"])[:70])
    chk("n27_additive_R2_positive", pred["R2"] > 0, fmt(pred["R2"])[:70])
    chk("n27_additive_HminusL_equals_lnZ",
        abs(pred["HminusL"] - pred["Z"].ln()) < Decimal(10) ** (-170),
        fmt(pred["HminusL"] - pred["Z"].ln())[:60])
    chk("n27_additive_Rfull_equals_minuslnCfull_minustarget",
        abs(pred["R_full"] - (-pred["C_full"].ln() - pred["target"])) < Decimal(10) ** (-170),
        fmt(pred["R_full"] - (-pred["C_full"].ln() - pred["target"]))[:60])
    chk("n27_additive_HminusL_equals_H_minus_target",
        abs(pred["HminusL"] - (pred["H"] - pred["target"])) < Decimal(10) ** (-170))
    old_rec = Decimal(P93.OLD_N27_RECORD_DEC)
    delta_old = pred["R_phi"] - old_rec
    strict_lower = bool(pred["R_phi"] < old_rec)

    # Phase-90 audited full Decimal180 n27 additive value cross-check
    p90_n27 = ("1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221"
               "46689181108880061221287344795640826222399906062200307579236643454621345")
    diff90 = abs(pred["R_phi"] - Decimal(p90_n27))
    chk("n27_additive180_Rphi_agrees_phase90_audited_full",
        diff90 < Decimal(10) ** (-170), fmt(diff90)[:60])
    chk("n27_additive180_beats_archived_n27_record_strictly", strict_lower,
        fmt(delta_old)[:80])
    chk("n27_delta_vs_old_record_matches_brief_prefix",
        fmt(delta_old).startswith("-" + P93.OLD_N27_DELTA_BRIEF_PREFIX),
        fmt(delta_old)[:80])
    print(f"[n27] additive Decimal180 Rphi = {add['R_phi']}", flush=True)
    print(f"[n27] delta vs old n27 record = {fmt(delta_old)}", flush=True)

    # ---------------- direct Decimal80 trie over full D27 ----------------
    print("\n--- direct Decimal80 trie over full D27 (independent of additivity) ---",
          flush=True)
    t0 = time.time()
    td80 = L.trie_decimal(Dp, prec=80, want_levels=True)
    print(f"[n27] direct Decimal80 trie wall {time.time()-t0:.1f}s", flush=True)
    d80 = {k: (fmt(v) if isinstance(v, Decimal) else v) for k, v in td80.items()
           if k != "levels"}
    res80 = {}
    maxres = Decimal(0)
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        if k in d80 and k in pred:
            r = abs(Decimal(d80[k]) - pred[k])
            res80[k] = fmt(r)
            if r > maxres:
                maxres = r
    print(f"[n27] direct Decimal80 vs additive Decimal180: max abs residual = {fmt(maxres)}",
          flush=True)
    for k, r in res80.items():
        chk(f"n27_direct_decimal80_matches_additive_{k}",
            Decimal(r) < Decimal("1e-55"), f"|residual|={r[:55]}")
    chk("n27_direct_decimal80_R2_positive", td80["R2"] > 0, fmt(td80["R2"])[:70])
    chk("n27_direct_decimal80_Rphi_positive", td80["R_phi"] > 0, fmt(td80["R_phi"])[:70])

    # per-level concat check at Decimal80
    td18_80 = L.trie_decimal(D18i, prec=80, want_levels=True)
    td9_80 = L.trie_decimal(D9i, prec=80, want_levels=True)
    lvl_res = {}
    for key in ("EP", "EL", "EC", "EH"):
        concat = list(td18_80["levels"][key]) + list(td9_80["levels"][key])
        prod = list(td80["levels"][key])
        mr = max(abs(a - b) for a, b in zip(concat, prod))
        lvl_res[key] = fmt(mr)
        chk(f"n27_direct_decimal80_levels_{key}_concat_factors",
            mr < Decimal("1e-60"), f"max|residual|={fmt(mr)[:55]}")
    print("level-concat max residuals:", lvl_res, flush=True)

    # ---------------- interleaving invariance ----------------
    print("\n--- coordinate interleaving invariance (full float trie each) ---",
          flush=True)
    base_rp = tf["R_phi"]
    inter = []
    # deterministic order-preserving interleavings of A=0..17, B=18..26
    def make_interleave(rng=None, pattern=None):
        A = list(range(18))
        B = list(range(18, 27))
        out = []
        if pattern == "alternate_A_first":
            for i in range(18):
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
            # random merge preserving relative order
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
        rng = np.random.default_rng(930001 + s)
        orders.append((f"random_merge_seed_{930001+s}", make_interleave(rng=rng)))
    for name, order in orders:
        assert sorted(order) == list(range(27))
        # verify relative order within each factor preserved
        ra = [x for x in order if x < 18]
        rb = [x for x in order if x >= 18]
        assert ra == list(range(18)) and rb == list(range(18, 27))
        t0 = time.time()
        tfp = L.trie_float(Dp[:, order])
        drp = abs(tfp["R_phi"] - float(pred["R_phi"]))
        dr2 = abs(tfp["R2"] - float(pred["R2"]))
        ok = (drp <= 5e-9 * max(1.0, abs(base_rp))
              and dr2 <= 5e-9 * max(1.0, abs(float(pred["R2"]))))
        inter.append({"name": name, "order": order, "float": {
            k: float(tfp[k]) for k in ("R_phi", "R2", "R_J", "R_full")},
            "abs_diff_Rphi_vs_additive": drp, "abs_diff_R2_vs_additive": dr2,
            "matches_additive": bool(ok), "wall_seconds": round(time.time() - t0, 2)})
        chk(f"n27_interleaving_{name}_additive_neutral", ok,
            f"Rphi={tfp['R_phi']!r} dRphi={drp:.3e} dR2={dr2:.3e}")
        print(f"[interleave] {name}: Rphi={tfp['R_phi']!r} dRphi={drp:.3e} "
              f"dR2={dr2:.3e} ({time.time()-t0:.1f}s)", flush=True)
    # sensitivity control: a permutation changing within-factor order
    rng = np.random.default_rng(930051)
    shuf = list(map(int, rng.permutation(27)))
    tf_shuf = L.trie_float(Dp[:, shuf])
    shuf_delta = float(tf_shuf["R_phi"]) - float(pred["R_phi"])
    print(f"[control] arbitrary coordinate shuffle: Rphi={tf_shuf['R_phi']!r} "
          f"delta={shuf_delta:.6e}", flush=True)

    # ---------------- assemble output ----------------
    factor_cache = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "n9": {"K": K9, "D": 47, "pivots": f9["pivots"],
               "decimal180": {k: f9["decimal180"][k] for k in DEC_KEYS if k in f9["decimal180"]},
               "float_R_phi": f9["float"]["R_phi"]},
        "n18": {"K": K18, "D": 2069, "pivots": f18["pivots"],
                "decimal180": {k: f18["decimal180"][k] for k in DEC_KEYS if k in f18["decimal180"]},
                "float_R_phi": f18["float"]["R_phi"]},
        "n27_additive180": add,
    }
    (OUT / "ptc_phase93_factor_decimals.json").write_text(json.dumps(factor_cache, indent=1))

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase93_baseline_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "python": platform.python_version(), "numpy": np.__version__,
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "verdict": "PASS" if not fail else "FAIL",
        "checks": CHECKS,
        "baseline": {
            "n": 27, "K_rows": K27, "K_is_rref": True, "rank": 9,
            "pivots": piv,
            "hitting": {"A_full_7^9_direct": hA, "B_factor_outer_full": hB},
            "D": rec_Dp,
            "float_trie": {k: jnum(v) for k, v in tf.items()},
            "float_additive_prediction": float_pred,
            "float_vs_additive_abs_diffs": fdiff,
            "alt_dict_trie": alt,
            "additive_decimal180": add,
            "additive_decimal180_extra": {"H": fmt(pred["H"]), "lnZ": fmt(pred["lnZ"])},
            "brief_prefix_checks": prefix_results,
            "direct_decimal80": d80,
            "direct_decimal80_vs_additive_residuals": res80,
            "direct_decimal80_max_residual": fmt(maxres),
            "direct_decimal80_level_concat_residuals": lvl_res,
            "interleavings": inter,
            "arbitrary_coordinate_shuffle_control": {
                "order": shuf, "float": {k: float(tf_shuf[k]) for k in
                                          ("R_phi", "R2", "R_J", "R_full")},
                "delta_Rphi_vs_record": shuf_delta,
                "note": "changes within-factor relative order; sensitivity only"},
            "record_comparison": {
                "archived_n27_record_n21_plus_n6": P93.OLD_N27_RECORD_DEC,
                "computed_Rphi": add["R_phi"],
                "delta_vs_archive": fmt(delta_old),
                "brief_delta_prefix": P93.OLD_N27_DELTA_BRIEF_PREFIX,
                "strictly_lower_than_archive": strict_lower,
                "phase90_audited_agreement_maxdiff": fmt(diff90),
            },
            "comparison_to_phase90_audited_n27": {
                "Rphi_diff": fmt(pred["R_phi"] - Decimal(p90_n27))},
        },
        "factors": {
            "n9": {k: v for k, v in f9.items() if not k.startswith("_")},
            "n18": {k: v for k, v in f18.items() if not k.startswith("_")},
        },
        "provenance_crosschecks": prov,
    }
    text = json.dumps(L.strip_private(out), indent=1)
    # Decimal -> str inside factor recs too
    (OUT / "ptc_phase93_baseline_audit.json").write_text(text)
    print("\n" + "=" * 100)
    print(f"BASELINE AUDIT: {out['verdict']}  checks {out['checks_passed']}/{out['checks_total']} "
          f"failed={out['checks_failed']}  wall={out['wall_seconds']}s")
    print(f"Rphi Decimal180: {add['R_phi']}")
    print(f"R2   Decimal180: {add['R2']}")
    print(f"delta vs old n27: {fmt(delta_old)}  (strictly lower={strict_lower})")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
