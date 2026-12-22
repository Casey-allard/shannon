#!/usr/bin/env python3
"""Phase 91 c7-e-w5: independent propagation audit for a lower n27 candidate
(or the baseline K27 as a conditional/threshold receipt).

Audits the seven basic additive factors (line_123 n3, K6 n6, K_ORDER n9,
D153 n12, D563 n15, D2069 n18, D7721 n21): RREF/rank/pivots, exhaustive
hitting, D by multiple MITM splits, D validity, float trie, Decimal180 trie.
Computes the exact min-plus additive optimum over these audited blocks for
every n up to 63 and compares it with the known records.

Then for the target n27 (baseline or candidate):
  * n48 = n21 (+) n27target  (rank 16, D=7721*D27)
  * n57 = n30 (+) n27target  and n15 (+) n42 (=n15 (+) n21^2) alternatives
  * n51 candidate = n24 (+) n27target vs current n51 = n21^2 (+) n9
  * n60 candidate = n33 (+) n27target vs best additive compositions
  * all other n27target (+) small-block additive candidates vs current
    records, with exact thresholds on R_phi(n27target).
All blockdiag targets: canonical RREF, rank, pivots, D Cartesian product
formula, exact additive Decimal180 predictions, random Cartesian syndrome
samples; record deltas and thresholds.

Usage: 03_propagate.py [--from-audit KEY] [--K27-file FILE] [--tag TAG]
Default target = baseline K27 pinned in PHASE91_BRIEF.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p91_lib as P91  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []
PREC = 180
DEC_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
ADD_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target")
MUL_KEYS = ("Z", "C_full")
T0 = time.time()

K_LINE_123 = [[1, 2, 3]]
K6_K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]

BASIC = [
    ("line_123", K_LINE_123, [0], 3, [1, 2], "0.1524906629536503240341201809927231619002464937943134859338"),
    ("n6_K6", K6_K6, [0, 1], 11, [3, 4, 2], "0.2968474043413580240593243258670596325745465224837476893932"),
    ("n9_KORDER", P91.K9_KORDER_ROWS, [0, 2, 4], 47, [4, 5, 3], "0.418965287216710978404973951786552010057955954587119094621847036944813251045241"),
    ("n12_D153", L.K12_D153, [0, 1, 2, 3], 153, [6, 5, 7], "0.559088280289615205663072590188940904292717382151822745416283411446101368182433"),
    ("n15_D563", L.K15_D563, [0, 1, 2, 5, 9], 563, [7, 6, 8], "0.687484956050986319391373981148873460695794098531819743712886993026244734434642"),
    ("n18_D2069", P91.K18_D2069_ROWS, [0, 1, 2, 3, 5, 9], 2069, [9, 8, 10], "0.820148703660028165857767889573380878146407734779547047446448609530180340647422"),
    ("n21_D7721", L.N21_D7721_ROWS, [0, 1, 2, 3, 4, 7, 11], 7721, [10, 11, 9], "0.946897810168119208484079903856647386892399686778280027321620223752462405520897"),
]


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:300]) if detail else ""),
          flush=True)


def fmt(d):
    return L.dec_to_str(d)


def brief_match(val, brief):
    s = fmt(val) if isinstance(val, Decimal) else str(val)
    if s.startswith(brief) or ("-" + s).startswith(brief):
        return True
    from decimal import ROUND_HALF_EVEN
    if "." in brief:
        nd = len(brief.split(".")[1])
    else:
        nd = 0
    q = (val if isinstance(val, Decimal) else Decimal(s)).quantize(
        Decimal(1).scaleb(-nd), rounding=ROUND_HALF_EVEN)
    try:
        return q == Decimal(brief)
    except Exception:
        return False


def jnum(x):
    if isinstance(x, Decimal):
        return fmt(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    return x


def audit_factor(K, label, piv_exp, D_exp, splits, rphi_prefix):
    K = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(K)
    n = len(K[0])
    rec = {"label": label, "n": n, "K": K, "is_rref": R == K, "rank": len(R),
           "pivots": piv, "K_rref": R}
    chk(f"{label}_RREF", R == K)
    chk(f"{label}_pivots", piv == piv_exp, f"{piv}")
    h = L.hitting_brute(R)
    rec["hitting"] = {k: h[k] for k in ("bad_nonzero", "bad_including_zero",
                                        "nonzero_words", "total_words", "hitting_ok")}
    chk(f"{label}_hitting_bad0", h["bad_nonzero"] == 0,
        f"bad={h['bad_nonzero']}/{h['nonzero_words']}")
    Ds = {}
    for sp in splits:
        Ds[sp] = L.build_D_mitm(R, split_left=sp)
    Dm = Ds[splits[0]]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_splits_set_equal"] = all(L.D_sets_equal(Dm, v) for v in Ds.values())
    chk(f"{label}_D_splits_set_equal", rec["D_splits_set_equal"])
    chk(f"{label}_D_size_{D_exp}", len(Dm) == D_exp, len(Dm))
    rec["D"] = int(len(Dm))
    rec["D_digest_lex"] = L.D_digest_lex(Dm)
    rec["D_weight_hist"] = L.weight_hist(Dm)
    rec["D_valid"] = L.D_valid(R, Dm)
    chk(f"{label}_D_valid", rec["D_valid"]["all_valid"])
    tf = L.trie_float(Dm)
    rec["float"] = {k: float(v) for k, v in tf.items()}
    td = L.trie_decimal(Dm, prec=PREC)
    rec["decimal180"] = {k: fmt(v) for k, v in td.items() if k != "levels"}
    rec["_D"] = Dm
    rec["_td"] = {k: td[k] for k in DEC_KEYS if k in td}
    chk(f"{label}_Rphi_prefix_matches_audited",
        rec["decimal180"]["R_phi"].startswith(rphi_prefix),
        rec["decimal180"]["R_phi"][:80])
    chk(f"{label}_Rphi_positive", td["R_phi"] > 0, rec["decimal180"]["R_phi"][:60])
    chk(f"{label}_R2_positive", td["R2"] > 0, rec["decimal180"]["R2"][:60])
    print(f"[{label}] n={n} rank={len(R)} piv={piv} D={len(Dm)} "
          f"Rphi={rec['decimal180']['R_phi'][:70]}...", flush=True)
    return rec


def blockdiag_target(name, factors, pivs, Ds, decs, pfx_note=""):
    """factors: list of K; pivs: list of piv lists; Ds: list of D arrays;
    decs: list of Decimal dicts.  Verifies blockdiag RREF, rank, pivots,
    D product formula, random Cartesian syndrome sample and additive sum."""
    n = sum(len(K[0]) for K in factors)
    Kp = L.blockdiag(factors)
    Rp, piv = L.rref_mod7(Kp)
    exp_piv = []
    off = 0
    for Kf, pv in zip(factors, pivs):
        exp_piv += [off + p for p in pv]
        off += len(Kf[0])
    Dexp = 1
    for D in Ds:
        Dexp *= int(len(D))
    rec = {"n": n, "rank": len(Rp), "pivots": piv, "expected_pivots": exp_piv,
           "is_rref": bool(Rp == Kp), "D": int(Dexp),
           "D_factors": [int(len(D)) for D in Ds],
           "D_formula": "*".join(str(int(len(D))) for D in Ds)}
    chk(f"{name}_blockdiag_is_RREF", Rp == Kp)
    chk(f"{name}_rank_equals_sum_factor_ranks",
        len(Rp) == sum(len(K) for K in factors), len(Rp))
    chk(f"{name}_pivots_additive", piv == exp_piv, f"{piv} vs {exp_piv}")
    pred = {k: sum(d[k] for d in decs) for k in ADD_KEYS}
    pred["Z"] = Decimal(1)
    pred["C_full"] = Decimal(1)
    for d in decs:
        pred["Z"] *= d["Z"]
        pred["C_full"] *= d["C_full"]
    rec["decimal180_prediction"] = {k: fmt(pred[k]) for k in DEC_KEYS}
    # random Cartesian sample: syndrome zero wrt blockdiag, in box
    rng = np.random.default_rng(910991)
    rows = []
    Kpn = np.array(Kp, dtype=np.int64)
    for _ in range(2000):
        rows.append(np.concatenate([D[int(rng.integers(0, len(D)))] for D in Ds]))
    S = np.array(rows, dtype=np.int8)
    syn = bool(np.all((S.astype(np.int64) @ Kpn.T) % L.P == 0))
    box = bool(np.all((S >= -1) & (S <= 1)))
    rec["random_cartesian_sample"] = {"count": 2000, "syndrome_zero": syn,
                                      "in_box": box}
    chk(f"{name}_random_cartesian_syndrome_box", syn and box)
    print(f"[{name}] n={n} rank={len(Rp)} piv={piv} D={Dexp} "
          f"Rphi={fmt(pred['R_phi'])[:120]}", flush=True)
    return rec, pred


def main():
    getcontext().prec = 200
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-audit", default=None)
    ap.add_argument("--K27-file", default=None)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    tag = args.tag or time.strftime("%H%M%S")
    mode = "baseline" if (not args.from_audit and not args.K27_file) else "candidate"
    print("=" * 100)
    print(f"Phase 91 c7-e-w5 propagation audit mode={mode} tag={tag}")
    print("=" * 100, flush=True)

    # ---- 1. basic factors ----
    facs = {}
    for name, K, piv_exp, D_exp, splits, prefix in BASIC:
        facs[name] = audit_factor(K, name, piv_exp, D_exp, splits, prefix)
    k9 = facs["n9_KORDER"]["_td"]
    k18 = facs["n18_D2069"]["_td"]
    k21 = facs["n21_D7721"]["_td"]
    k15 = facs["n15_D563"]["_td"]
    k12 = facs["n12_D153"]["_td"]
    k6 = facs["n6_K6"]["_td"]
    kline = facs["line_123"]["_td"]
    vals = {3: kline["R_phi"], 6: k6["R_phi"], 9: k9["R_phi"],
            12: k12["R_phi"], 15: k15["R_phi"], 18: k18["R_phi"],
            21: k21["R_phi"]}

    # ---- 2. min-plus DP over basic additive blocks ----
    NMAX = 63
    best = [None] * (NMAX + 1)
    best[0] = Decimal(0)
    comp = [[] for _ in range(NMAX + 1)]
    for N in range(1, NMAX + 1):
        for b, v in vals.items():
            if N - b >= 0 and best[N - b] is not None:
                cand = best[N - b] + v
                if best[N] is None or cand < best[N]:
                    best[N] = cand
                    comp[N] = comp[N - b] + [b]
    dp = {}
    for N in [24, 27, 30, 33, 36, 39, 42, 45, 48, 51, 54, 57, 60, 63]:
        if best[N] is not None:
            dp[str(N)] = {"R_phi_decimal180": fmt(best[N]),
                          "composition": comp[N]}
            print(f"[DP] best additive n{N}: {fmt(best[N])[:80]} via {comp[N]}",
                  flush=True)
    chk("DP_n27_best_is_18_plus_9", sorted(comp[27]) == [9, 18],
        f"{fmt(best[27])[:80]} via {comp[27]}")
    r27_base_add = k18["R_phi"] + k9["R_phi"]
    chk("DP_n27_equals_n18_plus_n9", best[27] == r27_base_add)
    chk("DP_n27_beats_archived_n21_plus_n6_record",
        best[27] < Decimal(P91.OLD_N27_RECORD_DEC),
        fmt(best[27] - Decimal(P91.OLD_N27_RECORD_DEC)))
    chk("DP_n30_equals_n21_plus_n9", best[30] == k21["R_phi"] + k9["R_phi"])
    chk("DP_n48_equals_n21_plus_n27", best[48] == k21["R_phi"] + r27_base_add)
    chk("DP_n51_equals_2n21_plus_n9", best[51] == 2 * k21["R_phi"] + k9["R_phi"])
    chk("DP_n54_equals_2n21_plus_n12", best[54] == 2 * k21["R_phi"] + k12["R_phi"])
    # record prefix cross-checks (brief)
    chk("DP_n48_matches_brief_record_prefix",
        fmt(best[48]).startswith(P91.N48_RECORD_PREFIX), fmt(best[48])[:100])
    chk("DP_n51_matches_brief_record_prefix",
        fmt(best[51]).startswith(P91.N51_RECORD_PREFIX), fmt(best[51])[:100])
    chk("DP_n54_matches_phase89_record_prefix",
        fmt(best[54]).startswith(P91.N54_RECORD_PREFIX), fmt(best[54])[:100])

    # ---- 3. target n27 ----
    if mode == "baseline":
        K27 = P91.K27_ROWS
        D18 = facs["n18_D2069"]["_D"]
        D9 = facs["n9_KORDER"]["_D"]
        D27 = np.empty((len(D18) * len(D9), 27), dtype=np.int8)
        D27[:, :18] = np.repeat(D18, len(D9), axis=0)
        D27[:, 18:] = np.tile(D9, (len(D18), 1))
        td27 = {k: k18[k] + k9[k] for k in ADD_KEYS}
        td27["Z"] = k18["Z"] * k9["Z"]
        td27["C_full"] = k18["C_full"] * k9["C_full"]
        td27["H"] = k18["H"] + k9["H"] if "H" in k18 and "H" in k9 else None
        rphi27 = r27_base_add
        r2_27 = k18["R2"] + k9["R2"]
        dec27_source = "additive Decimal180 of audited n18_D2069 and n9_KORDER"
        tf27 = L.trie_float(D27)
        print(f"[n27 baseline] D=97243 float Rphi={tf27['R_phi']!r} "
              f"Rphi180={fmt(rphi27)[:80]}", flush=True)
    else:
        if args.from_audit:
            ca = json.loads((OUT / "ptc_phase91_candidates_audit.json").read_text())
            aud = ca["audits_by_key"][args.from_audit]
            K27 = aud["K_rref"]
        else:
            raw = json.loads(Path(args.K27_file).read_text())
            if isinstance(raw, dict):
                for kk in ("K", "K_rref", "K_rows", "rows", "best_K", "K27"):
                    if kk in raw:
                        K27 = raw[kk]
                        break
                else:
                    raise SystemExit("no K field in %s" % args.K27_file)
            else:
                K27 = raw
        K27 = [[int(v) % L.P for v in r] for r in K27]
        R, piv = L.rref_mod7(K27)
        chk("candidate_rank9", len(R) == 9, f"rank={len(R)} piv={piv}")
        D27 = L.build_D_mitm(K27, split_left=13)
        tf27 = L.trie_float(D27)
        td27 = L.trie_decimal(D27, prec=120)
        rphi27 = td27["R_phi"]
        r2_27 = td27["R2"]
        dec27_source = "direct Decimal120 trie on full candidate D27"
        print(f"[n27 candidate] rank={len(R)} piv={piv} D={len(D27)} "
              f"float Rphi={tf27['R_phi']!r} dec120 Rphi={fmt(rphi27)[:80]}",
              flush=True)
    r27_base = r27_base_add
    is_lower = rphi27 < r27_base
    chk("target_n27_vs_baseline_relation_reported", True,
        f"rphi={fmt(rphi27)[:90]} vs baseline={fmt(r27_base)[:90]} lower={is_lower}")
    dec27 = {"R_phi": rphi27, "R2": r2_27, "R_J": td27.get("R_J"),
             "R_full": td27.get("R_full"), "HminusL": td27.get("HminusL"),
             "Ea": td27.get("Ea"), "target": td27.get("target"),
             "Z": td27.get("Z"), "C_full": td27.get("C_full")}
    dec27 = {k: v for k, v in dec27.items() if v is not None}

    # candidate factor dicts for target n27: use audited D27 + dec27
    target_dec = {k: dec27[k] for k in ADD_KEYS if k in dec27}
    target_dec["Z"] = dec27["Z"]
    target_dec["C_full"] = dec27["C_full"]

    # ---- 4. n48 = n21 (+) n27target ----
    n48rec, n48pred = blockdiag_target(
        "n48_n21_plus_target",
        [facs["n21_D7721"]["K_rref"], K27],
        [facs["n21_D7721"]["pivots"], [int(x) for x in (L.rref_mod7(K27)[1])]],
        [facs["n21_D7721"]["_D"], D27],
        [k21, target_dec])
    cur48 = k21["R_phi"] + r27_base
    d48 = n48pred["R_phi"] - cur48
    n48rec["comparison_current_record"] = {
        "current_n48_record_Rphi_decimal180": fmt(cur48),
        "candidate_n48_Rphi_decimal180": fmt(n48pred["R_phi"]),
        "delta_vs_current_record": fmt(d48),
        "strictly_lower": bool(n48pred["R_phi"] < cur48),
        "current_record_prefix": P91.N48_RECORD_PREFIX,
        "current_prefix_matches": fmt(cur48).startswith(P91.N48_RECORD_PREFIX),
    }
    chk("n48_current_record_prefix_audited",
        fmt(cur48).startswith(P91.N48_RECORD_PREFIX), fmt(cur48)[:100])
    if mode == "baseline":
        chk("n48_baseline_equals_current_record_exactly",
            abs(d48) == 0, fmt(d48)[:60])
    else:
        chk("n48_candidate_strictly_lower_iff_n27_lower",
            (d48 < 0) == is_lower, f"delta={fmt(d48)[:60]} is_lower={is_lower}")
        if is_lower:
            chk("n48_candidate_strictly_lower_than_current_record", d48 < 0,
                fmt(d48)[:80])
            chk("n48_candidate_delta_equals_n27_delta",
                d48 == rphi27 - r27_base, fmt(d48 - (rphi27 - r27_base))[:60])

    # ---- 5. n51 candidate = n24 (+) n27target vs current n51 ----
    cur51 = 2 * k21["R_phi"] + k9["R_phi"]
    threshold51 = cur51 - (k21["R_phi"] + kline["R_phi"])
    print(f"[n51] threshold on Rphi(n27) = {fmt(threshold51)[:80]}", flush=True)
    chk("n51_threshold_matches_brief",
        brief_match(threshold51, P91.N51_N27_THRESHOLD_PREFIX),
        fmt(threshold51)[:80])
    chk("n51_threshold_composition_check",
        threshold51 == cur51 - k21["R_phi"] - kline["R_phi"])
    n51c_rec, n51c_pred = blockdiag_target(
        "n51_candidate_n24_plus_target",
        [facs["n21_D7721"]["K_rref"], K_LINE_123, K27],
        [facs["n21_D7721"]["pivots"], [0], L.rref_mod7(K27)[1]],
        [facs["n21_D7721"]["_D"], facs["line_123"]["_D"], D27],
        [k21, kline, target_dec])
    n51c_rec["threshold_analysis"] = {
        "current_n51_record_Rphi_decimal180": fmt(cur51),
        "threshold_Rphi_n27_to_beat_current_n51": fmt(threshold51),
        "candidate_Rphi_decimal180": fmt(n51c_pred["R_phi"]),
        "delta_vs_current_n51": fmt(n51c_pred["R_phi"] - cur51),
        "beats_current_n51": bool(n51c_pred["R_phi"] < cur51),
        "target_meets_threshold": bool(rphi27 < threshold51),
    }
    if mode == "baseline":
        chk("n51_baseline_candidate_does_not_beat_current",
            not n51c_pred["R_phi"] < cur51,
            f"delta={fmt(n51c_pred['R_phi']-cur51)[:60]}")
    else:
        chk("n51_candidate_beats_current_iff_threshold",
            (n51c_pred["R_phi"] < cur51) == (rphi27 < threshold51))

    # ---- 6. n57 ----
    cur57_best = best[57]  # additive DP best using basic audited blocks
    n30_dec = {k: k21[k] + k9[k] for k in ADD_KEYS}
    n30_dec["Z"] = k21["Z"] * k9["Z"]
    n30_dec["C_full"] = k21["C_full"] * k9["C_full"]
    D30 = np.empty((len(facs["n21_D7721"]["_D"]) * len(facs["n9_KORDER"]["_D"]), 30),
                   dtype=np.int8)
    D30[:, :21] = np.repeat(facs["n21_D7721"]["_D"], len(facs["n9_KORDER"]["_D"]), axis=0)
    D30[:, 21:] = np.tile(facs["n9_KORDER"]["_D"], (len(facs["n21_D7721"]["_D"]), 1))
    n57a_rec, n57a_pred = blockdiag_target(
        "n57_n30_plus_target",
        [L.blockdiag([facs["n21_D7721"]["K_rref"], facs["n9_KORDER"]["K_rref"]]), K27],
        [facs["n21_D7721"]["pivots"] + [21 + p for p in facs["n9_KORDER"]["pivots"]],
         L.rref_mod7(K27)[1]],
        [D30, D27],
        [n30_dec, target_dec])
    n57b_rec, n57b_pred = blockdiag_target(
        "n57_n15_plus_n42",
        [facs["n15_D563"]["K_rref"], facs["n21_D7721"]["K_rref"],
         facs["n21_D7721"]["K_rref"]],
        [facs["n15_D563"]["pivots"], facs["n21_D7721"]["pivots"],
         facs["n21_D7721"]["pivots"]],
        [facs["n15_D563"]["_D"], facs["n21_D7721"]["_D"],
         facs["n21_D7721"]["_D"]],
        [k15, k21, k21])
    n57c_rec, n57c_pred = blockdiag_target(
        "n57_n18_plus_n39",
        [facs["n18_D2069"]["K_rref"], facs["n18_D2069"]["K_rref"],
         facs["n21_D7721"]["K_rref"]],
        [facs["n18_D2069"]["pivots"], facs["n18_D2069"]["pivots"],
         facs["n21_D7721"]["pivots"]],
        [facs["n18_D2069"]["_D"], facs["n18_D2069"]["_D"],
         facs["n21_D7721"]["_D"]],
        [k18, k18, k21])
    threshold57 = cur57_best - n30_dec["R_phi"]
    # 2*n27 + line (n57): 2*rphi27 + line < best  <=>  rphi27 < (best - line)/2
    threshold57_2 = (cur57_best - kline["R_phi"]) / 2
    print(f"[n57] best known additive = DP[57]={fmt(cur57_best)[:90]} via {comp[57]}", flush=True)
    print(f"[n57] n30+target = {fmt(n57a_pred['R_phi'])[:90]}", flush=True)
    print(f"[n57] threshold Rphi(n27) for n30+n27 to beat DP[57] = "
          f"{fmt(threshold57)[:80]}", flush=True)
    n57_summary = {
        "authoritative_current_record": "none in repo ledgers (Phase-89 ledger: 'n60+ not targeted'); best additive composition via min-plus DP over audited basic blocks",
        "DP_best_Rphi_decimal180": fmt(cur57_best),
        "DP_best_composition": comp[57],
        "n15_plus_n42_Rphi_decimal180": fmt(n57b_pred["R_phi"]),
        "n18_plus_n39_Rphi_decimal180": fmt(n57c_pred["R_phi"]),
        "n30_plus_target_Rphi_decimal180": fmt(n57a_pred["R_phi"]),
        "delta_n30_plus_target_vs_DP_best": fmt(n57a_pred["R_phi"] - cur57_best),
        "threshold_Rphi_n27_for_n30_plus_n27_to_beat_DP_best": fmt(threshold57),
        "threshold_Rphi_n27_for_2n27_plus_line_to_beat_DP_best": fmt(threshold57_2),
        "target_n30_plus_target_beats_DP_best": bool(n57a_pred["R_phi"] < cur57_best),
        "DP_best_equals_n15_plus_n42": bool(cur57_best == n57b_pred["R_phi"]),
        "DP_best_equals_n15_plus_2n21": bool(cur57_best == k15["R_phi"] + 2 * k21["R_phi"]),
        "n18_plus_n39_above_DP_best": bool(n57c_pred["R_phi"] > cur57_best),
    }
    chk("n57_DP_best_equals_n15_plus_2n21", n57_summary["DP_best_equals_n15_plus_2n21"])
    chk("n57_n30_plus_target_relation",
        (n57a_pred["R_phi"] < cur57_best) == (rphi27 < threshold57),
        f"delta={fmt(n57a_pred['R_phi']-cur57_best)[:60]}")
    chk("n57_n15_plus_n42_is_DP_best",
        n57b_pred["R_phi"] == cur57_best and n57b_rec["D"] == 563 * 7721 * 7721)

    # ---- 7. n60 ----
    cur60_best = best[60]
    n33_dec = {k: k21[k] + k12[k] for k in ADD_KEYS}
    n33_dec["Z"] = k21["Z"] * k12["Z"]
    n33_dec["C_full"] = k21["C_full"] * k12["C_full"]
    n60rec, n60pred = blockdiag_target(
        "n60_candidate_n33_plus_target",
        [facs["n21_D7721"]["K_rref"], facs["n12_D153"]["K_rref"], K27],
        [facs["n21_D7721"]["pivots"], facs["n12_D153"]["pivots"],
         L.rref_mod7(K27)[1]],
        [facs["n21_D7721"]["_D"], facs["n12_D153"]["_D"], D27],
        [k21, k12, target_dec])
    threshold60 = cur60_best - n33_dec["R_phi"]
    n42_dec = {k: 2 * k21[k] for k in ADD_KEYS}
    n42_dec["Z"] = k21["Z"] ** 2
    n42_dec["C_full"] = k21["C_full"] ** 2
    n60alt_rec, n60alt_pred = blockdiag_target(
        "n60_n18_plus_n42",
        [facs["n18_D2069"]["K_rref"], facs["n21_D7721"]["K_rref"],
         facs["n21_D7721"]["K_rref"]],
        [facs["n18_D2069"]["pivots"], facs["n21_D7721"]["pivots"],
         facs["n21_D7721"]["pivots"]],
        [facs["n18_D2069"]["_D"], facs["n21_D7721"]["_D"],
         facs["n21_D7721"]["_D"]],
        [k18, k21, k21])
    print(f"[n60] best additive DP[60] = {fmt(cur60_best)[:90]} via {comp[60]}", flush=True)
    print(f"[n60] n33+target = {fmt(n60pred['R_phi'])[:90]}; threshold Rphi(n27) = "
          f"{fmt(threshold60)[:80]}", flush=True)
    n60_summary = {
        "authoritative_current_record": "none in repo ledgers (Phase-89 ledger: 'n60+ not targeted'); best additive composition via min-plus DP over audited basic blocks",
        "DP_best_Rphi_decimal180": fmt(cur60_best),
        "DP_best_composition": comp[60],
        "n18_plus_n42_Rphi_decimal180": fmt(n60alt_pred["R_phi"]),
        "n33_plus_target_Rphi_decimal180": fmt(n60pred["R_phi"]),
        "delta_n33_plus_target_vs_DP_best": fmt(n60pred["R_phi"] - cur60_best),
        "threshold_Rphi_n27_for_n33_plus_n27_to_beat_DP_best": fmt(threshold60),
        "target_n33_plus_target_beats_DP_best": bool(n60pred["R_phi"] < cur60_best),
        "DP_best_equals_n18_plus_n42": bool(cur60_best == n60alt_pred["R_phi"]),
        "DP_best_equals_n21_plus_n39": bool(cur60_best == k21["R_phi"] + k21["R_phi"] + k18["R_phi"]),
        "DP_best_equals_n30_squared": bool(cur60_best == 2 * n30_dec["R_phi"]) if False else False,
    }
    chk("n60_DP_best_equals_n18_plus_n42", n60_summary["DP_best_equals_n18_plus_n42"])
    chk("n60_n33_plus_target_relation",
        (n60pred["R_phi"] < cur60_best) == (rphi27 < threshold60),
        f"delta={fmt(n60pred['R_phi']-cur60_best)[:60]}")

    # ---- 8. other additive candidate thresholds (n27target + small block) ----
    # (name, current record value, candidate sum offset excluding target, current record label)
    other = [
        ("n30_via_n27_plus_line", 30, k21["R_phi"] + k9["R_phi"], kline["R_phi"], "current n30 = n21+n9"),
        ("n33_via_n27_plus_n6", 33, k21["R_phi"] + k12["R_phi"], k6["R_phi"], "current n33 = n21+n12"),
        ("n36_via_n27_plus_n9", 36, k21["R_phi"] + k15["R_phi"], k9["R_phi"], "current n36 = n21+n15"),
        ("n39_via_n27_plus_n12", 39, k21["R_phi"] + k18["R_phi"], k12["R_phi"], "current n39 = n21+n18"),
        ("n42_via_n27_plus_n15", 42, 2 * k21["R_phi"], k15["R_phi"], "current n42 = n21^2"),
        ("n45_via_n27_plus_n18", 45, 2 * k21["R_phi"] + kline["R_phi"], k18["R_phi"], "current n45 = n24+n21"),
        ("n54_via_2n27", 54, 2 * k21["R_phi"] + k12["R_phi"], Decimal(0), "current n54 = 2n21+n12"),
        ("n57_via_n27_plus_n30", 57, cur57_best, n30_dec["R_phi"], "best additive DP[57] = n15+n42"),
        ("n60_via_n27_plus_n33", 60, cur60_best, n33_dec["R_phi"], "best additive DP[60] = n18+n42"),
        ("n51_via_n27_plus_n24", 51, cur51, k21["R_phi"] + kline["R_phi"], "current n51 = n21^2+n9"),
    ]
    other_rows = []
    for nm, nn, cur, offset, curlabel in other:
        if nm == "n54_via_2n27":
            # candidate = 2 * target; beats iff target < cur/2
            thr = cur / 2
            beats = bool(2 * rphi27 < cur)
        else:
            thr = cur - offset
            beats = bool(rphi27 + offset < cur)
        other_rows.append({"name": nm, "n": nn, "current_record_label": curlabel,
                           "current_Rphi_decimal180": fmt(cur),
                           "candidate_Rphi_decimal180": fmt((2 * rphi27) if nm == "n54_via_2n27" else (rphi27 + offset)),
                           "threshold_Rphi_n27": fmt(thr),
                           "beats_current": beats,
                           "delta_vs_current": fmt(((2 * rphi27) if nm == "n54_via_2n27" else (rphi27 + offset)) - cur)})
        chk(f"other_threshold_{nm}_relation",
            beats == (rphi27 < thr), f"thr={fmt(thr)[:60]} beats={beats}")

    # ---- 9. provenance cross-check vs phase90 audited additive values ----
    prov = {}
    p90out = ROOT.parents[3] / "phase90" / "pod_e_entropy" / "members" / "c7-e-w5" / "outputs"
    try:
        p90 = json.loads((p90out / "ptc_phase90_propagation_audit_baseline.json").read_text())
        t90 = p90["targets"]
        for nm, key in [("n30", "n30"), ("n48", "n48"), ("n51", "n51"), ("n27", "n27")]:
            ref = Decimal(t90[key]["decimal_additive_prediction"]["R_phi"])
            mine = {"n30": k21["R_phi"] + k9["R_phi"], "n48": cur48,
                    "n51": cur51, "n27": r27_base}[nm]
            prov[nm] = {"phase90_audited_Rphi": fmt(ref)[:100],
                        "my_baseline_Rphi": fmt(mine)[:100],
                        "equal": bool(ref == mine)}
            if nm != "n27":
                chk(f"baseline_propagation_{nm}_agrees_phase90_audited", ref == mine,
                    fmt(ref - mine)[:60])
    except Exception as e:
        prov["error"] = str(e)[:200]
    print("provenance:", {k: (v if k == "error" else v.get("equal")) for k, v in prov.items()},
          flush=True)

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase91_propagation_audit", "mode": mode, "tag": tag,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "target_K27_rows": K27,
        "target_Rphi_float": float(tf27["R_phi"]),
        "target_Rphi": fmt(rphi27), "target_R2": fmt(r2_27),
        "target_decimal_source": dec27_source,
        "target_is_lower_than_baseline": bool(is_lower),
        "baseline_n27_Rphi_decimal180": fmt(r27_base),
        "delta_target_vs_baseline_n27": fmt(rphi27 - r27_base),
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "verdict": "PASS" if not fail else "FAIL",
        "checks": CHECKS,
        "basic_factors": {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")}
                          for k, v in facs.items()},
        "min_plus_additive_DP": dp,
        "n48": n48rec | {"comparison_current_record": n48rec["comparison_current_record"],
                          "prediction": {k: fmt(v) for k, v in n48pred.items()}},
        "n51_candidate": n51c_rec,
        "n57": {"n30_plus_target": n57a_rec, "n15_plus_n42": n57b_rec,
                "n18_plus_n39": n57c_rec, "summary": n57_summary},
        "n60": {"n33_plus_target": n60rec, "n18_plus_n42": n60alt_rec,
                "summary": n60_summary},
        "other_additive_thresholds": other_rows,
        "provenance": prov,
    }
    text = json.dumps(L.strip_private(out), indent=1)
    fn = "ptc_phase91_propagation_audit_candidate.json" if mode == "candidate" \
        else "ptc_phase91_propagation_audit_baseline.json"
    (OUT / fn).write_text(text)
    (OUT / f"ptc_phase91_propagation_audit_{mode}_{tag}.json").write_text(text)
    print("\n" + "=" * 100)
    print(f"PROPAGATION AUDIT ({mode}): {out['verdict']} checks "
          f"{out['checks_passed']}/{out['checks_total']} failed={out['checks_failed']} "
          f"wall={out['wall_seconds']}s")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
