#!/usr/bin/env python3
"""Phase 94 c7-e-w5: independent propagation audit for the n30 target
(baseline K30 or any lower candidate).

Audits the seven basic additive factors (line_123 n3, K6 n6, K_ORDER n9,
D153 n12, D563 n15, D2069 n18, D7721 n21): RREF/rank/pivots, exhaustive
hitting, D by multiple MITM splits, D validity, float trie, Decimal180 trie
(fast exact trie).

Computes the min-plus additive optimum over these audited blocks for every n
up to NMAX and compares with the known records.  For the target n30:
  * n48 = n30target (+) n18  (rank 17, D = D30*2069)
  * n51 = n30target (+) n21  (rank 17, D = D30*7721)
  * periodic family n30target (+) k*n21 (k=0..5)
  * every n30target (+) basic block b (b=3..30 multiples of 3), including
    n42=n30+n12, n54=n30+n24, n57=n30+n27, n60=2*n30, with thresholds on
    Delta = Rphi(baseline n30) - Rphi(target n30) to beat each current
    additive-DP best.
All blockdiag targets: canonical RREF, rank, pivots, D Cartesian product
formula, exact additive Decimal180 predictions, random Cartesian syndrome
samples (full Cartesian D not materialized for big n).

Usage: 03_propagate.py [--from-audit KEY] [--K30-file FILE] [--tag TAG]
Default target = baseline K30 pinned in PHASE94_BRIEF.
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
import p94_lib as P94  # noqa: E402
import dec_fast as F  # noqa: E402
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
    ("n9_KORDER", P94.K9_KORDER_ROWS, [0, 2, 4], 47, [4, 5, 3], "0.418965287216710978404973951786552010057955954587119094621847036944813251045241"),
    ("n12_D153", L.K12_D153, [0, 1, 2, 3], 153, [6, 5, 7], "0.559088280289615205663072590188940904292717382151822745416283411446101368182433"),
    ("n15_D563", L.K15_D563, [0, 1, 2, 5, 9], 563, [7, 6, 8], "0.687484956050986319391373981148873460695794098531819743712886993026244734434642"),
    ("n18_D2069", L.K18_D2069_ROWS, [0, 1, 2, 3, 5, 9], 2069, [9, 8, 10], "0.820148703660028165857767889573380878146407734779547047446448609530180340647422"),
    ("n21_D7721", P94.K21_ROWS, [0, 1, 2, 3, 4, 7, 11], 7721, [10, 11, 9], "0.946897810168119208484079903856647386892399686778280027321620223752462405520897"),
]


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
    td = F.trie_decimal_fast(Dm, prec=PREC)
    rec["decimal180"] = {k: fmt(v) for k, v in td.items() if k != "levels"}
    rec["_D"] = Dm
    rec["_td"] = {k: td[k] for k in DEC_KEYS if k in td}
    rec["_td"]["H"] = td["H"]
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
    rng = np.random.default_rng(940991)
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
    getcontext().prec = 220
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-audit", default=None)
    ap.add_argument("--K30-file", default=None)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    tag = args.tag or time.strftime("%H%M%S")
    mode = "baseline" if (not args.from_audit and not args.K30_file) else "candidate"
    print("=" * 100)
    print(f"Phase 94 c7-e-w5 propagation audit mode={mode} tag={tag}")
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
    NMAX = 96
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
    for N in range(30, NMAX + 1, 3):
        if best[N] is not None:
            dp[str(N)] = {"R_phi_decimal180": fmt(best[N]),
                          "composition": comp[N]}
            print(f"[DP] best additive n{N}: {fmt(best[N])[:80]} via {comp[N]}",
                  flush=True)
    r30_base_add = k21["R_phi"] + k9["R_phi"]
    chk("DP_n30_equals_n21_plus_n9", best[30] == r30_base_add)
    chk("DP_n48_equals_n21_plus_n18_plus_n9",
        best[48] == k21["R_phi"] + k18["R_phi"] + k9["R_phi"])
    chk("DP_n51_equals_2n21_plus_n9", best[51] == 2 * k21["R_phi"] + k9["R_phi"])
    chk("DP_n54_equals_2n21_plus_n12", best[54] == 2 * k21["R_phi"] + k12["R_phi"])
    def same_prefix_dec(val, token, nd=150):
        return fmt(val).startswith(token[:nd])

    chk("DP_n30_matches_record_prefix",
        same_prefix_dec(best[30], P94.N30_RECORD_DEC), fmt(best[30])[:100])
    chk("DP_n48_matches_record_prefix",
        same_prefix_dec(best[48], P94.N48_RECORD_DEC), fmt(best[48])[:100])
    chk("DP_n51_matches_record_prefix",
        same_prefix_dec(best[51], P94.N51_RECORD_DEC), fmt(best[51])[:100])
    chk("DP_n54_matches_record_prefix",
        same_prefix_dec(best[54], P94.N54_RECORD_DEC), fmt(best[54])[:100])
    chk("DP_n57_matches_best_additive_constant",
        same_prefix_dec(best[57], P94.N57_BEST_ADDITIVE_DEC), fmt(best[57])[:100])
    chk("DP_n60_matches_best_additive_constant",
        same_prefix_dec(best[60], P94.N60_BEST_ADDITIVE_DEC), fmt(best[60])[:100])

    # ---- 3. target n30 ----
    D21 = facs["n21_D7721"]["_D"]
    D9 = facs["n9_KORDER"]["_D"]
    if mode == "baseline":
        K30 = P94.K30_ROWS
        D30 = np.empty((len(D21) * len(D9), 30), dtype=np.int8)
        D30[:, :21] = np.repeat(D21, len(D9), axis=0)
        D30[:, 21:] = np.tile(D9, (len(D21), 1))
        td30 = {k: k21[k] + k9[k] for k in ADD_KEYS}
        td30["Z"] = k21["Z"] * k9["Z"]
        td30["C_full"] = k21["C_full"] * k9["C_full"]
        td30["H"] = k21["H"] + k9["H"]
        r30 = td30["R_phi"]
        r2_30 = td30["R2"]
        dec30_source = "additive Decimal180 of audited n21_D7721 and n9_KORDER"
        tf30 = L.trie_float(D30)
        print(f"[n30 baseline] D={len(D30)} float Rphi={tf30['R_phi']!r} "
              f"Rphi180={fmt(r30)[:80]}", flush=True)
    else:
        reuse_aud = None
        if args.from_audit:
            ca = json.loads((OUT / "ptc_phase94_candidates_audit.json").read_text())
            aud = ca["audits_by_key"][args.from_audit]
            reuse_aud = aud
            K30 = aud["K_rref"]
        elif args.K30_file:
            raw = json.loads(Path(args.K30_file).read_text())
            if isinstance(raw, dict):
                for kk in ("K", "K_rref", "K_rows", "rows", "best_K", "K30"):
                    if kk in raw:
                        K30 = raw[kk]
                        break
                else:
                    raise SystemExit("no K field in %s" % args.K30_file)
            else:
                K30 = raw
        else:
            # default: the saved derived n30 candidate if present
            cands = sorted(OUT.glob("ptc_phase94_derived_n30_*.json"))
            if not cands:
                raise SystemExit("no derived candidate file; pass --K30-file")
            raw = json.loads(cands[0].read_text())
            K30 = raw.get("K_rref", raw.get("K"))
        K30 = [[int(v) % L.P for v in r] for r in K30]
        R, piv = L.rref_mod7(K30)
        chk("candidate_rank10", len(R) == 10, f"rank={len(R)} piv={piv}")
        D30 = P94.build_D_mitm_fast(K30, split_left=15)
        tf30 = L.trie_float(D30)
        if reuse_aud is not None and isinstance(reuse_aud.get("decimal120"), dict):
            dec = reuse_aud["decimal120"]
            td30 = {k: Decimal(str(dec[k])) for k in DEC_KEYS if k in dec}
            if "H" in dec:
                td30["H"] = Decimal(str(dec["H"]))
            r30 = td30["R_phi"]
            r2_30 = td30["R2"]
            dec30_source = ("reused independent poll Decimal120 trie (dec_fast) "
                            "on the full candidate D30")
        else:
            td30 = F.trie_decimal_fast(D30, prec=120)
            r30 = td30["R_phi"]
            r2_30 = td30["R2"]
            dec30_source = "direct Decimal120 trie (dec_fast) on full candidate D30"
        print(f"[n30 candidate] rank={len(R)} piv={piv} D={len(D30)} "
              f"float Rphi={tf30['R_phi']!r} dec120 Rphi={fmt(r30)[:80]}",
              flush=True)
    r30_base = r30_base_add
    delta = r30_base - r30
    is_lower = bool(r30 < r30_base)
    chk("target_n30_vs_baseline_relation_reported", True,
        f"rphi={fmt(r30)[:90]} vs baseline={fmt(r30_base)[:90]} lower={is_lower} delta={fmt(delta)[:60]}")
    dec30 = {k: td30[k] for k in DEC_KEYS if k in td30}
    dec30["H"] = td30.get("H")

    # ---- 4. n48 = n18 (+) n30target ----
    n48rec, n48pred = blockdiag_target(
        "n48_n18_plus_target",
        [facs["n18_D2069"]["K_rref"], K30],
        [facs["n18_D2069"]["pivots"], [int(x) for x in L.rref_mod7(K30)[1]]],
        [facs["n18_D2069"]["_D"], D30],
        [k18, dec30])
    cur48 = k18["R_phi"] + r30_base
    d48 = n48pred["R_phi"] - cur48
    n48rec["comparison_current_record"] = {
        "current_n48_record_Rphi_decimal180": fmt(cur48),
        "candidate_n48_Rphi_decimal180": fmt(n48pred["R_phi"]),
        "delta_vs_current_record": fmt(d48),
        "strictly_lower": bool(n48pred["R_phi"] < cur48),
    }
    chk("n48_current_record_equals_brief_prefix",
        fmt(cur48).startswith(P94.N48_RECORD_DEC[:150]), fmt(cur48)[:100])
    if mode == "baseline":
        chk("n48_baseline_equals_current_record_exactly", abs(d48) == 0,
            fmt(d48)[:60])
    else:
        chk("n48_candidate_strictly_lower_iff_n30_lower",
            (d48 < 0) == is_lower, f"delta={fmt(d48)[:60]} is_lower={is_lower}")
        if is_lower:
            chk("n48_candidate_strictly_lower_than_current_record", d48 < 0,
                fmt(d48)[:80])
            chk("n48_candidate_delta_equals_negative_n30_delta",
                d48 == r30 - r30_base, fmt(d48 - (r30 - r30_base))[:60])

    # ---- 5. n51 = n30target (+) n21 ----
    n51rec, n51pred = blockdiag_target(
        "n51_target_plus_n21",
        [K30, facs["n21_D7721"]["K_rref"]],
        [[int(x) for x in L.rref_mod7(K30)[1]], facs["n21_D7721"]["pivots"]],
        [D30, D21],
        [dec30, k21])
    cur51 = r30_base + k21["R_phi"]
    d51 = n51pred["R_phi"] - cur51
    n51rec["comparison_current_record"] = {
        "current_n51_record_Rphi_decimal180": fmt(cur51),
        "candidate_n51_Rphi_decimal180": fmt(n51pred["R_phi"]),
        "delta_vs_current_record": fmt(d51),
        "strictly_lower": bool(n51pred["R_phi"] < cur51),
    }
    chk("n51_current_record_equals_brief_prefix",
        fmt(cur51).startswith(P94.N51_RECORD_DEC[:150]), fmt(cur51)[:100])
    if mode == "baseline":
        chk("n51_baseline_equals_current_record_exactly", abs(d51) == 0,
            fmt(d51)[:60])
    else:
        chk("n51_candidate_strictly_lower_iff_n30_lower",
            (d51 < 0) == is_lower, f"delta={fmt(d51)[:60]} is_lower={is_lower}")
        if is_lower:
            chk("n51_candidate_strictly_lower_than_current_record", d51 < 0,
                fmt(d51)[:80])
            chk("n51_candidate_delta_equals_negative_n30_delta",
                d51 == r30 - r30_base, fmt(d51 - (r30 - r30_base))[:60])

    # ---- 6. periodic family n30target (+) k*n21, k=0..5 ----
    periodic = []
    for k in range(0, 6):
        nn = 30 + 21 * k
        if nn > NMAX:
            break
        cand = r30 + k * k21["R_phi"]
        curdp = best[nn]
        if k == 0:
            cand_comp = "target n30"
        else:
            cand_comp = f"target n30 + {k}*n21"
        periodic.append({
            "k": k, "n": nn, "candidate_composition": cand_comp,
            "candidate_Rphi_decimal180": fmt(cand),
            "DP_best_Rphi_decimal180": fmt(curdp),
            "DP_best_composition": comp[nn],
            "delta_vs_DP_best": fmt(cand - curdp),
            "beats_DP_best": bool(cand < curdp),
            "is_DP_best_equals_baseline_n30_plus_k_n21": bool(
                curdp == r30_base + k * k21["R_phi"]),
        })
        print(f"[periodic k={k}] n={nn}: cand={fmt(cand)[:80]} "
              f"DP={fmt(curdp)[:80]} comp={comp[nn]} "
              f"beats={cand < curdp}", flush=True)
    chk("periodic_k1_is_n51", periodic[1]["n"] == 51)
    chk("periodic_k0_equals_target_n30", periodic[0]["n"] == 30)
    if mode == "baseline":
        for row in periodic:
            chk(f"periodic_k{row['k']}_baseline_is_DP_best",
                row["is_DP_best_equals_baseline_n30_plus_k_n21"]
                and not row["beats_DP_best"],
                f"n={row['n']}")

    # ---- 7. all n30target (+) basic block compositions b=3..30 ----
    rows = []
    for b in range(3, 31, 3):
        nn = 30 + b
        if nn > NMAX:
            break
        offset = best[b] if b not in vals else vals[b]
        cand = r30 + offset
        curdp = best[nn]
        delta_thr = r30_base + offset - curdp  # improvement in n30 needed: cand < curdp
        row = {
            "b": b, "n": nn,
            "composition": f"target n30 + block b={b}",
            "target_Rphi_decimal180": fmt(r30),
            "offset_Rphi_decimal180": fmt(offset),
            "candidate_Rphi_decimal180": fmt(cand),
            "current_DP_best_Rphi_decimal180": fmt(curdp),
            "current_DP_best_composition": comp[nn],
            "delta_candidate_vs_current": fmt(cand - curdp),
            "beats_current_DP_best": bool(cand < curdp),
            "delta_Rphi_n30_improvement_needed_to_beat_current": fmt(delta_thr),
            "baseline_composition_equals_DP_best": bool(
                curdp == r30_base + offset),
        }
        rows.append(row)
        if b in (12, 15, 18, 21, 24, 27, 30):
            print(f"[n30+{b}=n{nn}] cand={fmt(cand)[:80]} curDP={fmt(curdp)[:80]} "
                  f"comp={comp[nn]} beats={cand < curdp} "
                  f"needImprovement>{fmt(delta_thr)[:50]}", flush=True)
    chk("composition_n42_n30_plus_n12_present",
        any(r["b"] == 12 and r["n"] == 42 for r in rows))
    chk("composition_n54_n30_plus_n24_present",
        any(r["b"] == 24 and r["n"] == 54 for r in rows))
    chk("composition_n57_n30_plus_n27_present",
        any(r["b"] == 27 and r["n"] == 57 for r in rows))
    chk("composition_n60_n30_plus_n30_present",
        any(r["b"] == 30 and r["n"] == 60 for r in rows))
    if mode == "candidate" and is_lower:
        improved = [r for r in rows if r["beats_current_DP_best"]]
        for r in improved:
            chk(f"composition_n{r['n']}_candidate_beats_current",
                r["beats_current_DP_best"], str(r["delta_candidate_vs_current"])[:70])

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase94_propagation_audit", "mode": mode, "tag": tag,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "target_K30_rows": K30,
        "target_Rphi_float": float(tf30["R_phi"]),
        "target_Rphi": fmt(r30), "target_R2": fmt(r2_30),
        "target_decimal_source": dec30_source,
        "target_is_lower_than_baseline": is_lower,
        "baseline_n30_Rphi_decimal180": fmt(r30_base),
        "delta_baseline_minus_target": fmt(delta),
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "verdict": "PASS" if not fail else "FAIL",
        "checks": CHECKS,
        "basic_factors": {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")}
                          for k, v in facs.items()},
        "min_plus_additive_DP": dp,
        "n48": n48rec | {"prediction": {k: fmt(v) for k, v in n48pred.items()}},
        "n51": n51rec | {"prediction": {k: fmt(v) for k, v in n51pred.items()}},
        "periodic_n30_plus_k_n21": periodic,
        "n30_plus_basic_block_compositions": rows,
    }
    fn = ("ptc_phase94_propagation_audit_candidate.json" if mode == "candidate"
          else "ptc_phase94_propagation_audit_baseline.json")
    (OUT / fn).write_text(json.dumps(L.strip_private(out), indent=1))
    (OUT / f"ptc_phase94_propagation_audit_{mode}_{tag}.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"PROPAGATION AUDIT ({mode}): {out['verdict']} checks "
          f"{out['checks_passed']}/{out['checks_total']} failed={out['checks_failed']} "
          f"wall={out['wall_seconds']}s")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
