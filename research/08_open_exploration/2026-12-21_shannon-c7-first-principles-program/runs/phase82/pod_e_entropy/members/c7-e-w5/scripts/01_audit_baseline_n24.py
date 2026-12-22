#!/usr/bin/env python3
"""p82-w5 Phase 82: independent full PTC audit of n24 D23163 baseline.

Checks: canonical RREF / rank / pivots; exhaustive hitting over all 7^8 words;
exact D via MITM at splits 10,11,12,13 (lex-equal), D validity, weight
histogram; independent nullspace enumeration; float64 trie; Decimal100 trie;
comparison with PHASE82_BRIEF claims and Phase-79 Decimal100 reference;
additive cross-check via n21 D7721 + line(1,2,3).

Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import p82_lib as p82  # noqa: E402
import ptc82 as a  # noqa: E402


def ddiff(x, y):
    """abs(x-y) as Decimal from decimal strings/floats."""
    getcontext().prec = 140
    dx = Decimal(str(x))
    dy = Decimal(str(y))
    return abs(dx - dy)


def main():
    t0 = time.time()
    log = []

    def emit(s):
        print(s, flush=True)
        log.append(s)

    K = p82.K24_D23163
    claims = p82.PHASE82_BASELINE_CLAIMS["n24_D23163"]
    rec = {"label": "n24_D23163_baseline", "n": 24, "K_input": K}
    rref, piv = a.rref7(K)
    rec["K_rref"] = rref
    rec["K_is_RREF"] = bool(rref == K)
    rec["rank"] = len(rref)
    rec["pivots"] = piv
    emit(f"[1] K shape={len(K)}x{len(K[0])} is_RREF={rec['K_is_RREF']} "
         f"rank={rec['rank']} pivots={piv}")

    # --- hitting -----------------------------------------------------------
    th = time.time()
    hit = a.hitting_exhaustive(rref)
    rec["hitting"] = hit
    rec["hitting_wall_s"] = round(time.time() - th, 3)
    emit(f"[2] hitting exhaustive: bad_nonzero={hit['bad_nonzero']} / "
         f"{hit['nonzero_words']} nonzero words (total {hit['total_words']}), "
         f"hitting_ok={hit['hitting_ok']} ({rec['hitting_wall_s']}s)")

    # --- D via MITM at several splits --------------------------------------
    splits = [10, 11, 12, 13]
    Ds = {}
    for sp in splits:
        t1 = time.time()
        Ds[sp] = a.D_mitm(rref, sp)
        emit(f"[3] MITM split={sp}: |D|={len(Ds[sp])} ({time.time()-t1:.2f}s)")
    base = Ds[12]
    rec["D_mitm_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(a.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D"] = int(len(base))
    rec["D_digest_lex"] = a.D_digest_lex(base)
    rec["D_validity"] = a.D_valid(rref, base)
    rec["D_weight_histogram"] = {str(k): int(v) for k, v in sorted(a.weight_hist(base).items())}
    emit(f"[3] D={rec['D']} splits_equal={rec['D_splits_all_equal_lex']} "
         f"digest_lex={rec['D_digest_lex']} valid={rec['D_validity']['all_valid']}")

    # --- D via independent nullspace enumeration ---------------------------
    tn = time.time()
    Dn = a.D_nullspace(rref, chunk=250_000)
    tp = time.time()
    rec["D_nullspace_size"] = int(len(Dn))
    rec["D_nullspace_equals_mitm_lex"] = a.D_sets_equal_lex(base, Dn)
    rec["D_nullspace_valid"] = a.D_valid(rref, Dn)
    rec["D_nullspace_weight_hist_equals"] = (a.weight_hist(Dn) == a.weight_hist(base))
    rec["nullspace_wall_s"] = round(time.time() - tn, 3)
    emit(f"[4] nullspace enum over 3^16={3**16}: |D|={len(Dn)} "
         f"equal_mitm={rec['D_nullspace_equals_mitm_lex']} "
         f"valid={rec['D_nullspace_valid']['all_valid']} "
         f"hist_equal={rec['D_nullspace_weight_hist_equals']} "
         f"({rec['nullspace_wall_s']}s; stamp_phases={tp-tn:.2f})")

    # --- float trie --------------------------------------------------------
    tf = time.time()
    st = a.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels
    rec["trie_float_wall_s"] = round(time.time() - tf, 3)
    emit(f"[5] float64 trie ({rec['trie_float_wall_s']}s): R_phi={st['R_phi']!r} "
         f"R2={st['R2']!r} RJ={st['R_J']!r} Rfull={st['R_full']!r} "
         f"Ea={st['Ea']!r} target={st['target']!r} Z={st['Z']!r} "
         f"C_full={st['C_full']!r} HminusL={st['HminusL']!r}")

    # --- float claims comparison -------------------------------------------
    fref = p82.PHASE79_N24_FLOAT_REF
    float_checks = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z", "C_full", "H"):
        ourkey = {"R_J": "R_J", "R_full": "R_full", "H": "H"}.get(k, k)
        ok = ourkey in st
        val = st.get(ourkey)
        diff = abs(val - fref[k]) if ok else None
        float_checks[k] = {"ours": val, "ref_phase79": fref[k], "abs_diff": diff,
                           "agree_1e-9": bool(ok and diff is not None and diff <= 1e-9)}
    rec["float_vs_phase79_ref"] = float_checks
    rec["float_checks_all_agree_1e-9"] = all(v["agree_1e-9"] for v in float_checks.values())
    # brief float renderings (tolerance 1e-9 to absorb float64 rounding ~1e-13/1e-11)
    brief_float = {
        "R_phi": claims["R_phi"], "R2": claims["R2"], "R_J": claims["R_J"],
        "R_full": claims["R_full"], "HminusL": claims["HminusL"], "Ea": claims["Ea"],
        "target": claims["target"], "Z": claims["Z"],
    }
    bfc = {}
    for k, v in brief_float.items():
        diff = abs(st[k] - v)
        bfc[k] = {"ours": st[k], "brief": v, "abs_diff": diff,
                  "agree_1e-9": bool(diff <= 1e-9)}
    rec["float_vs_brief"] = bfc
    rec["float_brief_all_agree_1e-9"] = all(v["agree_1e-9"] for v in bfc.values())
    emit(f"[5] float vs phase79 ref all agree<=1e-9: {rec['float_checks_all_agree_1e-9']}; "
         f"max diff={max(v['abs_diff'] for v in float_checks.values()):.3e}; "
         f"float vs brief all agree<=1e-9: {rec['float_brief_all_agree_1e-9']}")

    # --- Decimal100 trie ---------------------------------------------------
    td0 = time.time()
    td = a.trie_decimal(base, prec=100)
    rec["trie_decimal100_wall_s"] = round(time.time() - td0, 3)
    rec["stats_decimal100"] = a.dec_stats_str(td)
    emit(f"[6] Decimal100 trie ({rec['trie_decimal100_wall_s']}s):")
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        emit(f"      {k} = {rec['stats_decimal100'][k]}")

    # --- exact comparisons against Phase-79 additive100 reference ----------
    getcontext().prec = 150
    refd = p82.PHASE79_N24_DEC100_REF
    dcmp = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        ours = td[k]
        ref = Decimal(refd[k])
        # our Decimal100 has exponent -100-ish; compare abs diff
        diff = abs(ours - ref)
        dcmp[k] = {
            "ours": format(ours, "f"),
            "ref_phase79": refd[k],
            "abs_diff": str(diff),
            "diff_lt_1e-85": bool(diff < Decimal(10) ** -85),
            "diff_lt_1e-70": bool(diff < Decimal(10) ** -70),
            "prefix_match_60": format(ours, "f")[:62] == refd[k][:62],
        }
    rec["decimal100_vs_phase79_ref"] = dcmp
    rec["decimal100_vs_phase79_all_lt_1e-85"] = all(v["diff_lt_1e-85"] for v in dcmp.values())
    # brief Rphi Decimal100 exact string
    brief_rphi = claims["R_phi_decimal100"]
    ours_rphi = rec["stats_decimal100"]["R_phi"]
    n_prefix = len(brief_rphi)
    same_prefix = 0
    while same_prefix < min(len(ours_rphi), n_prefix) and ours_rphi[same_prefix] == brief_rphi[same_prefix]:
        same_prefix += 1
    rec["brief_R_phi_decimal100_check"] = {
        "brief": brief_rphi,
        "ours": ours_rphi,
        "exact_string_equal": ours_rphi == brief_rphi,
        "common_prefix_chars": same_prefix,
        "abs_diff": str(abs(Decimal(ours_rphi) - Decimal(brief_rphi))),
        "diff_lt_1e-85": bool(abs(Decimal(ours_rphi) - Decimal(brief_rphi)) < Decimal(10) ** -85),
    }
    emit(f"[6] Decimal100 vs phase79 ref: all diff<1e-85: {rec['decimal100_vs_phase79_all_lt_1e-85']}; "
         f"Rphi common prefix with brief Decimal100 = {same_prefix}/{n_prefix} chars, "
         f"abs_diff={rec['brief_R_phi_decimal100_check']['abs_diff']}")

    # --- additive cross-check n21 D7721 (+) line ---------------------------
    ta = time.time()
    K21 = p82.K21_D7721
    r21, p21 = a.rref7(K21)
    D21 = a.D_mitm(r21, 10)
    D3 = a.D_mitm([[1, 2, 3]], 1)
    td21 = a.trie_decimal(D21, prec=100)
    td3 = a.trie_decimal(D3, prec=100)
    sum_rphi = td21["R_phi"] + td3["R_phi"]
    sum_r2 = td21["R2"] + td3["R2"]
    add_ck = {
        "n21_D": int(len(D21)), "n21_rank": len(r21), "n21_pivots": p21,
        "line_D": int(len(D3)),
        "n21_R_phi_dec100": format(td21["R_phi"], "f"),
        "n21_R_phi_vs_phase80_pinned_abs_diff": str(abs(td21["R_phi"] - Decimal(p82.PHASE80_N21_DEC100["R_phi"]))),
        "n21_R2_dec100": format(td21["R2"], "f"),
        "n21_R2_vs_phase80_pinned_abs_diff": str(abs(td21["R2"] - Decimal(p82.PHASE80_N21_DEC100["R2"]))),
        "line_R_phi_dec100": format(td3["R_phi"], "f"),
        "sum_R_phi_dec100": format(sum_rphi, "f"),
        "direct_minus_additive_R_phi": str(td["R_phi"] - sum_rphi),
        "sum_R2_dec100": format(sum_r2, "f"),
        "direct_minus_additive_R2": str(td["R2"] - sum_r2),
        "additive_R_phi_lt_1e-85_from_direct": bool(abs(td["R_phi"] - sum_rphi) < Decimal(10) ** -85),
        "additive_R2_lt_1e-85_from_direct": bool(abs(td["R2"] - sum_r2) < Decimal(10) ** -85),
        "wall_s": round(time.time() - ta, 3),
    }
    rec["additive_crosscheck"] = add_ck
    emit(f"[7] additive cross-check n21(D={len(D21)}) + line(D={len(D3)}): "
         f"|direct-additive| R_phi={add_ck['direct_minus_additive_R_phi']} "
         f"R2={add_ck['direct_minus_additive_R2']} ({add_ck['wall_s']}s)")

    # --- claim checks and verdict ------------------------------------------
    checks = {
        "rank_8": rec["rank"] == 8,
        "pivots_exact": piv == [0, 1, 2, 3, 4, 7, 11, 21],
        "K_is_canonical_RREF": rec["K_is_RREF"],
        "hitting_bad0_of_5764800": hit["bad_nonzero"] == 0 and hit["nonzero_words"] == 5764800,
        "D_eq_23163": rec["D"] == 23163,
        "D_splits_equal": rec["D_splits_all_equal_lex"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_nullspace_equal": rec["D_nullspace_equals_mitm_lex"],
        "D_nullspace_valid": rec["D_nullspace_valid"]["all_valid"],
        "R_phi_decimal_matches_phase79_lt_1e-85": dcmp["R_phi"]["diff_lt_1e-85"],
        "R2_decimal_matches_phase79_lt_1e-85": dcmp["R2"]["diff_lt_1e-85"],
        "brief_R_phi_decimal100_prefix_ge_95": same_prefix >= 95,
        "R_phi_positive": bool(td["R_phi"] > 0),
        "R2_positive": bool(td["R2"] > 0),
        "additive_crosscheck_ok": add_ck["additive_R_phi_lt_1e-85_from_direct"],
    }
    rec["checks"] = checks
    rec["all_checks_pass"] = all(checks.values())
    rec["verdict"] = "PASS" if rec["all_checks_pass"] else "FAIL"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    rec["generated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    rec["auditor"] = "c7-pod-e/p82-w5 (c7-e-w5)"

    (OUT / "ptc_phase82_baseline_D23163_audit.json").write_text(
        json.dumps(a.strip_private(rec), indent=1))
    (OUT / "01_baseline_audit.log").write_text("\n".join(log) + "\n")
    emit(f"VERDICT: {rec['verdict']} all_checks={rec['all_checks_pass']} "
         f"wall={rec['wall_seconds']}s")
    return 0 if rec["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
