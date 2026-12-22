#!/usr/bin/env python3
"""c7-e-w5: audit w1's reported Phase 70 n21/n24 records from its output JSON.

Reads members/c7-e-w1/outputs/01_phase70_w1_products.json (read-only) and
independently re-evaluates w1's reported K21 / K24 rows: rank, pivots, RREF,
exhaustive hitting, D (two MITM splits + validity), float trie and Decimal70
trie; compares against w1's claimed values and the earlier own audit.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
POD = ROOT.parents[0]
W1 = POD / "c7-e-w1/outputs/01_phase70_w1_products.json"
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import importlib.util  # noqa: E402

# reuse the pure helper functions from script 01 without running main()
_spec = importlib.util.spec_from_file_location("m01", str(HERE / "01_ptc_phase70_audit.py"))
mod01 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mod01)


def main():
    t0 = time.time()
    w1 = json.loads(W1.read_text())
    own = json.loads((OUT / "ptc_phase70_audit.json").read_text())
    rep = {
        "auditor": "c7-e-w5 (p70-w5)",
        "source": str(W1),
        "source_sha256": hashlib.sha256(W1.read_bytes()).hexdigest(),
        "source_status": w1.get("status"),
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "factor_defs": {},
        "products": {},
    }
    # factor definitions reported by w1 should equal pinned brief inputs
    pinned = {"n18_D2069": al.K18_D2069, "line_123": al.LINE3, "K6min": al.K6MIN}
    for nm, Kp in pinned.items():
        Kw = [[int(v) % 7 for v in r] for r in w1["factor_definitions"][nm]]
        rep["factor_defs"][nm] = {"equals_brief_pinned": Kw == Kp,
                                  "shape": [len(Kw), len(Kw[0])]}

    all_ok = all(v["equals_brief_pinned"] for v in rep["factor_defs"].values())
    checks = {}
    expected_K = {
        "n21_new": al.blockdiag([al.K18_D2069, al.LINE3]),
        "n24_new": al.blockdiag([al.K18_D2069, al.K6MIN]),
    }
    splits = {"n21_new": [10, 11], "n24_new": [12, 11]}
    for nm in ["n21_new", "n24_new"]:
        p = w1["products"][nm]
        K = [[int(v) % 7 for v in r] for r in p["K_rows"]]
        n = len(K[0])
        rref, piv = al.rref_mod7(K)
        rec = {
            "n": n, "rank": len(rref), "pivots": piv, "K_is_RREF": rref == K,
            "K_equals_brief_blockdiag": K == expected_K[nm],
            "w1_claimed": {
                "rank": p["rank"], "pivots": p["pivots"], "D": p["D"],
                "stats": {k: float(p["stats"][k]) for k in
                          ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z", "HminusL"]},
                "hitting_brute": p["hitting_brute"],
            },
        }
        hit = al.hitting_brute(rref)
        rec["hitting"] = hit
        Ds = {sp: al.build_D_mitm(rref, split_left=sp) for sp in splits[nm]}
        base = Ds[splits[nm][0]]
        rec["D"] = int(len(base))
        rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
        rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
        rec["D_digest_lex"] = al.D_digest_lex(base)
        rec["D_validity"] = al.D_valid(rref, base)
        rec["D_weight_histogram"] = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
        st = al.trie_float(base)
        td = al.trie_decimal(base, prec=70)
        rec["stats_float"] = st
        rec["stats_decimal70"] = {k: al.dec_to_str(td[k]) for k in
                                  ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z", "HminusL"]}
        # compare with w1 claimed values
        cc, ok_claims = mod01.compare_claims(st, p["stats"], mod01.NUM_KEYS, abs_tol=1e-9)
        rec["claims_vs_w1_float"] = cc
        rec["claims_vs_w1_max_abs_diff"] = max(v["abs_diff"] for v in cc.values())
        structural = {
            "rank": rec["rank"] == p["rank"],
            "pivots": rec["pivots"] == p["pivots"],
            "D": rec["D"] == p["D"],
            "hit_bad_zero": hit["bad_nonzero"] == 0,
            "hit_nonzero_total": hit["nonzero_words"] == p["hitting_brute"]["nonzero_total"],
            "K_is_RREF": rec["K_is_RREF"],
            "K_equals_brief_blockdiag": rec["K_equals_brief_blockdiag"],
            "D_valid": rec["D_validity"]["all_valid"],
            "D_splits_equal": rec["D_splits_all_equal_lex"],
        }
        rec["structural_agreement"] = structural
        # w1 float R_phi vs our decimal70 truth
        rec["w1_R_phi_minus_our_dec70"] = str(Decimal(str(p["stats"]["R_phi"])) - td["R_phi"])
        rec["our_float_R_phi_minus_our_dec70"] = str(Decimal(str(st["R_phi"])) - td["R_phi"])
        ok = ok_claims and all(structural.values())
        rec["verdict"] = "PASS" if ok else "FAIL"
        checks[nm] = ok
        all_ok = all_ok and ok
        rep["products"][nm] = rec
        print(f"{nm}: rank={rec['rank']} piv={rec['pivots']} D={rec['D']} splits={rec['D_splits']} "
              f"hit_bad={hit['bad_nonzero']}/{hit['nonzero_words']} claims_max={rec['claims_vs_w1_max_abs_diff']:.2e} "
              f"verdict={rec['verdict']}", flush=True)
        print(f"   our dec70 R_phi={rec['stats_decimal70']['R_phi']}", flush=True)
        print(f"   w1 R_phi={p['stats']['R_phi']} our float={st['R_phi']} "
              f"diffs: {', '.join(f'{k}:{v['abs_diff']:.2e}' for k,v in cc.items())}", flush=True)

    # old-record / improvement claims from w1 vs own independent recomputation
    cmp = {}
    for nm, key in [("n21", "n21_new"), ("n24", "n24_new")]:
        w_imp = w1["improvements"][nm]
        our_rc = own["incumbents"]["record_comparison"][nm]
        ours = Decimal(our_rc["improvement_dec70"])
        theirs = Decimal(str(w_imp["improvement_vs_old_record"]))
        diff = abs(ours - theirs)
        good = bool(diff < Decimal("1e-9")) and bool(w_imp["new_beats_old_record"])
        cmp[nm] = {
            "w1_new_R_phi": w_imp["new_R_phi"],
            "w1_old_record_R_phi": w_imp["old_record_R_phi"],
            "w1_improvement": str(w_imp["improvement_vs_old_record"]),
            "w1_new_beats_old_record": w_imp["new_beats_old_record"],
            "our_dec70_improvement": our_rc["improvement_dec70"],
            "abs_diff_improvement": str(diff),
            "agree": good,
            "w1_old_record_matches_brief": bool(w_imp["old_record_R_phi"] ==
                                                al.INCUMBENT_BRIEF[nm]["R_phi"]),
            "our_recomputed_old_dec70": own["incumbents"][
                "n21_incumbent" if nm == "n21" else "n24_incumbent"]["stats_decimal70"]["R_phi"],
        }
        all_ok = all_ok and good
        print(f"record {nm}: w1 improvement={theirs} our dec70={ours} diff={diff} agree={good}", flush=True)
    rep["record_claims"] = cmp
    rep["checks"] = checks
    rep["all_pass"] = bool(all_ok)
    rep["wall_seconds"] = round(time.time() - t0, 3)
    rep["verdict"] = "PASS" if all_ok else "FAIL"
    (OUT / "ptc_phase70_w1_audit.json").write_text(json.dumps(rep, indent=1, default=mod01.jenc))
    print("W1 AUDIT:", rep["verdict"], "wall", rep["wall_seconds"], "s")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
