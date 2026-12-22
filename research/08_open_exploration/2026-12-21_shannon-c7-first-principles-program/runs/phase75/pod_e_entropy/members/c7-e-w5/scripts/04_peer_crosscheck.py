#!/usr/bin/env python3
"""c7-e-w5 Phase 75: compare own audit values with peer-stated n24 claims.

Reads (only) peer outputs; no peer code imported.  Writes only under
members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import json
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEM = ROOT.parent


def main():
    getcontext().prec = 140
    mine = json.loads((OUT / "ptc_phase75_audit.json").read_text())
    m24 = mine["n24_product"]
    w1 = json.loads((MEM / "c7-e-w1/outputs/02_product_n24_verification.json").read_text())
    w1n = json.loads((MEM / "c7-e-w1/outputs/01_baseline_n21_D7633_verification.json").read_text())
    w2d = json.loads((MEM / "c7-e-w2/outputs/02_D_exact.json").read_text())
    w2f = json.loads((MEM / "c7-e-w2/outputs/final_summary.json").read_text())
    w2dec = json.loads((MEM / "c7-e-w2/outputs/04_stats_decimal.json").read_text())
    w3 = json.loads((MEM / "c7-e-w3/outputs/02_theory_predictions.json").read_text())
    w3s = json.loads((MEM / "c7-e-w3/outputs/00_summary.json").read_text())

    rep = {"generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
           "note": ("Independent peer cross-check on the n24 product.  Peer files are "
                    "read only; claims recorded as stated by each peer at read time.")}

    # structural agreement
    struct = {
        "mine": {"rank": m24["rank"], "pivots": m24["pivots"],
                 "D": m24["D"], "bad_nonzero": m24["hitting"]["bad_nonzero"],
                 "nonzero_words": m24["hitting"]["nonzero_words"],
                 "D_digest_lex": m24["D_digest_lex"]},
        "w1": {"rank": w1["rank"], "pivots": w1["pivots"],
               "D": w1["D"]["size"], "bad_nonzero": w1["hitting"]["own_int16_brute"]["bad_nonzero"],
               "nonzero_words": w1["hitting"]["own_int16_brute"]["nonzero_words"],
               "D_digest_lex": w1["D"]["digest_lex"],
               "n_checks": w1["n_checks"], "n_pass": w1["n_pass"],
               "failed_checks": [c["id"] for c in w1["checks"] if not c.get("pass")]},
        "w2": {"rank": w2f["n24"]["rank"], "pivots": w2f["n24"]["pivots"],
               "D": w2d["D24_size"], "bad_nonzero": w2f["n24"]["bad"],
               "nonzero_words": w2f["n24"]["nonzero_words"],
               "D_digest_lex": w2d["D24_lex_digest_sha256"],
               "n_checks": w2f["n_checks"], "n_pass": w2f["n_pass"]},
        "w3": {"rank": w3["n24_rank"], "pivots": w3["n24_pivots"],
               "D": w3["n24_D"]["size"], "bad_nonzero": w3["n24_hitting"]["bad"],
               "nonzero_words": w3["n24_hitting"]["nonzero"],
               "D_digest_lex": None,
               "n_checks": w3s["n_checks"], "all_checks_ok": w3s["all_checks_ok"]},
    }
    rep["structural"] = struct
    rep["structural_agree"] = {
        "rank_all_8": all(struct[w]["rank"] == 8 for w in struct),
        "pivots_all_equal": all(struct[w]["pivots"] == [0, 1, 2, 3, 4, 5, 13, 21] for w in struct),
        "D_all_22899": all(struct[w]["D"] == 22899 for w in struct),
        "bad_all_0": all(struct[w]["bad_nonzero"] == 0 for w in struct),
        "nonzero_all_5764800": all(struct[w]["nonzero_words"] == 5764800 for w in struct),
        "w1_digest_equals_mine": struct["w1"]["D_digest_lex"] == struct["mine"]["D_digest_lex"],
        "w2_digest_equals_mine": struct["w2"]["D_digest_lex"] == struct["mine"]["D_digest_lex"],
        "w1_hist_equals_mine": (w1["D"]["weight_histogram"] == m24["D_weight_histogram"]),
        "w2_hist_equals_mine": (w2d["weight_hist_D24"] == m24["D_weight_histogram"]),
        "w3_hist_equals_mine": (w3["n24_D"]["weight_hist"] == m24["D_weight_histogram"]),
        "w1_n21_digest_equals_mine": (w1n["D"]["digest_lex"] == mine["n21_D7633"]["D_digest_lex"]),
        "w1_n21_hist_equals_mine": (w1n["D"]["weight_histogram"]
                                    == mine["n21_D7633"]["D_weight_histogram"]),
    }

    # Decimal80 R_phi comparison
    d_phi = {
        "mine": m24["stats_decimal"]["80"]["R_phi"],
        "w1": w1["decimal80"]["product"]["R_phi"],
        "w2": w2dec["summary"]["n24"]["values"]["R_phi"],
        "w3": w3["n24_metrics"]["decimal80"]["R_phi"],
    }
    getcontext().prec = 140
    dd = {}
    keys = [k for k in d_phi if d_phi[k] is not None]
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            diff = abs(Decimal(d_phi[a]) - Decimal(d_phi[b]))
            dd[f"{a}_vs_{b}"] = {"abs_diff": format(diff, "f"),
                                 "agree_1e-72": bool(diff <= Decimal("1e-72"))}
    rep["decimal80_R_phi"] = d_phi
    rep["decimal80_R_phi_pairwise"] = dd
    rep["decimal80_R_phi_all_agree_1e-72"] = all(v["agree_1e-72"] for v in dd.values())
    rep["decimal80_R_phi_spread"] = format(
        max(Decimal(d_phi[k]) for k in keys) - min(Decimal(d_phi[k]) for k in keys), "f")

    # Decimal80 whole-metric comparison mine vs w1 vs w2
    metrics = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
    mc = {}
    for k in metrics:
        vals = {"mine": m24["stats_decimal"]["80"][k],
                "w1": w1["decimal80"]["product"][k],
                "w2": w2dec["summary"]["n24"]["values"][k],
                "w3": w3["n24_metrics"]["decimal80"].get(k)}
        vals = {q: v for q, v in vals.items() if v is not None}
        ds = list(vals.values())
        spread = max(Decimal(v) for v in ds) - min(Decimal(v) for v in ds)
        mc[k] = {"values": vals, "spread": format(spread, "f"),
                 "agree_1e-72": bool(spread <= Decimal("1e-72"))}
    rep["decimal80_metrics"] = mc
    rep["decimal80_all_metrics_agree_1e-72"] = all(v["agree_1e-72"] for v in mc.values())

    # float64 R_phi comparison
    fl = {
        "mine": m24["stats_float"]["R_phi"],
        "w1_TL_np": w1["stats_product_float"]["TL_np"]["R_phi"],
        "w1_AL_float": w1["stats_product_float"]["AL_float"]["R_phi"],
        "w2": w2f["n24"]["R_phi"],
        "w3": w3["n24_metrics"]["float"]["R_phi"],
    }
    rep["float64_R_phi"] = fl
    rep["float64_R_phi_spread"] = max(fl.values()) - min(fl.values())
    rep["float64_R_phi_note"] = ("All peer float64 renders agree to ~1e-13; differences "
                                 "are traversal/summation order, not value disagreement "
                                 "(Decimal80 agrees to 1e-72).")

    # peer check status notes
    rep["peer_check_status"] = {
        "w1": {"n_checks": w1["n_checks"], "n_pass": w1["n_pass"],
               "failed": [c for c in w1["checks"] if not c.get("pass")],
               "note": ("w1's single failed check is its own float64 identity "
                        "HminusL=lnZ at 1.119e-13 tolerance; structural/hitting/D/"
                        "stats checks pass.")},
        "w2": {"n_checks": w2f["n_checks"], "n_pass": w2f["n_pass"], "all_pass": w2f["all_pass"]},
        "w3": {"n_checks": w3s["n_checks"], "all_checks_ok": w3s["all_checks_ok"]},
    }

    (OUT / "ptc_phase75_peer_crosscheck.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps({k: rep[k] for k in (
        "structural_agree", "decimal80_R_phi_spread",
        "decimal80_R_phi_all_agree_1e-72", "decimal80_all_metrics_agree_1e-72",
        "float64_R_phi", "float64_R_phi_spread")}, indent=1))
    print("wrote", OUT / "ptc_phase75_peer_crosscheck.json")


if __name__ == "__main__":
    main()
