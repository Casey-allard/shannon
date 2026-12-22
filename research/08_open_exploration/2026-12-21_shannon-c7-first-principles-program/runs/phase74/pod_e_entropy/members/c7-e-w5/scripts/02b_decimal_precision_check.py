#!/usr/bin/env python3
"""c7-e-w5 Phase 74: Decimal precision convergence check for the ordered baseline.

Recomputes the brief-pinned ordered baseline trie metrics at Decimal70, 80, 100
and the one-entry Phase73 variant (row5 col11=1) at Decimal100.  Shows the
brief's Decimal70 strings are the prec-70 rounding and that both K variants
agree to at least 100 significant digits.
Writes outputs/ptc_phase74_decimal_precision_check.json.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def main():
    t0 = time.time()
    D = al.build_D_mitm(al.K21_ORDERED, split_left=10)
    Kvar = [row[:] for row in al.K21_ORDERED]
    Kvar[5][11] = 1
    Dv = al.build_D_mitm(Kvar, split_left=10)
    rec = {
        "auditor": "c7-e-w5 (p74-w5)", "phase": 74,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "brief_K_Decimal": {}, "variant_K_minus_brief_K": {}, "wall_seconds": None,
    }
    tds = {}
    for prec in (70, 80, 100):
        t = time.time()
        td = al.trie_decimal(D, prec=prec)
        tds[prec] = td
        rec["brief_K_Decimal"][str(prec)] = {
            "prec": prec, "wall_seconds": round(time.time() - t, 3),
            "values": {k: al.dec_to_str(td[k]) for k in KEYS},
        }
        print("brief K prec", prec, "R_phi", al.dec_to_str(td["R_phi"]), flush=True)
    # variant at prec100
    tv = al.trie_decimal(Dv, prec=100)
    rec["variant_K_row5_col11_1_Decimal100"] = {k: al.dec_to_str(tv[k]) for k in KEYS}
    rec["variant_K_minus_brief_K"] = {
        "prec100_R_phi_diff": al.dec_to_str(tv["R_phi"] - tds[100]["R_phi"]),
        "prec100_R2_diff": al.dec_to_str(tv["R2"] - tds[100]["R2"]),
        "prec100_R_J_diff": al.dec_to_str(tv["R_J"] - tds[100]["R_J"]),
        "prec100_R_full_diff": al.dec_to_str(tv["R_full"] - tds[100]["R_full"]),
    }
    # brief decimal70 exact-match check (R_phi,R2,R_J,R_full)
    claims = al.PHASE74_BASELINE_CLAIMS["n21_ordered_D7317"]
    rec["brief_decimal70_exact_match"] = {
        k: bool(rec["brief_K_Decimal"]["70"]["values"][k] == claims[k + "_decimal70"])
        for k in ("R_phi", "R2", "R_J", "R_full")
    }
    # how many digits differ between prec70 and prec100 R_phi
    rec["brief_K_R_phi_prec70_vs_prec100_diff"] = al.dec_to_str(
        tds[70]["R_phi"] - tds[100]["R_phi"])
    rec["wall_seconds"] = round(time.time() - t0, 3)
    outp = OUT / "ptc_phase74_decimal_precision_check.json"
    outp.write_text(json.dumps(rec, indent=1))
    print("variant-brief prec100 R_phi diff:", rec["variant_K_minus_brief_K"]["prec100_R_phi_diff"], flush=True)
    print("brief decimal70 exact match:", rec["brief_decimal70_exact_match"], flush=True)
    print("prec70 vs prec100 R_phi diff:", rec["brief_K_R_phi_prec70_vs_prec100_diff"], flush=True)
    print("wrote", outp, "wall", rec["wall_seconds"], "s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
