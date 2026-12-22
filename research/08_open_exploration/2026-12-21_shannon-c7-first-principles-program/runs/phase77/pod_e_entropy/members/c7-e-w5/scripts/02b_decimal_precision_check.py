#!/usr/bin/env python3
"""c7-e-w5 Phase 77: Decimal precision convergence check for the D7633 baseline.

Recomputes the brief-pinned n21 D7633 trie metrics at Decimal70, 80, 100,
checks R_phi exact match at Decimal70 and the brief's Decimal80 prefix, and
reports prec-70-vs-100 rounding differences.
Writes outputs/ptc_phase77_decimal_precision_check.json.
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
    D = al.build_D_mitm(al.K21_STATEK, split_left=10)
    rec = {
        "auditor": "c7-e-w5 (p77-w5)", "phase": 77,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "brief_K_Decimal": {}, "wall_seconds": None,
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
    claims = al.PHASE77_BASELINE_CLAIMS["n21_stateK"]
    rec["brief_decimal70_exact_match"] = {
        k: bool(rec["brief_K_Decimal"]["70"]["values"][k] == claims[k + "_decimal70"])
        for k in ("R_phi", "R2")
    }
    from decimal import Decimal as _D
    rec["brief_decimal70_matches_within_1e-66"] = {
        k: bool(abs(_D(rec["brief_K_Decimal"]["70"]["values"][k]) - _D(claims[k + "_decimal70"])) <= _D("1e-66"))
        for k in ("R_phi", "R2")
    }
    rec["brief_K_R_phi_prec70_vs_prec100_diff"] = al.dec_to_str(
        tds[70]["R_phi"] - tds[100]["R_phi"])
    rec["brief_K_R_phi_prec80_vs_prec100_diff"] = al.dec_to_str(
        tds[80]["R_phi"] - tds[100]["R_phi"])
    prefix = claims["R_phi_decimal80_prefix"]
    comp80 = rec["brief_K_Decimal"]["80"]["values"]["R_phi"]
    comp100 = rec["brief_K_Decimal"]["100"]["values"]["R_phi"]
    rec["brief_decimal80_prefix_check"] = {
        "brief_prefix": prefix,
        "computed_decimal80": comp80,
        "computed_decimal100": comp100,
        "decimal80_startswith_brief_prefix": bool(comp80.startswith(prefix)),
        "decimal100_startswith_brief_prefix": bool(comp100.startswith(prefix)),
        "brief_prefix_len": len(prefix),
    }
    # also check R_phi at prec100 starts with the exact Decimal70 brief string
    rec["decimal70_prefix_is_exact_first_70_sig_digits_of_decimal100"] = bool(
        comp100.startswith(claims["R_phi_decimal70"][:69]))
    rec["wall_seconds"] = round(time.time() - t0, 3)
    outp = OUT / "ptc_phase77_decimal_precision_check.json"
    outp.write_text(json.dumps(rec, indent=1))
    print("brief decimal70 exact match:", rec["brief_decimal70_exact_match"], flush=True)
    print("brief decimal80 prefix check:", rec["brief_decimal80_prefix_check"], flush=True)
    print("prec70 vs prec100 R_phi diff:", rec["brief_K_R_phi_prec70_vs_prec100_diff"], flush=True)
    print("wrote", outp, "wall", rec["wall_seconds"], "s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
