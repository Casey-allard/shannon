#!/usr/bin/env python3
"""Phase 90 w1: exhaustive local neighborhood (single-column, single-entry,
two-entry) around the NEW order-optimized exact-tie RREF Ko discovered by
the 02h order-DP scan over the Phase-89 w5 inventory.

Also re-checks Ko's exact provenance and writes structured output.
"""
from __future__ import annotations
import importlib.util
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L

OUT = HERE.parent / "outputs"


def main():
    t0 = time.time()
    spec = importlib.util.spec_from_file_location(
        "g90", str(HERE / "02g_tie_neighborhood90.py"))
    g = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(g)
    g.init_worker()
    src = json.loads((OUT / "02j_newtie_K_source.json").read_text())
    Ko = json.loads((OUT / "02j_newtie_Ko.json").read_text())
    item = {"K": Ko, "sha16": "newtie_Ko", "relation": "new_order_tie"}
    res = g.scan_seed(item)
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    audited = []
    for rec in res["below"]:
        ds = L.decimal_stats(rec["K"], prec=160)
        delta = ds["R_phi"] - base_dec
        audited.append({"meta": rec["meta"], "R_phi_float": rec["R_phi"],
                        "D": rec["D"], "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
                        "delta_vs_baseline_decimal": L.dec_to_str(delta),
                        "strictly_lower": bool(delta < Decimal("-1e-60")),
                        "K": rec["K"]})
    out = {"phase": 90, "worker": "c7-pod-e/p90-w1",
           "kind": "exhaustive_neighborhood_new_order_tie_Ko",
           "source_candidate": src, "Ko": Ko,
           "res": res, "decimal_checks_below": audited,
           "any_strict_decimal_lower": bool(any(c["strictly_lower"] for c in audited)),
           "seconds": round(time.time() - t0, 2)}
    (OUT / "02j_newtie_neighborhood.json").write_text(json.dumps(out, indent=1))
    print("NEWTIE_NEIGHBORHOOD single_col", res["single_col"],
          "single_entry", res["single_entry"], "two_entry", res["two_entry"],
          "below", res["below_count"], "best", res["best"]["R_phi"],
          "seconds", out["seconds"], flush=True)


if __name__ == "__main__":
    main()
