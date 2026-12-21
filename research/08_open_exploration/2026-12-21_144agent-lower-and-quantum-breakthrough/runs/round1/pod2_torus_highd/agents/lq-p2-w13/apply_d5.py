#!/usr/bin/env python3
"""Apply snap.py to the real mapped d5 seed (367 points x/2) and run the
separation-pattern max-margin LP on its 367-point pattern.

Outputs (all in this directory):
  witness_d5_M367_mapped.json    exact rational witness (NOT a new record)
  verify_d5_M367_mapped.json     exact shared-tool verification + sha256 + bound
  lp_d5_pattern.json             separation-pattern LP diagnostic + recovery
"""
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))

import numpy as np  # noqa: E402
import pod2_exact  # noqa: E402
import snap  # noqa: E402

SEED_D5 = HERE.parents[4] / "seeds" / "d5_M367.txt"


def main():
    t0 = time.time()
    raw = pod2_exact.load_points_txt(str(SEED_D5), d=5)
    M, d = len(raw), 5
    assert M == 367 and d == 5
    # mapped coordinates x/2 (exact Fractions, denominator 2)
    pts_exact = [[Fraction(v, 2) for v in row] for row in raw]
    pts_float = np.array(raw, dtype=np.float64) / 2.0

    ex = snap.exact_margin(pts_exact)
    exf = snap.exact_margin(pts_float)
    cf = snap.certified_float_margin(pts_float)
    print("mapped seed exact margin (Fractions):",
          ex["min_sep"], "ok=", ex["ok"], "L=", ex["L"])
    print("mapped seed exact margin (float64 dyadics):",
          exf["min_sep"], "ok=", exf["ok"])
    print("certified float margin:", cf["min_sep_float"],
          "eps_certified_lower=", cf["eps_certified_lower"],
          "err_bound=", cf["err_bound"])

    # --- rounding with guaranteed margin: Q=2 on first attempt -------------
    sn = snap.snap_round_to_exact(pts_float, Q0=2, auto_start=False)
    assert sn["ok"] and sn["Q"] == 2 and len(sn["attempts"]) == 1, sn
    print("snap_round_to_exact: ok Q=", sn["Q"], "attempts=", sn["attempts"],
          "guaranteed_Q=", sn["guaranteed_Q"])

    # --- verify the returned grid also matches exact x/2 -------------------
    Y = sn["Y"]
    raw_ints = np.array(raw, dtype=np.int64)
    assert np.array_equal(np.asarray(Y, dtype=np.int64), raw_ints % 7)

    w = snap.grid_witness(
        Y, 2, 5,
        witness_id="pod2-w13-torus-d5-M367-mapped-v1",
        method="mapped Z7^5 seed x/2 ; snap_round_to_exact Q=2 ; exact verify",
        notes=("Mapped d5 seed (seeds/d5_M367.txt, sha256 d10f43a2b03eb020...) "
               "to exact rational torus coordinates x/2 with denominator 2. "
               "367^(1/5)=3.257865966783516 < certified baseline; this is a "
               "validation/non-record artifact, not a new lower-bound witness."),
        source={"pod": "pod2_torus_highd", "agent": "lq-p2-w13",
                "method": "mapped seed x/2 + exact rounding snap Q=2"})
    wpath = HERE / "witness_d5_M367_mapped.json"
    wpath.write_text(json.dumps(w, indent=1, sort_keys=True) + "\n")

    ver = pod2_exact.verify_witness_file(wpath)
    ver["grid_min_sep"] = sn["verify"]["min_sep"]
    ver["grid_min_margin"] = sn["verify"]["min_margin"]
    ver["input_exact_margin"] = exf["min_margin"]
    ver["input_L"] = exf["L"]
    ver["certified_float_eps_lower"] = cf["eps_certified_lower"]
    ver["elapsed_s_round"] = round(time.time() - t0, 3)
    vpath = HERE / "verify_d5_M367_mapped.json"
    vpath.write_text(json.dumps(snap.to_jsonable(ver), indent=1,
                                sort_keys=True) + "\n")
    print("published witness:", wpath.name, "sha256=", ver["sha256"])
    print("shared tool verify: ok=", ver["ok"],
          "min_sep=", ver["verification"].get("min_sep"),
          "bound=", ver["bound"])

    # --- separation-pattern max-margin LP on the 367-point d5 pattern ------
    t1 = time.time()
    print("building pattern + LP for M=367,d=5 ...", flush=True)
    lp_out = snap.lp_and_recover(pts_exact, d=5, time_limit=120.0)
    lp_out["elapsed_s"] = round(time.time() - t1, 3)
    rec = lp_out.get("recovered", {})
    lp_out["recovered_summary"] = {
        "ok": rec.get("ok"), "method": rec.get("method"),
        "denom_bound": rec.get("denom_bound"),
        "exact_margin": rec.get("exact_margin"),
        "max_denominator_used": rec.get("max_denominator_used"),
        "Q": rec.get("Q"),
    }
    if rec.get("ok"):
        lp_out["recovered"]["y"] = [[str(c) for c in row] for row in rec["y"]]
    lp_path = HERE / "lp_d5_pattern.json"
    lp_path.write_text(json.dumps(snap.to_jsonable(lp_out), indent=1,
                                  sort_keys=True) + "\n")
    print("LP:", {k: lp_out["lp"].get(k) for k in
                  ("ok", "status", "max_margin_float", "n_constraints",
                   "n_variables", "nnz", "message")})
    print("LP recovered:", lp_out["recovered_summary"])
    if "lp_float_exact_margin" in lp_out:
        print("LP float vertex exact dyadic margin:",
              float(lp_out["lp_float_exact_margin"]))
    print("total elapsed", round(time.time() - t0, 2), "s")
    return 0 if ver["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
