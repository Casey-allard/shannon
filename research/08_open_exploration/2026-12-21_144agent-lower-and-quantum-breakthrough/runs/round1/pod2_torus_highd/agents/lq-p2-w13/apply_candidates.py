#!/usr/bin/env python3
"""Snap real read-only same-pod float candidates from w10 (d=6, M=1118) into
exact rational torus witnesses in this directory.

  exp_seed1118/best_X.npy     exact torus margin 1 (valid float packing)
  exp_seed1118/jammed_X.npy   exact torus margin 0.974491... (slightly invalid
                              float state; rounding at Q=2 lands on a valid
                              exact grid packing of the same size M=1118)

These are NON-RECORD artifacts (1118 < threshold 1198; equals the old integer
d6 record).  Provenance is recorded verbatim; source files are read-only.
"""
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENTS = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))

import numpy as np  # noqa: E402
import pod2_exact  # noqa: E402
import snap  # noqa: E402

W10 = AGENTS / "lq-p2-w10" / "exp_seed1118"


def main():
    out = []
    t0 = time.time()
    for name, stem, notes in [
        ("best_X.npy", "w10_seed1118_best",
         "Exact valid float candidate (cyclic L_inf margin = 1) from w10 "
         "exp_seed1118; snapped at Q=2 to half-grid exact witness. "
         "M=1118 < d6 threshold 1198; non-record."),
        ("jammed_X.npy", "w10_seed1118_jammed_rescued",
         "Jammed float candidate with exact torus min sep 0.974491 (<1, not "
         "itself a valid packing); rounding to Q=2 lands on a valid exact "
         "Z7^6 half-grid packing of the same cardinality M=1118. "
         "M=1118 < d6 threshold 1198; non-record."),
    ]:
        p = W10 / name
        A = np.load(p, allow_pickle=False).astype(np.float64)
        pts = np.mod(A, 3.5)  # interpretation 'wrap_mod_T'
        ex = snap.exact_margin(pts)
        sn = snap.snap_round_to_exact(pts, Q0=2, max_iters=6)
        rec = {"source": str(p.relative_to(AGENTS.parents[3]))
               if False else str(p.relative_to(AGENTS)),
               "source_sha256": pod2_exact.sha256_file(p),
               "shape": list(A.shape),
               "exact_input_min_sep": str(ex["min_sep"]),
               "exact_input_ok": bool(ex["ok"]),
               "snap_ok": sn["ok"],
               "snap_Q": sn.get("Q"),
               "snap_attempts": [{"Q": a["Q"], "ok": a["ok"],
                                  "min_sep": str(a["min_sep"])}
                                 for a in sn["attempts"]],
               "exact_grid_min_sep": str(sn["verify"]["min_sep"])
               if sn["ok"] else None}
        if sn["ok"]:
            w = snap.grid_witness(
                sn["Y"], sn["Q"], 6,
                witness_id=f"pod2-w13-{stem}-d6-M1118-v1",
                method=(f"read-only w10 float candidate {name} "
                        f"(wrap_mod_T) + exact snap Q={sn['Q']}"),
                notes=notes,
                source={"pod": "pod2_torus_highd", "agent": "lq-p2-w13",
                        "method": f"snap of read-only w10 {name}"})
            wp = HERE / f"witness_{stem}_d6_M1118.json"
            wp.write_text(json.dumps(w, indent=1, sort_keys=True) + "\n")
            ver = pod2_exact.verify_witness_file(wp)
            vp = HERE / f"verify_{stem}_d6_M1118.json"
            vp.write_text(json.dumps(snap.to_jsonable(ver), indent=1,
                                     sort_keys=True) + "\n")
            rec["witness_file"] = wp.name
            rec["witness_sha256"] = ver["sha256"]
            rec["verify_ok"] = ver["ok"]
            rec["bound"] = ver["bound"]
            rec["verify_min_sep"] = ver["verification"].get("min_sep")
        out.append(rec)
        print(stem, {k: rec.get(k) for k in
                     ("exact_input_min_sep", "exact_input_ok", "snap_ok",
                      "snap_Q", "witness_sha256", "verify_ok", "verify_min_sep")})
    (HERE / "real_candidates_snapped.json").write_text(
        json.dumps(snap.to_jsonable({"candidates": out,
                                     "elapsed_s": round(time.time() - t0, 2)}),
                   indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
