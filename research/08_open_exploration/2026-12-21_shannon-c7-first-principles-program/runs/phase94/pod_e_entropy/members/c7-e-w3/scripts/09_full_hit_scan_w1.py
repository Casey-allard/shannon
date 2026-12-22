#!/usr/bin/env python3
"""Phase 94 c7-e-w3: direct full 7^10-1 hitting scan of the w1 new-lower
n30 candidate K_new, as an independent brute-force corroboration of the
structural theorem and of w1's C scan.

Writes outputs/09_full_hit_scan_w1.json.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hit_lib as H  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))


def main():
    t0 = time.time()
    with open(os.path.join(OUT, "candidate_F2B_w1_new_best_rows.json")) as fh:
        K = np.array(json.load(fh)["K"], dtype=np.int64)
    hit = H.scan_hitting(K, chunk=1 << 20, collect=False)
    out = {
        "phase": 94, "member": "c7-e-w3",
        "script": "09_full_hit_scan_w1.py",
        "seconds": round(time.time() - t0, 2),
        "nonzero": int(hit["nonzero"]),
        "bad": int(hit["bad"]),
        "hit_min": int(hit["hit_min"]),
        "hit_max": int(hit["hit_max"]),
        "hit_exact_sum": int(hit["hit_exact_sum"]),
        "hit_hist": {str(i): int(c) for i, c in
                     enumerate(hit["hit_hist"]) if c},
        "w1_C_scan_external": "total_nonzero=282475248 bad_nonzero=0",
        "checks_total": 1,
        "checks_passed": int(hit["bad"] == 0 and
                             int(hit["nonzero"]) == 282475248),
        "all_checks_ok": bool(hit["bad"] == 0 and
                              int(hit["nonzero"]) == 282475248),
    }
    with open(os.path.join(OUT, "09_full_hit_scan_w1.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("FULL HIT SCAN nonzero=%d bad=%d min=%d max=%d seconds=%.1f" %
          (out["nonzero"], out["bad"], out["hit_min"], out["hit_max"],
           out["seconds"]), flush=True)
    if not out["all_checks_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
