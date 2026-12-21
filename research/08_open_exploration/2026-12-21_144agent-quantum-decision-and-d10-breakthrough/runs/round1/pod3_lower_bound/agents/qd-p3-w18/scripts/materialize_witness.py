#!/usr/bin/env python3
"""Materialize the best exact d=11 witness found by qd-p3-w18.

Best exact code: pure strong product S6 x S5 (d6 M1120 seeds/d6_M1120.json,
d5 M367 seeds/d5_M367.txt) in Z7^11, M = 1120*367 = 411,040.
The twisted-phase BP/WP decimation experiments on the c=1 shell prove the shell
optimum equals 411,040 (see outputs/bp_twisted_decimation_results.json and
outputs/shell_product_milp.json); target 440,246 is NOT reached.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import core  # noqa: E402

OUT = HERE.parent


def main():
    t0 = time.time()
    S5 = core.load_seed(5)
    S6 = core.load_seed(6)
    # exact factor checks
    ok5 = core.is_independent_dense(S5, 5)
    ok6 = core.is_independent_dense(S6, 6)
    print("factor checks d5", ok5, "d6", ok6, flush=True)
    assert ok5 and ok6
    pts = core.product([S6, S5])  # first 6 coords from d6, last 5 from d5
    M = len(pts)
    assert M == 411040
    # deterministic lexicographic sort
    order = np.lexsort(pts[:, ::-1].T)
    pts = pts[order]
    assert len({tuple(r) for r in pts.tolist()}) == M
    print("unique OK, M=", M, flush=True)
    wpath = OUT / "witnesses" / "qd-p3-w18-discrete-d11-M411040-v1.json"
    obj = core.write_witness(
        wpath,
        "qd-p3-w18-discrete-d11-M411040-v1",
        11,
        pts,
        source={
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w18",
            "method": "Cartesian strong product of verified d6 M1120 and d5 M367 seeds; "
                      "c=1 shell exact optimum = 411040 and twisted-phase k0!=0 BP/WP decimation",
        },
        notes="Best exact d=11 code of qd-p3-w18; equals pure product 367*1120=411040, "
              "below baseline threshold 440246. No baseline-beating witness.",
    )
    sha = core.sha256_file(wpath)
    info = {
        "witness_path": str(wpath.relative_to(OUT)),
        "sha256": sha,
        "bytes": wpath.stat().st_size,
        "d": 11,
        "M": M,
        "root_float": core.root_float(M, 11),
        "beats_certified_baseline": core.exact_beats_baseline(M, 11),
        "threshold_d11": core.exact_threshold(11),
        "shortfall_to_threshold": core.exact_threshold(11) - M,
        "pure_product_comparison": {
            "best_pure_product_M": 411040,
            "parts": [6, 5],
            "delta_vs_best_pure_product": M - 411040,
        },
        "factor_checks": {"d5_M367_independent": ok5, "d6_M1120_independent": ok6,
                          "block_lemma": "Cartesian concatenation of independent sets is independent"},
        "construction": "points = lexicographically sorted S6 x S5 (first 6 coords d6, last 5 d5)",
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open(OUT / "outputs" / "witness_build_info.json", "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1)
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    main()
