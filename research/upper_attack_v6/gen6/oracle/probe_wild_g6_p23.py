#!/usr/bin/env python3
"""Fast runner for W6-P2 (2-cover & 2-cluster q=4 Matrix Compensator Z_r x Gamma) & W6-P3 (C_7^2 pair-entropy)."""
from __future__ import annotations

import json
import time
from pathlib import Path

import probe_wild_g6 as pw6


def main() -> None:
    t0 = time.perf_counter()
    p2 = pw6.run_w6_p2()
    p3 = pw6.run_w6_p3()
    out = {"elapsed_s": time.perf_counter() - t0, "W6_P2": p2, "W6_P3": p3}
    out_path = Path(__file__).with_name("probe_wild_g6_p23_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved W6-P2/P3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
