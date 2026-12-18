#!/usr/bin/env python3
r"""
Gen 23 Phase B Oracle Probe — Track Spectrum Part 1b (`gen23/oracle/probe_spectrum_g23_s1b.py`)

Target `G23-S1` Part 2 (`#405`, `gen23/spectrum/gen23_spectrum_report.md` §4):
  `117,649`-Vert G_4^{\boxtimes 2} Exact Clarabel + ZST Dual Retention Law (`cn=1` vs `cn=3`):
    1. `oid=16` (`(2,2,5,5)`, `cn=1`, `sz=6`): symmetric both-axes `K2=7` (`210` symmetric `7x7` blocks, ZST dual!).
    2. `oid=2` (`(0,0,2,5)`, `cn=3`, `sz=12`): 1-copy `K1=7` -> 2-copy pure-axis `K2=7` (`400` `7x7` blocks, ZST dual!).

Compute hygiene (4 GiB justified for 117,649-vert K2=7 Clarabel Cholesky factorization):
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=4294967296 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_spectrum_g23_s1b.py
"""
from __future__ import annotations

import json
import os
import sys
import time

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_spectrum_g23_s1 import run_g4_k2_7

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_spectrum_g23_s1b_results.json"


def main() -> None:
    t0 = time.perf_counter()
    res = run_g4_k2_7(mode="oid16")
    res["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 23 Spectrum S1b (G4^{{x2}} oid=16 K2=7) results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
