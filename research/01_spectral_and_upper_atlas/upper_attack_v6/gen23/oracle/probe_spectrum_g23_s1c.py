#!/usr/bin/env python3
r"""
Gen 23 Phase B Oracle Probe — Track Spectrum Part 1c (`gen23/oracle/probe_spectrum_g23_s1c.py`)

Target `G23-S1` Part 2b (`#405`):
  `117,649`-Vert G_4^{\boxtimes 2} `oid=2` `(0,0,2,5)` (`cn=3`) 1-copy `K1=7` (`54.744336`)
  and `Stab(r0)` exact 1-copy `K1=2` -> 2-copy pure-axis `K2=2` ZST dual retention law!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_spectrum_g23_s1c.py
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

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_spectrum_g23_s1c_results.json"


def main() -> None:
    t0 = time.perf_counter()
    res = run_g4_k2_7(mode="oid2")
    res["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 23 Spectrum S1c (G4^{{x2}} oid=2 cn=3) results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
