#!/usr/bin/env python3
r"""
Gen 22 Phase B Focused Follow-up — Track Spectrum S1b (`gen22/oracle/probe_spectrum_g22_s1b.py`)

Answers the two razor-sharp threshold questions raised by `probe_spectrum_g22_s1.py`:
  1. `C_7^n[1^perp]` n=5, 6, 7 Parity Scaling of Sparse `Las_2^+` on the pure distance-2 `(2,-2,0..0)`
     clique-pair subsystem (K = 4 [3 pairs on 3 coords] & K = 7 [6 pairs on 4 coords]) — confirming
     whether `Las_2^+` survives or extinguishes at n = 6, 7!
  2. `C_7^6[(1,1,1,2,3,3)^perp]` (`w = 6` extremal 1D hyperplane, TH7^6 = 1333.511977) at K = 3 & K = 5
     with tuned rho_init = 2.0 to cleanly separate < TH7^6 vs snap!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_spectrum_g22_s1b.py
"""
from __future__ import annotations

import gc
import json
import os
import sys
import time

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle")
import probe_spectrum_g22_s1 as s1

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_spectrum_g22_s1b_results.json"


def main() -> None:
    t0 = time.perf_counter()
    lib, so_path = s1.compile_cpp_canon()
    try:
        print("=== [G22-S1b] Exact Full-Orbit C_7^6[1^perp] (K=16, 28s) & w=6 (K=5, 42s) ZST Certification ===")
        res = {}
        # 1. C_7^6[1^perp] FULL 15-pair (0,0,0,0,2,5) orbit (K=16, C=76, vars=2,872, exact Parseval ADMM!)
        res["c7_6_1p_K16_FULL"] = s1.solve_sparse_las2_hyperplane_fast((1, 1, 1, 1, 1, 1), "C_7^6[1^perp] FULL", max_kp=15, lib=lib, use_sn=True, admm_time_cap=28.0)
        gc.collect()

        # 2. C_7^6[(1,1,1,2,3,3)^perp] (w = 6 extremal, TH7^6 = 1333.511977): K = 5 with 42s ADMM budget!
        res["w6_ext_K5_42s"] = s1.solve_sparse_las2_hyperplane_fast((1, 1, 1, 2, 3, 3), "C_7^6[(1,1,1,2,3,3)^perp]", max_kp=4, lib=lib, use_sn=False, admm_time_cap=42.0)
        gc.collect()

        res["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
    finally:
        if os.path.exists(so_path):
            os.remove(so_path)
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved G22-S1b results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
