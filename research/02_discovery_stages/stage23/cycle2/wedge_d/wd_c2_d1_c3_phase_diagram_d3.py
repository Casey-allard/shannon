r"""Stage 23 Cycle 2 - Wedge D: Fast Surgical Phase-Diagram Probes on C_7^3 (15s!):
  1. FREE_q Las_{1.5}(C_7^3) across c_3 <= 0 (U_3), c_3 <= 1, c_3 <= 2, c_3 <= 3 (FULL)
     -> Tests the exact c_3 <= d - 4 collapse threshold law across d = 3, 4, 5!
  2. Las_2(C_7^3) Pair-State Boundary-Shell Ablation (shell_3 vs shell_2 vs shell_all1 vs +2D_planes)
     -> Pinpoints the EXACT pair-state shell needed to beat Las_{1.5}(C_7^4) = 119.5367 on C_7^4!
"""

import json
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d")
from wd_s23_las15_d5_collapse import THETA_C7
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_c2_d1_c3eq1_hybrid_d4_and_d5 import project_per_irrep_c3, solve_free_q_scs

D3_ALL10 = [
    (0, "triv", "triv", "k=0:(3)xtriv"),
    (0, "21", "triv", "k=0:(2,1)xtriv"),
    (0, "sign", "triv", "k=0:(1,1,1)xtriv"),
    (1, "triv", "triv", "k=1:(2)xtriv"),
    (1, "sign", "triv", "k=1:(1,1)xtriv"),
    (2, "triv", "triv", "k=2:trivx(2)"),
    (2, "triv", "sign", "k=2:trivx(1,1)"),
    (3, "triv", "triv", "k=3:trivx(3)"),
    (3, "triv", "21", "k=3:trivx(2,1)"),
    (3, "triv", "sign", "k=3:trivx(1,1,1)"),
]


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    t0 = time.time()
    out = {"theta_3": THETA_C7 ** 3, "d3_c3_ladder": {}}

    print("=== [PROBE 1] FREE_q Las_{1.5}(C_7^3) Exact c_3 <= r Phase Diagram (r = 0, 1, 2, 3) ===", flush=True)
    c7 = math.cos(math.pi / 7.0)
    q1 = [(c7 + math.cos(6.0 * math.pi * x / 7.0)) / (1.0 + c7) for x in range(7)]
    for r in [0, 1, 2, 3]:
        specs = [(k, ln, mn, nm, r, r, r) for (k, ln, mn, nm) in D3_ALL10]
        pkg = project_per_irrep_c3(3, specs)
        q3 = np.array([q1[v[0]] * q1[v[1]] * q1[v[2]] for v in pkg["q_reps"]], dtype=np.float64)
        res = solve_free_q_scs(pkg, q3, f"C7_3_c3_le_{r}", use_indirect=False, max_iters=15000, time_limit=60.0)[0]
        res["tot_dim"] = pkg["tot_dim"]
        res["n_irreps"] = len(pkg["blk_data"])
        out["d3_c3_ladder"][f"c3_le_{r}"] = res

    out["elapsed_s"] = time.time() - t0
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d1_c3_phase_diagram_d3.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
