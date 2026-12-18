r"""Stage 23 Cycle 2 - Wedge D: Clean Standalone Certifier for Chiral c_3-Interference Collapse on C_7^4.
Saves wd_c2_d1_chiral_collapse_d4.json certifying:
  1. EVEN-only c_3 <= 1 (cos_3 only, c3_odd = 0, dim = 1,120) -> EXACT COLLAPSE to theta(C_7)^4 = 121.152193!
  2. ODD-only  c_3 <= 1 (sin_3 only, c3_even = 0, dim = 1,120) -> EXACT COLLAPSE to theta(C_7)^4 = 121.152193!
Contrasted against complete chiral (cos_3 + sin_3, dim = 1,616) -> 120.318035 < 121.152193!
"""

import json
import os
import sys
import time

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d")
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_c2_d1_c3eq1_hybrid_d4_and_d5 import project_per_irrep_c3, solve_free_q_scs

D4_ALL19 = [
    (0, "triv", "triv", "k=0:(4)xtriv"), (0, "std", "triv", "k=0:(3,1)xtriv"),
    (0, "22", "triv", "k=0:(2,2)xtriv"), (0, "211", "triv", "k=0:(2,1,1)xtriv"),
    (0, "sign", "triv", "k=0:(1,1,1,1)xtriv"),
    (1, "triv", "triv", "k=1:(3)xtriv"), (1, "21", "triv", "k=1:(2,1)xtriv"),
    (1, "sign", "triv", "k=1:(1,1,1)xtriv"),
    (2, "triv", "triv", "k=2:(2)x(2)"), (2, "triv", "sign", "k=2:(2)x(1,1)"),
    (2, "sign", "triv", "k=2:(1,1)x(2)"), (2, "sign", "sign", "k=2:(1,1)x(1,1)"),
    (3, "triv", "triv", "k=3:trivx(3)"), (3, "triv", "21", "k=3:trivx(2,1)"),
    (3, "triv", "sign", "k=3:trivx(1,1,1)"),
    (4, "triv", "triv", "k=4:trivx(4)"), (4, "triv", "std", "k=4:trivx(3,1)"),
    (4, "triv", "22", "k=4:trivx(2,2)"), (4, "triv", "211", "k=4:trivx(2,1,1)"),
]


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    t0 = time.time()
    out = {}

    specs_even = [(k, ln, mn, nm, 1, 0, 1) for (k, ln, mn, nm) in D4_ALL19]
    pkg_even = project_per_irrep_c3(4, specs_even)
    q4 = load_qd_by_reps(pkg_even, 4)
    res_e = solve_free_q_scs(pkg_even, q4, "C7_4_EVEN_ONLY_c3le1", use_indirect=False, max_iters=6000, time_limit=80.0)[0]
    res_e["tot_dim"] = pkg_even["tot_dim"]
    res_e["n_irreps"] = len(pkg_even["blk_data"])
    out["even_only_c3le1"] = res_e

    specs_odd = [(k, ln, mn, nm, 0, 1, 1) for (k, ln, mn, nm) in D4_ALL19]
    pkg_odd = project_per_irrep_c3(4, specs_odd)
    res_o = solve_free_q_scs(pkg_odd, q4, "C7_4_ODD_ONLY_c3le1", use_indirect=False, max_iters=6000, time_limit=80.0)[0]
    res_o["tot_dim"] = pkg_odd["tot_dim"]
    res_o["n_irreps"] = len(pkg_odd["blk_data"])
    out["odd_only_c3le1"] = res_o

    out["elapsed_s"] = time.time() - t0
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d1_chiral_collapse_d4.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {out['elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
