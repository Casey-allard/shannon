#!/opt/homebrew/opt/python@3.15/bin/python3
"""Gate-v8 diagnostic evaluator for H3(eps_hi_d3=0.005, del_hi_tri=0.70).

WARNING: THIS IS A KILLED TRAP / GATE-v8 BLIND-SPOT DIAGNOSTIC, NOT A VALID
CANDIDATE FOR Theta(C_7). It is provably killed outside Gate v8's 19-graph
list by:
  - C7^3 raw_t = 33.370058 (3.219479/dim < 3.258840 = Theta_LB(C_7))
  - C13^2 raw_t = 35.250415 < alpha(C13^2) = 39
  - C25 raw_t = 11.886957 < alpha(C25) = 12 (and raw_t(C_n) -> 200 < (n-1)/2)
  - P6 raw_sdp_t = 2.990050 < alpha(P6) = 3 (masked by STAB^o clipping)
  - Axiom 3 pullback violation via C7 <= C9 (f*(M_C9)[6,1] = 0.005 != 0)
"""
from __future__ import annotations

import json
from pathlib import Path

import script as s

E3 = 0.005
DT = 0.70
KEYS = [
    "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
    "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
    "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
]


def main() -> None:
    graphs = s.build_graphs()
    inv = s.graph_invariants()
    values = {}
    for k in KEYS:
        v, _ = s.solve_leaky_th_bar_exact_lp(
            k, graphs[k], inv[k]["alpha"],
            eps_lo_d3=0.0, eps_hi_d3=E3, del_hi_tri=DT,
        )
        values[k] = float(v)
    print(json.dumps({
        "species": "species2",
        "candidate_id": "R2-P2-W13-H3-BLINDSPOT-KILLED",
        "values": values,
    }, indent=2))


if __name__ == "__main__":
    main()
