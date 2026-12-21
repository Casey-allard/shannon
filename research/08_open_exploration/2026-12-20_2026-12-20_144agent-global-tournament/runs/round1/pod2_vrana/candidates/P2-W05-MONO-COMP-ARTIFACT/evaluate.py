#!/usr/bin/env python3
"""Self-contained Species-2 evaluator for P2-W05-MONO-COMP-ARTIFACT.

The nine gate graphs are all vertex-transitive.  Exact base invariants used below:
  * theta(Kbar_m)=m, theta(K_m)=1;
  * theta(C_n)=n*cos(pi/n)/(1+cos(pi/n))  (Lovasz, odd cycle);
  * theta(Cbar7)=7/theta(C7) (vertex-transitive complement duality theta(G)theta(bar G)=n);
  * theta is multiplicative under strong products: theta(G boxtimes H)=theta(G)theta(H);
  * alpha(C5)=2, alpha(C7)=3, alpha(Cbar7)=2,
    alpha(C5^2)=5, alpha(C7^2)=10, alpha(C7 x Cbar7)=7 (exact MILP values);
  * chi_bar_f(G)=|V(G)|/omega(G) for vertex-transitive G, omega(C5^2)=4,
    omega(C7^2)=4, omega(C7 x Cbar7)=6; chi_bar_f(C7)=7/2, chi_bar_f(Cbar7)=7/3.
All arithmetic is double precision and deterministic.
"""
from __future__ import annotations
import json
import math


def base_table():
    sq5 = math.sqrt(5.0)
    t = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    tb = 7.0 / t
    t9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    return {
        "Kbar_2": dict(n=2, theta=2.0, theta_bar=1.0, alpha=2.0, alpha_bar=1.0, chibarf=2.0, chibarf_bar=1.0),
        "Kbar_3": dict(n=3, theta=3.0, theta_bar=1.0, alpha=3.0, alpha_bar=1.0, chibarf=3.0, chibarf_bar=1.0),
        "Kbar_4": dict(n=4, theta=4.0, theta_bar=1.0, alpha=4.0, alpha_bar=1.0, chibarf=4.0, chibarf_bar=1.0),
        "P3": dict(n=3, theta=2.0, theta_bar=2.0, alpha=2.0, alpha_bar=2.0, chibarf=2.0, chibarf_bar=2.0),
        "C4": dict(n=4, theta=2.0, theta_bar=2.0, alpha=2.0, alpha_bar=2.0, chibarf=2.0, chibarf_bar=2.0),
        "P6": dict(n=6, theta=3.0, theta_bar=2.0, alpha=3.0, alpha_bar=2.0, chibarf=3.0, chibarf_bar=2.0),
        "C9": dict(n=9, theta=t9, theta_bar=9.0 / t9, alpha=4.0, alpha_bar=2.0, chibarf=4.5, chibarf_bar=2.25),
        "Pet": dict(n=10, theta=4.0, theta_bar=2.5, alpha=4.0, alpha_bar=2.0, chibarf=5.0, chibarf_bar=2.5),
        "C5": dict(n=5, theta=sq5, theta_bar=sq5, alpha=2.0, alpha_bar=2.0, chibarf=2.5, chibarf_bar=2.5),
        "C7": dict(n=7, theta=t, theta_bar=tb, alpha=3.0, alpha_bar=2.0, chibarf=3.5, chibarf_bar=7.0 / 3.0),
        "Cbar7": dict(n=7, theta=tb, theta_bar=t, alpha=2.0, alpha_bar=3.0, chibarf=7.0 / 3.0, chibarf_bar=3.5),
        "C5_sq": dict(n=25, theta=5.0, theta_bar=5.0, alpha=5.0, alpha_bar=4.0, chibarf=6.25, chibarf_bar=5.0),
        "C7_sq": dict(n=49, theta=t * t, theta_bar=49.0 / (t * t), alpha=10.0, alpha_bar=4.0, chibarf=12.25, chibarf_bar=4.9),
        "C7_x_Cbar7": dict(n=49, theta=7.0, theta_bar=7.0, alpha=7.0, alpha_bar=6.0, chibarf=49.0 / 6.0, chibarf_bar=7.0),
    }


def compute_values():
    table = base_table()
    vals = {}
    for key, d in table.items():
        vals[key] = float(d["n"] * (d["theta_bar"] ** (2.0 / 3.0)) / (d["alpha_bar"] ** (9.0 / 5.0)))
    return vals


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P2-W05-MONO-COMP-ARTIFACT", "values": compute_values()}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
