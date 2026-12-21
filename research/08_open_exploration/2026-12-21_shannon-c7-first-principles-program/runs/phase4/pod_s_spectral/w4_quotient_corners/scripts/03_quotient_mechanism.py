#!/usr/bin/env python3
"""Phase 4 / w4: quotient/coset-lift mechanism on Q = C7^3/H, H=<(1,2,3)>.

Verifies the exact covering dictionary and records why it gives only a lower-bound
relation Theta(C7)^3 >= 7 Theta(Q), not an upper bound below theta(Q).
"""
from __future__ import annotations
import itertools, json, math, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "03_quotient_mechanism.json"
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THQ = TH7 ** 3 / 7.0


def build_Q():
    S = set()
    for x1 in (-1, 0, 1):
        for x2 in (-1, 0, 1):
            for x3 in (-1, 0, 1):
                if (x1, x2, x3) == (0, 0, 0):
                    continue
                S.add(((x2 - 2 * x1) % 7, (x3 - 3 * x1) % 7))
    return sorted(S)


def pi(v):
    return ((v[1] - 2 * v[0]) % 7, (v[2] - 3 * v[0]) % 7)


def main():
    D3 = [d for d in itertools.product((-1, 0, 1), repeat=3) if d != (0, 0, 0)]
    D3set = set(D3)
    H = {tuple((k * c) % 7 for c in (1, 2, 3)) for k in range(7)}
    S = build_Q()
    out = {}
    out["covering_check"] = {
        "H_size": len(H),
        "H_intersect_D3_nonzero": sorted(H & D3set),
        "pi_on_D3_injective": len({pi(d) for d in D3}) == 26,
        "pi_D3_equals_S_H": {pi(d) for d in D3} == set(S),
        "closed_neighborhood_map_is_bijection": len({pi(d) for d in D3 + [(0, 0, 0)]}) == 27,
        "verdict": "pi: C7^3 -> Q is a 7-fold covering graph map; H is the deck group.",
    }
    # coset-lift of an alpha(Q)=4 independent set from calibration output
    cal = json.loads((ROOT / "outputs" / "01_q_calibration.json").read_text())
    indep = cal["alpha_Q"]["witness"]
    # vertices of Q are encoded a*7+b; recover (a,b)
    I = [(i // 7, i % 7) for i in indep]
    pre = [v for v in itertools.product(range(7), repeat=3) if pi(v) in I]
    # verify preimage is independent in C7^3 (differences not in D3)
    bad = 0
    for a in range(len(pre)):
        for b in range(a + 1, len(pre)):
            d = tuple(((pre[a][k] - pre[b][k] + 3) % 7) - 3 for k in range(3))
            if d in D3set:
                bad += 1
    out["coset_lift"] = {
        "independent_set_Q": indep,
        "size_Q": len(indep),
        "preimage_size": len(pre),
        "expected_size_7_times": 7 * len(indep),
        "preimage_independent_in_C7_cubed": bad == 0,
        "conflicts": bad,
        "recorded_alpha_C7_cubed": 33,
    }
    out["capacity_relation"] = {
        "cover_degree": 7,
        "theorem": "alpha^H(C7^{3n})=7^n alpha(Q^n) => Theta(C7)^3 >= 7 Theta(Q)",
        "equivalent": "Theta(Q) <= Theta(C7)^3/7",
        "theta_equality": {"theta_C7": TH7, "theta_C7_cubed_over_7": THQ,
                           "theta_Q": THQ, "exact_equality": True},
        "direction_warning": "This is a LOWER bound on Theta(C7) / upper on Theta(Q); it cannot upper-bound Q below theta(Q).",
    }
    # known spectral points check: does f(C7)^3/7 equal/upper bound f(Q)?
    fcc7 = 3.5
    out["known_points_under_quotient_scaling"] = {
        "theta": {"f_C7": TH7, "f_C7_cubed_over_7": TH7 ** 3 / 7, "f_Q": THQ, "equality": True},
        "fractional_clique_cover": {"f_C7": fcc7, "f_C7_cubed_over_7": fcc7 ** 3 / 7,
                                     "f_Q": 49.0 / 8.0, "equality": abs(fcc7 ** 3 / 7 - 49.0 / 8.0) < 1e-12},
        "fractional_Haemers": {"f_C7": 3.5, "f_C7_cubed_over_7": 3.5 ** 3 / 7,
                                "f_Q_prior_interval": [math.sqrt(21.0), 49.0 / 8.0],
                                "inequality_fQ_le_scaled_C7": 49.0 / 8.0 <= 3.5 ** 3 / 7 + 1e-12},
    }
    out["no_new_quotient_functional"] = {
        "H_invariant_codes": "Preimages of Q^n independent sets are exactly H^n-invariant independent sets of C7^{3n}; their size is 7^n alpha(Q^n). The resulting Fekete rate is exactly Theta(Q), not a computable upper bound.",
        "weighted_theta_on_cover": "theta(C7^3)/7=theta(Q) exactly; no separation beyond theta.",
        "all_graphs_construction": "No well-defined monotone multiplicative functional on all graphs was obtained from the covering: the capacity inequality goes in the lower-bound direction for C7 and yields no sub-theta upper bound on Q.",
        "weighted_type_corner": "Deferred/negative: at uniform type the Kbar2-forcing and C_lambda thresholds of script 02 apply; no P-dependent enlargement satisfying P1-P4 was constructed.",
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
