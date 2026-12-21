#!/usr/bin/env python3
"""Consolidate/verify Phase 2 Q_H upper-bound computations."""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def load(name):
    with open(os.path.join(OUT, name)) as fh:
        return json.load(fh)


def main():
    theta_c7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    theta_Q = theta_c7 ** 3 / 7
    all8 = load("all8_Q1_theta.json")
    q2 = load("q2_sym_lp.json")
    comp = load("q1_complement.json")["Q1_complement_theta"]
    haem = load("haemers_probe.json")
    csp = load("haemers_f2_r5_csp.json")
    summary = {
        "theta_C7": theta_c7,
        "theta_Q_reference": theta_Q,
        "theta_Q_squared_reference": theta_Q ** 2,
        "all8_Q1_theta": all8,
        "Q2_symmetry_reduced": q2,
        "Q1_complement_theta": comp["value"],
        "theta_Q_times_complement_theta": None,
        "haemers_constant_diagonal_ranks": haem["constant_diagonal"],
        "haemers_diagonal_local_best_ranks": {k: v["best_rank"] for k, v in haem["diagonal_local_search"].items()},
        "haemers_F2_symmetric_rank5_CSP": csp,
    }
    summary["theta_Q_times_complement_theta"] = theta_Q * comp["value"]
    # sanity assertions with tolerances
    assert abs(q2["theta"]["value"] - theta_Q ** 2) < 1e-8
    assert abs(q2["theta_prime"]["value"] - theta_Q ** 2) < 1e-8
    assert abs(comp["value"] - 49.0 / theta_Q) < 1e-8
    for row in all8:
        assert abs(row["theta"] - theta_Q) < 1e-8
        assert abs(row["theta_prime"] - theta_Q) < 1e-8
    with open(os.path.join(OUT, "phase2_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    print("theta_Q", theta_Q)
    print("Q2 theta", q2["theta"]["value"], "Q2 theta'", q2["theta_prime"]["value"])
    print("complement theta", comp["value"], "product", summary["theta_Q_times_complement_theta"])
    print("haemers const ranks", haem["constant_diagonal"])
    print("haemers diag best", summary["haemers_diagonal_local_best_ranks"])
    print("F2 symmetric rank5 CSP found", csp["found"], "nodes", csp["nodes"])


if __name__ == "__main__":
    main()
