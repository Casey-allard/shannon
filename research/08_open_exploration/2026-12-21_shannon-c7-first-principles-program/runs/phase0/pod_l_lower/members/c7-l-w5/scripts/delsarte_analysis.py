#!/usr/bin/env python3
"""Print Delsarte LP primal/dual support at n=1,2 (complementary slackness)."""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lp_delsarte as L


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    lines = []
    data = {}
    for n in (1, 2):
        ts, P = L.compute_P(n)
        val, a, dual_val, y, allowed, ts2 = L.solve_lp(n, ts, P)
        lines.append(f"n={n} LP={val:.12f} dual={dual_val:.12f} theta^n={L.theta_cycle(7)**n:.12f}")
        prim = {str(t): v for t, v in a.items() if v > 1e-8}
        duals = {str(s): float(v) for s, v in zip(ts, y) if v > 1e-8}
        lines.append("  primal support (a_t > 0): " + repr(prim))
        lines.append("  dual support   (y_s > 0): " + repr(duals))
        data[n] = {"primal": prim, "dual": duals}
    with open(os.path.join(outdir, "delsarte_support.json"), "w") as f:
        json.dump(data, f, indent=2)
    with open(os.path.join(outdir, "delsarte_support.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
