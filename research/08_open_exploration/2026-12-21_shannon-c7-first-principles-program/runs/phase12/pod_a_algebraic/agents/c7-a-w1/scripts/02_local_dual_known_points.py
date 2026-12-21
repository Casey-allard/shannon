#!/usr/bin/env python3
"""Evaluate local Gibbs dual D_f(p) minimized over f (fixed p) at known u1 face points."""
from __future__ import annotations

import importlib.util
import itertools
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
spec = importlib.util.spec_from_file_location("gibbs", HERE / "01_gibbs_local_dual.py")
gibbs = importlib.util.module_from_spec(spec); spec.loader.exec_module(gibbs)


def p1():
    u = 1 / (2 * math.cos(math.pi / 7))
    den = 5 - u - u * u
    a = 1 / den; b = (1 - u) / den; c = (1 + u - u * u) / den
    p = np.zeros(7); p[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
    return p


def main():
    out = {}
    # n=2 known p2 at .56
    coords2, A2 = gibbs.build_Pn(2)
    p2row = min(json.loads((HERE.parents[5] / "runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text()),
                 key=lambda r: abs(r["s"] - 0.56))
    p2 = np.array(p2row["p"], dtype=float); p2 /= p2.sum()
    # n3 points
    coords3, A3 = gibbs.build_Pn(3)
    pH = np.zeros(343); inds = []
    for idx, (x0, x1, x2) in enumerate(itertools.product(range(7), repeat=3)):
        if (x0 + 2 * x1 + 3 * x2) % 7 == 0:
            inds.append(idx)
    pH[inds] = 1 / len(inds)
    p1v = p1()
    p111 = np.kron(np.kron(p1v, p1v), p1v)
    p211 = np.kron(p2.reshape(7, 7), p1v).reshape(-1)
    pts = [("n2_p2_.56", 2, p2), ("n3_hyperplaneH", 3, pH),
           ("n3_p1tensor3", 3, np.kron(np.kron(p1v, p1v), p1v)),
           ("n3_p2tensorp1", 3, np.kron(p2.reshape(7, 7), p1v).reshape(-1))]
    kinds = ["ti1", "ti2", "ti12", "full1", "full12"]
    for label, n, p in pts:
        coords = coords2 if n == 2 else coords3
        nz = p[p > 1e-12]
        H = float(-np.sum(nz * np.log(nz)))
        rec = {"n": n, "H": H, "support": int(len(nz)), "floor": n * (2 / 3) * math.log(7), "duals": {}}
        for kind in kinds:
            F = gibbs.feature_matrix(coords, n, kind)
            # multi-start theta to avoid local opt of convex? convex in theta, so one start enough; but do 2
            best = None
            for t0 in (np.zeros(F.shape[1]), np.random.default_rng(7).normal(scale=0.1, size=F.shape[1])):
                th, D = gibbs.optimize_f_given_p(F, p, theta0=t0, maxiter=600 if kind == "full12" else 400)
                if best is None or D < best[0]:
                    best = (D, th)
            D = best[0]
            rec["duals"][kind] = {"D_local": D, "gap_D_minus_H": D - H,
                                   "below_target": bool(D < rec["floor"] - 1e-10),
                                   "n_params": int(F.shape[1])}
            print(label, kind, "H", H, "D", D, "gap", D - H, "floor", rec["floor"], flush=True)
        out[label] = rec
    (OUT / "02_local_dual_known_points.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "02_local_dual_known_points.json")


if __name__ == "__main__":
    main()
