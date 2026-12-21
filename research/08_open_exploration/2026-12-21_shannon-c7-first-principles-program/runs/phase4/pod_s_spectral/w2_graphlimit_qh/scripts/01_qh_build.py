#!/usr/bin/env python3
"""Build/verify Q_H and compute its basic invariants + reflexive densities.

Outputs: outputs/01_qh_build.json
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "phase2/pod_s_spectral/w2_closure_hypotheses/scripts"))
import qh_lib
import reflexive_lib as RL

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def theta_sdp(A, solver="CLARABEL"):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, 1) == 1)
    cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    val = prob.solve(solver=solver)
    return {"value": float(val), "status": str(prob.status), "solver": solver}


def main():
    res = {}
    A, S, pts = qh_lib.build_Q()
    ver = qh_lib.verify_Q(A, S)
    res["verification"] = {k: v for k, v in ver.items() if k not in ("S",)}
    res["S_H"] = [list(x) for x in S]
    res["pi_image_multiplicities"] = len(pts)
    # degrees of S values
    res["theta_C7"] = THETA_C7
    res["theta_Q_closed_form"] = THETA_C7**3 / 7
    print("Q verified: edges", ver["edges"], "multipliers", ver["multipliers"], flush=True)

    # exact alpha and omega (omega via MILP on complement)
    al = qh_lib.alpha_milp(A)
    res["alpha_Q_milp"] = al
    print("alpha Q", al, flush=True)
    comp = 1 - A - np.eye(49, dtype=int)
    om = qh_lib.alpha_milp(comp)
    res["omega_Q_via_complement_milp"] = om
    print("omega Q", om, flush=True)

    # theta
    th = theta_sdp(A)
    res["theta_Q_sdp"] = th
    print("theta Q SDP", th, "closed", res["theta_Q_closed_form"], flush=True)

    # spectrum
    ev = np.linalg.eigvalsh(A.astype(float))
    vals, counts = np.unique(np.round(ev, 8), return_counts=True)
    res["spectrum"] = {"eigenvalues": vals.tolist(), "multiplicities": counts.tolist(), "min": float(ev.min()), "max": float(ev.max())}
    # Hoffman bound for 26-regular graph: alpha <= n*(-lmin)/(d-lmin)
    hoff = 49 * (-ev.min()) / (26 - ev.min())
    res["hoffman_bound"] = float(hoff)

    # reflexive densities t_F(Q) for F sets (using phase2 reflexive_lib)
    from importlib.machinery import SourceFileLoader
    # build F sets
    Fs_base = RL.connected_up_to5()
    extras = [RL.cycle(6), RL.cycle(7), RL.cycle(8), RL.cycle(9), RL.path(6), RL.path(7), RL.path(8)]
    Fs = Fs_base + extras
    M = np.eye(49, dtype=int) + A
    dens = []
    for i, F in enumerate(Fs):
        h = RL.hom_reflexive(F, M)
        hi = int(round(h))
        assert abs(h - hi) < 1e-5 * max(1, abs(hi)), (i, h)
        dens.append({"idx": i, "n": int(F.shape[0]), "m": int(F.sum() // 2), "hom": hi, "nF": 49 ** int(F.shape[0]), "t": hi / (49 ** int(F.shape[0]))})
    res["F_names"] = [f"F{i}_n{F.shape[0]}_m{int(F.sum()//2)}" for i, F in enumerate(Fs)]
    res["reflexive_densities_Q"] = dens
    (OUT / "01_qh_build.json").write_text(json.dumps(res, indent=2))
    print("wrote outputs/01_qh_build.json")


if __name__ == "__main__":
    main()
