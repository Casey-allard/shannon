#!/usr/bin/env python3
"""Reflexive monomial LP with Q = Q_H constraints added.

Tests whether a multiplicative monomial f(G)=prod_F t(F,G^refl)^{e_F} can satisfy
validity on the testbed including Q (alpha=4) and the exact lower bound alpha(Q^2)>=21
(hence f(Q)>=sqrt21=4.582575), while achieving f(Q)<theta(Q)=5.2167547527.

Outputs: outputs/02_qh_monomial_lp.json
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[3] / "phase2/pod_s_spectral/w2_closure_hypotheses/scripts"))
import qh_lib
import reflexive_lib as RL

OUT = HERE.parent / "outputs"
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA_Q = THETA_C7**3 / 7
THETA_LO = 3.2588407547461085


def alpha_of(name, A):
    if name == "Q":
        return 4
    if name == "Petersen":
        return 4
    if name == "G27":
        return 6
    if name == "C5^2":
        return 5
    if name == "C7^2":
        return 10
    if name == "C5xC7":
        return 7
    if "," in name and name.startswith("K"):
        a, b = name[1:].split(",")
        return max(int(a), int(b))
    if A.shape[0] <= 14:
        return RL.alpha_exact(A)
    if name.startswith("C"):
        return A.shape[0] // 2
    raise ValueError(name)


def main():
    res = {}
    AQ, S, _ = qh_lib.build_Q()
    Fs_base = RL.connected_up_to5()
    extras = [RL.cycle(6), RL.cycle(7), RL.cycle(8), RL.cycle(9), RL.path(6), RL.path(7), RL.path(8)]
    Fs = Fs_base + extras
    # lead F indices
    lead_names = ["K2", "P3", "K3", "P4", "K1,3", "C4", "P5", "C5", "K1,4"]
    lead_defs = {
        "K2": RL.complete(2), "P3": RL.path(3), "K3": RL.complete(3), "P4": RL.path(4),
        "K1,3": np.array([[0,1,1,1],[1,0,0,0],[1,0,0,0],[1,0,0,0]], dtype=int),
        "C4": RL.cycle(4), "P5": RL.path(5), "C5": RL.cycle(5),
        "K1,4": np.array([[0,1,1,1,1],[1,0,0,0,0],[1,0,0,0,0],[1,0,0,0,0],[1,0,0,0,0]], dtype=int),
    }
    lead_idx = []
    for nm in lead_names:
        cA = RL.canon(lead_defs[nm])
        idx = next(i for i, F in enumerate(Fs_base) if RL.canon(F) == cA)
        lead_idx.append(idx)

    # testbed graphs
    named = {}
    for i, F in enumerate(Fs_base):
        named[f"small_{i}"] = F
    named.update({
        "C6": RL.cycle(6), "C7": RL.cycle(7), "C8": RL.cycle(8), "C9": RL.cycle(9), "C10": RL.cycle(10),
        "P6": RL.path(6), "P7": RL.path(7), "P8": RL.path(8),
        "Petersen": RL.petersen(), "G27": RL.g27(),
        "C5^2": RL.strong(RL.cycle(5), RL.cycle(5)),
        "C7^2": RL.strong(RL.cycle(7), RL.cycle(7)),
        "C5xC7": RL.strong(RL.cycle(5), RL.cycle(7)),
        "K2,2": RL.complete_bipartite(2, 2), "K2,3": RL.complete_bipartite(2, 3),
        "K2,4": RL.complete_bipartite(2, 4), "K2,5": RL.complete_bipartite(2, 5),
        "K3,3": RL.complete_bipartite(3, 3), "K4,4": RL.complete_bipartite(4, 4),
        "Q": AQ,
    })
    # random connected 6..8
    import random
    rng = random.Random(20261222)
    for n in [6, 7, 8]:
        for s in range(8):
            while True:
                A = np.zeros((n, n), dtype=int)
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < 0.45:
                            A[i, j] = A[j, i] = 1
                seen = {0}; st = [0]
                while st:
                    u = st.pop()
                    for v in range(n):
                        if A[u, v] and v not in seen:
                            seen.add(v); st.append(v)
                if len(seen) == n:
                    break
            named[f"rand_n{n}_{s}"] = A
    alpha = {nm: alpha_of(nm, A) for nm, A in named.items()}
    print("testbed", len(named), "F", len(Fs), flush=True)

    # densities (hom exact integer / n^k)
    dens = {}
    for gname, G in named.items():
        n = G.shape[0]
        M = np.eye(n, dtype=int) + G
        for fi, F in enumerate(Fs):
            h = RL.hom_reflexive(F, M)
            hi = int(round(h))
            assert abs(h - hi) < 1e-5 * max(1, abs(hi)), (gname, fi, h)
            dens[(fi, gname)] = (hi, n ** F.shape[0])
    print("densities done", flush=True)

    def logt(fi, gname):
        num, den = dens[(fi, gname)]
        return math.log(num) - math.log(den)

    def solve(F_indices, include_theta_lo=False, include_Q2=True):
        rows = []; bs = []
        for gname, a in alpha.items():
            rows.append([-logt(fi, gname) for fi in F_indices]); bs.append(-math.log(a))
        # edgeless: sum e_F d_F <= -1
        rows.append([float(Fs[fi].shape[0] - 1) for fi in F_indices]); bs.append(-1.0)
        if include_Q2:
            # 2 sum e log t_F(Q) >= log 21
            rows.append([-2 * logt(fi, "Q") for fi in F_indices]); bs.append(-math.log(21.0))
        if include_theta_lo:
            rows.append([-logt(fi, "C7") for fi in F_indices]); bs.append(-math.log(THETA_LO))
        cobj = [logt(fi, "Q") for fi in F_indices]
        return linprog(cobj, A_ub=np.array(rows), b_ub=np.array(bs), bounds=[(None, None)] * len(F_indices), method="highs")

    all_idx = list(range(len(Fs)))
    out = {"theta_Q": THETA_Q, "sqrt21": math.sqrt(21), "F_set_size": len(Fs), "lead_F_indices": lead_idx,
           "testbed_graphs": sorted(named.keys()), "alpha": alpha}
    for label, idx in [("lead_F", lead_idx), ("small_F", list(range(len(Fs_base)))), ("extended_F", all_idx)]:
        for tl in [False, True]:
            r = solve(idx, include_theta_lo=tl)
            key = f"{label}_thetaLo{tl}"
            print(key, "success", r.success, "fQ", None if r.fun is None else math.exp(r.fun), flush=True)
            out[key] = {"success": bool(r.success), "f_Q": None if r.fun is None else float(math.exp(r.fun)),
                        "log_f_Q": None if r.fun is None else float(r.fun),
                        "e": None if r.x is None else r.x.tolist(),
                        "status": str(r.message)}
    (OUT / "02_qh_monomial_lp.json").write_text(json.dumps(out, indent=2))
    print("wrote outputs/02_qh_monomial_lp.json")


if __name__ == "__main__":
    main()
