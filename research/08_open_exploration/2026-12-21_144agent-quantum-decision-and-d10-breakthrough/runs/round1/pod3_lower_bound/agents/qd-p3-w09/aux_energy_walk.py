#!/usr/bin/env python3
"""Part (d) step 3: simulated-annealing / tabu walk over the 1-swap graph of
exact d=5 M=367 independent sets, minimizing E(S) = |S cap Z| for the best
t=10 orientation (Z = N(P_H) cap N(P_V), |Z|=1240).  A state with E=0 is an
independent X of size 367 valid as the Gao auxiliary for t=10, giving
M = 367^2 + 100 = 134789 (> 134753) at d=10.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error aux_energy_walk.py [seconds] [seed]
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
D = 5
N = 7 ** D
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
WEIGHTS = np.array([7 ** (D - 1 - k) for k in range(D)], dtype=np.int64)
COORDS = np.array([[(i // 7 ** (D - 1 - k)) % 7 for k in range(D)] for i in range(N)], dtype=np.int64)
NIDX = (((COORDS[:, None, :] + OFFS5[None, :, :]) % 7) @ WEIGHTS).astype(np.int32)


def enc(p):
    i = 0
    for x in p:
        i = i * 7 + int(x)
    return i


def Nset(ps):
    out = set()
    for p in ps:
        for e in OFFS5:
            out.add(tuple((int(p[k]) + int(e[k])) % 7 for k in range(D)))
    return out


def ph_pv(state, pairs):
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    PH = []
    PV = []
    for i, a in enumerate(state):
        if a == 0:
            continue
        if a == 1:
            PH.append(R[i]); PV.append(Q[i])
        else:
            PH.append(Q[i]); PV.append(R[i])
    return PH, PV


class WalkState:
    def __init__(self, points, Z_bool):
        self.Sb = np.zeros(N, dtype=bool)
        self.f = np.zeros(N, dtype=np.int16)
        for p in points:
            self.Sb[p] = True
            self.f[NIDX[p]] += 1
        self.Z_bool = Z_bool
        self.energy = int(np.sum(self.Sb & Z_bool))
        self.size = int(len(points))

    def swap(self, s, y):
        self.Sb[s] = False
        self.f[NIDX[s]] -= 1
        self.Sb[y] = True
        self.f[NIDX[y]] += 1
        self.energy += int(self.Z_bool[y]) - int(self.Z_bool[s])

    def c1_moves(self):
        # outside vertices with f==1: unique conflicting codeword s
        cand = np.flatnonzero(self.f == 1)
        cand = cand[~self.Sb[cand]]
        moves = []
        for y in cand.tolist():
            nbr = NIDX[y]
            conf = nbr[self.Sb[nbr]]
            if len(conf) == 1:
                moves.append((int(conf[0]), y))
        return moves


def main():
    seconds = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 12345
    rng = np.random.default_rng(seed)
    census = json.loads((AGENT_DIR / "prior_codes_census.json").read_text())
    code_by_hash = {c["hash"]: c for c in census["codes"]}
    cross = json.loads((AGENT_DIR / "cross_code_aux_t9plus.json").read_text())
    target = next(r for r in cross["results"] if r["t"] == 10 and r["best_overlap"] == 6)
    gcode = code_by_hash[target["gadget_code"]]
    pairs = [(tuple(r), tuple(q)) for r, q in gcode["private_pairs"]]
    state = target["state"]
    PH, PV = ph_pv(state, pairs)
    Z = Nset(PH) & Nset(PV)
    Z_bool = np.zeros(N, dtype=bool)
    for p in Z:
        Z_bool[enc(p)] = True
    canon = next(c for c in census["codes"] if "canonical_PS_I5" in c["sources"][0])
    start = [enc(tuple(p)) for p in canon["points"]]
    st = WalkState(start, Z_bool)
    print("start energy", st.energy, "size", st.size, "Z", len(Z), flush=True)
    best_energy = st.energy
    best_S = [int(x) for x in np.flatnonzero(st.Sb)]
    t0 = time.time()
    iters = 0
    accepted = 0
    temp = 0.8
    last_improve = 0
    while time.time() - t0 < seconds:
        moves = st.c1_moves()
        if not moves:
            print("no moves?!", flush=True)
            break
        # evaluate deltas
        deltas = np.array([int(Z_bool[y]) - int(Z_bool[s]) for s, y in moves])
        # choose
        if rng.random() < 0.85:
            # choose among min delta moves (or SA weighted)
            order = np.argsort(deltas)
            pick = int(order[0]) if rng.random() < 0.7 else int(rng.choice(order[:min(3, len(order))]))
        else:
            pick = int(rng.integers(len(moves)))
        s, y = moves[pick]
        d = int(deltas[pick])
        if d <= 0 or rng.random() < math.exp(-d / temp):
            st.swap(s, y)
            accepted += 1
        iters += 1
        if st.energy < best_energy:
            best_energy = st.energy
            best_S = [int(x) for x in np.flatnonzero(st.Sb)]
            last_improve = iters
            print("iter", iters, "new best energy", best_energy, "elapsed", round(time.time() - t0, 2), flush=True)
            if best_energy == 0:
                break
        # temperature cycles / reheating
        if iters % 5000 == 0:
            temp = 0.35 + 0.75 * (1 + math.sin(iters / 3000.0)) / 2
        if iters - last_improve > 30000:
            # random restart from current best or canonical
            st = WalkState(best_S if rng.random() < 0.5 else start, Z_bool)
            last_improve = iters
            temp = 1.0
    print("done iters", iters, "accepted", accepted, "best_energy", best_energy,
          "seconds", round(time.time() - t0, 2), flush=True)
    if best_energy == 0:
        pts = sorted(tuple(int(x) for x in COORDS[p]) for p in best_S)
        Sset = set(pts)
        assert len(Sset) == 367
        assert Sset.isdisjoint(Z)
        # exact independence check
        conf = 0
        for p in pts:
            for e in OFFS5:
                q = tuple((p[k] + int(e[k])) % 7 for k in range(D))
                if q != p and q in Sset:
                    conf += 1
        assert conf == 0
        h = len(Sset & Nset(PH))
        v = len(Sset & Nset(PV))
        out = {
            "found": True, "seed": seed, "iters": iters,
            "gadget_code": target["gadget_code"], "state": state, "t": 10,
            "X_size": 367, "points": [list(p) for p in pts],
            "h": h, "v": v, "profile": [367, 10, 367, 367 - h - v, h, v],
            "M_d10": 367 ** 2 + 100,
        }
        (AGENT_DIR / f"aux_energy_found_seed{seed}.json").write_text(json.dumps(out, indent=1) + "\n")
        print("FOUND X size367 t10 M=", out["M_d10"], "h", h, "v", v, flush=True)
    else:
        out = {"found": False, "seed": seed, "iters": iters, "best_energy": best_energy,
               "best_S": [list(int(x) for x in COORDS[p]) for p in best_S[:5]],
               "seconds": round(time.time() - t0, 2)}
        (AGENT_DIR / f"aux_energy_fail_seed{seed}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
