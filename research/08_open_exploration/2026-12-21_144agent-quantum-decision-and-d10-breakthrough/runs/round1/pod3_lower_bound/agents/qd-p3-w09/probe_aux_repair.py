#!/usr/bin/env python3
"""Probe greedy repair of a forbidden-set-avoiding independent set for a t=10
orientation of the d=5 X5 code (hash 09358577e9e3).  Removes the overlap
points of canonical PS (overlap 6) and greedily fills allowed addable vertices.
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
D = 5
N = 7 ** D
SHAPE = (7,) * D
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
WEIGHTS = np.array([7 ** (D - 1 - k) for k in range(D)], dtype=np.int64)
COORDS = np.array([[(i // 7 ** (D - 1 - k)) % 7 for k in range(D)] for i in range(N)], dtype=np.int64)


def build_NIDX():
    nb = (COORDS[:, None, :] + OFFS5[None, :, :]) % 7
    return (nb @ WEIGHTS).astype(np.int32)


NIDX = build_NIDX()


def Nset(ps):
    out = set()
    for p in ps:
        for e in OFFS5:
            out.add(tuple((int(p[k]) + int(e[k])) % 7 for k in range(D)))
    return out


def enc(p):
    i = 0
    for x in p:
        i = i * 7 + int(x)
    return i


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


def main():
    census = json.loads((AGENT_DIR / "prior_codes_census.json").read_text())
    code_by_hash = {c["hash"]: c for c in census["codes"]}
    cross = json.loads((AGENT_DIR / "cross_code_aux_t9plus.json").read_text())
    targets = [r for r in cross["results"] if r["t"] == 10 and r["best_overlap"] == 6]
    print("t10 overlap6 orientations:", len(targets))
    out = []
    for ti, target in enumerate(targets):
        gcode = code_by_hash[target["gadget_code"]]
        pairs = [(tuple(r), tuple(q)) for r, q in gcode["private_pairs"]]
        state = target["state"]
        PH, PV = ph_pv(state, pairs)
        Z = Nset(PH) & Nset(PV)
        Z_bool = np.zeros(N, dtype=bool)
        for p in Z:
            Z_bool[enc(p)] = True
        allowed = ~Z_bool
        # initial = canonical PS points (overlap 6)
        canon = code_by_hash["efdb0aa9613f" if False else next(c["hash"] for c in census["codes"] if "canonical_PS_I5" in c["sources"][0])]
        Sc0 = [enc(p) for p in canon["points"]]
        # verify overlap
        ov = sum(1 for x in Sc0 if Z_bool[x])
        S = [x for x in Sc0 if not Z_bool[x]]
        S_bool = np.zeros(N, dtype=bool)
        S_bool[S] = True
        f = np.zeros(N, dtype=np.int16)
        for p in S:
            f[NIDX[p]] += 1
        # greedy fill (several random orders)
        rng = np.random.default_rng(12345 + ti)
        best = len(S)
        for trial in range(10):
            St = list(S)
            Sb = S_bool.copy()
            ft = f.copy()
            while True:
                addable = np.flatnonzero(allowed & (~Sb) & (ft == 0))
                if len(addable) == 0:
                    break
                if trial == 0:
                    y = int(addable[0])
                else:
                    y = int(rng.choice(addable))
                St.append(y)
                Sb[y] = True
                ft[NIDX[y]] += 1
            if len(St) > best:
                best = len(St)
            if trial == 0:
                first_size = len(St)
                first_addable = len(addable)
        rec = {
            "orientation_index": ti, "state": state, "Z_size": len(Z),
            "initial_overlap": ov, "initial_size": len(S),
            "greedy_first_size": first_size,
            "greedy_best_of_10": best,
        }
        out.append(rec)
        print(rec, flush=True)
    (AGENT_DIR / "probe_aux_repair_output.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
