#!/usr/bin/env python3
"""Analyze the d5 gadget block structure of the d10 Gao seed and the exact
coverage of Z7^10 by its closed neighborhoods.

Independent of explore.py: loads prior gadget.json (read-only) and the seed,
rebuilds the 7 Gao blocks from the seed, verifies set equality, and computes
N[A] bitsets for each d5 factor set.  Also verifies maximality a second way by
covering via the 7 block rectangles.
"""
import itertools
import json
import sys
import time
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"
GADGET = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" / "round1" / "pod3_blowup" / "agents" / "lq-p3-w07" / "gadget.json"

D5 = list(itertools.product((-1, 0, 1), repeat=5))


def enc(p):
    return ((((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]) * 7 + p[4])


def dec(i):
    p = [0] * 5
    for k in range(4, -1, -1):
        p[k] = i % 7
        i //= 7
    return tuple(p)


def nbmask_set(pts):
    """bitset of union of closed cyclic L_inf balls around pts in Z7^5."""
    b = 0
    for p in pts:
        p = tuple(p)
        for dl in D5:
            b |= 1 << enc(tuple((p[k] + dl[k]) % 7 for k in range(5)))
    return b


def main():
    t0 = time.time()
    g = json.loads(GADGET.read_text())
    I = [tuple(x) for x in g["I"]]
    R = [tuple(x) for x in g["R"]]
    Q = [tuple(x) for x in g["Q"]]
    PH = [tuple(x) for x in g["P_H"]]
    PV = [tuple(x) for x in g["P_V"]]
    X = [tuple(x) for x in g["X"]]
    X0 = [tuple(x) for x in g["X0"]]
    XH = [tuple(x) for x in g["XH"]]
    XV = [tuple(x) for x in g["X_V"]] if "X_V" in g else [tuple(x) for x in g["XV"]]
    B = [x for x in I if x not in set(R)]
    print("gadget sets:", {k: len(v) for k, v in
                           [("I", I), ("R", R), ("Q", Q), ("PH", PH), ("PV", PV),
                            ("X", X), ("X0", X0), ("XH", XH), ("XV", XV), ("B", B)]})

    w = json.loads(SEED.read_text())
    pts = [tuple(p) for p in w["points"]]
    blocks = [("B1xB2", B, B), ("R1xX02", R, X0), ("PH1xXH2", PH, XH),
              ("PV1xXV2", PV, XV), ("X01xR2", X0, R), ("XH1xPV2", XH, PV),
              ("XV1xPH2", XV, PH)]
    rebuilt = set()
    for name, A, C in blocks:
        for a in A:
            for c in C:
                rebuilt.add(a + c)
    print("rebuilt blocks == seed:", rebuilt == set(pts), len(rebuilt), len(pts))

    # bitsets of N[set] for the distinct factor sets
    sets = {"B": B, "R": R, "PH": PH, "PV": PV, "X0": X0, "XH": XH, "XV": XV}
    ALL = (1 << 16807) - 1
    N = {}
    for name, S in sets.items():
        ts = time.time()
        N[name] = nbmask_set(S)
        print(f"|N[{name}]| = {N[name].bit_count()}  (missing {16807 - N[name].bit_count()})  [{time.time()-ts:.2f}s]")
    P = ALL ^ N["B"]
    print("P = complement N[B], |P| =", P.bit_count())
    # which private neighbors Q are in P?
    print("Q in P:", sum(1 for q in Q if (P >> enc(q)) & 1), "/", len(Q))
    # membership of P in other N sets
    for name in ["R", "PH", "PV", "X0", "XH", "XV"]:
        print(f"|P cap N[{name}]| =", (P & N[name]).bit_count(), " of", P.bit_count())

    # Atom decomposition of Z7^5 by membership in the 7 N-sets
    names = ["B", "R", "PH", "PV", "X0", "XH", "XV"]
    # group indices by mask
    atoms = {}
    P_list = []
    for i in range(16807):
        m = 0
        for k, name in enumerate(names):
            if (N[name] >> i) & 1:
                m |= 1 << k
        atoms.setdefault(m, []).append(i)
    print("number of atoms:", len(atoms))
    for m in sorted(atoms):
        lbl = "+".join(names[k] for k in range(7) if (m >> k) & 1) or "NONE"
        print(f"  atom {lbl}: {len(atoms[m])}")

    # block coverage (A-index, C-index) on atom pairs
    # block i has A set name ai, C set name ci; covered iff u in N[ai], v in N[ci]
    blk_names = [("B", "B"), ("R", "X0"), ("PH", "XH"), ("PV", "XV"),
                 ("X0", "R"), ("XH", "PV"), ("XV", "PH")]
    # verify block coverage union = all atom pairs
    uncov = 0
    pair_count = 0
    cover_by = {}
    for ma, la in atoms.items():
        for mb, lb in atoms.items():
            pair_count += 1
            cov = [i for i, (a, c) in enumerate(blk_names)
                   if ((ma >> names.index(a)) & 1) and ((mb >> names.index(c)) & 1)]
            if not cov:
                uncov += len(la) * len(lb)
            cover_by[(ma, mb)] = cov
    print("atom pairs:", pair_count, "uncovered cells:", uncov)
    out = {
        "N_sizes": {k: N[k].bit_count() for k in names},
        "P_size": P.bit_count(),
        "P_cap_N": {name: (P & N[name]).bit_count() for name in names},
        "atoms": {"+".join(names[k] for k in range(7) if (m >> k) & 1) or "NONE": len(v)
                  for m, v in sorted(atoms.items())},
        "uncovered_cells": uncov,
    }
    (AGENT_DIR / "structure_out.json").write_text(json.dumps(out, indent=1))
    print("wrote structure_out.json; seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
