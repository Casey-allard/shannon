#!/usr/bin/env python3
"""Materialize all outside cells with exactly 3 blockers (c=3 cavity cells) as
compact numpy arrays:
  cells[i]    : int32 encoding (enc(u)*16807 + enc(v))
  blockers[i] : 3 int32 seed-point indices (sorted), indexing into seed list.
Also writes seed index -> coords is the seed itself.
"""
import itertools
import json
import time
from collections import defaultdict
from pathlib import Path
import numpy as np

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


def nbidx(p):
    return [enc(tuple((p[k] + dl[k]) % 7 for k in range(5))) for dl in D5]


def main():
    t0 = time.time()
    g = json.loads(GADGET.read_text())
    I = [tuple(x) for x in g["I"]]
    R = [tuple(x) for x in g["R"]]
    PH = [tuple(x) for x in g["P_H"]]
    PV = [tuple(x) for x in g["P_V"]]
    X0 = [tuple(x) for x in g["X0"]]
    XH = [tuple(x) for x in g["XH"]]
    XV = [tuple(x) for x in g["XV"]]
    B = [x for x in I if x not in set(R)]
    sets = {"B": B, "R": R, "PH": PH, "PV": PV, "X0": X0, "XH": XH, "XV": XV}
    names = ["B", "R", "PH", "PV", "X0", "XH", "XV"]
    blk = [("B", "B"), ("R", "X0"), ("PH", "XH"), ("PV", "XV"),
           ("X0", "R"), ("XH", "PV"), ("XV", "PH")]
    nb = {name: i for i, name in enumerate(names)}
    w = json.loads(SEED.read_text())
    seedpts = [tuple(p) for p in w["points"]]
    seed_index = {p: i for i, p in enumerate(seedpts)}
    assert len(seed_index) == 134705
    D = {name: [[] for _ in range(16807)] for name in names}
    for name in names:
        for p in sets[name]:
            for j in nbidx(p):
                D[name][j].append(p)
    m = {name: [len(D[name][i]) for i in range(16807)] for name in names}
    sig = [tuple(m[name][i] for name in names) for i in range(16807)]
    sig_groups = defaultdict(list)
    for i, s in enumerate(sig):
        sig_groups[s].append(i)
    print("sig groups ready", round(time.time() - t0, 2))

    cells = []
    blockers = []
    for s, gs in sig_groups.items():
        for t, gt in sig_groups.items():
            terms = [(i, s[nb[a]] * t[nb[cc]]) for i, (a, cc) in enumerate(blk)
                     if s[nb[a]] * t[nb[cc]] > 0]
            c = sum(v for _, v in terms)
            if c != 3:
                continue
            for ui in gs:
                u = dec(ui)
                for vi in gt:
                    v = dec(vi)
                    bl = []
                    for i, (a, cc) in enumerate(blk):
                        if s[nb[a]] * t[nb[cc]] > 0:
                            for x in D[a][ui]:
                                for y in D[cc][vi]:
                                    bl.append(seed_index[x + y])
                    assert len(bl) == 3
                    bl.sort()
                    cells.append(ui * 16807 + vi)
                    blockers.append(bl)
        # progress
    print("generated c3 cells:", len(cells), "seconds", round(time.time() - t0, 2))
    assert len(cells) == 1069234
    cells = np.array(cells, dtype=np.int32)
    blockers = np.array(blockers, dtype=np.int32)
    # sort by blocker triple for grouping
    order = np.lexsort((blockers[:, 2], blockers[:, 1], blockers[:, 0]))
    cells = cells[order]
    blockers = blockers[order]
    np.savez(AGENT_DIR / "c3_cells.npz", cells=cells, blockers=blockers)
    # distinct triples
    b = blockers
    diff = np.any(b[1:] != b[:-1], axis=1)
    ntriples = int(diff.sum()) + 1
    print("distinct blocker triples:", ntriples, "max cells/triple:",
          int(np.diff(np.r_[np.flatnonzero(diff), len(b)]).max()), "seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
