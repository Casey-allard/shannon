#!/usr/bin/env python3
"""Where do the low-blocker cavity cells live?  Exact block-pattern census of
outside cells with blocker count <= 3, and attribution of blockers to the 7
Gao blocks."""
import itertools
import json
import time
from collections import Counter, defaultdict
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
    # blocks: (A,C, seed point block label)
    blk = [("B", "B"), ("R", "X0"), ("PH", "XH"), ("PV", "XV"),
           ("X0", "R"), ("XH", "PV"), ("XV", "PH")]
    blk_label = ["B1xB2", "R1xX02", "PH1xXH2", "PV1xXV2", "X01xR2", "XH1xPV2", "XV1xPH2"]
    nb = {name: i for i, name in enumerate(names)}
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

    # cell-pattern census for c<=3
    pattern_counts = Counter()      # (c, tuple of (blkidx, prod) for active blocks) -> count
    c_by_block_terms = Counter()
    for s, gs in sig_groups.items():
        for t, gt in sig_groups.items():
            terms = tuple((i, s[nb[a]] * t[nb[cc]]) for i, (a, cc) in enumerate(blk)
                          if s[nb[a]] * t[nb[cc]] > 0)
            c = sum(v for _, v in terms)
            if c <= 3:
                w = len(gs) * len(gt)
                pattern_counts[(c, terms)] += w
                sig_groups  # noqa
    print("=== c<=3 pattern census (blocks: 0=B1xB2 1=R1xX02 2=PH1xXH2 3=PV1xXV2 4=X01xR2 5=XH1xPV2 6=XV1xPH2) ===")
    for c in (1, 2, 3):
        pats = [(p, w) for (cc, p), w in pattern_counts.items() if cc == c]
        pats.sort(key=lambda x: -x[1])
        print(f"--- c={c}: total {sum(w for _, w in pats)} cells, {len(pats)} patterns ---")
        for p, w in pats[:30]:
            print("   ", w, [(blk_label[i], v) for i, v in p])
        if len(pats) > 30:
            print("    ... remaining patterns cells:", sum(w for _, w in pats[30:]))

    # ---- enumerate c=1 and c=2 cells explicitly (outside seed only) ----
    seedset = {tuple(p) for p in json.loads(SEED.read_text())["points"]}
    c1 = []
    c2 = []
    for (c, terms), w in pattern_counts.items():
        assert w > 0
        for i, v in terms:
            a, cc = blk[i]
            # loop over signature pairs of this pattern: need recover s,t
        # expensive to lookup; instead do a second pass below

    # second pass: per signature pair with c<=2, materialize cells
    def cells_for(s, t, c):
        out = []
        # determine contributing blocks
        for ui in sig_groups[s]:
            u = dec(ui)
            for vi in sig_groups[t]:
                v = dec(vi)
                # build exact blocker list
                blockers = []
                for i, (a, cc) in enumerate(blk):
                    if s[nb[a]] * t[nb[cc]] > 0:
                        for x in D[a][ui]:
                            for y in D[cc][vi]:
                                blockers.append(x + y)
                assert len(blockers) == c, (len(blockers), c)
                z = u + v
                out.append((z, blockers))
        return out

    cnt1 = cnt2 = 0
    for s, gs in sig_groups.items():
        for t, gt in sig_groups.items():
            terms = [(i, s[nb[a]] * t[nb[cc]]) for i, (a, cc) in enumerate(blk)
                     if s[nb[a]] * t[nb[cc]] > 0]
            c = sum(v for _, v in terms)
            if c == 1:
                for z, bl in cells_for(s, t, 1):
                    if z in seedset:
                        continue
                    cnt1 += 1
                    c1.append((z, tuple(bl)))
            elif c == 2:
                for z, bl in cells_for(s, t, 2):
                    cnt2 += 1
                    c2.append((z, tuple(bl)))
    print("materialized outside c1:", cnt1, "c2:", cnt2, "seconds", round(time.time() - t0, 2))
    assert cnt1 == 4893 and cnt2 == 157048

    # blocker block attribution
    pt_block = {}
    for i, (a, cc) in enumerate(blk):
        for x in sets[a]:
            for y in sets[cc]:
                pt_block[x + y] = i
    b1_hist = Counter(pt_block[b[0]] for _, b in c1)
    print("c=1 outside: unique blocker block histogram:", {blk_label[k]: v for k, v in sorted(b1_hist.items())})
    pair_hist = Counter(tuple(sorted(pt_block[x] for x in b)) for _, b in c2)
    print("c=2 outside: blocker block pair histogram:")
    for k, v in sorted(pair_hist.items(), key=lambda kv: -kv[1]):
        print("   ", [blk_label[i] for i in k], v)

    # for each seed point: how many outside c1/c2 cells does it block?
    deg1 = Counter(b[0] for _, b in c1)
    deg2 = Counter()
    for _, b in c2:
        for x in b:
            deg2[x] += 1
    print("seed points blocking >=1 private neighbour:", len(deg1))
    print("  their block histogram:", {blk_label[k]: v for k, v in sorted(Counter(pt_block[x] for x in deg1).items())})
    print("  deg1 histogram:", sorted(Counter(deg1.values()).items()))
    print("seed points blocking >=1 c2 cell:", len(deg2))
    print("  their block histogram:", {blk_label[k]: v for k, v in sorted(Counter(pt_block[x] for x in deg2).items())})
    print("  deg2 max:", max(deg2.values()))

    # overlap structure of c=2 cells: how many distinct blocker pairs
    pairs = Counter(b for _, b in c2)
    print("distinct blocker pairs among c2 cells:", len(pairs), "max cells per pair:", max(pairs.values()))

    out = {
        "c_le3_patterns": [{"c": c, "pattern": [[blk_label[i], v] for i, v in p], "cells": w}
                           for (c, p), w in sorted(pattern_counts.items(), key=lambda kv: (-kv[0][0], -kv[1]))],
        "c1_block_hist": {blk_label[k]: v for k, v in sorted(b1_hist.items())},
        "c2_pair_hist": {"+".join(blk_label[i] for i in k): v for k, v in sorted(pair_hist.items())},
        "deg1_centres": len(deg1), "deg2_centres": len(deg2),
        "c1_list": [[list(z), [list(x) for x in b]] for z, b in c1],
        "c2_list": [[list(z), [list(x) for x in b]] for z, b in c2],
    }
    (AGENT_DIR / "analyze3_out.json").write_text(json.dumps(out, separators=(",", ":")))
    print("wrote analyze3_out.json; seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
