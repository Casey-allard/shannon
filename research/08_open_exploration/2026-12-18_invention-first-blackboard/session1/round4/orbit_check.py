#!/usr/bin/env python3
"""Descendant check (Round 4): proximity polynomial and critical-edge census over all
1,016 Aut(C7^3)-orbit representatives of maximum 33-codes.

Data source (prior archive): search/upper/c7_cube_33_orbits.txt
Format: orbit_id stab_size orbit_size, then seven 49-bit hex masks for slices s=0..6.

Each 49-bit mask is a subset of (x,y) via bit = 7*x+y.  For a 33-code C we compute:
  * P count vector (ordered pairs by number r of close coordinates), r=0..3;
  * q=(q_0,q_1,q_2), each an unordered-pair count with escape set exactly {i}.
Output: orbit_check.json
"""
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
SRC = ROOT / "search/upper/c7_cube_33_orbits.txt"
OUT = Path(__file__).with_name("orbit_check.json")


def bits(mask):
    i = 0
    while mask:
        if mask & 1:
            yield i
        mask >>= 1
        i += 1


def cd(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


def main():
    lines = [l for l in SRC.read_text().splitlines() if l.strip() and not l.startswith("#")]
    Pdist = Counter()
    qdist = Counter()
    qmin = 10**9
    qmax = 0
    mism = 0
    special = 0
    for line in lines:
        p = line.split()
        masks = [int(x, 16) for x in p[3:10]]
        verts = []
        for s, m in enumerate(masks):
            for bit in bits(m):
                x, y = divmod(bit, 7)
                verts.append((x, y, s))
        if len(verts) != 33:
            raise SystemExit("orbit with !=33 points: " + line)
        q = [0, 0, 0]
        pc = Counter()
        for i in range(33):
            for j in range(i + 1, 33):
                r = sum(1 for t in range(3) if cd(verts[i][t], verts[j][t]) <= 1)
                pc[r] += 1
                if r == 2:
                    esc = [t for t in range(3) if cd(verts[i][t], verts[j][t]) > 1][0]
                    q[esc] += 1
        Pdist[tuple(2 * pc[r] for r in range(3)) + (33,)] += 1
        qdist[tuple(q)] += 1
        qmin = min(qmin, min(q))
        qmax = max(qmax, max(q))
        mism += (min(q) < 33)
        special += (tuple(q) == (73, 70, 81))
    out = {
        "source": "search/upper/c7_cube_33_orbits.txt",
        "orbits": len(lines),
        "distinct_P_vectors": len(Pdist),
        "P_vector_top10": [{"count": v, "P_counts_r0_r1_r2_r3": list(k)}
                            for k, v in Pdist.most_common(10)],
        "min_q_i": qmin,
        "max_q_i": qmax,
        "orbits_with_some_q_i_lt_33": mism,
        "orbits_with_q_eq_73_70_81": special,
        "distinct_q_vectors": len(qdist),
        "q_vector_top10": [{"count": v, "q": list(k)} for k, v in qdist.most_common(10)],
        "P_coefficient_ranges": {
            "r0": [min(k[0] for k in Pdist), max(k[0] for k in Pdist)],
            "r1": [min(k[1] for k in Pdist), max(k[1] for k in Pdist)],
            "r2": [min(k[2] for k in Pdist), max(k[2] for k in Pdist)],
            "r3": [33, 33],
        },
    }
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
