#!/usr/bin/env python3
"""Exact slice-DP computation of alpha(C7 boxtimes H) for H=G27 (and general H
whose independent sets are few enough).  The equivalence used:

For I independent in C7 boxtimes H, let S_i={h : (i,h) in I}.
Then S_i is independent in H and S_i union S_{i+1} is independent in H
(indices mod 7).  Conversely any such sequence gives an independent set.
So alpha = max weight of a closed walk of length 7 in the compatibility graph
on independent sets of H, where A~B iff A union B is independent in H.
"""
from __future__ import annotations
import subprocess, sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gadget_checks as g


def enum_independent_sets(G):
    n = len(G)
    states = []
    def rec(start, cur, forbidden):
        states.append(cur)
        for v in range(start, n):
            if not ((forbidden >> v) & 1):
                rec(v + 1, cur | (1 << v), forbidden | G[v])
    rec(0, 0, 0)
    assert len(states) == len(set(states))
    return states


def compat_graph(G, states):
    n = len(G)
    full = (1 << n) - 1
    allowed = []
    for s in states:
        closed = s
        x = s
        while x:
            lsb = x & -x
            v = lsb.bit_length() - 1
            closed |= G[v]
            x ^= lsb
        allowed.append(full & ~closed)
    edges = []
    for i, al in enumerate(allowed):
        for j in range(i + 1, len(states)):
            if states[j] & ~al == 0:
                edges.append((i, j))
    return edges


def main(graph_name="g27", hgraph="build_g27"):
    G = g.build_g27()[0]
    states = enum_independent_sets(G)
    from collections import Counter
    cnt = Counter(s.bit_count() for s in states)
    edges = compat_graph(G, states)
    compat = HERE / "generated" / "g27_compat.txt"
    with open(compat, "w") as f:
        f.write(f"{len(states)} {len(edges)}\n")
        f.write(" ".join(str(s.bit_count()) for s in states) + "\n")
        for i, j in edges:
            f.write(f"{i} {j}\n")
    exe = HERE / "cycle_dp"
    if not exe.exists() or exe.stat().st_mtime < (HERE / "cycle_dp.cpp").stat().st_mtime:
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-o", str(exe),
                        str(HERE / "cycle_dp.cpp")], check=True)
    out = subprocess.run([str(exe), str(compat)], capture_output=True, text=True, check=True).stdout
    print("states", len(states), "size_distribution", dict(sorted(cnt.items())))
    print("compatibility undirected edges", len(edges))
    print(out)
    lines = out.strip().splitlines()
    best = int(lines[0].split()[0].split("=")[1])
    seq = list(map(int, lines[1].split()[1:]))
    # reconstruct actual independent set and verify
    S = []
    for i, sidx in enumerate(seq):
        for v in range(27):
            if (states[sidx] >> v) & 1:
                S.append((i, v))
    # verify via graph gadget
    A = g.graph("c7xg27")
    idx = [i * 27 + v for i, v in S]
    assert g.verify_independent(A, idx), "slice sequence not independent"
    assert len(idx) == best, (len(idx), best)
    print("verified_slice_independent_size", len(idx))
    print("witness_flat_indices", json.dumps(idx))
    # save
    with open(HERE / "generated" / "g27_cycle_result.json", "w") as f:
        json.dump({"graph": "c7xg27", "states": len(states), "compat_edges": len(edges),
                   "sizes": dict(sorted(cnt.items())), "alpha": best,
                   "sequence_state_ids": seq, "witness_slices": S,
                   "witness_flat_indices": idx, "stdout": out}, f, indent=2)


if __name__ == "__main__":
    main()
