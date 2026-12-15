"""r3 independent verifier for weighted 5-cycle codes (letters B,A,V,H,D in cyclic order B-A-V-H-D-B).
Shares no code with any builder.  Conflict = every coordinate equal or cyclically adjacent.
Weights given as 5 comma-separated integers (default P* = 359,19,8,8,348; D stands for D').
usage: v_c5.py file [weights]"""
import sys
from itertools import combinations


def run(path, wts):
    order = "BAVHD"
    W = dict(zip(order, wts))
    words, claimed = [], 0
    with open(path) as fh:
        for line in fh:
            t = line.split()
            if t:
                words.append(t[0]); claimed += int(t[1])
    m = len(words[0])
    assert all(len(x) == m for x in words) and len(set(words)) == len(words)
    pos = {c: k for k, c in enumerate(order)}
    near = lambda a, b: (pos[a] - pos[b]) % 5 in (0, 1, 4)
    bad = sum(1 for x, y in combinations(words, 2) if all(near(a, b) for a, b in zip(x, y)))
    tot = 0
    for x in words:
        p = 1
        for c in x: p *= W[c]
        tot += p
    print("file", path, "m", m, "words", len(words), "conflicting_pairs", bad, "W", tot,
          "claimed", claimed, "match", tot == claimed, "rate", tot ** (1.0 / m))


if __name__ == "__main__":
    wts = [int(t) for t in sys.argv[2].split(",")] if len(sys.argv) > 2 else [359, 19, 8, 8, 348]
    run(sys.argv[1], wts)
