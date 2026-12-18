"""B-forest analysis of an H_6^m code: expand each word into its B-cube and report, for every core
pattern S, the induced Q^S code C_S and its weight (Q-weights, B=37) versus a_|S| (best known alpha_w(Q^j))."""
import sys, itertools, math
from collections import defaultdict
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *

A_Q = {0: 1, 1: 45, 2: 2089, 3: 94453, 4: 4363921}


def cube_family(code):
    fam = defaultdict(list)
    for x in code:
        m = len(x)
        Bpos = [k for k in range(m) if x[k] == 0]
        L = [k for k in range(m) if 1 <= x[k] <= 4]
        for r in range(len(Bpos) + 1):
            for U in itertools.combinations(Bpos, r):
                S = tuple(sorted(L + list(U)))
                fam[S].append(tuple(x[k] for k in S))
    return fam


def report(code, n=322):
    m = len(code[0])
    fam = cube_family(code)
    tot = 0
    rows = []
    for r in range(m + 1):
        for S in itertools.combinations(range(m), r):
            c = fam.get(S, [])
            w = sum(math.prod(WQ[a] for a in v) for v in c)
            tot += w * n ** (m - r)
            rows.append((S, w, A_Q.get(r)))
    return tot, rows


if __name__ == "__main__":
    code = [from_str(l.split()[0]) for l in open(sys.argv[1]) if l.strip()]
    tot, rows = report(code)
    print("total via cubes", tot, "direct", sum(word_w(x) for x in code))
    for S, w, a in rows:
        flag = "" if a is None or w == a else f"  deficit {a - w}"
        print(S, w, flag)
