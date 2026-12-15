"""d2: exact weighted alpha of Q^m (Q = pentagon B-A-V-H-D, weights 37,19,8,8,26) by CP-SAT.
Model: x_v in {0,1} for v in Q^m; one clique constraint per maximal clique (product of pentagon edges);
optional fiber cuts sum_{y in Q^j-fiber} q(y) x <= alpha_w(Q^j) for known j<m.
Hint: product of Lovasz (i,2i) codes.  Usage: d2_q4_cpsat.py m time_limit workers [fibercuts 0/1]
"""
import itertools, sys, time
from ortools.sat.python import cp_model

Q = [37, 19, 8, 8, 26]
KNOWN = {1: 45, 2: 2089, 3: 94453}


def close(a, b):
    return (a - b) % 5 in (0, 1, 4)


def main():
    m = int(sys.argv[1]); T = float(sys.argv[2]); W = int(sys.argv[3])
    fiber = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    words = list(itertools.product(range(5), repeat=m))
    idx = {w: i for i, w in enumerate(words)}
    wt = [1] * len(words)
    for i, w in enumerate(words):
        for c in w:
            wt[i] *= Q[c]
    md = cp_model.CpModel()
    x = [md.NewBoolVar(f"x{i}") for i in range(len(words))]
    for base in itertools.product(range(5), repeat=m):
        cl = [idx[tuple((b + e) % 5 for b, e in zip(base, eps))] for eps in itertools.product((0, 1), repeat=m)]
        md.Add(sum(x[i] for i in cl) <= 1)
    ncuts = 0
    if fiber:
        for j in range(2, m):
            for coords in itertools.combinations(range(m), j):
                rest = [c for c in range(m) if c not in coords]
                for fix in itertools.product(range(5), repeat=m - j):
                    terms = []
                    for y in itertools.product(range(5), repeat=j):
                        w = [0] * m
                        for c, a in zip(coords, y):
                            w[c] = a
                        for c, a in zip(rest, fix):
                            w[c] = a
                        wy = 1
                        for a in y:
                            wy *= Q[a]
                        terms.append((wy, idx[tuple(w)]))
                    md.Add(sum(c * x[i] for c, i in terms) <= KNOWN[j]); ncuts += 1
    # hint: products of (i,2i) pair codes, plus single letter code {B,V} for odd leftover
    lov = [(i, (2 * i) % 5) for i in range(5)]
    blocks = [lov] * (m // 2) + ([[(0,), (2,)]] if m % 2 else [])
    hint = set()
    for combo in itertools.product(*blocks):
        hint.add(idx[tuple(itertools.chain(*combo))])
    for i in range(len(words)):
        md.AddHint(x[i], 1 if i in hint else 0)
    hv = sum(wt[i] for i in hint)
    md.Maximize(sum(wt[i] * x[i] for i in range(len(words))))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = T
    s.parameters.num_workers = W
    s.parameters.log_search_progress = True
    s.parameters.log_to_stdout = True
    print(f"m={m} |V|={len(words)} fiber_cuts={ncuts} hint={hv}", flush=True)
    t0 = time.time()
    st = s.Solve(md)
    S = [i for i in range(len(words)) if s.Value(x[i])]
    for a, b in itertools.combinations(S, 2):  # re-check independence
        assert not all(close(p, r) for p, r in zip(words[a], words[b])), "not independent"
    val = sum(wt[i] for i in S)
    print(f"RESULT m={m} status={s.StatusName(st)} value={val} bound={s.BestObjectiveBound():.0f} time={time.time()-t0:.1f}")
    with open(f"d2_q{m}_best.txt", "w") as f:
        f.write(f"# alpha_w(Q^{m}) status={s.StatusName(st)} value={val} bound={s.BestObjectiveBound():.0f}\n")
        for i in S:
            f.write("".join("BAVHD"[c] for c in words[i]) + "\n")


if __name__ == "__main__":
    main()
