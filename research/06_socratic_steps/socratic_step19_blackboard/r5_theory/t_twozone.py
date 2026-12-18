"""Seat T: 2-zone codes = weighted independent sets of G1 (x) G2 (strong product), with each zone graph given
as (patterns, weights, adjacency).  Plain zones (t_patgraph.build) or blocked zones (t_blocked.build_blocked).
Restrict each zone graph to its top-N vertices by weight (after domination); warm start = product of 1-zone optima.
usage: t_twozone.py BASE kind s M L N secs out   (kind = plain|blocked ; plain uses m = s*M with s=1)
"""
import sys, time, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_patgraph import build, dominate, alpha
from t_blocked import build_blocked
from ortools.sat.python import cp_model


def zone(base, kind, s, M, L):
    if kind == "plain":
        keep, wts, A = build(base, s * M, L)
        from t_patgraph import setup
        let = setup(base)[0]
        # explicit word lists
        allw = None
        sets = []
        import itertools as it
        k = len(let)
        allwords = list(it.product(range(k), repeat=s * M))
        for nm, l, ids in keep:
            sets.append(["".join(let[c] for c in allwords[j]) for j in ids])
        return [k_[0] for k_ in keep], wts, A, sets
    keep, wts, A, words, let = build_blocked(base, s, M, L)
    sets = [["".join(let[c] for c in words[j]) for j in ids] for _, _, ids in keep]
    return [k_[0] for k_ in keep], wts, A, sets


def main():
    base, kind, s, M, L, N, secs, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), \
        int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7]), sys.argv[8]
    names, wts, A, sets = zone(base, kind, s, M, L)
    surv = dominate(wts, A)
    order = sorted(surv, key=lambda i: -wts[i])
    a1, st1, sol1 = alpha([wts[i] for i in surv], A[np.ix_(surv, surv)], 60)
    sol1 = [surv[i] for i in sol1]
    top = list(dict.fromkeys(order[:N] + sol1))
    n = len(top)
    Az = A[np.ix_(top, top)] | np.eye(n, dtype=bool)
    W = [wts[i] for i in top]
    m = s * M
    print(f"{kind} s={s} M={M} m_zone={m}: {len(wts)} patterns, {len(surv)} after dom, 1-zone alpha {a1} ({st1}) "
          f"rate {a1 ** (1/m):.6f}; using top {n}", flush=True)
    md = cp_model.CpModel()
    x = {}
    for i in range(n):
        for j in range(n):
            x[i, j] = md.NewBoolVar("")
    # edges: (i,j)~(i',j') iff Az[i,i'] and Az[j,j'], (i,j) != (i',j').  Clique cover: for each pair of
    # maximal-ish cliques would be better; we add pairwise constraints for i<=i'.
    nb = [np.nonzero(Az[i])[0] for i in range(n)]
    cnt = 0
    for i in range(n):
        for i2 in nb[i]:
            if i2 < i:
                continue
            for j in range(n):
                for j2 in nb[j]:
                    if (i2, j2) <= (i, j) and i2 == i:
                        continue
                    if i2 == i and j2 <= j:
                        continue
                    md.AddBoolOr([x[i, j].Not(), x[i2, j2].Not()]); cnt += 1
    scale = max(W) ** 2 / 10 ** 15
    md.Maximize(sum(int(round(W[i] * W[j] / scale)) * x[i, j] for i in range(n) for j in range(n)))
    pos = {t: k for k, t in enumerate(top)}
    for i in range(n):
        for j in range(n):
            md.AddHint(x[i, j], int(top[i] in sol1 and top[j] in sol1))
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = secs; sv.parameters.num_workers = 2
    t0 = time.time(); stt = sv.Solve(md)
    chosen0 = [(i, j) for i in range(n) for j in range(n) if sv.Value(x[i, j])]
    val = sum(W[i] * W[j] for i, j in chosen0)
    print(f"  {cnt} pair constraints; 2-zone weight {val} ({sv.StatusName(stt)}, bound {sv.BestObjectiveBound():.6g}) "
          f"rate {val ** (1/(2*m)):.6f}  product-of-1-zone rate {a1 ** (1/m):.6f}  {time.time()-t0:.0f}s", flush=True)
    chosen = [(i, j) for i in range(n) for j in range(n) if sv.Value(x[i, j])]
    with open(out, "w") as fh:
        fh.write(f"# 2-zone {kind} {base} s={s} M={M} L={L} weight={val}\n")
        for i, j in chosen:
            for u in sets[top[i]]:
                for v in sets[top[j]]:
                    fh.write(u + v + "\n")
    print("  exported", out, flush=True)


if __name__ == "__main__":
    main()
