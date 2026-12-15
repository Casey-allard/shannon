"""Seat T: BLOCKED pattern codes PC(s, M) on P* (or P_K): patterns over the super-alphabet P*^s
(super-letters = words of length s; heavy super-letters = all-heavy s-words, a clique), realised on every
support of M super-positions.  Explicit words of length s*M; adjacency from explicit word confusability.

usage: t_blocked.py BASE s M L [--alpha SECS] [--theta] [--onelight] [--export FILE]
  L = max super-level; --onelight keeps only light super-letters with exactly one light letter.
"""
import sys, itertools, time
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_patgraph import setup, dominate, theta, alpha


def build_blocked(name, s, M, L, onelight=False, wover=None):
    let, w, N, heavy, light = setup(name, wover)
    k = len(let)
    sup_all = list(itertools.product(range(k), repeat=s))
    Hs = [x for x in sup_all if all(c in heavy for c in x)]
    Ls = [x for x in sup_all if not all(c in heavy for c in x)]
    if onelight:
        Ls = [x for x in Ls if sum(c not in heavy for c in x) == 1]
    m = s * M
    raw = {}
    for l in range(0, min(L, M) + 1):
        for lam in itertools.product(Ls, repeat=l):
            for g in itertools.product(Hs, repeat=l + 1):
                S = set()
                for sp in itertools.combinations(range(M), l):
                    wd = []; j = 0
                    for t in range(M):
                        if j < l and sp[j] == t:
                            wd.extend(lam[j]); j += 1
                        else:
                            wd.extend(g[j])
                    S.add(tuple(wd))
                S = frozenset(S)
                if S not in raw:
                    nm = "".join(let[c] for c in g[0]) + "".join(
                        "|" + "".join(let[c].lower() if c not in heavy else let[c] for c in lam[i]) + "|" +
                        "".join(let[c] for c in g[i + 1]) for i in range(l))
                    raw[S] = (nm, l)
    pats = [(v[0], v[1], S) for S, v in raw.items()]
    words = sorted(set().union(*[S for _, _, S in pats]))
    widx = {x: i for i, x in enumerate(words)}
    Xw = np.array(words, dtype=np.int8)
    keep = []
    for nm, l, S in pats:
        ids = np.array(sorted(widx[x] for x in S))
        Y = Xw[ids]
        C = np.ones((len(ids), len(ids)), bool)
        for t in range(m):
            C &= N[Y[:, t][:, None], Y[:, t][None, :]]
        np.fill_diagonal(C, False)
        if not C.any():
            keep.append((nm, l, ids))
    n = len(keep)
    Cw = np.ones((len(words), len(words)), bool)
    for t in range(m):
        Cw &= N[Xw[:, t][:, None], Xw[:, t][None, :]]
    Inc = np.zeros((n, len(words)), np.float32)
    for i, (_, _, ids) in enumerate(keep):
        Inc[i, ids] = 1
    A = (Inc @ Cw.astype(np.float32) @ Inc.T) > 0
    np.fill_diagonal(A, False)
    wts = []
    for _, _, ids in keep:
        tot = 0
        for j in ids:
            p = 1
            for c in words[j]:
                p *= w[c]
            tot += p
        wts.append(tot)
    return keep, wts, A, words, let


if __name__ == "__main__":
    name, s, M, L = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    one = "--onelight" in sys.argv
    t0 = time.time()
    keep, wts, A, words, let = build_blocked(name, s, M, L, one)
    surv = dominate(wts, A)
    m = s * M
    print(f"{name} s={s} M={M} L={L} onelight={one}: patterns {len(keep)} -> {len(surv)} after domination, "
          f"edges {int(A.sum()//2)} ({time.time()-t0:.1f}s)", flush=True)
    Ar = A[np.ix_(surv, surv)]; wr = [wts[i] for i in surv]
    if "--alpha" in sys.argv:
        secs = float(sys.argv[sys.argv.index("--alpha") + 1])
        a, st, sol = alpha(wr, Ar, secs)
        print(f"  alpha_w = {a} ({st}) rate {a ** (1/m):.9f}", flush=True)
        print("  members:", [keep[surv[i]][0] for i in sol], flush=True)
        if "--export" in sys.argv:
            fn = sys.argv[sys.argv.index("--export") + 1]
            with open(fn, "w") as fh:
                fh.write(f"# blocked pattern code {name} s={s} M={M} L={L} weight={a}\n")
                for i in sol:
                    for j in keep[surv[i]][2]:
                        fh.write("".join(let[c] for c in words[j]) + "\n")
    if "--theta" in sys.argv:
        th = theta(wr, Ar, "CLARABEL")
        print(f"  theta_w[CLARABEL] = {th:.6f} rate {th ** (1/m):.9f}", flush=True)
