"""Seat T (round 5): independent explicit-word construction of the one-zone pattern graph.

Pattern (labels lam in LIGHT^l, gaps g in HEAVY^(l+1)) -> explicit word set at zone length m
(enumerate every l-subset).  Pattern graph G_m: vertices = distinct self-feasible word sets,
weight = exact sum of word weights, P~Q iff some x in S_P, y in S_Q confusable (incl. x == y).
No arrangement logic: everything from explicit words.  Shares no code with r5_ceiling / r5_constructor.

usage: t_patgraph.py BASE m L [--theta] [--alpha]
"""
import sys, itertools, json, time
import numpy as np

BASES = {
    "Pstar": ("BAVHD", [359, 19, 8, 8, 348], ["BA", "AV", "VH", "HD", "DB"], "BD", "AVH"),
    "H6": ("BAVHDN", [359, 19, 8, 8, 26, 322], ["BA", "AV", "VH", "HD", "DB", "BN"], "BN", "AVHD"),
}


def setup(name, wover=None):
    let, w, E, heavy, light = BASES[name] if not name.startswith("PK:") else \
        ("BAVHD", [int(name[3:]), 1, 1, 1, int(name[3:])], ["BA", "AV", "VH", "HD", "DB"], "BD", "AVH")
    if wover:
        w = wover
    k = len(let)
    N = np.eye(k, dtype=bool)
    for e in E:
        a, b = let.index(e[0]), let.index(e[1]); N[a, b] = N[b, a] = True
    return let, w, N, [let.index(c) for c in heavy], [let.index(c) for c in light]


def word_sets(let, heavy, light, m, L):
    out = []   # (name, frozenset of word tuples)
    for l in range(0, min(L, m) + 1):
        for lam in itertools.product(light, repeat=l):
            for g in itertools.product(heavy, repeat=l + 1):
                S = set()
                for sup in itertools.combinations(range(m), l):
                    word = []
                    j = 0
                    for t in range(m):
                        if j < l and sup[j] == t:
                            word.append(lam[j]); j += 1
                        else:
                            word.append(g[j])
                    S.add(tuple(word))
                nm = let[g[0]] + "".join("|" + let[lam[i]].lower() + "|" + let[g[i + 1]] for i in range(l))
                out.append((nm, l, frozenset(S)))
    return out


def build(name, m, L, wover=None):
    let, w, N, heavy, light = setup(name, wover)
    k = len(let)
    allw = list(itertools.product(range(k), repeat=m))
    idx = {x: i for i, x in enumerate(allw)}
    Xa = np.array(allw, dtype=np.int8)
    ww = np.array([int(np.prod([w[c] for c in x], dtype=object)) for x in allw], dtype=object)
    raw = word_sets(let, heavy, light, m, L)
    # dedupe identical word sets
    seen = {}
    for nm, l, S in raw:
        if S not in seen:
            seen[S] = (nm, l)
    pats = [(v[0], v[1], S) for S, v in seen.items()]
    # self-feasible
    keep = []
    for nm, l, S in pats:
        ids = np.array(sorted(idx[x] for x in S))
        Y = Xa[ids]
        ok = True
        # pairwise confusability within S
        C = np.ones((len(ids), len(ids)), bool)
        for t in range(m):
            C &= N[Y[:, t][:, None], Y[:, t][None, :]]
        np.fill_diagonal(C, False)
        if not C.any():
            keep.append((nm, l, ids))
    n = len(keep)
    nw = len(allw)
    Inc = np.zeros((n, nw), bool)
    for i, (_, _, ids) in enumerate(keep):
        Inc[i, ids] = True
    used = np.nonzero(Inc.any(0))[0]
    Xu = Xa[used]
    Cw = np.ones((len(used), len(used)), bool)
    for t in range(m):
        Cw &= N[Xu[:, t][:, None], Xu[:, t][None, :]]
    Iu = Inc[:, used].astype(np.float64)
    A = (Iu @ Cw.astype(np.float64) @ Iu.T) > 0
    np.fill_diagonal(A, False)
    wts = [int(sum(ww[j] for j in ids)) for (_, _, ids) in keep]
    return keep, wts, A


def dominate(wts, A):
    n = len(wts)
    Nc = A | np.eye(n, dtype=bool)
    alive = np.ones(n, bool)
    order = sorted(range(n), key=lambda u: (wts[u], u))     # try to delete light vertices first
    for u in order:
        if not alive[u]:
            continue
        for v in np.nonzero(A[u] & alive)[0]:
            # N[v] within alive subgraph subset of N[u]?
            if wts[v] >= wts[u] and not np.any(Nc[v] & alive & ~Nc[u]):
                alive[u] = False
                break
    return np.nonzero(alive)[0]


def theta(wts, A, solver="CLARABEL"):
    """primal: X parametrised on diagonal + non-edges only (sparse map), tr X = 1, X psd."""
    import cvxpy as cp
    import scipy.sparse as sp
    n = len(wts)
    wmax = max(wts)
    r = np.sqrt(np.array([x / wmax for x in wts], float))
    free = [(i, i) for i in range(n)] + [tuple(p) for p in np.argwhere(np.triu(~A, 1))]
    rows, cols = [], []
    for k, (i, j) in enumerate(free):
        rows.append(i * n + j); cols.append(k)
        if i != j:
            rows.append(j * n + i); cols.append(k)
    Mp = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n * n, len(free)))
    x = cp.Variable(len(free))
    X = cp.reshape(Mp @ x, (n, n), order="C")
    c = np.array([r[i] * r[j] * (1.0 if i == j else 2.0) for i, j in free])
    tr = np.array([1.0 if i == j else 0.0 for i, j in free])
    p = cp.Problem(cp.Maximize(c @ x), [tr @ x == 1, X >> 0])
    p.solve(solver=getattr(cp, solver))
    return p.value * wmax


def alpha(wts, A, secs=60):
    from ortools.sat.python import cp_model
    n = len(wts)
    md = cp_model.CpModel()
    x = [md.NewBoolVar(f"x{i}") for i in range(n)]
    for i, j in np.argwhere(np.triu(A, 1)):
        md.Add(x[i] + x[j] <= 1)
    md.Maximize(sum(int(wts[i]) * x[i] for i in range(n)))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = secs; s.parameters.num_workers = 2
    st = s.Solve(md)
    return int(s.ObjectiveValue()), s.StatusName(st), [i for i in range(n) if s.Value(x[i])]


if __name__ == "__main__":
    name, m, L = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    keep, wts, A = build(name, m, L)
    surv = dominate(wts, A)
    print(f"{name} m={m} L={L}: self-feasible distinct patterns {len(keep)}; after domination {len(surv)}; "
          f"edges {int(A.sum()//2)} ({time.time()-t0:.1f}s)", flush=True)
    Ar = A[np.ix_(surv, surv)]; wr = [wts[i] for i in surv]
    if "--alpha" in sys.argv:
        a, st, sol = alpha(wr, Ar)
        print(f"  alpha_w = {a} ({st}) rate {a ** (1/m):.9f}; members: {[keep[surv[i]][0] for i in sol]}")
    if "--theta" in sys.argv:
        for sv in ("CLARABEL", "SCS"):
            th = theta(wr, Ar, sv)
            print(f"  theta_w[{sv}] = {th:.6f} rate {th ** (1/m):.9f}")
