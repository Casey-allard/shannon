"""Seat T: corner (Poisson-limit) ONE-ZONE codes made of s-blocked (coloured) patterns, levels <= L, plus the free
plain V-only all-B tail at levels > L.  Poisson weight of a level-l blocked pattern = (T/s)^l / l!.
Corner constant c(T) = log F(T) / T,  F = sum_chosen (T/s)^l/l! + sum_{l>L} T^l/l!.
Own arrangement engine (cross-level).  usage: t_colour_code.py s L T1,T2,... secs [export_prefix]
"""
import sys, itertools, time, math, json
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_colour import superletters, sconf, L5


def merges(l1, l2):
    out = []
    def rec(i, j, ev):
        if i == l1 and j == l2:
            out.append(ev); return
        if i < l1: rec(i + 1, j, ev + [("pq", i, j)])
        if j < l2: rec(i, j + 1, ev + [("qp", j, i)])
        if i < l1 and j < l2: rec(i + 1, j + 1, ev + [("tt", i, j)])
    rec(0, 0, [])
    return out


def build(s, L):
    H, Lt = superletters(s)
    CHL = np.array([[sconf(lt, h) for h in H] for lt in Lt])
    CLL = np.array([[sconf(a, b) for b in Lt] for a in Lt])
    CHH = np.ones((len(H), len(H)), bool)
    groups = {}
    for l in range(L + 1):
        P = np.array([list(lam) + list(g) for lam in itertools.product(range(len(Lt)), repeat=l)
                      for g in itertools.product(range(len(H)), repeat=l + 1)], dtype=np.int32).reshape(-1, 2 * l + 1)
        lam, gap = P[:, :l], P[:, l:]
        ok = np.ones(len(P), bool)
        for ev in merges(l, l):
            if all(k == "tt" and a == b for k, a, b in ev):
                continue
            M = np.ones(len(P), bool)
            for kind, a, b in ev:
                if kind in ("pq", "qp"): M &= CHL[lam[:, a], gap[:, b]]
                else: M &= CLL[lam[:, a], lam[:, b]]
            ok &= ~M
        if l == 0:
            ok[:] = True
        groups[l] = P[ok]
    def conf(X, l1, Y, l2):
        C = np.zeros((len(X), len(Y)), bool)
        lx, gx, ly, gy = X[:, :l1], X[:, l1:], Y[:, :l2], Y[:, l2:]
        for ev in merges(l1, l2):
            M = np.ones((len(X), len(Y)), bool)
            for kind, a, b in ev:
                if kind == "pq": M &= CHL[lx[:, a][:, None], gy[:, b][None, :]]
                elif kind == "qp": M &= CHL[ly[:, a][None, :], gx[:, b][:, None]]
                else: M &= CLL[lx[:, a][:, None], ly[:, b][None, :]]
                if not M.any(): break
            C |= M
        if l1 == 0 and l2 == 0:
            C[:] = True                      # all-heavy zone words are mutually confusable
        return C
    lv, rows = [], []
    for l in range(L + 1):
        lv += [l] * len(groups[l]); rows += [groups[l]]
    n = len(lv)
    off = np.cumsum([0] + [len(groups[l]) for l in range(L + 1)])
    A = np.zeros((n, n), bool)
    for l1 in range(L + 1):
        for l2 in range(l1, L + 1):
            X, Y = groups[l1], groups[l2]
            for i in range(0, len(X), 1500):
                A[off[l1] + i:off[l1] + i + len(X[i:i + 1500]), off[l2]:off[l2] + len(Y)] = conf(X[i:i + 1500], l1, Y, l2)
    A = A | A.T; np.fill_diagonal(A, False)
    def name(l, row):
        f = lambda w: "".join(L5[c] for c in w)
        lt, g = row[:l], row[l:]
        return f(H[g[0]]) + "".join("|" + f(Lt[lt[i]]).replace("A", "a").replace("V", "v").replace("H", "h") + "|" + f(H[g[i + 1]]) for i in range(l))
    names = [name(l, groups[l][i]) for l in range(L + 1) for i in range(len(groups[l]))]
    return np.array(lv), A, names


def solve(lv, A, s, L, T, secs, hint=None):
    w = np.array([(T / s) ** l / math.factorial(l) for l in lv])
    tail = sum(T ** l / math.factorial(l) for l in range(L + 1, 60))
    scale = 1e9 / w.max()
    md = cp_model.CpModel()
    x = [md.NewBoolVar("") for _ in range(len(lv))]
    for i, j in np.argwhere(np.triu(A, 1)):
        md.AddBoolOr([x[i].Not(), x[j].Not()])
    md.Maximize(sum(int(round(w[i] * scale)) * x[i] for i in range(len(lv))))
    # greedy weighted hint
    order = np.argsort(-w + 1e-9 * A.sum(1))
    alive = np.ones(len(lv), bool); g = []
    for v in order:
        if alive[v]:
            g.append(v); alive &= ~A[v]; alive[v] = False
    for v in (hint if hint is not None else g):
        md.AddHint(x[v], 1)
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = secs; sv.parameters.num_workers = 2
    st = sv.Solve(md)
    sol = [i for i in range(len(lv)) if sv.Value(x[i])] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else g
    assert not A[np.ix_(sol, sol)].any()
    F = sum(w[i] for i in sol) + tail
    return sol, F, math.log(F) / T, sv.StatusName(st), sv.BestObjectiveBound() / scale + tail


if __name__ == "__main__":
    s, L = int(sys.argv[1]), int(sys.argv[2])
    Ts = [float(t) for t in sys.argv[3].split(",")]
    secs = float(sys.argv[4])
    t0 = time.time()
    lv, A, names = build(s, L)
    print(f"s={s} L={L}: vertices per level {np.bincount(lv).tolist()}, edges {int(A.sum()//2)} ({time.time()-t0:.0f}s)", flush=True)
    best = None
    for T in Ts:
        sol, F, c, st, bnd = solve(lv, A, s, L, T, secs, hint=best)
        print(f"  T={T}: c = {c:.6f}  (F={F:.6f}, {st}, F-bound {bnd:.6f} -> c<= {math.log(bnd)/T:.6f}); "
              f"levels used {np.bincount(lv[sol], minlength=L+1).tolist()}", flush=True)
        best = sol
        if len(sys.argv) > 5:
            with open(f"{sys.argv[5]}_T{T}.json", "w") as fh:
                json.dump(dict(s=s, L=L, T=T, c=c, patterns=[names[i] for i in sol]), fh, indent=0)
