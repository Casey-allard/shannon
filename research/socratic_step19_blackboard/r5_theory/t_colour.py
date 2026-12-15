"""Seat T: corner (Poisson-limit) per-level capacity of s-BLOCKED ("coloured") patterns on P_K.
Super-letters: words of length s over B,A,V,H,D with exactly ONE light (multi-light super-letters are lower order
in K); heavy super-letters {B,D}^s.  Pattern = (lam_1..lam_l, g_0..g_l).  All-length relation (long zones):
own arrangement engine (merges with ties); events compared with the strong-product confusability of P_K^{(s)}.
In the corner limit every level-l blocked pattern has the same weight (T/s)^l / l!, so the per-level question is
the unweighted N_l(s) = max number of mutually compatible self-feasible level-l patterns; plain patterns (s=1) have
N_l(1) = 2 (r4 Lemma 3.1).  Blocking beats plain at level l iff N_l(s) > 2 s^l.
usage: t_colour.py s l [secs]
"""
import sys, itertools, time
import numpy as np
from ortools.sat.python import cp_model

L5 = "BAVHD"
adj = np.eye(5, dtype=bool)
for a, b in ["BA", "AV", "VH", "HD", "DB"]:
    i, j = L5.index(a), L5.index(b); adj[i, j] = adj[j, i] = True


def superletters(s):
    H = [w for w in itertools.product([0, 4], repeat=s)]
    Lt = [w for w in itertools.product(range(5), repeat=s) if sum(c in (1, 2, 3) for c in w) == 1]
    return H, Lt


def sconf(u, v):
    return all(adj[a, b] for a, b in zip(u, v))


def merges(l1, l2):
    out = []
    def rec(i, j, ev):
        if i == l1 and j == l2:
            out.append(ev); return
        if i < l1: rec(i + 1, j, ev + [("pq", i, j)])      # P light i in Q gap j
        if j < l2: rec(i, j + 1, ev + [("qp", j, i)])      # Q light j in P gap i
        if i < l1 and j < l2: rec(i + 1, j + 1, ev + [("tt", i, j)])
    rec(0, 0, [])
    return out


def main():
    s, l = int(sys.argv[1]), int(sys.argv[2])
    secs = float(sys.argv[3]) if len(sys.argv) > 3 else 120
    H, Lt = superletters(s)
    nH, nL = len(H), len(Lt)
    CHL = np.array([[sconf(lt, h) for h in H] for lt in Lt])     # light vs heavy
    CLL = np.array([[sconf(a, b) for b in Lt] for a in Lt])
    pats = [(lam, g) for lam in itertools.product(range(nL), repeat=l) for g in itertools.product(range(nH), repeat=l + 1)]
    P = np.array([list(lam) + list(g) for lam, g in pats], dtype=np.int32)
    lam, gap = P[:, :l], P[:, l:]
    def conflict_matrix(X, Y):
        lx, gx, ly, gy = X[:, :l], X[:, l:], Y[:, :l], Y[:, l:]
        C = np.zeros((len(X), len(Y)), bool)
        for ev in merges(l, l):
            M = np.ones((len(X), len(Y)), bool)
            for kind, a, b in ev:
                if kind == "pq":   M &= CHL[lx[:, a][:, None], gy[:, b][None, :]]
                elif kind == "qp": M &= CHL[ly[:, a][None, :], gx[:, b][:, None]]
                else:              M &= CLL[lx[:, a][:, None], ly[:, b][None, :]]
                if not M.any(): break
            C |= M
        return C
    # self-feasibility: the only allowed confusable merge of P with itself is the identity (all ties, same lights)
    ok = np.ones(len(P), bool)
    for ev in merges(l, l):
        if all(k == "tt" and a == b for k, a, b in ev):
            continue
        M = np.ones(len(P), bool)
        for kind, a, b in ev:
            if kind == "pq":   M &= CHL[lam[:, a], gap[:, b]]
            elif kind == "qp": M &= CHL[lam[:, a], gap[:, b]]
            else:              M &= CLL[lam[:, a], lam[:, b]]
        ok &= ~M
    S = P[ok]
    t0 = time.time()
    C = np.zeros((len(S), len(S)), bool)
    B = 2000
    for i in range(0, len(S), B):
        C[i:i + B] = conflict_matrix(S[i:i + B], S)
    C = C | C.T; np.fill_diagonal(C, False)
    print(f"s={s} level={l}: {len(P)} patterns, {len(S)} self-feasible, {int(C.sum()//2)} conflicts ({time.time()-t0:.0f}s)", flush=True)
    # randomized greedy lower bound first
    rng = np.random.default_rng(1)
    deg = C.sum(1)
    bestg = []
    for rep in range(400):
        order = np.lexsort((rng.random(len(S)), deg + rng.integers(0, max(1, int(deg.mean() // 4) + 1), len(S))))
        alive = np.ones(len(S), bool); sel = []
        for v in order:
            if alive[v]:
                sel.append(v); alive &= ~C[v]; alive[v] = False
        if len(sel) > len(bestg):
            bestg = sel
    print(f"  greedy N >= {len(bestg)}", flush=True)
    md = cp_model.CpModel()
    x = [md.NewBoolVar("") for _ in range(len(S))]
    for i, j in np.argwhere(np.triu(C, 1)):
        md.AddBoolOr([x[i].Not(), x[j].Not()])
    md.Maximize(sum(x))
    for v in bestg:
        md.AddHint(x[v], 1)
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = secs; sv.parameters.num_workers = 2
    st = sv.Solve(md)
    sol = [i for i in range(len(S)) if sv.Value(x[i])] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else list(bestg)
    assert not any(C[i, j] for i in sol for j in sol), "returned set not independent"
    N = len(sol)
    print(f"  N_{l}({s}) = {N} ({sv.StatusName(st)}, bound {sv.BestObjectiveBound():.0f});  plain-equivalent 2*s^l = {2 * s ** l}", flush=True)
    def nm(row):
        lt = row[:l]; g = row[l:]
        f = lambda w: "".join(L5[c] for c in w)
        return f(H[g[0]]) + "".join("|" + f(Lt[lt[i]]).lower().replace("b", "B").replace("d", "D") + "|" + f(H[g[i + 1]]) for i in range(l))
    print("  ", [nm(S[i]) for i in sol][:40])


if __name__ == "__main__":
    main()
