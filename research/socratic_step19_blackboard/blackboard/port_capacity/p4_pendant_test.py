"""Pendant-pairing test. Single-port H_6 quotient (d = |N_X(i)|, a = h = 1):
letters (B,N,A,D,H,V) weights (M-1, M-1-d, 1, d, 1, 1); edges C5(B,A,V,H,D) + B-N.
Localization (Thm PC-2) gives Theta_w - M <= f(d); merging N into D gives >= f_w(M-1).
Question: at fixed m, does alpha_w(H6^m)^(1/m) - M track the small-heavy pentagon P_d
(M-independent, like theta) or the merged big pentagon P_{M-1} (decaying in M)?"""
import itertools, math, sys
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

def theta_w(n, edges, w):
    s = np.sqrt(np.array(w, float)); X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for (i, j) in edges]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), X))), cons); pr.solve(solver="CLARABEL")
    return pr.value

def awpow(n, edges, w, mp, tl):
    E = set(edges) | {(j, i) for i, j in edges}
    verts = list(itertools.product(range(n), repeat=mp)); idx = {v: k for k, v in enumerate(verts)}
    wt = [math.prod(w[a] for a in v) for v in verts]
    md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in verts]
    for combo in itertools.product(sorted(edges), repeat=mp):
        md.AddAtMostOne([x[idx[v]] for v in itertools.product(*combo)])
    md.Maximize(sum(wt[k] * x[k] for k in range(len(verts))))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 8
    st = s.Solve(md); sel = [verts[k] for k in range(len(verts)) if s.Value(x[k])]
    for a, b in itertools.combinations(sel, 2):   # independent re-check
        assert any(p != q and (p, q) not in E for p, q in zip(a, b))
    return int(round(s.ObjectiveValue())), int(round(s.BestObjectiveBound())), s.StatusName(st)

if __name__ == "__main__":
    d = int(sys.argv[1]); mps = [int(a) for a in sys.argv[2].split(",")]; Ms = [int(a) for a in sys.argv[3:]]
    H6E = [(0, 2), (2, 5), (5, 4), (4, 3), (3, 0), (0, 1)]   # B=0 N=1 A=2 D=3 H=4 V=5
    P5E = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]
    for M in Ms:
        wH = [M - 1, M - 1 - d, 1, d, 1, 1]; wP = [M - 1, 1, 1, 1, M - 1]
        tH, tP = theta_w(6, H6E, wH), theta_w(5, P5E, wP)
        line = f"d={d} M={M}: theta(H6)-M={tH-M:.4f} theta(P_M-1)-M={tP-M:.4f}"
        for mp in mps:
            vH, uH, sH = awpow(6, H6E, wH, mp, 90); vP, uP, sP = awpow(5, P5E, wP, mp, 90)
            line += f" | m={mp}: H6 {vH}{'*' if sH=='OPTIMAL' else '~'} exc {vH**(1/mp)-M:.4f}  P {vP}{'*' if sP=='OPTIMAL' else '~'} exc {vP**(1/mp)-M:.4f}"
        print(line, flush=True)
