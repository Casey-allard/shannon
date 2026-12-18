"""r3 mechanism m1: weighted pentagon -- theta_w vs alpha_w(C5^m) (CP-SAT) for m<=M.
Usage: m1_weighted_pentagon.py "w0,w1,w2,w3,w4" mmax timelimit
Pentagon edges i~i+1 mod 5. Weighted theta: max <sqrt(w)sqrt(w)^T,B>, B psd, trB=1, B_ij=0 on edges.
"""
import sys, itertools, json, time
import numpy as np, cvxpy as cp
from ortools.sat.python import cp_model

def theta_w(w, solver):
    n = len(w); B = cp.Variable((n, n), symmetric=True)
    s = np.sqrt(np.array(w, float)); W = np.outer(s, s)
    cons = [B >> 0, cp.trace(B) == 1] + [B[i, (i+1) % n] == 0 for i in range(n)]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, B))), cons); p.solve(solver=solver)
    return p.value

def adj1(a, b):
    return (a - b) % 5 in (1, 4)

def alpha_w_power(w, m, tl, workers=8):
    V = list(itertools.product(range(5), repeat=m))
    idx = {v: i for i, v in enumerate(V)}
    wt = [int(np.prod([w[c] for c in v])) for v in V]
    mdl = cp_model.CpModel(); x = [mdl.NewBoolVar(f"x{i}") for i in range(len(V))]
    for base in V:  # maximal cliques = products of edges {b,b+1}
        cl = [idx[tuple((b + e[k]) % 5 for k, b in enumerate(base))] for e in itertools.product((0, 1), repeat=m)]
        mdl.Add(sum(x[i] for i in cl) <= 1)
    mdl.Maximize(sum(wt[i] * x[i] for i in range(len(V))))
    sol = cp_model.CpSolver(); sol.parameters.max_time_in_seconds = tl; sol.parameters.num_workers = workers
    st = sol.Solve(mdl)
    S = [V[i] for i in range(len(V)) if sol.Value(x[i])]
    # independent re-check
    for a, b in itertools.combinations(S, 2):
        assert any(p != q and not adj1(p, q) for p, q in zip(a, b)), "conflict"
    val = sum(int(np.prod([w[c] for c in v])) for v in S)
    return val, int(round(sol.BestObjectiveBound())), sol.StatusName(st), S

if __name__ == "__main__":
    w = [int(t) for t in sys.argv[1].split(",")]; mmax = int(sys.argv[2]); tl = float(sys.argv[3])
    th = theta_w(w, "CLARABEL"); th2 = theta_w(w, "SCS")
    out = {"w": w, "theta_clarabel": th, "theta_scs": th2, "powers": {}}
    print(f"w={w} theta_w={th:.7f} (SCS {th2:.7f})", flush=True)
    for m in range(int(sys.argv[4]) if len(sys.argv) > 4 else 1, mmax + 1):
        t0 = time.time(); val, ub, stt, S = alpha_w_power(w, m, tl)
        out["powers"][m] = {"lb": val, "ub": ub, "status": stt, "code": S}
        print(f"  m={m} alpha_w in [{val},{ub}] {stt} root_lb={val**(1/m):.6f} root_ub={ub**(1/m):.6f} "
              f"  t={time.time()-t0:.1f}s", flush=True)
    tag = "_".join(map(str, w))
    with open(f"/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r3_mechanism/m1_out_{tag}_m{mmax}.json", "w") as fh:
        json.dump(out, fh)
