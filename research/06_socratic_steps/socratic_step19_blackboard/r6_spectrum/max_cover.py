"""M1(n, T): max number of points of Z7^n coverable by ONE target T in the shadow formulation, i.e.
max |S| such that C7bar^n[S] <= T. Used for the counting obstruction of A1.
CP-SAT maximisation; reports best bound (upper) and best solution (lower); witness -> check_relation.py"""
import itertools, json, os, sys, time
from ortools.sat.python import cp_model
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shadow_model import circ, BASE, target_graph

def run(n, right, tlim, workers, hint_prod=True):
    nb, D = BASE["C7bar"]; H = circ(nb, D)
    V, pairs = target_graph(right)
    m = cp_model.CpModel()
    s = [[[m.NewBoolVar("") for i in range(nb)] for j in range(n)] for t in range(len(V))]
    nonadjH = [(i, k) for i in range(nb) for k in range(nb) if i != k and not H[i][k]]
    for (t, u) in pairs:
        for j in range(n):
            for (i, k) in nonadjH:
                if t == u and i > k:
                    continue
                m.AddBoolOr([s[t][j][i].Not(), s[u][j][k].Not()])
    cov = []
    for p in itertools.product(range(nb), repeat=n):
        ys = []
        for t in range(len(V)):
            y = m.NewBoolVar("")
            for j in range(n):
                m.AddImplication(y, s[t][j][p[j]])
            ys.append(y)
        c = m.NewBoolVar("")
        m.AddBoolOr(ys).OnlyEnforceIf(c)
        cov.append(c)
    m.Maximize(sum(cov))
    sol = cp_model.CpSolver()
    sol.parameters.num_workers = workers
    sol.parameters.max_time_in_seconds = tlim
    t0 = time.time()
    st = sol.Solve(m)
    return {"status": sol.StatusName(st), "best": sol.ObjectiveValue(), "bound": sol.BestObjectiveBound(),
            "seconds": round(time.time() - t0, 1)}

if __name__ == "__main__":
    n = int(sys.argv[1]); right = json.loads(sys.argv[2]); tlim = float(sys.argv[3]); w = int(sys.argv[4])
    r = run(n, [{"mult": a, "factors": f} for a, f in right], tlim, w)
    r.update({"n": n, "right": right})
    print(json.dumps(r), flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "logs", "max_cover.jsonl"), "a") as fh:
        fh.write(json.dumps(r) + "\n")
