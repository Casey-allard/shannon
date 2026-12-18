"""Shadow (box-cover) formulation of  H^{boxtimes n} <= T  for a base graph H (here C7bar), proved
equivalent to the direct cohomomorphism problem (see r6_spectrum.md, Lemma S6-0):

  H^n <= T   iff   there are clique-valued maps sigma_j : V(T) -> Cliques(H), j = 1..n, with
    (a) for every pair t, t' in V(T) with t = t' or t ~_T t':  sigma_j(t) ∪ sigma_j(t') is a clique of H
        for every j;
    (b) V(H)^n = union over t of  sigma_1(t) x ... x sigma_n(t).

Builder side (CP-SAT). Witness = explicit vertex map, checked by check_relation.py.
"""
import itertools, json, math, os, sys, time
from ortools.sat.python import cp_model

def circ(n, D):
    return [[(i != j and min((i - j) % n, (j - i) % n) in D) for j in range(n)] for i in range(n)]

BASE = {"C5": (5, {1}), "C7": (7, {1}), "C7bar": (7, {2, 3})}

def target_graph(right):
    """vertices + closeness (equal or adjacent) of a disjoint union of strong products."""
    V = []
    for ti, term in enumerate(right):
        sizes = [BASE[f][0] for f in term["factors"]]
        for c in range(term["mult"]):
            for tup in itertools.product(*[range(s) for s in sizes]):
                V.append((ti, c, tup))
    A = {f: circ(*BASE[f]) for f in BASE}
    def close(a, b):
        if a[:2] != b[:2]:
            return False
        fac = right[a[0]]["factors"]
        return all(x == y or A[f][x][y] for f, x, y in zip(fac, a[2], b[2]))
    pairs = [(i, j) for i in range(len(V)) for j in range(i, len(V)) if close(V[i], V[j])]
    return V, pairs

def solve(base, n, right, workers=14, time_limit=None, fix=None, log=False, extra=None):
    nb, D = BASE[base]
    H = circ(nb, D)
    V, pairs = target_graph(right)
    m = cp_model.CpModel()
    s = [[[m.NewBoolVar(f"s{t}_{j}_{i}") for i in range(nb)] for j in range(n)] for t in range(len(V))]
    # (a) compatibility: no H-non-adjacent distinct pair (i, i') split/inside the union
    nonadjH = [(i, k) for i in range(nb) for k in range(nb) if i != k and not H[i][k]]
    for (t, u) in pairs:
        for j in range(n):
            for (i, k) in nonadjH:
                if t == u and i > k:
                    continue
                m.AddBoolOr([s[t][j][i].Not(), s[u][j][k].Not()])
    # (b) coverage
    cover = {}
    for p in itertools.product(range(nb), repeat=n):
        ys = []
        for t in range(len(V)):
            y = m.NewBoolVar("")
            for j in range(n):
                m.AddImplication(y, s[t][j][p[j]])
            ys.append(y)
        m.AddBoolOr(ys)
        cover[p] = ys
    if fix:
        fix(m, s, V)
    if extra:
        extra(m, s, V)
    sol = cp_model.CpSolver()
    sol.parameters.num_workers = workers
    if time_limit:
        sol.parameters.max_time_in_seconds = time_limit
    sol.parameters.log_search_progress = log
    t0 = time.time()
    st = sol.Solve(m)
    res = {"status": sol.StatusName(st), "seconds": round(time.time() - t0, 2),
           "targets": len(V), "close_pairs": len(pairs)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sig = [[[i for i in range(nb) if sol.Value(s[t][j][i])] for j in range(n)] for t in range(len(V))]
        res["shadows"] = [[list(V[t][:2]) + [list(V[t][2])], sig[t]] for t in range(len(V))]
        wit = []
        for p in itertools.product(range(nb), repeat=n):
            t = next(t for t in range(len(V)) if all(p[j] in sig[t][j] for j in range(n)))
            wit.append([[0, 0, list(p)], [V[t][0], V[t][1], list(V[t][2])]])
        res["witness"] = wit
    return res

if __name__ == "__main__":
    name = sys.argv[1]
    specs = {
        "n2_C7bar2_le_2C5_K1": ("C7bar", 2, [{"mult": 2, "factors": ["C5"]}, {"mult": 1, "factors": []}]),
        "A1_C7bar3_le_2C5sq_K1": ("C7bar", 3, [{"mult": 2, "factors": ["C5", "C5"]}, {"mult": 1, "factors": []}]),
        "A1b_C7bar3_le_2C5sq_K2": ("C7bar", 3, [{"mult": 2, "factors": ["C5", "C5"]}, {"mult": 2, "factors": []}]),
        "A2_C7bar4_le_2C5cube": ("C7bar", 4, [{"mult": 2, "factors": ["C5", "C5", "C5"]}]),
        "n3_C7bar3_le_C5cube": ("C7bar", 3, [{"mult": 1, "factors": ["C5", "C5", "C5"]}]),
        "n2_C7bar2_le_C5sq": ("C7bar", 2, [{"mult": 1, "factors": ["C5", "C5"]}]),
    }
    base, n, right = specs[name]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 14
    res = solve(base, n, right, workers=workers, log=("--log" in sys.argv))
    here = os.path.dirname(os.path.abspath(__file__))
    rec = {k: v for k, v in res.items() if k not in ("witness", "shadows")}
    rec["name"] = name
    if "witness" in res:
        spec = {"left": [{"mult": 1, "factors": [base] * n}], "right": right}
        with open(os.path.join(here, "witnesses", name + ".shadow.json"), "w") as fh:
            json.dump({"spec": spec, "witness": res["witness"], "shadows": res["shadows"]}, fh)
        rec["witness_file"] = "witnesses/" + name + ".shadow.json"
    print(json.dumps(rec), flush=True)
    with open(os.path.join(here, "logs", "shadow_results.jsonl"), "a") as fh:
        fh.write(json.dumps(rec) + "\n")
