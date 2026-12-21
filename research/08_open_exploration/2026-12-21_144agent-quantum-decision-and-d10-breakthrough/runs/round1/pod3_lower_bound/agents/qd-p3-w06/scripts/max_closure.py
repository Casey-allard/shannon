"""Maximum-weight closure (min-cut) relaxation of removing small-fibre columns
to free large-fibre cosets.  Profit of freeing a coset = potential full-space
gain 367 - |fiber| (optimistically assuming alpha(C7^5)>=367 and all freed
cosets can simultaneously reach 367); cost of removing a coset = its fibre size.
Outputs outputs/max_closure.json.  No floats.
"""
import json, collections, numpy as np
from pathlib import Path
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow
HERE = Path(__file__).resolve().parent.parent
def tk(s):
    s = s.strip()
    if s.startswith("["): s = "(" + s[1:-1] + ")"
    return tuple(int(x) for x in s.strip("()").split(", "))
def solve(occ, adj, cls, sizes, profit_classes, cost_classes, gain):
    profit = {c: gain[cls[c]] for c in occ if cls[c] in profit_classes}
    cost = {c: sizes[cls[c]] for c in occ if cls[c] in cost_classes}
    nodes = list(profit) + list(cost); idx = {n: i for i, n in enumerate(nodes)}
    N = len(nodes) + 2; s = N - 2; t = N - 1; INF = 10**6
    rows = []; cols = []; data = []
    invalid = []
    for c, p in profit.items():
        rows.append(s); cols.append(idx[c]); data.append(p)
        for x in adj[c]:
            if x in cost:
                rows.append(idx[c]); cols.append(idx[x]); data.append(INF)
            elif x in profit:
                pass
            else:
                invalid.append((list(c), list(x), cls[x]))
    for c, w in cost.items():
        rows.append(idx[c]); cols.append(t); data.append(w)
    G = csr_matrix((np.array(data, dtype=np.int64), (np.array(rows), np.array(cols))), shape=(N, N))
    res = maximum_flow(G, s, t)
    return {"total_profit": int(sum(profit.values())), "maxflow": int(res.flow_value),
            "max_closure_net_gain": int(sum(profit.values()) - res.flow_value),
            "all_neighbors_inside_cost_classes": len(invalid) == 0,
            "invalid_examples": invalid[:5]}
def main():
    with open(HERE / "outputs" / "fiber_struct_first5.json") as fh: S = json.load(fh)
    classes = [[tuple(y) for y in cl] for cl in S["classes"]]
    cls = {tk(k): v for k, v in S["cls"].items()}
    adj = {tk(k): [tuple(int(z) for z in x) for x in v] for k, v in S["adj"].items()}
    occ = sorted(adj); sizes = [len(c) for c in classes]
    out = {}
    out["all_classes"] = solve(occ, adj, cls, sizes, (0, 4), (1, 2, 3), {0: 4, 4: 9})
    out["class0_freed_by_class1_and_class3"] = solve(occ, adj, cls, sizes, (0,), (1, 3), {0: 4})
    out["class4_freed_by_class2_and_class3"] = solve(occ, adj, cls, sizes, (4,), (2, 3), {4: 9})
    out["note"] = "Optimistic relaxation: freed class0 coset profit 4 (363->367), class4 profit 9 (358->367); removal cost = fibre size. Max closure net gain 0 means even this relaxation has no positive move."
    (HERE / "outputs" / "max_closure.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
if __name__ == "__main__":
    main()
