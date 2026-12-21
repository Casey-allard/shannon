"""LP-based search for a monomial degeneration <4> <=_deg T of a generic P4-fitting T.

For a candidate 4-matching D subset of the 189 P4 support paths, check feasibility of
mode weights w (28 vars, one per mode/vertex) with
    sum_i w_i(t_i) = 0   for t in D
    sum_i w_i(t_i) >= 1  for t in support minus D.
Feasible implies unique minimisers are D; then any P4-fitting T nonzero on D
degenerates to <4>.
"""
import sys
sys.dont_write_bytecode = True
import os, json
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
P = 7
N = {a: [(a - 1) % P, a, (a + 1) % P] for a in range(P)}
support = [(a, b, c, d) for a in range(P) for b in N[a] for c in N[b] for d in N[c]]
support_set = set(support)
assert len(support_set) == len(support)

def build_ineq(D):
    Dset = set(D)
    # variables: 28 weights + delta
    Aeq = []
    beq = []
    for t in D:
        row = np.zeros(29)
        for i in range(4):
            row[i * P + t[i]] += 1
        Aeq.append(row); beq.append(0.0)
    Aub = []; bub = []
    for s in support:
        if s in Dset: continue
        row = np.zeros(29)
        for i in range(4):
            row[i * P + s[i]] -= 1.0
        row[28] = 1.0          # delta - e(s) <= 0  <=>  e(s) >= delta
        Aub.append(row); bub.append(0.0)
    return np.array(Aeq), np.array(beq), np.array(Aub), np.array(bub)

def feasible(D):
    Aeq, beq, Aub, bub = build_ineq(D)
    c = np.zeros(29); c[28] = -1.0  # maximise delta
    bounds = [(None, None)] * 28 + [(0, 1)]
    res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
    if res.status == 0 and res.x[28] > 1e-7:
        return res.x[:28].reshape(4, P), res.x[28]
    return None

rng = np.random.default_rng(2026)
found = []
# structured candidates: choose 4 paths as independent min-like chains
choices=[]
for _ in range(150):
    D=[]
    used=[set() for _ in range(4)]
    ok=True
    for k in range(4):
        for _try in range(50):
            a=int(rng.integers(0,P)); b=int(rng.choice(N[a])); c=int(rng.choice(N[b])); d=int(rng.choice(N[c]))
            t=(a,b,c,d)
            if all(t[q] not in used[q] for q in range(4)):
                D.append(t)
                for q in range(4): used[q].add(t[q])
                break
        else:
            ok=False; break
    if ok: choices.append(D)
print("candidate Ds", len(choices), flush=True)
for idx,D in enumerate(choices):
    r=feasible(D)
    if r is not None:
        W,delta=r
        found.append({"D":[list(t) for t in D],"w":W.tolist(),"delta":float(delta)})
        print("FEASIBLE trial",idx,"D",D,"delta",delta, flush=True)
        if len(found)>=3: break
print("found",len(found))
out=os.path.join(HERE,"..","outputs","p4_lp_search.json")
with open(out,"w") as f: json.dump(found,f,indent=1)
