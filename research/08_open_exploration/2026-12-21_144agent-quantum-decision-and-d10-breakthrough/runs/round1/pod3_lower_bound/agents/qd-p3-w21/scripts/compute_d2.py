"""Exact alpha(C7 boxtimes C7): MILP + independent branch-and-bound; saves witness."""
import json, itertools, sys
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
AG = HERE.parent

def conflict(a, b):
    return all(min(abs(x-y), 7-abs(x-y)) <= 1 for x,y in zip(a,b))

verts = list(itertools.product(range(7), repeat=2))
n = len(verts)
edges = [(i,j) for i in range(n) for j in range(i+1,n) if conflict(verts[i], verts[j])]

# --- Method 1: MILP (HiGHS) ---
A = lil_matrix((len(edges), n))
for r,(i,j) in enumerate(edges):
    A[r,i] = 1; A[r,j] = 1
res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1),
           constraints=LinearConstraint(A.tocsr(), -np.inf, 1),
           options={"mip_rel_gap": 0.0, "presolve": True})
milp_val = int(round(-res.fun))
milp_sol = [verts[i] for i in range(n) if res.x[i] > 0.5]
assert all(not conflict(a,b) for a,b in itertools.combinations(milp_sol,2))

# --- Method 2: independent pure-Python exact branch-and-bound max independent set ---
# conflict graph adjacency bitmasks
adj = [0]*n
for i,j in edges:
    adj[i] |= 1<<j; adj[j] |= 1<<i
allmask = (1<<n)-1
best = [0, []]
def mis(cand, cursize, cur):
    if cursize + cand.bit_count() <= best[0]:
        return
    if cand == 0:
        if cursize > best[0]:
            best[0] = cursize; best[1] = list(cur)
        return
    # choose vertex with max degree in cand (simple branching)
    c = cand
    v = -1; md = -1
    while c:
        lb = c & -c; i = lb.bit_length()-1
        m = (adj[i] & cand).bit_count()
        if m > md:
            md = m; v = i
        c ^= lb
    # include v
    mis(cand & ~adj[v] & ~(1<<v), cursize+1, cur+[v])
    # exclude v
    mis(cand & ~(1<<v), cursize, cur)

# Seed B&B with a greedy lower bound so pruning is fast
greedy = []
cand = allmask
while cand:
    # choose min degree in remaining
    c = cand; bv=-1; bd=999
    while c:
        lb=c&-c; i=lb.bit_length()-1
        d=(adj[i]&cand).bit_count()
        if d<bd: bd=d; bv=i
        c^=lb
    greedy.append(bv); cand &= ~adj[bv] & ~(1<<bv)
best = [len(greedy), greedy]
mis(allmask, 0, [])
bb_val = best[0]
bb_sol = [verts[i] for i in best[1]]

print(json.dumps({
    "n_vertices": n, "n_conflict_edges": len(edges),
    "milp_status": int(res.status), "milp_message": str(res.message),
    "milp_opt": milp_val, "milp_witness_size": len(milp_sol),
    "bb_opt": bb_val, "bb_witness_size": len(bb_sol),
    "agree": milp_val == bb_val,
    "milp_witness": [list(p) for p in sorted(milp_sol)],
}, indent=1))
assert milp_val == bb_val == 10, (milp_val, bb_val)
# save witness
obj = {"witness_id":"qd-p3-w21-d2-M10-v1","kind":"discrete_z7","d":2,"claimed_M":len(milp_sol),
       "points":[list(p) for p in sorted(milp_sol)],
       "source":{"pod":"pod3_lower_bound","agent":"qd-p3-w21","method":"exact MILP + independent branch-and-bound; alpha(C7^2)=10"}}
(AG/"witnesses"/"qd-p3-w21-d2-M10-v1.json").write_text(json.dumps(obj,separators=(",",":")))
