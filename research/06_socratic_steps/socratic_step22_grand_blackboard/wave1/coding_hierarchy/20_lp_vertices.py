"""20_lp_vertices.py -- enumerate all vertices of the d=2 Delsarte type-LP.

LP: max sum a s.t. a_i0=1 (i0=9), a_edge=0 (edges 5,8), a>=0, phi[Drows]a>=0.
Free vars x = a[free], free=[0,1,2,3,4,6,7] (7 dims); constraints Ax>=c:
  x_j>=0 (7) and phi[r,i0]+sum_j phi[r,free_j] x_j >=0 for r in Drows (9).
Enumerate all C(16,7) tight sets, solve, check feasibility, collect distinct vertices.
"""
import numpy as np, json, os, importlib.util, itertools
from scipy.optimize import linprog

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)

DD = tlba05.data(2)
ty = DD["ty"]; phi = DD["phi"]; i0 = DD["i0"]; em = DD["em"]; n = DD["n"]
free = [i for i in range(n) if i != i0 and not em[i]]
print("n", n, "i0", i0, "em", np.where(em)[0].tolist(), "free", free)
Drows = [m for m in range(n) if m != i0]
print("Drows", Drows)

# constraints: A x >= c (rows)
rows = []; cs = []
for j, t in enumerate(free):
    r = np.zeros(len(free)); r[j] = 1.0
    rows.append(r); cs.append(0.0)
for m in Drows:
    r = phi[m, free].astype(float).copy()
    rows.append(r); cs.append(-float(phi[m, i0]))
A = np.array(rows); cc = np.array(cs)
print("A shape", A.shape)
assert A.shape[0] == 16

def a_of_x(x):
    a = np.zeros(n); a[i0] = 1.0
    for j, t in enumerate(free): a[t] = x[j]
    return a

verts = []
seen = set()
for comb in itertools.combinations(range(16), 7):
    As = A[list(comb)]; cs = cc[list(comb)]
    try:
        x = np.linalg.solve(As, cs)
    except np.linalg.LinAlgError:
        continue
    # feasibility
    if np.min(A @ x - cc) < -1e-8: continue
    key = tuple(np.round(x, 8))
    if key in seen: continue
    seen.add(key); verts.append(x)
print("vertices found:", len(verts))
verts = np.array(verts)
# LP max over vertices
vals = verts.sum(axis=1)
print("max sum a over vertices:", vals.max(), " (LP=11.0069157)")
# also original LP check
r = linprog(-np.ones(n), A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)), A_eq=np.eye(n)[i0][None,:], b_eq=np.array([1.0]),
            bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)], method="highs")
print("linprog LP value", -r.fun)
np.save(HERE + "/r4_lp_vertices.npy", verts)
json.dump({"free": free, "i0": int(i0), "edges": np.where(em)[0].tolist(),
           "n_vertices": int(len(verts)), "vert_sum_max": float(vals.max()),
           "verts": verts.tolist()}, open(HERE + "/r4_lp_vertices.json", "w"), indent=1)
print("saved r4_lp_vertices.npy/json")