"""14c_theta_lp_test.py -- correct Delsarte LP (type_lp_beyond phi convention) and K-constraint test."""
import json, os, sys, itertools
import numpy as np
from scipy.optimize import linprog
import importlib.util

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)

THETA = 3.3176672073940954
d = 2
DD = tlba05.data(d)
ty = DD["ty"]; phi = DD["phi"]; i0 = DD["i0"]; em = DD["em"]; N = DD["N"]; n = DD["n"]
print("ty", ty); print("i0", i0, "em idx", np.where(em)[0].tolist())

# map our type (a,b) [multiset of |diff|] to their ty tuple
def to_their(t):
    a, b = t
    cnt = {0: 0, 1: 0, 2: 0, 3: 0}
    cnt[a] += 1; cnt[b] += 1
    return (cnt[0], cnt[1], cnt[2], cnt[3])
our_types = [(3,3),(3,2),(3,1),(3,0),(2,2),(2,1),(2,0),(1,1),(1,0),(0,0)]
Kdata = np.load(HERE + "/r3_F_K.npy", allow_pickle=True).item()
K = Kdata["K"]; X = list(itertools.product(range(7), repeat=2)); N49 = 49
def typ(diff): return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))
Kt_by_our = {}
for t in our_types:
    # find any pair with this type
    for j in range(N49):
        if typ(((X[0][0]-X[j][0])%7, (X[0][1]-X[j][1])%7)) == t:
            Kt_by_our[t] = float(K[0, j]); break
Kt = np.array([Kt_by_our[to_their_tuple(tuple(ty[i]))] if False else 0 for i in range(n)])
# build Kt in their indexing directly
Kt = np.zeros(n)
for i, tt in enumerate(ty):
    # reconstruct our type multiset from their tuple
    mult = [0]*tt[0] + [1]*tt[1] + [2]*tt[2] + [3]*tt[3]
    a, b = mult[0], mult[1]
    t2 = tuple(sorted((a, b), reverse=True))
    Kt[i] = Kt_by_our[t2]
print("Kt in their indexing:", np.round(Kt, 5).tolist())

# Delsarte LP: max sum a, a[i0]=1, a[em]=0, a>=0, phi[Drows] a >=0
Drows = np.array([m for m in range(n) if m != i0], dtype=int)
A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
E = np.eye(n)[i0][None, :]; b_eq = np.array([1.0])
bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
res = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
print("Delsarte LP max sum a =", -res.fun, " theta^2 =", THETA ** 2, " status", res.status)

# K inequality: c=(1-s)/(lambda-s); s=.3887395330, lambda=.75
s = 0.3887395330
c = (1 - s) / (0.75 - s)
print("c =", c)
rmin = linprog(Kt, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
rmax = linprog(-Kt, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
print("min sum a Kt =", rmin.fun, " max =", -rmax.fun, " vs c=", c)

# constrained LP: max sum a s.t. Kt a <= c
A_ub2 = np.vstack([A_ub, Kt[None, :]]); b_ub2 = np.concatenate([b_ub, [c]])
res2 = linprog(-np.ones(n), A_ub=A_ub2, b_ub=b_ub2, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
print("constrained LP max sum a =", None if res2.status != 0 else -res2.fun, " B=", 18.04822903027471, " status", res2.status)

json.dump({"theta_lp": float(-res.fun), "c": float(c), "min_sumKt": float(rmin.fun),
           "max_sumKt": float(-rmax.fun), "constrained_lp": float(-res2.fun) if res2.status == 0 else None,
           "Kt": Kt.tolist(), "ty": [list(t) for t in ty]},
          open(HERE + "/r3_theta_lp_test.json", "w"), indent=1)
print("saved r3_theta_lp_test.json")