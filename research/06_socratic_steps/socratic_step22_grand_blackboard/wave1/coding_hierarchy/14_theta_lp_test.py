"""14_theta_lp_test.py -- Delsarte-LP (theta) in the 10 orbital types of C7^2; test whether the
certificate's kernel inequality is LP-implied and whether the constrained LP optimum = B.

Orbital types: multiset of |delta| in {0,1,2,3}: 10 types; edge types (1,0),(1,1) -> a=0.
Type-law a: a_0=1, a>=0, X=sum a_t A_t >=0; M=sum a_t.  LP max M = theta(C7^2)=11.0069(?).
Certificate (E=triv, y=.5 e5+.5 e9): K_t = K(diff of type t), c=(1-s)/(lambda-s)=1.692...
Test 1: max/min of sum a_t K_t over the LP feasible set vs c.
Test 2: max sum a_t subject to LP + sum a_t K_t <= c  (should be <= B=18.048; equal?).
"""
import itertools, json
import numpy as np
import cvxpy as cp

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
d = np.load(HERE + "/r3_F_K.npy", allow_pickle=True).item()
K = d["K"]; tv = d["tv"]; q = d["q"]
s = 0.3887395330

X = list(itertools.product(range(7), repeat=2))
N = 49

def typ(diff):
    return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))

types = sorted(set(typ((a, b)) for a in range(7) for b in range(7)), reverse=True)
print("types", types)
tid = {t: i for i, t in enumerate(types)}
T = len(types)
A = np.zeros((T, N, N))
for i, x in enumerate(X):
    for j, y in enumerate(X):
        t = typ(((x[0] - y[0]) % 7, (x[1] - y[1]) % 7))
        A[tid[t], i, j] = 1.0
Nt = A[:, 0, :].sum(1)
print("orbit sizes N_t:", Nt.astype(int).tolist())

# K_t from K matrix
Kt = np.array([K[0, [j for j in range(N) if typ(((X[0][0]-X[j][0])%7, (X[0][1]-X[j][1])%7)) == t][0]] for t in types])
print("K_t:", np.round(Kt, 5).tolist())
c = (1 - s) / (0.75 - s)
print("c=(1-s)/(lambda-s) =", c)
B = 18.04822903027471

# LP: variables a_1..a_9 (a_0=1), a_edge=0, X=sum a_t A_t >=0 (PSD), a>=0; maximize sum a
edge_t = [(1, 0), (1, 1)]
is_edge = np.array([t in edge_t for t in types])
print("edge types idx", np.where(is_edge)[0].tolist())

def solve(cons_extra=None, obj=None):
    a = cp.Variable(T)
    Xa = sum(a[i] * A[i] for i in range(T))
    i0 = tid[(0, 0)]
    cons = [a[i0] == 1, a[is_edge] == 0, a >= 0, Xa >> 0]
    if cons_extra: cons += cons_extra(a)
    o = cp.sum(a) if obj is None else obj(a)
    prob = cp.Problem(cp.Maximize(o), cons)
    prob.solve(solver=cp.CLARABEL)
    return prob.value, a.value

v, av = solve()
print("theta LP (Delsarte) max sum a =", v, " (theta^2 =", 3.3176672073940954**2, ")")
if av is not None: print("  a*:", np.round(av, 4).tolist())

v2, av2 = solve(cons_extra=lambda a: [Kt @ a <= c])
print("max sum a with K-constraint =", v2, " (B=", B, ")")
v3, av3 = solve(obj=lambda a: Kt @ a)
print("max sum a_t K_t over LP feasible =", v3, " vs c =", c)
v4, av4 = solve(obj=lambda a: -(Kt @ a))
print("min sum a_t K_t over LP feasible =", -v4)
# feasible a with sum a = B? check if constrained LP hits exactly B
if av2 is not None: print("  constrained a:", np.round(av2, 4).tolist(), "sumKt", Kt@av2)
json.dump({"theta_lp": float(v), "constrained_lp": float(v2), "max_sumKt": float(v3),
           "min_sumKt": float(-v4), "c": float(c), "B": float(B), "Kt": Kt.tolist()},
          open(HERE + "/r3_theta_lp_test.json", "w"), indent=1)