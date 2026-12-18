"""19_sharp_landscape.py -- B_sharp(q)=D_eff(q)*max_{a in LP}<K(q),a> landscape; e_i and random."""
import numpy as np, json, os, importlib.util
from scipy.optimize import linprog
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
TH2 = 3.3176672073940954 ** 2
DD = tlba05.data(2); ty = DD["ty"]; phi = DD["phi"]; i0 = DD["i0"]; em = DD["em"]; n = DD["n"]
Drows = np.array([m for m in range(n) if m != i0], dtype=int)
A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows)); E = np.eye(n)[i0][None, :]; b_eq = np.array([1.0])
bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
P = np.array(d2["P"]); Dvec = np.array(d2["D"], float); om = d2["om"]

# rebuild G
import io, contextlib
spec4 = importlib.util.spec_from_file_location("m04", HERE + "/04_n2_graph.py")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    g = importlib.util.module_from_spec(spec4); spec4.loader.exec_module(g)
GR = g.GR; XIDX = g.m.XIDX
om2, phiE = g.get_phi("triv")
phv = {w: phiE[w][:, 0] for w in om2}
def typ(diff): return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))
rep = {}
for a in range(4):
    for b in range(a + 1):
        rep[tuple(sorted((a, b), reverse=True))] = (a, b)
our_of_ty = []
for tt in ty:
    mult = [0]*tt[0] + [1]*tt[1] + [2]*tt[2] + [3]*tt[3]
    our_of_ty.append(tuple(sorted((mult[0], mult[1]), reverse=True)))
G = np.zeros((10, n))
for wi, w in enumerate(om):
    for ti in range(n):
        a, b = rep[our_of_ty[ti]]
        xi = XIDX[(a, b)]
        gi = next(i for i in range(g.NG) if int(g.m.PERM[i][0]) == xi)
        G[wi, ti] = float(np.real(np.vdot(phv[w], GR[w][gi] @ phv[w])))

def LPmax(Kt):
    r = linprog(-Kt, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
    return -r.fun

def Bsharp(q):
    Kt = (q @ G) ** 2
    lp = LPmax(Kt)
    D = float(np.sum(q ** 2 / Dvec))
    return lp / D, lp, D

print("e_i B_sharp:")
for i in range(10):
    e = np.zeros(10); e[i] = 1.0
    print(" ", i, om[i], round(Bsharp(e)[0], 6), " lp=", round(Bsharp(e)[1],4), " D=", Bsharp(e)[2])
rng = np.random.default_rng(0)
bs = []
for i in range(200):
    q = rng.dirichlet(np.ones(10) * 0.5)
    bs.append(Bsharp(q)[0])
print("random B_sharp: min %.6f median %.4f max %.4f" % (min(bs), np.median(bs), max(bs)))
print("theta^2=", TH2)
json.dump({"ei": [float(Bsharp(np.eye(10)[i])[0]) for i in range(10)], "rand_min": float(min(bs)),
           "rand_med": float(np.median(bs))},
          open(HERE + "/r3_sharp_landscape.json", "w"), indent=1)