"""15_sharp_bound_opt.py -- sharpen: B_sharp(q) = Delta(q) * max_{a in Delsarte LP} sum_t a_t K_t(q).

K_t(q) = (sum_omega q_omega g_omega(t))^2 ; g_omega(t) = <phi_omega, rho_omega(delta) phi_omega>.
Valid for any q (from proof): for actual code inner dist a: N <= Delta(q) sum a_t K_t(q)/d_E.
Since a is LP-feasible: N <= Delta(q) * LPmax(K(q)).  Optimise over q; compare to theta^2=11.006916.
"""
import numpy as np, json, os, sys, itertools, importlib.util
from scipy.optimize import linprog, minimize

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
THETA = 3.3176672073940954; LPTH = THETA ** 2

DD = tlba05.data(2)
ty = DD["ty"]; phi = DD["phi"]; i0 = DD["i0"]; em = DD["em"]; n = DD["n"]
Drows = np.array([m for m in range(n) if m != i0], dtype=int)
A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows)); E = np.eye(n)[i0][None, :]; b_eq = np.array([1.0])
bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
res = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
print("LP value", -res.fun, "theta^2", LPTH)
a_star = res.x

# ---- g_omega(t) -------------------------------------------------------------
import importlib.util as iu
spec4 = iu.spec_from_file_location("m04", HERE + "/04_n2_graph.py")
import io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    g = iu.module_from_spec(spec4); spec4.loader.exec_module(g)
GR = g.GR; GNAMES = g.GNAMES; X = g.m.X; XIDX = g.m.XIDX
om, phiE = g.get_phi("triv")
phv = {w: phiE[w][:, 0] for w in om}
# map: our difference types (a,b multiset |d|) <-> their ty index
def typ(diff): return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))
our_types = [(3,3),(3,2),(3,1),(3,0),(2,2),(2,1),(2,0),(1,1),(1,0),(0,0)]
# representative difference for each our type
rep = {}
for a in range(4):
    for b in range(a+1):
        rep[tuple(sorted((a,b), reverse=True))] = (a,b)
# build mapping their ty index -> our type
our_of_ty = []
for tt in ty:
    mult = [0]*tt[0] + [1]*tt[1] + [2]*tt[2] + [3]*tt[3]
    our_of_ty.append(tuple(sorted((mult[0], mult[1]), reverse=True)))
# g_omega(t)
Gom = np.zeros((len(om), n))
for wi, w in enumerate(om):
    for ti in range(n):
        t = our_of_ty[ti]; a, b = rep[t]
        d = (a, b)   # difference vector (a,b) has abs values a,b
        # find g in G mapping 0 -> d
        xi = XIDX[d]; gi = next(i for i in range(g.NG) if int(g.m.PERM[i][0]) == xi)
        Gom[wi, ti] = float(np.real(np.vdot(phv[w], GR[w][gi] @ phv[w])))
print("Gom sample rows:", np.round(Gom[:3], 3))

Dvec = np.array([GR[w][0].shape[0] for w in om], float)

def Kt_of_q(q):
    return (q @ Gom) ** 2

def lpmax(Kt):
    r = linprog(-Kt, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
    return -r.fun

# sanity: q = .5 at indices 5 and 9 (om order)
q0 = np.zeros(10); q0[5] = 0.5; q0[9] = 0.5
Kt0 = Kt_of_q(q0)
D0 = float(np.sum(q0 ** 2 / Dvec))
print("sanity q0: Delta", D0, "LPmax", lpmax(Kt0), "B_sharp", lpmax(Kt0)/D0, "(expect 13.043)")

def obj(z):
    q = np.exp(np.clip(z - z.max(), -50, 0)); q = q / q.sum()
    Kt = Kt_of_q(q)
    lp = lpmax(Kt)
    D = float(np.sum(q ** 2 / Dvec))
    return lp / D

rng = np.random.default_rng(0)
best = (1e9, None)
# try starting points: q0, uniform, random
starts = [np.log(np.maximum(q0, 1e-12)), np.zeros(10)]
for i in range(20):
    starts.append(rng.normal(0, 1.5, 10))
for z0 in starts:
    rr = minimize(obj, z0, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-9, "fatol": 1e-10})
    if rr.fun < best[0]: best = (rr.fun, rr.x, )
print("best B_sharp =", best[0])
z = best[1]; q = np.exp(z - z.max()); q = q / q.sum()
print("q*:", np.round(q, 4).tolist())
print("LPmax at q*:", lpmax(Kt_of_q(q)), "Delta:", float(np.sum(q**2/Dvec)))
print("compare LP theta^2:", LPTH)

# also: is there q with B_sharp < LP? use random sampling too
br = 1e9
for i in range(2000):
    q = rng.dirichlet(np.ones(10) * 0.5)
    v = obj(np.log(np.maximum(q, 1e-15)))
    if v < br: br = v
print("random-dirichlet best:", br)
json.dump({"best_B_sharp": float(best[0]), "q": q.tolist(), "LP": float(LPTH),
           "random_best": float(br)}, open(HERE + "/r3_sharp_bound_opt.json", "w"), indent=1)