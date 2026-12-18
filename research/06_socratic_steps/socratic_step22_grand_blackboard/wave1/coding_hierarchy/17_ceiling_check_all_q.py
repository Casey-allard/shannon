"""17_ceiling_check_all_q.py -- check c(q) >= LPmax(q) for random profiles q (would give B(q)>=theta^2).
c(q)=(1-s)/(lambda(q)-s), lambda(q)=min_nu (P^T q)_nu/q_nu; LPmax(q)=max_{a in LP} sum a_t K_t(q).
Also evaluate B(q)=c(q)/Delta(q) and B_sharp(q) over random q.
"""
import numpy as np, json, os, importlib.util
from scipy.optimize import linprog
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
THETA2 = 3.3176672073940954 ** 2
s = 0.3887395330

DD = tlba05.data(2); ty = DD["ty"]; phi = DD["phi"]; i0 = DD["i0"]; em = DD["em"]; n = DD["n"]
Drows = np.array([m for m in range(n) if m != i0], dtype=int)
A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows)); E = np.eye(n)[i0][None, :]; b_eq = np.array([1.0])
bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]

d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
P = np.array(d2["P"]); Dvec = np.array(d2["D"], float); om = d2["om"]
G = None
# load G from the saved cert json? recompute from 16? Instead re-use Gom saved? -- rebuild quickly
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

# precompute vertices of LP for LPmax? just use linprog each q
def LPmax(Kt):
    r = linprog(-Kt, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
    return -r.fun

rng = np.random.default_rng(0)
viol = 0; minratio = 1e9; rows = []
for i in range(400):
    q = rng.dirichlet(np.ones(10) * 0.7)
    S = P.T @ q
    lam = np.min(S / q)
    if lam <= s: continue
    c = (1 - s) / (lam - s)
    Kt = (q @ G) ** 2
    lm = LPmax(Kt)
    ratio = c / lm
    minratio = min(minratio, ratio)
    if c < lm: viol += 1
    rows.append((lam, c, lm, ratio))
print("random q checked:", len(rows), "violations c<LPmax:", viol, " min c/LPmax:", minratio)
print("worst ratios:", sorted([r[3] for r in rows])[:5])
print("lambda range sampled:", min(r[0] for r in rows), max(r[0] for r in rows))
# also grid on simplex (coarse)
bestB = 1e9; 
for t in range(2000):
    q = rng.dirichlet(np.ones(10) * 0.3)
    S = P.T @ q; lam = np.min(S / q)
    if lam <= s: continue
    c = (1 - s) / (lam - s); D = np.sum(q ** 2 / Dvec)
    B = c / D
    if B < bestB: bestB = B
print("best B(q) seen in 2000 dirichlet samples:", bestB, " (theta^2=%.6f)" % THETA2)
json.dump({"violations": viol, "min_c_over_LPmax": float(minratio), "bestB_random": float(bestB)},
          open(HERE + "/r3_ceiling_check_all_q.json", "w"), indent=1)