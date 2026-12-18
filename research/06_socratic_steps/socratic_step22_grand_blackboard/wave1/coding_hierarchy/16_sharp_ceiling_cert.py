"""16_sharp_ceiling_cert.py -- can an explicit LP-feasible a certify B_sharp(q) >= theta^2 for all q?
B_sharp(q)=max_{a in LP} sum_t a_t K_t(q)/Delta(q); K_t(q)=(sum_w q_w g_w(t))^2.
Check: is there a in LP with <K(q),a> >= theta^2 * sum_w q_w^2/D_w for all q?
i.e. A = G diag(a) G^T  vs  theta^2 diag(1/D).
Test with the LP-optimal a* (from linprog max sum a).
"""
import numpy as np, json, os, importlib.util
from scipy.optimize import linprog

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
THETA2 = 3.3176672073940954 ** 2

DD = tlba05.data(2); ty = DD["ty"]; phi = DD["phi"]; i0 = DD["i0"]; em = DD["em"]; n = DD["n"]
Drows = np.array([m for m in range(n) if m != i0], dtype=int)
A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows)); E = np.eye(n)[i0][None, :]; b_eq = np.array([1.0])
bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
res = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
a_star = res.x
print("a*:", np.round(a_star, 4).tolist(), "sum", a_star.sum())

# rebuild G (10 om x 10 ty) as before
import io, contextlib
spec4 = importlib.util.spec_from_file_location("m04", HERE + "/04_n2_graph.py")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    g = importlib.util.module_from_spec(spec4); spec4.loader.exec_module(g)
GR = g.GR; XIDX = g.m.XIDX
om, phiE = g.get_phi("triv")
phv = {w: phiE[w][:, 0] for w in om}
def typ(diff): return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))
rep = {}
for a in range(4):
    for b in range(a + 1):
        rep[tuple(sorted((a, b), reverse=True))] = (a, b)
our_of_ty = []
for tt in ty:
    mult = [0]*tt[0] + [1]*tt[1] + [2]*tt[2] + [3]*tt[3]
    our_of_ty.append(tuple(sorted((mult[0], mult[1]), reverse=True)))
G = np.zeros((len(om), n))
for wi, w in enumerate(om):
    for ti in range(n):
        a, b = rep[our_of_ty[ti]]
        xi = XIDX[(a, b)]
        gi = next(i for i in range(g.NG) if int(g.m.PERM[i][0]) == xi)
        G[wi, ti] = float(np.real(np.vdot(phv[w], GR[w][gi] @ phv[w])))
Dvec = np.array([GR[w][0].shape[0] for w in om], float)

# A = G diag(a*) G^T ; generalised eigenvalue vs theta^2 diag(1/D)
A = G @ np.diag(a_star) @ G.T
Mmat = THETA2 * np.diag(1.0 / Dvec)
import scipy.linalg as sla
w = sla.eigh(A, Mmat, eigvals_only=True)
print("generalized eigvals (should be >=1 for certificate): min", w.min(), " max", w.max())
print("eigs:", np.round(w, 4).tolist())
print("is PSD (A - theta^2 diag(1/D))?", w.min() >= -1e-9)

# Try optimising a over LP for best margin: max_a min_q <K,a>/Delta  (min over q of quadratic?)
# cheaper check: use candidate a=a* only.  Also test several LP-feasible a (vertices from random objectives).
best_margin = -1e9
for trial in range(30):
    rng = np.random.default_rng(trial)
    c = rng.normal(size=n); c[i0] = 0
    r = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
    if not r.success: continue
    a = r.x
    Aa = G @ np.diag(a) @ G.T
    ev = sla.eigh(Aa, Mmat, eigvals_only=True).min()
    if ev > best_margin: best_margin = ev; besta = a.copy()
print("best margin over 30 LP vertices:", best_margin, " a=", np.round(besta,4).tolist())

json.dump({"a_star": a_star.tolist(), "gen_eigs_star": w.tolist(), "best_margin": float(best_margin),
           "besta": besta.tolist()}, open(HERE + "/r3_sharp_ceiling_cert.json", "w"), indent=1)