"""10_theta_ceiling_sdp.py -- Round 4: can the theta-ceiling inequality (*) be certified by ONE
LP-feasible inner distribution a?

Scalar C7^2 LP-sharpened moving-subspace bound (coding_hierarchy R3):
  B_sharp(q) = Delta(q)^{-1} * max_{a in Delsarte LP} sum_t a_t K_t(q),
  K_t(q) = (q^T G)_t^2,  G_{omega,t}=g_omega(t) (spherical functions),  Delta=sum q_w^2/D_w.
theta-ceiling inequality (*):  for all q>=0:  max_{a in LP} q^T G diag(a) G^T q >= theta^2 q^T diag(1/D) q.
A sufficient (q-independent witness) condition: exists a in LP with G diag(a) G^T >= theta^2 diag(1/D).
This script solves that SDP (CVXPY/CLARABEL) and also computes the best possible margin
max_{a in LP} lambda_min(G diag(a) G^T - theta^2 diag(1/D)).
"""
import numpy as np, os, importlib.util, io, contextlib
from scipy.optimize import linprog
import cvxpy as cp

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
THETA = 3.3176672073940954; LPTH = THETA ** 2

DD = tlba05.data(2); ty = DD["ty"]; phi = DD["phi"]; i0 = DD["i0"]; em = DD["em"]; n = DD["n"]
spec4 = importlib.util.spec_from_file_location("g2", HERE + "/04_n2_graph.py")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    g2 = importlib.util.module_from_spec(spec4); spec4.loader.exec_module(g2)
GR = g2.GR; XIDX = g2.m.XIDX
om, phiE = g2.get_phi("triv")
phv = {w: phiE[w][:, 0] for w in om}
rep = {}
for a in range(4):
    for b in range(a + 1): rep[tuple(sorted((a, b), reverse=True))] = (a, b)
our_of_ty = []
for tt in ty:
    mult = [0] * tt[0] + [1] * tt[1] + [2] * tt[2] + [3] * tt[3]
    our_of_ty.append(tuple(sorted((mult[0], mult[1]), reverse=True)))
Gom = np.zeros((len(om), n))
for wi, w in enumerate(om):
    for ti in range(n):
        a, b = rep[our_of_ty[ti]]; xi = XIDX[(a, b)]
        gi = next(i for i in range(g2.NG) if int(g2.m.PERM[i][0]) == xi)
        Gom[wi, ti] = float(np.real(np.vdot(phv[w], GR[w][gi] @ phv[w])))
Dvec = np.array([GR[w][0].shape[0] for w in om], float)

Drows = np.array([m for m in range(n) if m != i0], dtype=int)
E = np.eye(n)[i0][None, :]
bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
res = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=np.array([1.0]), bounds=bounds, method="highs")
print("Delsarte LP", -res.fun, "theta^2", LPTH)
a_star = res.x
Pstar = Gom @ np.diag(a_star) @ Gom.T - LPTH * np.diag(1.0 / Dvec)
print("eig_min P(a*) =", np.linalg.eigvalsh(Pstar)[0])

a = cp.Variable(n)
cons = [a >= 0, a[i0] == 1, phi[Drows] @ a >= 0]
for i in range(n):
    if em[i]: cons.append(a[i] == 0)
P = Gom @ cp.diag(a) @ Gom.T - LPTH * np.diag(1.0 / Dvec)
pr = cp.Problem(cp.Minimize(0), cons + [P >> 0]); pr.solve(solver="CLARABEL")
print("PSD feasibility (single LP-feasible a):", pr.status)
t = cp.Variable()
pr2 = cp.Problem(cp.Maximize(t), cons + [P >> t * np.eye(n)]); pr2.solve(solver="CLARABEL")
print("max_a lambda_min =", t.value, " status", pr2.status)
