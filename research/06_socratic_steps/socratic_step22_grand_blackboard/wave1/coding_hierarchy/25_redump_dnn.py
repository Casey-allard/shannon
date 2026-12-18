"""25_redump_dnn.py -- re-run the joint DNN SDP, save P,N, verify."""
import numpy as np, json, os
import cvxpy as cp
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TH2 = 3.3176672073940954 ** 2
V = np.load(HERE + "/r4_lp_vertices.npy"); G = np.load(HERE + "/r4_G_matrix.npy")
meta = json.load(open(HERE + "/r4_lp_vertices.json")); free = meta["free"]; i0 = meta["i0"]; n = 10
d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]; Dvec = np.array(d2["D"], float); Dinv = np.diag(1.0 / Dvec)
nv = len(V)
def full_a(x):
    a = np.zeros(n); a[i0] = 1.0
    for j, t in enumerate(free): a[t] = x[j]
    return a
As = np.stack([G @ np.diag(full_a(x)) @ G.T for x in V])
lam = cp.Variable(nv, nonneg=True); P = cp.Variable((10, 10), PSD=True); N = cp.Variable((10, 10), nonneg=True)
M = sum(lam[i] * (As[i] - TH2 * Dinv) for i in range(nv))
prob = cp.Problem(cp.Minimize(0), [cp.sum(lam) == 1, M == P + N])
for solver in [cp.CLARABEL, cp.SCS]:
    try:
        prob.solve(solver=solver)
        print("solver", solver, "status", prob.status)
        if prob.status in ("optimal", "optimal_inaccurate"):
            break
    except Exception as e:
        print("exc", e)
if lam.value is not None:
    lv = np.asarray(lam.value).ravel(); Pv = np.asarray(P.value); Nv = np.asarray(N.value)
    print("lam sum", lv.sum(), " support", [(int(i), round(float(lv[i]),5)) for i in range(nv) if lv[i] > 1e-5])
    print("P min eig", np.linalg.eigvalsh((Pv+Pv.T)/2)[0], " N min entry", Nv.min())
    print("max |P+N-M|", np.abs(Pv+Nv-(sum(lv[i]*(As[i]-TH2*Dinv) for i in range(nv)))).max())
    print("P+N-M min eig", np.linalg.eigvalsh(np.asarray(Pv+Nv-(sum(lv[i]*(As[i]-TH2*Dinv) for i in range(nv)))))[0])
    # residual from constraint: check all constraints
    print("max(1-sum lam)-? ", float(np.abs(1-lv.sum())))
    np.save(HERE+"/r4_dnn_P.npy", Pv); np.save(HERE+"/r4_dnn_N.npy", Nv)
    json.dump({"lambda": lv.tolist()}, open(HERE+"/r4_dnn_lambda.json","w"))
    # verify M is PSD+nonneg: P min eig, N min entry already printed
    # direct q^T M q over dirichlet
    Mr = sum(lv[i]*(As[i]-TH2*Dinv) for i in range(nv))
    rng=np.random.default_rng(0); worst=1e9
    for _ in range(20000):
        q=rng.dirichlet(np.ones(10)*0.5); worst=min(worst,float(q@Mr@q))
    print("min q^T M q (dirichlet):", worst)
    json.dump({"status": prob.status, "lambda": lv.tolist(), "P_min_eig": float(np.linalg.eigvalsh((Pv+Pv.T)/2)[0]),
               "N_min": float(Nv.min()), "min_qMq": float(worst)},
              open(HERE+"/r4_dnn_verified.json","w"), indent=1)
else:
    print("NO SOLUTION")