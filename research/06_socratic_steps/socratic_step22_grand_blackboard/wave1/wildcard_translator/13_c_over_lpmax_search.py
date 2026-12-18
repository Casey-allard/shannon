import numpy as np, json, os, importlib.util
from scipy.optimize import linprog, minimize
H="/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB="/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec=importlib.util.spec_from_file_location("tlba05", os.path.join(TLB,"a05_grid_idem_cs.py"))
t=importlib.util.module_from_spec(spec); spec.loader.exec_module(t)
DD=t.data(2); phi=DD["phi"]; i0=DD["i0"]; em=DD["em"]; n=DD["n"]
Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
E=np.eye(n)[i0][None,:]; b_eq=np.array([1.0]); bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
G=np.load(H+"/r4_G_matrix.npy")
d2=json.load(open(H+"/n2_graph_results.json"))["triv"]; P=np.array(d2["P"]); D=np.array(d2["D"],float)
s=0.3887395330
def LPmax(q):
    K=(q@G)**2
    r=linprog(-K,A_ub=-phi[Drows],b_ub=np.zeros(len(Drows)),A_eq=E,b_eq=b_eq,bounds=bounds,method="highs")
    return -r.fun
def ratios(q):
    q=np.maximum(q,0); q=q/q.sum()
    if np.any(q<=0): q=q+1e-15; q=q/q.sum()
    lam=np.min((P.T@q)/q)
    if lam<=s: return None
    c=(1-s)/(lam-s)
    return c/LPmax(q), c, LPmax(q)
rng=np.random.default_rng(3)
best=(1e9,None)
for i in range(3000):
    q=rng.dirichlet(np.ones(10)*0.5)
    r=ratios(q)
    if r is None: continue
    if r[0]<best[0]: best=(r[0],q.copy(),r)
print("random dirichlet min c/LPmax:",best[0], "c,LP", best[2][1:])
q0=np.zeros(10); q0[5]=0.5; q0[9]=0.5
print("at q=half e5+half e9:",ratios(q0))
# local optimization in logits
def obj(z):
    q=np.exp(z-z.max()); q=q/q.sum()
    r=ratios(q)
    if r is None: return 1e6
    return r[0]
bestv=best[0]; bz=None
for trial in range(30):
    z0=rng.normal(0,2,10) if trial else np.log(q0+1e-12)
    rr=minimize(obj,z0,method="Nelder-Mead",options={"maxiter":2000,"xatol":1e-10,"fatol":1e-12})
    if rr.fun<bestv: bestv=rr.fun; bz=rr.x; print("improved",bestv)
print("NM min ratio:",bestv)
if bz is not None:
    q=np.exp(bz-bz.max()); q=q/q.sum(); print("q",np.round(q,5).tolist(), ratios(q))
