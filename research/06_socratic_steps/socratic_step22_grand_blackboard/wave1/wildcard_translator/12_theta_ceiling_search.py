import numpy as np, os, sys, importlib.util, io, contextlib
from scipy.optimize import linprog, differential_evolution
HERE="/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB="/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec=importlib.util.spec_from_file_location("tlba05", os.path.join(TLB,"a05_grid_idem_cs.py"))
tlba05=importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
THETA=3.3176672073940954; LPTH=THETA**2
DD=tlba05.data(2); ty=DD["ty"]; phi=DD["phi"]; i0=DD["i0"]; em=DD["em"]; n=DD["n"]
spec4=importlib.util.spec_from_file_location("g2", HERE+"/04_n2_graph.py")
buf=io.StringIO()
with contextlib.redirect_stdout(buf):
    g2=importlib.util.module_from_spec(spec4); spec4.loader.exec_module(g2)
GR=g2.GR; XIDX=g2.m.XIDX
om, phiE = g2.get_phi("triv")
phv={w: phiE[w][:,0] for w in om}
rep={}
for a in range(4):
    for b in range(a+1): rep[tuple(sorted((a,b),reverse=True))]=(a,b)
our_of_ty=[]
for tt in ty:
    mult=[0]*tt[0]+[1]*tt[1]+[2]*tt[2]+[3]*tt[3]
    our_of_ty.append(tuple(sorted((mult[0],mult[1]),reverse=True)))
Gom=np.zeros((len(om), n))
for wi,w in enumerate(om):
    for ti in range(n):
        a,b=rep[our_of_ty[ti]]; xi=XIDX[(a,b)]; gi=next(i for i in range(g2.NG) if int(g2.m.PERM[i][0])==xi)
        Gom[wi,ti]=float(np.real(np.vdot(phv[w], GR[w][gi] @ phv[w])))
Dvec=np.array([GR[w][0].shape[0] for w in om],float)
Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
E=np.eye(n)[i0][None,:]
bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))

def lpmax(Kt):
    r=linprog(-Kt,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=np.array([1.0]),bounds=bounds,method="highs")
    return -r.fun

def B(q):
    Kt=(q@Gom)**2
    return lpmax(Kt)/float(np.sum(q**2/Dvec))

# check the three theta^2 profiles
for i in [0,6,9]:
    e=np.zeros(10); e[i]=1
    print("e_%d B=%.6f"%(i,B(e)))
# random sampling
rng=np.random.default_rng(1)
best=1e9
for i in range(20000):
    q=rng.dirichlet(np.ones(10)*0.4)
    v=B(q)
    if v<best: best=v
print("random best", best)
# differential evolution over logits (softmax)
def obj(z):
    z=z-z.max(); q=np.exp(z); q=q/q.sum()
    return B(q)
res=differential_evolution(obj, bounds=[(-6,6)]*10, seed=0, maxiter=60, popsize=15, tol=1e-8, polish=False)
print("DE best", res.fun, "theta2", LPTH)
q=np.exp(res.x-res.x.max()); q=q/q.sum()
print("q", np.round(q,4).tolist())
