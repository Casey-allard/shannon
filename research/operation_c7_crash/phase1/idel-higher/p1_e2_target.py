import itertools, math, numpy as np
from scipy.optimize import linprog, minimize
exec(open("p1_face_pen.py").read().split("def rand_face")[0])
def e2v(a):
    T=triples(a); return T[:,0]*T[:,1]+T[:,1]*T[:,2]+T[:,2]*T[:,0]
cons=[{'type':'eq','fun':lambda a: Aeq@a-beq},{'type':'ineq','fun':lambda a: 1+Ahat@a},{'type':'ineq','fun':lambda a: a},{'type':'ineq','fun':lambda a: 1-a}]
rng=np.random.default_rng(11)
best=1e9
for trial in range(20):
    c=rng.normal(size=24)
    res=linprog(c,A_ub=-Ahat,b_ub=np.ones(len(V)),A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*24,method='highs')
    a0=res.x; k=np.round(e2v(a0))
    # try several nearby integer targets
    for delta in (0,):
        kk=k+delta
        f=lambda a: float(np.sum((e2v(a)-kk)**2))
        r=minimize(f,a0,method='SLSQP',constraints=cons,options={'maxiter':2000,'ftol':1e-15})
        if r.fun<best: best=r.fun; print("trial",trial,"resid",r.fun,"k",kk.astype(int).tolist(),"vals",np.round(e2v(r.x),3).tolist(),flush=True)
        if r.fun<1e-8: print("FOUND e2 integral point"); np.save("e2int_point.npy",r.x); raise SystemExit
print("best",best)
