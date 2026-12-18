import itertools, math, numpy as np
from scipy.optimize import linprog, minimize
exec(open("p1_face_pen.py").read().split("def rand_face")[0])
rng=np.random.default_rng(7)
best=1e9; bestx=None
for k in range(2000):
    c=rng.normal(size=24)
    res=linprog(c,A_ub=-Ahat,b_ub=np.ones(len(V)),A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*24,method='highs')
    if not res.success: continue
    a=res.x; T=triples(a)
    e2=T[:,0]*T[:,1]+T[:,1]*T[:,2]+T[:,2]*T[:,0]; e3=T.prod(1)
    f=float(np.sum(np.sin(np.pi*e2)**2)+np.sum(np.sin(np.pi*e3)**2))
    if f<best: best=f; bestx=a.copy()
print("random sample best F(e2,e3)",best)
cons=[{'type':'eq','fun':lambda a: Aeq@a-beq},{'type':'ineq','fun':lambda a: 1+Ahat@a},{'type':'ineq','fun':lambda a: a},{'type':'ineq','fun':lambda a: 1-a}]
F=makeF(('e2','e3'))
r=minimize(F,bestx,method='SLSQP',constraints=cons,options={'maxiter':3000,'ftol':1e-14})
print("SLSQP from best sample:",r.fun,r.success)
print("e2",np.round(triples(r.x)[:,0]*triples(r.x)[:,1]+triples(r.x)[:,1]*triples(r.x)[:,2]+triples(r.x)[:,2]*triples(r.x)[:,0],3))
