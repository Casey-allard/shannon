import itertools, math, numpy as np
from scipy.optimize import linprog
exec(open("p1_face_pen.py").read().split("def rand_face")[0])
# sample feasible points on T-fixed face, compute e2 ranges
rng=np.random.default_rng(0)
E2=[]; E3=[]
for k in range(200):
    c=rng.normal(size=24)
    res=linprog(c,A_ub=-Ahat,b_ub=np.ones(len(V)),A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*24,method='highs')
    if not res.success: continue
    T=triples(res.x)
    E2.append(T[:,0]*T[:,1]+T[:,1]*T[:,2]+T[:,2]*T[:,0])
    E3.append(T.prod(1))
E2=np.array(E2); E3=np.array(E3)
for i in range(8):
    print(i,"e2 range %.3f..%.3f"%(E2[:,i].min(),E2[:,i].max()), " e3 range %.3f..%.3f"%(E3[:,i].min(),E3[:,i].max()))
