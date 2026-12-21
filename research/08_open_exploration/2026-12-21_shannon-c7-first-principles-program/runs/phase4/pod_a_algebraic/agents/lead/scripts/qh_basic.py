"""Build Q_H (49-vertex quotient Cayley graph on Z7^2), verify basics, compute theta/alpha/spectrum."""
import numpy as np, itertools, json, os, math
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
import cvxpy as cp
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
P=7
B=(1,2,3)
D3=[x for x in itertools.product((6,0,1),repeat=3) if any(x)]
def red(x):
    c=x[0]%7
    return ((x[1]-c*B[1])%7,(x[2]-c*B[2])%7)
S=sorted({red(x) for x in D3}); S0=set(S)|{(0,0)}
print('S size',len(S),'S0 size',len(S0),'S:',S)
V=list(itertools.product(range(7),repeat=2)); n=49
A=np.zeros((n,n),dtype=np.int8)
for i,u in enumerate(V):
    for j,v in enumerate(V):
        if i!=j and ((v[0]-u[0])%7,(v[1]-u[1])%7) in S0: A[i,j]=1
print('edges',int(A.sum()//2),'degrees',sorted(set(A.sum(1).tolist())))
# alpha via MILP
edges=[(i,j) for i in range(n) for j in range(i+1,n) if A[i,j]]
E=np.zeros((len(edges),n))
for r,(i,j) in enumerate(edges): E[r,i]=1; E[r,j]=1
res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(np.zeros(n),np.ones(n)),constraints=LinearConstraint(E,-np.inf,np.ones(len(edges))),options={'mip_rel_gap':0,'time_limit':60})
alpha=int(round(-res.fun)) if res.x is not None else None
wit=[i for i in range(n) if res.x is not None and res.x[i]>0.5]
print('alpha',alpha,'witness',wit,'independent',all(A[i,j]==0 for i in wit for j in wit if i!=j))
# spectrum adjacency
ev=np.linalg.eigvalsh(A.astype(float))
vals,counts=np.unique(np.round(ev,8),return_counts=True)
print('adjacency eigenvalues',list(zip(vals.tolist(),counts.tolist())))
# theta SDP
X=cp.Variable((n,n),symmetric=True)
cons=[X>>0,cp.trace(X)==1]
for i in range(n):
    for j in range(i+1,n):
        if A[i,j]: cons.append(X[i,j]==0)
prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
prob.solve(solver=cp.CLARABEL,tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10)
theta=float(prob.value)
print('theta sdp',theta,'status',prob.status)
# verify exact formula theta^3/7
theta7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print('theta7^3/7',theta7**3/7,'diff',theta7**3/7-theta)
# fractional clique cover = n/omega if vertex-transitive with max clique; compute omega via MILP on complement
Ac=1-A-np.eye(n,dtype=int)
cedges=[(i,j) for i in range(n) for j in range(i+1,n) if Ac[i,j]]
Ec=np.zeros((len(cedges),n))
for r,(i,j) in enumerate(cedges): Ec[r,i]=1; Ec[r,j]=1
res2=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(np.zeros(n),np.ones(n)),constraints=LinearConstraint(Ec,-np.inf,np.ones(len(cedges))),options={'mip_rel_gap':0,'time_limit':60})
omega=int(round(-res2.fun)) if res2.x is not None else None
print('omega',omega,'fractional clique cover n/omega',n/omega if omega else None)
out={'n':n,'edges':int(A.sum()//2),'degree':int(A.sum(1)[0]),'S0_size':len(S0),'S0':[list(x) for x in sorted(S0)],
     'alpha':alpha,'alpha_witness':wit,'omega':omega,'fractional_clique_cover':n/omega if omega else None,
     'theta_sdp':theta,'theta_exact_theta7cubed_over7':theta7**3/7,
     'adj_eigs':[(float(v),int(c)) for v,c in zip(vals,counts)]}
with open(os.path.join(OUT,'qh_basic.json'),'w') as f: json.dump(out,f,indent=1)
np.save(os.path.join(OUT,'QH_adjacency.npy'),A)
print('wrote qh_basic.json')
