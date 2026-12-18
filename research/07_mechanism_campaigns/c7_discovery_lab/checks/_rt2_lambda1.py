import numpy as np, math, cvxpy as cp
rows=[l for l in open('/home/callard/shannon/search/upper/c7_cube_33_orbits.txt').read().splitlines() if l.strip() and not l.startswith('#')]
f=rows[0].split(); masks=[int(h,16) for h in f[3:10]]
pts=np.array([(s,b//7,b%7) for s,mk in enumerate(masks) for b in range(49) if (mk>>b)&1])
A=np.zeros((7,7))
for i in range(7): A[i,(i-1)%7]=A[i,(i+1)%7]=1
for i in range(3):
    q=np.bincount(pts[:,i],minlength=7)/33
    Y=cp.Variable((8,8),symmetric=True); x=cp.diag(Y)[1:]
    cons=[Y>>0,Y[0,0]==1,Y[0,1:]==x]
    for a in range(7):
      for b in range(a+1,7):
        if A[a,b]: cons.append(Y[a+1,b+1]==0)
    pos=q>0; p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(q[pos],cp.log(x[pos])))),cons)
    p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10)
    H=float(-(q[pos]*np.log(q[pos])).sum()); print(i,'H',H,'Lam',H+p.value,'status',p.status)
