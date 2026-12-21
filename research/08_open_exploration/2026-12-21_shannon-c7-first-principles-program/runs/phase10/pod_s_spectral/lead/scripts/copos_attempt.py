import itertools, numpy as np, math, time, cvxpy as cp
P=7; n=2; B=[0,1,2,5,6]
xs=list(itertools.product(range(P),repeat=n)); N=len(xs)
# real character rows: constant, then cos/sin for one representative of nonzero frequency pairs in B^n
freqs=[w for w in itertools.product(B,repeat=n) if any(w)]
seen=set(); rows=[np.ones(N)]
for w in freqs:
    neg=tuple((-a)%P for a in w)
    if w in seen: continue
    seen.add(w); seen.add(neg)
    th=np.array([2*math.pi*((w[0]*x[0]+w[1]*x[1])%P)/P for x in xs])
    rows.append(np.cos(th)); rows.append(np.sin(th))
A=np.array(rows); m=A.shape[0]
print('N',N,'m',m,'rank',np.linalg.matrix_rank(A,tol=1e-9),flush=True)
b=np.zeros(m); b[0]=1.0
c=7**(-4/3)
M=cp.Variable((m,m),symmetric=True); S=cp.Variable((N,N),symmetric=True); Nn=cp.Variable((N,N),symmetric=True)
constraints=[S>>0, Nn>=0, b@M@b == -c, S+Nn == -np.eye(N)-A.T@M@A]
prob=cp.Problem(cp.Minimize(0),constraints)
t=time.time()
with __import__('warnings').catch_warnings():
    __import__('warnings').simplefilter('ignore')
    prob.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,verbose=False)
print('CLARABEL status',prob.status,'sec',round(time.time()-t,1),flush=True)
if prob.status not in ('optimal','optimal_inaccurate'):
    t=time.time(); prob.solve(solver='SCS',max_iters=20000,eps=1e-8,verbose=False); print('SCS status',prob.status,'sec',round(time.time()-t,1),flush=True)
print('status',prob.status)
if M.value is not None:
    print('bMb',b@M.value@b,'target -c',-c)
