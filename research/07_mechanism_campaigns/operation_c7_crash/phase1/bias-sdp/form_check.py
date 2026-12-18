import numpy as np, cvxpy as cp, time, json, itertools

def conf(a,b,n):
    for k in range(n):
        d=(a//(7**k))%7-(b//(7**k))%7
        d%=7
        if not (d==0 or d==1 or d==6): return False
    return True

def adj(n):
    N=7**n; A=np.zeros((N,N),dtype=bool)
    for i in range(N):
        for j in range(N):
            if i!=j and conf(i,j,n): A[i,j]=True
    return A

n=2; N=7**n; A=adj(n)
edges=np.argwhere(np.triu(A,1))
print('N',N,'edges',len(edges))

def solve(form):
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0]
    for i,j in edges: cons.append(X[i,j]==0)
    if form=='tr1':
        cons.append(cp.trace(X)==1); obj=cp.sum(X)
    elif form=='diag1':
        cons.append(cp.diag(X)==1); obj=cp.sum(X)
    elif form=='body':
        cons.append(cp.diag(X)<=1); obj=cp.sum(cp.diag(X))
    p=cp.Problem(cp.Maximize(obj),cons)
    t=time.time(); p.solve(solver='CLARABEL', tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
    ev=np.linalg.eigvalsh(X.value)
    return p.value, X.value, ev, time.time()-t

res={}
for form in ['tr1','diag1','body']:
    v,X,ev,tt=solve(form)
    d=np.diag(X) if form!='diag1' else np.ones(N)
    res[form]=v
    print(form,'val %.9f'%v,'time %.2f'%tt,'rank',(ev>1e-6).sum(),'minev %.2e'%ev.min(),'diag sum %.6f'%d.sum(), 'diag range',d.min(),d.max())

# bias of diagonals of tr1 optimum
w=np.exp(2j*np.pi/7)
def Fmat(N,n):
    return np.array([[w**((a*(i//7)+b*(i%7))%7) for i in range(N)] for a in range(7) for b in range(7)]) if n==2 else None
F=Fmat(N,2)
def bias(p):
    z=F@p
    return np.abs(z[1:]).max()/p.sum()
print(res)
with open('form_check.json','w') as f: json.dump({k:float(v) for k,v in res.items()},f)