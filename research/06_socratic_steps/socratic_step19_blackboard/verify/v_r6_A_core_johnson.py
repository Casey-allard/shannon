import itertools, json, numpy as np, cvxpy as cp
def theta(adj):
    n=adj.shape[0]; X=cp.Variable((n,n),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i in range(n) for j in range(i+1,n) if adj[i,j]]
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons); p.solve(solver=cp.CLARABEL)
    # dual form: min t s.t. t I - J + sum over non-edges... use Lovasz: theta = min lambda_max(J + Z), Z supported on edges(adj complement? ) 
    Z=cp.Variable((n,n),symmetric=True); t=cp.Variable()
    c2=[Z[i,j]==0 for i in range(n) for j in range(n) if i==j or not adj[i,j]]
    q=cp.Problem(cp.Minimize(t),c2+[t*np.eye(n)-np.ones((n,n))-Z>>0]); q.solve(solver=cp.CLARABEL)
    return p.value, q.value
C=np.zeros((7,7),int)
for i in range(7): C[i,(i+1)%7]=C[(i+1)%7,i]=1
S=np.kron(C+np.eye(7,dtype=int),C+np.eye(7,dtype=int))-np.eye(49,dtype=int)
core=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r6_branchA/core_C7xC7_s1.json'))['core']
th7=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
print("core size",len(core)," theta(core) primal/dual",theta(S[np.ix_(core,core)]), " target theta^2",th7**2)
V=list(itertools.combinations(range(9),3)); n=len(V)
A=np.array([[1 if len(set(a)&set(b))==1 else 0 for b in V] for a in V])
print("J(9,3,1) n",n," theta primal/dual",theta(A)," 147/13=",147/13)
N=np.array([[1 if x in a else 0 for x in range(9)] for a in V])
M=(N@N.T)%2
# F2 rank
R=M.copy()%2; r=0; rows,cols=R.shape
for c in range(cols):
    piv=next((i for i in range(r,rows) if R[i,c]),None)
    if piv is None: continue
    R[[r,piv]]=R[[piv,r]]
    for i in range(rows):
        if i!=r and R[i,c]: R[i]^=R[r]
    r+=1
fit=all(M[i,i]==1 for i in range(n)) and all(M[i,j]==0 for i in range(n) for j in range(n) if i!=j and not A[i,j])
print("F2 fitting ok",fit," F2 rank",r)
