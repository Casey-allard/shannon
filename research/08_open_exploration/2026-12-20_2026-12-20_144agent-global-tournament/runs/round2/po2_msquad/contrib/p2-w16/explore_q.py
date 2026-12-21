import numpy as np, math, itertools, sys
np.set_printoptions(precision=6, suppress=True)
t=4/7

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A

def q_support_enum(A,t=4/7):
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float)
    best=(1e9,None,None)
    stations=[]
    for mask in range(1,1<<n):
        S=[i for i in range(n) if mask>>i&1]; k=len(S)
        Ms=M[np.ix_(S,S)]
        # KKT [Ms, -1; 1^T,0] [x;lam]=[0;1]
        K=np.zeros((k+1,k+1)); K[:k,:k]=Ms; K[:k,k]=-1.0; K[k,:k]=1.0
        rhs=np.zeros(k+1); rhs[k]=1.0
        try:
            sol=np.linalg.solve(K,rhs)
        except np.linalg.LinAlgError:
            sol=np.linalg.lstsq(K,rhs,rcond=None)[0]
        x=sol[:k]
        if np.all(x>=-1e-9):
            x=np.maximum(x,0); x=x/x.sum()
            val=float(x@Ms@x)
            # projected Hessian PSD on tangent
            ev=np.linalg.eigvalsh(Ms)
            stations.append((val,tuple(S),x.tolist()))
            if val<best[0]: best=(val,tuple(S),x.tolist())
    stations.sort()
    return best,stations[:10]

for name,A in [("C5",cycle(5)),("C7",cycle(7)),("Cbar7",complement(cycle(7))),("C9",cycle(9)),("C3",cycle(3))]:
    best,top=q_support_enum(A)
    print(name,"q=",best[0],"phi=",1/best[0],"support",best[1],"x",np.round(best[2],8))
    for v,S,x in top[:4]:
        print("   ",round(v,9),"supp",S,"x",np.round(x,6))
