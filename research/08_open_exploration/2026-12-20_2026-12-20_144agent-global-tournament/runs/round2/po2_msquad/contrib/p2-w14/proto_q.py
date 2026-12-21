import numpy as np, itertools, math
from fractions import Fraction as F

def cycle(n):
    A=np.zeros((n,n),bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def comp(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def Mt(A,t=F(4,7)):
    n=A.shape[0]; M=[[F(0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            M[i][j]=F(1) if i==j else (t if A[i,j] else F(0))
    return M

def q_float(A,t=4/7):
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float)
    best=np.inf; bestS=None; bestx=None
    # enumerate supports; solve KKT for x>0
    for r in range(1,n+1):
        for S in itertools.combinations(range(n),r):
            S=list(S); MS=M[np.ix_(S,S)]
            try:
                sol=np.linalg.solve(MS,np.ones(r))
            except np.linalg.LinAlgError:
                continue
            den=sol.sum()
            if abs(den)<1e-13: continue
            x=sol/den
            if np.any(x<-1e-10): continue
            x=np.maximum(x,0); x/=x.sum()
            val=float(x@MS@x)
            if val<best: best=val; bestS=S; bestx=x
    return best,bestS,bestx

def q_exact(A,t=F(4,7)):
    n=A.shape[0]; M=Mt(A,t)
    best=None; bestS=None
    for r in range(1,n+1):
        for S in itertools.combinations(range(n),r):
            S=list(S)
            # solve rational linear system M_SS sol = 1
            aug=[[M[i][j] for j in S]+[F(1)] for i in S]
            ok=True; k=len(S)
            for col in range(k):
                piv=None
                for row in range(col,k):
                    if aug[row][col]!=0: piv=row; break
                if piv is None: ok=False; break
                aug[col],aug[piv]=aug[piv],aug[col]
                pv=aug[col][col]
                aug[col]=[v/pv for v in aug[col]]
                for row in range(k):
                    if row!=col and aug[row][col]!=0:
                        fac=aug[row][col]
                        aug[row]=[a-fac*b for a,b in zip(aug[row],aug[col])]
            if not ok: continue
            sol=[aug[i][k] for i in range(k)]
            den=sum(sol)
            if den<=0: continue
            x=[v/den for v in sol]
            if any(v<0 for v in x): continue
            # value = x^T M x = 1/den
            val=F(1)/den
            if best is None or val<best: best=val; bestS=S
    return best,bestS

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb=comp(C7)
    for nm,A in [('C5',C5),('C7',C7),('Cbar7',Cb)]:
        qf,S,x=q_float(A)
        qe,Se=q_exact(A)
        print(nm,'float',qf,S,'exact',qe,float(qe),'phi',1/float(qe),'support',Se)
