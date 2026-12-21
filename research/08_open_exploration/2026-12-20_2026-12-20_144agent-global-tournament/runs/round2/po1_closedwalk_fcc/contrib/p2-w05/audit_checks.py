import numpy as np, math
from scipy.optimize import linprog
from fractions import Fraction

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def complement(A):
    C=(~A).copy(); np.fill_diagonal(C,False); return C
def empty(n): return np.zeros((n,n),dtype=bool)
def maximal_cliques(A):
    n=A.shape[0]; nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    out=[]
    def bk(R,P,X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R>>i&1)); return
        ux=P|X; bu=-1; bc=-1; u=ux
        while u:
            b=u&-u; v=b.bit_length()-1; cnt=(P&nbr[v]).bit_count()
            if cnt>bc: bc,bu=cnt,v
            u&=~b
        cand=P&~nbr[bu] if bu>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v]); P&=~b; X|=b; cand&=~b
    bk(0,(1<<n)-1,0); return out

def w04_values(A):
    n=A.shape[0]
    N=A.astype(float)+np.eye(n)
    c4=np.diag(np.linalg.matrix_power(N,4)).round(9)
    c5=np.diag(np.linalg.matrix_power(N,5)).round(9)
    w=c4**3*c5**(-2.23)
    cliques=[c for c in maximal_cliques(A) if c]
    mis=[c for c in maximal_cliques(complement(A)) if c]
    # variables: b (n), lam (len(cliques)), r
    m=len(cliques); nv=n+m+1; ir=n+m
    Arows=[]; brows=[]
    for v in range(n):
        row=np.zeros(nv); row[v]=-1; row[ir]=1  # r - b_v <=0
        Arows.append(row); brows.append(0)
        row=np.zeros(nv); row[v]=1
        for j,C in enumerate(cliques):
            if v in C: row[n+j]-=w[v]
        Arows.append(row); brows.append(0)  # b_v - w_v sum lam <=0
    row=np.zeros(nv); row[n:n+m]=1; Arows.append(row); brows.append(1)
    for I in mis:
        row=np.zeros(nv); row[list(I)]=1; Arows.append(row); brows.append(1)
    c=np.zeros(nv); c[ir]=-1
    res=linprog(c,A_ub=np.array(Arows),b_ub=np.array(brows),bounds=[(0,None)]*n+[(0,None)]*m+[(None,None)],method='highs')
    if not res.success: raise RuntimeError(res.message)
    return float(res.x[ir]), float(1/res.x[ir])

C7=cycle(7); P6=path(6); P3=path(3); C4=cycle(4)
for name,A in [('Kbar_2',empty(2)),('Kbar_3',empty(3)),('P3',P3),('C4',C4),('P6',P6),('C7',C7)]:
    r,phi=w04_values(A)
    print('W04',name,'r',r,'phi',repr(phi))

# MS-QUAD exact q(P6)
def mat_inv_fraction(M):
    n=len(M); aug=[[Fraction(M[i][j]) for j in range(n)]+[Fraction(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        piv=next(k for k in range(i,n) if aug[k][i]!=0)
        aug[i],aug[piv]=aug[piv],aug[i]
        pv=aug[i][i]; aug[i]=[x/pv for x in aug[i]]
        for k in range(n):
            if k!=i and aug[k][i]!=0:
                f=aug[k][i]; aug[k]=[aug[k][j]-f*aug[i][j] for j in range(2*n)]
    return [row[n:] for row in aug]
def ms_q_and_x(A,t=Fraction(4,7)):
    n=A.shape[0]
    M=[[(Fraction(1) if i==j else (t if A[i,j] else Fraction(0))) for j in range(n)] for i in range(n)]
    Minv=mat_inv_fraction(M)
    one=[Fraction(1)]*n
    y=[sum(Minv[i][j]*one[j] for j in range(n)) for i in range(n)]
    S=sum(y)
    x=[yi/S for yi in y]
    q=Fraction(1,1)/S
    return q,x
q,x=ms_q_and_x(path(6))
print('MS q(P6)=',q,'phi=',1/q,'x=',x,'nonnegative',all(xi>=0 for xi in x))
q3,x3=ms_q_and_x(empty(3))
print('MS q(Kbar_3)=',q3,'phi=',1/q3)
print('MS P6>Kbar3?',1/q>3,'excess',1/q-3)
