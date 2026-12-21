import numpy as np, math
import cvxpy as cp
from scipy.optimize import linprog

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def disjoint_union(A,B):
    n,m=A.shape[0],B.shape[0]; M=np.zeros((n+m,n+m),dtype=bool); M[:n,:n]=A; M[n:,n:]=B; return M
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A
def maximal_cliques(A):
    n=A.shape[0]; nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    out=[]
    def bk(R,P,X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R>>i&1)); return
        ux=P|X; best_u=-1; best_cnt=-1; u=ux
        while u:
            b=u&-u; v=b.bit_length()-1
            cnt=(P&nbr[v]).bit_count()
            if cnt>best_cnt: best_cnt,best_u=cnt,v
            u&=~b
        cand=P&~nbr[best_u] if best_u>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v])
            P&=~b; X|=b; cand&=~b
    bk(0,(1<<n)-1,0)
    return out

def wvec(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.round(np.diag(np.linalg.matrix_power(N,4)),9)
    c5=np.round(np.diag(np.linalg.matrix_power(N,5)),9)
    return (c4**3)*(c5**(-2.23)), c4, c5

def corner_data(A):
    n=A.shape[0]
    cliques=[c for c in maximal_cliques(A) if c]
    mis=[c for c in maximal_cliques(complement(A)) if c]
    w,_,_=wvec(A)
    return cliques,mis,w

def max_b_coord(A,i):
    n=A.shape[0]; cliques,mis,w=corner_data(A); m=len(cliques)
    # vars b(n), alpha(m); maximize b_i
    c=np.zeros(n+m); c[i]=-1.0
    A_ub=[]; b_ub=[]
    rows=[]
    # sum alpha <=1
    row=np.zeros(n+m); row[n:]=1; A_ub.append(row); b_ub.append(1.0)
    # b_v <= w_v * sum_{C∋v} alpha_C -> b_v - w_v sum alpha <=0
    for v in range(n):
        row=np.zeros(n+m); row[v]=1
        for j,C in enumerate(cliques):
            if v in C: row[n+j]-=w[v]
        A_ub.append(row); b_ub.append(0.0)
    # STAB independent sets
    for I in mis:
        row=np.zeros(n+m)
        for v in I: row[v]=1
        A_ub.append(row); b_ub.append(1.0)
    res=linprog(c,A_ub=np.array(A_ub),b_ub=np.array(b_ub),bounds=[(0,None)]*(n+m),method='highs')
    if not res.success: raise RuntimeError(res.message)
    return -res.fun, res.x

def F_value(A,P):
    n=A.shape[0]; cliques,mis,w=corner_data(A); m=len(cliques)
    b=cp.Variable(n,nonneg=True)
    alpha=cp.Variable(m,nonneg=True)
    cons=[cp.sum(alpha)<=1]
    for v in range(n):
        cons.append(b[v] <= w[v]*sum(alpha[j] for j,C in enumerate(cliques) if v in C))
    for I in mis:
        cons.append(sum(b[v] for v in I) <= 1)
    P=np.asarray(P,float)
    mask=P>0
    obj=-cp.sum(cp.multiply(P[mask], cp.log(b[mask])))/math.log(2.0)
    prob=cp.Problem(cp.Minimize(obj),cons)
    prob.solve(solver=cp.CLARABEL,verbose=False)
    if prob.status not in ('optimal','optimal_inaccurate'):
        prob.solve(solver=cp.SCS,verbose=False,eps=1e-10,max_iters=100000)
    return float(prob.value), prob.status

if __name__=='__main__':
    Gs={'K1':np.zeros((1,1),dtype=bool),'K2':np.array([[False,True],[True,False]]),
        'Kbar2':np.zeros((2,2),dtype=bool),'P3':path(3),'C4':cycle(4),'P6':path(6),
        'C5':cycle(5),'C7':cycle(7),'Cbar7':complement(cycle(7)),'C9':cycle(9),'Pet':petersen()}
    for k,A in Gs.items():
        w,_,_=wvec(A)
        mb=[]
        for i in range(A.shape[0]):
            v,x=max_b_coord(A,i); mb.append(v)
        mb=np.array(mb)
        print(f"{k:6s} w={np.round(w,5)} maxb={np.round(mb,6)} F_delta={np.round(-np.log2(mb),6)}")
