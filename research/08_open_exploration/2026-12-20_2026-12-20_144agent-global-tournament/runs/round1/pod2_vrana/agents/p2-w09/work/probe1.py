import numpy as np, math, itertools
from scipy.optimize import linprog

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n):
        A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool), B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A
def alpha_exact(A):
    n=A.shape[0]; nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    best=0
    def rec(cand,size):
        nonlocal best
        if size+cand.bit_count()<=best: return
        if not cand:
            best=max(best,size); return
        c=cand
        while c:
            b=c&-c; v=b.bit_length()-1
            rec(cand & ~nbr[v] & ~b, size+1)
            cand &= ~b; c &= ~b
            if size+cand.bit_count()<=best: return
    rec((1<<n)-1,0); return best
def omega(A): return alpha_exact(complement(A))

def theta_sdp(A):
    import cvxpy as cp
    n=A.shape[0]; X=cp.Variable((n,n),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    for i in range(n):
        for j in range(i+1,n):
            if A[i,j]: cons.append(X[i,j]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons); prob.solve(solver=cp.CLARABEL, verbose=False)
    return float(prob.value), prob.status

graphs={
 'K2': np.array([[False,True],[True,False]],dtype=bool),
 'Kbar2': np.zeros((2,2),dtype=bool),
 'P6': path(6),
 'Pbar6': complement(path(6)),
 'C5': cycle(5),
 'C7': cycle(7),
 'Cbar7': complement(cycle(7)),
 'C9': cycle(9),
 'Cbar9': complement(cycle(9)),
 'Pet': petersen(),
 'Petbar': complement(petersen()),
}
for k,A in graphs.items():
    th,st=theta_sdp(A)
    print(f"{k:6s} n={A.shape[0]:2d} alpha={alpha_exact(A)} omega={omega(A)} theta_sdp={th:.12f} status={st}")

# strong products
G5=cycle(5); G7=cycle(7); Gb7=complement(G7)
for name,(A,B) in {'C5sq':(G5,G5),'C7sq':(G7,G7),'C7xCb7':(G7,Gb7),'C5xP6':(G5,path(6))}.items():
    M=strong(A,B); print(name,'n',M.shape[0],'alpha',alpha_exact(M) if M.shape[0]<=30 else '?','omega',omega(M) if M.shape[0]<=30 else '?')
