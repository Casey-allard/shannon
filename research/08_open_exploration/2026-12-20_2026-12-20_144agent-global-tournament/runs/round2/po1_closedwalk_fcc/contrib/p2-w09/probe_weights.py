import numpy as np, math, sys
sys.path.insert(0,'runs/round2/pod2_vrana')
from scipy.optimize import linprog

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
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
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def disjoint_union(A,B):
    n,m=A.shape[0],B.shape[0]; M=np.zeros((n+m,n+m),dtype=bool); M[:n,:n]=A; M[n:,n:]=B; return M
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M

def wvec(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.round(np.diag(np.linalg.matrix_power(N,4)),9)
    c5=np.round(np.diag(np.linalg.matrix_power(N,5)),9)
    return (c4**3)*(c5**(-2.23)), c4, c5

Gs={'K1':np.zeros((1,1),dtype=bool),'K2':np.array([[False,True],[True,False]]),'Kbar2':np.zeros((2,2),dtype=bool),
    'P3':path(3),'C4':cycle(4),'P6':path(6),'C5':cycle(5),'C7':cycle(7),'Cbar7':complement(cycle(7)),'C9':cycle(9),'Pet':petersen()}
for k,A in Gs.items():
    w,c4,c5=wvec(A)
    print(f"{k:6s} n={A.shape[0]:2d} w={np.round(w,6)} minw={w.min():.6f} maxw={w.max():.6f}")

# K_m weights
for m in [2,3,4,5,6,7]:
    K=np.ones((m,m),dtype=bool); np.fill_diagonal(K,False)
    w,c4,c5=wvec(K)[0],None,None
    print('K',m,'w',w[0],'c4',c4,'c5',c5)
