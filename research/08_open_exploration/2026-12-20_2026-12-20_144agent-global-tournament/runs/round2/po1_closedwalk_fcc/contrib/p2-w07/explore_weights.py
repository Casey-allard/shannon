import numpy as np, math
def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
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
def comp(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def sp(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def W(A):
    n=A.shape[0]; N=A.astype(object)+np.eye(n,dtype=object)
    def matpow(N,k):
        R=np.eye(n,dtype=object); B=N
        while k:
            if k&1: R=R@B
            B=B@B; k//=2
        return R
    c4=np.array([int(matpow(N,4)[i,i]) for i in range(n)])
    c5=np.array([int(matpow(N,5)[i,i]) for i in range(n)])
    return c4,c5,c4**3 / (c5.astype(float)**2.23)
C5,C7=cycle(5),cycle(7)
graphs={'C5':C5,'C7':C7,'Cbar7':comp(C7),'P3':path(3),'C4':cycle(4),'P6':path(6),'C9':cycle(9),'Pet':petersen(),'C5_sq':sp(C5,C5),'C7_sq':sp(C7,C7),'C7xCbar7':sp(C7,comp(C7)),'C5xC7':sp(C5,C7),'Cbar7_sq':sp(comp(C7),comp(C7)),'Cbar7xC7':sp(comp(C7),C7)}
for k,A in graphs.items():
    c4,c5,w=W(A)
    print(f"{k:10s} n={A.shape[0]:2d} c4 uniq={sorted(set(c4.tolist()))[:4]} c5 uniq={sorted(set(c5.tolist()))[:4]} w uniq={sorted(set(np.round(w,6).tolist()))[:6]} min={w.min():.6f} max={w.max():.6f}")
