import numpy as np, math
from fractions import Fraction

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
def complement(A):
    C=(~A).copy(); np.fill_diagonal(C,False); return C
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
C5=cycle(5); C7=cycle(7); Cb7=complement(C7)
G={'C5':C5,'C7':C7,'Cbar7':Cb7,'P6':path(6),'C9':cycle(9),'Pet':petersen(),'P3':path(3),'C4':cycle(4),'Kbar_2':np.zeros((2,2),bool),'C5_sq':strong(C5,C5),'C7_sq':strong(C7,C7),'C7_x_Cbar7':strong(C7,Cb7)}
for name,A in G.items():
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.round(np.diag(np.linalg.matrix_power(N,4)),9)
    c5=np.round(np.diag(np.linalg.matrix_power(N,5)),9)
    w=c4**3*c5**(-2.23)
    print(f"{name:12s} n={n:2d} c4={sorted(set(c4.round(6)))} c5={sorted(set(c5.round(6)))} w={sorted(set(w.round(10)))}")
