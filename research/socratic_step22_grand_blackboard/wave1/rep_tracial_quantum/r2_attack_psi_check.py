
import numpy as np, math

def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u)
    idx=np.nonzero(u*np.arange(1,len(v)+1)>(css-1))[0][-1]
    th_=(css[idx]-1)/(idx+1); return np.maximum(v-th_,0)

def minq(M):
    N=M.shape[0]; v=np.ones(N)/N; step=0.05
    for it in range(30000):
        g=M@v
        nv=proj_simplex(v-step*g)
        if (nv-v)@(nv-v)<1e-26: v=nv; break
        v=nv
    return v@M@v, v

th=3.3176672073940954
n=7
A=np.zeros((n,n))
for i in range(n): A[i,(i-1)%n]=1; A[i,(i+1)%n]=1
u1=1/(2*math.cos(math.pi/7)); L=np.eye(n)+u1*A
f,v=minq(np.kron(L, np.eye(n)+A)); print('Psi_2,1(C7)=',1/f,'target',7+th,'diff',1/f-(7+th),'support',int(np.sum(v>1e-9)))
fL,vL=minq(L); print('theta=',1/fL,'target',th)
n=5
A5=np.zeros((n,n))
for i in range(n): A5[i,(i-1)%n]=1; A5[i,(i+1)%n]=1
u15=1/(2*math.cos(math.pi/5)); L5=np.eye(n)+u15*A5
f5,v5=minq(np.kron(L5,np.eye(n)+A5)); print('Psi_2,1(C5)=',1/f5,'target 5')
