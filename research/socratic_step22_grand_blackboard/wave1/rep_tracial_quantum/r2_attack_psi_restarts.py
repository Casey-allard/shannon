
import numpy as np, math
np.set_printoptions(precision=6,suppress=True)

def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u)
    idx=np.nonzero(u*np.arange(1,len(v)+1)>(css-1))[0][-1]
    t=(css[idx]-1)/(idx+1); return np.maximum(v-t,0)

def pgd(M, v, step=0.02, iters=50000):
    for it in range(iters):
        nv=proj_simplex(v-step*(M@v))
        if (nv-v)@(nv-v)<1e-28: v=nv; break
        v=nv
    return v@M@v, v

n=7
A=np.zeros((n,n))
for i in range(n): A[i,(i-1)%n]=1; A[i,(i+1)%n]=1
u1=1/(2*math.cos(math.pi/7)); L=np.eye(n)+u1*A
M=np.kron(L, np.eye(n)+A)
print('eig(M) min max:', np.linalg.eigvalsh(M)[[0,-1]])
rng=np.random.default_rng(0)
best=(1e9,None)
for t in range(60):
    v=rng.dirichlet(np.ones(49))
    f,vv=pgd(M,v)
    if f<best[0]: best=(f,vv)
print('best random-restart energy',best[0],'Psi=',1/best[0],'root', (1/best[0])**0.5,'support',np.sum(best[1]>1e-8))
print('their 10.3177 => energy',1/10.317667207394095)
# also evaluate energy at their claimed value target; try find even lower via local search in support
v=best[1].copy()
# try targeted: start from uniform and FW-ish
for t in range(20):
    v=rng.dirichlet(np.ones(49)*0.2)
    f,vv=pgd(M,v,0.05)
    if f<best[0]: best=(f,vv)
print('after more restarts best',best[0],1/best[0])
# check whether starting from a support-12 guess can reach 0.0969: use their reported support? not known
