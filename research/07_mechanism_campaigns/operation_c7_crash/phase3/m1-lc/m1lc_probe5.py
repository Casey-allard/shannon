import numpy as np, itertools, math

def kronpow(M,n):
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,M)
    return R

def best_by_supports(W, n, tol=1e-12):
    # enumerate all nonempty supports on 2^n etc (only for small state count <= 16 or so)
    N=W.shape[0]**n
    WW=np.array([[1.0]])
    for _ in range(n): WW=np.kron(WW,W)
    best=None; bs=None
    for mask in range(1,1<<N):
        S=[i for i in range(N) if mask>>i&1]
        WS=WW[np.ix_(S,S)]
        try:
            u=np.linalg.solve(WS,np.ones(len(S)))
        except np.linalg.LinAlgError:
            continue
        ss=u.sum()
        if ss<=0: continue
        m=1/ss
        p=m*u
        if p.min() < -1e-10: continue
        Wp=WW[:,S]@p
        if Wp.min() < m-1e-9: continue
        if best is None or m<best-1e-13: best=m; bs=S
    return best,bs

print("K2 (single edge) W=[[1,s],[s,1]]:")
for s in [0.1,0.3,0.5,0.7,0.9,1.0]:
    W=np.array([[1.0,s],[s,1.0]])
    m=[]
    for n in [1,2,3]:
        b,bs=best_by_supports(W,n)
        m.append(b)
    print('s=%.2f m1=%.8f m2=%.8f m3=%.8f m1*m2=%.8f ratio=%.8f'%(s,m[0],m[1],m[2],m[0]*m[1],m[2]/(m[0]*m[1])))

print()
print("Complete graph K3 (W=I+sA = (1-s)I+sJ), n=1,2 (3^2=9 states, enumerate supports 512):")
for s in [0.1,0.3,0.5,0.7,0.9,1.0]:
    W=np.array([[1,s,s],[s,1,s],[s,s,1]],float)
    m1,bs1=best_by_supports(W,1); m2,bs2=best_by_supports(W,2)
    print('s=%.2f m1=%.8f m2=%.8f m1^2=%.8f ratio=%.8f'%(s,m1,m2,m1*m1,m2/(m1*m1)))

print()
print("Path P3 (3 states), n=1,2 :")
A=np.array([[0,1,0],[1,0,1],[0,1,0]],float)
for s in [0.1,0.3,0.5,0.7,0.9,1.0]:
    W=np.eye(3)+s*A
    m1,bs1=best_by_supports(W,1); m2,bs2=best_by_supports(W,2)
    print('s=%.2f m1=%.8f m2=%.8f m1^2=%.8f ratio=%.8f'%(s,m1,m2,m1*m1,m2/(m1*m1)))
