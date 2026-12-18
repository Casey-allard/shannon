import numpy as np, itertools
def load(p): return np.array([list(map(int,l.split())) for l in open(p) if l.strip()],dtype=int)
B4=load('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt')
B5=load('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt')
def kernel_basis(u):
    d=len(u); u=list(map(int,u)); p=next(i for i,x in enumerate(u) if x%7)
    # solve x_p = -sum_{j!=p} u_j x_j / u_p
    inv=pow(u[p],-1,7); rows=[]
    for j in range(d):
        if j==p: continue
        v=[0]*d; v[j]=1; v[p]=(-u[j]*inv)%7; rows.append(v)
    return np.array(rows,dtype=int)  # (d-1,d)
def ell_stats(u,V,d):
    M=kernel_basis(u); # rows span ker, shape (d-1,d), coordinates t in Z7^{d-1}: x=t@M
    # enumerate ker: 7^{d-1}
    T=np.array(list(itertools.product(range(7),repeat=d-1)),dtype=int)
    K=(T@M)%7; ksize=len(K)
    # D_ell = K ∩ B (B = {-1,0,1}^d) minus 0
    def boxy(A): return (np.max(np.minimum(A%7,7-A%7),axis=1)<=1)
    D=boxy(K); deg=int(D.sum())-1
    arr=np.zeros(7**(d-1)); arr[D]=1; arr[0]=0
    lam=np.fft.fftn(arr.reshape((7,)*(d-1))).ravel().real
    lmin=lam.min(); lmax=lam.max()
    hoff=ksize*(-lmin)/(deg-lmin)
    # slice size
    occ=np.bincount((V@np.array(u))%7,minlength=7); mx=int(occ.max())
    return dict(ell=list(u), deg=deg, ksize=ksize, lmin=float(lmin), hoff=float(hoff), maxocc=mx, occ=occ.tolist())
print('d4 u=[0,1,6,3]:', ell_stats([0,1,6,3],B4,4))
print('d4 u=[1,1,0,3]:', ell_stats([1,1,0,3],B4,4))
print('d5 u=[1,3,6,6,0]:', ell_stats([1,3,6,6,0],B5,5))
