import numpy as np, itertools, time
def orbit_count(n):
    V=list(itertools.product(range(7),repeat=n))
    def adj(d): return d!=(0,)*n and all(c in (0,1,6) for c in d)
    A=np.array([x for x in V if not adj(x)],dtype=np.int64); m=len(A)
    X=A[:,None,:]; Y=A[None,:,:]; best=None
    for perm in itertools.permutations(range(3)):
        t0=np.zeros((1,1,n),dtype=np.int64); ts=[t0,X,Y]
        u=(ts[perm[1]]-ts[perm[0]])%7; v=(ts[perm[2]]-ts[perm[0]])%7
        c1=u*7+v; c2=((7-u)%7)*7+((7-v)%7)
        cs=np.sort(np.minimum(c1,c2),axis=-1)
        key=np.zeros(cs.shape[:-1],dtype=np.int64)
        for i in range(n): key=key*49+cs[...,i]
        best=key if best is None else np.minimum(best,key)
    return m,len(np.unique(best))
for n in [2,3,4]:
    t0=time.time(); m,c=orbit_count(n); print('n',n,'A',m,'orbit count',c,'time',round(time.time()-t0,1),flush=True)
