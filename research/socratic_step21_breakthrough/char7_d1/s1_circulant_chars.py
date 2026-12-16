import numpy as np, itertools, time, sys
rng = np.random.default_rng(0)
q=7
# vertices Z7^3, index = i*49+j*7+k
verts = np.array(list(itertools.product(range(q), repeat=3)), dtype=np.int64)
# difference classes B\{0} (non-neighbours in C7bar^{*3}): d in {-1,0,1}^3 \ {0}
B = [np.array(b) for b in itertools.product([-1,0,1], repeat=3)]
BAD = np.array([b for b in B if not np.all(b==0)], dtype=np.int64)  # 26 forbidden differences
# index lookup
idx = np.ravel_multi_index(verts.T, (q,q,q))
def circ_matrix(f):
    # M[x,y] = f(x-y)
    d = (verts[:,None,:]-verts[None,:,:]) % q
    return f[idx[np.ravel_multi_index(d.reshape(-1,3).T, (q,q,q))]].reshape(q**3,q**3)
def rank_mod_p(M,p):
    A = (M % p).astype(np.int64).copy()
    n = A.shape[0]; r=0
    for c in range(n):
        piv = np.nonzero(A[r:,c])[0]
        if len(piv)==0: continue
        i = r + piv[0]
        if i != r: A[[r,i]] = A[[i,r]]
        inv = pow(int(A[r,c]), p-2, p)
        A[r] = (A[r]*inv) % p
        col = A[:,c].copy(); col[r]=0
        nz = np.nonzero(col)[0]
        if len(nz): A[nz] = (A[nz] - col[nz,None]*A[r][None,:]) % p
        r += 1
        if r==n: break
    return r
# allowed support: d notin BAD and d != 0  (plus d=0)
# generate f: random over allowed positions, f[0]=1
allowed = np.ones(q**3, dtype=bool)
for b in BAD:
    allowed[np.ravel_multi_index(tuple(b % q), (q,q,q))] = False
print('allowed count', allowed.sum())
rands = []
for t in range(12):
    f = np.zeros(q**3, dtype=np.int64)
    f[allowed] = rng.integers(0,q,size=allowed.sum())
    f[0] = 1
    M = circ_matrix(f)
    rk = rank_mod_p(M, 7)
    rands.append(rk)
    print('rand F7 circulant rank', rk, flush=True)
print('ranks', rands)