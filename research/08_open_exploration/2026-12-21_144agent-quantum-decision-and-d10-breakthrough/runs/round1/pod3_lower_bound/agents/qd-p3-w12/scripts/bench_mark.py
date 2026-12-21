import time, numpy as np, json
D=8; Q=7; N=Q**D; SHAPE=(Q,)*D
OFF3=np.stack(np.meshgrid(*([np.arange(-1,2)]*D),indexing='ij'),-1).reshape(-1,D).astype(np.int8)
STRIDES=np.array([Q**(D-1-i) for i in range(D)],dtype=np.int64)
print('OFF3',OFF3.shape, OFF3.nbytes)

def mark(allowed, flat):
    coords=np.array(np.unravel_index(flat, SHAPE),dtype=np.int64)
    nc=(coords[None,:]+OFF3)%Q
    idx=(nc.astype(np.int64)*STRIDES).sum(axis=1)
    allowed[idx]=False
    return idx

allowed=np.ones(N,dtype=bool)
t=time.time(); 
for f in [0, 12345, 999999]:
    mark(allowed,f)
print('3 marks',time.time()-t)
t=time.time()
rng=np.random.default_rng(0)
pts=[]
allowed=np.ones(N,dtype=bool)
scores=rng.random(N,dtype=np.float32)
for f in range(200):
    flat=int(np.argmax(scores*np.where(True,1,1))) if False else 0
# benchmark 200 random marks
for f in rng.integers(0,N,200):
    mark(allowed,int(f))
print('200 marks',time.time()-t)
# Seed diagnostics
seed=[]
for line in open('../../../../../seeds/d8_M12143.txt'):
    s=line.strip()
    if not s or s.startswith('#'): continue
    seed.append([int(x) for x in s.split()])
seed=np.array(seed,dtype=np.int64)
print('seed shape',seed.shape)
# count addable: mark all N[v] for v in seed
allowed=np.ones(N,dtype=bool)
t=time.time()
for p in seed:
    nc=(p[None,:]+OFF3)%Q
    idx=(nc.astype(np.int64)*STRIDES).sum(axis=1)
    allowed[idx]=False
print('mark seed time',time.time()-t,'remaining allowed',int(allowed.sum()))
# also mark only seed points themselves to compute covered count
cover=np.zeros(N,dtype=bool)
for p in seed:
    nc=(p[None,:]+OFF3)%Q
    idx=(nc.astype(np.int64)*STRIDES).sum(axis=1)
    cover[idx]=True
print('covered by seed N[v]',int(cover.sum()),'of',N)
# Fourier spectrum of seed indicator
ind=np.zeros(SHAPE,dtype=np.float32)
flat=(seed*STRIDES).sum(axis=1)
ind.reshape(-1)[flat]=1.0
t=time.time(); F=np.fft.fftn(ind); print('fftn time',time.time()-t)
amp=np.abs(F)
# strongest nontrivial modes
flatamp=amp.ravel(); order=np.argsort(-flatamp)[:20]
print('top modes (k, |F|):')
for o in order[:15]:
    k=np.array(np.unravel_index(o,SHAPE))
    print(tuple(int(x) for x in k), round(float(flatamp[o]),3))
print('F(0)=',F[0,0,0,0,0,0,0,0])
