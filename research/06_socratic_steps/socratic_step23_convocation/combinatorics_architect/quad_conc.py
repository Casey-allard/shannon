import numpy as np, itertools
def load(p): return np.array([list(map(int,l.split())) for l in open(p) if l.strip()],dtype=np.int16)
Vs={4:load('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt'),5:load('/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt')}
def proj(d):
    U=[]
    for v in itertools.product(range(7),repeat=d):
        if all(x==0 for x in v): continue
        if next(x for x in v if x!=0)!=1: continue
        U.append(v)
    return np.array(U,dtype=np.int32)
def maxQ(V,U):
    best=0.0
    for i in range(0,len(U),1024):
        Ub=U[i:i+1024]; mm=len(Ub)
        vals=(Ub @ V.T)%7
        idx=vals + 7*np.arange(mm,dtype=np.int32)[:,None]
        cnt=np.bincount(idx.ravel(),minlength=7*mm).reshape(mm,7).astype(float)
        q=(cnt**2).sum(1)/len(V)**2
        best=max(best,float(q.max()))
    return best
rng=np.random.default_rng(11)
for d in [4,5]:
    V=Vs[d]; U=proj(d)
    q=maxQ(V,U); print('d',d,'witness max Q/k^2 = %.4f'%q,'avg=%.4f'%(( (len(V)**2-len(V))/7+len(V))/len(V)**2))
    for t in range(3):
        idx=rng.choice(7**d,len(V),replace=False)
        Vr=np.array([[(int(x)//7**j)%7 for j in range(d)] for x in idx],dtype=np.int16)
        print('  random',t,'%.4f'%maxQ(Vr,U))
