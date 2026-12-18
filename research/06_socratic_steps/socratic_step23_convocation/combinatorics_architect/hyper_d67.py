import numpy as np, itertools, time
def load(p): return np.array([list(map(int,l.split())) for l in open(p) if l.strip()],dtype=np.int16)
V6=load('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt')
V7=load('/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt')
def indep(V):
    for i in range(0,len(V),256):
        D=np.abs(V[i:i+256,None,:]-V[None,:,:]); D=np.minimum(D,7-D)
        if (D.max(axis=2)<=1).sum() > (min(256,len(V)-i)): return False
    return True
print('indep6',indep(V6),'size',len(V6),'indep7',indep(V7),'size',len(V7))
def proj(d):
    U=[]
    for v in itertools.product(range(7),repeat=d):
        if all(x==0 for x in v): continue
        if next(x for x in v if x!=0)!=1: continue
        U.append(v)
    return np.array(U,dtype=np.int16)
def maxhyp(V,U):
    best=0; bu=None
    n=len(V); m=len(U); ar=np.arange(1,dtype=np.int32)
    for i in range(0,m,1024):
        Ub=U[i:i+1024]; mm=len(Ub)
        vals=(Ub.astype(np.int32) @ V.T.astype(np.int32))%7
        idx=vals + 7*np.arange(mm,dtype=np.int32)[:,None]
        cnt=np.bincount(idx.ravel(),minlength=7*mm).reshape(mm,7)
        j=int(cnt.max(1).argmax())
        if int(cnt[j].max())>best: best=int(cnt[j].max()); bu=Ub[j].tolist()
    return best,bu
t=time.time(); U6=proj(6); print('functionals',len(U6),time.time()-t)
t=time.time(); b6,u6=maxhyp(V6,U6); print('d6 maxhyp',b6,'frac',b6/len(V6),'u',u6,'time',time.time()-t)
t=time.time(); U7=proj(7); print('functionals',len(U7),time.time()-t)
t=time.time(); b7,u7=maxhyp(V7,U7); print('d7 maxhyp',b7,'frac',b7/len(V7),'u',u7,'time',time.time()-t)
