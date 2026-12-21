import sys, time, itertools, random, collections, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

def setup(points, d):
    pairs, hist = C.private_pairs_census(points, d)
    R=[r for r,q in pairs]; Q=[q for r,q in pairs]; n=len(Q)
    def conf(a,b): return all(min((a[i]-b[i])%7,(b[i]-a[i])%7)<=1 for i in range(d))
    adj=[set() for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if conf(Q[i],Q[j]): adj[i].add(j); adj[j].add(i)
    N=7**d
    pow7=np.array([7**i for i in range(d)],dtype=np.int64)
    def idx(p): return sum(p[i]*pow7[i] for i in range(d))
    offs=np.array(list(itertools.product((-1,0,1),repeat=d)),dtype=np.int64)
    def neigh_flat(p):
        q=(np.array(p,dtype=np.int64)[None,:]+offs)%7
        return (q*pow7[None,:]).sum(axis=1).astype(np.int64)
    Nr=[neigh_flat(r) for r in R]; Nq=[neigh_flat(q) for q in Q]
    Iflat=np.zeros(N,dtype=np.float64); Iflat[[idx(p) for p in points]]=1.0
    F=np.fft.rfftn(Iflat.reshape((7,)*d))
    return dict(pairs=pairs,R=R,Q=Q,adj=adj,N=N,Nr=Nr,Nq=Nq,F=F,Iflat=Iflat,points=points,d=d,centres=[idx(r) for r in R])

def min_overlap(S, st, G):
    """S selected pair indices; st orientation bits (1 => q in PH, r in PV)."""
    d=G['d']; N=G['N']
    idsPH=[]; idsPV=[]
    for i,orient in zip(S,st):
        if orient==0:
            idsPH.append(G['Nr'][i]); idsPV.append(G['Nq'][i])
        else:
            idsPH.append(G['Nq'][i]); idsPV.append(G['Nr'][i])
    mPH=np.zeros(N,dtype=bool); mPV=np.zeros(N,dtype=bool)
    mPH[np.concatenate(idsPH)]=True; mPV[np.concatenate(idsPV)]=True
    Z=mPH&mPV
    Gz=np.fft.rfftn(Z.astype(np.float64).reshape((7,)*d))
    corr=np.fft.irfftn(np.conj(G['F'])*Gz, s=(7,)*d, axes=tuple(range(d)))
    corr=np.rint(corr).astype(np.int64)
    return int(corr.min()), int(np.argmin(corr)), int(Z.sum())

def bipartition(S, adj):
    col={}
    for s in S:
        if s in col: continue
        col[s]=0; stack=[s]
        while stack:
            u=stack.pop()
            for v in adj[u]:
                if v not in S: continue
                if v in col:
                    if col[v]==col[u]: return None
                else:
                    col[v]=1-col[u]; stack.append(v)
    return [col[i] for i in S]

if __name__=='__main__':
    d=int(sys.argv[1]) if len(sys.argv)>1 else 6
    _,pts=C.read_witness_json(C.SEEDS/'d6_M1120.json')
    t0=time.time(); G=setup(pts,d); print('setup',time.time()-t0,'pairs',len(G['pairs']),'edges',sum(map(len,G['adj']))//2)
    rng=random.Random(12345)
    # group by centre to avoid sharing centre
    byc=collections.defaultdict(list)
    for i,r in enumerate(G['R']): byc[r].append(i)
    centres=list(byc.values())
    for t in [4,8,12,16,24]:
        best=(-10**9,None); t0=time.time(); ne=0
        for it in range(100):
            # sample t distinct centres then one pair per centre
            cs=rng.sample(centres,t)
            S=[rng.choice(c) for c in cs]
            st=bipartition(S,G['adj'])
            if st is None: continue
            ov,shift,zsz=min_overlap(S,st,G); ne+=1
            score=t-ov
            if score>best[0]: best=(score,(t,ov,zsz,shift,S,st))
        dt=time.time()-t0
        print(f't={t} evals={ne} time={dt:.2f}s per={dt/max(ne,1)*1000:.1f}ms best gain_score={best[0]} detail={best[1][:5] if best[1] else None}')
