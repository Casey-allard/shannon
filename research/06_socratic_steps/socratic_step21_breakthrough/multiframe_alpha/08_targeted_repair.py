#!/usr/bin/env python3
"""Targeted one-step repair from known 367-sets: force-insert each V6 vertex, repair by greedy fill + (1,2)-swaps."""
import numpy as np, json, random, sys
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
A=np.load(R+'/results/adj_K6.npy'); n=A.shape[0]
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64)
code={tuple(r):i for i,r in enumerate(P.tolist())}
U5=np.loadtxt(T+'/frames/U_lowe_K5.txt',dtype=np.int64); U5i={code[tuple(r)] for r in U5.tolist()}
V6=np.array([i for i in range(n) if i not in U5i])
NB=[np.nonzero(A[i])[0] for i in range(n)]

def repair(S, cnt, rng, max_rounds=50):
    S=S.copy(); cnt=cnt.copy()
    for _ in range(max_rounds):
        # greedy fill: random order
        free=np.nonzero((~S)&(cnt==0))[0]
        while len(free):
            u=int(rng.choice(free)); S[u]=True; cnt+=A[u]; cnt[u]=0
            free=free[(free!=u) & (~S[free]) & (cnt[free]==0)]
        # (1,2) swaps
        improved=False
        Slist=np.nonzero(S)[0].tolist(); rng.shuffle(Slist)
        for x in Slist:
            if not S[x]: continue
            T=[u for u in NB[x] if (not S[u]) and cnt[u]==1]
            if len(T)<2: continue
            rng.shuffle(T)
            found=None
            for i in range(len(T)):
                for j in range(i+1,len(T)):
                    if not A[T[i],T[j]]: found=(T[i],T[j]); break
                if found: break
            if found:
                S[x]=False; cnt-=A[x]; cnt[x]=0
                for u in found: S[u]=True; cnt+=A[u]; cnt[u]=0
                improved=True; break
        if not improved: break
    return S, cnt

def seedstate(path):
    Q=np.loadtxt(path,dtype=np.int64); idx=np.array([code[tuple(r)] for r in Q.tolist()])
    S=np.zeros(n,bool); S[idx]=True; cnt=A[:,idx].sum(1).astype(np.int32)
    return S,cnt

rng=np.random.default_rng(7)
out={}
for nm,p in [('K5mis',T+'/m2/alpha_U_lowe_K5_mis.txt'),('I_tandon',T+'/data/I_tandon.txt'),('X_tandon',T+'/data/X_tandon.txt')]:
    S0,c0=seedstate(p); assert int(S0.sum())==367 and not ((c0>0)&S0).any()
    res=[]
    for v in V6:
        c=int(c0[v])
        if c>6: continue
        S=S0.copy(); cnt=c0.copy()
        Nv=NB[v]; rem=Nv[S[Nv]]
        S[rem]=False; cnt-=A[rem].sum(0)
        S[v]=True; cnt+=A[v]
        assert int(S.sum())==368-c and int((A@S)[S].sum())==0 and int((cnt>0).sum())>=0
        S2,cnt2=repair(S,cnt,rng)
        sz=int(S2.sum())
        if sz>=368:
            idx2=np.nonzero(S2)[0]
            assert int(A[np.ix_(idx2,idx2)].sum())==0, ('NOT INDEP', nm, v, sz)
            np.savetxt(R+f'/results/targeted_{nm}_{int(v)}_{sz}.txt', P[idx2], fmt='%d')
        res.append((int(v), c, sz))
    best=max(x[2] for x in res) if res else 0
    out[nm]={'tested':len(res),'best':best,'hist':{}}
    from collections import Counter
    out[nm]['hist']={str(k):v for k,v in sorted(Counter(x[2] for x in res).items())}
    print(nm, 'tested',len(res),'best',best,'hist',out[nm]['hist'], flush=True)
    if best>=368:
        print('FOUND >=368 via', [x for x in res if x[2]>=368][:5])
json.dump(out, open(R+'/results/targeted_repair.json','w'), indent=1)