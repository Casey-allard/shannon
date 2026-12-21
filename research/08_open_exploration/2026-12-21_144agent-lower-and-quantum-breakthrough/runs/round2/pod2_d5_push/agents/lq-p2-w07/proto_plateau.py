import sys, time, numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[4]
sys.path.insert(0,str(ROOT/'runs/round1/pod2_torus_highd/tools'))
import pod2_exact as pe
pts=pe.load_points_txt(str(ROOT/'seeds/d5_M367.txt'),5)
N=7**5
idx=np.array([sum(p[k]*7**k for k in range(5)) for p in pts],dtype=np.int64)
digits=np.empty((N,5),dtype=np.int8); x=np.arange(N)
for k in range(5): digits[:,k]=x%7; x//=7
offs=[o for o in np.ndindex(3,3,3,3,3) if o!=(1,1,1,1,1)]
adj=np.empty((N,242),dtype=np.int32)
for t,o in enumerate(offs):
    d=np.array(o,dtype=np.int16)-1
    nd=(digits.astype(np.int16)+d)%7
    adj[:,t]=nd[:,0]+7*nd[:,1]+49*nd[:,2]+343*nd[:,3]+2401*nd[:,4]

def adjacent(a,b):
    df=(digits[a].astype(np.int16)-digits[b])%7
    return bool(np.all((df<=1)|(df>=6)))

occ=np.zeros(N,dtype=bool); occ[idx]=True
conf=np.zeros(N,dtype=np.int16); sumsel=np.zeros(N,dtype=np.int64)
for u in idx:
    nb=adj[u]; conf[nb]+=1; sumsel[nb]+=int(u)

def cand_stats():
    vs=np.flatnonzero((~occ)&(conf==1))
    owners=sumsel[vs]
    if len(vs)==0: return vs,owners,0
    # group by owner
    order=np.argsort(owners); owners=owners[order]; vs=vs[order]
    cnt=[]
    i=0
    while i<len(vs):
        j=i+1
        while j<len(vs) and owners[j]==owners[i]: j+=1
        cnt.append((int(owners[i]),vs[i:j].tolist()))
        i=j
    return cnt

t0=time.time()
rng=np.random.default_rng(1)
bestmax=0; hist={}; maxindep=0; found=False; nmoves=0
cur=cand_stats()
for step in range(20000):
    # check target from cn
    cnt=cur
    # choose u group with size>=1 weighted maybe random
    groups=[g for g in cnt if len(g[1])>=1]
    # target check all groups
    for u,ws in groups:
        if len(ws)>maxindep:
            maxindep=len(ws)
        if len(ws)>=2:
            # find max independent subset greedily/brute for small
            for i in range(len(ws)):
                for j in range(i+1,len(ws)):
                    if not adjacent(ws[i],ws[j]):
                        print('FOUND AUGMENT at step',step,'u',u,'w1,w2',ws[i],ws[j]); found=True; break
                if found: break
        if found: break
    if found: break
    # choose random move: pick random group (uniform over moves = pairs u,w)
    weights=np.array([len(g[1]) for g in groups],dtype=float)
    gi=int(rng.choice(len(groups),p=weights/weights.sum()))
    u,ws=groups[gi]
    w=int(ws[int(rng.integers(len(ws)))])
    # plateau move u -> w
    occ[u]=False; nb=adj[u]; conf[nb]-=1; sumsel[nb]-=int(u)
    occ[w]=True; nb=adj[w]; conf[nb]+=1; sumsel[nb]+=int(w)
    nmoves+=1
    cur=cand_stats()
    if step%1000==0:
        print('step',step,'time',round(time.time()-t0,2),'move/s',round(nmoves/(time.time()-t0),1),'cursor', [(len(g[1])) for g in cur], flush=True)
print('done steps',nmoves,'time',time.time()-t0,'maxindep',maxindep,'found',found)
