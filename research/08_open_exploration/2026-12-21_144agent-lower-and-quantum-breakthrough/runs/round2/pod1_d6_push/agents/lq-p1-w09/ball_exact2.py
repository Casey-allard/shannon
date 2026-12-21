"""Exact ball-exchange search around the Round-2 start M=1120 set.

For every vertex v not in S whose blocker set R=B(v) has size in [cmin,cmax],
remove R and compute alpha(free) exactly by branch and bound.  If
alpha(free) > |R|, save the improved witness immediately via util_round2.
Use: ball_exact2.py [cmax=8] [cmin=1] [start_txt=output/start_M1120.txt]
"""
import itertools, json, os, sys, time
from collections import defaultdict
import numpy as np
import common
import util_round2

D6=6; N=7**6; W=(7**np.arange(D6)).astype(np.int64)
OFFS=np.array(list(itertools.product((-1,0,1),repeat=D6)),dtype=np.int64)
DIG=np.empty((N,D6),dtype=np.int16)
for j in range(D6): DIG[:,j]=(np.arange(N)//(7**j))%7

def nbrs(v): return (((DIG[v].astype(np.int64)+OFFS)%7)@W)

def mis_bnb(verts):
    n=len(verts)
    if n==0: return []
    V=np.array(verts,dtype=np.int64)
    adj=[0]*n
    for i in range(n):
        d=np.abs(DIG[V[i]]-DIG[V]); dc=np.minimum(d,7-d)
        conf=np.all(dc<=1,axis=1)
        m=0
        for j in np.nonzero(conf)[0]:
            if j!=i: m|=1<<int(j)
        adj[i]=m
    best=[[]]
    def expand(cand_mask, cur):
        if cand_mask==0:
            if len(cur)>len(best[0]): best[0]=cur[:]
            return
        if len(cur)+cand_mask.bit_count()<=len(best[0]): return
        m=cand_mask; bestv=-1; bestd=-1
        while m:
            lsb=m & -m; v=lsb.bit_length()-1; m-=lsb
            d=(adj[v]&cand_mask).bit_count()
            if d>bestd: bestd=d; bestv=v
        v=bestv
        expand(cand_mask & ~(1<<v) & ~adj[v], cur+[verts[v]])
        expand(cand_mask & ~(1<<v), cur)
    expand((1<<n)-1, [])
    return best[0]

def main():
    cmax=int(sys.argv[1]) if len(sys.argv)>1 else 8
    cmin=int(sys.argv[2]) if len(sys.argv)>2 else 1
    start=sys.argv[3] if len(sys.argv)>3 else os.path.join(common.ROOT,"output","start_M1120.txt")
    pts=np.loadtxt(start,dtype=np.int64)
    idx=[int(v) for v in common.point_index(pts,6)]
    S=set(idx)
    M0=len(idx)
    t0=time.time()
    block=[[] for _ in range(N)]
    for r in sorted(S):
        for u in nbrs(r):
            block[int(u)].append(r)
    count=np.array([len(b) for b in block],dtype=np.int16)
    print("M0",M0,"built blockers",round(time.time()-t0,2),"hist1..cmax:",[int((count==c).sum()) for c in range(1,cmax+1)],flush=True)
    groups=defaultdict(list)
    for u in range(N):
        b=block[u]
        if b: groups[tuple(b)].append(u)
    print("groups",len(groups),"time",round(time.time()-t0,2),flush=True)
    targets=[u for u in range(N) if u not in S and cmin<=count[u]<=cmax]
    print("targets",len(targets),flush=True)
    gains=[]; maxgain=0
    logpath=os.path.join(common.ROOT,"output",f"ball_exact2_{cmin}_{cmax}.txt")
    with open(logpath,"w") as log:
        log.write(f"M0={M0} cmin={cmin} cmax={cmax} targets={len(targets)}\n")
        for ii,v in enumerate(targets):
            R=block[v]; c=len(R)
            free=[]
            for k in range(1,c+1):
                for comb in itertools.combinations(R,k):
                    g=groups.get(comb)
                    if g: free.extend(g)
            if len(free)<=c: continue
            mm=mis_bnb(free)
            gain=len(mm)-c
            if gain>maxgain: maxgain=gain
            if gain>0:
                Rset=set(R)
                keep=[r for r in idx if r not in Rset]
                full_idx=keep+mm
                full_pts=DIG[np.array(full_idx,dtype=np.int64)].astype(np.int64).tolist()
                Mnew=len(full_pts)
                tag=f"ballexact_c{c}_v{v}"
                meta=util_round2.save_candidate(full_pts,tag,"exact ball exchange (HiGHS-free branch&bound)",
                        f"Exact ball exchange at vertex v={v}: removed {c} blockers, inserted independent set of size {len(mm)} (gain {gain}); start M={M0}.")
                gains.append((v,c,len(mm),Mnew,meta.get("witness_json")))
                msg=f"IMPROVEMENT v={v} c={c} free={len(free)} MIS={len(mm)} gain={gain} M={Mnew} json={meta.get('witness_json')} shared_ok={meta.get('shared_ok')}"
                print(msg,flush=True); log.write(msg+"\n"); log.flush()
            if ii%5000==0:
                print(f"progress {ii}/{len(targets)} maxgain={maxgain} t={time.time()-t0:.1f}",flush=True)
        log.write(f"DONE tested={len(targets)} maxgain={maxgain} gains={len(gains)} time={time.time()-t0:.1f}\n")
    print(f"DONE tested={len(targets)} maxgain={maxgain} gains={len(gains)} time={time.time()-t0:.1f}",flush=True)

if __name__=="__main__":
    main()
