import sys,re,random,time,collections
sys.path.insert(0,'scripts')
from realize_support import S, S0set, V, idx, Aidx, edges_S0
def min_conflicts(S0, secs=20, seed=0):
    rng=random.Random(seed); E=edges_S0(S0); n=len(S0)
    nbrs=[[] for _ in range(n)]
    for i,j in E: nbrs[i].append(j); nbrs[j].append(i)
    # allowed adjacency table: allowed(y,y') boolean
    A=[[False]*49 for _ in range(49)]
    for y in range(49):
        for a in Aidx:
            yp=idx[((V[y][0]+V[a][0])%7,(V[y][1]+V[a][1])%7)]; A[y][yp]=True
    def conflicts(f,i=None):
        c=0
        for (u,v) in E:
            if i is not None and u!=i and v!=i: continue
            if not A[f[u]][f[v]]: c+=1
        return c
    t0=time.time(); best=10**9; bestf=None
    while time.time()-t0<secs:
        f=[rng.randrange(49) for _ in range(n)]
        # compute conflict counts per vertex
        for it in range(2000):
            bad=[i for i in range(n) if any(not A[f[i]][f[j]] for j in nbrs[i])]
            if not bad:
                return True,f
            c=len(bad)
            if c<best: best=c; bestf=f[:]
            i=rng.choice(bad)
            # choose value minimizing conflicts on incident edges
            vals=list(range(49)); rng.shuffle(vals); bestv=f[i]; bestc=10**9
            for y in vals:
                cc=sum(1 for j in nbrs[i] if not A[y][f[j]])
                if cc<bestc: bestc=cc; bestv=y
                if cc==0: break
            f[i]=bestv
    return False,best,bestf
if __name__=="__main__":
    txt=open('../../../../phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt').read()
    m=re.search(r'optimal m vector \(sum 23\): \[([^\]]+)\]',txt).group(1)
    vals=[int(float(x)) for x in m.split(',')]
    S0=[i for i,v in enumerate(vals) if v==1]
    print("S0",len(S0),"edges",len(edges_S0(S0)),flush=True)
    for seed in range(5):
        ok,res,f=min_conflicts(S0,secs=8,seed=seed)
        print("seed",seed,"ok",ok,("conflicts "+str(res)) if not ok else f,flush=True)
        if ok: break
