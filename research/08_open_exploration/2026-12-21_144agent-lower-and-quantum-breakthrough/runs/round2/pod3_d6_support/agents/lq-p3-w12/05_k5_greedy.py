import sys,time,json,itertools,pathlib,random
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
import z7d6 as Z
from collections import defaultdict
random.seed(7)
w,pts=Z.load_base(); M=len(pts)
t0=time.time()
sig=[0]*Z.N
for i,p in enumerate(pts):
    bit=1<<i
    for off in Z.OFFSETS:
        q=tuple((p[k]+off[k])%7 for k in range(Z.D)); sig[Z.encode(q)]|=bit
nbrs=[[Z.encode(tuple((p[k]+off[k])%7 for k in range(Z.D))) for off in Z.OFFSETS] for p in pts]
print('prep',round(time.time()-t0,1),flush=True)
def nonconf(a,b):
    for x,y in zip(a,b):
        d=abs(x-y)%7
        if 2<=d<=5: return True
    return False
def greedy_mis(pool_pts,trials=20):
    # build complement adjacency bitmasks
    n=len(pool_pts)
    adj=[0]*n
    for i in range(n):
        pi=pool_pts[i]; m=0
        for j in range(n):
            if i!=j and nonconf(pi,pool_pts[j]): m|=1<<j
        adj[i]=m
    best=0; bestmask=0
    for t in range(trials):
        P=(1<<n)-1; mask=0; size=0
        while P:
            # pick vertex with max degree in P, randomized tie/order
            cand=[j for j in range(n) if (P>>j)&1]
            if t==0:
                v=max(cand,key=lambda j:(adj[j]&P).bit_count())
            else:
                # sample subset and pick best degree
                s=random.sample(cand,min(len(cand),8))
                v=max(s,key=lambda j:(adj[j]&P).bit_count())
            mask|=1<<v; size+=1; P&=adj[v]
        if size>best: best=size; bestmask=mask
    return best,bestmask,adj
res=[]
for F in itertools.combinations(range(Z.D),5):
    fixed=[j for j in range(Z.D) if j not in F]
    groups=defaultdict(list)
    for i,p in enumerate(pts): groups[tuple(p[j] for j in fixed)].append(i)
    for key,rem in groups.items():
        r=len(rem); remmask=0
        for i in rem: remmask|=1<<i
        notrem=~remmask
        cand=set()
        for i in rem: cand.update(nbrs[i])
        pool=[ix for ix in cand if sig[ix]&notrem==0]
        pts2=[Z.decode(ix) for ix in pool]
        tt=time.time(); al,mask,adj=greedy_mis(pts2,trials=5)
        rec={'F':list(F),'key':list(key),'r':r,'pool':len(pool),'greedy_alpha':al,'gain':al-r,'t':round(time.time()-tt,2)}
        res.append(rec)
        print(rec,flush=True)
pathlib.Path(__file__).with_name('k5_greedy.json').write_text(json.dumps(res,indent=2)+"\n")
print('max greedy gain',max(x['gain'] for x in res),'elapsed',round(time.time()-t0,1))
