import sys,time,json,itertools,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
import z7d6 as Z
from collections import defaultdict
w,pts=Z.load_base(); M=len(pts)
sig=[0]*Z.N
for i,p in enumerate(pts):
    bit=1<<i
    for off in Z.OFFSETS:
        q=tuple((p[k]+off[k])%7 for k in range(Z.D))
        sig[Z.encode(q)]|=bit
nbrs=[[Z.encode(tuple((p[k]+off[k])%7 for k in range(Z.D))) for off in Z.OFFSETS] for p in pts]
print('prep',flush=True)
for k in (5,):
    rows=[]
    for F in itertools.combinations(range(Z.D),k):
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
            rows.append((len(pool),r,len(pool)-r,list(F),list(key)))
    rows.sort(reverse=True)
    print('k',k,'num',len(rows),'max pool',rows[0][:3],'top10',[x[:3] for x in rows[:10]])
    print('n>r',sum(1 for x in rows if x[0]>x[1]),'max n-r',max(x[2] for x in rows))
    pathlib.Path(__file__).with_name('k5_pools.json').write_text(json.dumps(rows[:50],indent=2)+"\n")
