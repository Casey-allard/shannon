import json, random, time
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2(); idx={v:i for i,v in enumerate(verts)}
nbr=[]
for a in range(49):
    for b in range(49):
        mask=0
        for da in S0set:
            for db in S0set:
                if da==(0,0) and db==(0,0): continue
                na=((verts[a][0]+da[0])%7,(verts[a][1]+da[1])%7)
                nb=((verts[b][0]+db[0])%7,(verts[b][1]+db[1])%7)
                mask |= 1 << (idx[na]*49+idx[nb])
        nbr.append(mask)
closed=[nbr[i]|(1<<i) for i in range(2401)]
ALL=(1<<2401)-1
def allowed_of(S):
    a=ALL
    for v in S: a &= ~closed[v]
    return a
with open('outputs/q2_ils.json') as f: d=json.load(f)
best=list(d['indices'])
S=best[:]
rng=random.Random(20261221)
t0=time.time(); it=0
while time.time()-t0<60:
    it+=1
    k=rng.choice([2,3,4,5,6,7,8])
    if len(S)<=k: continue
    remove=set(rng.sample(range(len(S)),k))
    T=[v for i,v in enumerate(S) if i not in remove]
    allowed=allowed_of(T)
    while allowed:
        cnt=allowed.bit_count()
        # sample candidate bits
        if cnt<=60:
            cand=[]; x=allowed
            while x: lb=x&-x; cand.append(lb.bit_length()-1); x^=lb
        else:
            cand=[]
            for _ in range(60):
                r=rng.randrange(cnt); x=allowed
                for _ in range(r): x&=x-1
                cand.append((x&-x).bit_length()-1)
        # min-degree with randomness, occasionally purely random
        if rng.random()<0.15:
            v=rng.choice(cand)
        else:
            v=min(cand,key=lambda v:((allowed & nbr[v]).bit_count()+rng.random()*5))
        T.append(v); allowed &= ~closed[v]
    # simulated annealing-ish acceptance
    delta=len(T)-len(S)
    if delta>=0 or rng.random()< (0.25 if delta==-1 else 0.05):
        S=T
    if len(S)>len(best):
        best=S[:]; print("KICK",len(best),"iter",it,"t",round(time.time()-t0,2),flush=True)
print("final",len(best),"iters",it)
# verify
ok=all(not ((nbr[v]>>w)&1) for i,v in enumerate(best) for w in best[i+1:])
print("verified",ok)
if len(best)>20:
    with open('outputs/q2_ils_best.json','w') as f: json.dump({'B':B,'size':len(best),'indices':best,'points':[[list(verts[v//49]),list(verts[v%49])] for v in best]},f)
    print("saved improved set")
