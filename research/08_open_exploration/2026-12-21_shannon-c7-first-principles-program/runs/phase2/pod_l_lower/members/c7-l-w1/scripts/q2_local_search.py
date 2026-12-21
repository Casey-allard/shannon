import itertools, math, json, random, time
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
def make_greedy(rng, allowed):
    S=[]
    while allowed:
        bits=allowed
        cnt=bits.bit_count()
        if cnt>1:
            r=rng.randrange(cnt); x=bits
            for _ in range(r): x&=x-1
        else: x=bits
        v=(x&-x).bit_length()-1
        S.append(v); allowed &= ~closed[v]
    return S
def allowed_of(S):
    a=ALL
    for v in S: a &= ~closed[v]
    return a
rng=random.Random(777)
best=[]; t0=time.time()
# multi-start greedy
for trial in range(3000):
    S=make_greedy(rng,ALL)
    if len(S)>len(best):
        best=S[:]; print("greedy",len(best),"t",round(time.time()-t0,2),flush=True)
print("initial best",len(best))
S=best[:]
iters=0
while time.time()-t0<90:
    iters+=1
    k=rng.choice([1,1,2,2,3])
    if len(S)<=k: continue
    remove=set(rng.sample(range(len(S)),k))
    Sn=[v for i,v in enumerate(S) if i not in remove]
    allowed=allowed_of(Sn)
    # random greedy fill
    T=Sn[:]
    while allowed:
        bits=allowed; cnt=bits.bit_count()
        # sample up to 40 candidates and choose min-degree in allowed with random tie
        if cnt<=40:
            cand=[]; x=bits
            while x:
                lb=x&-x; cand.append(lb.bit_length()-1); x^=lb
        else:
            cand=set()
            x=bits
            for _ in range(500):
                lb=x&-x
                if not lb: break
                cand.add(lb.bit_length()-1); x^=lb
            # random bits could be skewed to low; do random via r-sampling instead
            cand=[]
            for _ in range(40):
                r=rng.randrange(cnt); x=bits
                for _ in range(r): x&=x-1
                cand.append((x&-x).bit_length()-1)
        v=min(cand,key=lambda v:((allowed & nbr[v]).bit_count()+rng.random()*3))
        T.append(v); allowed &= ~closed[v]
    # accept if >= len(S)-? allow plateau/downhill by 1
    if len(T)>=len(S) or rng.random()<0.3:
        S=T
    if len(S)>len(best):
        best=S[:]; print("ILS",len(best),"iter",iters,"t",round(time.time()-t0,2),flush=True)
print("final best",len(best),"iters",iters,"time",round(time.time()-t0,2))
pts=[(verts[v//49],verts[v%49]) for v in best]
print("verified", all(not ((nbr[v]>>w)&1) for i,v in enumerate(best) for w in best[i+1:]))
with open('outputs/q2_ils.json','w') as f: json.dump({'B':B,'size':len(best),'indices':best,'points':[[list(a),list(b)] for a,b in pts]},f)
