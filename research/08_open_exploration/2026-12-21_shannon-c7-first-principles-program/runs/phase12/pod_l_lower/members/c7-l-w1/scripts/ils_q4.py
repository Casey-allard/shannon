import json,sys,random,time
k=int(sys.argv[1]); TL=float(sys.argv[2]) if len(sys.argv)>2 else 10.0
with open(f'outputs/qH_orbit{k}.json') as f: g=json.load(f)
n=343; adj=g['adj']
closed=[]
for i in range(n):
    m=1<<i
    for j in adj[i]: m|=1<<j
    closed.append(m)
ALL=(1<<n)-1
rng=random.Random(1000+k)
def allowed_of(S):
    a=ALL
    for v in S: a&=~closed[v]
    return a
best=[]; t0=time.time()
# multi-start greedy
while time.time()-t0<min(TL*0.4,TL):
    S=[]; a=ALL
    while a:
        # pick random set bit
        cnt=a.bit_count(); r=rng.randrange(cnt); x=a
        for _ in range(r): x&=x-1
        v=(x&-x).bit_length()-1
        S.append(v); a&=~closed[v]
    if len(S)>len(best): best=S[:]; print('greedy',len(best),flush=True)
S=best[:]; it=0
while time.time()-t0<TL:
    it+=1
    kk=rng.choice([1,1,2,2,3,4])
    if len(S)<=kk: continue
    rem=set(rng.sample(range(len(S)),kk))
    T=[v for i,v in enumerate(S) if i not in rem]
    a=allowed_of(T)
    while a:
        cnt=a.bit_count()
        if cnt<=30:
            cand=[]; x=a
            while x: lb=x&-x; cand.append(lb.bit_length()-1); x^=lb
        else:
            cand=[]
            for _ in range(25):
                r=rng.randrange(cnt); x=a
                for _ in range(r): x&=x-1
                cand.append((x&-x).bit_length()-1)
        v=rng.choice(cand) if rng.random()<0.15 else min(cand,key=lambda v:((a&closed[v]).bit_count()+rng.random()*4))
        T.append(v); a&=~closed[v]
    if len(T)>=len(S) or rng.random()<0.2: S=T
    if len(S)>len(best):
        best=S[:]; print('ILS',len(best),'it',it,'t',round(time.time()-t0,2),flush=True)
print('FINAL k',k,'best',len(best),'iters',it,'time',round(time.time()-t0,2))
# verify independent
ok=all(not ((closed[v]>>w)&1) for i,v in enumerate(best) for w in best[i+1:])
print('verified',ok)
with open(f'outputs/alpha_lower_type{k}.json','w') as f: json.dump({'orbit':k,'best_lower':len(best),'set':best,'verified':ok},f)
