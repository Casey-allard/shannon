import json,itertools
p=7; D4=set(tuple(v%7 for v in x) for x in itertools.product((-1,0,1),repeat=4))
for k in [0,1,2,4,6]:
    with open(f'outputs/qH_orbit{k}.json') as f: g=json.load(f)
    rep=[x%7 for x in g['rep']]; piv=next(i for i,x in enumerate(rep) if x!=0); inds=[i for i in range(4) if i!=piv]
    with open(f'outputs/alpha_lower_type{k}.json') as f: S=json.load(f)['set']
    V=list(itertools.product(range(7),repeat=3))
    words=set()
    for v in S:
        t=V[v]; x=[0]*4
        for jj,i in enumerate(inds): x[i]=t[jj]
        for tt in range(7):
            w=tuple((x[i]+tt*rep[i])%7 for i in range(4)); words.add(w)
    words=list(words)
    bad=0
    for i in range(len(words)):
        wi=words[i]
        for j in range(i+1,len(words)):
            wj=words[j]
            if all(((wj[c]-wi[c])%7) in (0,1,6) for c in range(4)): bad+=1; break
        if bad: break
    print("type",k,"m",len(S),"lifted",len(words),"independent",bad==0,flush=True)
    if k==0: json.dump({'m':len(S),'lift_size':len(words),'verified':bad==0,'words':[list(w) for w in words]},open('outputs/lift_type0_15.json','w'))
