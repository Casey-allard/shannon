import numpy as np, itertools, random, time, json
P=7; D=6
B=np.array([x for x in itertools.product((-1,0,1),repeat=D)],dtype=np.int16)%7

def rref_basis(rows,p=7):
    A=[[x%p for x in r] for r in rows]; m=len(A); n=len(A[0]); r=0; piv=[]
    for c in range(n):
        pr=None
        for i in range(r,m):
            if A[i][c]%p: pr=i;break
        if pr is None: continue
        A[r],A[pr]=A[pr],A[r]
        inv=pow(A[r][c],p-2,p); A[r]=[(x*inv)%p for x in A[r]]
        for i in range(m):
            if i!=r and A[i][c]%p:
                f=A[i][c]; A[i]=[(a-f*b)%p for a,b in zip(A[i],A[r])]
        piv.append(c); r+=1
        if r==m: break
    return np.array(A[:r],dtype=np.int16),piv

def subgroup_ok(R,piv):
    r=len(piv)
    for coeff in itertools.product(range(P),repeat=r):
        if not any(coeff): continue
        v=[0]*D
        for a,row in zip(coeff,R):
            for j in range(D): v[j]=(v[j]+a*int(row[j]))%P
        if all(c in (0,1,6) for c in v): return False
    return True

def build_quotient(R,piv):
    r=len(piv); f=D-r; Q=P**f
    free=[j for j in range(D) if j not in piv]
    ids=np.arange(Q,dtype=np.int64); reps=np.zeros((Q,D),dtype=np.int64); tmp=ids.copy()
    for j in free:
        reps[:,j]=tmp%P; tmp//=P
    Nb=np.empty((len(B),Q),dtype=np.int32)
    for bi,b in enumerate(B):
        sh=(reps+b)%P
        red=sh.copy()
        for i,pc in enumerate(piv):
            coeff=sh[:,pc].copy()
            red=(red - coeff[:,None]*R[i][None,:])%P
        nid=np.zeros(Q,dtype=np.int64); mult=1
        for j in free:
            nid+=red[:,j]*mult; mult*=P
        Nb[bi]=nid
    adj=[0]*Q
    for i in range(Q):
        vals=np.unique(Nb[:,i]); mask=0
        for v in vals: mask|=1<<int(v)
        adj[i]=mask
    return adj,Nb,reps,free,Q

def greedy(adj,Q,rng,samples=250):
    cand=(1<<Q)-1; sol=[]
    while cand:
        vs=[]; x=cand
        while x:
            low=x&-x; vs.append(low.bit_length()-1); x^=low
        if len(vs)>samples: vs=rng.sample(vs,samples)
        bestv=None; bestkey=None
        for v in vs:
            deg=(adj[v]&cand).bit_count()
            key=deg+rng.random()*0.7
            if bestkey is None or key<bestkey: bestkey=key; bestv=v
        sol.append(bestv); cand &= ~adj[bestv]
    return sol

def improve(adj,Q,sol,rng,steps=2000):
    allmask=(1<<Q)-1
    S=set(sol)
    best=len(S); bestS=set(S)
    for step in range(steps):
        # compute F
        F=0
        for v in S: F|=adj[v]
        addmask=allmask & ~F
        if addmask:
            # pick random set bit via rejection on index
            cnt=addmask.bit_count()
            k=rng.randrange(cnt)
            am=addmask
            # fast select kth set bit using chunks not necessary for 2401
            for _ in range(k): am&=am-1
            u=(am&-am).bit_length()-1
            S.add(u); F|=adj[u]
            if len(S)>best: best=len(S); bestS=set(S)
            continue
        # try random 1-1 swaps / removals
        moved=False
        vlist=list(S); rng.shuffle(vlist)
        for v in vlist:
            F2=0
            for w in S:
                if w!=v: F2|=adj[w]
            cand_add=allmask & ~F2 & ~(1<<v)
            if cand_add:
                # pick random
                am=cand_add; k=rng.randrange(am.bit_count())
                for _ in range(k): am&=am-1
                u=(am&-am).bit_length()-1
                S.remove(v); S.add(u)
                moved=True
                if len(S)>best: best=len(S); bestS=set(S)
                break
        if not moved:
            v=rng.choice(list(S)); S.remove(v)
    return best,bestS

rng=random.Random(20261221)
best_overall=0; best_record=None
t0=time.time()
nvalid=0
for attempt in range(500):
    if nvalid>=60: break
    # bias: choose some small-entry rows sometimes
    mode=attempt%3
    if mode==0:
        v=tuple(rng.randrange(7) for _ in range(D)); w=tuple(rng.randrange(7) for _ in range(D))
    elif mode==1:
        pool=[0,2,3,4,5]
        v=tuple(rng.choice(pool) for _ in range(D)); w=tuple(rng.choice(pool) for _ in range(D))
    else:
        v=tuple(rng.randrange(7) for _ in range(D)); w=tuple(rng.randrange(7) for _ in range(D))
    R,piv=rref_basis([v,w])
    if len(piv)!=2: continue
    if not subgroup_ok(R,piv): continue
    nvalid+=1
    tb=time.time(); adj,Nb,reps,free,Q=build_quotient(R,piv); bt=time.time()-tb
    avgdeg=sum(a.bit_count()-1 for a in adj)/Q
    r=random.Random(nvalid*17+3)
    gbest=0; gsol=None
    for t in range(12):
        sol=greedy(adj,Q,r,samples=250)
        if len(sol)>gbest: gbest=len(sol); gsol=sol
    ib,isol=improve(adj,Q,gsol,r,steps=2500)
    # second improve from another greedy if below
    for t in range(2):
        sol=greedy(adj,Q,r,samples=250); ib2,isol2=improve(adj,Q,sol,r,steps=2500)
        if ib2>ib: ib,isol=ib2,isol2
    print(f'n={nvalid} attempt={attempt} piv={piv} avgdeg={avgdeg:.1f} greedy={gbest} best={ib} build={bt:.2f}s t={time.time()-t0:.0f}s',flush=True)
    if ib>best_overall:
        best_overall=ib; best_record={'R':R.tolist(),'piv':piv,'best':ib,'sol':sorted(isol),'avgdeg':avgdeg}
        print('  NEW BEST',best_overall,flush=True)
        json.dump(best_record,open('/tmp/qsearch_k2_best.json','w'))
    if best_overall>=23:
        print('REACHED >=23'); break
print('DONE best',best_overall,'valid',nvalid,'time',time.time()-t0)
