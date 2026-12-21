import numpy as np, itertools, random, time
P=7; D=6
B=np.array([x for x in itertools.product((-1,0,1),repeat=D)],dtype=np.int16)%7
POW=np.array([7**i for i in range(D)],dtype=np.int64)

def rref1(v):
    v=[x%7 for x in v]; p=next(i for i,x in enumerate(v) if x)
    inv=pow(v[p],5,7); v=[(x*inv)%7 for x in v]
    free=[j for j in range(D) if j!=p]
    return np.array(v,dtype=np.int64),p,free

def valid_v(v):
    for k in range(1,7):
        if all((k*x)%7 in (0,1,6) for x in v): return False
    return True

def make_reps(v,p,free):
    Q=7**5
    reps=np.zeros((Q,D),dtype=np.int64); ids=np.arange(Q,dtype=np.int64); tmp=ids.copy()
    for j in free:
        reps[:,j]=tmp%7; tmp//=7
    return reps

# on-the-fly neighbor ids for selected reps (array n x6)
def nbr_ids(rs, v, p, free):
    # rs: n x D, returns list of unique-id arrays per row? vectorized: (n,729)
    n=rs.shape[0]
    sh=(rs[:,None,:]+B[None,:,:])%7  # n x729x6
    red=sh.copy()
    coeff=sh[:,:,p]
    red=(red - coeff[:,:,None]*v[None,None,:])%7
    # encode free coords
    idarr=np.zeros((n,729),dtype=np.int64); mult=1
    for j in free:
        idarr+=red[:,:,j]*mult; mult*=7
    return idarr

def greedy_k1(reps,v,p,free,rng,samples=64,maxsteps=400):
    Q=reps.shape[0]
    cand=np.ones(Q,dtype=bool)
    sol=[]
    for step in range(maxsteps):
        active=np.flatnonzero(cand)
        if len(active)==0: break
        if len(active)>samples:
            sample=active[rng.sample(range(len(active)),samples)] if False else active[np.array(rng.sample(range(len(active)),samples))]
        else:
            sample=active
        ids=nbr_ids(reps[sample],v,p,free)  # n x729
        # degree distinct in cand: sort unique per row
        degs=[]
        for row in ids:
            u=np.unique(row)
            degs.append(int(cand[u].sum()))
        degs=np.array(degs)+np.array([rng.random()*0.9 for _ in sample])
        vsel=int(sample[int(np.argmin(degs))])
        sol.append(vsel)
        idsv=np.unique(nbr_ids(reps[vsel:vsel+1],v,p,free)[0])
        cand[idsv]=False
    return sol

# test with random valid v
rng=random.Random(5)
t0=time.time(); found=0
while found<2:
    v=tuple(rng.randrange(7) for _ in range(D))
    if not any(v) or not valid_v(v): continue
    rv,p,free=rref1(v)
    if all(int(rv[j]) in (0,1,6) for j in range(D)): pass
    found+=1
    reps=make_reps(rv,p,free)
    t=time.time()
    sol=greedy_k1(reps,rv,p,free,random.Random(found),samples=48)
    print('H v',rv.tolist(),'p',p,'greedy size',len(sol),'time',round(time.time()-t,2),'total',round(time.time()-t0,1),flush=True)
