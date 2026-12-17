import numpy as np, itertools, random, time, collections

n=4
N=7**n
# decode: vertex id -> digits
digits=np.array(list(itertools.product(range(7),repeat=n)),dtype=np.int16)
# conflict: difference in {0,2,3,4,5} every coordinate  <=> no coordinate differs by +-1 (i.e. 1 or 6)
def conflicts(v):
    # brute all u with each coordinate = v_i + delta, delta in 0,2,3,4,5
    out=[]
    vd=digits[v]
    for d in itertools.product([0,2,3,4,5], repeat=n):
        if not any(d): continue
        u=tuple((vd[j]+d[j])%7 for j in range(n))
        out.append((u[0]*7**3+u[1]*7**2+u[2]*7+u[3]))
    return out

# Build adjacency sets via numpy trick: for a vertex v, conflict set = complement of (coordinate diff +-1?)
# Note independent set = code in C7 (the ORIGINAL graph), min "cycle distance" 2 every coord? 
# For C7bar^4 independent means: for any two words, SOME coordinate is not in {0,+-2,+-3} -> i.e. differs by +-1.
# This equals: 'OR-power clique in C7': pairwise adjacent in some coordinate (in C7). 

# Let's instead encode via a bitmask-free approach: precompute for each vertex its neighborhood bitset (N=2401 -> numpy bool arrays 2401x2401 = 5.8M bool, fine ~6MB).
conf = np.zeros((N,N), dtype=bool)
for v in range(N):
    for u in conflicts(v):
        conf[v,u]=True
print("conflicts per vertex", conf.sum(axis=1)[:3], "total", conf.sum()//2)

# also verify C7bar^4 == OR power of C7 cliques? adjacency for C7bar^4: per coord equal or in {2,3,4,5}; i.e. not difference 1/6.
# Now local search: random greedy + tabu 1-swap + occasional 2-swap.

def greedy(seed):
    rng=random.Random(seed)
    S=[]; blocked=np.zeros(N,dtype=bool)
    cand=list(range(N)); rng.shuffle(cand)
    for v in cand:
        if not blocked[v]:
            S.append(v); blocked |= conf[v]; blocked[v]=True
    return S

def improve(S, rng, tlimit):
    S=list(S); inS=np.zeros(N,dtype=bool); inS[S]=True
    # conflict count to S for all vertices: c[v]=# conflicts with S
    c=conf[S].sum(axis=0).astype(np.int16)  # conflicts with S (self counted as True, so c[v] includes itself if v in S)
    t0=time.time(); best=len(S); stall=0
    while time.time()-t0 < tlimit:
        # candidates to add: c[v]==0; or swaps: remove s, add v with c[v]==1 (conflict only with s)
        addable=np.where((c==0)&(~inS))[0]
        if len(addable)>0:
            v=int(rng.choice(addable)); S.append(v); inS[v]=True; c+=conf[v]
            continue
        # try 1-swap: pick s in S, pick v with c[v]==1 and conflicts only with s.
        # sample vertices with c==1 (if c counts self then for inS vertices c=1+...); use outside.
        c1=np.where((c==1)&(~inS))[0]
        moved=False
        if len(c1)>0:
            v=int(rng.choice(c1))
            # find the conflicting s
            ss=np.where(conf[v]&inS)[0]
            if len(ss)==1:
                s=int(ss[0]); S.remove(s); inS[s]=False; c-=conf[s]
                S.append(v); inS[v]=True; c+=conf[v]; moved=True
        if moved: continue
        # try 2-swap: remove 2, add 2: pick conflict pair
        # failure -> restart.
        stall+=1
        if stall>200: break
    return S

best=0; bestS=None
rng=random.Random(0)
t0=time.time()
for it in range(200):
    S=greedy(it)
    S=improve(S, rng, 20)
    if len(S)>best:
        best=len(S); bestS=S; print("iter",it,"best",best,"time",round(time.time()-t0,1), flush=True)
    if time.time()-t0>300: break
print("BEST",best, "rate", best**(1/n))
if bestS:
    open('/tmp/sp_c7bar4_best.txt','w').write(' '.join(map(str,bestS)))
    print(sorted(bestS)[:20])
