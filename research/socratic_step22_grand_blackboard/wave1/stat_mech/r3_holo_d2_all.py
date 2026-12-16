import numpy as np, json, itertools, math, time
from scipy.optimize import linprog, linear_sum_assignment

Q=7
def close(x,y): return all((a-b)%Q in (0,1,6) for a,b in zip(x,y))

def close_vec(y, B):
    d=np.abs(np.asarray(B)-np.asarray(y))%Q
    d=np.minimum(d,Q-d)
    return np.all(d<=1,axis=1)

def bags_for_vec(code, axis, d):
    n=d-1; alpha_prev=[1,3,10,33,108][n]
    bags=[set() for _ in range(Q)]
    for w in code:
        c=int(w[axis]); suf=tuple(int(x) for i,x in enumerate(w) if i!=axis)
        bags[c].add(suf); bags[(c-1)%Q].add(suf)
    universe=np.array(list(itertools.product(range(Q), repeat=n)), dtype=np.int16)
    for bi in range(Q):
        b=bags[bi]
        for yi in range(len(universe)):
            y=tuple(int(v) for v in universe[yi])
            if y in b: continue
            if len(b)==0 or not np.any(close_vec(universe[yi], np.array(list(b),dtype=np.int16))):
                b.add(y)
    out=[sorted(b) for b in bags]
    for b in out: assert len(b)<=alpha_prev, (len(b),alpha_prev)
    return out, alpha_prev

def legal_masks(Y, alpha):
    res=[]
    for r in range(Q):
        A=Y[r]; B=Y[(r+1)%Q]; la=len(A); lb=len(B)
        sa={x:i for i,x in enumerate(A)}; sb={x:i for i,x in enumerate(B)}
        shared={i:sb[x] for i,x in enumerate(A) if x in sb}
        sharedB=set(shared.values())
        mask=np.zeros((alpha,alpha),dtype=bool)
        for i in range(alpha):
            for j in range(alpha):
                if i<la and j<lb:
                    if i in shared: mask[i,j]=(j==shared[i])
                    elif j in sharedB: continue
                    else: mask[i,j]=close(A[i],B[j])
                elif i<la and j>=lb: mask[i,j]=True
                elif i>=la and j<lb:
                    if j in sharedB: continue
                    mask[i,j]=True
                else: mask[i,j]=True
        res.append(mask)
    return res

def legal_perm_count(mask):
    # for a<=10 count via DP permanent (Ryser) or brute DFS
    n=mask.shape[0]
    rows=[np.nonzero(mask[i])[0].tolist() for i in range(n)]
    if n<=12:
        from functools import lru_cache
        @lru_cache(None)
        def f(i, used):
            if i==n: return 1
            s=0
            for j in rows[i]:
                if not (used>>j)&1: s+=f(i+1, used|(1<<j))
            return s
        return f(0,0)
    return None

def odd_cycles(perm):
    seen=set(); oc=0; lens=[]
    for i in range(len(perm)):
        if i in seen: continue
        ln=0; j=i
        while j not in seen: seen.add(j); j=perm[j]; ln+=1
        lens.append(ln); oc += ln%2
    return oc, sorted(lens)

def sample_legal_perm(mask, rng):
    a=mask.shape[0]
    cost=rng.random((a,a)); cost=np.where(mask, cost, 1e6)
    r,c=linear_sum_assignment(cost)
    if not np.all(mask[r,c]): return None
    perm=np.empty(a,dtype=int); perm[r]=c
    return tuple(int(x) for x in perm)

def random_loop_search(masks, alpha, trials, seed=0):
    rng=np.random.default_rng(seed)
    best=0; bestperm=None; bestlens=None
    for t in range(trials):
        perm=tuple(range(alpha)); ok=True
        for r in range(Q):
            f=sample_legal_perm(masks[r], rng)
            if f is None: ok=False; break
            perm=tuple(f[perm[i]] for i in range(alpha))
        if not ok: continue
        oc,lens=odd_cycles(perm)
        if oc>best: best=oc; bestperm=perm; bestlens=lens
    return best, bestlens, bestperm

if __name__=='__main__':
    t0=time.time()
    out={}
    # ---- d=2 all 980 ----
    sets=[tuple(int(x) for x in line.split()) for line in open('980_optima.txt')]
    verts=[(a,b) for a in range(7) for b in range(7)]
    codes=[[verts[i] for i in S] for S in sets]
    gvals=[]; nloops_hist=[]
    for ci,code in enumerate(codes):
        for ax in [0,1]:
            bags,a=bags_for_vec(code,ax,2)
            masks=legal_masks(bags,a)
            # enumerate all loops via state BFS
            states={tuple(range(a))}
            for r in range(Q):
                M=masks[r]
                perms=[p for p in itertools.permutations(range(a)) if all(M[i,p[i]] for i in range(a))]
                nxt=set()
                for st in states:
                    for p in perms: nxt.add(tuple(p[st[i]] for i in range(a)))
                states=nxt
            odds=sorted(set(odd_cycles(p)[0] for p in states))
            # gamma via LP over conv(loops)
            loops=list(states); L=len(loops)
            sigs=list(itertools.product([-1,1], repeat=a))
            cvec=np.zeros(L+1); cvec[-1]=-1.0
            A=[]; b=[]
            for sg in sigs:
                row=np.zeros(L+1); row[-1]=1.0
                for k,P in enumerate(loops): row[k]=-(0.5+0.5*sum(sg[i]*sg[P[i]] for i in range(a))/a)
                A.append(row); b.append(0.0)
            res=linprog(cvec,A_ub=np.array(A),b_ub=np.array(b),A_eq=np.array([[1.0]*L+[0.0]]),b_eq=[1.0],bounds=[(0,1)]*L+[(None,None)],method='highs')
            g=-res.fun if res.success else None
            gvals.append(g); nloops_hist.append(L)
    import collections
    print('d2: n=%d gamma values dist %s; nloops dist %s'%(len(gvals), collections.Counter([round(x,6) for x in gvals]), collections.Counter(nloops_hist)), flush=True)
    out['d2']={'gamma_values':sorted(set(round(x,6) for x in gvals)), 'nloops':dict(collections.Counter(nloops_hist)), 'n':len(gvals)}
    print('d2 t', time.time()-t0, flush=True)
    json.dump(out, open('r3_holonomy_profile.json','w'), indent=1)
