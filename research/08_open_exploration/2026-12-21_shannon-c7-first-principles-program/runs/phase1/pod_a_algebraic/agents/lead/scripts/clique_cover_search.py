"""Clique cover (cover of Z7^3 by translates of {0,1}^3) upper bounds: greedy + local search."""
import numpy as np, itertools, json, os, random, time
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)

def boxes_masks(n=3):
    N=7**n
    # list of (base_index, mask int)
    masks=[]
    for a in range(N):
        coords=[]; t=a
        for _ in range(n): coords.append(t%7); t//=7
        m=0
        for bits in itertools.product([0,1],repeat=n):
            b=tuple((coords[i]+bits[i])%7 for i in range(n))
            idx=sum(b[i]*7**i for i in range(n))
            m|=1<<idx
        masks.append(m)
    return masks

def greedy(masks, N, rng, noise=0.0):
    full=(1<<N)-1
    uncovered=full; chosen=[]
    while uncovered:
        # score = popcount(mask & uncovered) + noise*random
        best=None; bestscore=-1
        for i,m in enumerate(masks):
            c=(m & uncovered).bit_count()
            if c==0: continue
            score=c+noise*rng.random()
            if score>bestscore: bestscore=score; best=i
        chosen.append(best); uncovered &= ~masks[best]
    # redundancy prune then local improvement: try replacing two boxes by one
    return chosen

def prune(masks, chosen, N):
    full=(1<<N)-1
    cover_count=np.zeros(N,dtype=np.int16)
    for i in chosen:
        m=masks[i]
        for v in range(N):
            if (m>>v)&1: cover_count[v]+=1
    changed=True
    while changed:
        changed=False
        for i in list(chosen):
            m=masks[i]
            # can remove if every vertex it covers has count>=2
            ok=True
            mm=m
            while mm:
                lsb=mm&-mm; v=lsb.bit_length()-1; mm^=lsb
                if cover_count[v]<2: ok=False; break
            if ok:
                chosen.remove(i)
                mm=m
                while mm:
                    lsb=mm&-mm; v=lsb.bit_length()-1; mm^=lsb
                    cover_count[v]-=1
                changed=True
    return chosen

def local_search(masks, chosen, N, rng, iters=20000):
    # try removing a box, then repairing greedily; accept if size<= original
    full=(1<<N)-1
    masks_np=masks
    def cover_of(ch):
        c=0
        for i in ch: c|=masks[i]
        return c
    cur=chosen[:]
    curcov=cover_of(cur)
    def greedy_repair(uncovered, forbidden):
        add=[]
        while uncovered:
            best=None; bestc=0
            for i,m in enumerate(masks):
                if i in forbidden: continue
                c=(m & uncovered).bit_count()
                if c>bestc: bestc=c; best=i
            if best is None: return None
            add.append(best); uncovered &= ~masks[best]
        return add
    best=cur[:]
    for it in range(iters):
        if len(cur)<=1: break
        # remove random 2 boxes, repair
        k=rng.choice([1,2,3])
        rem=rng.sample(cur,k)
        forbidden=set(rem)
        remcov=0
        for i in rem: remcov|=masks[i]
        rest=[i for i in cur if i not in forbidden]
        cov=0
        for i in rest: cov|=masks[i]
        uncov=full & ~cov
        add=greedy_repair(uncov,set())
        if add is not None:
            # repair may re-add removed boxes; allow
            cand=rest+add
            cand=prune(masks,cand,N)
            if len(cand)<=len(cur):
                cur=cand
                if len(cur)<len(best): best=cur[:]
    return best

if __name__=='__main__':
    N=343; masks=boxes_masks(3)
    rng=random.Random(12345)
    best=None
    t0=time.time()
    for trial in range(200):
        ch=greedy(masks,N,rng,noise=rng.choice([0.0,0.05,0.15,0.3]))
        ch=prune(masks,ch,N)
        if best is None or len(ch)<len(best): best=ch; print('greedy trial',trial,'best',len(best),flush=True)
    print('after greedy',len(best),'time',time.time()-t0)
    best=local_search(masks,best,N,rng,iters=3000)
    print('after local search',len(best),'time',time.time()-t0)
    out={'n':3,'boxes_count':len(masks),'best_cover_size':len(best),'best_cover_boxes':sorted(best),
         'lower_bound_fractional':(7/2)**3}
    with open(os.path.join(OUT,'clique_cover_c73_heuristic.json'),'w') as f: json.dump(out,f,indent=1)
