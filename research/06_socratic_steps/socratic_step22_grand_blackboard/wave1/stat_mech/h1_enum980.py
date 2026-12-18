import numpy as np, json, time
from collections import Counter

verts=[(a,b) for a in range(7) for b in range(7)]
idx={v:i for i,v in enumerate(verts)}
def d7(a,b):
    x=(a-b)%7; return min(x,7-x)
def adj(v,w):
    return max(d7(v[0],w[0]), d7(v[1],w[1]))<=1 and v!=w
nbr=[0]*49
for i,v in enumerate(verts):
    for j,w in enumerate(verts):
        if adj(v,w): nbr[i]|=1<<j

def enumerate_indep(k):
    out=[]
    def rec(start, blocked, chosen_mask, cnt):
        if cnt==k:
            out.append(chosen_mask); return
        for v in range(start, 49):
            if blocked>>v & 1: continue
            rec(v+1, blocked | nbr[v] | (1<<v), chosen_mask | (1<<v), cnt+1)
    rec(0,0,0,0)
    return out

if __name__=='__main__':
    t0=time.time(); sets=enumerate_indep(10); print('count',len(sets),'time',time.time()-t0)
    for m in sets: assert bin(m).count('1')==10
    bad=0
    for m in sets:
        vs=[i for i in range(49) if m>>i&1]
        for a in range(10):
            for b in range(a+1,10):
                if nbr[vs[a]]>>vs[b]&1: bad+=1
    print('bad edges',bad)
    from collections import Counter
    hist=Counter(); n=len(sets)
    t0=time.time()
    for i in range(n):
        for j in range(i+1,n):
            hist[bin(sets[i]&sets[j]).count('1')]+=1
    print('overlap hist', dict(sorted(hist.items())), 'sum', sum(hist.values()), 't', time.time()-t0)
    perm=[]
    for da in range(7):
        for db in range(7):
            mp=[idx[((a+da)%7,(b+db)%7)] for a,b in verts]
            perm.append(mp)
    def translate(mask, mp):
        m=0
        for i in range(49):
            if mask>>i&1: m|=1<<mp[i]
        return m
    seen=set(); orbits=[]
    for m in sets:
        if m in seen: continue
        orb=set(translate(m,mp) for mp in perm); orbits.append(orb); seen|=orb
    print('num orbits',len(orbits), 'sizes', sorted(len(o) for o in orbits)[:3], sorted(len(o) for o in orbits)[-3:])
    neg=[idx[((-a)%7,(-b)%7)] for a,b in verts]
    def negmask(mask):
        m=0
        for i in range(49):
            if mask>>i&1: m|=1<<neg[i]
        return m
    cs=Counter(bin(m & negmask(m)).count('1') for m in sets)
    print('chirality |S cap -S| hist', dict(sorted(cs.items())))
    print('c=0 count', sum(1 for m in sets if (m & negmask(m))==0), 'neg-invariant', sum(1 for m in sets if m==negmask(m)))
    with open('980_optima.txt','w') as f:
        for m in sets: f.write(' '.join(str(i) for i in range(49) if m>>i&1)+'\n')
    np.save('980_optima.npy', np.array(sets,dtype=np.uint64))
    print('saved', len(sets))
