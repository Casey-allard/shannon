import numpy as np, json, itertools
from collections import Counter

verts=[(a,b) for a in range(7) for b in range(7)]
idx={v:i for i,v in enumerate(verts)}
sets=[tuple(int(x) for x in line.split()) for line in open('980_optima.txt')]
masks=[sum(1<<i for i in S) for S in sets]
mmap={m:i for i,m in enumerate(masks)}
def apply_perm(mask, mp):
    m=0
    for i in range(49):
        if mask>>i&1: m|=1<<mp[i]
    return m
gens={
 'tx':[idx[((a+1)%7,b)] for a,b in verts],
 'ty':[idx[(a,(b+1)%7)] for a,b in verts],
 'r1':[idx[((-a)%7,b)] for a,b in verts],
 'r2':[idx[(a,(-b)%7)] for a,b in verts],
 'sw':[idx[(b,a)] for a,b in verts],
}
seen=set(); orbits=[]
for i,m in enumerate(masks):
    if i in seen: continue
    orb={i}; fr=[i]
    while fr:
        j=fr.pop()
        for nm,mp in gens.items():
            k=mmap.get(apply_perm(masks[j],mp))
            if k is not None and k not in orb: orb.add(k); fr.append(k)
    orbits.append(orb); seen|=orb
print('Aut orbits:',len(orbits),'sizes',sorted(len(o) for o in orbits))
sts=[None]*980
for i,S in enumerate(sets):
    v=np.zeros((7,7),dtype=np.int64)
    for j in S: v[verts[j]]=1
    F=np.fft.fft2(v); r=np.rint(np.fft.ifft2(F*F).real).astype(np.int64)
    sts[i]=(int((r>0).sum()), int((r**2).sum()))
for oi,o in enumerate(orbits):
    print(' orbit',oi,'size',len(o),dict(Counter(sts[i] for i in o)))

# decomposition check: S = B cup (B+d), d != 0, |B| >= 2
def has_two_translate_decomp(S):
    Ss=set(S)
    for d in range(1,49):
        # candidate B: choose from S; B must contain at least one of each pair {s, s-d}
        # brute force over 6-subsets of S (|B| = |S|/2 if pairs disjoint; could be |B|=6 for |S|=10)
        for B in itertools.combinations(S,6):
            Bs=set(B)
            U=Bs | {idx[((verts[b][0]+verts[d][0])%7,(verts[b][1]+verts[d][1])%7)] for b in B}
            if U==Ss: return d
    return None
c29=[i for i in range(980) if sts[i][0]==29]
c31=[i for i in range(980) if sts[i][0]==31]
res29=[has_two_translate_decomp(sets[i]) for i in c29[:30]]
print('sumset29 sample decomp d:',res29)
print('count found',sum(x is not None for x in res29),'/',len(res29))
res31=[has_two_translate_decomp(sets[i]) for i in c31[:10]]
print('sumset31 sample any decomp:',res31)
