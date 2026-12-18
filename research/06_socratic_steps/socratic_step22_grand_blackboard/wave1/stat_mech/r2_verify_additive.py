import numpy as np, json
from collections import Counter

verts=[(a,b) for a in range(7) for b in range(7)]
idx={v:i for i,v in enumerate(verts)}
sets=[]
for line in open('980_optima.txt'):
    sets.append(tuple(int(x) for x in line.split()))
print('loaded',len(sets))

# additive energy and sumset via integer convolution on Z7^2
def conv_stats(S):
    v=np.zeros((7,7),dtype=np.int64)
    for i in S: v[verts[i]]=1
    # 2D circular convolution via FFT (exact ints expected)
    F=np.fft.fft2(v); r=np.rint(np.fft.ifft2(F*F).real).astype(np.int64)
    Es=int((r**2).sum())
    ss=int((r>0).sum())
    return ss, Es
from collections import Counter
st=[conv_stats(S) for S in sets]
print('sumset dist', Counter(x[0] for x in st))
print('energy dist', Counter(x[1] for x in st))
combined=Counter(st)
for k,c in combined.items(): print('  (|S+S|,E)=',k,'count',c)

# Aut orbits under D7 wr S2 (translations x dihedral x swap)
def d7(a,b):
    x=(a-b)%7; return min(x,7-x)
# generators: tx: (a,b)->(a+1,b); ty: (a,b)->(a,b+1); neg: (a,b)->(-a,-b); swap; reflect a->a? (x->-x is in neg+trans)
def apply_perm(mask, mp):
    m=0
    for i in range(49):
        if mask>>i&1: m|=1<<mp[i]
    return m
def perms():
    out={}
    for name,fn in [('tx',lambda a,b:((a+1)%7,b)), ('ty',lambda a,b:(a,(b+1)%7)), ('neg',lambda a,b:((-a)%7,(-b)%7)), ('swap',lambda a,b:(b,a))]:
        out[name]=[idx[fn(*verts[i])] for i in range(49)]
    return out
P=perms()
masks=[sum(1<<i for i in S) for S in sets]
mmap={m:i for i,m in enumerate(masks)}
seen=set(); orbits=[]
for i,m in enumerate(masks):
    if i in seen: continue
    orb={i}; fr=[i]
    while fr:
        j=fr.pop()
        for nm,mp in P.items():
            k=mmap.get(apply_perm(masks[j],mp))
            if k is not None and k not in orb: orb.add(k); fr.append(k)
    orbits.append(orb); seen|=orb
print('Aut orbits:',len(orbits),'sizes',sorted(len(o) for o in orbits))
# cross-tab orbit vs (sumset,energy)
for oi,o in enumerate(orbits):
    c=Counter(st[i] for i in o); print(' orbit',oi,'size',len(o),dict(c))

# decomposition check for |S+S|=29 codes: is S=A+B nontrivially?
def decomposable(S):
    Ss=set(S)
    for asz in range(2,6):
        import itertools
        for A in itertools.combinations(S,asz):
            A=set(A)
            # for each s in S, choose b=s-a; need B such that A+B=S; test B={s-a0 for s in S} for a0 in A
            for a0 in A:
                B={ (verts[s][0]-verts[a0][0])%7*7 + (verts[s][1]-verts[a0][1])%7 for s in S }
                # vertex index for (u%7,v%7): need map; use idx of tuple
                B={idx[(( (verts[s][0]-verts[a0][0])%7), ((verts[s][1]-verts[a0][1])%7))] for s in S}
                if len(B)<2: continue
                if len(B)>20: continue
                sumset={idx[((verts[a][0]+verts[b][0])%7,(verts[a][1]+verts[b][1])%7)] for a in A for b in B}
                if sumset==Ss: return (len(A),len(B))
    return None
import random
for cls in [29,31]:
    ex=[i for i in range(980) if st[i][0]==cls][:20]
    res=[decomposable(sets[i]) for i in ex]
    print('sumset',cls,'decomp sample',res[:20])
