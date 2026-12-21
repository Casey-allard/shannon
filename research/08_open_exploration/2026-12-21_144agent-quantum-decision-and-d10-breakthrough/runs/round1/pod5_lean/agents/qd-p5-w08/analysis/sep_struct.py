import json, os, collections
here=os.path.dirname(os.path.abspath(__file__))
D=json.load(open(os.path.join(here,'decomp_data.json')))
sets={k:[tuple(x) for x in v] for k,v in D.items()}
def cyc(a,b): return min((a-b)%7,(b-a)%7)
def near(a,b): return cyc(a,b)<=1
def mask(vals): return sum(1<<v for v in vals)
def nearMask(m): # values b such that some a in m has cyc(a,b)<=1
    r=0
    for a in range(7):
        if (m>>a)&1:
            for b in range(7):
                if cyc(a,b)<=1: r|=1<<b
    return r
def analyze(S,k):
    groups=collections.defaultdict(list)
    for x in S: groups[x[:k]].append(x)
    keys=sorted(groups)
    stats=collections.Counter(); bad=[]
    for ia,ka in enumerate(keys):
        # within same key: find coord separating all pairs? For same bucket first k coords equal, need other coords.
        A=groups[ka]
        for ib in range(ia,len(keys)):
            kb=keys[ib]
            if ib==ia:
                # all pairs within same bucket, coords k..4
                coords=range(k,5)
                # include self? distinct pairs only; if bucket len1 no check needed
                if len(A)<=1: continue
                okcoords=[]
                for c in coords:
                    if all(not near(x[c],y[c]) for i,x in enumerate(A) for y in A[i+1:]): okcoords.append(c)
                if okcoords: stats['within_global_coord']+=1
                else: stats['within_no_coord']+=1; bad.append(('within',ka,len(A)))
            else:
                if not all(near(ka[j],kb[j]) for j in range(k)): continue
                B=groups[kb]; coords=range(k,5)
                okcoords=[]
                for c in coords:
                    if all(not near(x[c],y[c]) for x in A for y in B): okcoords.append(c)
                if okcoords: stats['cross_global_coord']+=1
                else:
                    # maybe no single coordinate but pairs count small
                    stats['cross_no_coord']+=1; bad.append(('cross',ka,kb,len(A),len(B)))
    print('set',S[:1],'k',k,'stats',stats,'bad count',len(bad),'bad sample',bad[:10])
    return bad
H=sets['H']; C1=sets['C1']; B0=sets['B0']
for nm,S in [('H',H),('C1',C1),('B0',B0)]:
    for k in [1,2,3]:
        analyze(S,k)
