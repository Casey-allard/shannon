#!/usr/bin/env python3
"""Independent exact Python audit: rebuild the five rectangle factor lists
from seeds, verify their union equals seeds/d10_M134705.json exactly, verify
all factor/cross conditions, and emit audit_decomposition.json."""
import collections, hashlib, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
CAMP = os.path.abspath(os.path.join(HERE, '..','..','..','..','..'))
with open(os.path.join(CAMP,'seeds','d5_M367.txt')) as f:
    d5 = [tuple(map(int,l.split())) for l in f if l.strip()]
with open(os.path.join(CAMP,'seeds','d10_M134705.json')) as f:
    d10 = json.load(f)
with open(os.path.join(CAMP,'seeds','d10_M134705.json'),'rb') as f:
    seed_sha = hashlib.sha256(f.read()).hexdigest()
A=set(d5); pts=[tuple(p) for p in d10['points']]
rows=collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
H={a for a in A if len(rows[a])==363}; E=A-H
C1=rows[next(iter(E))]; assert all(rows[e]==C1 for e in E)
B0={r for r in rows if rows[r]==E}
F={r for r in rows if len(rows[r])==9}; G=rows[next(iter(F))]; assert all(rows[f]==G for f in F)
Gp={r for r in rows if len(rows[r])==4 and rows[r]!=E}
X={tuple((a[i]+(0,0,0,6,0)[i])%7 for i in range(5)) for a in A}
def near(a,b): return all(min((a[i]-b[i])%7,(b[i]-a[i])%7)<=1 for i in range(5))
rects=[('HH',H,H),('EC1',E,C1),('B0E',B0,E),('FG',F,G),('GpF',Gp,F)]
U=set()
for nm,a,b in rects:
    for x in a:
        for y in b: U.add(x+y)
assert U==set(pts) and len(U)==134705
factors={'H':H,'E':E,'C1':C1,'B0':B0,'F':F,'G':G,'Gp':Gp}
def conflicts(S,T=None):
    if T is None:
        L=sorted(S); return sum(1 for i in range(len(L)) for j in range(i+1,len(L)) if near(L[i],L[j]))
    return sum(1 for x in S for y in T if near(x,y))
res={
 'seed_sha256':seed_sha,'claimed_M':d10['claimed_M'],'materialized_len':len(pts),
 'union_size':len(U),'union_equals_seed':U==set(pts),
 'factor_sizes':{k:len(v) for k,v in factors.items()},
 'factor_internal_conflicts':{k:conflicts(v) for k,v in factors.items()},
 'cross_conflicts':{f'{a}-{b}':conflicts(factors[a],factors[b]) for a,b in
    [('H','E'),('H','F'),('E','B0'),('C1','G'),('C1','F'),('E','G'),('B0','Gp'),('F','Gp')]},
 'subset_relations':{
   'E_subset_A':E<=A,'H_subset_A':H<=A,
   'C1_subset_X':C1<=X,'B0_subset_X':B0<=X,'G_subset_X':G<=X,'Gp_subset_X':Gp<=X},
 'translate_shortcut':{'X_equals_A_plus_00060': X=={tuple((a[i]+(0,0,0,6,0)[i])%7 for i in range(5)) for a in A},
   'B0_C1_G_Gp_translate_subset_A_by_00010': all({tuple((p[i]+(0,0,0,1,0)[i])%7 for i in range(5)) for p in factors[nm]}<=A for nm in ['B0','C1','G','Gp'])},
 'rectangle_sizes':{'HH':len(H)*len(H),'EC1':len(E)*len(C1),'B0E':len(B0)*len(E),'FG':len(F)*len(G),'GpF':len(Gp)*len(F)},
 'total_expected':len(H)*len(H)+len(E)*len(C1)+len(B0)*len(E)+len(F)*len(G)+len(Gp)*len(F),
}
with open(os.path.join(HERE,'audit_decomposition.json'),'w',encoding='utf-8') as f:
    json.dump(res,f,indent=2); f.write('\n')
print(json.dumps(res,indent=1))
