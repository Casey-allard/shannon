import itertools, json, math, numpy as np
from collections import Counter, defaultdict
p=7
D4=[x for x in itertools.product((-1,0,1),repeat=4)]
D4nonzero=[x for x in D4 if any(x)]
# projective lines: normalized first nonzero=1
lines=[]
for x in itertools.product(range(7),repeat=4):
    if all(v==0 for v in x): continue
    first=next(v for v in x if v!=0)
    if first!=1: continue
    lines.append(tuple(x))
print("total lines",len(lines))
D4set=set(tuple(v%7 for v in x) for x in D4nonzero)
def is_indep_line(h):
    for t in range(1,7):
        v=tuple((t*x)%7 for x in h)
        if v in D4set: return False
    return True
indep=[h for h in lines if is_indep_line(h)]
print("independent lines",len(indep),"hit lines",len(lines)-len(indep))
# B4 signed permutations group on coordinates
def signed_perms():
    for perm in itertools.permutations(range(4)):
        for signs in itertools.product((1,-1),repeat=4):
            yield perm,signs
grp=list(signed_perms())
print("signed perms",len(grp))
def act(h,g):
    perm,signs=g
    v=[(signs[i]*(h[perm[i]] if False else h[i]))%7 for i in range(4)] # careful: permutation
    return v
# define g acts: new coordinate i = signs[i]*h[perm[i]]
def act(h,g):
    perm,signs=g
    return tuple((signs[i]*h[perm[i]])%7 for i in range(4))
# normalize resulting vector (first nonzero1) to line canonical
def norm(v):
    v=[x%7 for x in v]
    for x in v:
        if x!=0:
            inv=pow(x,-1,7); return tuple((y*inv)%7 for y in v)
    return tuple(v)
indep_set=set(indep)
orbs=[]
unseen=set(indep)
while unseen:
    h=next(iter(unseen)); orb=set()
    for g in grp:
        hh=norm(act(h,g)); assert hh in indep_set, (hh,is_indep_line(hh))
        orb.add(hh)
    unseen-=orb; orbs.append((h,orb))
print("line orbits under B4 signed perms:",len(orbs))
for i,(rep,orb) in enumerate(orbs):
    print(i,"rep",rep,"size",len(orb))
# save
with open('outputs/line_orbits.json','w') as f: json.dump({'n_lines':len(lines),'n_indep':len(indep),'orbits':[{'rep':list(rep),'size':len(orb),'members':[list(x) for x in sorted(orb)]} for rep,orb in orbs]},f)
