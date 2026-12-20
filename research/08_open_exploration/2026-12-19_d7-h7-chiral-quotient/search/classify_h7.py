#!/usr/bin/env python3
"""Classify all B7/unit-scaling classes of nonzero v in Z7^7 with entries in {0,1,2,3}.

Canonical class = sorted absolute-coordinate multiset (represented in {0,1,2,3});
v is retained when H=<v> intersects the closed unit ball B1={0,±1}^7 only at 0
(otherwise coset expansion would create edges inside a selected coset).  The
quotient degree is the number of nonzero cosets hit by B1: |(H+B1)/H|-1.
"""
import itertools,json
from pathlib import Path
HERE=Path(__file__).resolve().parent
RES=HERE.parent/'results'; RES.mkdir(exist_ok=True)
classes=[v for v in itertools.combinations_with_replacement(range(4),7) if any(v)]
def valid(v):
    for c in range(1,7):
        h=tuple((c*x)%7 for x in v)
        if all(x in (0,1,6) for x in h): return False
    return True
def qdeg(v):
    H=[tuple((c*x)%7 for x in v) for c in range(7)]
    keys=set()
    for u in itertools.product((0,1,6),repeat=7):
        keys.add(min(tuple((u[i]+h[i])%7 for i in range(7)) for h in H))
    return len(keys)-1
rows=[]; invalid=[]
for v in classes:
    if not valid(v): invalid.append({'v':list(v),'support':sum(x!=0 for x in v)}); continue
    d=qdeg(v); s=sum(x!=0 for x in v)
    rows.append({'v':list(v),'support':s,'deg_sp':d,'closed_neigh_size':d+1,'full_support':s==7,'edges':117649*d//2})
rows.sort(key=lambda r:(r['deg_sp'],-r['support'],r['v']))
special=[(1,1,2,2,2,3,3),(1,2,2,2,3,3,3),(1,1,1,2,2,3,3)]
for i,r in enumerate(rows): r['rank_by_degree']=i+1
for t in special:
    for r in rows:
        if tuple(r['v'])==t: r['requested_extension']=True
out={'d':7,'n_raw_sorted_classes':len(classes),'n_nonzero':sum(any(v) for v in classes),
 'n_valid_non_degenerate':len(rows),'n_invalid_H_meets_B1':len(invalid),
 'n_full_support_valid':sum(r['full_support'] for r in rows),
 'n_deg_below_1900':sum(r['deg_sp']<1900 for r in rows),
 'degree_counts':{},'classes':rows,'invalid_classes':invalid,
 'special':special,'notes':'full-support valid classes min degree 2122; degree<1900 are low-support quotient-friendly classes'}
from collections import Counter
out['degree_counts']=dict(sorted(Counter(r['deg_sp'] for r in rows).items()))
(RES/'d7_h7_classes.json').write_text(json.dumps(out,indent=1)+'\n')
print(json.dumps({k:out[k] for k in ['n_raw_sorted_classes','n_valid_non_degenerate','n_full_support_valid','n_deg_below_1900','degree_counts']},indent=1))
print('lowest:',rows[:8])
print('special:',[r for r in rows if r.get('requested_extension')])
