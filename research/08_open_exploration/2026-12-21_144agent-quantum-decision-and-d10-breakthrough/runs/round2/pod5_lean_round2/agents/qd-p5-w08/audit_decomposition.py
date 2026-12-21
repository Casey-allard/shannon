#!/usr/bin/env python3
"""Independent exact Python audit for the d10 M=134753 9-rectangle decomposition."""
import json, os, collections, hashlib
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
wpath=os.path.join(CAMP,'runs','round1','pod3_lower_bound','agents','qd-p3-w02','witness_d10_M134753_canonicalPS.json')
with open(wpath) as f: d=json.load(f)
with open(wpath,'rb') as f: sha=hashlib.sha256(f.read()).hexdigest()
pts=[tuple(p) for p in d['points']]
rows=collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
grp=collections.defaultdict(set)
for h,f in rows.items(): grp[frozenset(f)].add(h)
groups=sorted(grp.items(), key=lambda kv:(-len(kv[0]),-len(kv[1]),sorted(kv[1])[0]))
rects=[(sorted(hs),sorted(list(f))) for f,hs in groups]
def near(a,b): return all(min((a[k]-b[k])%7,(b[k]-a[k])%7)<=1 for k in range(5))
def conflicts(A,B,same=False):
    if same:
        return sum(1 for i in range(len(A)) for j in range(i+1,len(A)) if near(tuple(A[i]),tuple(A[j])))
    return sum(1 for a in A for b in B if near(tuple(a),tuple(b)))
U=set()
for H,F in rects:
    for a in H:
        for b in F: U.add(a+b)
sep=[]
for i in range(9):
    for j in range(i+1,9):
        Hi,Fi=rects[i]; Hj,Fj=rects[j]
        cH=conflicts(Hi,Hj); cF=conflicts(Fi,Fj)
        sep.append({'i':i,'j':j,'Hconf':cH,'Fconf':cF,'separated':bool(cH==0 or cF==0),
                    'Hpairs':len(Hi)*len(Hj),'Fpairs':len(Fi)*len(Fj)})
res={
 'seed_path':'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json',
 'seed_sha256':sha,'claimed_M':d['claimed_M'],'materialized_len':len(pts),'distinct_len':len(set(pts)),
 'num_rectangles':len(rects),
 'rectangles':[{'i':i,'H_size':len(H),'F_size':len(F),'product':len(H)*len(F)} for i,(H,F) in enumerate(rects)],
 'product_sum':sum(len(H)*len(F) for H,F in rects),
 'union_size':len(U),'union_equals_seed':U==set(pts),
 'factor_internal_conflicts':{'H%d'%i:conflicts(H,H,True) for i,(H,F) in enumerate(rects)} |
   {'F%d'%i:conflicts(F,F,True) for i,(H,F) in enumerate(rects)},
 'all_factor_internal_zero':all(conflicts(H,H,True)==0 and conflicts(F,F,True)==0 for H,F in rects),
 'all_36_rect_pairs_separated':all(s['separated'] for s in sep),
 'rectangle_pair_separations':sep,
 'small_factor_sizes_le_9':{'H%d'%i:len(rects[i][0]) for i in [2,3,4,5]} | {'F%d'%i:len(rects[i][1]) for i in [6,7,8]},
}
with open(os.path.join(HERE,'audit_decomposition.json'),'w') as f: json.dump(res,f,indent=2); f.write('\n')
print('audit ok:',res['union_equals_seed'],res['product_sum'],res['all_factor_internal_zero'],res['all_36_rect_pairs_separated'])
