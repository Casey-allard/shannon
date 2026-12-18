#!/usr/bin/env python3
"""Compare theta-face LP difference profile with exact optima, over B2 difference orbits."""
import numpy as np, itertools, json

q=7
D='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/'
lp=json.load(open(D+'delsarte_lp_n2.json'))
allr=np.load(D+'r_all980.npy')  # (980,49)
# B2 orbits on difference vectors: d -> (perm, signs)
def b2(d):
    out=set()
    for p in [(0,1),(1,0)]:
        a,b=d[p[0]],d[p[1]]
        for s0 in (1,-1):
            for s1 in (1,-1):
                out.add(((s0*a)%q,(s1*b)%q))
    return frozenset(out)
# orbit classes
orbits={}
for i in range(49):
    d=(i//7,i%7)
    key=b2(d)
    orbits.setdefault(key,set()).add(i)
print('num B2 orbits',len(orbits))
# LP value per difference index: from a dict (classes chosen as reps ± classes)
lpv=np.zeros(49)
for k,v in lp['a'].items():
    a=tuple(eval(k)); b=((-a[0])%q,(-a[1])%q)
    lpv[a[0]*7+a[1]]=v; lpv[b[0]*7+b[1]]=v
meanr=allr.mean(0)/10.0   # mean a_t = r/M
rows=[]
for key,idxs in orbits.items():
    idxs=sorted(idxs)
    rows.append(dict(rep=idxs[0], size=len(idxs), lp=float(lpv[idxs].mean()), exact=float(meanr[idxs].mean()),
                     exact_min=float(meanr[idxs].min()), exact_max=float(meanr[idxs].max()),
                     zero_exact=bool(np.all(allr[:,idxs]==0))))
rows.sort(key=lambda x:-x['lp'])
print('%3s %5s %8s %8s %8s %8s %5s'%('rep','size','lp','exact','exmin','exmax','zero'))
for r in rows:
    print('%3d %5d %8.4f %8.4f %8.4f %8.4f %5s'%(r['rep'],r['size'],r['lp'],r['exact'],r['exact_min'],r['exact_max'],r['zero_exact']))
print('LP support size',sum(1 for i in range(49) if lpv[i]>1e-9),'exact mean support', (allr>0).sum(1).mean())
print('# diff types with LP>0 exact=0:', sum(1 for r in rows if r['lp']>1e-6 and r['exact']==0))
print('# diff types with LP=0 exact>0:', sum(1 for r in rows if r['lp']<1e-6 and r['exact']>0))
np.save(D+'lp_profile_49.npy', lpv)
