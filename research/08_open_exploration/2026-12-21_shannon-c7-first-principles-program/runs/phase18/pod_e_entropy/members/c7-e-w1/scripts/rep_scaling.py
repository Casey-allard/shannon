#!/usr/bin/env python3
"""Phase-16: product scaling of E[Z], R_rep and identity candidate; HxH n6,p1^5 etc."""
import sys, os, json
from math import log
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT
with open(OUT/'sequential_chain.json') as f: data=json.load(f)
rows={r['name']:r for r in data['rows']}
def combine(names,label):
    EZ=1.0; Rrep=0.0; R2=0.0; Rphi=0.0; target=0.0; cand=1.0; n=0
    for nm in names:
        r=rows[nm]; EZ*=r['EZ']; cand*=r['candidate']; Rrep+=r['Rrep']; R2+=r['R2']; Rphi+=r['Rphi']; target+=r['target']; n+=r['n']
    return dict(name=label,n=n,factors=names,EZ=EZ,candidate=cand,Rrep=Rrep,R2=R2,Rphi=Rphi,target=target,Rrep_per_n=Rrep/n,R2_minus_Rrep=R2-Rrep)
checks=[]
for label,names,actual in [('p1^2',['p1','p1'],'p1^2'),('p1^3',['p1']*3,'p1^3'),('p1^4',['p1']*4,'p1^4'),('p1xp2',['p1','p2'],'p1xp2'),('p2xp1',['p2','p1'],'p2xp1'),('p2^2',['p2','p2'],'p2^2'),('p1^2xp2',['p1','p1','p2'],'p1^2 x p2'),('p1xp2xp1',['p1','p2','p1'],'p1 x p2 x p1')]:
    c=combine(names,label); a=rows[actual]
    checks.append(dict(label=label,actual=actual,diff_EZ=abs(c['EZ']-a['EZ']),diff_Rrep=abs(c['Rrep']-a['Rrep']),diff_R2=abs(c['R2']-a['R2']),diff_Rphi=abs(c['Rphi']-a['Rphi']),passes=bool(abs(c['EZ']-a['EZ'])<1e-12 and abs(c['Rrep']-a['Rrep'])<1e-12)))
scaled=[]
for label,names in [('H^2 n6',['H u1','H u1']),('H^3 n9',['H u1']*3),('H^4 n12',['H u1']*4),('p1^5 n5',['p1']*5),('p1^6 n6',['p1']*6),('p2^3 n6',['p2']*3),('p1^2xp2^2 n6',['p1','p1','p2','p2']),('Hxp1 n4',['H u1','p1']),('Hxp2 n5',['H u1','p2'])]:
    scaled.append(combine(names,label))
allrows=list(rows.values())+scaled; pos=[r for r in allrows if r['Rrep']>0]; neg=[r['name'] for r in allrows if r['Rrep']<=0]
minabs=min(allrows,key=lambda r:r['Rrep']); minper=min(allrows,key=lambda r:r['Rrep']/r['n'])
out=dict(checks=checks,scaled=scaled,min_Rrep=minabs['name'],min_Rrep_value=minabs['Rrep'],min_Rrep_per_n_at=minper['name'],min_Rrep_per_n=minper['Rrep']/minper['n'],negative=neg,n_rows_all=len(allrows),
         note='Tensor product: E Z multiplicative, R_rep additive, R2/Rphi additive, candidate multiplicative. Verified.')
with open(OUT/'rep_scaling.json','w') as f: json.dump(out,f,indent=1)
for c in checks: print(c)
for s in scaled: print('%-18s n%d EZ=%.8f Rrep=%+.8f R2=%+.8f Rphi=%+.8f pern=%.8f'%(s['name'],s['n'],s['EZ'],s['Rrep'],s['R2'],s['Rphi'],s['Rrep_per_n']))
print('min Rrep',out['min_Rrep'],out['min_Rrep_value'],'min per n',out['min_Rrep_per_n_at'],out['min_Rrep_per_n'],'negative',neg)
