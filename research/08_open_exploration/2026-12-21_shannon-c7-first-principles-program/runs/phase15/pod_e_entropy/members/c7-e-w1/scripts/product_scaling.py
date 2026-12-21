#!/usr/bin/env python3
"""Phase-14: verify product/multiplicative sequential scaling and compute n6+n5 cases."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT
with open(OUT/'sequential_chain.json') as f: data=json.load(f)
rows={r['name']:r for r in data['rows']}
def sumrows(names,label):
    rs=[rows[n] for n in names]; n=sum(r['n'] for r in rs)
    EC=sum((r['EC_levels'] for r in rs),[]); EHl=sum((r['EH_levels'] for r in rs),[]); EPl=sum((r['Ephi_levels'] for r in rs),[])
    Cmin=sum((r['Cmin'] for r in rs),[]); Cmax=sum((r['Cmax'] for r in rs),[])
    Ephi=sum(r['Ephi'] for r in rs); EH=sum(r['EH'] for r in rs); target=sum(r['target'] for r in rs); gap=sum(r['gap'] for r in rs)
    return dict(name=label,n=n,factors=names,EC_levels=EC,EH_levels=EHl,Ephi_levels=EPl,Cmin=Cmin,Cmax=Cmax,EH=EH,Ephi=Ephi,target=target,Rphi=Ephi-target,gap=gap,loss=EH-Ephi,
                Rphi_per_n=(Ephi-target)/n)
checks=[]
for label,names,actual in [
 ('p1^2=2p1',['p1','p1'],'p1^2'),('p1^3=3p1',['p1']*3,'p1^3'),('p1^4=4p1',['p1']*4,'p1^4'),
 ('p1xp2=p1+p2',['p1','p2'],'p1xp2'),('p2xp1=p2+p1',['p2','p1'],'p2xp1'),
 ('p2^2=2p2',['p2','p2'],'p2^2'),('p1^2xp2=2p1+p2',['p1','p1','p2'],'p1^2 x p2'),
 ('p1xp2xp1=2p1+p2',['p1','p2','p1'],'p1 x p2 x p1')]:
    s=sumrows(names,label); a=rows[actual]; d=abs(s['Rphi']-a['Rphi']); dE=abs(s['Ephi']-a['Ephi']); dH=abs(s['EH']-a['EH'])
    checks.append(dict(label=label,actual=actual,diff_Rphi=d,diff_Ephi=dE,diff_EH=dH,passes=bool(d<1e-10 and dE<1e-10 and dH<1e-10)))
scaled=[]
for label,names in [
 ('H^2 (HxH n6)',['H u1','H u1']),('H^3 n9',['H u1']*3),('H^4 n12',['H u1']*4),
 ('p1^5 n5',['p1']*5),('p1^6 n6',['p1']*6),('p2^3 n6',['p2']*3),
 ('p1^2 x p2^2 n6',['p1','p1','p2','p2']),('H x p1 n4',['H u1','p1']),
 ('H x p2 n5',['H u1','p2']),('H^2 at s=.6?',['H s=.6','H s=.6'])]:
    scaled.append(sumrows(names,label))
allrows=list(rows.values())+scaled
pos=[r for r in allrows if r['Rphi']>0]; neg=[r for r in allrows if r['Rphi']<=0]
minabs=min(pos,key=lambda r:r['Rphi']); minper=min(pos,key=lambda r:r['Rphi']/r['n'])
out=dict(product_checks=checks,scaled=scaled,min_Rphi=minabs['name'],min_Rphi_value=minabs['Rphi'],min_Rphi_per_n=minper['Rphi']/minper['n'],min_Rphi_per_n_at=minper['name'],negative=[r['name'] for r in neg],n_rows_all=len(allrows),
         note='Product factorization: sequential Rphi, Ephi, EH, target, gap are additive under tensor products; per-level stats concatenate. All tested/scaled Rphi positive; min H u1 .15249066 absolute, per n .05083022 (H^m same). No Rphi<=0 found.')
with open(OUT/'product_scaling.json','w') as f: json.dump(out,f,indent=1)
for c in checks: print(c)
for s in scaled[:8]: print('%-18s n%d Ephi=%.6f target=%.6f Rphi=%+.6f EH=%.6f gap=%.6f loss=%.6f Rphi/n=%.6f'%(s['name'],s['n'],s['Ephi'],s['target'],s['Rphi'],s['EH'],s['gap'],s['loss'],s['Rphi_per_n']))
print('min Rphi',out['min_Rphi'],out['min_Rphi_value'],'min per n',out['min_Rphi_per_n_at'],out['min_Rphi_per_n'],'negative',out['negative'])
