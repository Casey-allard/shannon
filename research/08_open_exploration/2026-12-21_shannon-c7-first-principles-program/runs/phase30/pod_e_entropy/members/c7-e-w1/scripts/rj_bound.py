#!/usr/bin/env python3
"""Phase-17: R_J = sum_i -ln(E C_i) - target <= R2 by per-level Jensen.
Compute per-coordinate E C_i, -ln E C_i, target/n share; compare R_J/Rrep/R2/Rphi;
scaled products additive; find min/negative."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT

def rj_row(r):
    EC=r.get('EC_levels'); 
    if EC is None: return None
    rj=[-math.log(c) for c in EC]; target=r['target']; n=r['n']; RJ=sum(rj)-target
    return dict(name=r['name'],n=n,s=r.get('s'),kind=r.get('kind',''),EC_levels=[float(c) for c in EC],rj_levels=rj,
                target=target,target_share=target/n,margins_level=[rj[i]-target/n for i in range(n)],
                RJ=RJ,R_J_per_n=RJ/n,EZ=r.get('EZ'),Rrep=r.get('Rrep'),R2=r.get('R2'),Rphi=r.get('Rphi'),
                RJ_minus_R2=RJ-r['R2'],RJ_minus_Rrep=(RJ-r['Rrep'] if r.get('Rrep') is not None else None),
                RJ_minus_Rphi=(RJ-r['Rphi'] if r.get('Rphi') is not None else None),
                Jensen_level_gap=sum((r['ER2_levels'][i] if 'ER2_levels' in r else 0)+math.log(EC[i]) for i in range(n)) if 'ER2_levels' in r else None)
def main():
    with open(OUT/'sequential_chain.json') as f: seq=json.load(f)
    with open(OUT/'brancha_rep.json') as f: br=json.load(f)
    rows=[]
    for r in seq['rows']+br['rows']:
        x=rj_row(r); 
        if x: rows.append(x)
    # product scaling from direct rows
    by={r['name']:r for r in rows}
    scaled_specs=[('H^2 n6',['H u1','H u1']),('H^3 n9',['H u1']*3),('H^4 n12',['H u1']*4),('p1^5 n5',['p1']*5),('p1^6 n6',['p1']*6),('p2^3 n6',['p2']*3),('p1^2xp2^2 n6',['p1','p1','p2','p2']),('Hxp1 n4',['H u1','p1']),('Hxp2 n5',['H u1','p2'])]
    scaled=[]
    for label,names in scaled_specs:
        rs=[by[nm] for nm in names]; n=sum(r['n'] for r in rs); EC=sum((r['EC_levels'] for r in rs),[]); rj=sum((r['rj_levels'] for r in rs),[])
        target=sum(r['target'] for r in rs); RJ=sum(rj)-target
        scaled.append(dict(name=label,n=n,factors=names,EC_levels=EC,rj_levels=rj,target=target,target_share=target/n,margins_level=[rj[i]-target/n for i in range(n)],
                           RJ=RJ,R_J_per_n=RJ/n,Rrep=sum(r['Rrep'] for r in rs),R2=sum(r['R2'] for r in rs),Rphi=sum(r['Rphi'] for r in rs)))
    # verify tensor additivity on enumerated product rows
    checks=[]
    for label,names,actual in [('p1^2',['p1','p1'],'p1^2'),('p1^3',['p1']*3,'p1^3'),('p1^4',['p1']*4,'p1^4'),('p1xp2',['p1','p2'],'p1xp2'),('p2xp1',['p2','p1'],'p2xp1'),('p2^2',['p2','p2'],'p2^2'),('p1^2xp2',['p1','p1','p2'],'p1^2 x p2'),('p1xp2xp1',['p1','p2','p1'],'p1 x p2 x p1')]:
        s=sum(by[nm]['RJ'] for nm in names); a=by[actual]['RJ']; checks.append(dict(label=label,actual=actual,diff=abs(s-a),passes=bool(abs(s-a)<1e-12)))
    allr=rows+scaled
    neg=[r['name'] for r in allr if r['RJ']<=0]
    minabs=min(allr,key=lambda r:r['RJ']); minper=min(allr,key=lambda r:r['RJ']/r['n'])
    viol=[r['name'] for r in allr if r['RJ']>r['R2']+1e-12]
    out=dict(rows=rows,scaled=scaled,product_checks=checks,negative_RJ=neg,violations_RJ_gt_R2=viol,min_RJ=minabs['name'],min_RJ_value=minabs['RJ'],min_RJ_per_n_at=minper['name'],min_RJ_per_n=minper['RJ']/minper['n'],
             note='R_J=sum_i -ln E C_i - target; per-level Jensen gives -ln E C_i <= E[-ln C_i], so R_J<=R2. Not ordered vs R_rep.')
    with open(OUT/'rj_bound.json','w') as f: json.dump(out,f,indent=1)
    for r in rows:
        print('%-20s n%d EC=%s rj_i=%s RJ=%+.8f Rrep=%+.8f R2=%+.8f Rphi=%+.8f RJ<=R2:%s'%(r['name'],r['n'],[round(x,6) for x in r['EC_levels']],[round(x,6) for x in r['rj_levels']],r['RJ'],r['Rrep'],r['R2'],r['Rphi'],r['RJ']<=r['R2']+1e-12))
    for s in scaled[:6]: print('%-18s n%d RJ=%+.8f Rrep=%+.8f R2=%+.8f Rphi=%+.8f'%(s['name'],s['n'],s['RJ'],s['Rrep'],s['R2'],s['Rphi']))
    print('min RJ',out['min_RJ'],out['min_RJ_value'],'min per n',out['min_RJ_per_n_at'],out['min_RJ_per_n'],'negative',neg,'viol',viol,'checks',all(c['passes'] for c in checks))
if __name__=='__main__': main()
