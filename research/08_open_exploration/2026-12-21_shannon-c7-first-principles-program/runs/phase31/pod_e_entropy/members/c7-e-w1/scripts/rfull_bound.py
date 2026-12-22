#!/usr/bin/env python3
"""Phase-17 addition: R_full=-ln C_full-target where C_full=E_q[sum_y K_x(y)^2]
= candidate m^-2 sum p_x p_y^2 W_xy^2 (full-row collision, NOT E[Z]).
Test R_full<=R2, negative; per-x inequality at p2."""
import sys, os, json, math, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import OUT, U1, THETA, states, tensor_W
from phi_collision import collision
def rfull_row(r):
    C=r.get('candidate')
    if C is None: return None
    target=r['target']; n=r['n']; Rf=-math.log(C)-target
    return dict(name=r['name'],n=n,C_full=C,R_full=Rf,R_full_per_n=Rf/n,target=target,R2=r.get('R2'),Rrep=r.get('Rrep'),RJ=r.get('RJ'),Rphi=r.get('Rphi'),
                R_full_minus_R2=Rf-r['R2'],R_full_minus_Rrep=(Rf-r['Rrep'] if r.get('Rrep') is not None else None),R_full_minus_RJ=(Rf-r.get('RJ') if r.get('RJ') is not None else None))
def main():
    with open(OUT/'sequential_chain.json') as f: seq=json.load(f)
    with open(OUT/'brancha_rep.json') as f: br=json.load(f)
    with open(OUT/'rj_bound.json') as f: rj=json.load(f)
    rows=[]
    for r in seq['rows']+br['rows']:
        x=rfull_row(r)
        if x: rows.append(x)
    # add RJ for direct rows from rj_bound
    rjm={r['name']:r for r in rj['rows']}
    for r in rows:
        if r['name'] in rjm:
            r['RJ']=rjm[r['name']]['RJ']; r['R_full_minus_RJ']=r['R_full']-r['RJ']
    by={r['name']:r for r in rows}
    specs=[('H^2 n6',['H u1','H u1']),('H^3 n9',['H u1']*3),('H^4 n12',['H u1']*4),('p1^5 n5',['p1']*5),('p1^6 n6',['p1']*6),('p2^3 n6',['p2']*3),('p1^2xp2^2 n6',['p1','p1','p2','p2']),('Hxp1 n4',['H u1','p1']),('Hxp2 n5',['H u1','p2'])]
    scaled=[]
    for label,names in specs:
        rs=[by[nm] for nm in names]; n=sum(r['n'] for r in rs); C=1.0
        for r in rs: C*=r['C_full']
        target=sum(r['target'] for r in rs); Rf=-math.log(C)-target
        scaled.append(dict(name=label,n=n,C_full=C,R_full=Rf,R_full_per_n=Rf/n,target=target,R2=sum(r['R2'] for r in rs),Rrep=sum(r['Rrep'] for r in rs),Rphi=sum(r['Rphi'] for r in rs),R_full_minus_R2=Rf-sum(r['R2'] for r in rs)))
    allr=rows+scaled
    violations=[r['name'] for r in allr if r['R_full']>r['R2']+1e-12]
    neg=[r['name'] for r in allr if r['R_full']<=0]
    # per-x check at p2 n2 u1
    with open(OUT/'n2_minimizers.json') as f: J=json.load(f)
    p=np.array([o for o in J if abs(o['s']-U1)<1e-12][0]['p']); m=[o for o in J if abs(o['s']-U1)<1e-12][0]['m']; n=2; s=U1; st=states(2)
    S=[i for i,v in enumerate(p) if v>1e-14]; perx=[]
    for x in S:
        xd=st[x]; pairs=[]
        for off in itertools.product((0,1,-1),repeat=n):
            yd=tuple((xd[i]+off[i])%7 for i in range(n)); y=0
            for v in yd: y=y*7+v
            if p[y]<=1e-14: continue
            a=sum(1 for o in off if o!=0); pairs.append((yd,p[y]*(s**a)/m))
        Rx=sum(k*k for _,k in pairs); nRx=-math.log(Rx)
        # level0 C from full row
        arr=[0.0]*7
        for yd,k in pairs: arr[yd[0]]+=k
        C0=collision(arr); lhs0=-math.log(C0)
        # level1 C for each prefix y0
        lhs1=0.0; ElogZ=0.0
        for z in range(7):
            sub=[k for yd,k in pairs if yd[0]==z]; den=sum(sub)
            if den<=1e-16: continue
            a1=[0.0]*7
            for yd,k in pairs:
                if yd[0]==z: a1[yd[1]]+=k
            C1=collision([v/den for v in a1]); lhs1+=den*(-math.log(C1))
        lhs=lhs0+lhs1
        # E[-ln Z|x]=lhs0 + lhs1
        perx.append(dict(x=int(x),support_digits=[int(v) for v in xd],R_x=Rx,minus_ln_Rx=nRx,
                         sum_i_E_minuslnCi=lhs,E_minuslnZ=lhs,fail_sum=bool(lhs<nRx-1e-12)))
    # aggregate per-x check also via rows: R_full vs R2; count
    out=dict(rows=rows,scaled=scaled,violations_Rfull_gt_R2=violations,negative_Rfull=neg,
             perx_p2=perx,n_x_p2=len(perx),n_fail_p2=sum(1 for r in perx if r['fail_sum']),
             min_Rfull=min(allr,key=lambda r:r['R_full'])['name'],min_Rfull_value=min(allr,key=lambda r:r['R_full'])['R_full'],
             note='R_full=-ln C_full-target with C_full=E_q[sum_y K_x(y)^2]=m^-2 sum p_xp_y^2 W^2 (full-row collision, not E[Z]). Candidate inequality R_full<=R2 not guaranteed; test all rows. Per-x check at p2 compares sum_i E[-ln C_i|X=x] vs -ln R_x.')
    with open(OUT/'rfull_bound.json','w') as f: json.dump(out,f,indent=1)
    for r in rows:
        print('%-20s n%d Cfull=%.9f Rfull=%+.8f R2=%+.8f diffR2=%+.3e Rrep=%+.8f RJ=%s neg=%s'%(r['name'],r['n'],r['C_full'],r['R_full'],r['R2'],r['R_full']-r['R2'],r['Rrep'],('%.8f'%r['RJ'] if r.get('RJ') is not None else '-'),r['R_full']<=0))
    for r in scaled[:6]: print('%-18s n%d Cfull=%.8f Rfull=%+.8f R2=%+.8f diff=%+.2e'%(r['name'],r['n'],r['C_full'],r['R_full'],r['R2'],r['R_full']-r['R2']))
    print('viol Rfull>R2',violations,'neg',neg,'min',out['min_Rfull'],out['min_Rfull_value'])
    print('per-x p2 nfail',out['n_fail_p2'],'/',out['n_x_p2'],[(r['x'],round(r['sum_i_E_minuslnCi'],4),round(r['minus_ln_Rx'],4),r['fail_sum']) for r in perx if r['fail_sum']][:15])
if __name__=='__main__': main()
