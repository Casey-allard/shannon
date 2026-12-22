#!/usr/bin/env python3
"""Exact Decimal distribution p0,p+-1,p+-2,p+-3 and gains G_A for best
functionals found, evaluated on the full signed-ternary D_B rows.
Z = 1 + 2 sum_pairs u^wt, u = 1/(2 cos(pi/7))."""
import json
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; RUNS=HERE.parents[4]
P100=RUNS/'phase100/pod_e_entropy/members/c7-e-w2/outputs'
getcontext().prec=100
U=Decimal('0.554958132087371191422194871006410481067288862470910089376025968205157535942905361850837894783854087302506')
delta21=Decimal('0.000595336259903839194249886735766955966240627310743850445339189710004103286499')
loss2_21=Decimal('0.07895234525637385'); loss3_21=Decimal('0.12407636167606295')
delta12=Decimal('0.0035518952554371985'); loss2_12=Decimal('0.09552743160466637'); loss3_12=Decimal('0.12033793581884877')
pstar=Decimal('0.5260475418008435153238273859896598040768669968576175172599212397134607949558099360410617960977417861212143994875138469084347603506549491425521770699435968759402828305220583468712')
out={}
for name in ['n21','n24new','n30new']:
    Dn=np.load(P100/f'D_{name}.npz'); D=Dn['D'].astype(np.int64)%7; wt=Dn['wt'].astype(np.int64)
    sd=np.where(D>3,D-7,D).astype(np.int64)
    P=np.load(OUT/f'pairs_{name}.npz'); piv=P['piv']
    # exact Z from pair weight enumerator
    vals,cnt=np.unique(P['w'].astype(int),return_counts=True)
    Z=Decimal(1)+Decimal(2)*sum(Decimal(int(c))*U**int(a) for a,c in zip(vals,cnt))
    def evaluate(a_spec):
        r=np.zeros(len(sd),dtype=np.int64)
        for idx,val in a_spec: r=(r+int(val)*sd[:,int(idx)])%7
        nums={c:Decimal(0) for c in range(7)}
        for c in range(7):
            mask=(r==c)
            if mask.any():
                ws,cnts=np.unique(wt[mask],return_counts=True)
                nums[c]=sum(Decimal(int(cc))*U**int(ww) for ww,cc in zip(ws,cnts))
        p={c:nums[c]/Z for c in range(7)}
        assert abs(sum(p.values())-1)<Decimal('1e-90')
        p0=p[0]; pp=p[1]+p[6]; p2=p[2]+p[5]; p3=p[3]+p[4]
        G21=delta21*pp-loss2_21*p2-loss3_21*p3
        G12=delta12*pp-loss2_12*p2-loss3_12*p3
        return dict(p0=str(p0)[:60],p1=str(p[1])[:60],p6=str(p[6])[:60],p2=str(p2)[:60],p3=str(p3)[:60],
                    pp=str(pp)[:60],pp_f=float(pp),p2_f=float(p2),p3_f=float(p3),
                    G21=str(G21)[:40],G21_f=float(G21),G12=str(G12)[:40],G12_f=float(G12),
                    above_pstar=bool(pp>pstar),margin_pstar=str(pp-pstar)[:30])
    rec={'Z':str(Z)[:60],'d':int(P['v'].shape[1]),'Mpairs':int(P['v'].shape[0]),'pstar':str(pstar)[:40]}
    # candidates: coordinate from G-opt json, and best p+ json from searches
    for tag,jf in [('best_G','searchpiv_%s_m1.json'%name),('best_pp','searchpiv_%s_m0.json'%name),('best_pp_greedy','search_%s_m0.json'%name)]:
        f=OUT/jf
        if not f.exists(): continue
        j=json.load(open(f))
        # pivot-chart t -> ambient a on piv columns; greedy-chart t -> greedy basis combination not used here
        if tag=='best_pp_greedy': continue
        t=j['t']; a_spec=[(int(piv[k]),int(t[k])) for k in range(len(t)) if int(t[k])%7]
        rec[tag]={'source':jf,'t_pivot':t,'ambient_a':a_spec,'eval':evaluate(a_spec)}
    # explicit ambient candidates from independent exhaustive support-<=4 (all coefficients)
    sf=OUT/f'support4_all_{name}.json'
    if sf.exists():
        j=json.load(open(sf)); S=j['best_S']; a=j['best_a']
        a_spec=[(int(s),int(v)) for s,v in zip(S,a) if int(v)%7]
        rec['support4_exhaustive']={'S':S,'a':a,'ambient_a':a_spec,'eval':evaluate(a_spec)}
    # coordinate functional maximum gain: try all ambient coordinates, G using exact p_+ (p2=p3=0)
    bestcoord=None
    for jc in range(D.shape[1]):
        e=evaluate([(jc,1)])
        if bestcoord is None or e['G21_f']>bestcoord['eval']['G21_f']: bestcoord={'ambient_a':[(jc,1)],'eval':e}
    rec['best_coordinate']=bestcoord
    out[name]=rec
    print('===',name,'Z',rec['Z'][:40],flush=True)
    for tag in ['best_pp','best_G','support4_exhaustive','best_coordinate']:
        if tag in rec:
            e=rec[tag]['eval']; print(' ',tag,rec[tag].get('ambient_a'),'pp',e['pp'][:40],'p2',e['p2'][:30],'p3',e['p3'][:30],'G21',e['G21'][:25],'above',e['above_pstar'],flush=True)
with open(OUT/'05_exact_decimal.json','w') as f: json.dump(out,f,indent=1)
