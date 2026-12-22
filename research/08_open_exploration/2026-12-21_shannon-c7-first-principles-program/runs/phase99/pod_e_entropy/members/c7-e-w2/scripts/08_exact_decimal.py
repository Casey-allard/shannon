#!/usr/bin/env python3
"""p99-w2: exact 150-digit Decimal identities for n42/n63 structured candidates.
Inputs: Phase97 w2 exact tokens (n21 R0,Rt,q0,qt), Phase95/96 Decimal n42 record.
"""
import json, sys
from decimal import Decimal, getcontext
from pathlib import Path
getcontext().prec=200
sdir=Path(__file__).resolve().parent
W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P97W2=runs/'phase97'/'pod_e_entropy'/'members'/'c7-e-w2'
tok=json.loads((P97W2/'outputs'/'02_exact_tokens.json').read_text())
D=Decimal
A21=tok['A']['21']
R0=D(A21['R0']['R_phi']); Rt=D(A21['Rt']['R_phi']); delta=R0-Rt
q0=[D(x) for x in A21['q0']]; qt=[D(x) for x in A21['qt']]
# verify tokens q lists vs R0['q'] etc
q0b=[D(x) for x in A21['R0']['q']]; qtb=[D(x) for x in A21['Rt']['q']]
assert all(a==b for a,b in zip(q0,q0b)) and all(a==b for a,b in zip(qt,qtb))
pstar=q0[13]/(1-(qt[13]-q0[13]))
lam13=qt[13]-q0[13]
gamma21=(R0-delta*pstar)/21
print('R0',R0); print('Rt',Rt); print('delta',delta); print('lam13',lam13); print('pstar',pstar); print('gamma21',gamma21)
# Phase97 exact n63 record string from brief/phase97 outputs
# find exact n63 in phase97 w1 outputs maybe exact strings? use record from brief
R63_P97_str="2.840086430179001913150929902594562010882634432405082445014439085398930739861532201201848954060943990128551669766057854793317448386584210267104208297155548712275916120096162181809465077971936504731835622293197581864204878669537742589144923319197615278315530470237422"
R63_P97=D(R63_P97_str)
# exact n42 record (j42=10) from Phase95 RECORDS95[42] (in lib96)
REC42="1.893499825435048557702879896159101859081262841030536680751791112226854645884084453098111133950700164174249960271195486653864182664035467580959117791324345808235543637689"
R42_0=D(REC42)
q10_0=q0[10] # equals qt10? check
print('q0[10]-qt[10]',q0[10]-qt[10], 'q0[10]',q0[10])
print('q0[13]',q0[13],'qt[13]',qt[13])
# n42 zero coset x-block coord13 marginal nonzero probability (mixture)
q34=(1-q0[10])*q0[13]+q0[10]*qt[13]
print('q_n42[34]',q34)
R63_0_base=R42_0+R0-delta*q34
print('R63_0_base exact',R63_0_base)
print('diff vs Phase97 exact n63 record',R63_0_base-R63_P97)
Rmin_base=R63_0_base-delta
print('Rmin_base',Rmin_base,'delta63base',R63_0_base-Rmin_base)
print('gamma63base(p*)',(R63_0_base-delta*pstar)/63)
print('diff gamma63base-gamma21',(R63_0_base-delta*pstar)/63-gamma21)
print('ideal_base',Rmin_base/63,'diff vs gamma21',Rmin_base/63-gamma21)
print('req p base',(R63_0_base-63*gamma21)/delta)
# n42 j13 exact
R42j13_0=2*R0-delta*q0[13]
R42j13_min=2*R0-delta*(1+qt[13])
d42j13=R42j13_0-R42j13_min
print('\n--- n42 j42=13 ---')
print('R42_0',R42j13_0); print('R42_min',R42j13_min); print('delta',d42j13)
print('eff at p*',R42j13_0-d42j13*pstar,'42gamma21',42*gamma21,'diff',R42j13_0-d42j13*pstar-42*gamma21)
print('ideal',R42j13_min/42,'diff vs gamma21',R42j13_min/42-gamma21)
print('req p',(R42j13_0-42*gamma21)/d42j13,'vs p*',pstar)
# n63 (j42=13,j63=13) exact
R63_0_tie=3*R0-2*delta*q0[13]
R63_min_tie=3*R0-delta*(1+2*qt[13])
d63tie=R63_0_tie-R63_min_tie
print('\n--- n63 (j42=13,j63=13) ---')
print('R63_0',R63_0_tie); print('R63_min',R63_min_tie); print('delta',d63tie)
print('delta/delta21',d63tie/delta)
print('eff at p*',R63_0_tie-d63tie*pstar,'63gamma21',63*gamma21,'diff',R63_0_tie-d63tie*pstar-63*gamma21)
print('ideal',R63_min_tie/63,'diff vs gamma21',R63_min_tie/63-gamma21)
print('req p',(R63_0_tie-63*gamma21)/d63tie,'vs p*',pstar)
# n42 j generic (j42=j, B=n21) exact
print('\n--- n42 all z j exact ideal/eff difference coefficient ---')
n42tab={}
for j in range(21):
    R0j=2*R0-delta*q0[j]
    Rminj=2*R0-delta*(1+qt[j])
    dj=R0j-Rminj
    eff=R0j-dj*pstar
    n42tab[j]=dict(R0=str(R0j),Rmin=str(Rminj),delta=str(dj),
                   eff=str(eff),dg=str(eff-42*gamma21),
                   ideal=str(Rminj/42),ideal_gap=str(Rminj/42-gamma21),
                   reqp=str((R0j-42*gamma21)/dj))
print('n42 j13 dg',n42tab[13]['dg'])
# n63 j42=10 j63 z generic exact
print('\n--- n63 j42=10 j63=z j exact (min at t=+-t*) ---')
n63tab={}
for j in range(21):
    R0j=R42_0+R0-delta*q0[j]
    Rminj=(R0-delta)+(R0-delta*q0[10])+(R0-delta*qt[j]) # R21(t*)+M10(t*)+Mj(t*)
    dj=R0j-Rminj
    eff=R0j-dj*pstar
    n63tab[j]=dict(R0=str(R0j),Rmin=str(Rminj),delta=str(dj),
                   eff=str(eff),dg=str(eff-63*gamma21),
                   ideal=str(Rminj/63),ideal_gap=str(Rminj/63-gamma21),
                   reqp=str((R0j-63*gamma21)/dj),
                   diff_to_delta='')
print('j13 delta ratio',D(n63tab[13]['delta'])/delta,'j15',D(n63tab[15]['delta'])/delta)
print('j13 ideal gap',n63tab[13]['ideal_gap'],'j15 ideal gap',n63tab[15]['ideal_gap'],'j4',n63tab[4]['ideal_gap'])
# check best ideal gap among z
besti=min(range(21),key=lambda j:D(n63tab[j]['ideal_gap']))
print('best ideal gap j',besti,n63tab[besti]['ideal_gap'])
# check n63 min formula for j=0..20 matches float scan04 within tolerance (compare D(R0)-...)
# Save exact strings
res=dict(pstar=str(pstar),gamma21=str(gamma21),R0=str(R0),Rt=str(Rt),delta21=str(delta),
         q0=[str(x) for x in q0],qt=[str(x) for x in qt],
         R42_0=str(R42_0),R63_P97=str(R63_P97),
         baseline=dict(R63_0=str(R63_0_base),diff_vs_P97=str(R63_0_base-R63_P97),
                       Rmin=str(Rmin_base),delta=str(delta),
                       gamma_eff=str((R63_0_base-delta*pstar)/63),
                       dg=str((R63_0_base-delta*pstar)/63-gamma21),
                       ideal=str(Rmin_base/63),ideal_gap=str(Rmin_base/63-gamma21),
                       reqp=str((R63_0_base-63*gamma21)/delta)),
         n42_j13=dict(R0=str(R42j13_0),Rmin=str(R42j13_min),delta=str(d42j13),
                      eff=str(R42j13_0-d42j13*pstar),dg=str(R42j13_0-d42j13*pstar-42*gamma21),
                      ideal=str(R42j13_min/42),ideal_gap=str(R42j13_min/42-gamma21),
                      reqp=str((R42j13_0-42*gamma21)/d42j13)),
         n63_tie=dict(R0=str(R63_0_tie),Rmin=str(R63_min_tie),delta=str(d63tie),
                      eff=str(R63_0_tie-d63tie*pstar),dg=str(R63_0_tie-d63tie*pstar-63*gamma21),
                      ideal=str(R63_min_tie/63),ideal_gap=str(R63_min_tie/63-gamma21),
                      reqp=str((R63_0_tie-63*gamma21)/d63tie)),
         n42_all=n42tab,n63_j42_10_z=n63tab)
(OUT/'08_exact_decimal.json').write_text(json.dumps(res,indent=1))
