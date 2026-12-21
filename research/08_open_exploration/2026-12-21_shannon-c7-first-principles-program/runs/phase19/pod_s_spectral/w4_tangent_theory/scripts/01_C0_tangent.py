#!/usr/bin/env python3
"""Phase 19 / w4: tangent reduction R_full>=0 -> Q_C0, ranges, optimal C0 and intervals."""
import json,math,pathlib
from scipy.optimize import brentq
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_C0_tangent.json'
P=7;U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1);LN=math.log(1/U1)
# values from phase18
pts={
 'H_n3':{'C':0.5878471827791356,'T':0.4500370470057173,'target':0.4500370470057173},
 'uniform_n3':{'C':0.04782975177619159,'T':0.929309178658112},
 'p1cube':{'C':0.35751384049063084,'T':0.41358149273835665},
 'HxH_n6':{'C':0.5878471827791356**2,'T':2*0.4500370470057173},
 'p_outer_n6':{'C':0.017538288827894415,'T':1.8586183573162247},
}
for k,v in pts.items():
    v['Rfull']=-math.log(v['C'])-v['T']
    # L(c)=1-ln c - C/c -T; roots around C where R>0
    f=lambda c: 1-math.log(c)-v['C']/c-v['T']
    lo=None; hi=None
    # find brackets adaptive
    for x in [1e-6,1e-5,1e-4,1e-3,.003,.01,.03,.1,.2,.3,.4,.5,.6,.7,.8,.9,1,2,5,10]:
        if x<v['C'] and f(x)>=0: lo=x
        if x>v['C'] and f(x)>=0: hi=x
    # roots between 1e-12 and C, C and large
    try: rlo=brentq(f,1e-12,v['C'])
    except Exception: rlo=None
    try: rhi=brentq(f,v['C'],1e6)
    except Exception: rhi=None
    v['L_interval']=[rlo,rhi]
    v['L_at_C0_H']=1-math.log(pts['H_n3']['C'])-v['C']/pts['H_n3']['C']-v['T']
# optimal single C0 over these points maximizing min L
def minL(c): return min(1-math.log(c)-v['C']/c-v['T'] for v in pts.values())
# brute log grid
best=(-1e9,None)
for i in range(20000):
    c=10**(-2+4*i/20000)
    val=minL(c)
    if val>best[0]: best=(val,c)
# refine
c=best[1];
for step in [1e-3,1e-4,1e-5,1e-6,1e-7]:
    for _ in range(30):
        cands=[c-step,c,c+step]
        nv=max((minL(x),x) for x in cands if x>0)
        c=nv[1]
    step*=0.1
# actual intervals intersect
lo=max((v['L_interval'][0] for v in pts.values() if v['L_interval'][0] is not None),default=None)
hi=min((v['L_interval'][1] for v in pts.values() if v['L_interval'][1] is not None),default=None)
out={'u1':U1,'theta':TH,'m3':TH**(-3),'ln1u':LN,
 'points':pts,
 'max_min_L_single_C0':{'C0':c,'min_L':minL(c),'all_positive':minL(c)>=0},
 'common_interval_if_any':[lo,hi],
 'normalized_correct_Q':{
   'derivation':'ln C <= ln C0 + C/C0 -1 => -ln C >=1-lnC0-C/C0. R_full=-lnC-T >= 1-lnC0-C/C0-T = L(C0). Multiply by m^2: Q_correct=m^2(1-lnC0)-(m^2/C0) C_full - m^2 T. With C_full=m^-2 Sigma, this is m^2(1-lnC0)-(1/C0)Sigma - m ln(1/s)Sigma_energy (since m^2 T=m ln1/s Sigma_energy).',
   'note_on_task_formula':'The assigned Q=m^2(1-lnC0)-(m^2/C0)Sigma - ln(1/s)Sigma_energy differs: substituting Sigma=m^2 C gives m^2(1-lnC0)-(m^4/C0)C - m T = m^2[1-lnC0-(m^2/C0)C - T/m], not the tangent lower bound for R_full (it has C extra m^2 and T/m). Both are recorded; the exact tangent polynomial is Q_correct above.'},
 'Q_task_literal_scaled_div_m2':{
   'formula':'Q_task/m^2 = 1-lnC0-(m^2/C0)C - T/m (using Sigma=m^2 C)',
   'values_at_H': {k:1-math.log(c)- (pts['H_n3']['C']**2/c) - pts[k]['T']/pts['H_n3']['C'] for k in []},
 },
 'H_threshold':{
   'condition_L_H_ge_0':'1-lnC0-C_H/C0-T_H>=0; interval C0 in '+str(pts['H_n3']['L_interval']),
   'C0_at_H_C':pts['H_n3']['C'],'Rfull_H':pts['H_n3']['Rfull'],
   'note':'L<=Rfull with equality at C0=C_H; any C0 in interval gives positive lower bound at H.'
 }
}
OUT.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2)[:4000]);print('wrote',OUT)
