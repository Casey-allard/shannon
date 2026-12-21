#!/usr/bin/env python3
"""Phase 20 / w4: Q_{C0*} margins and local ray behavior at H/p_outer."""
import json,math,pathlib
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_local_Q.json'
# known values from phase19
pts={'H_n3':(.5878471827791356,.4500370470057173),'uniform_n3':(.04782975177619159,.929309178658112),'p1cube':(.35751384049063084,.41358149273835665),'HxH_n6':(.5878471827791356**2,2*.4500370470057173),'p_outer_n6':(.017538288827894415,1.8586183573162247)}
C0=.40488174868787347
def L(C,T,c0): return 1-math.log(c0)-C/c0-T
def dL(C,T,c0): return -1/c0+ C/c0**2  # derivative wrt C? no; partial
row=[]
for k,(C,T) in pts.items():
    row.append({'name':k,'C':C,'T':T,'Rfull':-math.log(C)-T,'L_C0star':L(C,T,C0),'active_margin':abs(L(C,T,C0))<.005})
# H->uniform ray from phase18 output
ray=json.loads((ROOT.parents[2]/'phase18/pod_s_spectral/w4_rj_rfull_theory/outputs/02_ray_RJ_Rfull.json').read_text())
rr=[]
for r in ray['rows']:
    # Cfull, Rfull given; T=-lnC-Rfull
    C=r['Cfull']; Rf=r['Rfull']; T=-math.log(C)-Rf
    rr.append({'t':r['t'],'Rfull':Rf,'L_C0star':L(C,T,C0),'C':C})
out={'C0star':C0,'lnC0star':math.log(C0),'margins':row,'min_L':min(x['L_C0star'] for x in row),
     'H_uniform_ray':rr,
     'H_ray_derivative_note':'L_H(t)=1-lnC0-C(t)/C0-T(t); at t=0 L=.00222, Rfull slope1.186; L derivative = Rfull\' + C\'(1/C-1/C0). C\'<0 at H; (1/C-1/C0)=1.701-2.470=-.769; product positive; L increases near t=0. Q tangent margin rises, no local negative.',
     'p_outer_note':'p_outer is isolated nonproduct boundary point; L positive by construction at C0*; no feasible family calculated; margin small, active upper endpoint of C0 interval.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2)[:3000]);print('wrote',OUT)
