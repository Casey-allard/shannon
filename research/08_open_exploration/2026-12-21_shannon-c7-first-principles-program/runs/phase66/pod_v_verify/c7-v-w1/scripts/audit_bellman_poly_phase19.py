#!/usr/bin/env python3
"""Phase-19 audit: Bellman contraction claims and polynomial/SOS/tangent claims."""
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
c=0.027083737029551063; u1=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u1)
own14=json.load(open(RUNS/'phase14/pod_v_verify/c7-v-w1/outputs/row_entropy_phase14_audit.json'))
own18=json.load(open(RUNS/'phase18/pod_v_verify/c7-v-w1/outputs/rj_rfull_phase18_audit.json'))
r18={r['name']:r for r in own18['rows']}
# own Bellman V=1 key checks
h14=[r for r in own14['rows'] if r['name']=='H n3 u1'][0]; h18=r18['H n3 u1']
muH=h14['target_nLambda_ln1s']/ln1u; LambdaH=muH/3
rho3_H=math.exp(-(3*LambdaH*ln1u+3*c)); M0_H=h18['C_full']
p1_14=[r for r in own14['rows'] if r['name']=='p1 n1 u1'][0]
mu1=p1_14['target_nLambda_ln1s']/ln1u; Lambda1=mu1
rho3_p1=math.exp(-(3*Lambda1*ln1u+3*c)); maxC_p1=max(l['C_max'] for l in p1_14['levels'])
bellman={'definitions':{'rho3':'exp(-3 Lambda ln(1/s)-3c), c=.027083737029551063','A_operator':'T_A V(pi)=E[C_{i+1}C_{i+2}C_{i+3}V(pi_{i+3})|pi]; iterating gives E_q[prod C_i]=E[Z], controls R_rep, NOT C_full/R_full','B_operator':'T_B V= E[q_{i+1}(Y)q_{i+2}(Y)q_{i+3}(Y)V(pi_{i+3})|pi]; path prob product over all steps =K_x(Y); root=E[prod q_j(Y_j)]=C_full, controls R_full'},
 'own_checks':{'H_n3_u1':{'Lambda':LambdaH,'target':h14['target_nLambda_ln1s'],'rho3_with_c':rho3_H,'M0_C_at_root':M0_H,'ratio':M0_H/rho3_H,'V1_holds_at_H_saturates':bool(abs(M0_H/rho3_H-1)<1e-12)},'p1_n1_u1':{'Lambda':Lambda1,'rho3_with_c':rho3_p1,'own_max_C_over_positive_prefix':maxC_p1,'max_ratio':maxC_p1/rho3_p1,'V1_fails_positive_prefix':bool(maxC_p1>rho3_p1+1e-12),'note':'p1 row C=1 at positive-prob prefix x=5 (own Phase14 C_max=1); p1^3/p1^4/p1^6 product paths with all deterministic rows give three-step multiplier1>rho3 .609673, ratio1.640223813. H C=[.587847,1,1] ratio1 saturation.'}},
 'reported_pod_e_w2_summary':{k:v for k,v in json.load(open(RUNS/'phase19/pod_e_entropy/members/c7-e-w2/outputs/01_bellman.json'))['summary'].items() if k not in ('min_R_full',)},
 'reported_pod_e_w3_theory':json.load(open(RUNS/'phase19/pod_e_entropy/members/c7-e-w3/outputs/01_bellman_multipliers.json'))['theory'],
 'verdict':'V=1 uniform contraction FALSE: p1^3 root max M=1 > rho3=.6096728947 ratio1.640223813; p1^4 prefix i=1 and p1^6 prefix i=3 positive-prob triple M_A=M_B=1>rho3; other points exceed threshold too. H root saturates ratio1; H/HxH all prefixes ratio1. No state-dependent potential/V/rho with proof; canonical W_A=E[remaining product of C], W_B=E[remaining path probability] are eigenvalue1 fixed points; scaled V gives contraction with equality; root values E[Z] and C_full; super-solution terminal>=1 root<=1 equivalent to desired bound. So Bellman LP/SOS not independent shortcut. A controls R_rep; B controls R_full; lead statement C_full<=rho^n via C_j is misattributed (iterating C gives E[Z], not C_full). No counterexample to R_rep/R_full; no proof.'}
# polynomial/tangent/SOS
s2=json.load(open(RUNS/'phase19/pod_s_spectral/w2_sos_moment/outputs/01_tangent_q.json'))
s3=json.load(open(RUNS/'phase19/pod_s_spectral/w3_bb_counterexample/outputs/02_dual_intervals.json'))
# own Q_C0 checks at H
C=h18['C_full']; T=h18['target']; R=h18['R_full']
Q1=1-math.log(1.0)-C/1.0-T; Qc=1-math.log(C)-C/C-T
poly={'definition':'Q_C0(p)=1-ln C0-C_full/C0-target; from ln C<=ln C0+C/C0-1 => R_full=-ln C-target >= Q_C0; equality C0=C_full; cubic in p on P3 (m constant). M^2-scaled Q_correct=m^2(1-lnC0)-(m^2/C0)B-m ln(1/s) S_a; assignment displayed formula had normalization typo flagged by Pod S w4/w3.',
 'own_H_checks':{'C_full':C,'target':T,'R_full':R,'Q_C0_at_1':Q1,'Q_C0_at_Cfull':Qc,'Q_at_Cfull_equals_Rfull':bool(abs(Qc-R)<1e-12),'Q_at_1_matches_R1_minus_0.037884':bool(abs(Q1-(-0.037884229784853))<1e-9)},
 'pod_s_w2':{'status':'NO SOS/moment SDP certificate obtained; no explicit PSD matrices/objective/gap; numeric tangent check only, no proof; no negative candidate found.','best_minimax_tangent_LB':s2.get('best_minimax_tangent_LB'),'min_tangent_LB':s2.get('min_tangent_LB'),'n_points':len(s2.get('points',{}))},
 'pod_s_w3':{'status':'no Q<0 at best common C0, no R_full<=0; dual interval intersection nonempty; sample-only, no B&B bound/proof','C0_H':s3.get('C0_H'),'known_keys':list(s3.get('known',{}).keys()),'known_interval_intersection':s3.get('known_interval_intersection'),'C0_star_best':s3.get('C0_star_best'),'min_Q_over_samples_at_C0star':s3.get('min_Q_over_samples_at_C0star'),'min_Q_at_CH_over_scan':s3.get('min_Q_at_CH_over_scan'),'note':s3.get('note')},
 'verdict':'Tangent polynomial Q_C0<=R_full is valid for any C0>0; negative Q at C0=1 (H -0.037884) does NOT refute R_full (only weaker tangent/1-C bound); at C0=C_full equality; no SOS/moment certificate exists in audited materials (w2 explicitly none obtained); w1/w3 only numerical sampled Q_C0>=0 no proof. No counterexample to R_full/R_J/R2; no SOS or global polynomial positivity proof.'}
out={'script':'scripts/audit_bellman_poly_phase19.py','phase':19,'bellman':bellman,'polynomial_SOS':poly}
(ROOT/'outputs'/'bellman_poly_phase19_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print('BELLMAN own H',bellman['own_checks']['H_n3_u1']); print('BELLMAN own p1',bellman['own_checks']['p1_n1_u1']); print('SOS',poly['own_H_checks']); print('S2',poly['pod_s_w2']); print('S3 summary keys',list((s3.get('summary') or {}).keys()))
