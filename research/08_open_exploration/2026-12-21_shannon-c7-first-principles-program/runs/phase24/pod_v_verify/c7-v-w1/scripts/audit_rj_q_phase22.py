#!/usr/bin/env python3
"""Phase-22 audit: R_J values/search, Taylor moment bounds (B2 valid; K2 mislabel), Q tangent searches/extremes."""
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
own14=json.load(open(RUNS/'phase14/pod_v_verify/c7-v-w1/outputs/row_entropy_phase14_audit.json'))
rows=[]
for r in own14['rows']:
 EC=[x['EC'] for x in r['levels']]; target=r['target_nLambda_ln1s']; z=[1-x for x in EC]
 RJ=sum(-math.log(x) for x in EC)-target; R1=sum(z)-target; B2=sum(zi+zi*zi/2 for zi in z)-target
 rows.append({'name':r['name'],'EC':EC,'target':target,'R_J':RJ,'R1_linear':R1,'B2_mean_quadratic':B2,'B2_le_RJ':bool(B2<=RJ+1e-12),'B2_positive':bool(B2>0),'R1_negative':bool(R1<0)})
# HxH factor
h=[r for r in rows if r['name']=='H n3 u1'][0]; hxh={'name':'HxH n6 u1','R_J':2*h['R_J'],'R1_linear':2*h['R1_linear'],'B2_mean_quadratic':2*h['B2_mean_quadratic'],'R2':2*(h['R_J'])}
# Pod E w4 moments: K2 = B2+half sum Var; compare to R_J
w4=json.load(open(RUNS/'phase22/pod_e_entropy/members/c7-e-w4/outputs/collision_moments.json'))
k2check=[]
for r in w4['rows']:
 n=r['n']; EC=r['E_C']; Var=r['Var_C']; target=r['target']; RJ=r['R_J']; B2=sum((1-x)+(1-x)**2/2 for x in EC)-target; K2=B2+0.5*sum(Var)
 k2check.append({'label':r['label'],'R_J':RJ,'R2':r['R2_from_moments'],'B2':B2,'K2':K2,'K2_minus_RJ':K2-RJ,'K2_gt_RJ':bool(K2>RJ+1e-9),'K2_le_R2':bool(K2<=r['R2_from_moments']+1e-9)})
# search summaries
e2=json.load(open(RUNS/'phase22/pod_e_entropy/members/c7-e-w2/outputs/01_wider_rj_search.json')); e1=json.load(open(RUNS/'phase22/pod_e_entropy/members/c7-e-w1/outputs/wider_rj_search.json'))
s1=json.load(open(RUNS/'phase22/pod_s_spectral/w1_p3_multistart/outputs/summary.json')); s3=json.load(open(RUNS/'phase22/pod_s_spectral/w3_extreme_faces/outputs/01_phase22_scan.json')); w2h=json.load(open(RUNS/'phase22/pod_s_spectral/w2_p6_search/outputs/01_hyperplane_K_orbits.json')); w4h=json.load(open(RUNS/'phase22/pod_s_spectral/w4_theory_structured/outputs/01_hyperplane_lines.json'))
out={'script':'scripts/audit_rj_q_phase22.py','phase':22,
 'own_RJ_B2':rows,'HxH':hxh,'min_own_RJ':min(rows,key=lambda r:r['R_J']),'min_own_B2':min(rows,key=lambda r:r['B2_mean_quadratic']),'all_B2_positive':all(r['B2_positive'] for r in rows),'all_B2_le_RJ':all(r['B2_le_RJ'] for r in rows),'R1_negative_rows':[r['name'] for r in rows if r['R1_negative']],
 'K2_audit':{'note':'K2=sum E[(1-C)+(1-C)^2/2]-target = B2+1/2 sum Var = lower bound on R2=sum E[-ln C]-target, NOT on R_J in general. K2>R_J rows exemplify false claim K2<=R_J.','rows':k2check,'n_K2_gt_RJ':sum(r['K2_gt_RJ'] for r in k2check),'n_K2_gt_RJ_examples':[r['label'] for r in k2check if r['K2_gt_RJ']][:8]},
 'search':{'pod_e_w2':{'count':e2['summary']['count'],'any_R_J_le_0':e2['summary']['any_R_J_le_0'],'below_H':e2['summary']['below_H'],'min_R_J':e2['summary']['min_R_J'],'min_by_n':{k:(v['R_J'],v.get('kind')) for k,v in e2['summary']['min_by_n'].items() if v}},'pod_e_w1':{'n2_min_RJ':e1['n2']['min_RJ'],'n2_at':e1['n2']['at'],'n3_min':e1['n3']['min_RJ'],'n3_at':e1['n3']['at'],'products':e1['products']}},
 'pod_s_p3_multistart':{'vertices':s1['vertices'],'mixtures':s1['mixtures'],'slsqp_min':s1['slsqp_min'],'best':s1['best'],'negative_found':s1['negative_found'],'verdict':s1['verdict']},
 'pod_s_extreme_faces':{'hyperplanes':s3['hyperplanes'],'low_family':s3['low_family'],'n6_products':s3['n6_products'],'lp_random':s3['lp_random'],'reweighted':s3['reweighted'],'low_point_mixtures':s3['low_point_mixtures'],'known_special':s3['known_special'],'verdict':s3['verdict']},
 'hyperplane_orbits':{'projective_lines':w2h['projective_lines'],'signed_perm_orbits':w2h['signed_perm_orbits'],'allowed_orbits':w2h['allowed_orbits'],'min_L':w2h['min_L'],'max_L':w2h['max_L'],'min_Rfull':w2h['min_Rfull'],'max_Rfull':w2h['max_Rfull'],'patterns':len(w4h['patterns_count']) if isinstance(w4h['patterns_count'],list) else w4h['patterns_count']},
 'verdict':'R_J positive at all own/known points, min H .0812512111; wider search (w2 449pts any_R_J<=0 false, below_H false; w1 n2 SLSQP min .094618,w1 n3 H; products) no negative/below-H. Moment Taylor: R1=sum z fails at H/HxH (-.037884/-.075768); valid mean-quadratic B2=sum(z+z^2/2)-target positive all tested min H +.04705074, B2<=R_J; K2 with variance is valid only for R2 and EXCEEDS R_J at many points (e.g. p1 .220217>.2049999,p2 .265648>.2346965,S62 .250644>.2107446,p* .301609>.2527339); claim K2<=R_J false. No uniform proof B2>0/R_J>0; variance/higher terms needed for R2, mean z series tail positive .03420 at H; no variance/KKT bound. Pod S P3 multistart no Q<0/belowH (best near H p_min-1.1e-13 numerical; SLSQP diverged -7e31 invalid); extreme faces no Q<0/min H/pouter; hyperplane lines all positive p_outer tie H; products/rays positive. No Q<0/R_J<0 counterexample.'}
(ROOT/'outputs'/'rj_q_phase22_audit.json').write_text(json.dumps(out,indent=2)+'\n')
for r in rows: print(r['name'],'RJ',round(r['R_J'],8),'R1',round(r['R1_linear'],8),'B2',round(r['B2_mean_quadratic'],8),'B2<=RJ',r['B2_le_RJ'])
print('K2>RJ count',out['K2_audit']['n_K2_gt_RJ'],out['K2_audit']['n_K2_gt_RJ_examples']); print('search',out['search']['pod_e_w2']); print('S best',s1['best']['L'],'negative',s1['negative_found'],'S3 verdict',s3['verdict'][:130])
