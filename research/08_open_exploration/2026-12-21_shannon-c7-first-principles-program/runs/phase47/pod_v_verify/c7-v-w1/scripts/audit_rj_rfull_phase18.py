#!/usr/bin/env python3
"""Phase-18 audit: R_J/R_full definitions, validity, values, and reported optimization searches."""
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
own14=json.load(open(RUNS/'phase14/pod_v_verify/c7-v-w1/outputs/row_entropy_phase14_audit.json'))
own16=json.load(open(RUNS/'phase16/pod_v_verify/c7-v-w1/outputs/rrep_phase16_audit.json'))
r2={r['name']:r for r in own16['rows']}
rows=[]
for r in own14['rows']:
 if r['name'] not in r2: continue
 EC=[x['EC'] for x in r['levels']]; target=r['target_nLambda_ln1s']; RJ=sum(-math.log(x) for x in EC)-target
 R2=r2[r['name']]['R2']; Rrep=r2[r['name']]['R_rep']; Rphi=r['Ephi']-target; gap=r['gap_H_minus_L']; cf=r2[r['name']]['EZ_candidate_rowcoll']; Rfull=-math.log(cf)-target
 rows.append({'name':r['name'],'n':r['n'],'s':r['s'],'E_C_levels':EC,'C_full':cf,'target':target,'R_J':RJ,'R_full':Rfull,'R2':R2,'R_rep':Rrep,'R_phi':Rphi,'gap_H_minus_L':gap,'RJ_le_R2':bool(RJ<=R2+1e-12),'Rfull_le_R2':bool(Rfull<=R2+1e-12),'Rfull_le_gap':bool(Rfull<=gap+1e-12),'Rfull_positive':bool(Rfull>0)})
# HxH from factorization: Rfull=R2=Rrep=.162502422177 additive; C_full(HxH)=E_Z_H^2=.345564310301
Hrow=[r for r in rows if r['name']=='H n3 u1'][0]
hxh={'name':'HxH n6 u1','n':6,'C_full':Hrow['C_full']**2,'target':2*Hrow['target'],'R_J':2*Hrow['R_J'],'R_full':-math.log(Hrow['C_full']**2)-2*Hrow['target'],'R2':2*Hrow['R2'],'R_rep':2*Hrow['R_rep'],'R_phi':2*Hrow['R_phi'],'gap_H_minus_L':2*Hrow['gap_H_minus_L']}
out={'script':'scripts/audit_rj_rfull_phase18.py','phase':18,'rows':rows,'HxH_n6_factorization':hxh,
 'validity':{'R_J':'R_J=sum_i -ln(E C_i)-target <= R2 <= Rphi <= H-L by per-level Jensen (-ln convex); valid lower bound.',
  'R_full':'C_full=sum_x p_x C_x=sum_x p_x sum_y K_x(y)^2 = E_q[sum_y K_x(y)^2] = m^-2 sum p_x p_y^2 W_xy^2; H(Y|X)=sum_x p_x H(K_x) >= sum_x p_x[-ln C_x] >= -ln(sum_x p_x C_x)=-ln C_full (Renyi-2 per row + Jensen); hence R_full=-ln C_full-target <= H-L. VALID lower bound. R_full vs R2: not ordered in general; all own pilot rows satisfy R_full<=R2 and R_full<=gap; no counterexample found. Do not confuse R_full (valid) with proposed E[Z] identity (false).'},
 'own_min_RJ':min(rows,key=lambda r:r['R_J']),'own_min_Rfull':min(rows,key=lambda r:r['R_full']),'all_Rfull_le_R2':all(r['Rfull_le_R2'] for r in rows),'all_Rfull_positive':all(r['Rfull_positive'] for r in rows),'all_RJ_le_R2':all(r['RJ_le_R2'] for r in rows)}
# read reported search extrema (read-only)
searches={}
for label,rel in [('e_w4','phase18/pod_e_entropy/members/c7-e-w4/outputs/search_rj_rfull.json'),('s_w1','phase18/pod_s_spectral/w1_n3_rj_rfull/outputs/summary.json'),('s_w3','phase18/pod_s_spectral/w3_scan_rj_rfull/outputs/01_scan_rj_rfull.json')]:
    fp=RUNS/rel
    if fp.is_file():
        d=json.load(open(fp))
        if label=='e_w4': searches[label]={'min_RJ_all':d.get('min_RJ_all'),'min_Rfull_all':d.get('min_Rfull_all'),'any_RJ_le_zero':d.get('any_RJ_le_zero'),'any_Rfull_le_zero':d.get('any_Rfull_le_zero'),'rows':len(d.get('rows',[]))}
        elif label=='s_w1': searches[label]={'best':d.get('best'),'slsqp':d.get('slsqp')}
        elif label=='s_w3': searches[label]={'n3_vertices':d.get('n3_vertices'),'n3_mixtures':d.get('n3_mixtures'),'n6_saved_RJ_keys':list(d.get('n6_saved_RJ',{}).keys())}
out['reported_searches']=searches
(ROOT/'outputs'/'rj_rfull_phase18_audit.json').write_text(json.dumps(out,indent=2)+'\n')
for r in rows: print(r['name'],'Cfull',round(r['C_full'],9),'RJ',round(r['R_J'],8),'Rfull',round(r['R_full'],8),'R2',round(r['R2'],8),'Rphi',round(r['R_phi'],8),'Rfull<=R2',r['Rfull_le_R2'],'Rfull<=gap',r['Rfull_le_gap'])
print('HxH',hxh); print('min RJ/Rfull',out['own_min_RJ']['R_J'],out['own_min_Rfull']['R_full'])
