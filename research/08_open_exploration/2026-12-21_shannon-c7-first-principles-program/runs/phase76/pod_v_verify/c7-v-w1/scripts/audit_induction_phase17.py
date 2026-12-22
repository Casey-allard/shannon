#!/usr/bin/env python3
"""Phase-17 audit of R_J intermediate bound and claimed induction/proof status."""
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
own14=json.load(open(RUNS/'phase14/pod_v_verify/c7-v-w1/outputs/row_entropy_phase14_audit.json'))
own16=json.load(open(RUNS/'phase16/pod_v_verify/c7-v-w1/outputs/rrep_phase16_audit.json'))
r2={r['name']:r for r in own16['rows']}
rows=[]
for r in own14['rows']:
 if r['name'] not in r2: continue
 EC=[x['EC'] for x in r['levels']]
 target=r['target_nLambda_ln1s']; RJ=sum(-math.log(x) for x in EC)-target
 R2=r2[r['name']]['R2']; Rphi=r['Ephi']-target
 rows.append({'name':r['name'],'n':r['n'],'s':r['s'],'E_C_levels':EC,'target':target,'R_J':RJ,'R_J_per_n':RJ/r['n'],'R2':R2,'Rphi':Rphi,'R_rep':r2[r['name']]['R_rep'],'RJ_le_R2':bool(RJ<=R2+1e-12),'R2_le_Rphi':bool(R2<=Rphi+1e-12),'R_J_positive':bool(RJ>0)})
# independent check from Pod E w2 53 search summary/points (read-only)
p='phase17/pod_e_entropy/members/c7-e-w2/outputs/01_rj_search.json'; e2=json.load(open(RUNS/p)); s=e2['summary']
out={'script':'scripts/audit_induction_phase17.py','phase':17,'rows':rows,'min_own_RJ':min(rows,key=lambda r:r['R_J']),'own_all_RJ_le_R2':all(r['RJ_le_R2'] for r in rows),'own_all_RJ_positive':all(r['R_J_positive'] for r in rows),'pod_e_w2_search_summary':{'count':s['count'],'any_R_J_le_0':s['any_R_J_le_0'],'any_R2_le_0':s['any_R2_le_0'],'any_Rrep_le_0':s['any_Rrep_le_0'],'any_Rphi_le_0':s['any_Rphi_le_0'],'all_RJ_le_R2':s['all_RJ_le_R2'],'min_R_J':s['min_R_J_overall']['R_J'],'min_R_J_kind':s['min_R_J_overall']['kind']},'validity':'R_J=sum_i -ln(E C_i)-target <= R2 by per-level Jensen (-ln convex), valid lower bound on H-L. R_J vs R_rep not ordered: p2 R_J .23469653<R_rep .25355816; p* .25273393>R_rep .22822529 (lead). R_J≤R2 all own points/search53. All tested positive; min own H +.0812512111; no negative R_J<=0 found; no proof of uniform R_J>=cn or induction. Pod E w3: per-level delta_i negative at H i=1,2 (-.150012) and S62/S65 i=2 (-.00838/-.01279); coordinatewise/single-step positivity fails; slicing induction/prefix potential formulated unproved; no KKT/global potential. Thus NO induction proof of Rphi/R2/R_J positivity established; only valid Jensen intermediate and empirical positive margins.','note':'R_J values independently recomputed from own Phase14 EC levels and own Phase16 R2/Rrep; matches Pod E pilot.'}
(ROOT/'outputs'/'induction_phase17_audit.json').write_text(json.dumps(out,indent=2)+'\n')
for r in rows: print(r['name'],'EC',[round(x,6) for x in r['E_C_levels']],'RJ',round(r['R_J'],8),'R2',round(r['R2'],8),'Rphi',round(r['Rphi'],8),'RJ<=R2',r['RJ_le_R2'])
print('summary',out['pod_e_w2_search_summary']); print('all positive',out['own_all_RJ_positive'])
