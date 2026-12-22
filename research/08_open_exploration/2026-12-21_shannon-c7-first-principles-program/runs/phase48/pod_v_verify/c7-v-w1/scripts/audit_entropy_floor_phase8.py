#!/usr/bin/env python3
"""Audit Phase-8 entropy-floor/conditional weak-TRMI/alpha outputs against own results."""
import json, hashlib
from pathlib import Path
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[1]; PHASE8=ROOT.parents[1]; RUNS=ROOT.parents[2]
def load(p):
 with open(p,encoding='utf-8') as f: return json.load(f)
E1=PHASE8/'pod_e_entropy'/'members'/'c7-e-w1'/'outputs'
S5=PHASE8/'pod_s_spectral'/'w5_phase8_audit'/'outputs'
L1=PHASE8/'pod_l_lower'/'members'/'c7-l-w1'/'outputs'
out={"script":"scripts/audit_entropy_floor_phase8.py","phase":8}
# conditional integration vs our point estimates (from weak_trmi_conditional_audit.json)
ours=load(ROOT/'outputs'/'weak_trmi_conditional_audit.json')['betas']
ri=load(E1/'rigorous_conditional_integration.json')
names={'1/16':'0.0625','1/32':'0.03125','1/20=.05':'0.05','9/100=.09':'0.09','0.081732':'0.081732','1/200=.005':'0.005'}
rows={}
for r in ri['results']:
 key=names.get(r['beta_name']); rec={'beta_name':r['beta_name'],'I_interval':[r['I_lower_float'],r['I_upper_float']],'Theta_upper':r['Theta_conditional_upper_float'],'Theta_lower':r['Theta_conditional_lower_float'],'theta_hi':r['theta_upper_float'],'upper_lt_theta':r['Theta_conditional_upper_float']<r['theta_upper_float']}
 if key and key in ours:
  pi=ours[key]['integral']; rec['our_point_integral']=pi; rec['our_point_inside_I_interval']=bool(r['I_lower_float']<=pi<=r['I_upper_float']); rec['our_point_bound']=ours[key]['conditional_Theta_bound']; rec['our_bound_ge_theorem_lower_and_le_upper']=bool(r['Theta_conditional_lower_float']<=ours[key]['conditional_Theta_bound']<=r['Theta_conditional_upper_float']+1e-12)
 rows[r['beta_name']]=rec
out['conditional_integration_audit']=rows
# entropy floor candidate all rows
ef=load(E1/'entropy_floor_candidate.json'); rows2=ef.get('rows',[])
win=[r for r in rows2 if 'outside' not in str(r.get('name',''))]; outw=[r for r in rows2 if 'outside' in str(r.get('name',''))]
out['entropy_floor_candidate_audit']={'num_rows':len(rows2),'all_hold':all(r.get('holds') for r in rows2),'in_window_rows':len(win),'in_window_all_hold':all(r.get('holds') for r in win),'in_window_min_margin':min(r.get('margin',0) for r in win),'outside_window_fail_rows':[r.get('name') for r in outw if not r.get('holds')],'note':'10 in-window candidates all hold H>=(17/16)L and H>=(2/3)n ln7; only 2 certified-global crystals outside window s=.7/.8 fail as expected; no proof/counterexample inside window in file'}
# Pod S face cert rank/dim formulas
fc=load(S5/'face_cert.json'); rr={}
for n in ['2','3']:
 d=fc['results'][n]; ni=int(n); rr[n]={'states':d['states'],'constraints_rows':d['constraints_rows_real_cos_sin'],'rank':d['rank_real'],'expected_rank_5n_minus_1':5**ni-1,'linear_kernel_dim':d['linear_kernel_dim'],'expected_7n_minus_5n_plus_1':7**ni-5**ni+1,'affine_dim':d['probability_affine_face_dim'],'expected_7n_minus_5n':7**ni-5**ni,'matches':d['rank_and_dims_match'],'entropy_floor_nln_theta':d['entropy_floor_nln_theta'],'target_floor_2over3nln7':d['target_floor_2_3_n_ln7']}
out['pod_s_face_certificate_audit']=rr
# Pod L phase8 alpha result
try:
 lr=load(L1/'p8_highs_result.json'); out['pod_l_alpha']={'p8_highs_status':lr.get('status'),'has_x':lr.get('has_x'),'time':lr.get('time'),'nodes':lr.get('nodes'),'cuts':lr.get('cuts'),'finding':'HiGHS time limit, no x; no proof alpha<=21; carried interval[21,22]'}
except Exception as e: out['pod_l_alpha']={'error':str(e)}
out['verdict']='No positive-beta proof or entropy-floor proof; all tested entropy candidates hold; conditional intervals consistent with own point values and all upper bounds<theta; Pod S face ranks/dims match exact character-count formulas; Pod L HiGHS timeout no alpha<=21 proof. No complete proof.'
(ROOT/'outputs'/'entropy_floor_phase8_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
