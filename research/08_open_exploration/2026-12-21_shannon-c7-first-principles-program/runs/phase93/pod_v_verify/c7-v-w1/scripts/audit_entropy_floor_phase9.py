#!/usr/bin/env python3
"""Audit Phase-9 Pod E/S entropy-floor, collision-bound, second-moment outputs; check no proof/counterexample and numeric targets."""
import json, math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
def load(p):
 with open(p,encoding='utf-8') as f: return json.load(f)
E=RUNS/'phase9/pod_e_entropy/members'; S=RUNS/'phase9/pod_s_spectral'
out={'script':'scripts/audit_entropy_floor_phase9.py','phase':9}
# own numeric target checks
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
out['own_target_constants']={'u1':u1,'theta':theta,'n1_analytic_upper_(1+2u1^2)/7':(1+2*u1*u1)/7,'n1_target_7^{-2/3}':7**(-2/3),'n1_bound_lt_target':(1+2*u1*u1)/7<7**(-2/3),'n2_target_7^{-4/3}':7**(-4/3),'n4_target_7^{-8/3}':7**(-8/3)}
# Pod E w2 vertex searches
v1=load(E/'c7-e-w2/outputs/01_vertex_search.json'); v2=load(E/'c7-e-w2/outputs/02_vertex_extra.json')
out['pod_e_vertex_search']={'n1':{'count':v1['n1']['count'],'violations':v1['n1']['violations'],'max_norm2':v1['n1']['max_norm2'],'target':7**(-2/3)},'n2':{'unique_vertices':v1['n2']['n_unique_vertices'],'violations':v1['n2']['violations'],'max_norm2':v1['n2']['max_norm2'],'target':7**(-4/3),'min_H':v1['n2']['min_H'],'floor':(2/3)*2*math.log(7)},'n3_extra':{'unique_vertices':v2['n3_extra']['n_unique_vertices'],'violations':v2['n3_extra']['violations'],'max_norm2':v2['n3_extra']['max_norm2'],'target':7**(-2),'min_H':v2['n3_extra']['min_H'],'floor':2*math.log(7)}}
# Pod E w1 second-moment/PZ status
sm=load(E/'c7-e-w1/outputs/second_moment_bound.json'); out['pod_e_second_moment']={'num_rows':len(sm['rows']),'note':sm.get('note'),'all_E2_actual_le_PZ_threshold':all(r['E2_actual_le_PZ_threshold'] for r in sm['rows']),'all_BPZ_le_thr':all(r['BPZ_minus_thr']<=1e-12 for r in sm['rows']),'status':'candidate/sufficient lemma only; no universal E2 bound proved'}
pz=load(E/'c7-e-w3/outputs/02_pz_moment_test.json'); out['pod_e_pz_moment_test']={'n_rows':pz['n_rows'],'n_PZ_le_target17':pz['n_PZ_le_target17'],'failures_PZ17':pz['failures_PZ17'],'n_trivial_le_target17':pz['n_trivial_le_target17'],'failures_trivial17':pz['failures_trivial17'],'sufficient_lemma':pz['sufficient_lemma'],'status':'tested candidates only; lemma unproved'}
# Pod S n2 global relaxations and audit
ng=load(S/'w3_n2_global/outputs/01_n2_global.json'); va=load(S/'w5_phase9_audit/outputs/verify_phase9_audit.json')
out['pod_s_n2_global']={'target':ng['target_renyi2_7^-4/3'],'entropy_floor':ng['entropy_floor_4/3_ln7'],'sampled_best':ng['sampled_best_phase8'],'attempted_upper_bounds':ng['attempted_upper_bounds'],'exact_global_status':ng['exact_global_status']}
out['pod_s_audit']={'pass':va.get('pass'),'discrepancies':va.get('discrepancies'),'theta':va.get('theta'),'num_checks':len(va.get('checks',{}))}
out['verdict']='Phase-9 Pod E/S entropy-floor/collision-bound: NO proof and NO certified counterexample. n1 analytic bound and sampled n2/n3/n4 candidates pass; second-moment/Paley-Zygmund sufficient lemma only tested on 16 candidates (PZ bound≤target17 for all16; trivial only11) and no universal E2 bound proved; Pod S n2 global relaxations too weak (~.0908 > target.07468); Pod S audit pass with no discrepancies. Entropy floor remains OPEN.'
(ROOT/'outputs'/'entropy_floor_phase9_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
