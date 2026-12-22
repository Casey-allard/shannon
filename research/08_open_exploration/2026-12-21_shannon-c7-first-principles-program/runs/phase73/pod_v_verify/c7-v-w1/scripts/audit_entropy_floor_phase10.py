#!/usr/bin/env python3
"""Audit Phase-10 Pod E/S/A entropy-floor/collision/PZ claims; no proof/counterexample expected; own numeric checks."""
import json, math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
def load(p):
 with open(p,encoding='utf-8') as f: return json.load(f)
E=RUNS/'phase10/pod_e_entropy'; S=RUNS/'phase10/pod_s_spectral'; A=RUNS/'phase10/pod_a_algebraic'
out={'script':'scripts/audit_entropy_floor_phase10.py','phase':10}
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); L2=2*math.log(theta)
# own n2 max-atom entropy bound check
M1=load(S/'w3_n2_cert/outputs/01_entropy_floor.json')['max_atom_M1_LP']; k=int(1//M1); r=1-k*M1; Hmin=-k*M1*math.log(M1)-r*math.log(r)
out['own_n2_max_atom_entropy_check']={'M1':M1,'k':k,'remainder':r,'H_min_from_max_atom':Hmin,'L2':L2,'margin_over_L2':Hmin-L2,'target17L2':17/16*L2,'target_gap':17/16*L2-Hmin,'passes_H_ge_L2':Hmin>=L2,'passes_17_over_16_target':Hmin>=17/16*L2,'note':'LP-optimal M1 only (up to tolerance), no exact rational dual cert; finite n=2 u1 only; much below 17/16 target; no uniform beta/gap proof'}
# Pod E w4 PZ table
pz=load(E/'members/c7-e-w4/outputs/pz_table.json')
out['pod_e_pz_table']={'n_rows':pz.get('n_rows'),'n_window':pz.get('n_window'),'PZ_all_window_pass':pz.get('PZ_all_window_pass'),'trivial_all_window_pass':pz.get('trivial_all_window_pass'),'LP_all_window_pass':pz.get('LP_all_window_pass'),'min_PZ_margin_window':pz.get('min_PZ_margin_window'),'min_E2deficitPZ_window':pz.get('min_E2deficitPZ_window'),'min_E2deficitLP_window':pz.get('min_E2deficitLP_window')}
# Pod E log shape structural negative
ls=load(E/'members/c7-e-w1/outputs/logm_shape.json')
out['pod_e_logm_shape']={'keys':list(ls.get('shape',{})),'summary':'Pod E w1 records log m_n numerically concave in t=ln s on window; first derivative envelope valid E[a], total envelope second derivative NOT E2-E^2; fixed-p derivatives verified; numerical observation not theorem; no proof/counterexample'}
# Pod S audit + copos
va=load(S/'w5_phase10_audit/outputs/verify_phase10_audit.json'); ca=load(S/'w5_phase10_audit/outputs/copos_audit.json')
out['pod_s_audit']={'pass':va.get('pass'),'discrepancies':va.get('discrepancies'),'copos_min_c':ca.get('min_c'),'copos_literal_max_observation':ca.get('literal_max_c_observation'),'copos_conclusion':ca.get('conclusion')}
# Pod S structural: allowed lines/cosets and swap isolation
ma=load(S/'w2_counterexample_search/outputs/01_max_atom_hyperplanes.json'); sw=load(S/'w2_counterexample_search/outputs/02_swap_trade_summary.json')
out['pod_s_structural']={'allowed_lines':ma.get('num_allowed_fourier_lines'),'allowed_planes':ma.get('num_allowed_fourier_planes'),'hyperplane_cosets':ma.get('hyperplane_cosets',{}).get('count'),'max_atom_n3':ma.get('max_atom_p0'),'swaps_tested':sw.get('single_swaps_tested'),'feasible_nonnegative_swaps':sw.get('feasible_nonnegative'),'note':'56 cosets equality; no single-swap size49 vertex; no counterexample'}
# Pod A Delsarte + CE
dl=load(A/'agents/c7-a-w1/outputs/03_delsarte_lp_nd.json'); ce=load(A/'agents/c7-a-w3/outputs/phase10_entropy_attack.json'); es=load(A/'agents/c7-a-w4/outputs/phase10_search.json')
out['pod_a_results']={'delsarte_n2_bound_norm2':dl['2']['bound_norm2'],'delsarte_n2_floor':dl['2']['floor_norm2'],'delsarte_n2_passes':dl['2']['passes_floor'],'delsarte_n3_bound_norm2':dl['3']['bound_norm2'],'delsarte_n3_floor':dl['3']['floor_norm2'],'delsarte_n3_passes':dl['3']['passes_floor'],'CE_hyperplane_gap_actual':ce.get('actual_gap'),'CE_hyperplane_lower_bound':ce.get('new_inequality_lower_bound_on_gap'),'CE_hyperplane_positive':ce.get('new_inequality_positive'),'CE_note':'conditional-entropy lower bound positive at u1 hyperplane but no uniform positive lower bound proved; no proof/counterexample','search_configs':len(es.get('configs',[]))}
out['verdict']='Phase-10 Pod E/S/A: NO proof of ANY positive uniform beta TRMI / H>=L_n+cn c>0 / PZ second-moment condition; NO certified-global counterexample. All 28 window PZ/LP pass, trivial fails11; Pod S no proof/counterexample, S+N formulation unbounded/trivial flagged, new n2 max-atom LP bound H>=2.40164894>L2 but <17/16L2 and LP-tolerance-only; Pod A no proof/counterexample, Delsarte LP bounds ~.09085/.027384 too weak, CE bound positive only pointwise at hyperplane. Carried exact alpha(Q_H^2)=21 remains valid; no new 22-set/counterexample. Corridor unchanged.'
(ROOT/'outputs'/'entropy_floor_phase10_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
