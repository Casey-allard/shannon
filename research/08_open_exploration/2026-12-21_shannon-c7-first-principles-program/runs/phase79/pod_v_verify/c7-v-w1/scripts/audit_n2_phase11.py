#!/usr/bin/env python3
"""Phase-11 audit of n=2 KKT/global claims and exact nonproduct m2<m1^2."""
import json, math
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
A=RUNS/'phase11/pod_a_algebraic/agents'; S=RUNS/'phase11/pod_s_spectral'
out={'script':'scripts/audit_n2_phase11.py','phase':11}
d=json.load(open(A/'c7-a-w4/outputs/phase11_summary.json'))
# m1 exact formula (1+s-s^2)/(5-s-s^2)
rows=[]
for r in d['rows']:
 s=F(str(r['s'])); m1=(1+s-s*s)/(5-s-s*s); m2=F(r['m_exact']); product=m1*m1
 rows.append({'s':str(s),'m1_exact':str(m1),'m2_exact_candidate':str(m2),'m1_squared':str(product),'m2_lt_m1sq_exact':m2<product,'diff_m1sq_minus_m2':float(product-m2),'support':r['support_size'],'K1_lower':r.get('K1_lower'),'DNN_lower':r.get('DNN_lower'),'gap_candidate_minus_K1':r.get('gap_candidate_minus_K1'),'gap_candidate_minus_DNN':r.get('gap_candidate_minus_DNN'),'K1_certified':r.get('K1_certified_within_1e6'),'lam_min_W_tangent':r.get('lam_min_W_tangent')})
out['n2_kkt_nonproduct_tables']=rows
cert=json.load(open(A/'c7-a-w2/outputs/n2_certificates.json'))
out['n2_exact_kkt_certificates']={k:{'support':v.get('support_size'),'m':v.get('m'),'exact_positive_p':v.get('exact_positive_p'),'on_support_max_residual':v.get('on_support_max_residual'),'min_off_support_slack':v.get('min_off_support_slack'),'min_p':v.get('min_p')} for k,v in cert.items()}
out['n2_global_status']={'certified_global_optimality':False,'evidence':'Pod A w4: K1_lower below m_candidate at .56/.58/.6, K1_certified false; DNN lower=theta^-2=.09085197 below candidate; gaps .56:8.26e-5, .58:3.11e-4, .60:4.92e-4. n2 nonproduct m2<m1^2 exact KKT candidates are strict local (positive p, positive off-support slack) but NOT global minimizers certified. No certified-global counterexample/nonproduct global proof in audited Phase11 outputs.'}
# Pod S exact t bounds
tb=json.load(open(S/'w3_n2_global/outputs/01_exact_t_bounds.json'))
out['pod_s_n2_exact_max_atom']={'M1_exact_theta_inv2':tb['M1_exact_theta_inv2'],'max_atom_LP_value_phase10':tb['max_atom_LP_value_phase10'],'H_lower_bound':tb['H_lower_bound'],'L_n':tb['L_n'],'target17_16L_n':tb['seventeen_sixteenths_L_n'],'margin_over_Ln':tb['margin_over_Ln'],'margin_over_17over16Ln':tb['margin_over_17over16Ln'],'proved':tb['proved'],'note':'exact algebraic p<=theta^-2 => Hmin=2.401648939>L2; below17/16 target; finite n2 u1 only; collision/global s>u1 open'}
out['verdict']='n=2 global optimality of nonproduct KKT minimizers m2<m1^2 is NOT certified (K1/DNN gaps remain; strict local exact KKT only). Exact max-atom entropy bound only at u1 n2, H>=2.40164894>L2 but <17/16L2. No global n2 proof or counterexample; no Θ bound.'
(ROOT/'outputs'/'n2_phase11_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
