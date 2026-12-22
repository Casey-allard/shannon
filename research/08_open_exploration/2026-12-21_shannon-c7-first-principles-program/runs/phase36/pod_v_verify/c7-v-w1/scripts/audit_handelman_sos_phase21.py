#!/usr/bin/env python3
"""Phase-21 audit: orbit counts, Handelman LPs, Farkas dual verification, certificates/counterexamples."""
import json,math,itertools
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]; S=RUNS/'phase21/pod_s_spectral'
meta=json.load(open(S/'w4_orbit_assembly/outputs/orbits_degree0123_reps_sizes.json'))
counts=meta['counts']; raw=meta['raw_monomials_by_degree']; sums=meta['orbit_size_sums']
raw_check={str(d):math.comb(343+d-1,d) for d in range(4)}
orb={'group_order':meta['group_order'],'expected_group_order':343*48,'counts':counts,'raw_monomials':raw,'raw_comb_check':raw_check,'orbit_size_sums':sums,'raw_match':all(abs(raw[str(d)]-raw_check[str(d)])<1e-6 for d in range(4)),'size_sums_match':all(abs(sums[str(d)]-raw[str(d)])<1e-6 for d in range(4)),'n_orbits_total':sum(counts.values()),'degree_counts_match_1120564':[counts[str(d)] for d in range(4)]==[1,1,20,564]}
# w1 restricted and full586
w1a=json.load(open(S/'w1_handelman_assemble/outputs/01_handelman_lp.json')); w1b=json.load(open(S/'w1_handelman_assemble/outputs/02_full586_lp.json'))
# w2 degree2 and full586 saved A/q
w2a=json.load(open(S/'w2_gram_or_dual/outputs/01_degree2_handelman.json')); w2b=json.load(open(S/'w2_gram_or_dual/outputs/02_handelman586.json')); fr=json.load(open(S/'w2_gram_or_dual/outputs/03_farkas_round.json'))
A=np.load(S/'w2_gram_or_dual/outputs/handel586_A140.npy'); q=np.load(S/'w2_gram_or_dual/outputs/handel586_q140.npy'); y=np.array(fr['y_num'],dtype=float)/fr['denominator']
num={'shape_A':list(A.shape),'q_min':float(q.min()),'q_max':float(q.max()),'A_min':float(A.min()),'A_nonnegative':bool(A.min()>=0),'q_positive':bool(q.min()>0),'y_len':len(y),'y_min':float(y.min()),'y_max':float(y.max()),'max_abs_y':float(np.max(np.abs(y))),'q_dot_y':float(q@y),'min_AT_y':float(np.min(A.T@y)),'is_rational_denom':fr['denominator'],'farkas_valid_for_saved_numeric_system':bool((q@y)<0 and np.min(A.T@y)>=-1e-15),'rank_A_eig_svd':int(np.sum(np.linalg.svd(A,compute_uv=False)>1e-9*np.linalg.svd(A,compute_uv=False)[0]))}
out={'script':'scripts/audit_handelman_sos_phase21.py','phase':21,'orbits':orb,
 'w1_restricted41':{'basis':w1a['basis'],'n_vars':w1a['n_vars_restricted'],'M_train':w1a['M_train'],'rank_train':w1a['train_rank'],'LP':w1a['LP'],'dual_error':w1a['dual_error'],'status':'sampled restricted41 infeasible; no dual extracted (dual_error bug); not global.'},
 'w1_full586_M180':{'M_train':w1b['M_train'],'M_test':w1b['M_test'],'rank':w1b['rank_train'],'LP':w1b['LP'],'farkas':w1b['farkas'],'status':'infeasible on 180 sampled points; dual y min bTy -.00283555<0, min ATy -1.7e-18 (numeric tolerance); no candidate c; sampled only.'},
 'w2_degree2':{'num_vars':w2a['num_orbit_variables'],'n_samples':w2a['num_samples'],'primal_status':w2a['primal_status'],'primal_success':w2a['primal_success'],'farkas':{k:v for k,v in w2a['farkas'].items() if k!='y'},'status':'sampled degree2 LP infeasible; Farkas q.y -.86952696<0, min M^T y -3.9e-18; sample-only, not global and not degree3.'},
 'w2_full586_M140':{'num_vars':w2b['num_orbit_variables'],'n_samples':w2b['num_samples'],'rank':w2b['rank_A_1e-9'],'primal_status':w2b['primal_status'],'primal_success':w2b['primal_success'],'q_range':w2b['q_range'],'farkas_min_ATy':w2b['farkas']['min_ATy'],'farkas_qdoty':w2b['farkas']['q_dot_y']},
 'w2_farkas_rounded_independent_check':num,
 'lead_M300':json.load(open(S/'lead/outputs/lead_full586_lp.json')),
 'w3':{'H_slsqp_fun':json.load(open(S/'w3_counterexample_check/outputs/02_slsqp.json'))['H']['fun'],'uniform_fun':json.load(open(S/'w3_counterexample_check/outputs/02_slsqp.json'))['uniform']['fun'],'status':'SLSQP from H/uniform returns same positive values; no Q<0/counterexample; no dual.'},
 'w5_audit':{k:v for k,v in json.load(open(S/'w5_phase21_audit/outputs/verify_phase21_audit.json')).items() if k in ('pass','audit_complete','discrepancies')},
 'verdict':'Orbit counts independently checked: group order16464; raw monomials 1,343,58996,6784540 match comb; orbit counts [1,1,20,564]=586 and orbit-size sums match. Sampled full586 degree<=3 Handelman orbit-sum evaluation system M c=q,c>=0 is infeasible numerically (M140: HiGHS status2; rounded rational y/1000 gives q.y=-.00122398<0, min A^T y=+1.1844e-9>0; w1 M180 similar dual min bTy<0). This numerically rules out a degree<=3 orbit-sum Handelman representation Q=sum c_o S_o with c_o>=0 on those samples (conditional on saved numeric A,q; not exact rational/interval certificate of exact algebraic values). It is NOT a proof Q<0 or Q>=0, not a global SDP/Handelman dual gap, not a certificate; higher-degree Handelman/SOS remain open. No feasible c/certificate exists in outputs; no counterexample Q<0; no Bellman/R_full/R_rep new counterexample. No exact rational nonnegativity/PSD/dual certificate.'}
(ROOT/'outputs'/'handelman_sos_phase21_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print('orbits',orb); print('num check',num); print('w1full LP',w1b['LP'],'farkas',w1b['farkas']); print('w5',out['w5_audit'])
