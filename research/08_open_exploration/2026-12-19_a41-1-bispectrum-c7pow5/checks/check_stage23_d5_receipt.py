#!/usr/bin/env python3
"""Read and sanity-check the existing Stage-23 Cycle-2 C7^5 full Las1.5 (3-point) receipt.

The full SDP was solved in Stage 23 (`wd_c2_d1_c75_full_las15_f32_woodbury.py`), not
re-solved here.  This checker records the provenance and the stored certified dual UB.
"""
import json, math
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
ROOT = CAMP.parents[2]
WEDGE = ROOT/'research/02_discovery_stages/stage23/cycle2/wedge_d'
src = WEDGE/'wd_c2_d1_c75_full_las15_f32_woodbury.json'
ver = WEDGE/'wd_c2_verify_all_out.json'
d = json.loads(src.read_text())
v = json.loads(ver.read_text())
theta = 7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
th5 = theta**5
r = d['d5_c3le5']
assert int(r['n_irreps']) == 32 and int(r['tot_dim']) == 16564 and int(r['nx_z']) == 57238 and int(r['max_c3']) == 5
assert r['strictly_beats_theta_d'] is False
assert v['check4_d1_las15_d5']['pass'] is True
assert v['all_checks_passed'] is True
out = {
 'source_script':str(src.relative_to(ROOT)),
 'stage23_check_file':str(ver.relative_to(ROOT)),
 'd5_c3le5': {k:r[k] for k in ['certified_las15_ub_f64','theta_d','strict_gap_below_theta_d','pct_gap_below_theta_d','strictly_beats_theta_d','max_viol_f64','max_eig_f64' if False else 'max_g_pos_f64','min_eig_f64','n_irreps','tot_dim','nx_z','max_c3']},
 'd5_full_lbfgs_exact_f64_cert':json.loads((WEDGE/'wd_c2_d1_c75_full_lbfgs_truth.json').read_text())['d5_full_simplex']['exact_f64_cert'],
 'theta5_recomputed':th5,
 'stage23_verification_check4':v['check4_d1_las15_d5'],
 'stage23_all_checks_passed':v['all_checks_passed'],
 'compare_378_times_root': float(r['certified_las15_ub_f64'])-378.0,
 'compare_3p2772_pow5': float(r['certified_las15_ub_f64'])-(3.2772**5),
 'conclusion':'The full C7^5 symmetry-reduced 3-point/Las1.5 SDP dual is 401.9426585028, equal to theta_7^5=401.9426585011 to 1.74e-9; it does not push below 378 or below theta.'
}
(HERE/'c7pow5_prior_las15_receipt.json').write_text(json.dumps(out,indent=1)+'\n')
print('Stage23 d5 full Las1.5 UB:',r['certified_las15_ub_f64'])
print('theta^5:',th5,'difference:',r['certified_las15_ub_f64']-th5)
print('check4 pass:',v['check4_d1_las15_d5']['pass'],'all checks:',v['all_checks_passed'])
