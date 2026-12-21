#!/usr/bin/env python3
import json, hashlib, time
from pathlib import Path
from fractions import Fraction
camp=Path(__file__).resolve().parents[4]
outdir=camp/'runs/round1/pod6_audit/out/audit_round1'
a=json.loads((outdir/'audit_round1.json').read_text())
p2best=json.loads((outdir/'pod2_best_recompute.json').read_text())
w09chunk=json.loads((outdir/'pod5_lean/w09_chunked_baseline.json').read_text())
prot_content=json.loads((outdir/'protected_content_compare.json').read_text())
prot_mtime=json.loads((outdir/'protected_mtime_check.json').read_text())
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for c in iter(lambda:f.read(1<<20),b''): h.update(c)
    return h.hexdigest()
pod1=a['pods']['pod1_quantum_upper']; pod2=a['pods']['pod2_quantum_lower']; pod3=a['pods']['pod3_lower_bound']
pod4=a['pods']['pod4_upper_frontiers']; pod5=a['pods']['pod5_lean']
def tiny(e,keys): return {k:e.get(k) for k in keys}
p1_npa=[tiny(e,['path','ok','accepted','failed_checks','id']) for e in pod1['manifests']['npa_degree4']]
p1_rf=[tiny(e,['path','ok','accepted','claim_id','claim_type','certificate_kind','failed_checks']) for e in pod1['rational_farkas']]
for i,e in enumerate(pod1['rational_farkas']):
    s=e.get('summary') or {}
    p1_rf[i]['summary_selected']={k:s.get(k) for k in ('equations','psd_blocks','free_variables','max_block_size','total_psd_entries','psd_blocks_verified','dual_objective','margin') if k in s}
p2_povm=[tiny(e,['path','ok','accepted','id','failed_checks']) for e in pod2['manifests']['povm_code']]
p2_strict=pod2['independent_strict_gate']['povm']
p3_heavy=[]
for h in pod3['witnesses']['heavy']:
    p3_heavy.append({'representative':h['representative'],'files':h['files'],'d':h['d'],'M':h['M'],
      'verified':h['verified'],'method':h['method'],'product_split':h.get('product_split'),
      'pinned_grid_ok':bool(h.get('pinned_grid_exact',{}).get('ok')),
      'pinned_grid_seconds':h.get('pinned_grid_exact',{}).get('seconds'),
      'w23_boxsum_accepted':h.get('w23_boxsum_exact',{}).get('accepted'),
      'factor_results':[{'path':f.get('path'),'ok':f.get('ok'),'accepted':f.get('accepted')} for f in h.get('factor_results',[])]})
p3_rejected=[]
for r in a['aggregate']['quarantined_or_rejected_witness_sets']:
    if r.get('pod')=='pod3_lower_bound':
        p3_rejected.append({'d':r.get('d'),'M':r.get('M'),'path':r.get('path'),'files':r.get('files'),'failed_checks':r.get('failed_checks')})
p5_lean=[tiny(e,['agent','path','ok','accepted','failed_checks','seconds','n_checks','replay_present','replay_identity']) for e in pod5['manifests']['lean_module']]
p5_aux_man=pod5['manifests']['lean_module_auxiliary_excluded']
p5_aux_w=[{'path':e['path'],'d':e.get('d'),'M':e.get('M'),'failed_checks':e.get('failed_checks')} for e in pod5['witnesses']['small_medium_results']]
thresholds={d:int(Fraction('3.2588407547461085')**d // 1 + 1) for d in range(1,13)}
best={int(k):v for k,v in a['aggregate']['best_verified_M_by_d'].items()}
sync={
 'sync':'SYNC_01','campaign':'2026-12-21_144agent-quantum-decision-and-d10-breakthrough','base_commit':'a5a45703',
 'generated_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
 'auditor':'qd-pod6 (Pod 6 independent adversarial audit)','tree':'a7e8c2de89848c9d','shared_task':'task-40',
 'verdict':{
   'corridor':'3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 (unchanged)',
   'alpha_star_bracket':'10 <= alpha*(C7⊠²) <= 11 (unchanged; not decided)',
   'verified_baseline_beats':0,
   'verified_unique_lower_witness_point_sets':a['aggregate']['counts']['verified_witnesses'],
   'new_baseline_beating_records':[],
   'verified_new_below_baseline_intermediates':[
      {'d':9,'M':39652,'note':'exceeds prior d9 39636 by 16; exact verified; below d9 threshold 41455'},
      {'d':11,'M':411232,'note':'heterogeneous Gao d5xd6; exact verified; below d11 threshold 440246'},
      {'d':12,'M':1352762,'note':'product 367x3686; exact verified; below d12 threshold 1434689'}],
   'recovery_or_equal_records':[
      {'d':10,'M':134753,'note':'equal of prior BPZ d10 record; recovered/verified; 340 short of 135093'},
      {'d':10,'M':134705,'note':'seed/starting point; verified; 388 short'}],
   'accepted_upper_certificates':0,'accepted_m11_povm_codes':0,
   'lean_manifests_accepted_by_v110_rerun':23,
   'lean_manifests_kernel_replay_valid_including_w09_artifact_resolution':24},
 'verifiers':{
   'verify_lower_and_quantum':{'version':'1.1.0','sha256':a['verifier_lq_sha256'],'selftest':a['selftests']['verify_lower_and_quantum'],'unchanged_from_base':True},
   'verify_rational_farkas':{'version':'1.0.1','sha256':a['verifier_rf_sha256'],'selftest':a['selftests']['verify_rational_farkas']}},
 'audit_method':{
   'audit_driver':'runs/round1/pod6_audit/scripts/audit_run1.py',
   'audit_json':'runs/round1/pod6_audit/out/audit_round1/audit_round1.json',
   'witnesses':'independent JSON walk; discrete_z7 deduplicated by canonical point set (d, sorted points): 87 Pod3 files -> 72 unique raw sha -> 47 unique canonical point sets; fresh pinned verifier per unique small/medium set (pool 6); d>=11,M>150000 handled by exact structural checks: d11 M411040/M411232 via pinned conflict_bigint_grid exact algorithm in fresh process (+ w23 boxsum second exact implementation; product factor checks for 411040), d12 M1352762 via exact Cartesian product set equality + fresh pinned verifier on factors + fresh w23 boxsum exact checker. No floats used for any lower-bound verdict.',
   'manifests':'fresh pinned verifier --manifest on every npa_degree4/povm_code manifest; fresh --manifest --rerun-lean on all 24 official Pod5 Lean manifests; Pod6 rational_farkas verifier --manifest on all rational_farkas manifests; strict independent POVM gate on v1.1.0-accepted POVM results.',
   'known_v110_defects_compensated':['povm_code missing/non-object data false-accept: all accepted POVM results independently gated; 2 accepted results are Pod2 intentional CAVEAT probes -> counted m11 codes = 0','npa_degree4 self-declared float acceptance: none accepted; exact exclusion requires rational_farkas','Lean static-only capture trust: --rerun-lean passed on all 24 official manifests; pinned identity checked','scan-dir skips malformed JSON: independent JSON classification walk found 0 unparseable candidate-like files in Pods1-5','w09 baseline_clean false-negative is verifier maxErrors=100 artifact: chunked Init check 214/214 unknown']},
 'pods':{
  'pod1_quantum_upper':{'roster_headcount':pod1['meta'].get('roster_headcount'),'agent_dirs':pod1['meta']['agent_dirs'],'submissions':pod1['meta']['agents_with_submission'],'readmes':pod1['meta']['agents_with_README'],'report_present':bool(pod1['meta']['has_POD_REPORT_md'] and pod1['meta']['has_POD_REPORT_json']),
    'outcome':'honest negative: no alpha*<=10 certificate, no exact/rational Farkas dual, no CLARABEL/high-precision solve; four blockers addressed per report',
    'npa_degree4':p1_npa,'rational_farkas':p1_rf,
    'witnesses':{'files_total':pod1['witnesses']['files_total'],'unique_groups':pod1['witnesses']['unique_canonical_groups']},
    'claims_audit':{'alpha_star_le_10_proved':False,'exact_certificate_accepted':False,'carry_forward':'no accepted certificate; SCS/CLARABEL diagnostics only; V_Q strengthened model is a Round-2 lead, not a proof'}},
  'pod2_quantum_lower':{'roster_headcount':pod2['meta'].get('roster_headcount'),'agent_dirs':pod2['meta']['agent_dirs'],'submissions':pod2['meta']['agents_with_submission'],'readmes':pod2['meta']['agents_with_README'],'report_present':bool(pod2['meta']['has_POD_REPORT_md'] and pod2['meta']['has_POD_REPORT_json']),
    'outcome':'honest negative: no m=11 code, no residual <1e-12, 0 accepted m11 manifests; alpha* bracket unchanged',
    'povm_code_summary':{'checked':22,'ok_controls':sum(1 for e in pod2['manifests']['povm_code'] if e.get('ok')),'accepted_by_v110':sum(1 for e in pod2['manifests']['povm_code'] if e.get('accepted')),'strict_independent_counted_m11_codes':sum(1 for g in p2_strict if g.get('counts_as_verified_m11_code'))},
    'povm_code_manifests':p2_povm,
    'v110_accepted_are_caveat_probes':[{'path':g['path'],'id':g.get('id'),'independent_failed':g['independent'].get('failed'),'counts_as_verified_m11_code':g.get('counts_as_verified_m11_code')} for g in p2_strict],
    'best_residual_recomputation':p2best,
    'claims_audit':{'best_residual_claimed':1.638784746466563e-6,'independently_recomputed':p2best['residual_metric'],'below_1e-12':False,'exact_covariant_no_go':'reported m<=7 for full Z7^2-covariant d=7 ensembles (report-level structural result; not re-proved here)','carry_forward':'no m11 code; near-uniform GNS/polished artifacts; redirect recommended'}},
  'pod3_lower_bound':{'roster_headcount':pod3['meta'].get('roster_headcount'),'agent_dirs':pod3['meta']['agent_dirs'],'submissions':pod3['meta']['agents_with_submission'],'readmes':pod3['meta']['agents_with_README'],'report_present':bool(pod3['meta']['has_POD_REPORT_md'] and pod3['meta']['has_POD_REPORT_json']),
    'outcome':'0 baseline-beating witnesses; all non-quarantined unique canonical witnesses verified exact; 3 invalid provisional d10 sets rejected/quarantined; best d10 134753 recovery/equal (not new record)',
    'witnesses':{'files_total':pod3['witnesses']['files_total'],'unique_canonical_groups':pod3['witnesses']['unique_canonical_groups'],'verified_unique_groups':sum(1 for r in a['aggregate']['verified_lower_witnesses'] if r.get('pod')=='pod3_lower_bound'),'rejected_or_quarantined_unique_groups':len(p3_rejected),'heavy':p3_heavy,'rejected_quarantined':p3_rejected},
    'verified_best_by_d':{str(d):best[d] for d in sorted(best)},
    'thresholds':{str(d):thresholds[d] for d in range(1,13)},
    'claims_audit':{'baseline_beating_claimed':0,'verified_baseline_beats':0,'new_world_records':False,'d10_best':'134753 (recovery/equal of prior BPZ); 134705 seed; both below 135093','intermediate_records':'d9 39652 (+16), d11 411232 (Gao d5xd6), d12 1352762 (367x3686 product) - all verified, all below baseline thresholds','retracted':'M=135002 (lead) and M=135002/135036 (w03) invalid 2-D mask-bug artifacts, quarantine confirmed rejected'}},
  'pod4_upper_frontiers':{'roster_headcount':pod4['meta'].get('roster_headcount'),'agent_dirs':pod4['meta']['agent_dirs'],'submissions':pod4['meta']['agents_with_submission'],'readmes':pod4['meta']['agents_with_README'],'report_present':bool(pod4['meta']['has_POD_REPORT_md'] and pod4['meta']['has_POD_REPORT_json']),
    'outcome':'no corridor move; no new upper bound below theta(C7); zero live candidates; assigned frontiers killed/closed or finite-d diagnostics only',
    'candidate_artifacts':{'npa_manifestos':0,'povm_or_witness_json':0,'total_candidate_manifests':0},
    'claims_audit':{'theta_prime_c7_cube_equals_theta_cube':"reported theta'(C7^3)=theta(C7)^3=36.51728326918374 exactly; no gap at level 1; not independently re-solved here",'group_orders':{'D7_wr_S3':16464,'C7_wr_S3':2058},'theta_c7_cube_value_checked':'36.51728326918374 matches (7cos(pi/7)/(1+cos(pi/7)))^3 to float64','corridor':'3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 unchanged','carry_forward':'no live upper-bound candidate; redirect capacity'}},
  'pod5_lean':{'roster_headcount':pod5['meta'].get('roster_headcount'),'agent_dirs':pod5['meta']['agent_dirs'],'submissions':pod5['meta']['agents_with_submission'],'readmes':pod5['meta']['agents_with_README'],'report_present':bool(pod5['meta']['has_POD_REPORT_md'] and pod5['meta']['has_POD_REPORT_json']),
    'outcome':'24 official Lean manifests re-run fresh with pinned --rerun-lean; kernel replay valid for all 24; 1 verifier baseline_clean false-negative (w09) resolved by chunked Init check; 0 forbidden tokens; axioms subset allowed',
    'lean_summary':pod5['lean_summary'],'lean_manifests':p5_lean,
    'lean_w09_resolution':{'agent':'qd-p5-w09','failed_check':'replay.file[0].baseline_clean','cause':'pinned verifier baseline Init check runs all 214 #print axioms in one Lean process; Lean default maxErrors=100 stops emitting messages after line 102, verifier flags remaining 20 declarations baseline_unexpected','kernel_replay':{'exit_zero':True,'no_problems':True,'all_declarations_printed':True,'capture_parsed_matches_replay':True,'pinned_identity':'sha256 1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, version 4.32.2'},'chunked_init_check':{'declarations':w09chunk['declarations'],'chunk_size':w09chunk['chunk_size'],'all_unknown_in_init':w09chunk['all_unknown_in_init'],'baseline_clean_chunked':w09chunk['baseline_clean_chunked'],'problems':w09chunk['problems']}},
    'axioms_audit':{'claimed_axiom_entries':1442,'manifest_parsed_axioms_union':['Classical.choice','Quot.sound','propext'],'forbidden_or_custom_axioms':[],'forbidden_static_tokens_accepted':0},
    'auxiliary_manifest_json_excluded':p5_aux_man,'auxiliary_witness_json_excluded_from_claims':p5_aux_w,
    'claims_audit':{'kernel_certificates_reported':'d5 M367 (two methods + lead), d6 M1120 (two methods), d8 M12143 (w10), d10 M134705 (lead + independent w09)','new_records_claimed':0,'rational_cert_readiness':'exact rational PSD/Cholesky/Farkas/Q(zeta7) modules ready; no concrete Pod1 dual or Pod2 POVM in Round 1'}}},
 'aggregate':{
   'verified_lower_witness_unique_point_sets':a['aggregate']['counts']['verified_witnesses'],'baseline_beats':0,
   'best_verified_M_by_d':{str(d):best[d] for d in sorted(best)},
   'thresholds':{str(d):thresholds[d] for d in range(1,13)},
   'rejected_or_quarantined_point_sets':len(a['aggregate']['quarantined_or_rejected_witness_sets']),
   'note':'44 verified unique lower witness point sets = 39 Pod3 small/medium unique sets + 5 Pod3 heavy unique sets. The 6 Pod5 auxiliary witness JSONs are not claims (schema.source missing/synthetic duplicate) and are excluded from survivor counts. 3 Pod3 invalid d10 point sets are quarantined/rejected and excluded.',
   'manifests':{'npa_degree4_checked':1,'npa_degree4_accepted':0,'povm_code_checked':22,'povm_code_accepted_by_v110':2,'povm_code_independent_strict_m11_codes':0,'rational_farkas_checked':2,'rational_farkas_accepted':0,'lean_official_checked':24,'lean_accepted_v110_rerun':23,'lean_kernel_replay_valid':24}},
 'retractions_and_quarantine':[
   {'source':'pod3 lead','artifact':'d10 M=135002 provisional witness','status':'invalid; quarantine in agents/qd-pod3/rejected_artifacts/; pinned verifier rejects conflict pair','root_cause':'2-D bitmask typo'},
   {'source':'pod3 w03','artifact':'d10 M=135002 and M=135036','status':'invalid; quarantine in agents/qd-p3-w03/INVALID_bug_mask_cavity/; pinned verifier rejects both','root_cause':'2-D bitmask bug'},
   {'source':'pod1','artifact':'prior claim 23 of 44 inequalities removable','status':'retracted in report; rank 21 does not imply semantic redundancy; model keeps all 44 rows'},
   {'source':'pod1','artifact':'prior w04 shift bug; prior w06 PSD svec row-major vs CLARABEL column-major','status':'retracted/corrected in report'},
   {'source':'pod4','artifact':'early group order / theta values / orbit counts','status':'corrections/errata recorded in report'},
   {'source':'pod5','artifact':'w09 verifier baseline_clean','status':'not a proof failure; verifier maxErrors=100 artifact; chunked Init check 214/214 unknown'}],
 'protected_paths':{
   'method':'w13 mtime/stat baseline-check and w14 content-hash compare re-run at SYNC_01; no git commands by Pod6',
   'baseline_mtime_entries':prot_mtime['counts']['baseline_entries'],'current_mtime_entries':prot_mtime['counts']['current_entries'],'mtime_counts':prot_mtime['counts'],
   'content_baseline_entries':prot_content['counts']['baseline_entries'],'content_current_entries':prot_content['counts']['current_entries'],'content_counts':{k:prot_content['counts'][k] for k in ('added','removed','modified','metadata_only','type_changed','unchanged_content')},
   'per_target_diffs':{t:{k:v[k] for k in ('added','removed','modified','metadata_only','type_changed')} for t,v in prot_content['per_target'].items()},
   'verdict':'all observed diffs confined exclusively to concurrent protected 2026-12-20 tournament subtree (externally active writer observed in runs/round2_agy); other six protected roots (ShannonC7, papers, RESULTS.md, research/02_discovery_stages, research/05_exact_theta_stages, prior 2026-12-21 campaign) have zero diffs. Pod6 wrote no protected path. Root should verify staged diff before commit.'},
 'round2_reallocation':[
   {'pod':'pod1_quantum_upper','recommendation':'Focus on strengthened degree-4 model with validated omitted V_Q Gram localizer blocks K_V (10 blocks, 13,552 svec rows; reported SCS max-p 0.00016974 after 158s, still decreasing, min eig -1.28e-5). Converge high-precision/CLARABEL (COLUMN-major svec!) or direct m=11 feasibility/Farkas; if dual found rationalize to Pod6 verify_rational_farkas.py then Pod5 kernel certification. Treat SCS numbers as diagnostics only.'},
   {'pod':'pod2_quantum_lower','recommendation':'Redirect bulk capacity: best numerical residual 1.6388e-6 is ~6 orders above 1e-12 and drifts to uniform floor; exact Z7^2-covariant d=7 no-go m<=7. Keep small exact Q(zeta7) search cell; redirect rest to Pod1 strengthened-model rebuild/higher-precision support and Pod3 d10 seed construction, or rational certificate instantiation with Pod5.'},
   {'pod':'pod3_lower_bound','recommendation':'Strongest baseline route remains d10: verified M=134753 needs +340 to 135093 (~0.25%). Attack missing object: a d5 367-code/gadget with >=21 compatible private pairs for Gao product (binary ceiling 135089 with t<=20; need t1*t2>=404), alternate d5 gadget families, and open size-358 cosets/cavity MILP; keep d9 39652/d11 411232/d12 1352762 as verified intermediates only. Do not re-polish d5 367 or d6 1120.'},
   {'pod':'pod4_upper_frontiers','recommendation':'No live candidates and no corridor move; close the frontier sweep and redirect exact-algebra/SDP seats to Pod1 V_Q strengthened-model certification / Pod5 rational certificate instantiation; do not re-run closed Buckets 1-37 families.'},
   {'pod':'pod5_lean','recommendation':'Rational certificate readiness: instantiate exact rational PSD/Cholesky/Farkas kernel certificate as soon as Pod1 supplies a rational dual, and kernel-certify any new Pod3 record (target d10 >=135093). Note w09 baseline_clean is a pinned-verifier chunking artifact; kernel replay is clean. Keep generic bucket compiler ready.'}],
 'artifacts':{
   'audit_json':'runs/round1/pod6_audit/out/audit_round1/audit_round1.json',
   'audit_driver':'runs/round1/pod6_audit/scripts/audit_run1.py',
   'pinned_grid_check':'runs/round1/pod6_audit/scripts/pinned_grid_check.py',
   'pod2_best_recompute':'runs/round1/pod6_audit/out/audit_round1/pod2_best_recompute.json',
   'w09_chunked_baseline':'runs/round1/pod6_audit/out/audit_round1/pod5_lean/w09_chunked_baseline.json',
   'protected_mtime_report':'runs/round1/pod6_audit/out/audit_round1/protected_mtime_check.json',
   'protected_content_report':'runs/round1/pod6_audit/out/audit_round1/protected_content_compare.json',
   'pod_reports':{p:f'runs/round1/{p}/POD_REPORT.md' for p in ['pod1_quantum_upper','pod2_quantum_lower','pod3_lower_bound','pod4_upper_frontiers','pod5_lean']},
   'pod_rosters':{p:f'runs/round1/{p}/ROSTER.json' for p in ['pod1_quantum_upper','pod2_quantum_lower','pod3_lower_bound','pod4_upper_frontiers','pod5_lean']}},
 'audit_limitations':[
   'Pod4 theoretical kills/corrections are reviewed from report/evidence; no candidate manifest or witness existed to re-run; no independent re-solve of killed mechanisms.',
   'Pod3 d11/d12 pinned verifier default path was not completed (d11 M411040 ~29m33s per w21; d12 impractical): exact structural product+factor verification, pinned exact grid algorithm (d11), and independent w23 boxsum exact checker were used freshly; all agree.',
   'Pods 1-3 numerical solver claims (SCS/CLARABEL diagnostics, near-candidate residuals) are not re-solved except independent recomputation of Pod2 best d7/r49 residual; they are not accepted as certificates.',
   'Auxiliary fixture/template manifests and non-claim synthetic witnesses were excluded from claim counts as documented.'],
}
camp=Path(__file__).resolve().parents[4]
p=camp/'SYNC_01.json'
p.write_text(json.dumps(sync,indent=2,sort_keys=True)+'\n')
print('wrote',p,'sha',sha(p))
