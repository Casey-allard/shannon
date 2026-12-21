"""Aggregate qd-p3-w13 results into outputs/summary.json and submission.json."""
import json, hashlib, os, datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def load(rel):
    with open(os.path.join(ROOT, rel)) as f:
        return json.load(f)
def sha(rel):
    with open(os.path.join(ROOT, rel), 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()

bp = load('outputs/bp_decimation_results.json')
qstats = load('outputs/quotient_best_stats.json')
vseed = load('outputs/verify_seed_control.json')
vcos = load('outputs/verify_coset_M31213.json')
vfull = load('outputs/verify_fullbp_M8877.json')
full_hist = {t: load(f'outputs/full_d9_{t}_hist.json') for t in ['k0zero','all1','timing']}

def vinfo(rep):
    res = rep['results'][0]
    d = res['details']
    return {
        'ok': rep['ok'], 'status': res['status'], 'accepted': res['accepted'],
        'claimed_M': d.get('claimed_M'), 'd': d.get('d'),
        'beats_certified_baseline': d.get('beats_certified_baseline'),
        'root_M': d.get('bound_certificate', {}).get('root_M'),
        'minimal_integer_M_to_beat_baseline': d.get('bound_certificate', {}).get('minimal_integer_M_to_beat_baseline'),
        'checks_passed': sum(1 for c in res.get('checks', []) if c.get('ok', c.get('pass', False))),
        'checks_total': len(res.get('checks', [])),
        'report_sha256': None,
    }

summary = {
  'agent': 'qd-p3-w13', 'pod': 'pod3_lower_bound', 'seat': 'nonK5 (Part B seat 2/12)',
  'subtask': 'd=9 twisted-phase k0!=0 global belief/warning propagation decimation',
  'timestamp_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
  'baseline': '3.2588407547461085', 'd9_threshold_to_beat_baseline': 41455,
  'prior_best_explicit_d9': 39636,
  'status': 'explored_negative_no_improvement',
  'outcome': 'No new record; no baseline-beating witness. Best overall witness is the verified prior d9 39636 control. Best own construction: M=31213 coset-quotient twisted-phase BP lift (|T|=13 cosets of a 7^4 linear code). Direct full-Z7^9 mean-field BP produced valid M=8877 (k0=0) and M=3750 (k0=all-ones tilt), both far below seed.',
  'structural_findings': {
    'closed_neighborhood_at_most_one_is_not_independence': 'In C7^boxtimes9 the closed neighborhood N[v]=v+{-1,0,1}^9 is not a clique (its elements can differ by 2 in a coordinate). Requiring at most one selected point per N[v] bounds M <= 7^9/3^9 = 2050.45 (<=2050), so that literal factor-graph constraint cannot be used to beat 39636; the exact constraints are pairwise x_u+x_v<=1 for cyclic L-infinity adjacent pairs (degree 3^9-1=19682).',
    'quotient_construction': 'For a cube-free dim-4 F7 subspace H=rowspace[I4|A] <= F7^9, the quotient F7^5 Cayley graph with S=pi(B)\\{0} (B={0,+-1}^9) has independent sets T lifting to |T|*2401-point independent sets in Z7^9. We optimized A by F7 hill-climb to reduce |S| from random mean 12061 to 3380 (cube-free always enforced). Theta bound on quotient alpha is floor(48696.23/2401)=20; Hoffman bound is 3549 (loose). Heuristic LNS clique reached 13.',
    'twisted_phase_effect': 'On the gauge-reduced F7^5 quotient, twisted-phase BP decimation with k0!=0 reached |T|=13 (M=31213, k0=(1,1,1,1,1), lam=6.0, amp=1.2) versus |T|<=11 (M<=26411) for k0=0 in the same schedule; WP reached |T|=12 (k0=e0) vs 11 (k0=0). Nonzero phase tilt breaks the uniform Bragg lock-in and gives a real but sub-threshold gain.',
    'full_tori_bp': 'Direct full Z7^9 soft-BP/TAP mean-field (separable periodic 3^9 box convolution, float32, 6 damping iter alpha=0.08, lam=12.6) stayed nearly uniform: k0=0 max_h=-6.85, sum_belief=40182; k0=all-ones amp=1.5 max_h=-6.52, sum_belief=40380 (mean h~-6.8). Greedy decimation over top 250000 beliefs gave 8877 (k0=0) and 3750 (k0=all-ones); the all-ones tilt clustered beliefs more, reducing greedy yield. Both sets exactly verified 0-conflict.'
  },
  'quotient_best_A': qstats,
  'quotient_bp_wp_results': [
      {k: row[k] for k in ['label','mode','k0','lam','amp','T_size','M_coset','quotient_independent','elapsed_s']}
      for row in bp['results']],
  'bp_best': {'label': bp['best_label'], 'T_size': bp['best_T_size'],
              'M_coset': bp['best_M_coset'], 'T': bp['best_T']},
  'full_d9_bp': {t: {'M': h['M'], 'exact_independent': h['exact_independent'],
                     'k0': h['k0'], 'amp': h['amp'], 'lam': h['lam'],
                     'hist': h['hist']} for t, h in full_hist.items()},
  'witnesses': {
    'seed_control_M39636': {
        'path': 'witnesses/qd-p3-w13-d9-M39636-seed-control-v1.json',
        'sha256': sha('witnesses/qd-p3-w13-d9-M39636-seed-control-v1.json'),
        'M': 39636, 'd': 9, 'new_record': False, 'role': 'best verified witness overall (prior seed control copy)',
        'verification': vinfo(vseed)},
    'own_best_M31213': {
        'path': 'witnesses/qd-p3-w13-d9-M31213-coset-bp-v1.json',
        'sha256': sha('witnesses/qd-p3-w13-d9-M31213-coset-bp-v1.json'),
        'M': 31213, 'd': 9, 'new_record': False, 'role': 'best own construction from twisted-phase quotient BP decimation',
        'verification': vinfo(vcos)},
    'full_bp_M8877': {
        'path': 'witnesses/qd-p3-w13-d9-M8877-full-bp-k0zero-v1.json',
        'sha256': sha('witnesses/qd-p3-w13-d9-M8877-full-bp-k0zero-v1.json'),
        'M': 8877, 'd': 9, 'new_record': False, 'role': 'direct full-Z7^9 BP diagnostic (negative)',
        'verification': vinfo(vfull)},
  },
  'artifacts': {
    'scripts': ['scripts/f7quot.py','scripts/explore_A.py','scripts/try_mis.py','scripts/mis_search.py',
                'scripts/sample_quots.py','scripts/spectral_quot.py','scripts/bp_decimation.py',
                'scripts/bp_full_d9.py','scripts/make_summary.py'],
    'results': ['outputs/bp_decimation_results.json','outputs/quotient_best_stats.json',
                'outputs/T_bp_best.npy','outputs/bestA_k4.npy',
                'outputs/full_d9_k0zero_pts.npy','outputs/full_d9_all1_pts.npy',
                'outputs/full_d9_k0zero_hist.json','outputs/full_d9_all1_hist.json'],
    'logs': ['logs/bp_decimation_stdout.txt','logs/full_d9_timing_stdout.txt',
             'logs/full_d9_k0zero_stdout.txt','logs/full_d9_all1_stdout.txt'],
    'verification_reports': ['outputs/verify_seed_control.json','outputs/verify_coset_M31213.json',
                             'outputs/verify_fullbp_M8877.json']},
  'summary': 'Honest negative result for the d=9 record: no baseline beat (M>=41455) and no improvement over prior 39636. Twisted-phase k0!=0 BP/WP decimation on a gauge-reduced F7^5 quotient improves over k0=0 within that family (13 vs 11 cosets -> M=31213 vs 26411), but the absolute best own witness is M=31213. Direct full-Z7^9 mean-field BP stayed near-uniform (M=8877 k0=0, 3750 tilted). Literal closed-neighborhood at-most-one constraints would cap M<=2050 and are not equivalent to independence; exact pairwise formulation used. All saved sets pass the pinned verifier with 0 conflicts.'
}
with open(os.path.join(ROOT, 'outputs', 'summary.json'), 'w') as f:
    json.dump(summary, f, indent=1)

submission = {
  'agent': 'qd-p3-w13', 'seat': 'nonK5', 'pod': 'pod3_lower_bound',
  'subtask': 'd=9 twisted-phase k0!=0 global belief/warning propagation decimation',
  'status': 'explored_negative_no_improvement',
  'best': {'d': 9, 'M': 39636, 'new_record': False, 'beats_certified_baseline': False,
           'note': 'best verified witness is the prior d9 108x367 product seed copied as control',
           'own_best': {'d': 9, 'M': 31213, 'new_record': False,
                        'construction': '13 cosets of a 7^4 cube-free F7 subspace in Z7^9 (twisted-phase quotient BP, k0=(1,1,1,1,1))'},
           'full_torus_bp_best': {'d': 9, 'M': 8877, 'k0': '0', 'new_record': False}},
  'witness_path': 'witnesses/qd-p3-w13-d9-M39636-seed-control-v1.json',
  'own_witness_path': 'witnesses/qd-p3-w13-d9-M31213-coset-bp-v1.json',
  'verification': {
     'seed_control_M39636': vinfo(vseed),
     'own_best_M31213': vinfo(vcos),
     'full_bp_M8877': vinfo(vfull),
     'verifier': 'checks/verify_lower_and_quantum.py v1.1.0 pinned, both exact methods',
     'all_saved_witnesses_accepted': True,
     'baseline_beating_witness_found': False},
  'artifacts': summary['artifacts'],
  'summary': summary['summary'],
  'structural_findings': summary['structural_findings'],
  'thresholds': {'d9_baseline_threshold_M': 41455, 'prior_best_explicit_d9': 39636},
  'summary_json': 'outputs/summary.json',
  'timestamp_utc': summary['timestamp_utc']
}
with open(os.path.join(ROOT, 'submission.json'), 'w') as f:
    json.dump(submission, f, indent=1)
print('wrote outputs/summary.json and submission.json')
