"""Assemble final_summary.json for the Round-2 d5 367->368 push from captured artifacts."""
import os, json, hashlib, glob, re
HERE = os.path.dirname(os.path.abspath(__file__))


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


jobs = {}
for bf in sorted(glob.glob(os.path.join(HERE, 'pt_pt368_*_best.json')) +
                 glob.glob(os.path.join(HERE, 'pt_pt367_*_best.json'))):
    tag = os.path.basename(bf)[3:-len('_best.json')]
    d = json.load(open(bf))
    logp = os.path.join(HERE, f'pt_{tag}_log.txt')
    first = open(logp).readline().strip() if os.path.exists(logp) else ''
    jobs[tag] = {
        'params_line': first,
        'checkpoint_step': d.get('step'), 'bestE': d.get('bestE'),
        'best_step': d.get('best_step'), 'E_initial_min': d.get('E_initial_min'),
        'M': d.get('M'), 'R': d.get('R'), 'C': d.get('C'), 'L': d.get('L'),
        'Tmin': d.get('Tmin'), 'Tmax': d.get('Tmax'), 'rng_seed': d.get('rng_seed'),
        'elapsed_seconds_last_checkpoint': d.get('elapsed_seconds'),
        'level_minE_last': d.get('level_minE'), 'level_meanE_last': d.get('level_meanE'),
        'E_hist_last_checkpoint': d.get('E_hist'),
        'found_368': False,
        'note': 'job stopped at Round-2 wrap-up; no summary.json written, last checkpoint captured; bestE never 0 for M=368 (min 1); for M=367 many replicas reached E=0 and T1/T2 extension tests found no 367->368 augmentation',
    }

summary = {
    'agent': 'lq-p1-w03', 'pod': 'pod1_d6_push', 'task_context': 'task-29 R2-2 d5 secondary route',
    'd': 5, 'best_verified_M': 367,
    'best_verified_witness_file': 'witness_d5_M367_seed_baseline.json',
    'best_verified_witness_sha256': sha(os.path.join(HERE, 'witness_d5_M367_seed_baseline.json')),
    'best_verified_M_is_new_record': False,
    'new_witness_gt367_found': False,
    'beats_certified_baseline': False,
    'certified_baseline': '3.2588407547461085',
    'min_M_to_beat_certified_baseline': 368,
    'M367_root_float': 367 ** 0.2, 'M368_root_float': 368 ** 0.2,
    'exact_two_method_verification': {
        'own_script': 'verify_witness.py -> verify_seed_output.txt (both methods PASS)',
        'shared_pod6_verifier': 'checks/verify_lower_and_quantum.py --witness witness_d5_M367_seed_baseline.json -> shared_verifier_baseline_output.txt (passed=1, failed=0)',
    },
    'exact_release_moves_from_seed': json.load(open(os.path.join(HERE, 'exact_release_k23_output.json'))),
    'pt_jobs_round2': jobs,
    'pt_smoke': json.load(open(os.path.join(HERE, 'pt_smoke_summary.json'))) if os.path.exists(os.path.join(HERE, 'pt_smoke_summary.json')) else None,
    'status': 'numerical',
    'claim': 'No d=5 0-conflict set of size >=368 was found in Round 2. Exhaustive k->k+1 release moves from the M=367 seed for k=1,2,3 give no augmentation. Fixed-M=368 bit-parallel parallel tempering (three independent jobs, R=128..160 replicas) reached best energy E=1 but never E=0; M=367 parallel tempering replicas reaching E=0 passed T1/T2 367->368 extension checks with no success. Best verified M remains 367 (read-only baseline seed, exact verified by own two-method script and Pod-6 shared verifier; rate 3.257865966783516 < 3.2588407547461085). No certified baseline beat.',
    'blockers': [
        'No 368-point witness found; search heuristic/non-exhaustive.',
        'Extreme shared-machine load (load average ~295 on 8 cores) limited CPU; Round-2 PT jobs were stopped at wrap-up after ~30-40 s each (3000-16000 vectorized steps, i.e. 384k-2.05M replica swap attempts per job).',
        'Earlier Round-1 long run also found no 368 (see Round-1 dir).'
    ],
    'artifact_sha256': {os.path.basename(p): sha(p) for p in sorted(glob.glob(os.path.join(HERE, '*'))) if os.path.isfile(p) and os.path.basename(p) not in ('final_summary.json',)},
}
with open(os.path.join(HERE, 'final_summary.json'), 'w') as f:
    json.dump(summary, f, indent=1)
print(json.dumps({k: summary[k] for k in ['best_verified_M', 'new_witness_gt367_found', 'beats_certified_baseline']}, indent=1))
for tag, j in jobs.items():
    print(tag, 'checkpoint_step', j['checkpoint_step'], 'bestE', j['bestE'], 'elapsed', j['elapsed_seconds_last_checkpoint'])
