"""Round-2 final exact summary for lq-p1-w13 (d5 367->368 push).

Verifies the read-only d=5 M=367 seed by two independent exact methods, checks
the saved PT best-energy states (all M=368 with exactly 1 conflicting pair ->
NOT independent sets / NOT witnesses), hashes files, and collects the PT run
statistics from captured stdout logs.
"""
import os, sys, json, hashlib, re, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common5 as C

SEEDS = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds'))
SEED = os.path.join(SEEDS, 'd5_M367.txt')
BASELINE = '3.2588407547461085'


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def main():
    t0 = time.time()
    out = {}
    pts = C.load_seed_txt(SEED).astype(np.int64)
    M = len(pts)
    idx = C.points_to_idx(pts)
    out['seed'] = {'path': 'seeds/d5_M367.txt', 'sha256': sha256_file(SEED), 'M': int(M),
                   'distinct': int(len(set(idx.tolist()))), 'd': C.D}
    hit, _ = C.build_hit(idx)
    out['seed']['conflicting_pairs'] = C.conflict_pairs_from_hit(hit, idx)
    occ = np.zeros(C.N, dtype=bool); occ[idx] = True
    hu = hit[~occ]
    out['seed']['unoccupied'] = int(len(hu))
    out['seed']['unoccupied_min_hit'] = int(hu.min())
    out['seed']['maximal'] = bool(hu.min() >= 1)
    out['seed']['hit1_unoccupied'] = int((hu == 1).sum())
    out['seed']['unoccupied_hit_histogram'] = {str(int(v)): int(c)
        for v, c in zip(*np.unique(hu, return_counts=True))}
    print('seed M=%d sha256=%s conflicts=%d maximal=%s hit1=%d' % (
        M, out['seed']['sha256'], out['seed']['conflicting_pairs'],
        out['seed']['maximal'], out['seed']['hit1_unoccupied']))

    okA, msgA = C.verify_method_a_bitmask(pts.tolist())
    okB, msgB = C.verify_method_b_fast(pts)
    okC, msgC, cc = C.verify_hit_count(pts)
    out['exact_verification'] = {
        'method_A_bigint_bitmask': bool(okA), 'method_A_msg': msgA,
        'method_B_direct_cyclic_pairwise': bool(okB), 'method_B_msg': msgB,
        'method_C_hit_conflict_count': bool(okC), 'method_C_conflicts': int(cc),
        'seed_verified_zero_conflict': bool(okA and okB and okC)}
    print('method A', okA, '| method B', okB, '| method C', okC)

    from fractions import Fraction
    base = Fraction(BASELINE)
    out['thresholds'] = {}
    for m in (367, 368, 370):
        f = Fraction(m)
        beats = bool(f > base ** 5)
        out['thresholds']['M=%d' % m] = {'root_float': float(f ** Fraction(1, 5)),
                                         'beats_certified_baseline': beats}
        print('M=%d root=%.12f beats_baseline=%s' % (m, float(f ** Fraction(1, 5)), beats))

    # saved PT states
    states = {}
    for fn in sorted(os.listdir(HERE)):
        if fn.startswith('r2') and fn.endswith('.txt') and '_E' in fn:
            arr = C.load_seed_txt(os.path.join(HERE, fn)).astype(np.int64)
            m = len(arr)
            ii = C.points_to_idx(arr)
            hh, _ = C.build_hit(ii)
            conf = C.conflict_pairs_from_hit(hh, ii)
            states[fn] = {'M': int(m), 'conflicting_pairs': int(conf),
                          'is_independent_set': bool(conf == 0),
                          'sha256': sha256_file(os.path.join(HERE, fn))}
            print('PT state %-32s M=%d conflicts=%d' % (fn, m, conf))
    out['pt_best_states'] = states

    # parse PT stdout logs
    runs = {}
    for fn in sorted(os.listdir(HERE)):
        if not (fn.startswith('output_pt_r2') and fn.endswith('_stdout.txt')):
            continue
        with open(os.path.join(HERE, fn)) as fh:
            txt = fh.read().splitlines()
        init = next((l for l in txt if l.startswith('INIT ')), '')
        prog = [l for l in txt if l.startswith('step=')]
        found = [l for l in txt if 'FOUND_E0' in l]
        last = prog[-1] if prog else ''
        tag = fn[len('output_pt_r2'):-len('_stdout.txt')]
        runs['r2' + tag] = {
            'log': fn, 'init_line': init, 'last_progress': last,
            'found_E0_lines': found,
            'n_progress_lines': len(prog),
        }
        print('run r2%s: %s | %s | FOUND_E0=%d' % (tag, init, last, len(found)))
    out['pt_runs'] = runs
    out['any_E0_found'] = any(len(r['found_E0_lines']) > 0 for r in runs.values())
    out['witness_files'] = [f for f in sorted(os.listdir(HERE)) if f.startswith('witness')]
    out['elapsed_s'] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, 'output_summary.json'), 'w') as f:
        json.dump(out, f, indent=1)
    print('wrote output_summary.json elapsed %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
