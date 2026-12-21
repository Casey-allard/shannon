"""Final exact summary for lq-p1-w13 (d=7 SA/PT track).

Exact checks (two independent methods on the read-only d=7 M=3686 seed):
  A. Python big-integer bitmask + torus-translation test (common.verify_method_a_bitmask)
  B. direct cyclic-coordinate / Chebyshev pairwise test (common.verify_method_b_fast)
Also records the exact conflict count of the best PT states (M=3687, E=1 -> NOT
independent sets), SHA-256 hashes, and the threshold arithmetic.
"""
import os, sys, json, hashlib, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C

SEEDS = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds'))
SEED = os.path.join(SEEDS, 'd7_M3686.txt')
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
    pts = C.load_seed_txt(SEED)
    M = len(pts)
    idx = C.points_to_idx(pts)
    out['seed'] = {
        'path': 'seeds/d7_M3686.txt',
        'sha256': sha256_file(SEED),
        'M': int(M),
        'distinct': int(len(set(idx.tolist()))),
        'd': C.D,
    }
    print('seed M =', M, 'sha256 =', out['seed']['sha256'])

    # Method B (direct numpy cyclic-coordinate test)
    t = time.time()
    okB, msgB = C.verify_method_b_fast(pts)
    out['method_B_direct_cyclic_pairwise'] = {'ok': bool(okB), 'msg': msgB,
                                             'seconds': round(time.time() - t, 3)}
    print('method B (direct cyclic pairwise):', okB, msgB,
          '(%.2fs)' % out['method_B_direct_cyclic_pairwise']['seconds'])

    # Method A (Python big-int bitmask + torus translations)
    t = time.time()
    okA, msgA = C.verify_method_a_bitmask(pts.tolist())
    out['method_A_bigint_bitmask'] = {'ok': bool(okA), 'msg': msgA,
                                     'seconds': round(time.time() - t, 3)}
    print('method A (big-int bitmask):', okA, msgA,
          '(%.2fs)' % out['method_A_bigint_bitmask']['seconds'])

    # hit-based energy check of seed
    hit, nbr = C.build_hit(idx)
    out['seed']['hit_at_occupied_min'] = int(hit[idx].min())
    out['seed']['hit_at_occupied_max'] = int(hit[idx].max())
    out['seed']['conflicting_pairs'] = C.conflict_pairs_from_hit(hit, idx)
    occ = np.zeros(C.N, dtype=bool)
    occ[idx] = True
    hu = hit[~occ]
    out['seed']['unoccupied_min_hit'] = int(hu.min())
    out['seed']['unoccupied_hit_counts'] = {
        str(int(v)): int(c) for v, c in zip(*np.unique(hu, return_counts=True)) if v <= 6}
    out['seed']['num_hit1_unoccupied'] = int((hu == 1).sum())
    out['seed']['maximal'] = bool(hu.min() >= 1)
    print('seed conflicts =', out['seed']['conflicting_pairs'],
          '; unoccupied min hit =', out['seed']['unoccupied_min_hit'],
          '; maximal =', out['seed']['maximal'])

    # exact threshold arithmetic (exact rational comparison)
    from fractions import Fraction
    base = Fraction(BASELINE)
    out['thresholds'] = {}
    for m in (3686, 3687, 3904):
        f = Fraction(m)
        beats = f > base ** 7
        out['thresholds']['M=%d' % m] = {
            'root_float': float(f ** Fraction(1, 7)),
            'beats_certified_baseline': bool(beats),
        }
        print('M=%d root=%.12f beats_baseline=%s' % (m, float(f ** Fraction(1, 7)), beats))

    # examine the best PT states saved on disk (M=3687, E=1)
    pt_states = {}
    for fn in sorted(os.listdir(HERE)):
        if fn.startswith('round1final_') and fn.endswith('.txt'):
            arr = C.load_seed_txt(os.path.join(HERE, fn))
            m = len(arr)
            ii = C.points_to_idx(arr)
            hh, _ = C.build_hit(ii)
            conf = C.conflict_pairs_from_hit(hh, ii)
            pt_states[fn] = {'M': int(m), 'conflicting_pairs': int(conf),
                             'sha256': sha256_file(os.path.join(HERE, fn))}
            print('PT state %-52s M=%d conflicts=%d' % (fn, m, conf))
    out['pt_best_states'] = pt_states

    out['elapsed_s'] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, 'output_verification.json'), 'w') as f:
        json.dump(out, f, indent=1)
    print('wrote output_verification.json  elapsed %.1fs' % (time.time() - t0))
    ok = okA and okB and out['seed']['conflicting_pairs'] == 0
    print('SEED_EXACT_VERIFICATION:', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
