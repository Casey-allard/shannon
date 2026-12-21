"""Fixed-M parallel-tempering RSA driver for d=5 (R2, lq-p1-w03).

Usage:
  pt_run.py TAG STEPS SEED [M=368] [C=8] [L=16] [Tmin=0.18] [Tmax=3.0]
            [swap_every=10] [ckpt_every=500] [global_weight=0.5]

Rows: r = level*C + chain; temperatures geometric from Tmin (coldest) to Tmax.
Every replica always has exactly M points; energy = # conflicting pairs.
If any row reaches E == 0:
  M == 368 -> immediately save witness_d5_M368_<TAG>.json, exact verify, exit.
  M == 367 -> run the exact T1/T2 extension tests on that independent set
              (add one point / remove one add two); on success save 368 witness.
All logs go to pt_<TAG>_log.txt; summary to pt_<TAG>_summary.json;
best state checkpoint to pt_<TAG>_best.json.
"""
import os, sys, json, time, hashlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import common
from pt_bits import PTBits, build_masks, W
import verify_witness

N = common.N


def save_witness_from_ids(ids, path, tag, method, extra=''):
    pts = common.COORDS[np.asarray(ids, dtype=np.int64)].astype(int).tolist()
    pts.sort()
    M = len(pts)
    assert len({tuple(p) for p in pts}) == M
    obj = {
        'witness_id': f'pod1-d5-M{M}-lq-p1-w03-{tag}',
        'kind': 'discrete_z7', 'd': 5, 'claimed_M': M, 'points': pts,
        'source': {'pod': 'pod1_d6_push', 'agent': 'lq-p1-w03', 'method': method},
        'notes': extra + ' Explicit integer Z_7^5 coordinates; exact zero-conflict check required.',
    }
    with open(path, 'w') as f:
        json.dump(obj, f, indent=0)
    return path


def check_extension_for_367(pt, r, masks, nb, tag, do_t2=True, mask_ints=None):
    """For an E==0 row of size 367, test T1 (addable point; cheap OR-union) and
    optionally T2 (remove 1 add 2; full c-array). Returns (ids368 or None, desc)."""
    ids = pt.sel[r].astype(np.int64)
    occ = pt.occ[r]
    # ---- T1: uncovered vertex in union of closed neighbourhoods (big-int OR) ----
    if mask_ints is not None:
        U = 0
        for a in ids.tolist():
            U |= mask_ints[a]
        pc = U.bit_count()
        if pc < N:
            inv = (~U) & ((1 << N) - 1)
            x = (inv & -inv).bit_length() - 1
            assert 0 <= x < N and occ[x] == 0
            return np.concatenate([ids, [x]]), f'T1 add x={x} (uncovered vertex) to a size-367 independent set'
    else:
        U = np.bitwise_or.reduce(masks[ids], axis=0)
        pc = int(np.bitwise_count(U).sum())
        if pc < N:
            inv = ~U
            last = N - 64 * (W - 1)
            inv[-1] &= (np.uint64(1) << np.uint64(last)) - np.uint64(1)
            nz = np.nonzero(inv)[0]
            wi = int(nz[0])
            wv = int(inv[wi])
            bit = 0
            while ((wv >> bit) & 1) == 0:
                bit += 1
            x = wi * 64 + bit
            assert 0 <= x < N and occ[x] == 0
            return np.concatenate([ids, [x]]), f'T1 add x={x} (uncovered vertex) to a size-367 independent set'
    if not do_t2:
        return None, ''
    # ---- T2: some a in S has two non-adjacent c=1 vertices whose unique neighbour is a ----
    bits = pt.bits[r]
    cnt = np.bitwise_count(masks & bits[None, :]).sum(axis=1).astype(np.int64)
    b1 = np.nonzero((occ == 0) & (cnt == 1))[0]
    if len(b1):
        arr = nb[b1.astype(np.int64)]
        sel = occ[arr] == 1
        assert np.all(sel.sum(axis=1) == 1)
        a_of = arr[sel]
        order = np.argsort(a_of, kind='stable')
        a_sorted = a_of[order]
        b_sorted = b1[order].astype(np.int64)
        breaks = np.nonzero(np.diff(a_sorted) != 0)[0]
        starts = np.concatenate([[0], breaks + 1])
        ends = np.concatenate([breaks + 1, [len(a_sorted)]])
        for st, en in zip(starts, ends):
            if en - st >= 2:
                a = int(a_sorted[st])
                xs = b_sorted[st:en]
                for i in range(len(xs)):
                    for j in range(i + 1, len(xs)):
                        x = int(xs[i]); y = int(xs[j])
                        d = (common.COORDS[x] - common.COORDS[y]) % 7
                        if not bool(np.all((d <= 1) | (d == 6))):
                            newids = [v for v in ids.tolist() if v != a] + [x, y]
                            return np.array(newids, dtype=np.int64), f'T2 remove a={a}, add x={x},y={y}'
    return None, ''


def main():
    argv = sys.argv
    tag = argv[1]
    steps = int(argv[2])
    seed = int(argv[3])
    M = int(argv[4]) if len(argv) > 4 else 368
    C = int(argv[5]) if len(argv) > 5 else 8
    L = int(argv[6]) if len(argv) > 6 else 16
    Tmin = float(argv[7]) if len(argv) > 7 else 0.18
    Tmax = float(argv[8]) if len(argv) > 8 else 3.0
    swap_every = int(argv[9]) if len(argv) > 9 else 10
    ckpt_every = int(argv[10]) if len(argv) > 10 else 500
    gw = float(argv[11]) if len(argv) > 11 else 0.5
    R = L * C
    logf = open(os.path.join(HERE, f'pt_{tag}_log.txt'), 'w')
    def log(*a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        logf.write(s + '\n'); logf.flush()

    log(f'start tag={tag} steps={steps} seed={seed} M={M} C={C} L={L} R={R} '
        f'Tmin={Tmin} Tmax={Tmax} swap_every={swap_every} ckpt_every={ckpt_every} gw={gw}')
    t0 = time.perf_counter()
    cache = os.path.join(HERE, 'tmp', 'masks_cache.npy')
    if os.path.exists(cache):
        masks = np.load(cache)
        nb = common.build_neighbors()
        log('masks loaded from cache', round(time.perf_counter() - t0, 2))
    else:
        masks, nb = build_masks()
        try:
            np.save(cache, masks)
        except Exception as e:
            log('mask cache save failed', e)
        log('masks built', round(time.perf_counter() - t0, 2))
    mask_ints = None
    if M != 368:
        mask_ints = [int.from_bytes(masks[v].tobytes(), 'little') for v in range(N)]
        log('mask_ints built', round(time.perf_counter() - t0, 2))
    temps = np.repeat(np.geomspace(Tmin, Tmax, L), C)
    rng = np.random.default_rng(seed)
    pt = PTBits(masks, nb, R, M, temps, rng)
    log('init done', round(time.perf_counter() - t0, 2),
        'initial E histogram', {int(v): int(k) for v, k in zip(*np.unique(pt.E, return_counts=True))})
    bestE = int(pt.E.min())
    best_ids = pt.sel[int(np.argmin(pt.E))].copy()
    best_snapshot = None
    best_step = 0
    last_t2 = np.full(R, -10**9, dtype=np.int64)
    last_t1 = np.full(R, -10**9, dtype=np.int64)
    t1_every = 20
    t2_every = 1000
    swap_attempts = 0
    swap_accepts = 0
    E_initial_min = bestE
    found_path = None
    tstart = time.perf_counter()
    for s in range(1, steps + 1):
        delta, acc = pt.step(mode_mix=(gw, 1.0 - gw, 0.0, 0.0))
        if s % swap_every == 0:
            na, nac, rates = pt.pt_swap(L, C)
            swap_attempts += na
            swap_accepts += nac
        curmin = int(pt.E.min())
        if curmin < bestE:
            bestE = curmin
            bi = int(np.argmin(pt.E))
            best_ids = pt.sel[bi].copy()
            best_step = s
            log(f'NEW BEST E={bestE} at step {s} row {bi} (level {bi//C}, chain {bi%C})')
        # success / extension checks
        if curmin == 0:
            zrows = np.nonzero(pt.E == 0)[0]
            for r in zrows:
                r = int(r)
                if M == 368:
                    newids = pt.sel[r].astype(np.int64)
                    extra = ''
                    desc = 'fixed-M=368 PT swap chain reached energy 0'
                else:
                    if ((s + r * 7) % t1_every) != 0:
                        continue
                    due = ((s + r * 131) % t2_every) == 0
                    newids, desc = check_extension_for_367(pt, r, masks, nb, tag, do_t2=due, mask_ints=mask_ints)
                    if newids is None:
                        continue
                    extra = desc + '; '
                path = os.path.join(HERE, f'witness_d5_M368_{tag}.json')
                save_witness_from_ids(newids, path, tag,
                                      f'bit-parallel fixed-M={M} parallel tempering (tag {tag}, rng {seed}) + exact extension',
                                      extra=extra)
                res = verify_witness.verify(path)
                log('WITNESS CANDIDATE', path, 'sha256', res['sha256'], 'passed', res['passed'])
                if res['passed']:
                    with open(path + '.sha256', 'w') as f:
                        f.write(res['sha256'] + '  ' + os.path.basename(path) + '\n')
                    found_path = path
                    break
            if found_path:
                break
        if s % ckpt_every == 0 or s == steps:
            el = time.perf_counter() - tstart
            # per-level mean/min energy
            lvmin = [int(pt.E[l * C:(l + 1) * C].min()) for l in range(L)]
            lvmean = [round(float(pt.E[l * C:(l + 1) * C].mean()), 2) for l in range(L)]
            hist = {int(v): int(k) for v, k in zip(*np.unique(pt.E, return_counts=True))}
            log(f'step {s} elapsed {el:.1f}s bestE {bestE} best_step {best_step} '
                f'minE {curmin} meanE {pt.E.mean():.2f} acc_rate {acc.mean():.4f} '
                f'swap_acc {(swap_accepts/swap_attempts if swap_attempts else 0):.3f}')
            log('  level_minE', lvmin)
            log('  level_meanE', lvmean)
            log('  E_hist', hist)
            # save checkpoint
            obj = {
                'tag': tag, 'step': s, 'bestE': bestE, 'best_step': best_step,
                'E_initial_min': E_initial_min, 'M': M, 'R': R, 'C': C, 'L': L,
                'Tmin': Tmin, 'Tmax': Tmax, 'rng_seed': seed,
                'best_points': common.COORDS[best_ids.astype(np.int64)].astype(int).tolist(),
                'E_hist': {str(k): v for k, v in hist.items()},
                'level_minE': lvmin, 'level_meanE': lvmean,
                'elapsed_seconds': el,
            }
            with open(os.path.join(HERE, f'pt_{tag}_best.json'), 'w') as f:
                json.dump(obj, f)
    el = time.perf_counter() - tstart
    summary = {
        'tag': tag, 'steps': steps, 'M': M, 'R': R, 'C': C, 'L': L,
        'Tmin': Tmin, 'Tmax': Tmax, 'rng_seed': seed,
        'bestE': bestE, 'best_step': best_step, 'E_initial_min': E_initial_min,
        'found_368_witness': found_path,
        'final_E_hist': {str(int(v)): int(k) for v, k in zip(*np.unique(pt.E, return_counts=True))},
        'elapsed_seconds': el,
        'wall_clock_start': t0,
    }
    with open(os.path.join(HERE, f'pt_{tag}_summary.json'), 'w') as f:
        json.dump(summary, f, indent=1)
    log('SUMMARY', json.dumps(summary))
    logf.close()
    return 0 if found_path else 1


if __name__ == '__main__':
    sys.exit(main())
