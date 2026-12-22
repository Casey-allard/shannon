"""Optimized exact single-column-replacement sweep with cached MITM half.

Fixes K (6x18). For right-half column j, left syndrome table is constant; right
syndrome = base(other right cols) + d_j * v. Enumerates ALL admissible v for the
requested columns (canonical sign v~-v gauge, excluding original +/-c_j), RREFs,
builds exact D, and computes exact stats. Self-tests against n18_lib.buildD.
"""
import sys, os, time, json, itertools, argparse, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n18_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), 'outputs')
BASELINE = [[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
_POW7 = (7 ** np.arange(5, -1, -1)).astype(np.int32)
ALL = np.array(list(itertools.product(range(7), repeat=6)), dtype=np.int16)
_NZ = ALL != 0
_first = np.argmax(_NZ, axis=1)
_vals = ALL[np.arange(len(ALL)), _first]
CSEL = _NZ.any(axis=1) & np.isin(_vals, [1, 2, 3])
COi = L._CO.astype(np.int16); ALLT = ALL.T.astype(np.int16).copy()

def admissible_cols(K, cols):
    V = (COi @ K.astype(np.int16)) % 7
    H = (V == 3) | (V == 4); cnt = H.sum(axis=1)
    out = {}
    for j in cols:
        Aj = L._CO[(cnt == 0) | ((cnt == 1) & H[:, j])]
        mask = np.zeros(len(ALL), dtype=bool)
        for s in range(0, len(Aj), 24):
            W = (Aj[s:s+24].astype(np.int16) @ ALLT) % 7
            mask |= ~np.all((W == 3) | (W == 4), axis=0)
        vs = ALL[CSEL & (~mask)].astype(np.int64)
        # exclude +/- original: canonical representative of c_j
        cj = K[:, j].astype(np.int64)
        cjcan = cj
        for x in cj:
            if x != 0:
                if x not in (1, 2, 3): cjcan = (-cj) % 7
                break
        vs = vs[~np.all(vs == cjcan, axis=1)]
        out[j] = vs
    return out

# per-j caches (worker global)
_J_CACHE = {}
def setup_j(K, j):
    key = (K.tobytes(), j)
    if key in _J_CACHE: return _J_CACHE[key]
    D9f = L._D9f
    if j >= 9:
        K1 = K[:, :9]
        syn_full = (D9f @ K[:, 9:].astype(np.float32).T).astype(np.int32) % 7
        dj = L._D9[:, j - 9].astype(np.int32)
        syn_base = (syn_full - dj[:, None] * (K[:, j].astype(np.int32)[None, :] % 7)) % 7
        synL = (D9f @ K1.astype(np.float32).T).astype(np.int32) % 7
        keyL = (synL * _POW7).sum(axis=1)
        orderL = np.argsort(keyL, kind='stable'); ksL = keyL[orderL]
        cache = ('R', orderL, ksL, syn_base, dj)
    else:
        K2 = K[:, 9:]
        syn_full = (D9f @ K[:, :9].astype(np.float32).T).astype(np.int32) % 7
        dj = L._D9[:, j].astype(np.int32)
        syn_base = (syn_full - dj[:, None] * (K[:, j].astype(np.int32)[None, :] % 7)) % 7
        synR = (D9f @ K2.astype(np.float32).T).astype(np.int32) % 7
        keyR = ((7 - synR) % 7 * _POW7).sum(axis=1)
        orderR = np.argsort(keyR, kind='stable'); ksR = keyR[orderR]
        cache = ('L', orderR, ksR, syn_base, dj)
    _J_CACHE[key] = cache
    return cache

def buildD_opt(K, j, v):
    kind, order_fix, ks_fix, syn_base, dj = setup_j(K, j)
    vv = np.asarray(v, dtype=np.int32)
    syn = (syn_base + dj[:, None] * vv[None, :]) % 7
    if kind == 'R':
        key2 = (syn * _POW7).sum(axis=1)
        order2 = np.argsort(key2, kind='stable'); ks2 = key2[order2]
        ksL, orderL = ks_fix, order_fix
        ksR, orderR = ks2, order2
    else:
        key2 = ((7 - syn) % 7 * _POW7).sum(axis=1)
        order2 = np.argsort(key2, kind='stable'); ks2 = key2[order2]
        ksL, orderL = ks2, order2
        ksR, orderR = ks_fix, order_fix
    common = np.intersect1d(ksL, ksR, assume_unique=False)
    if len(common) == 0:
        return np.zeros((0, 18), dtype=np.int8), np.zeros(0, dtype=np.int8)
    li0 = np.searchsorted(ksL, common, 'left'); li1 = np.searchsorted(ksL, common, 'right')
    ri0 = np.searchsorted(ksR, common, 'left'); ri1 = np.searchsorted(ksR, common, 'right')
    na = (li1 - li0).astype(np.int64); nb = (ri1 - ri0).astype(np.int64)
    counts = na * nb; total = int(counts.sum())
    grp = np.repeat(np.arange(len(common)), counts)
    starts = np.cumsum(counts) - counts
    pos = np.arange(total, dtype=np.int64) - np.repeat(starts, counts)
    nb_g = nb[grp]
    a_off = pos // nb_g; b_off = pos % nb_g
    Aidx = orderL[li0[grp] + a_off]; Bidx = orderR[ri0[grp] + b_off]
    D = np.hstack([L._D9[Aidx], L._D9[Bidx]])
    wt = (L._W9[Aidx].astype(np.int16) + L._W9[Bidx].astype(np.int16)).astype(np.int8)
    return D, wt

def eval_v(K, j, v):
    Kp = K.copy(); Kp[:, j] = v
    rr = L.rref_mod7(Kp)
    if rr is None: return None
    R, piv = rr
    D, wt = buildD_opt(K, j, v)
    st = L.stats_from_D(D, wt)
    rec = {'j': int(j), 'v': [int(x) for x in v], 'R_phi': float(st['R_phi']), 'R2': float(st['R2']),
           'R_J': float(st['R_J']), 'R_full': float(st['R_full']), 'D': int(st['D']),
           'piv': [int(x) for x in piv], 'K': [[int(x) for x in row] for row in R], 'Z': float(st['Z'])}
    return rec

def self_test(K, j, vs):
    ok = 0
    for v in vs:
        D1, w1 = buildD_opt(K, j, v)
        Kp = K.copy(); Kp[:, j] = v
        R = L.rref_mod7(Kp)[0]
        D2, w2 = L.buildD(R)
        s1 = set(map(bytes, D1.tolist())); s2 = set(map(bytes, D2.tolist()))
        if D1.shape == D2.shape and s1 == s2 and np.array_equal(np.sort(w1), np.sort(w2)):
            ok += 1
        else:
            print('SELFTEST FAIL', j, v, D1.shape, D2.shape, len(s1), len(s2)); return False
    return ok == len(vs)

_TASK = {}
def init_worker(K, cols):
    _TASK['K'] = K; _TASK['adm'] = admissible_cols(K, cols)

def run_chunk(task):
    K = _TASK['K']
    j, idx0, idx1 = task
    vs = _TASK['adm'][j][idx0:idx1]
    top = []
    for v in vs:
        rec = eval_v(K, j, v)
        if rec is None: continue
        if len(top) < 12:
            top.append(rec); top.sort(key=lambda r: r['R_phi'])
        elif rec['R_phi'] < top[-1]['R_phi']:
            top[-1] = rec; top.sort(key=lambda r: r['R_phi'])
    return top, len(vs)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--procs', type=int, default=8)
    ap.add_argument('--cols', type=str, default='9,11,15')
    ap.add_argument('--Kfile', type=str, default='')
    ap.add_argument('--out', type=str, default=os.path.join(OUT, 'colrepl_shard'))
    ap.add_argument('--tag', type=str, default='baseline_rest')
    ap.add_argument('--chunk', type=int, default=120)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    K = np.array(BASELINE, dtype=np.int64)
    if args.Kfile:
        with open(args.Kfile) as fh: d = json.load(fh)
        K = np.array(d['K'], dtype=np.int64)
    K = L.rref_mod7(K)[0]
    cols = [int(x) for x in args.cols.split(',')] if args.cols else [9, 11, 15]
    adm = admissible_cols(K, cols)
    print('admissible canonical counts:', {j: len(adm[j]) for j in cols}, flush=True)
    # self test on 3 random vectors per col
    rng = random.Random(12345)
    for j in cols:
        sample = [adm[j][rng.randrange(len(adm[j]))] for _ in range(2)]
        assert self_test(K, j, sample), f'selftest failed j={j}'
    print('self-test OK', flush=True)
    tasks = []
    for j in cols:
        n = len(adm[j])
        for a in range(0, n, args.chunk):
            tasks.append((j, a, min(n, a + args.chunk)))
    t0 = time.time()
    import multiprocessing as mp
    alltop = []; tot = 0; done = 0
    ctx = mp.get_context('spawn')
    with ctx.Pool(args.procs, initializer=init_worker, initargs=(K, cols)) as pool:
        for top, n in pool.imap_unordered(run_chunk, tasks):
            alltop.extend(top); tot += n; done += 1
            if done % 20 == 0:
                alltop.sort(key=lambda r: r['R_phi']); alltop = alltop[:80]
                print(f'chunks {done}/{len(tasks)} evals={tot} wall={time.time()-t0:.1f} best={alltop[0]["R_phi"]:.12f} D={alltop[0]["D"]}', flush=True)
    alltop.sort(key=lambda r: r['R_phi'])
    uniq = []; keys = set()
    for r in alltop:
        key = tuple(sum(r['K'], []))
        if key in keys: continue
        keys.add(key); uniq.append(r)
    out = {'tag': args.tag, 'cols': cols, 'total_eval': tot, 'wall': time.time() - t0, 'top': uniq[:100]}
    with open(os.path.join(args.out, f'{args.tag}_summary.json'), 'w') as fh:
        json.dump(out, fh)
    print('TOTAL', tot, 'wall', time.time() - t0)
    for r in uniq[:25]:
        print(f"{r['R_phi']:.12f} D={r['D']} R2={r['R2']:.6f} piv={r['piv']} j={r['j']}")
