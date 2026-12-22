#!/usr/bin/env python3
"""20_colwalk.py -- fresh random-gauge n18 hitting-code search.

Maintains a rank-6 hitting generator G (6x18 over F7, any row basis) with cached
V = CO @ G (all 117648 nonzero a.K words) and coverage count cnt.  A single
column replacement c_j -> v stays hitting iff a.v in {3,4} for every word a that
is safe on all other columns; we enumerate the entire admissible set of v
(projective/sign canonical, v ~ -v is an exact gauge) from the cached state.
Roles: sa (simulated annealing over admissible column replacements), beam,
kick (ILS), order (coordinate-order SA on best subspaces, polling archives).
All evaluations exact (integer D/K, vectorized stats).
"""
import sys, os, time, json, math, random, argparse, glob, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n18_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
MEMBER = os.path.dirname(HERE)
OUT = os.path.join(MEMBER, 'outputs')

BASELINE = [[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
BASE_RPHI = 0.8201487036600299
POWS = (7 ** np.arange(17, -1, -1)).astype(np.int64)

# global tables built in parent before fork
ALL = np.array(list(itertools.product(range(7), repeat=6)), dtype=np.int16)  # 117649 x 6
_NZ = ALL != 0
_first = np.argmax(_NZ, axis=1)
_vals = ALL[np.arange(len(ALL)), _first]
CSEL = _NZ.any(axis=1) & np.isin(_vals, [1, 2, 3])
COi = L._CO.astype(np.int16)             # 117648 x 6
ALLT = ALL.T.astype(np.int16).copy()     # 6 x 117649

_rec_cache = {}

def compact(rec):
    return {'K': [[int(x) for x in row] for row in rec['K']], 'pivots': [int(x) for x in rec['pivots']],
            'rank': 6, 'hit_bad': int(rec.get('hit_bad', 0)), 'D': int(rec['D']),
            'Z': float(rec['Z']), 'E_a': float(rec['E_a']), 'target': float(rec['target']),
            'C_full': float(rec['C_full']), 'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
            'R_J': float(rec['R_J']), 'R_full': float(rec['R_full'])}

def eval_G(G):
    rr = L.rref_mod7(G)
    if rr is None:
        return None
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    v = _rec_cache.get(key)
    if v is not None:
        return v
    D, wt = L.buildD(R)
    st = L.stats_from_D(D, wt)
    rec = {'K': R, 'pivots': tuple(piv), 'rank': 6, 'hit_bad': 0}
    rec.update(st)
    _rec_cache[key] = rec
    if len(_rec_cache) > 80000:
        _rec_cache.clear(); _rec_cache[key] = rec
    return rec

def canon_sign(v):
    for x in v:
        if x != 0:
            return v if int(x) in (1, 2, 3) else (-v) % 7
    return v

class WalkState:
    def __init__(self, G):
        self.G = np.array(G, dtype=np.int16) % 7
        self.V = (COi @ self.G) % 7
        self.H = (self.V == 3) | (self.V == 4)
        self.cnt = self.H.sum(axis=1).astype(np.int16)

    def hitting(self):
        return bool((self.cnt >= 1).all())

    def admiss(self, j):
        idx = np.flatnonzero((self.cnt == 0) | ((self.cnt == 1) & self.H[:, j]))
        if len(idx) == 0:
            return np.zeros((0, 6), dtype=np.int16)
        Aj = L._CO[idx]
        mask = np.zeros(len(ALL), dtype=bool)
        for s in range(0, len(Aj), 24):
            W = (Aj[s:s+24].astype(np.int16) @ ALLT) % 7
            mask |= ~np.all((W == 3) | (W == 4), axis=0)
        cj = canon_sign(self.G[:, j].astype(np.int64))
        keep = CSEL & (~mask)
        # exclude canonical ± original
        vs = ALL[keep]
        ex = np.all(vs == cj.astype(np.int16), axis=1)
        if ex.any():
            vs = vs[~ex]
        return vs

    def replace(self, j, v):
        vv = v.astype(np.int16)
        vH = (COi @ vv) % 7
        Hn = (vH == 3) | (vH == 4)
        self.cnt = self.cnt - self.H[:, j].astype(np.int16) + Hn.astype(np.int16)
        self.V[:, j] = vH
        self.H[:, j] = Hn
        self.G[:, j] = vv


def add_archive(archive, rec, cap=2, maxlen=80):
    """archive: list of compact recs sorted by R_phi; distinct K only."""
    c = compact(rec)
    kk = tuple(sum(c['K'], []))
    for i, r in enumerate(archive):
        if tuple(sum(r['K'], [])) == kk:
            return archive
    archive.append(c)
    archive.sort(key=lambda r: r['R_phi'])
    counts = {}
    out = []
    for r in archive:
        key = (r['D'], round(r['R_phi'], 9))
        counts[key] = counts.get(key, 0) + 1
        if counts[key] <= cap:
            out.append(r)
        if len(out) >= maxlen:
            break
    return out


def random_move(state, rng, exclude_same=True):
    """One random admissible single-column replacement. Returns (j, v, list_len) or None."""
    js = list(range(18)); rng.shuffle(js)
    for j in js:
        vs = state.admiss(j)
        if len(vs) == 0:
            continue
        v = vs[rng.randrange(len(vs))]
        return int(j), v.astype(np.int64), len(vs)
    return None


def run_sa(role, seed, seconds, initK, outdir, T0=0.08, T1=0.001, cycle_steps=260, shared=None):
    rng = random.Random(seed)
    t0 = time.time()
    state = WalkState(initK)
    rec = eval_G(state.G)
    if rec is None or L.hitting_bad(L.rref_mod7(state.G)[0]) != 0:
        raise RuntimeError('init not rank6 hitting')
    curR = rec['R_phi']
    best = compact(rec)
    archive = [compact(rec)]
    counts = {'steps': 0, 'accepted': 0, 'uphill_acc': 0, 'evals': 0, 'new_states': 0}
    last_save = time.time()
    steps_in_cycle = 0
    while time.time() - t0 < seconds:
        T = T0 * (T1 / T0) ** (steps_in_cycle / max(1, cycle_steps))
        mv = random_move(state, rng)
        if mv is None:
            break
        j, v, ln = mv
        G2 = state.G.copy(); G2[:, j] = v.astype(np.int16)
        rec2 = eval_G(G2)
        counts['steps'] += 1
        if rec2 is None:
            continue
        counts['evals'] += 1
        d = rec2['R_phi'] - curR
        accept = d <= 0 or rng.random() < math.exp(-d / T)
        if accept:
            if d > 0: counts['uphill_acc'] += 1
            counts['accepted'] += 1
            state.replace(j, v)
            curR = rec2['R_phi']
            if rec2['R_phi'] < best['R_phi'] - 1e-13:
                counts['new_states'] += 1
                best = compact(rec2)
        elif d < 0:
            pass
        if rec2['R_phi'] < archive[0]['R_phi'] + 1e-12:
            archive = add_archive(archive, rec2)
        steps_in_cycle += 1
        if steps_in_cycle >= cycle_steps:
            steps_in_cycle = 0
            # reheat from best or random archive member after cooling
            if rng.random() < 0.7:
                pick = best
            else:
                pick = archive[min(len(archive) - 1, rng.randrange(min(len(archive), 12)))]
            state = WalkState(np.array(pick['K'], dtype=np.int64))
            curR = pick['R_phi']
        if time.time() - last_save > 8:
            last_save = time.time()
            save_state(os.path.join(outdir, f'{role}_{seed}_state.json'),
                       {'role': role, 'seed': seed, 'best': best, 'archive': archive, 'counts': counts,
                        'elapsed': time.time() - t0, 'seconds': seconds})
    save_state(os.path.join(outdir, f'{role}_{seed}_state.json'),
               {'role': role, 'seed': seed, 'best': best, 'archive': archive, 'counts': counts,
                'elapsed': time.time() - t0, 'seconds': seconds, 'done': True})
    return {'role': role, 'seed': seed, 'best': best['R_phi'], 'best_D': best['D'], 'counts': counts, 'archive': archive}


def run_kick(role, seed, seconds, initK, outdir):
    """ILS: greedy admissible moves; on stagnation random kick of k moves."""
    rng = random.Random(seed)
    t0 = time.time()
    state = WalkState(initK)
    rec = eval_G(state.G)
    curR = rec['R_phi']
    best = compact(rec)
    archive = [compact(rec)]
    counts = {'steps': 0, 'accepted': 0, 'kicks': 0, 'improvements': 0, 'evals': 0}
    stagnant = 0
    last_save = time.time()
    while time.time() - t0 < seconds:
        mv = random_move(state, rng)
        if mv is None: break
        j, v, ln = mv
        G2 = state.G.copy(); G2[:, j] = v.astype(np.int16)
        rec2 = eval_G(G2)
        counts['steps'] += 1
        if rec2 is None: continue
        counts['evals'] += 1
        if rec2['R_phi'] < curR - 1e-13:
            counts['accepted'] += 1
            counts['improvements'] += 1
            state.replace(j, v); curR = rec2['R_phi']; stagnant = 0
            if rec2['R_phi'] < best['R_phi'] - 1e-13:
                best = compact(rec2)
        else:
            stagnant += 1
        if rec2['R_phi'] < archive[0]['R_phi'] + 1e-12:
            archive = add_archive(archive, rec2)
        if stagnant >= 60:
            # kick: random walk of k admissible moves (accepted regardless of R_phi)
            stagnant = 0
            counts['kicks'] += 1
            k = rng.choice([2, 3, 4, 6, 8])
            for _ in range(k):
                mv2 = random_move(state, rng)
                if mv2 is None: break
                j2, v2, _ = mv2
                G3 = state.G.copy(); G3[:, j2] = v2.astype(np.int16)
                r3 = eval_G(G3)
                if r3 is None: continue
                state.replace(j2, v2); curR = r3['R_phi']
                if r3['R_phi'] < archive[0]['R_phi'] + 1e-12:
                    archive = add_archive(archive, r3)
            if rng.random() < 0.5:
                # occasionally restart from a random archive member
                pick = archive[rng.randrange(min(len(archive), 20))]
                state = WalkState(np.array(pick['K'], dtype=np.int64)); curR = pick['R_phi']
        if time.time() - last_save > 8:
            last_save = time.time()
            save_state(os.path.join(outdir, f'{role}_{seed}_state.json'),
                       {'role': role, 'seed': seed, 'best': best, 'archive': archive, 'counts': counts,
                        'elapsed': time.time() - t0, 'seconds': seconds})
    save_state(os.path.join(outdir, f'{role}_{seed}_state.json'),
               {'role': role, 'seed': seed, 'best': best, 'archive': archive, 'counts': counts,
                'elapsed': time.time() - t0, 'seconds': seconds, 'done': True})
    return {'role': role, 'seed': seed, 'best': best['R_phi'], 'best_D': best['D'], 'counts': counts, 'archive': archive}


def run_beam(role, seed, seconds, initK, outdir, width=16):
    """Beam/evolution over single-column neighborhoods: expand top records, random v."""
    rng = random.Random(seed)
    t0 = time.time()
    init = compact(eval_G(np.array(initK, dtype=np.int64)))
    beam = {tuple(sum(init['K'], [])): init}
    archive = [init]
    counts = {'steps': 0, 'evals': 0, 'expansions': 0}
    last_save = time.time()
    while time.time() - t0 < seconds:
        items = sorted(beam.values(), key=lambda r: r['R_phi'])
        # bias to top half
        par = items[min(len(items) - 1, int(rng.random() ** 2 * len(items)))]
        state = WalkState(np.array(par['K'], dtype=np.int64))
        for _ in range(rng.choice([1, 1, 2])):
            mv = random_move(state, rng)
            if mv is None: break
            j, v, ln = mv
            G2 = state.G.copy(); G2[:, j] = v.astype(np.int16)
            rec2 = eval_G(G2)
            counts['steps'] += 1
            if rec2 is None: continue
            counts['evals'] += 1
            if rec2['R_phi'] < archive[0]['R_phi'] + 1e-12:
                archive = add_archive(archive, rec2)
            if rec2['R_phi'] < par['R_phi'] + 0.05:
                kk = tuple(sum([[int(x) for x in row] for row in rec2['K']], []))
                if kk not in beam and rec2['R_phi'] < sorted(beam.values(), key=lambda r: r['R_phi'])[-1]['R_phi'] + 1e-12:
                    beam[kk] = compact(rec2)
                    if len(beam) > width:
                        worst = max(beam, key=lambda k: beam[k]['R_phi'])
                        del beam[worst]
        counts['expansions'] += 1
        if time.time() - last_save > 8:
            last_save = time.time()
            top = sorted(beam.values(), key=lambda r: r['R_phi'])[:3]
            save_state(os.path.join(outdir, f'{role}_{seed}_state.json'),
                       {'role': role, 'seed': seed, 'best': top[0], 'archive': archive, 'counts': counts,
                        'elapsed': time.time() - t0, 'seconds': seconds, 'beam_size': len(beam)})
    top = sorted(beam.values(), key=lambda r: r['R_phi'])[:3]
    save_state(os.path.join(outdir, f'{role}_{seed}_state.json'),
               {'role': role, 'seed': seed, 'best': top[0], 'archive': archive, 'counts': counts,
                'elapsed': time.time() - t0, 'seconds': seconds, 'done': True})
    return {'role': role, 'seed': seed, 'best': top[0]['R_phi'], 'best_D': top[0]['D'], 'counts': counts, 'archive': archive}


def rphi_order(D, w, Z, target, p):
    r = w / Z
    keys_all = D[:, p].astype(np.int64) @ POWS
    order = np.argsort(keys_all, kind='stable')
    keys = keys_all[order]
    wk = r[order]
    E = 0.0
    for i in range(18):
        div_child = 7 ** (17 - i)
        cc = keys // div_child
        ch_start = np.flatnonzero(np.r_[True, cc[1:] != cc[:-1]])
        cw = np.add.reduceat(wk, ch_start)
        if i == 0:
            gm = np.array([1.0]); parent_idx = np.zeros(len(cw), dtype=np.int64)
        else:
            div_parent = 7 ** (18 - i)
            pc = keys // div_parent
            pstart = np.flatnonzero(np.r_[True, pc[1:] != pc[:-1]])
            gm = np.add.reduceat(wk, pstart)
            parent_idx = np.searchsorted(pstart, ch_start, side='right') - 1
        sumsq = np.bincount(parent_idx, weights=cw * cw, minlength=len(gm))
        C = sumsq / (gm * gm)
        E += float(np.sum(gm * L.phi7(C)))
    return E - target


def propose_order(p, rng):
    n = 18; p = list(p); u = rng.random()
    if u < 0.18:
        i, j = rng.sample(range(n), 2); p[i], p[j] = p[j], p[i]
    elif u < 0.38:
        for _ in range(2):
            i, j = rng.sample(range(n), 2); p[i], p[j] = p[j], p[i]
    elif u < 0.55:
        k = rng.choice([3, 4, 5, 6]); ix = rng.sample(range(n), k); vals = [p[i] for i in ix]; rng.shuffle(vals)
        for i, v in zip(ix, vals): p[i] = v
    elif u < 0.70:
        i, j = rng.sample(range(n), 2); v = p.pop(i); p.insert(j, v)
    elif u < 0.80:
        i, j = sorted(rng.sample(range(n), 2)); p[i:j + 1] = p[i:j + 1][::-1]
    elif u < 0.90:
        k = rng.choice([2, 3, 4, 5]); i = rng.randrange(0, n - k + 1); j = rng.randrange(0, n - k + 1)
        if i != j:
            block = p[i:i + k]; del p[i:i + k]
            if j > i: j -= k
            j = max(0, min(len(p), j)); p[j:j] = block
        else: rng.shuffle(p)
    else:
        k = rng.choice([6, 8, 10, 12]); ix = rng.sample(range(n), k); vals = [p[i] for i in ix]; rng.shuffle(vals)
        for i, v in zip(ix, vals): p[i] = v
    return p


def run_order(role, seed, seconds, outdir, poll_dir, max_bases=60):
    """Order SA on bases from prior valid seeds + polled new archives."""
    rng = random.Random(seed)
    t0 = time.time()
    # load base pool
    pool = {}
    def add_base(rec):
        K = np.array(rec['K'], dtype=np.int64) % 7
        rr = L.rref_mod7(K)
        if rr is None: return
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        if key not in pool:
            pool[key] = R
    try:
        with open(os.path.join(OUT, 'seeds', 'prior_valid_seeds.json')) as fh:
            seeds = json.load(fh)
        for r in seeds[:max_bases]: add_base(r)
    except Exception:
        add_base({'K': BASELINE})
    pool[L.rref_mod7(np.array(BASELINE, dtype=np.int64))[0].astype(np.uint8).tobytes()] = L.rref_mod7(np.array(BASELINE, dtype=np.int64))[0]
    best = None
    archive = []
    counts = {'order_evals': 0, 'chains': 0, 'bases_seen': 0, 'imp': 0}
    last_poll = 0.0; last_save = 0.0
    order_pool = []  # list of base keys not yet fully processed
    while time.time() - t0 < seconds:
        now = time.time()
        if now - last_poll > 6:
            last_poll = now
            for f in glob.glob(os.path.join(poll_dir, '*_state.json')):
                try:
                    with open(f) as fh:
                        d = json.load(fh)
                except Exception:
                    continue
                recs = []
                if isinstance(d.get('best'), dict): recs.append(d['best'])
                recs += d.get('archive', [])[:25]
                for rec in recs:
                    try:
                        if len(rec.get('K', [])) == 6:
                            add_base(rec)
                    except Exception:
                        pass
        keys = list(pool.keys())
        counts['bases_seen'] = len(keys)
        if not keys: break
        # pick base: rotate random among pool, favor processed least
        key = keys[rng.randrange(len(keys))]
        R = pool[key]
        D, wt = L.buildD(R)
        wv = L.U1 ** wt.astype(np.int64)
        Z = float(wv.sum())
        r = wv / Z
        # target Ea*LN1U
        Ecnt = float(np.sum(r * wt)); target = Ecnt * L.LN1U
        p = list(range(18))
        cur = rphi_order(D, wv, Z, target, p)
        # random initial order
        if rng.random() < 0.7:
            rng.shuffle(p); cur = rphi_order(D, wv, Z, target, p)
        T0 = rng.choice([0.03, 0.02, 0.012, 0.008, 0.004])
        T1 = 0.0005
        nsteps = rng.choice([150, 220, 300])
        counts['chains'] += 1
        for s in range(nsteps):
            if time.time() - t0 >= seconds: break
            T = T0 * (T1 / T0) ** (s / nsteps)
            q = propose_order(p, rng)
            v = rphi_order(D, wv, Z, target, q)
            counts['order_evals'] += 1
            d = v - cur
            if d <= 0 or rng.random() < math.exp(-d / T):
                p = q; cur = v
                if v < (best['R_phi'] if best else BASE_RPHI) - 1e-13:
                    Kp = R[:, p] % 7
                    rec = eval_G(Kp)
                    if rec is not None and L.hitting_bad(rec['K']) == 0:
                        counts['imp'] += 1
                        best = compact(rec)
                        best['base_key'] = key.hex()
                        best['order'] = list(map(int, p))
                        archive = add_archive(archive, rec)
                        save_state(os.path.join(outdir, f'{role}_{seed}_best.json'), {'best': best, 'archive': archive[:20]})
        if now - last_save > 10:
            last_save = now
            save_state(os.path.join(outdir, f'{role}_{seed}_state.json'),
                       {'role': role, 'seed': seed, 'best': best if best else compact(eval_G(R)),
                        'archive': archive[:40], 'counts': counts, 'elapsed': time.time() - t0, 'seconds': seconds})
    if best is None:
        best = compact(eval_G(np.array(BASELINE, dtype=np.int64)))
    save_state(os.path.join(outdir, f'{role}_{seed}_state.json'),
               {'role': role, 'seed': seed, 'best': best, 'archive': archive[:40], 'counts': counts,
                'elapsed': time.time() - t0, 'seconds': seconds, 'done': True})
    return {'role': role, 'seed': seed, 'best': best['R_phi'], 'best_D': best['D'], 'counts': counts, 'archive': archive[:40]}


def save_state(path, obj):
    tmp = path + f'.tmp.{os.getpid()}'
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def worker(args):
    role, seed, seconds, initK, outdir, kw = args
    os.makedirs(outdir, exist_ok=True)
    if role == 'sa1': return run_sa('sa1', seed, seconds, initK, outdir, T0=0.06, T1=0.0008, cycle_steps=220)
    if role == 'sa2': return run_sa('sa2', seed, seconds, initK, outdir, T0=0.22, T1=0.003, cycle_steps=300)
    if role == 'sa3': return run_sa('sa3', seed, seconds, initK, outdir, T0=0.015, T1=0.0004, cycle_steps=160)
    if role == 'kick': return run_kick('kick', seed, seconds, initK, outdir)
    if role == 'beam': return run_beam('beam', seed, seconds, initK, outdir)
    if role == 'order': return run_order('order', seed, seconds, outdir, kw.get('poll_dir', outdir))
    raise ValueError(role)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=30.0)
    ap.add_argument('--roles', type=str, default='sa1,sa2')
    ap.add_argument('--seed', type=int, default=840001)
    ap.add_argument('--outdir', type=str, default=os.path.join(OUT, 'colwalk'))
    ap.add_argument('--init', type=str, default='')
    ap.add_argument('--procs', type=int, default=0)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    if args.init:
        initK = np.array(json.load(open(args.init))['K'], dtype=np.int64)
    else:
        initK = np.array(BASELINE, dtype=np.int64)
    roles = args.roles.split(',')
    jobs = [(r, args.seed + i, args.seconds, initK, args.outdir, {'poll_dir': args.outdir}) for i, r in enumerate(roles)]
    if len(jobs) == 1 or args.procs == 1:
        res = worker(jobs[0])
        with open(os.path.join(args.outdir, f'result_{jobs[0][0]}_{jobs[0][1]}.json'), 'w') as f:
            json.dump(res, f)
        print('RESULT', res['role'], res['seed'], res['best'], res['best_D'], res['counts'])
    else:
        import multiprocessing as mp
        ctx = mp.get_context('fork')
        with ctx.Pool(len(jobs)) as pool:
            for res in pool.imap_unordered(worker, jobs):
                with open(os.path.join(args.outdir, f"result_{res['role']}_{res['seed']}.json"), 'w') as f:
                    json.dump(res, f)
                print('RESULT', res['role'], res['seed'], res['best'], res['best_D'], res['counts'], flush=True)
