"""Shared search helpers for Phase85 w2 n15 deep search (adapted from Phase84 w2)."""
import sys, os, math, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import n15_lib as L

N = 15
RANK = 5
CO = L._CO.astype(np.int32)          # 16806 x 5 nonzero
ALL = L._CALL.astype(np.int32)       # 16807 x 5 including zero
BASE_RPHI = 0.6874849560509868
BASE_RPHI_TRIE = 0.6874849560509877  # our stats_from_D float on the pinned K15
OUT = os.path.normpath(os.path.join(HERE, '..', 'outputs'))


def compact(rec):
    return {
        'K': [[int(x) for x in row] for row in rec['K']],
        'pivots': [int(x) for x in rec['pivots']],
        'rank': int(rec.get('rank', RANK)),
        'hit_bad': int(rec.get('hit_bad', 0)),
        'D': int(rec['D']),
        'Z': float(rec['Z']), 'E_a': float(rec['E_a']), 'target': float(rec['target']),
        'C_full': float(rec['C_full']),
        'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
        'R_J': float(rec['R_J']), 'R_full': float(rec['R_full']),
    }


class Ev15:
    """Exact evaluator: rank + brute hitting + exact D + float stats (cached)."""
    def __init__(self):
        self.cache = {}
        self.neg = set()

    def eval_full(self, K):
        rr = L.rref_mod7(K)
        if rr is None:
            return None
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        v = self.cache.get(key)
        if v is not None:
            return v
        if key in self.neg:
            return None
        bad = int(L.hitting_bad(R))
        if bad != 0:
            self.neg.add(key)
            return None
        D, wt = L.buildD15(R)
        st = L.stats_from_D(D, wt)
        rec = compact({'K': R, 'pivots': piv, 'rank': RANK, 'hit_bad': 0, **st})
        self.cache[key] = rec
        return rec


def _bad_ignore(K, j):
    """All nonzero a in F7^5 with a.K has no coordinate in {3,4} except possibly j."""
    Kint = (np.asarray(K, dtype=np.int64) % 7).astype(np.int32)
    idx = None
    for a, b in ((0, 5), (5, 10), (10, 15)):
        cols = [c for c in range(a, b) if c != j]
        if not cols:
            continue
        M = CO if idx is None else CO[idx]
        V = (M @ Kint[:, cols]) % 7
        keep = ~np.any((V == 3) | (V == 4), axis=1)
        idx = np.flatnonzero(keep) if idx is None else idx[keep]
        if len(idx) == 0:
            return np.zeros((0, 5), dtype=np.int32)
    return CO[idx]


def bad_ignoring_column(K, j):
    return _bad_ignore(K, j)


def feasible_vectors(K, j, quotient=True):
    """Exact feasible nonzero column vectors v for replacing column j.

    Uses exhaustive enumeration over all 16807 vectors against B_j (exact).
    Returns (feasible array, B_j size). If quotient, keep one representative per
    +- pair (first nonzero coordinate in {1,2,3}); metrics are sign-gauge equal.
    """
    B = _bad_ignore(K, j)
    if len(B) == 0:
        good = np.ones(len(ALL), dtype=bool)
        good[0] = False
    else:
        d = (ALL @ B.T.astype(np.int32)) % 7
        good = np.all((d == 3) | (d == 4), axis=1)
        good[0] = False
    fv = ALL[good].astype(np.int64)
    if quotient and len(fv):
        nz = fv != 0
        first = np.argmax(nz, axis=1)
        firstval = fv[np.arange(len(fv)), first]
        fv = fv[(firstval >= 1) & (firstval <= 3)]
    return fv, int(len(B))


def sample_col_move(K, j, rng, quotient=True, tries=6):
    """Return (v, newK rref) sampling uniformly from the exact feasible set."""
    fv, bs = feasible_vectors(K, j, quotient=quotient)
    if len(fv) == 0:
        return None
    v = fv[rng.randrange(len(fv))]
    K2 = np.array(K, dtype=np.int64) % 7
    K2[:, j] = v
    rr = L.rref_mod7(K2)
    if rr is None:
        return None
    return v, rr[0], rr[1]


def rref_ok(K):
    return L.rref_mod7(K)


def canon(K):
    rr = L.rref_mod7(K)
    if rr is None:
        return None, None
    return rr[0], rr[1]


def K_key(K):
    return np.asarray(K, dtype=np.uint8).tobytes()


def _walk_K(obj, want=5, nlen=15):
    """Yield (K matrix, order list or None) candidates embedded in JSON objects."""
    if isinstance(obj, dict):
        for kname in ('K', 'K_rows', 'K15', 'K15_best'):
            K = obj.get(kname)
            if (isinstance(K, list) and len(K) == want and
                    all(isinstance(r, list) and len(r) == nlen for r in K)):
                order = obj.get('order') or obj.get('order_best_identity') or obj.get('p')
                if not (isinstance(order, list) and len(order) == nlen and
                        sorted(int(x) for x in order) == list(range(nlen))):
                    order = None
                yield K, order
        for v in obj.values():
            yield from _walk_K(v, want, nlen)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk_K(v, want, nlen)


def _scan_dirs():
    members = os.path.normpath(os.path.join(HERE, '..', '..'))
    dirs = []
    for m in ('c7-e-w1', 'c7-e-w3', 'c7-e-w5'):
        d = os.path.join(members, m, 'outputs')
        if os.path.isdir(d):
            dirs.append(d)
    podout = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'outputs'))
    if os.path.isdir(podout):
        dirs.append(podout)
    return dirs


_peer_seen = {}
_peer_cache = {}


def poll_peer_better(threshold, max_files_mb=25.0, deadline=3.0):
    """Scan sibling member outputs for any exact-valid n15 K with R_phi < threshold."""
    ev = _peer_cache.get('ev')
    if ev is None:
        ev = _peer_cache['ev'] = Ev15()
    best = None
    t0 = time.time()
    for base in _scan_dirs():
        for dirpath, _, files in os.walk(base):
            for fn in sorted(files):
                if not (fn.endswith('.json') or fn.endswith('.jsonl')):
                    continue
                p = os.path.join(dirpath, fn)
                try:
                    st = os.stat(p)
                    if st.st_size > max_files_mb * 1024 * 1024 or st.st_size == 0:
                        continue
                    sig = (p, st.st_size, st.st_mtime_ns)
                    if _peer_seen.get(p) == sig:
                        continue
                    _peer_seen[p] = sig
                    if fn.endswith('.jsonl'):
                        with open(p) as f:
                            lines = f.readlines()[-200:]
                        objs = []
                        for x in lines:
                            x = x.strip()
                            if not x:
                                continue
                            try:
                                objs.append(json.loads(x))
                            except Exception:
                                pass
                    else:
                        with open(p) as f:
                            objs = [json.load(f)]
                except Exception:
                    continue
                try:
                    for o in objs:
                        for Krow, order in _walk_K(o):
                            Kc = np.array(Krow, dtype=np.int64) % 7
                            if order is not None:
                                Kc = Kc[:, order]
                            key = L.rref_mod7(Kc)
                            if key is None:
                                continue
                            kb = key[0].astype(np.uint8).tobytes()
                            if kb in ev.cache:
                                rec = ev.cache[kb]
                            elif kb in ev.neg:
                                continue
                            else:
                                rec = ev.eval_full(Kc)
                                if rec is None:
                                    continue
                            if rec['R_phi'] < threshold - 1e-11:
                                if best is None or rec['R_phi'] < best['R_phi']:
                                    best = dict(rec)
                                    best['source'] = os.path.relpath(p, members_root())
                except Exception:
                    continue
                if time.time() - t0 > deadline:
                    break
            if time.time() - t0 > deadline:
                break
    return best


def members_root():
    return os.path.normpath(os.path.join(HERE, '..', '..'))


def save_json(obj, path):
    tmp = path + '.tmp.' + str(os.getpid())
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)
