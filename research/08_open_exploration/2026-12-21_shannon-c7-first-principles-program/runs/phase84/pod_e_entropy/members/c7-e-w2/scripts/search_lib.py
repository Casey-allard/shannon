"""Shared search helpers for Phase84 w2 n18 deep search."""
import sys, os, math, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import n18_lib as L

N = 18; RANK = 6
CO = L._CO.astype(np.int32)
V_ALL = np.vstack([L._CO, np.zeros((1, 6), dtype=np.int8)]).astype(np.int32)  # 117649 x 6
BASE_RPHI = 0.8201487036600299

def compact(rec):
    out = {'K': [[int(x) for x in row] for row in rec['K']],
           'pivots': [int(x) for x in rec['pivots']], 'rank': int(rec.get('rank', 6)),
           'hit_bad': int(rec.get('hit_bad', 0)), 'D': int(rec['D']),
           'Z': float(rec['Z']), 'E_a': float(rec['E_a']), 'target': float(rec['target']),
           'C_full': float(rec['C_full']), 'R_phi': float(rec['R_phi']),
           'R2': float(rec['R2']), 'R_J': float(rec['R_J']), 'R_full': float(rec['R_full'])}
    return out

class Ev18:
    """Trusted exact evaluator: caller guarantees hitting is 0 (or checks separately)."""
    def __init__(self):
        self.cache = {}
    def eval_trusted(self, K):
        rr = L.rref_mod7(K)
        if rr is None: return None
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        v = self.cache.get(key)
        if v is not None: return v
        D, wt = L.buildD(R)
        st = L.stats_from_D(D, wt)
        rec = compact({'K': R, 'pivots': piv, 'rank': 6, 'hit_bad': 0, **st})
        self.cache[key] = rec
        return rec
    def eval_full(self, K):
        """Rank + brute hitting + exact metrics; returns None if not rank6 hitting."""
        rr = L.rref_mod7(K)
        if rr is None: return None
        R, piv = rr
        key = R.astype(np.uint8).tobytes()
        v = self.cache.get(key)
        if v is not None: return v
        bad = int(L.hitting_bad(R))
        if bad != 0:
            self.cache[key] = False
            return None
        D, wt = L.buildD(R)
        st = L.stats_from_D(D, wt)
        rec = compact({'K': R, 'pivots': piv, 'rank': 6, 'hit_bad': 0, **st})
        self.cache[key] = rec
        return rec

def bad_ignoring_column(K, j):
    """All nonzero a in F7^6 with a.K has no coordinate in {3,4} except possibly j."""
    K = np.asarray(K, dtype=np.int64) % 7
    Kf = K.astype(np.int32)
    idx = None
    for a, b in ((0, 5), (5, 10), (10, 15), (15, 18)):
        cols = [c for c in range(a, b) if c != j]
        if not cols: continue
        M = CO if idx is None else CO[idx]
        V = (M @ Kf[:, cols]) % 7
        keep = ~np.any((V == 3) | (V == 4), axis=1)
        idx = np.flatnonzero(keep) if idx is None else idx[keep]
        if len(idx) == 0:
            return np.zeros((0, 6), dtype=np.int32)
    return CO[idx]

def feasible_vectors(K, j):
    """Exact feasible nonzero column vectors v (F7^6) for replacing column j."""
    K = np.asarray(K, dtype=np.int64) % 7
    B = bad_ignoring_column(K, j)
    if len(B) == 0:
        feas = np.arange(1, len(V_ALL))  # all nonzero
    else:
        cnt = np.zeros(len(V_ALL), dtype=np.int16)
        for k in range(len(B)):
            d = (V_ALL @ B[k]) % 7
            cnt += ((d == 3) | (d == 4))
        feas = np.flatnonzero(cnt == len(B))
    feas = feas[feas != len(V_ALL) - 1]  # drop zero vector
    return V_ALL[feas].astype(np.int8), int(len(B))

def rref_ok(K):
    rr = L.rref_mod7(K)
    return rr

def canon(K):
    rr = L.rref_mod7(K)
    if rr is None: return None, None
    return rr[0], rr[1]

def K_key(K):
    return np.asarray(K, dtype=np.uint8).tobytes()

def poll_peer_best(base_K=None):
    """Read better peer w1/w3/w5 states/candidates if present; return best K."""
    root = os.path.normpath(os.path.join(HERE, '..', '..'))
    cands = []
    for member in ('c7-e-w1', 'c7-e-w3', 'c7-e-w5'):
        mdir = os.path.join(root, member, 'outputs')
        if not os.path.isdir(mdir): continue
        for fn in sorted(os.listdir(mdir)):
            if not fn.endswith('.json') and not fn.endswith('.jsonl'): continue
            p = os.path.join(mdir, fn)
            try:
                if fn.endswith('.jsonl'):
                    with open(p) as f:
                        lines = f.readlines()[-50:]
                    objs = [json.loads(x) for x in lines if x.strip()]
                else:
                    with open(p) as f: objs = [json.load(f)]
            except Exception:
                continue
            def walk(o):
                if isinstance(o, dict):
                    if 'K' in o and isinstance(o['K'], list) and len(o['K']) == 6 and all(isinstance(r, list) and len(r) == 18 for r in o['K']):
                        yield o
                    for v in o.values(): yield from walk(v)
                elif isinstance(o, list):
                    for v in o: yield from walk(v)
            for o in objs:
                for c in walk(o):
                    try:
                        Kc = np.array(c['K'], dtype=np.int64) % 7
                        rp = c.get('R_phi')
                        cands.append((float(rp) if rp is not None else 1e9, Kc, member + '/' + fn))
                    except Exception:
                        pass
    if not cands: return None
    cands.sort(key=lambda x: x[0])
    # validate top candidates exactly; accept only if strictly below baseline float
    ev = Ev18()
    for rp, K, src in cands[:20]:
        rec = ev.eval_full(K)
        if rec is not None and rec['R_phi'] < BASE_RPHI - 1e-11:
            return {'record': rec, 'source': src}
    return None

def poll_peer_better(threshold, max_files_mb=4.0):
    """Scan sibling member outputs for any exact-valid K with R_phi < threshold."""
    root = os.path.normpath(os.path.join(HERE, '..', '..'))
    ev = Ev18()
    best = None
    for member in ('c7-e-w1', 'c7-e-w3', 'c7-e-w5'):
        mdir = os.path.join(root, member, 'outputs')
        if not os.path.isdir(mdir): continue
        for dirpath, _, files in os.walk(mdir):
            for fn in sorted(files):
                if not (fn.endswith('.json') or fn.endswith('.jsonl')): continue
                p = os.path.join(dirpath, fn)
                try:
                    if os.path.getsize(p) > max_files_mb * 1024 * 1024: continue
                    if fn.endswith('.jsonl'):
                        with open(p) as f: lines = f.readlines()[-30:]
                        objs = [json.loads(x) for x in lines if x.strip()]
                    else:
                        with open(p) as f: objs = [json.load(f)]
                except Exception:
                    continue
                def walk(o):
                    if isinstance(o, dict):
                        if ('K' in o and isinstance(o['K'], list) and len(o['K']) == 6 and
                                all(isinstance(r, list) and len(r) == 18 for r in o['K'])):
                            yield o
                        for v in o.values(): yield from walk(v)
                    elif isinstance(o, list):
                        for v in o: yield from walk(v)
                for o in objs:
                    for c in walk(o):
                        rp = c.get('R_phi')
                        if rp is not None and float(rp) >= threshold - 1e-11: continue
                        try: Kc = np.array(c['K'], dtype=np.int64) % 7
                        except Exception: continue
                        rec = ev.eval_full(Kc)
                        if rec is not None and rec['R_phi'] < threshold - 1e-11:
                            if best is None or rec['R_phi'] < best['R_phi']:
                                best = rec
    return best
