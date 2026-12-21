#!/usr/bin/env python3
"""Plateau / iterated tabu search for an independent 368-set in C7^5 from the 367 seed.

Every state is an independent set T of size 367.  A 1-1 plateau move removes
u in T and inserts w with N(w) cap T = {u}.  An augmenting replacement removes
R subset T and inserts an independent set of size |R|+1 from vertices whose
T-neighbourhood lies in R.  We check r=1 and r=2 augmentations at every state
(and optionally r=3), plus 2-2 plateau moves, with tabu on removed vertices.
"""
from __future__ import annotations
import sys, os, json, time, itertools
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT / 'runs/round1/pod2_torus_highd/tools'))
import pod2_exact as pe

N = 7**5
D = 242
SEED_PATH = ROOT / 'seeds/d5_M367.txt'
WITNESS_PATH = HERE / 'witness_d5_M368.json'

# global workspace per process
G = {}

def init_globals():
    pts = pe.load_points_txt(str(SEED_PATH), 5)
    idx = np.array([sum(p[k] * 7**k for k in range(5)) for p in pts], dtype=np.int64)
    digits = np.empty((N, 5), dtype=np.int8)
    x = np.arange(N)
    for k in range(5):
        digits[:, k] = x % 7
        x //= 7
    offs = [o for o in np.ndindex(3, 3, 3, 3, 3) if o != (1, 1, 1, 1, 1)]
    adj = np.empty((N, D), dtype=np.int32)
    for t, o in enumerate(offs):
        d = np.array(o, dtype=np.int16) - 1
        nd = (digits.astype(np.int16) + d) % 7
        adj[:, t] = nd[:, 0] + 7 * nd[:, 1] + 49 * nd[:, 2] + 343 * nd[:, 3] + 2401 * nd[:, 4]
    G['idx0'] = idx
    G['digits'] = digits
    G['dgt'] = [tuple(int(v) for v in row) for row in digits]
    G['adj'] = adj

def is_adj(a, b):
    da = G['dgt'][a]; db = G['dgt'][b]
    for k in range(5):
        df = da[k] - db[k]
        if df < 0: df = -df
        if df > 3: df = 7 - df
        if df > 1: return False
    return True

def safe_sqrt_int(x):
    if x < 0: return None
    s = int(np.rint(np.sqrt(float(x))))
    while (s + 1) * (s + 1) <= x: s += 1
    while s * s > x: s -= 1
    if s * s != x: return None
    return s

class State:
    def __init__(self):
        self.occ = np.zeros(N, dtype=bool)
        self.idx = G['idx0'].copy()
        self.occ[self.idx] = True
        self.conf = np.zeros(N, dtype=np.int16)
        self.sumsel = np.zeros(N, dtype=np.int64)
        self.sumsel2 = np.zeros(N, dtype=np.int64)
        adj = G['adj']
        for u in self.idx:
            nb = adj[u]
            self.conf[nb] += 1
            self.sumsel[nb] += int(u)
            self.sumsel2[nb] += int(u) * int(u)

    def copy(self):
        s = State.__new__(State)
        s.occ = self.occ.copy(); s.idx = self.idx.copy(); s.conf = self.conf.copy()
        s.sumsel = self.sumsel.copy(); s.sumsel2 = self.sumsel2.copy()
        return s

    def add(self, w):
        self.occ[w] = True
        nb = G['adj'][w]
        self.conf[nb] += 1
        self.sumsel[nb] += int(w)
        self.sumsel2[nb] += int(w) * int(w)
        self.idx = np.append(self.idx, w)

    def remove(self, u):
        self.occ[u] = False
        nb = G['adj'][u]
        self.conf[nb] -= 1
        self.sumsel[nb] -= int(u)
        self.sumsel2[nb] -= int(u) * int(u)
        self.idx = self.idx[self.idx != u]

    def groups(self):
        """Return dict owner -> list of conf-1 vertices, and flat array."""
        vs = np.flatnonzero((~self.occ) & (self.conf == 1))
        owners = self.sumsel[vs]
        out = {}
        for v, o in zip(vs.tolist(), owners.tolist()):
            out.setdefault(int(o), []).append(int(v))
        return out

    def conf2_map(self):
        vs = np.flatnonzero((~self.occ) & (self.conf == 2))
        if len(vs) == 0: return {}
        n1 = self.sumsel[vs]; n2 = self.sumsel2[vs]
        disc = 2 * n2 - n1 * n1
        D = {}
        for v, s1, dd in zip(vs.tolist(), n1.tolist(), disc.tolist()):
            sd = safe_sqrt_int(int(dd))
            if sd is None:
                continue
            a = (int(s1) + sd) // 2; b = (int(s1) - sd) // 2
            if a > b: a, b = b, a
            D.setdefault((a, b), []).append(int(v))
        return D

    def check_r1(self, groups=None):
        if groups is None: groups = self.groups()
        for u, ws in groups.items():
            m = len(ws)
            if m >= 2:
                for i in range(m):
                    for j in range(i + 1, m):
                        if not is_adj(ws[i], ws[j]):
                            return (u, ws[i], ws[j])
        return None

    def check_r2(self, groups=None, D2=None, want_move=False):
        """Return augmenting (pair, triple) for r=2 or a 2-2 move candidate.

        Returns (aug, move) where aug=((a,b),(w1,w2,w3)) or None,
        move=((a,b),(w1,w2)) or None.
        """
        if groups is None: groups = self.groups()
        if D2 is None: D2 = self.conf2_map()
        C = {u: ws for u, ws in groups.items() if ws}
        pairs = set(D2.keys())
        owners = [u for u in C if C[u]]
        for i in range(len(owners)):
            a = owners[i]
            for j in range(i + 1, len(owners)):
                b = owners[j]
                if len(C[a]) + len(C[b]) >= 3:
                    pairs.add((a, b))
        best_move = None
        for (a, b) in pairs:
            W = list(C.get(a, [])) + list(C.get(b, [])) + list(D2.get((a, b), []))
            # unique
            if len(W) < 2: continue
            # check independent triple
            m = len(W)
            if m >= 3:
                for i in range(m):
                    wi = W[i]
                    for j in range(i + 1, m):
                        wj = W[j]
                        if is_adj(wi, wj): continue
                        for k in range(j + 1, m):
                            wk = W[k]
                            if not is_adj(wi, wk) and not is_adj(wj, wk):
                                return ((a, b), (wi, wj, wk)), None
            if want_move and best_move is None and m >= 2:
                # find any nonadjacent pair
                for i in range(m):
                    for j in range(i + 1, m):
                        if not is_adj(W[i], W[j]):
                            best_move = ((a, b), (W[i], W[j]))
                            break
                    if best_move is not None: break
        return None, best_move

    def apply_augment(self, aug):
        pair, ins = aug
        for u in pair:
            self.remove(u)
        for w in ins:
            self.add(w)
        return len(self.idx) == 368

    def apply_2swap(self, move):
        pair, ins = move
        for u in pair:
            self.remove(u)
        for w in ins:
            self.add(w)

def verify_and_write_witness(st, tag):
    pts = [[int(v) for v in G['digits'][u]] for u in st.idx.tolist()]
    assert len(pts) == 368, len(pts)
    vr = pe.verify_discrete(pts, 5, methods=('pair', 'kdtree', 'bitset'))
    if not vr.get('ok'):
        print('WITNESS VERIFY FAILED', vr, flush=True)
        return False
    obj = {
        "witness_id": "pod2-r2-d5-M368-lq-p2-w07-v1",
        "kind": "discrete_z7",
        "d": 5,
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w07",
                   "method": "plateau/iterated tabu search on C7^5 from seeded 367 independent set"},
        "notes": f"found by {tag}; exact zero-conflict verified by pair/kdtree/bitset"
    }
    WITNESS_PATH.write_text(json.dumps(obj, indent=1) + "\n")
    return True

def worker(args):
    seed, time_limit, do_r2, do_2swap, tenure_base = args
    init_globals()
    rng = np.random.default_rng(seed)
    st = State()
    tabu = {}  # vertex -> expiry iteration
    t0 = time.time()
    step = 0
    n_aug = 0
    stats = {'r1max': 1, 'r2max': 0, 'moves': 0, 'iter': 0}
    last_check = -1
    while time.time() - t0 < time_limit:
        step += 1
        groups = st.groups()
        # r=1 augment check every state
        aug1 = st.check_r1(groups)
        if aug1 is not None:
            u, w1, w2 = aug1
            # T - u + w1 + w2
            st.remove(u); st.add(w1); st.add(w2)
            if verify_and_write_witness(st, f'plateau-r1 seed{seed} step{step}'):
                stats['iter'] = step; stats['moves'] = step
                return {'found': True, 'seed': seed, 'steps': step, 'method': 'r1'}
            st.remove(w1); st.remove(w2); st.add(u)
        # choose move
        moved = False
        # periodically r=2 augment check
        if do_r2 and (step % 3 == 0 or last_check < 0):
            D2 = st.conf2_map()
            aug2, mv2 = st.check_r2(groups, D2, want_move=do_2swap)
            last_check = step
            stats['r2max'] = max(stats['r2max'], len(D2))
            if aug2 is not None:
                st.apply_augment(aug2)
                if verify_and_write_witness(st, f'plateau-r2 seed{seed} step{step}'):
                    stats['iter'] = step; stats['moves'] = step
                    return {'found': True, 'seed': seed, 'steps': step, 'method': 'r2'}
                # undo impossible cleanly; rebuild state from scratch? just reset
                st = State(); tabu = {}
                moved = True
            elif do_2swap and mv2 is not None and rng.random() < 0.08:
                # tabu check on pair
                if all(tabu.get(u, -1) <= step for u in mv2[0]):
                    st.apply_2swap(mv2)
                    for u in mv2[0]: tabu[u] = step + tenure_base + int(rng.integers(0, 8))
                    moved = True
                    stats['moves'] += 1
        if moved:
            continue
        # 1-1 plateau move: choose a pair (u,w) with w in C_u, u allowed by tabu
        cand = []
        for u, ws in groups.items():
            if tabu.get(u, -1) <= step:
                for w in ws:
                    cand.append((u, w))
        if not cand:
            # reset tabu / random kick: pick any plateau move ignoring tabu
            for u, ws in groups.items():
                for w in ws:
                    cand.append((u, w))
            if not cand:
                # shouldn't happen; reinitialize
                st = State(); tabu = {}
                continue
            u, w = cand[int(rng.integers(len(cand)))]
        else:
            # tabu search: random tie choice; bias to larger C? uniform pairs
            u, w = cand[int(rng.integers(len(cand)))]
        st.remove(u); st.add(w)
        tabu[u] = step + tenure_base + int(rng.integers(0, max(1, tenure_base)))
        stats['moves'] += 1
        stats['iter'] = step
    return {'found': False, 'seed': seed, 'steps': step, 'stats': stats}

if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--seconds', type=float, default=120.0)
    ap.add_argument('--procs', type=int, default=8)
    ap.add_argument('--seed0', type=int, default=1000)
    ap.add_argument('--r2', type=int, default=1)
    ap.add_argument('--twoswap', type=int, default=1)
    ap.add_argument('--tenure', type=int, default=20)
    a = ap.parse_args()
    from multiprocessing import Pool
    args = [(a.seed0 + i, a.seconds, bool(a.r2), bool(a.twoswap), a.tenure) for i in range(a.procs)]
    t0 = time.time()
    found = None
    with Pool(a.procs) as pool:
        for res in pool.imap_unordered(worker, args):
            print('worker done', res, 'elapsed', round(time.time() - t0, 1), flush=True)
            if res.get('found'):
                found = res
                pool.terminate()
                break
    print('ALL DONE found=', found, 'elapsed', round(time.time() - t0, 1), flush=True)
