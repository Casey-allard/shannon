"""Stronger alternate-d5-M367 search: 1-relocation + 2-for-2 exchanges maximising
the number t of private pairs, with basin-hopping restarts.

Every accepted state is an independent set of exactly 367 points in C7^boxtimes5
(checked exactly by incremental closed-neighbourhood blocker counts and final
direct pairwise check).
"""
import sys, os, json, time, math, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from d5_tools import *

OFFS_I = OFFS.astype(np.int64)
ROW = np.arange(243, dtype=np.int64)

class State:
    def __init__(self, pts):
        self.pts = [tuple(map(int, p)) for p in pts]
        self.flat = encode(np.array(self.pts))
        self.occ = np.zeros(N, dtype=bool); self.occ[self.flat] = True
        self.cnt = self._counts(self.occ)
        self.pos = {int(v): i for i, v in enumerate(self.flat)}
    def _counts(self, occ):
        return box_sum(occ.reshape((P,)*D).astype(np.int32)).reshape(-1).astype(np.int32)
    def box_idx(self, v):
        vd = decode(np.array([int(v)]))[0]
        return (((vd[None, :] + OFFS_I) % P) @ POW5).astype(np.int64)
    def t(self):
        return int(np.count_nonzero((self.cnt == 1) & (~self.occ)))
    def private_sites(self):
        qs = np.flatnonzero((self.cnt == 1) & (~self.occ))
        return qs.tolist()
    def blocker_map(self):
        """For every outside vertex, up to 3 blockers (flat indices)."""
        b = np.full((N, 3), -1, dtype=np.int64)
        for i, v in enumerate(self.flat.tolist()):
            idx = self.box_idx(v)
            ii = idx[~self.occ[idx]]
            m0 = b[ii, 0] == -1
            b[ii[m0], 0] = i
            ii = ii[~m0]
            m1 = b[ii, 1] == -1
            b[ii[m1], 1] = i
            ii = ii[~m1]
            b[ii, 2] = i
        return b
    def replace(self, remove, add):
        """Return new State with points remove replaced by add."""
        occ = self.occ.copy(); cnt = self.cnt.copy()
        for r in remove:
            idx = self.box_idx(r); cnt[idx] -= 1; occ[int(r)] = False
        for a in add:
            idx = self.box_idx(a); cnt[idx] += 1; occ[int(a)] = True
        st = State.__new__(State)
        st.pts = None; st.flat = np.flatnonzero(occ).astype(np.int64)
        st.occ = occ; st.cnt = cnt; st.pos = {int(v): i for i, v in enumerate(st.flat)}
        return st
    def to_points(self):
        return decode(self.flat)

def ascend_1(state, max_steps=10000):
    """Best-improvement 1-relocation ascent on t; returns state, improved flag."""
    steps = 0
    while steps < max_steps:
        steps += 1
        qs = state.private_sites()
        if not qs:
            break
        qflat = np.array(qs, dtype=np.int64)
        qdig = decode(qflat)
        idx = (((qdig[:, None, :] + OFFS_I[None, :, :]) % P) @ POW5).astype(np.int64)
        hit = state.occ[idx]
        blockers = idx[np.arange(len(qs)), np.argmax(hit, axis=1)]
        cur_t = state.t()
        best = None
        for q, r in zip(qflat.tolist(), blockers.tolist()):
            cnt2 = state.cnt.copy()
            cnt2[state.box_idx(r)] -= 1
            cnt2[state.box_idx(q)] += 1
            occ2 = state.occ.copy(); occ2[r] = False; occ2[q] = True
            t2 = int(np.count_nonzero((cnt2 == 1) & (~occ2)))
            if best is None or t2 > best[0]:
                best = (t2, q, r, cnt2, occ2)
        if best is None or best[0] <= cur_t:
            break
        t2, q, r, cnt2, occ2 = best
        st = State.__new__(State)
        st.pts = None; st.flat = np.flatnonzero(occ2).astype(np.int64)
        st.occ = occ2; st.cnt = cnt2; st.pos = {int(v): i for i, v in enumerate(st.flat)}
        state = st
    return state, steps

def find_2moves(state, max_pair_candidates=None):
    """Enumerate 2-for-2 exchanges with positive t gain (or equal)."""
    b = state.blocker_map()
    cur_t = state.t()
    code_flat = state.flat
    # candidate codepoints: blockers of outside vertices with cnt<=2
    outmask = ~state.occ
    cvals = state.cnt[outmask]
    qs = np.flatnonzero(outmask)
    low = qs[(cvals >= 1) & (cvals <= 2)]
    # group by blocker set of size 1 or 2
    groups = {}
    for q in low.tolist():
        bl = [int(code_flat[int(b[q, i])]) for i in range(3) if b[q, i] >= 0]
        if len(bl) == 0 or len(bl) > 2:
            continue
        key = tuple(sorted(bl))
        groups.setdefault(key, []).append(q)
    items = list(groups.items())
    if max_pair_candidates is not None:
        items = items[:max_pair_candidates]
    best = None
    for key, pool in items:
        if len(key) == 1:
            # need add 2 points, both blocked by the single removed point; or 2-swap with other pool? skip: 1-move handles
            continue
        y1, y2 = key
        # check all pairs from pool compatible with each other
        for i in range(len(pool)):
            for j in range(i+1, len(pool)):
                x1, x2 = pool[i], pool[j]
                if confusable(decode(np.array([x1]))[0], decode(np.array([x2]))[0]):
                    continue
                # compatible with I\{y1,y2} guaranteed by blockers subset
                cnt2 = state.cnt.copy(); occ2 = state.occ.copy()
                for r in (y1, y2):
                    cnt2[state.box_idx(r)] -= 1; occ2[r] = False
                for a in (x1, x2):
                    cnt2[state.box_idx(a)] += 1; occ2[a] = True
                t2 = int(np.count_nonzero((cnt2 == 1) & (~occ2)))
                if best is None or t2 > best[0]:
                    best = (t2, (y1, y2), (x1, x2), cnt2, occ2)
    return best

def apply_move(state, rem, add, cnt2, occ2):
    st = State.__new__(State)
    st.pts = None; st.flat = np.flatnonzero(occ2).astype(np.int64)
    st.occ = occ2; st.cnt = cnt2; st.pos = {int(v): i for i, v in enumerate(st.flat)}
    return st

def random_walk(state, rng, steps=4, allow_up=True):
    for _ in range(steps):
        qs = state.private_sites()
        if not qs: break
        q = int(rng.choice(qs))
        qd = decode(np.array([q]))[0]
        idx = (((qd[None, :] + OFFS_I) % P) @ POW5).astype(np.int64)
        r = int(idx[np.argmax(state.occ[idx])])
        oc = state.cnt.copy(); oo = state.occ.copy()
        oc[state.box_idx(r)] -= 1; oc[state.box_idx(q)] += 1
        oo[r] = False; oo[q] = True
        state = apply_move(state, [r], [q], oc, oo)
    return state

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--start', required=True)
    ap.add_argument('--seconds', type=float, default=60.0)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--out', required=True)
    ap.add_argument('--walk', type=int, default=3)
    ap.add_argument('--max2', type=int, default=400)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    pts = load_points(args.start)
    state = State(pts)
    state, _ = ascend_1(state)
    best = state; best_t = state.t()
    print("start best t", best_t, flush=True)
    t0 = time.time(); it = 0; hist = []
    while time.time() - t0 < args.seconds:
        it += 1
        m2 = find_2moves(state, max_pair_candidates=args.max2)
        if m2 is not None and m2[0] >= state.t():
            t2, rem, add, cnt2, occ2 = m2
            state = apply_move(state, rem, add, cnt2, occ2)
            state, _ = ascend_1(state)
            if state.t() > best_t:
                best_t = state.t(); best = state
                print(f"2-swap it={it} new best t={best_t} t={time.time()-t0:.1f}s", flush=True)
                np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs', f'{args.out}.npy'), state.to_points())
            hist.append({"it": it, "t": state.t(), "kind": "2swap", "elapsed": round(time.time()-t0,1)})
        else:
            # basin hop: random private walk then ascend
            state = random_walk(state, rng, steps=int(rng.integers(1, args.walk+1)))
            state, _ = ascend_1(state)
            if state.t() > best_t:
                best_t = state.t(); best = state
                print(f"hop it={it} new best t={best_t} t={time.time()-t0:.1f}s", flush=True)
                np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs', f'{args.out}.npy'), state.to_points())
            hist.append({"it": it, "t": state.t(), "kind": "hop", "elapsed": round(time.time()-t0,1)})
    arr = best.to_points()
    ok, pair = check_independent([tuple(x) for x in arr.tolist()])
    assert ok and len(arr) == 367, (ok, pair, len(arr))
    cen = census([tuple(x) for x in arr.tolist()])
    print("FINAL best_t", best_t, "census_t", cen['t'], "centres", cen['distinct_centres'], "iters", it, flush=True)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs',f'{args.out}.npy'), arr)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs',f'{args.out}.json'),'w') as f:
        json.dump({"start": args.start, "seed": args.seed, "seconds": args.seconds,
                   "best_t": best_t, "census_t": cen['t'], "centres": cen['distinct_centres'],
                   "points": arr.tolist()}, f)

if __name__ == '__main__':
    main()
