"""Cavity LNS / ruin-and-recreate for alternate d5 M=367 codes maximising t.

Move: pick an outside site q with closed blocker count c in 1..kmax, let R be its
blockers (|R|=c).  Remove all of R; the pool P={x not in I\\R : no closed
neighbour in I\\R} is exactly the set of vertices that can be added while
keeping independence.  Choose c mutually-compatible vertices from P (including q)
to restore size 367, maximizing t.  Accept improving moves, or downhill moves
with SA probability.  Exact final pairwise verification.
"""
import sys, os, json, time, math, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from d5_tools import *
from t_search2 import State, OFFS_I, apply_move

def blocker_arrays(state, kmax=4):
    """Exact blocker lists (up to kmax) for every outside vertex with cnt<=kmax."""
    out = ((~state.occ) & (state.cnt >= 1) & (state.cnt <= kmax))
    qs = np.flatnonzero(out)
    idxs = [(state.box_idx(int(v))) for v in qs.tolist()]
    bl = []
    for q, idx in zip(qs.tolist(), idxs):
        cyc = [i for i in range(len(idx)) if state.occ[idx[i]]]
        bl.append([int(idx[i]) for i in cyc])
    return qs.tolist(), bl

def solve_pool(state, P_flat, k, must=None, tries=24, rng=None):
    """Find k mutually non-confusable vertices from P_flat (already compatible
    with I\\R); must is required to be included when present."""
    if rng is None: rng = np.random.default_rng(0)
    P_flat = np.asarray(P_flat, dtype=np.int64)
    if len(P_flat) < k: return None
    pts = decode(P_flat)
    if must is not None:
        mi = np.flatnonzero(P_flat == must)
        if len(mi) == 0: return None
        mi = int(mi[0])
        q_pt = pts[mi]
        diff = np.abs(pts - q_pt); cyc = np.minimum(diff, 7 - diff)
        keep = ~np.all(cyc <= 1, axis=1); keep[mi] = True
        idxs = np.flatnonzero(keep)
        # map must position
        mi2 = int(np.flatnonzero(idxs == mi)[0])
        pts = pts[idxs]; P_flat = P_flat[idxs]; mi = mi2
    else:
        idxs = np.arange(len(P_flat))
        mi = None
    m = len(P_flat)
    if m < k: return None
    # random greedy restarts using vectorised compatibility checks
    for t in range(tries):
        if mi is not None:
            chosen = [mi]
        else:
            chosen = [int(rng.integers(m))]
        cand = np.ones(m, dtype=bool); cand[chosen[0]] = False
        while len(chosen) < k:
            av = np.flatnonzero(cand)
            if len(av) == 0: break
            # pick a random candidate; bias toward those with many compatible in pool? random
            v = int(av[int(rng.integers(len(av)))])
            chosen.append(v)
            diff = np.abs(pts - pts[v]); cyc = np.minimum(diff, 7 - diff)
            conf = np.all(cyc <= 1, axis=1)
            cand &= ~conf
            cand[v] = False
        if len(chosen) == k:
            return [int(x) for x in P_flat[chosen]]
    # small exhaustive DFS fallback
    if m <= 40 and k <= 4:
        compat = np.zeros((m, m), dtype=bool)
        for i in range(m):
            diff = np.abs(pts - pts[i]); cyc = np.minimum(diff, 7 - diff)
            compat[i] = ~np.all(cyc <= 1, axis=1)
        best = None
        def dfs(cands, chosen):
            nonlocal best
            if len(chosen) == k:
                best = [int(P_flat[i]) for i in chosen]; return True
            if len(cands) < k - len(chosen): return False
            for pos in range(len(cands)):
                v = int(cands[pos])
                if any(not compat[v, u] for u in chosen): continue
                chosen.append(v)
                if dfs(cands[pos+1:], chosen): return True
                chosen.pop()
            return False
        if mi is not None:
            cands = [mi] + [i for i in range(m) if i != mi and compat[mi, i]]
        else:
            cands = list(range(m))
        if dfs(cands, []): return best
    return None

def t_of_occ_cnt(occ, cnt):
    return int(np.count_nonzero((cnt == 1) & (~occ)))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--start', required=True)
    ap.add_argument('--seconds', type=float, default=60.0)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--out', required=True)
    ap.add_argument('--kmax', type=int, default=4)
    ap.add_argument('--T', type=float, default=0.8)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    state = State(load_points(args.start))
    best = state; best_t = state.t()
    print("start t", best_t, flush=True)
    t0 = time.time(); it = 0
    while time.time() - t0 < args.seconds:
        it += 1
        cand = np.flatnonzero((~state.occ) & (state.cnt >= 1) & (state.cnt <= args.kmax))
        if len(cand) == 0: break
        # bias toward low blocker count by rejection (more picks from c=1,2)
        q = int(cand[int(rng.integers(len(cand)))])
        if state.cnt[q] >= 3 and rng.random() < 0.5:
            c12 = np.flatnonzero((~state.occ) & (state.cnt >= 1) & (state.cnt <= 2))
            if len(c12): q = int(c12[int(rng.integers(len(c12)))])
        idxq = state.box_idx(q)
        R = [int(x) for x in idxq[state.occ[idxq]]]
        k = len(R)
        if k == 0 or k > 5: continue
        # remove R
        occ = state.occ.copy(); cnt = state.cnt.copy()
        for r in R:
            idx = state.box_idx(r); cnt[idx] -= 1; occ[r] = False
        # pool: vertices compatible with I\R: cnt==0 & not occ
        pool = np.flatnonzero((cnt == 0) & (~occ))
        # q must be in pool (it was blocked only by R)
        if not (cnt[q] == 0 and not occ[q]):
            continue
        add = solve_pool(state, pool, k, must=q, tries=24, rng=rng)
        if add is None or len(add) != k:
            continue
        for a in add:
            idx = state.box_idx(a); cnt[idx] += 1; occ[a] = True
        if int(occ.sum()) != 367:
            continue
        t2 = t_of_occ_cnt(occ, cnt)
        # exact quick safety: t2 reasonable; accept by SA
        delta = t2 - state.t()
        accept = delta >= 0 or rng.random() < math.exp(delta / max(args.T * (1 - (time.time()-t0)/args.seconds*0.8), 1e-6))
        if accept:
            st = State.__new__(State)
            st.pts = None; st.flat = np.flatnonzero(occ).astype(np.int64)
            st.occ = occ; st.cnt = cnt; st.pos = {int(v): i for i, v in enumerate(st.flat)}
            state = st
            if t2 > best_t:
                ok, pair = check_independent([tuple(x) for x in state.to_points().tolist()])
                assert ok, pair
                best_t = t2; best = state
                print(f"it={it} new best t={best_t} k={k} t={time.time()-t0:.1f}s", flush=True)
                np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs', f'{args.out}.npy'), state.to_points())
    arr = best.to_points()
    ok, pair = check_independent([tuple(x) for x in arr.tolist()])
    assert ok and len(arr) == 367, (ok, pair, len(arr))
    cen = census([tuple(x) for x in arr.tolist()])
    print("FINAL best_t", best_t, "census_t", cen['t'], "centres", cen['distinct_centres'], "iters", it, flush=True)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs', f'{args.out}.npy'), arr)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs', f'{args.out}.json'),'w') as f:
        json.dump({"start": args.start, "seed": args.seed, "seconds": args.seconds,
                   "best_t": best_t, "census_t": cen['t'], "centres": cen['distinct_centres'],
                   "points": arr.tolist()}, f)

if __name__ == '__main__':
    main()
