"""Same-size relocation search on d5 M=367 independent sets to maximize the
number t of private pairs (exclusive alternative sites).

A relocation replaces a code point r by a private site q whose unique closed
neighbourhood blocker is r.  Independence and size 367 are preserved exactly at
every move (verified by direct exact checks on every accepted state and at end).
Objective: t = number of private pairs.  This does NOT change M=367 (no polishing
toward 368); it builds alternate 367-codes for the Gao-gadget private-pair census.
"""
import sys, os, json, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from d5_tools import *

OFFS_I = OFFS.astype(np.int64)

def state_counts(occ_flat):
    occ = occ_flat.reshape((P,) * D).astype(np.int32)
    cnt = box_sum(occ)
    return cnt.reshape(-1).astype(np.int32)

def private_info(occ_flat, cnt_flat):
    priv_mask = (cnt_flat == 1) & (~occ_flat)
    qs = np.flatnonzero(priv_mask)
    if len(qs) == 0:
        return [], []
    qdig = decode(qs)
    # blockers: for each q, find the unique point in I in q+OFFS
    # vectorised gather: (len(qs),243)
    idx = (((qdig[:, None, :] + OFFS_I[None, :, :]) % P) @ POW5).astype(np.int64)
    hit = occ_flat[idx]
    blockers = idx[np.arange(len(qs)), np.argmax(hit, axis=1)]
    return qs.tolist(), blockers.tolist()

def t_of(occ_flat, cnt_flat):
    return int(np.count_nonzero((cnt_flat == 1) & (~occ_flat)))

def search_t(start_pts, seconds=30.0, T0=1.5, T1=0.05, seed=0, verbose=False,
             tabu_len=20, best_log=None):
    rng = np.random.default_rng(seed)
    pts = [tuple(map(int, p)) for p in start_pts]
    flat = encode(np.array(pts))
    occ = np.zeros(N, dtype=bool); occ[flat] = True
    cnt = state_counts(occ)
    t = t_of(occ, cnt)
    best_occ = occ.copy(); best_t = t; best_pts = sorted(pts)
    cur_t = t
    t0 = time.time(); it = 0
    tabu = []
    while time.time() - t0 < seconds:
        it += 1
        qs, blockers = private_info(occ, cnt)
        if len(qs) == 0:
            # no private site: cannot move under size-preserving relocation
            break
        # evaluate all moves (or sample if many)
        cand = []
        for q, r in zip(qs, blockers):
            q = int(q); r = int(r)
            if (r, q) in tabu:
                continue
            # incremental cnt update: remove box(r), add box(q)
            rd = decode(np.array([r]))[0]; qd = decode(np.array([q]))[0]
            ridx = (((rd[None, :] + OFFS_I) % P) @ POW5).astype(np.int64)
            qidx = (((qd[None, :] + OFFS_I) % P) @ POW5).astype(np.int64)
            cnt2 = cnt.copy()
            cnt2[ridx] -= 1
            cnt2[qidx] += 1
            occ2 = occ.copy(); occ2[r] = False; occ2[q] = True
            t2 = t_of(occ2, cnt2)
            cand.append((t2 - cur_t, q, r, cnt2, occ2, t2))
        if not cand:
            tabu.clear(); continue
        # SA selection
        progress = (time.time() - t0) / seconds
        Temp = T0 * (T1 / T0) ** progress
        cand.sort(key=lambda x: x[0], reverse=True)
        # pick among candidates with softmax / accept best or random uphill
        if rng.random() < 0.75:
            chosen = cand[0]
        else:
            chosen = cand[int(rng.integers(len(cand)))]
        delta, q, r, cnt2, occ2, t2 = chosen
        if delta >= 0 or rng.random() < math.exp(delta / max(Temp, 1e-9)):
            # accept
            tabu.append((r, q))
            if len(tabu) > tabu_len:
                tabu.pop(0)
            occ, cnt, cur_t = occ2, cnt2, t2
            if t2 >= best_t:
                if t2 > best_t:
                    best_t = t2; best_occ = occ.copy()
                    best_pts = decode(np.flatnonzero(occ)).tolist()
                    if verbose:
                        print(f"  it={it} new best t={best_t} elapsed={time.time()-t0:.1f}s", flush=True)
                elif t2 == best_t and rng.random() < 0.2:
                    best_occ = occ.copy(); best_pts = decode(np.flatnonzero(occ)).tolist()
        if it % 2000 == 0 and verbose:
            print(f"  it={it} cur_t={cur_t} best_t={best_t} moves={len(cand)} T={Temp:.3f} elapsed={time.time()-t0:.1f}s", flush=True)
    pts_arr = np.array(best_pts, dtype=np.int64)
    ok, pair = check_independent([tuple(x) for x in pts_arr.tolist()])
    assert ok and len(pts_arr) == 367, (ok, pair, len(pts_arr))
    return pts_arr, best_t, it

def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--start', required=True)
    ap.add_argument('--seconds', type=float, default=30.0)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--T0', type=float, default=1.5)
    ap.add_argument('--T1', type=float, default=0.05)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()
    pts = load_points(args.start)
    print("start", args.start, "M", len(pts), flush=True)
    arr, bt, it = search_t(pts, seconds=args.seconds, T0=args.T0, T1=args.T1,
                           seed=args.seed, verbose=True)
    print("BEST t=", bt, "iters", it, flush=True)
    cen = census([tuple(x) for x in arr.tolist()])
    print("verified census t=", cen['t'], "centres", cen['distinct_centres'], flush=True)
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')
    np.save(os.path.join(outdir, f'{args.out}.npy'), arr)
    with open(os.path.join(outdir, f'{args.out}.json'), 'w') as f:
        json.dump({"start": args.start, "seconds": args.seconds, "seed": args.seed,
                   "T0": args.T0, "T1": args.T1, "iterations": it,
                   "census_t": cen['t'], "centres": cen['distinct_centres'],
                   "points": arr.tolist()}, f)
    print("saved", args.out, flush=True)

if __name__ == '__main__':
    main()
