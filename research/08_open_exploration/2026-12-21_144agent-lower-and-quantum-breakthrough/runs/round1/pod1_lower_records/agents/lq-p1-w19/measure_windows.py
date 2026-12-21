"""Measure release windows: |R| vs exact pool size vs greedy/exact MIS gain.

Writes output_windows.json (summary + any positive-gain cases).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lns_engine as E  # noqa: E402

CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d8_M12143.txt")
D = 8


def load_seed():
    pts = []
    with open(SEED) as fh:
        for line in fh:
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append([int(t) for t in s.split()])
    return np.array(pts, dtype=np.int64)


def greedy_mis_coords(Q):
    """Simple greedy MIS on a list of coordinate points (fast python with numpy).
    Returns selected index list."""
    k = Q.shape[0]
    if k == 0:
        return []
    order = []
    # iterative greedy over remaining set using numpy
    remaining = np.ones(k, dtype=bool)
    chosen = []
    # precompute pairwise conflict in chunks lazily; k expected small
    while remaining.any():
        idxs = np.flatnonzero(remaining)
        # compute degree of each remaining vertex
        best_v, best_deg = -1, 10 ** 9
        # compute conflict matrix among remaining (k <= 1500 typically)
        R = Q[idxs]
        diff = np.abs(R[:, None, :] - R[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        conf = np.all(diff <= 1, axis=2)
        np.fill_diagonal(conf, False)
        deg = conf.sum(axis=1)
        j = int(np.argmin(deg))
        v = idxs[j]
        chosen.append(int(v))
        remaining &= ~conf[j]
        remaining[v] = False
    return chosen


def main():
    t0 = time.time()
    P = load_seed()
    st = E.State(P, D)
    print(f"state built {time.time() - t0:.2f}s M={st.M}", flush=True)
    rng = np.random.default_rng(20261221)
    windows = []  # (name, list of I indices)
    Iidx = np.arange(st.M)

    # helper: find I points inside a coordinate window mask
    # (a) k-coordinate fibers
    for k in (2, 3, 4):
        for trial in range(40 if k < 4 else 60):
            coords = sorted(rng.choice(D, size=k, replace=False).tolist())
            vals = rng.integers(0, 7, size=k).tolist()
            mask = np.ones(st.M, dtype=bool)
            for c, v in zip(coords, vals):
                mask &= (st.P[:, c] == v)
            windows.append((f"fiber{k}_c{coords}_v{vals}", Iidx[mask]))
    # (b) Hamming balls around random centers
    for rad in (1, 2, 3):
        for trial in range(30 if rad < 3 else 12):
            c = rng.integers(0, 7, size=D)
            ham = np.sum(st.P != c[None, :], axis=1)
            windows.append((f"hamming_r{rad}_c{c.tolist()}", Iidx[ham <= rad]))
    # (c) cyclic boxes with offsets -h..h
    for h in (1,):
        for trial in range(40):
            c = rng.integers(0, 7, size=D)
            dif = st.P - c[None, :]
            dif = (dif + 3) % 7 - 3
            inb = np.all(np.abs(dif) <= h, axis=1)
            windows.append((f"box_h{h}_c{c.tolist()}", Iidx[inb]))
    # (d) asymmetric boxes: offsets 0..s-1 in each coord (cyclic), s in {1,2,3}
    for trial in range(60):
        s = rng.integers(1, 4, size=D)
        c = rng.integers(0, 7, size=D)
        dif = (st.P - c[None, :]) % 7
        inb = np.all(dif < s[None, :], axis=1)
        windows.append((f"abox_s{s.tolist()}_c{c.tolist()}", Iidx[inb]))

    print(f"windows prepared {len(windows)} ({time.time() - t0:.1f}s)", flush=True)
    summary = []
    positives = []
    pool_sizes = []
    tstart = time.time()
    for wi, (name, R_idx) in enumerate(windows):
        if len(R_idx) == 0 or len(R_idx) > 4000:
            continue
        R = st.P[R_idx]
        pool = st.pool_of_release(R)
        ps = int(pool.size)
        pool_sizes.append(ps)
        rec = {"name": name, "k": int(len(R_idx)), "pool": ps}
        # measure greedy MIS if pool not too large
        gain = 0
        mis_n = 0
        if ps <= 500:
            adj = st.conflict_adj(pool)
            mis = E.mis_greedy(ps, adj, rounds=3)
            mis_n = len(mis)
            gain = mis_n - len(R_idx)
            rec["greedy_mis"] = mis_n
            rec["greedy_gain"] = int(gain)
            if gain > 0:
                rec["pool_idx"] = pool.tolist()
                rec["mis_local"] = mis
                positives.append(rec)
                print("POSITIVE", name, "k", len(R_idx), "pool", ps, "mis", mis_n, "gain", gain, flush=True)
        summary.append(rec)
        if wi % 25 == 0:
            print(f"[{wi}/{len(windows)}] {time.time() - tstart:.1f}s name={name[:50]} k={len(R_idx)} pool={ps} gain={gain}", flush=True)
    out = {
        "num_windows_evaluated": len(summary),
        "pool_size_stats": {
            "min": int(min(pool_sizes)) if pool_sizes else None,
            "max": int(max(pool_sizes)) if pool_sizes else None,
            "median": float(np.median(pool_sizes)) if pool_sizes else None,
        },
        "num_positive_gain": len(positives),
        "positives": positives,
        "summary": summary,
        "elapsed_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(HERE, "output_windows.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("done", out["pool_size_stats"], "positives", len(positives), "elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
