"""Exact MIS repack on window-release pools (regenerates the same window set as
measure_windows.py). Reports any gain > 0 with explicit replacement points.

Writes output_exact_windows.json.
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


def make_windows(st, rng):
    windows = []
    Iidx = np.arange(st.M)
    for k in (2, 3, 4):
        for trial in range(40 if k < 4 else 60):
            coords = sorted(rng.choice(D, size=k, replace=False).tolist())
            vals = rng.integers(0, 7, size=k).tolist()
            mask = np.ones(st.M, dtype=bool)
            for c, v in zip(coords, vals):
                mask &= (st.P[:, c] == v)
            windows.append((f"fiber{k}_c{coords}_v{vals}", Iidx[mask]))
    for rad in (1, 2, 3):
        for trial in range(30 if rad < 3 else 12):
            c = rng.integers(0, 7, size=D)
            ham = np.sum(st.P != c[None, :], axis=1)
            windows.append((f"hamming_r{rad}_c{c.tolist()}", Iidx[ham <= rad]))
    for h in (1,):
        for trial in range(40):
            c = rng.integers(0, 7, size=D)
            dif = st.P - c[None, :]
            dif = (dif + 3) % 7 - 3
            inb = np.all(np.abs(dif) <= h, axis=1)
            windows.append((f"box_h{h}_c{c.tolist()}", Iidx[inb]))
    for trial in range(60):
        s = rng.integers(1, 4, size=D)
        c = rng.integers(0, 7, size=D)
        dif = (st.P - c[None, :]) % 7
        inb = np.all(dif < s[None, :], axis=1)
        windows.append((f"abox_s{s.tolist()}_c{c.tolist()}", Iidx[inb]))
    return windows


def main():
    t0 = time.time()
    P = load_seed()
    st = E.State(P, D)
    rng = np.random.default_rng(20261221)
    windows = make_windows(st, rng)
    out = {"M": st.M, "windows": [], "positives": [], "elapsed_s": 0}
    n_eval = 0
    n_gain = 0
    t1 = time.time()
    for wi, (name, R_idx) in enumerate(windows):
        k = len(R_idx)
        if k == 0 or k > 4000:
            continue
        R = st.P[R_idx]
        pool = st.pool_of_release(R)
        ps = int(pool.size)
        if ps <= k:
            continue  # cannot gain, pool contains R of size k
        if ps > 700:
            out["windows"].append({"name": name, "k": k, "pool": ps, "skipped": "large"})
            continue
        n_eval += 1
        adj = st.conflict_adj(pool)
        best, nodes, proved = E.mis_exact(ps, adj, node_limit=4_000_000)
        gain = len(best) - k
        out["windows"].append({"name": name, "k": k, "pool": ps, "mis": len(best),
                               "gain": int(gain), "nodes": nodes, "proved": proved})
        if gain > 0 and proved:
            n_gain += 1
            rec = {"name": name, "k": k, "pool": ps, "mis": len(best), "gain": int(gain),
                   "R_idx": R_idx.tolist(), "pool_idx": pool.tolist(), "mis_local": best}
            out["positives"].append(rec)
            print("POSITIVE", name, "k", k, "pool", ps, "mis", len(best), "gain", gain, flush=True)
        print(f"[{wi}/{len(windows)}] {name[:44]} k={k} pool={ps} mis={len(best)} gain={gain} "
              f"proved={proved} nodes={nodes} t={time.time()-t1:.1f}s", flush=True)
        out["elapsed_s"] = round(time.time() - t0, 1)
        with open(os.path.join(HERE, "output_exact_windows.json"), "w") as fh:
            json.dump(out, fh, indent=1)
    out["elapsed_s"] = round(time.time() - t0, 1)
    out["evaluated"] = n_eval
    out["num_gain_proved"] = n_gain
    with open(os.path.join(HERE, "output_exact_windows.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("done evaluated", n_eval, "gains", n_gain, "elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
