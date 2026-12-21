#!/usr/bin/env python3
"""Round-2 s07: simulated-annealing / iterated-greedy search for a large
independent set X inside V\\Z for a t=9/t=10 orientation.

Move: pick allowed non-X vertex v, let cm = X cap N[v] (closed conflicts),
replace cm by {v} (gain 1-|cm|).  Gains 0 accepted always, negative gains with
temperature-dependent probability; whenever size exceeds the best, greedy
closure adds all remaining zero-conflict vertices.  Periodic rebuilds of the
k<=2 candidate pool and ruin-and-recreate kicks.
"""
import sys
import json
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G
import r2_s02_aux_search as S2

OUT = G.ROOT / "out"
N5 = 7 ** 5


def build_nmasks(NEIGH_IDX):
    nm = [0] * N5
    for v in range(N5):
        b = np.zeros(N5, dtype=bool)
        b[NEIGH_IDX[v]] = True
        nm[v] = int.from_bytes(np.packbits(b, bitorder="little").tobytes(), "little")
    return nm


def main():
    time_limit = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
    ori_idx = int(sys.argv[2]) if len(sys.argv) > 2 else 107
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    t_init = float(sys.argv[4]) if len(sys.argv) > 4 else 0.35
    t0 = time.time()
    NEIGH_IDX, COORDS = S2.build_neigh_idx()
    nm = build_nmasks(NEIGH_IDX)
    print("built nmasks %.1fs" % (time.time() - t0), flush=True)
    screen = json.loads((OUT / "r2_s05_screen_t9.json").read_text())
    rec = [r for r in screen["all"] if r["ori"] == ori_idx][0]
    t = rec["t"]
    PH = S2.idx_to_pts(rec["PH_idx"]); PV = S2.idx_to_pts(rec["PV_idx"])
    NPH = np.zeros(N5, dtype=bool); NPH[NEIGH_IDX[S2.pts_to_idx(PH)].ravel()] = True
    NPV = np.zeros(N5, dtype=bool); NPV[NEIGH_IDX[S2.pts_to_idx(PV)].ravel()] = True
    Z = NPH & NPV
    allowed_arr = np.flatnonzero(~Z)
    Zset = set(map(tuple, S2.idx_to_pts(np.flatnonzero(Z))))
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())["codes"]
    cands = {}
    for i, c in enumerate(census):
        cands[f"code{i}_{c['hash'][:8]}"] = [tuple(int(x) for x in p) for p in c["points"]]
    base = json.loads((G.ROOT / "input_w09_base_data.json").read_text())
    cands["canonical_BPZ_X"] = [tuple(int(x) for x in p) for p in base["X5"]]
    # start: best candidate translation, or saved s06 best
    s06file = OUT / f"r2_s06_ils_ori{ori_idx}_seed1.json"
    if s06file.exists():
        s6 = json.loads(s06file.read_text())
        X = 0
        for p in s6["X_points"]:
            X |= (1 << int(S2.pts_to_idx([tuple(p)])[0]))
        print("starting from saved s06 best size", s6["best_size"], flush=True)
    else:
        name = rec["best_candidate"]; cvec = S2.idx_to_pts([rec["best_shift_idx"]])[0]
        Xall = [tuple((np.array(p) + cvec) % 7) for p in cands[name]]
        X = 0
        for x in Xall:
            xt = tuple(int(v) for v in x)
            if xt not in Zset:
                X |= (1 << int(S2.pts_to_idx([xt])[0]))
    size = X.bit_count()
    allowed_list = allowed_arr.tolist()
    allowed_np = allowed_arr.astype(np.int64)

    best_X = X; best_size = size
    print(f"orient {ori_idx} t={t} |Z|={int(Z.sum())} start size {size}", flush=True)

    def closure(Xm):
        nonlocal size
        added = True
        while added:
            added = False
            for v in allowed_list:
                if (Xm >> v) & 1:
                    continue
                if (Xm & nm[v]) == 0:
                    Xm |= (1 << v); size += 1; added = True
        return Xm

    X = closure(X)
    if size > best_size:
        best_size = size; best_X = X
    print("after initial closure:", size, flush=True)
    rng = np.random.default_rng(seed)

    def build_pool(Xm):
        p = []
        for v in allowed_list:
            if (Xm >> v) & 1:
                continue
            k = (Xm & nm[v]).bit_count()
            if k <= 2:
                p.append(v)
        return np.array(p, dtype=np.int64)

    pool = build_pool(X)
    print("pool size k<=2:", len(pool), flush=True)
    accepted = 0
    steps = 0
    best_t = time.time()
    tstart = time.time()
    it_since_imp = 0
    while time.time() - tstart < time_limit:
        # temperature cycles
        phase = (time.time() - tstart) / 8.0
        T = t_init * (0.4 + 0.6 * (0.5 + 0.5 * np.cos(2 * np.pi * phase)))
        if len(pool) == 0:
            pool = build_pool(X)
            if len(pool) == 0:
                break
        v = int(pool[int(rng.integers(len(pool)))])
        if (X >> v) & 1:
            steps += 1
            continue
        cm = X & nm[v]
        k = cm.bit_count()
        if k == 0:
            X |= (1 << v); size += 1; accepted += 1
            if size > best_size:
                X = closure(X)
                if size > best_size:
                    best_size = size; best_X = X; best_t = time.time(); it_since_imp = 0
                    print(f"  NEW BEST {best_size} t={time.time()-tstart:.1f}s steps={steps}", flush=True)
        elif k == 1:
            X = (X ^ cm) | (1 << v); accepted += 1
        else:
            # accept negative gain with SA probability
            prob = float(np.exp(-(k - 1) / max(T, 1e-6)))
            if rng.random() < prob:
                X = (X ^ cm) | (1 << v)
                size += 1 - k; accepted += 1
        steps += 1
        if accepted >= 120:
            pool = build_pool(X); accepted = 0
        # ruin and recreate on stagnation
        if time.time() - best_t > 8.0:
            # remove a random connected-ish cluster: pick random point u in X, remove N[u] cap X, plus extras
            cur_bits = []
            tmp = X
            while tmp:
                low = tmp & -tmp; cur_bits.append(low.bit_length() - 1); tmp ^= low
            if cur_bits:
                rr = int(rng.integers(4, 20))
                rem = rng.choice(np.array(cur_bits, dtype=np.int64), size=min(rr, len(cur_bits)), replace=False)
                for u in rem.tolist():
                    X ^= (1 << int(u)); size -= 1
            X = closure(X)
            if size > best_size:
                best_size = size; best_X = X
                print(f"  NEW BEST {best_size} (kick-closure) t={time.time()-tstart:.1f}s", flush=True)
            best_t = time.time()
            pool = build_pool(X)
        if steps % 2000000 == 0 and steps > 0:
            if size < best_size - 8:
                X = best_X; size = best_size
                pool = build_pool(X)

    bits = []
    tmp = best_X
    while tmp:
        low = tmp & -tmp; bits.append(low.bit_length() - 1); tmp ^= low
    assert len(bits) == best_size, (len(bits), best_size)
    pts = [tuple(int(x) for x in p) for p in S2.idx_to_pts(bits)]
    assert len(pts) == len(set(pts)) == best_size
    assert G.is_independent(pts, 5)
    assert all(p not in Zset for p in pts)
    recout = {
        "orientation": ori_idx, "t": t, "Z_size": int(Z.sum()), "seed": seed,
        "best_size": int(best_size), "steps": int(steps),
        "elapsed_sec": round(time.time() - tstart, 1),
        "PH": [[int(v) for v in p] for p in PH], "PV": [[int(v) for v in p] for p in PV],
        "pairs": [[int(a), int(b)] for (a, b) in rec["pairs"]],
        "X_points": [[int(v) for v in p] for p in pts], "exact_independent": True,
    }
    fn = OUT / f"r2_s07_sa_ori{ori_idx}_seed{seed}.json"
    fn.write_text(json.dumps(recout, indent=1) + "\n")
    print("BEST", best_size, "steps", steps, "elapsed", round(time.time() - tstart, 1), "saved", fn.name, flush=True)


if __name__ == "__main__":
    main()
