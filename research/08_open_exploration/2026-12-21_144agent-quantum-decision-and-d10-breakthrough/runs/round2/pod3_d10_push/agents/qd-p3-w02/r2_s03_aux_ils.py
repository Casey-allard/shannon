#!/usr/bin/env python3
"""Round-2 s03: bucketed plateau / iterated local search for a large independent
set X inside the allowed region V\\Z for the valid t=10 orientations of code 1.

Starts from the best translated-code candidate of r2_s02 (typically canonical I
minus its points in Z, size 361 for |Z|=1240), maintains exact conflict counts
for allowed vertices, and performs growth (cnt==0 additions) + 1-for-1 swaps
(cnt==1) + random kick/restart perturbations.
"""
import sys
import json
import time
import random
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G
import r2_s02_aux_search as S2

OUT = G.ROOT / "out"
N5 = 7 ** 5


def load_cands():
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())
    codes = census["codes"]
    cands = {}
    for i, c in enumerate(codes):
        cands[f"code{i}_{c['hash'][:8]}"] = [tuple(int(x) for x in p) for p in c["points"]]
    base = json.loads((G.ROOT / "input_w09_base_data.json").read_text())
    cands["canonical_BPZ_X"] = [tuple(int(x) for x in p) for p in base["X5"]]
    r1g = G.ROOT.parents[4] / "round1/pod3_lower_bound/agents/qd-p3-w02/input_w07_gadget.json"
    try:
        w07raw = json.loads(Path(r1g).read_text())
        cands["w07_X"] = [tuple(int(x) for x in p) for p in w07raw["X"]]
    except Exception:
        pass
    return cands


def idx_of_pts(pts):
    return S2.pts_to_idx(pts)


def run_search(allowed, X_idx, NEIGH_IDX, time_limit=60.0, seed=1, record=None):
    """Bucketed growth + 1-swap plateau search + periodic kick."""
    rng = np.random.default_rng(seed)
    inX = np.zeros(N5, dtype=bool)
    X_idx = [int(v) for v in X_idx]
    assert len(X_idx) == len(set(X_idx))
    inX[X_idx] = True
    assert not np.any(inX & ~allowed)
    # exact conflict counts for allowed not-in-X vertices
    cnt = np.zeros(N5, dtype=np.int32)
    for u in X_idx:
        cnt[NEIGH_IDX[u]] += 1
    CAP = 3
    buckets = [set() for _ in range(CAP + 1)]
    for v in np.flatnonzero(allowed & ~inX):
        buckets[min(int(cnt[v]), CAP)].add(int(v))
    size = len(X_idx)
    best_size = size
    best_set = list(X_idx)
    t_start = time.time()
    swaps = 0
    growths = 0
    kicks = 0
    it = 0
    while time.time() - t_start < time_limit:
        it += 1
        # growth
        added = True
        while added:
            added = False
            while buckets[0]:
                v = buckets[0].pop()
                if inX[v] or not allowed[v] or cnt[v] != 0:
                    continue
                inX[v] = True
                for w in NEIGH_IDX[v]:
                    w = int(w)
                    if w == v or not allowed[w] or inX[w]:
                        continue
                    old = min(int(cnt[w]), CAP)
                    buckets[old].discard(w)
                    cnt[w] += 1
                    buckets[min(int(cnt[w]), CAP)].add(w)
                size += 1
                growths += 1
                added = True
                if size > best_size:
                    best_size = size
                    best_set = [int(x) for x in np.flatnonzero(inX)]
                    if record is not None:
                        record(best_size, best_set)
        # 1-for-1 plateau swaps
        for _ in range(200):
            if not buckets[1]:
                break
            v = buckets[1].pop()
            if inX[v] or not allowed[v] or cnt[v] != 1:
                continue
            nbs = NEIGH_IDX[v]
            xs = nbs[inX[nbs]]
            if len(xs) != 1:
                continue
            u = int(xs[0])
            inX[u] = False
            u_newc = int(inX[NEIGH_IDX[u]].sum())
            for w in NEIGH_IDX[u]:
                w = int(w)
                if w == u or not allowed[w] or inX[w]:
                    continue
                old = min(int(cnt[w]), CAP)
                buckets[old].discard(w)
                cnt[w] -= 1
                buckets[min(int(cnt[w]), CAP)].add(w)
            cnt[u] = u_newc
            buckets[min(u_newc, CAP)].add(u)
            inX[v] = True
            for w in NEIGH_IDX[v]:
                w = int(w)
                if w == v or not allowed[w] or inX[w]:
                    continue
                old = min(int(cnt[w]), CAP)
                buckets[old].discard(w)
                cnt[w] += 1
                buckets[min(int(cnt[w]), CAP)].add(w)
            swaps += 1
        # if plateau exhausts, random kick/restart: remove r vertices then refill
        if not buckets[0] and not buckets[1]:
            kicks += 1
            cur = np.flatnonzero(inX)
            r = int(rng.integers(2, 12))
            if len(cur) > r:
                rem = rng.choice(cur, size=r, replace=False)
                for u in rem.tolist():
                    inX[u] = False
                    for w in NEIGH_IDX[u]:
                        w = int(w)
                        if w == u or not allowed[w] or inX[w]:
                            continue
                        old = min(int(cnt[w]), CAP)
                        buckets[old].discard(w)
                        cnt[w] -= 1
                        buckets[min(int(cnt[w]), CAP)].add(w)
                    cnt[u] = int(inX[NEIGH_IDX[u]].sum())
                    buckets[min(int(cnt[u]), CAP)].add(u)
                    size -= 1
            if kicks % 20 == 0 and size < best_size - 10:
                # restart from best
                for u in np.flatnonzero(inX).tolist():
                    inX[u] = False
                cnt[:] = 0
                buckets = [set() for _ in range(CAP + 1)]
                for u in best_set:
                    inX[u] = True
                    cnt[NEIGH_IDX[u]] += 1
                for v in np.flatnonzero(allowed & ~inX):
                    buckets[min(int(cnt[v]), CAP)].add(int(v))
                size = len(best_set)
            if time.time() - t_start > time_limit:
                break
    return {"best_size": int(best_size), "best_set": best_set, "final_size": int(inX.sum()),
            "swaps": swaps, "growths": growths, "kicks": kicks, "iters": it,
            "elapsed_sec": round(time.time() - t_start, 1)}


def main():
    time_limit = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    ori_sel = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    NEIGH_IDX, COORDS = S2.build_neigh_idx()
    cands = load_cands()
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())["codes"]
    pts1, orients = S2.t10_orientations(census[1], NEIGH_IDX)
    s02 = json.loads((OUT / "r2_s02_aux_search.json").read_text())
    r = s02["results"][ori_sel]
    oc = orients[ori_sel]
    PH = S2.idx_to_pts(oc["PH_idx"])
    PV = S2.idx_to_pts(oc["PV_idx"])
    NPH = np.zeros(N5, dtype=bool); NPH[NEIGH_IDX[S2.pts_to_idx(PH)].ravel()] = True
    NPV = np.zeros(N5, dtype=bool); NPV[NEIGH_IDX[S2.pts_to_idx(PV)].ravel()] = True
    Z = NPH & NPV
    allowed = ~Z
    Zset = set(map(tuple, S2.idx_to_pts(np.flatnonzero(Z))))
    # pick best candidate (min overlap)
    bname, bstat = min(r["per_candidate"].items(), key=lambda kv: kv[1]["min_overlap"])
    if bstat["min_overlap"] <= 10:
        name, cstar = bname, bstat["best_shift_idx"]
    else:
        name, cstar = bname, bstat["best_shift_idx"]
    cvec = S2.idx_to_pts([cstar])[0]
    Xall = [tuple((np.array(p) + cvec) % 7) for p in cands[name]]
    X = [tuple(int(v) for v in x) for x in Xall if tuple(int(v) for v in x) not in Zset]
    X_idx = S2.pts_to_idx(X)
    print(f"orientation {ori_sel}: |Z|={int(Z.sum())}, start candidate {name} shift {cvec.tolist()}, start size {len(X_idx)}", flush=True)
    best_holder = {"size": len(X_idx), "set": X_idx.tolist()}

    def rec(sz, st):
        print(f"  NEW BEST size {sz} at {round(time.time()-t0,1)}s", flush=True)
        best_holder["size"] = sz
        best_holder["set"] = list(map(int, st))

    t0 = time.time()
    res = run_search(allowed, X_idx, NEIGH_IDX, time_limit=time_limit, seed=12345, record=rec)
    print("search result:", {k: v for k, v in res.items() if k != "best_set"}, flush=True)
    # verify exact independence / allowed
    Xbest = [int(v) for v in best_holder["set"]]
    ptsbest = S2.idx_to_pts(Xbest)
    assert G.is_independent([tuple(map(int, p)) for p in ptsbest], 5)
    assert all(tuple(map(int, p)) not in Zset for p in ptsbest)
    outrec = {
        "orientation": ori_sel, "Z_size": int(Z.sum()),
        "start_candidate": name, "start_shift": [int(v) for v in cvec],
        "start_size": int(len(X_idx)), "best_size": int(best_holder["size"]),
        "search": {k: v for k, v in res.items() if k != "best_set"},
        "exact_independent": True,
        "X_points": [[int(v) for v in p] for p in ptsbest],
        "PH": [[int(v) for v in p] for p in PH], "PV": [[int(v) for v in p] for p in PV],
        "pairs": [[list(map(int, oc["pairs"][i])), list(map(int, oc["pairs"][i]))] for i in range(0)],
    }
    (OUT / f"r2_s03_ils_orient{ori_sel}.json").write_text(json.dumps(outrec, indent=1) + "\n")
    print("saved", f"r2_s03_ils_orient{ori_sel}.json", "best size", best_holder["size"])


if __name__ == "__main__":
    main()
