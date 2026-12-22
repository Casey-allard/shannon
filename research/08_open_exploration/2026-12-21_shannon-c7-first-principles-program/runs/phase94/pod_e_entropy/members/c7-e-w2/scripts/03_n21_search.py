#!/usr/bin/env python3
"""p94-w2: factor n21 (K21 rank7 n21 D7721) structural exhaustive + deep SA/ILS/beam/evolution.

Modes:
  struct   exhaustive single-entry edits, column shears, scalings, and exhaustive
           single-column replacements for the low-count feasible columns
           (cols with solver94 feasible-list size <= 2100).
  sample   random fresh-seed sampling from the large feasible-column lists.
  sa | ils | beam | evolution   fresh-seed multiple workers, budget seconds.
Fresh seeds 94xxxx.
"""
from __future__ import annotations
import json, sys, time, itertools, math, pickle
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib94 as M
import lib91 as L
import codes94 as C
import solver94 as S

OUT = HERE.parent / "outputs"
BASE_F = 0.9468978101679006     # float C trie baseline n21
BASE_DEC_PREFIX = "0.946897810168119208484079903856647386892399686778280027321620223752462405520897"


def mask_int(v, C7, ALLB):
    p = S.hit_mask(v, C7)
    return int.from_bytes(np.packbits(p, bitorder="little").tobytes(), "little") | 1


def baseline_masks(K0, C7, ALLB):
    masks = [mask_int(K0[:, j], C7, ALLB) for j in range(K0.shape[1])]
    return masks


def feasible_all(K0):
    """All per-column feasible canonical replacement vectors (large lists included)."""
    return C.feasible_lists(K0)


def task_batch_worker(args):
    """Evaluate a batch of single-column-replacement tasks (tag,j,v,need_mask)."""
    wid, tasks = args
    K0 = M.K21
    n = 21
    ev = C.Eval21(cache=8)
    R0 = ev.eval_K(K0)["R_phi"]
    C7 = C.allvec(7)
    ALLB = (1 << len(C7)) - 1
    base_masks = baseline_masks(K0, C7, ALLB)
    others = []
    for j in range(n):
        o = 1
        for k in range(n):
            if k != j:
                o |= base_masks[k]
        others.append(o)
    res = {"wid": wid, "evals": 0, "proposals": len(tasks), "valid_hit": 0,
           "rank_ok": 0, "ties": 0, "lower": [],
           "best": {"R": R0, "K": K0.tolist(), "tag": "baseline"}}
    best = res["best"]
    for (tag, j, v, need_mask) in tasks:
        K = K0.copy()
        K[:, j] = np.asarray(v, dtype=np.int64) % 7
        if need_mask:
            m = mask_int(K[:, j], C7, ALLB)
            if (others[j] | m) != ALLB:
                continue
            res["valid_hit"] += 1
        if L.rank_mod7(K) != 7:
            continue
        res["rank_ok"] += 1
        res["evals"] += 1
        r = ev.eval_K(K)["R_phi"]
        if r < best["R"] - 1e-11:
            best = {"R": r, "K": K.tolist(), "tag": tag, "j": int(j)}
            res["best"] = best
            res["lower"].append({"tag": tag, "j": int(j),
                                 "v": [int(x) for x in (np.asarray(v) % 7)],
                                 "R": r, "K": K.tolist()})
        elif abs(r - R0) <= 1e-11:
            res["ties"] += 1
    return res


def run_tasks(tasks, workers, outname, meta):
    import multiprocessing as mp
    # round robin chunks
    chunks = [[] for _ in range(workers)]
    for i, t in enumerate(tasks):
        chunks[i % workers].append(t)
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(task_batch_worker, [(w, chunks[w]) for w in range(workers)])
    best = min([o["best"] for o in outs] + [{"R": BASE_F, "K": M.K21.tolist(), "tag": "baseline"}],
               key=lambda x: x["R"])
    lower = [x for o in outs for x in o["lower"]]
    res = dict(meta)
    res.update({"workers": workers, "elapsed_s": round(time.time() - t0, 2),
                "proposals": int(sum(o["proposals"] for o in outs)),
                "evals": int(sum(o["evals"] for o in outs)),
                "valid_hit": int(sum(o["valid_hit"] for o in outs)),
                "rank_ok": int(sum(o["rank_ok"] for o in outs)),
                "ties": int(sum(o["ties"] for o in outs)),
                "best": best, "lower": lower, "any_lower": len(lower) > 0})
    (OUT / outname).write_text(json.dumps(res, indent=1))
    print(outname, "proposals", res["proposals"], "evals", res["evals"],
          "best", best["R"], best["tag"], "lower", len(lower),
          "ties", res["ties"], "sec", res["elapsed_s"], flush=True)


def build_struct_tasks(fl=None, small_max=2100):
    K0 = M.K21
    tasks = []
    # single-entry edits
    for i in range(7):
        for j in range(21):
            for d in range(1, 7):
                v = K0[:, j].copy()
                v[i] = (v[i] + d) % 7
                tasks.append(("entry1", j, [int(x) for x in v], True))
    # shears
    for i in range(21):
        for j in range(21):
            if i == j:
                continue
            for a in range(1, 7):
                v = (K0[:, j] + a * K0[:, i]) % 7
                tasks.append(("shear", j, [int(x) for x in v], True))
    # scalings
    for j in range(21):
        for a in range(2, 7):
            v = (a * K0[:, j]) % 7
            tasks.append(("scale", j, [int(x) for x in v], True))
    # exhaustive single-column replacements on small feasible columns
    if fl is None:
        fl = C.feasible_lists(K0)
    ex_cols = []
    for j in range(21):
        V, info = fl[j]
        if len(V) <= small_max:
            ex_cols.append((j, len(V)))
            for v in V:
                tasks.append(("singlecol", j, [int(x) for x in v], False))
    return tasks, ex_cols


def run_struct(workers):
    t0 = time.time()
    fl = C.feasible_lists(M.K21)
    tasks, ex_cols = build_struct_tasks(fl=fl)
    meta = {"mode": "n21 exhaustive single-entry, shears, scalings + exhaustive single-col low-count columns",
            "seeds": "deterministic 940301", "exhaustive_cols": ex_cols,
            "feasible_sizes": [int(len(fl[j][0])) for j in range(21)]}
    run_tasks(tasks, workers, "03_n21_struct.json", meta)
    print("struct total wall", round(time.time() - t0, 2), flush=True)


def run_sample(workers, per_col, seedbase):
    rng = np.random.default_rng(seedbase)
    fl = C.feasible_lists(M.K21)
    tasks = []
    for j in range(21):
        V, info = fl[j]
        if len(V) <= 2100:
            continue
        idx = rng.choice(len(V), size=min(per_col, len(V)), replace=False)
        for k in idx.tolist():
            tasks.append(("singlecol_sampled", j, [int(x) for x in V[k]], False))
    meta = {"mode": "n21 fresh-seed uniform sampling from large feasible single-col sets",
            "seed": seedbase, "per_col": per_col,
            "feasible_sizes": [int(len(fl[j][0])) for j in range(21)]}
    run_tasks(tasks, workers, "03_n21_sampled_%d.json" % seedbase, meta)


# ------------------------- deep search workers -----------------------------
def _mk_vlists(fl):
    return [np.asarray(fl[j][0], dtype=np.int64) for j in range(21)]


def _search_worker(args):
    wid, seed, budget, strategy = args
    rng = np.random.default_rng(seed)
    K0 = M.K21
    ev = C.Eval21(cache=8)
    R0 = ev.eval_K(K0)["R_phi"]
    fl = C.feasible_lists(K0)
    Vlists = _mk_vlists(fl)
    sizes = [len(v) for v in Vlists]
    C7 = C.allvec(7)
    ALLB = (1 << len(C7)) - 1
    mask_cache = {}

    def get_mask(v):
        vb = np.ascontiguousarray(np.asarray(v, dtype=np.int64) % 7).tobytes()
        m = mask_cache.get(vb)
        if m is None:
            m = mask_int(v, C7, ALLB)
            if len(mask_cache) < 20000:
                mask_cache[vb] = m
        return m

    def masks_of(K):
        return [get_mask(K[:, j]) for j in range(21)]

    stats = {"evals": 0, "accepted": 0, "proposals": 0, "hit_reject": 0,
             "rank_reject": 0, "restarts": 0, "ties": 0, "below": 0,
             "moves": {k: 0 for k in ("col1", "entry1", "entry2", "shear", "multi2",
                                        "swap", "arbitrary", "crossover")}}
    t0 = time.time()
    best = {"R": R0, "K": K0.tolist(), "tag": "baseline"}

    def evalK(K):
        stats["evals"] += 1
        return ev.eval_K(K)["R_phi"]

    def hit_ok(cur_masks, cols, newvecs):
        changed = set(cols)
        cov = 1
        for k in range(21):
            if k not in changed:
                cov |= cur_masks[k]
        for v in newvecs:
            cov |= get_mask(v)
        return cov == ALLB

    def propose(K):
        t = rng.random()
        if t < 0.40:
            j = int(rng.integers(21))
            v = Vlists[j][int(rng.integers(sizes[j]))]
            stats["moves"]["col1"] += 1
            return [(j, v)]
        if t < 0.54:
            i = int(rng.integers(7)); j = int(rng.integers(21))
            d = int(rng.integers(1, 7))
            v = K[:, j].copy(); v[i] = (v[i] + d) % 7
            stats["moves"]["entry1"] += 1
            return [(j, v)]
        if t < 0.66:
            j = int(rng.integers(21))
            v = K[:, j].copy()
            for _ in range(2):
                i = int(rng.integers(7)); d = int(rng.integers(1, 7))
                v[i] = (v[i] + d) % 7
            stats["moves"]["entry2"] += 1
            return [(j, v)]
        if t < 0.76:
            i, j = rng.choice(21, size=2, replace=False)
            a = int(rng.integers(1, 7))
            v = (K[:, j] + a * K[:, i]) % 7
            stats["moves"]["shear"] += 1
            return [(int(j), v)]
        if t < 0.86:
            j1, j2 = rng.choice(21, size=2, replace=False)
            j1, j2 = int(j1), int(j2)
            v1 = Vlists[j1][int(rng.integers(sizes[j1]))]
            v2 = Vlists[j2][int(rng.integers(sizes[j2]))]
            stats["moves"]["multi2"] += 1
            return [(j1, v1), (j2, v2)]
        if t < 0.93:
            a, b = rng.choice(21, size=2, replace=False)
            a, b = int(a), int(b)
            stats["moves"]["swap"] += 1
            return [("swap", a, b)]
        if t < 0.985:
            j = int(rng.integers(21))
            v = rng.integers(0, 7, size=7, dtype=np.int64)
            stats["moves"]["arbitrary"] += 1
            return [(j, v)]
        # column-wise crossover between cur and bestK
        if best["K"] is not None and rng.random() < 0.7:
            B = np.asarray(best["K"], dtype=np.int64)
            msk = rng.random(21) < 0.5
            stats["moves"]["crossover"] += 1
            return [("repl", int(j), B[:, j].copy()) for j in range(21) if msk[j]]
        j = int(rng.integers(21))
        v = Vlists[j][int(rng.integers(sizes[j]))]
        stats["moves"]["col1"] += 1
        return [(j, v)]

    cur = K0.copy(); curR = R0
    cur_masks = masks_of(cur)
    bestK = cur.copy(); bestR = curR
    pop = [(R0, cur.copy())]
    last_restart = time.time()
    T0 = 0.05
    it = 0
    while time.time() - t0 < budget:
        it += 1
        if strategy in ("beam", "evolution") and pop:
            # population is maintained best-first; mostly sample better half
            if strategy == "beam" or rng.random() < 0.3:
                baseK = pop[int(rng.integers(min(10, len(pop))))][1]
                if not np.array_equal(baseK, cur):
                    cur = baseK.copy(); curR = evalK(cur); cur_masks = masks_of(cur)
        move = propose(cur)
        stats["proposals"] += 1
        if move and move[0] == "swap":
            _, a, b = move
            K2 = cur.copy(); K2[:, [a, b]] = K2[:, [b, a]]
            if L.rank_mod7(K2) != 7:
                stats["rank_reject"] += 1
                continue
            m2 = list(cur_masks); m2[a], m2[b] = m2[b], m2[a]
            need_masks = False
        else:
            if move and move[0] == "repl":
                cols = [x[1] for x in move]
                newvecs = [x[2] for x in move]
            else:
                cols = [x[0] for x in move]
                newvecs = [x[1] for x in move]
            K2 = cur.copy()
            for j, v in zip(cols, newvecs):
                K2[:, j] = np.asarray(v, dtype=np.int64) % 7
            if not hit_ok(cur_masks, cols, newvecs):
                stats["hit_reject"] += 1
                continue
            if L.rank_mod7(K2) != 7:
                stats["rank_reject"] += 1
                continue
            m2 = list(cur_masks)
            for j, v in zip(cols, newvecs):
                m2[j] = get_mask(v)
            need_masks = True
        r = evalK(K2)
        if r < bestR - 1e-11:
            bestR = r; bestK = K2.copy(); stats["below"] += 1
            best = {"R": r, "K": K2.tolist(), "tag": strategy, "it": it,
                    "seed": seed, "wid": wid}
        if abs(r - R0) <= 1e-11:
            stats["ties"] += 1
        if strategy == "ils":
            if r <= curR + 1e-12:
                cur = K2; curR = r; cur_masks = m2; stats["accepted"] += 1
        elif strategy == "beam":
            pop.append((r, K2.copy()))
            pop = sorted(pop, key=lambda x: x[0])[:24]
            if r <= curR + 1e-12:
                cur = K2; curR = r; cur_masks = m2; stats["accepted"] += 1
        elif strategy == "evolution":
            pop.append((r, K2.copy()))
            pop = sorted(pop, key=lambda x: x[0])[:24]
            if r <= curR + 1e-12:
                cur = K2; curR = r; cur_masks = m2; stats["accepted"] += 1
            elif rng.random() < 0.04:
                cur = K2; curR = r; cur_masks = m2
        else:  # sa
            if r <= curR + 1e-12:
                if r < curR - 1e-12 or rng.random() < 0.2:
                    cur = K2; curR = r; cur_masks = m2; stats["accepted"] += 1
            else:
                T = T0 * max(0.03, 1.0 - (time.time() - t0) / budget)
                if rng.random() < math.exp(-(r - curR) / T):
                    cur = K2; curR = r; cur_masks = m2; stats["accepted"] += 1
        if time.time() - last_restart > max(3.0, budget / 12):
            last_restart = time.time()
            stats["restarts"] += 1
            if strategy in ("evolution", "beam") and len(pop) >= 2:
                p1 = pop[int(rng.integers(min(12, len(pop))))][1]
                p2 = pop[int(rng.integers(min(12, len(pop))))][1]
                msk = rng.random(21) < 0.5
                cur = np.where(msk[None, :], p1, p2)
                if np.array_equal(cur, p1):
                    cur = p1.copy(); cur[:, 0] = p2[:, 0]
                cur_masks = masks_of(cur)
                curR = evalK(cur)
            else:
                cur = bestK.copy(); cur_masks = masks_of(cur)
                for _ in range(int(rng.integers(1, 4))):
                    j = int(rng.integers(21))
                    v = Vlists[j][int(rng.integers(sizes[j]))]
                    cur[:, j] = v
                if not L.rank_mod7(cur) == 7:
                    cur = K0.copy()
                cur_masks = masks_of(cur)
                curR = evalK(cur)
    stats["elapsed"] = round(time.time() - t0, 2)
    return {"wid": wid, "seed": seed, "budget": budget, "strategy": strategy,
            "best_R": bestR, "best_K": bestK.tolist(), "best": best,
            "baseline_R": R0, "stats": stats}


def run_search(strategy, workers, budget, seedbase):
    import multiprocessing as mp
    tasks = [(w, seedbase + w, budget, strategy) for w in range(workers)]
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_search_worker, tasks)
    outs = sorted(outs, key=lambda o: o["best_R"])
    res = {"strategy": strategy, "workers": workers, "budget_s": budget,
           "seeds": [seedbase + w for w in range(workers)],
           "total_evals": int(sum(o["stats"]["evals"] for o in outs)),
           "proposals": int(sum(o["stats"]["proposals"] for o in outs)),
           "any_below": any(o["best_R"] < o["baseline_R"] - 1e-11 for o in outs),
           "best_overall": outs[0]["best"], "baseline_R": outs[0]["baseline_R"],
           "results": outs, "elapsed_s": round(time.time() - t0, 2)}
    (OUT / ("03_n21_%s_%d.json" % (strategy, seedbase))).write_text(json.dumps(res, indent=1))
    print("n21", strategy, "workers", workers, "evals", res["total_evals"],
          "best", outs[0]["best_R"], "baseline", res["baseline_R"],
          "any_below", res["any_below"], "sec", res["elapsed_s"], flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "struct"
    if mode == "struct":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        run_struct(workers)
    elif mode == "sample":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        per_col = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
        seedbase = int(sys.argv[4]) if len(sys.argv) > 4 else 940401
        run_sample(workers, per_col, seedbase)
    elif mode in ("sa", "ils", "beam", "evolution"):
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        budget = float(sys.argv[3]) if len(sys.argv) > 3 else 60
        seedbase = int(sys.argv[4]) if len(sys.argv) > 4 else 940501
        run_search(mode, workers, budget, seedbase)
