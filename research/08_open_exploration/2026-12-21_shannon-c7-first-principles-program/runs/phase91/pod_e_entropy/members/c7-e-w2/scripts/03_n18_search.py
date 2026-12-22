#!/usr/bin/env python3
"""p91-w2: deep fresh random-gauge structural search on the n18 D2069 factor
(K18, rank6, n18, hitting 117648, R_phi .8201487036600281658...).

Modes: pairs (random 2-column feasible replacements from baseline),
sa (simulated annealing / ILS over single+pair+triple feasible column
replacements), both exact hitting (117648 word mask scan) and exact D via
n18 MITM (3^9 halves).  Any n18 R_phi strictly below baseline lowers
n27 = n18 (+) n9 by the same delta (and n48, n57).
"""
from __future__ import annotations
import json, sys, time, os, pickle, heapq
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L

OUT = HERE.parent / "outputs"
ENV = None
BASE_R18 = None


def setup_env():
    global ENV, BASE_R18
    if ENV is not None:
        return
    idx = np.arange(1, 7 ** 6, dtype=np.int64)
    C = np.empty((len(idx), 6), dtype=np.int32)
    for i in range(6):
        C[:, i] = ((idx // 7 ** i) % 7).astype(np.int32)
    K0 = L.K18.copy()
    ALL = (1 << len(C)) - 1
    REPS = np.load(str(OUT / "_reps6.npy")).astype(np.int32)
    D0, wt0, _ = L.D_rref(K0)
    BASE_R18 = float(L.trie_stats(D0, wt0)["R_phi"])
    ENV = {"C": C, "ALL": ALL, "REPS": REPS, "K0": K0,
           "Cf": C.astype(np.float32), "mask_cache": {}}
    ENV["ms0"] = [mask_vec(K0[:, j]) for j in range(18)]
    ENV["lists0"] = [feasible_list(ENV["ms0"], j) for j in range(18)]


def mask_vec(v):
    E = ENV
    v = np.asarray(v, dtype=np.int32)
    key = v.tobytes()
    mc = E["mask_cache"]
    if key in mc:
        return mc[key]
    vals = (E["C"] @ v) % 7
    hit = ((vals == 3) | (vals == 4)).astype(np.uint8)
    m = int.from_bytes(np.packbits(hit, bitorder="little").tobytes(), "little")
    if len(mc) < 60000:
        mc[key] = m
    return m


def Uvecs_from_mask(U):
    E = ENV
    nb = (len(E["C"]) + 7) // 8
    bits = np.unpackbits(np.frombuffer(int(U).to_bytes(nb, "little"), dtype=np.uint8),
                         bitorder="little")[:len(E["C"])]
    return E["C"][bits.astype(bool)]


def feasible_list(ms, j, ms_extra=None):
    """All reps (mod +-) covering U_j = words uncovered by all columns but j.
    If ms_extra (list length 18) supplied it is used instead of ms for others."""
    E = ENV
    o = 0
    src = ms if ms_extra is None else ms_extra
    for k in range(18):
        if k != j:
            o |= src[k]
    U = E["ALL"] & ~o
    if U == 0:
        return np.arange(len(E["REPS"]), dtype=np.int32)
    Us = Uvecs_from_mask(U)
    vals = (E["REPS"] @ Us.T) % 7
    ok = ((vals == 3) | (vals == 4)).all(axis=1)
    return np.nonzero(ok)[0].astype(np.int32)


def U_pair(j, k, ms=None):
    E = ENV
    src = ENV["ms0"] if ms is None else ms
    o = 0
    for i in range(18):
        if i != j and i != k:
            o |= src[i]
    return E["ALL"] & ~o


def evaluate(Kp, check_hit_masks=None, do_hit=True):
    """Return dict with hitting bad, rank, D, R_phi, R2,..."""
    E = ENV
    if do_hit:
        # exact scan over all 117648 nonzero c in F7^6 (float32 BLAS is exact here)
        prod = E["Cf"] @ Kp.astype(np.float32)
        pi = np.rint(prod).astype(np.int16) % 7
        hit = ((pi == 3) | (pi == 4)).any(axis=1)
        bad = int((~hit).sum())
    else:
        bad = 0
    if L.rank_mod7(Kp) < 6:
        return {"bad": bad, "rank": int(L.rank_mod7(Kp)), "valid": False}
    D, wt = L.D_mitm(Kp)
    st = L.trie_stats(D, wt)
    return {"bad": bad, "rank": 6, "valid": (bad == 0), "D": int(len(D)),
            "R_phi": float(st["R_phi"]), "R2": float(st["R2"]),
            "R_J": float(st["R_J"]), "R_full": float(st["R_full"])}


# ---------------------------------------------------------------------------
def run_pairs(worker_id, seed, budget, result_path):
    setup_env()
    E = ENV
    rng = np.random.default_rng(seed)
    K0 = E["K0"]
    bref = BASE_R18
    t0 = time.time()
    stats = {"proposals": 0, "valid_hit": 0, "evals": 0, "below": 0, "ties": 0,
             "near": 0, "best_R": bref, "best_K": K0.tolist(), "best_D": 2069,
             "stats": [], "top": []}
    top = []
    # weight pairs by product of baseline feasible list sizes (log weights better)
    pairs = [(j, k) for j in range(18) for k in range(j + 1, 18)]
    wts = np.array([len(E["lists0"][j]) * len(E["lists0"][k]) for j, k in pairs], dtype=np.float64)
    wts = wts / wts.sum()
    while time.time() - t0 < budget:
        # batch of proposals
        for _ in range(20):
            pi = int(rng.choice(len(pairs), p=wts))
            j, k = pairs[pi]
            stats["proposals"] += 1
            lj, lk = E["lists0"][j], E["lists0"][k]
            vj = E["REPS"][int(lj[rng.integers(len(lj))])]
            vk = E["REPS"][int(lk[rng.integers(len(lk))])]
            # exact coverage check using masks
            ms = E["ms0"].copy()
            ms[j] = mask_vec(vj)
            ms[k] = mask_vec(vk)
            o = 0
            for m in ms:
                o |= m
            if o != E["ALL"]:
                continue
            stats["valid_hit"] += 1
            Kp = K0.copy()
            Kp[:, j] = vj
            Kp[:, k] = vk
            r = evaluate(Kp, do_hit=False)
            stats["evals"] += 1
            if not r["valid"] or r.get("rank") != 6:
                continue
            if r["R_phi"] < bref - 1e-12:
                stats["below"] += 1
            elif abs(r["R_phi"] - bref) <= 1e-12:
                stats["ties"] += 1
            if r["R_phi"] < bref + 0.005:
                stats["near"] += 1
            rec = {"R_phi": r["R_phi"], "R2": r["R2"], "D": r["D"], "j": int(j), "k": int(k),
                   "vj": vj.tolist(), "vk": vk.tolist()}
            if len(top) < 30:
                heapq.heappush(top, (r["R_phi"], json.dumps(rec)))
            elif r["R_phi"] < top[0][0]:
                heapq.heapreplace(top, (r["R_phi"], json.dumps(rec)))
            if r["R_phi"] < stats["best_R"] - 1e-13:
                stats["best_R"] = r["R_phi"]
                stats["best_K"] = Kp.tolist()
                stats["best_D"] = r["D"]
        if time.time() - t0 > budget:
            break
    stats["top"] = [json.loads(x[1]) for x in sorted(top)]
    stats["elapsed"] = round(time.time() - t0, 2)
    stats["seed"] = seed
    stats["worker"] = worker_id
    stats["mode"] = "pairs"
    with open(result_path, "w") as f:
        json.dump(stats, f, indent=1)
    return stats


def run_sa(worker_id, seed, budget, result_path):
    setup_env()
    E = ENV
    rng = np.random.default_rng(seed)
    K0 = E["K0"]
    bref = BASE_R18
    t0 = time.time()
    stats = {"proposals": 0, "rank_cache": {}, "evals": 0, "accepted": 0, "below": 0,
             "ties": 0, "near": 0, "best_R": bref, "best_K": K0.tolist(),
             "best_D": 2069, "top": [], "restarts": 0}
    top = []
    best_global = {"R": bref, "K": K0.copy(), "D": 2069, "ms": list(E["ms0"])}

    def push_top(r, Kp):
        rec = {"R_phi": r["R_phi"], "R2": r.get("R2", 0.0), "D": r.get("D", 0), "K": Kp.tolist()}
        if len(top) < 40:
            heapq.heappush(top, (r["R_phi"], json.dumps(rec)))
        elif r["R_phi"] < top[0][0]:
            heapq.heapreplace(top, (r["R_phi"], json.dumps(rec)))

    while time.time() - t0 < budget:
        if time.time() - t0 < budget / 3:
            # start from baseline each restart (gauge-equivalent restarts)
            K = K0.copy()
            ms = list(E["ms0"])
            R = bref
            cur_r = {"R_phi": bref, "R2": 0.0, "D": 2069}
        else:
            K = K0.copy()
            ms = list(E["ms0"])
            R = bref
            cur_r = {"R_phi": bref, "R2": 0.0, "D": 2069}
        stats["restarts"] += 1
        T0 = 0.004 + 0.004 * rng.random()
        step = 0
        steps_this = 500
        while step < steps_this and time.time() - t0 < budget:
            step += 1
            T = T0 * (1.0 - step / steps_this) + 1e-6
            mv = rng.random()
            if mv < 0.55:
                j = int(rng.integers(18))
                fl = feasible_list(ms, j)
                if len(fl) == 0:
                    continue
                v = E["REPS"][int(fl[rng.integers(len(fl))])]
                old_j = K[:, j].copy()
                nms = ms.copy()
                nms[j] = mask_vec(v)
                o = 0
                for m in nms:
                    o |= m
                stats["proposals"] += 1
                if o != E["ALL"]:
                    continue
                Kp = K.copy(); Kp[:, j] = v
                r = evaluate(Kp, do_hit=False)
                stats["evals"] += 1
                if r.get("rank") != 6:
                    continue
                dR = r["R_phi"] - R
                if dR <= 0 or rng.random() < np.exp(-dR / T):
                    K, ms, R = Kp, nms, r["R_phi"]
                    cur_r = r
                    stats["accepted"] += 1
            elif mv < 0.95:
                j, k = (int(x) for x in rng.choice(18, size=2, replace=False))
                # feasible pair construct relative to current state
                Ujk = U_pair(j, k, ms)
                if Ujk == 0:
                    continue
                # pick vj from single feasible list (current state)
                fl = feasible_list(ms, j)
                if len(fl) == 0:
                    continue
                vj = E["REPS"][int(fl[rng.integers(len(fl))])]
                mj = mask_vec(vj)
                Rrem = Ujk & ~mj
                stats["proposals"] += 1
                if Rrem == 0:
                    Rvecs = E["REPS"]
                else:
                    Us = Uvecs_from_mask(Rrem)
                    vals = (E["REPS"] @ Us.T) % 7
                    ok = np.nonzero(((vals == 3) | (vals == 4)).all(axis=1))[0]
                    if len(ok) == 0:
                        continue
                    Rvecs = E["REPS"][ok]
                vk = Rvecs[int(rng.integers(len(Rvecs)))]
                mk = mask_vec(vk)
                nms = ms.copy(); nms[j] = mj; nms[k] = mk
                o = 0
                for m in nms:
                    o |= m
                if o != E["ALL"]:
                    continue
                Kp = K.copy(); Kp[:, j] = vj; Kp[:, k] = vk
                r = evaluate(Kp, do_hit=False)
                stats["evals"] += 1
                if r.get("rank") != 6:
                    continue
                dR = r["R_phi"] - R
                if dR <= 0 or rng.random() < np.exp(-dR / T):
                    K, ms, R = Kp, nms, r["R_phi"]
                    cur_r = r
                    stats["accepted"] += 1
            else:
                # triple random rep replacement, mask check only (no construction)
                js = rng.choice(18, size=3, replace=False)
                Kp = K.copy(); nms = ms.copy()
                for j in js:
                    v = E["REPS"][int(rng.integers(len(E["REPS"])))]
                    Kp[:, int(j)] = v; nms[int(j)] = mask_vec(v)
                o = 0
                for m in nms:
                    o |= m
                stats["proposals"] += 1
                if o != E["ALL"]:
                    continue
                r = evaluate(Kp, do_hit=False)
                stats["evals"] += 1
                if r.get("rank") != 6:
                    continue
                dR = r["R_phi"] - R
                if dR <= 0 or rng.random() < np.exp(-dR / T):
                    K, ms, R = Kp, nms, r["R_phi"]
                    cur_r = r
                    stats["accepted"] += 1
            if R < bref - 1e-12:
                stats["below"] += 0  # count below handled below
            if R < bref + 0.005:
                stats["near"] += 1
            push_top(cur_r, K)
            if R < best_global["R"] - 1e-13:
                best_global = {"R": R, "K": K.copy(), "D": 0}
                stats["best_R"] = R
                stats["best_K"] = K.tolist()
        stats["near"] = stats.get("near", 0)
    stats["top"] = [json.loads(x[1]) for x in sorted(top)]
    stats["best_R"] = best_global["R"]
    stats["best_K"] = best_global["K"].tolist()
    stats["below"] = sum(1 for x in stats["top"] if x["R_phi"] < bref - 1e-12)
    stats["elapsed"] = round(time.time() - t0, 2)
    stats["seed"] = seed
    stats["worker"] = worker_id
    stats["mode"] = "sa"
    with open(result_path, "w") as f:
        json.dump(stats, f, indent=1)
    return stats


def worker_main(args):
    worker_id, mode, seed, budget, result_path = args
    if mode == "pairs":
        return run_pairs(worker_id, seed, budget, result_path)
    elif mode == "sa":
        return run_sa(worker_id, seed, budget, result_path)
    else:
        raise ValueError(mode)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "pairs"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 240.0
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 910101
    tag = sys.argv[5] if len(sys.argv) > 5 else mode
    t0 = time.time()
    setup_env()
    bref = BASE_R18
    print("n18 baseline R_phi", repr(bref), "mode", mode, "workers", nproc, "budget", budget, flush=True)
    tasks = []
    for w in range(nproc):
        rp = str(OUT / f"03_n18_{tag}_w{w}.json")
        tasks.append((w, mode, seed0 + w, budget, rp))
    with mp.get_context("fork").Pool(nproc) as pool:
        results = pool.map(worker_main, tasks)
    summ = {"mode": mode, "tag": tag, "seed0": seed0, "workers": nproc, "budget": budget,
            "baseline_R18": bref, "total_seconds": round(time.time() - t0, 2),
            "workers_results": results}
    best = min(results, key=lambda r: r["best_R"])
    summ["best_R"] = best["best_R"]
    summ["improved"] = bool(best["best_R"] < bref - 1e-12)
    summ["total_proposals"] = sum(r.get("proposals", 0) for r in results)
    summ["total_evals"] = sum(r.get("evals", 0) for r in results)
    summ["total_valid_hit"] = sum(r.get("valid_hit", 0) for r in results)
    with open(OUT / f"03_n18_{tag}_summary.json", "w") as f:
        json.dump(summ, f, indent=1)
    print("DONE", {k: summ[k] for k in ("best_R", "improved", "total_proposals", "total_evals", "total_seconds")}, flush=True)
