#!/usr/bin/env python3
"""p93-w2: deep fresh-seed random-gauge SA/ILS on the n18 D2069 factor.

State: rank-6 K in F7^{6x18}, hitting (all 117648 nonzero words hit).
Maintains exact per-word hit matrix H (117648 x 18), hit counts, and hit
bitmasks.  Moves (all hitting-preserving by exact constraint construction):
  * single-column replacement: sample v covering U_j (words exclusively hit
    by column j); exact solver18.feasible over F7^6;
  * feasible pair replacement: U_jk = words whose hitters are subset of
    {j,k}; sample v_j covering U_j (exclusive j), then v_k covering the
    remainder R of U_jk; if R empty, v_k is FREE (arbitrary random vector);
  * feasible triple replacement: sequential cover of U_jkl.
Random-gauge ILS restarts: apply a random GL(6,7) row operation to best K
(hitting/D/R_phi invariant, but changes the reachable multi-column
neighbourhood), rebuild state, reheat.
Fresh seeds 930101+ (phase93 only).  Writes outputs/03_sa_<tag>_w*.json and
summary.
"""
from __future__ import annotations
import json, sys, time, heapq
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import fast18 as F
import solver18 as S

OUT = HERE.parent / "outputs"
G = {}


def build_globals():
    if "C6" in G:
        return
    idx = np.arange(1, 7 ** 6, dtype=np.int64)
    C6 = np.empty((len(idx), 6), dtype=np.uint8)
    for i in range(6):
        C6[:, i] = ((idx // 7 ** i) % 7).astype(np.uint8)
    # tables T[i][a] = (C6[:,i]*a) % 7  (uint8)
    T = []
    for i in range(6):
        ti = np.empty((7, len(C6)), dtype=np.uint8)
        for a in range(7):
            ti[a] = (C6[:, i].astype(np.uint16) * a % 7).astype(np.uint8)
        T.append(ti)
    G["C6"] = C6
    G["T"] = T
    # canonical all vectors F7^6 mod +- (including zero)
    allv = np.array([[x // 7 ** i % 7 for i in range(6)] for x in range(7 ** 6)],
                    dtype=np.int64)
    G["CANON_ALL"] = S.canon_vecs(allv)


def hit_tab(v):
    v = np.asarray(v, dtype=np.int64) % 7
    T = G["T"]
    acc = T[0][int(v[0])].copy()
    for i in range(1, 6):
        a = int(v[i])
        if a:
            acc += T[i][a]
    acc = np.remainder(acc, 7)
    return ((acc == 3) | (acc == 4)).astype(np.uint8)


class State:
    def __init__(self, K):
        self.K = np.array(K, dtype=np.int32) % 7
        m = len(G["C6"])
        self.H = np.empty((m, 18), dtype=np.uint8)
        for j in range(18):
            self.H[:, j] = hit_tab(self.K[:, j])
        self.counts = self.H.sum(axis=1, dtype=np.int16)
        self.hitbits = np.zeros(m, dtype=np.uint32)
        for j in range(18):
            self.hitbits |= (self.H[:, j].astype(np.uint32) << np.uint32(j))

    def set_cols(self, cols, vals):
        for j, v in zip(cols, vals):
            v = np.asarray(v, dtype=np.int32) % 7
            newh = hit_tab(v)
            old = self.H[:, j]
            self.counts += newh.astype(np.int16) - old.astype(np.int16)
            self.hitbits ^= ((old ^ newh).astype(np.uint32) << np.uint32(j))
            self.H[:, j] = newh
            self.K[:, j] = v

    def valid(self):
        return bool(self.counts.min() > 0)


def canon_single(v):
    return tuple(S.canon_vecs(np.asarray(v, dtype=np.int64).reshape(1, -1))[0].tolist())


def rand_vec(rng):
    ca = G["CANON_ALL"]
    x = ca[int(rng.integers(len(ca)))]
    return x.astype(np.int32)


def propose_single(st, rng, j):
    uidx = np.flatnonzero((st.counts == 1) & (st.H[:, j] != 0))
    U = G["C6"][uidx].astype(np.int32)
    if len(U) == 0:
        v = rand_vec(rng)
    else:
        Vc, info = S.feasible(U, rng=rng, max_sample=1)
        if len(Vc) == 0:
            return None
        v = Vc[0].astype(np.int32)
    if canon_single(v) == canon_single(st.K[:, j]):
        return None
    return [(j, v)]


def propose_pair(st, rng, j, k):
    allow = np.uint32((1 << j) | (1 << k))
    uidx = np.flatnonzero((st.hitbits & ~allow) == 0)
    Ujk = G["C6"][uidx].astype(np.int32)
    # v_j from feasible exclusive-j set
    uj_idx = np.flatnonzero((st.counts == 1) & (st.H[:, j] != 0))
    Uj = G["C6"][uj_idx].astype(np.int32)
    if len(Uj) == 0:
        vj = rand_vec(rng)
    else:
        Vc, info = S.feasible(Uj, rng=rng, max_sample=1)
        if len(Vc) == 0:
            return None
        vj = Vc[0].astype(np.int32)
    # words in Ujk not covered by vj
    if len(Ujk):
        vals = (Ujk.astype(np.int32) @ vj.astype(np.int32)) % 7
        hitj = (vals == 3) | (vals == 4)
        R = Ujk[~hitj]
    else:
        R = Ujk
    if len(R) == 0:
        vk = rand_vec(rng)
    else:
        Vc, info = S.feasible(R, rng=rng, max_sample=1)
        if len(Vc) == 0:
            return None
        vk = Vc[0].astype(np.int32)
    return [(j, vj), (k, vk)]


def propose_triple(st, rng, j, k, l):
    allow = np.uint32((1 << j) | (1 << k) | (1 << l))
    uidx = np.flatnonzero((st.hitbits & ~allow) == 0)
    R = G["C6"][uidx].astype(np.int32)
    moves = []
    for t, col in enumerate((j, k, l)):
        if len(R) == 0:
            v = rand_vec(rng)
        elif t == 0:
            # first column: cover its exclusive words (subset of R)
            ui = np.flatnonzero((st.counts == 1) & (st.H[:, col] != 0))
            Ucol = G["C6"][ui].astype(np.int32)
            Vc, info = S.feasible(Ucol if len(Ucol) else R, rng=rng, max_sample=1)
            if len(Vc) == 0:
                return None
            v = Vc[0].astype(np.int32)
        else:
            Vc, info = S.feasible(R, rng=rng, max_sample=1)
            if len(Vc) == 0:
                return None
            v = Vc[0].astype(np.int32)
        moves.append((col, v))
        if len(R):
            vals = (R.astype(np.int32) @ v.astype(np.int32)) % 7
            hit = (vals == 3) | (vals == 4)
            R = R[~hit]
    if len(R):
        return None
    return moves


def random_gauge(rng, r=6):
    A = np.eye(r, dtype=np.int64)
    for _ in range(30):
        i, j = rng.choice(r, size=2, replace=False)
        A[i] = (A[i] + int(rng.integers(1, 7)) * A[j]) % 7
        if rng.random() < 0.3:
            A[i] = (A[i] * int(rng.integers(1, 7))) % 7
        if rng.random() < 0.2:
            A[[i, j]] = A[[j, i]]
    return A


def worker(args):
    wid, seed, budget, tag, rpath, cfg = args
    build_globals()
    E = F.Fast18C()
    rng = np.random.default_rng(seed)
    t0 = time.time()
    K0 = L.K18.copy()
    base = float(E.eval_K(K0)["R_phi"])
    bref = base
    best = {"R": base, "K": K0.tolist(), "D": 2069}
    top = []
    stats = {"evals": 0, "accepted": 0, "restarts": 0, "proposals": 0,
             "invalid": 0, "below": 0, "ties": 0, "near": 0,
             "moves_single": 0, "moves_pair": 0, "moves_triple": 0,
             "free_cols": 0}
    w_single = cfg.get("w_single", 0.45)
    w_pair = cfg.get("w_pair", 0.40)
    T0 = cfg.get("T0", 0.02)
    Tend = cfg.get("Tend", 0.0004)
    steps_cycle = cfg.get("steps_cycle", 700)
    seedK = K0.copy()
    last_ckpt = time.time()
    cyc = 0
    while time.time() - t0 < budget:
        cyc += 1
        stats["restarts"] += 1
        # restart from global best (60%) or baseline (30%) or random good (10%)
        u = rng.random()
        if u < 0.6:
            Kst = np.array(best["K"], dtype=np.int64)
        elif u < 0.9:
            Kst = K0.copy()
        else:
            # random code of rank 6, not necessarily hitting: skip -> baseline
            Kst = K0.copy()
        # random gauge with probability gauge_prob (default 0 = fixed gauge)
        if rng.random() < cfg.get("gauge_prob", 0.0):
            A = random_gauge(rng)
            Kst = (A @ Kst) % 7
        st = State(Kst)
        if not st.valid():
            continue
        Rcur = float(E.eval_K(st.K)["R_phi"])
        for step in range(steps_cycle):
            if time.time() - t0 >= budget:
                break
            frac = step / max(1, steps_cycle - 1)
            T = T0 * (Tend / T0) ** frac
            mv = rng.random()
            if mv < w_single:
                j = int(rng.integers(18))
                moves = propose_single(st, rng, j)
                kind = "single"
            elif mv < w_single + w_pair:
                j, k = (int(x) for x in rng.choice(18, size=2, replace=False))
                moves = propose_pair(st, rng, j, k)
                kind = "pair"
            else:
                j, k, l = (int(x) for x in rng.choice(18, size=3, replace=False))
                moves = propose_triple(st, rng, j, k, l)
                kind = "triple"
            if moves is None:
                continue
            cols = [m[0] for m in moves]
            vals = [m[1] for m in moves]
            stats["proposals"] += 1
            Kp = st.K.copy()
            for c, v in zip(cols, vals):
                Kp[:, c] = v % 7
            r = E.eval_K(Kp)
            stats["evals"] += 1
            if kind == "pair" and len(vals) == 2:
                pass
            Rp = float(r["R_phi"])
            dR = Rp - Rcur
            accept = (dR <= 0) or (rng.random() < np.exp(-dR / max(T, 1e-12)))
            if accept:
                stats["accepted"] += 1
                stats["moves_" + kind] += 1
                st.set_cols(cols, vals)
                if not st.valid():
                    stats["invalid"] += 1
                    # should not happen; revert
                    st = State(Kp)
                Rcur = Rp
                if Rp < bref - 1e-11:
                    stats["below"] += 1
                    bref = Rp
                rec = (Rp, Kp.tolist())
                if len(top) < 40:
                    heapq.heappush(top, (Rp, json.dumps(rec)))
                elif Rp < top[-1][0]:
                    heapq.heapreplace(top, (Rp, json.dumps(rec)))
                if Rp < best["R"] - 1e-12:
                    best = {"R": Rp, "K": Kp.tolist(), "D": int(r["D_size"]),
                            "R2": float(r["R2"]), "seed": int(seed),
                            "step": int(step), "cycle": int(cyc), "kind": kind}
                    stats["best_R"] = Rp
            if Rp < base + 0.004:
                stats["near"] += 1
            if abs(Rp - base) <= 1e-11:
                stats["ties"] += 1
            if time.time() - last_ckpt > 8:
                last_ckpt = time.time()
                ck = {"worker": wid, "seed": seed, "tag": tag, "elapsed": round(time.time() - t0, 1),
                      "budget": budget, "best": best, "evals": stats["evals"],
                      "accepted": stats["accepted"], "restarts": stats["restarts"],
                      "below": stats["below"], "ties": stats["ties"],
                      "Rcur": Rcur, "cycle": cyc, "step": step,
                      "base_R": base, "done": False}
                with open(rpath, "w") as f:
                    json.dump(ck, f)
    stats["best_R"] = best["R"]
    stats["elapsed"] = round(time.time() - t0, 2)
    stats["seed"] = seed
    stats["worker"] = wid
    stats["tag"] = tag
    stats["base_R"] = base
    stats["best"] = best
    stats["top"] = [json.loads(x[1]) for x in sorted(top)]
    stats["done"] = True
    stats["cfg"] = cfg
    with open(rpath, "w") as f:
        json.dump(stats, f, indent=1)
    return {"worker": wid, "seed": seed, "evals": stats["evals"],
            "accepted": stats["accepted"], "restarts": stats["restarts"],
            "below": stats["below"], "ties": stats["ties"], "best_R": best["R"],
            "best_D": best.get("D"), "best": best, "elapsed": stats["elapsed"]}


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "sa"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 600.0
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 930101
    cfg = {}
    if len(sys.argv) > 5:
        cfg = json.loads(sys.argv[5])
    build_globals()
    E = F.Fast18C()
    base = float(E.eval_K(L.K18)["R_phi"])
    t0 = time.time()
    print("n18 SA tag", tag, "seed0", seed0, "workers", nproc, "budget", budget,
          "base", repr(base), "cfg", cfg, flush=True)
    tasks = []
    for w in range(nproc):
        rp = str(OUT / f"03_sa_{tag}_w{w}.json")
        tasks.append((w, seed0 + 7 * w, budget, tag, rp, cfg))
    with mp.get_context("fork").Pool(nproc) as pool:
        res = pool.map(worker, tasks)
    summ = {"experiment": "n18 random-gauge SA/ILS deep (fresh phase93 seeds)",
            "tag": tag, "seed0": seed0, "workers": nproc, "budget": budget,
            "cfg": cfg, "base_R": base,
            "total_evals": sum(r["evals"] for r in res),
            "total_accepted": sum(r["accepted"] for r in res),
            "total_restarts": sum(r["restarts"] for r in res),
            "total_below": sum(r["below"] for r in res),
            "total_ties": sum(r["ties"] for r in res),
            "best_R": min(r["best_R"] for r in res),
            "workers_results": [{k: r[k] for k in ("worker", "seed", "evals", "accepted",
                                                   "restarts", "below", "ties", "best_R")}
                                for r in res],
            "best": min(res, key=lambda r: r["best_R"])["best"],
            "seconds": round(time.time() - t0, 2)}
    summ["improved"] = bool(summ["best_R"] < base - 1e-11)
    with open(OUT / f"03_sa_{tag}_summary.json", "w") as f:
        json.dump(summ, f, indent=1)
    print("DONE", {k: summ[k] for k in ("total_evals", "total_accepted", "total_restarts",
                                        "total_below", "total_ties", "best_R", "improved",
                                        "seconds")}, flush=True)


if __name__ == "__main__":
    main()
