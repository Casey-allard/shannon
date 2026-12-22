#!/usr/bin/env python3
"""p91-w2 Phase91 block-mixing / feasible-neighborhood search around K27.

Modes (all candidates retain rank 9 and hit all 40,353,606 nonzero words by
theorems proved in mix91.py, plus optional direct exact hitting scans):
  f1multi : W 3x18 random sparse/dense A-block W-mixing (K'=[[K18,0],[W,K9]])
  f2sample: U 6x9 random sparse/dense B-block U-mixing (K'=[[K18,U],[0,K9]])
  mixA    : feasible n18 single-column replacement u' plus random W on that
            column (exact feasible single-column n27 neighborhood, A side)
  mixB    : feasible n9 single-column replacement b' plus random U on that
            column (exact feasible single-column n27 neighborhood, B side)

Fresh seeds 910701..; all results JSON under outputs/.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import mix91 as M

OUT = HERE.parent / "outputs"
ENV = None


class MixEnv:
    def __init__(self):
        self.B = M.BaseMaps()
        self.D18, self.wt18 = self.B.D18, self.B.wt18
        self.D9, self.wt9 = self.B.D9, self.B.wt9
        self.base = self.B.eval_F1(np.zeros((3, 18), dtype=np.int64))
        self.bref = float(self.base["R_phi"])
        # ---- n18 reps / feasible lists (exact single-col replacement pools)
        idx = np.arange(1, 7 ** 6, dtype=np.int64)
        C6 = np.empty((len(idx), 6), dtype=np.int32)
        for i in range(6):
            C6[:, i] = ((idx // 7 ** i) % 7).astype(np.int32)
        self.C6 = C6
        self.ALL6 = (1 << len(C6)) - 1
        REPS = []
        for x in range(1, 7 ** 6):
            ds = [(x // 7 ** i) % 7 for i in range(6)]
            if next(d for d in ds if d) <= 3:
                REPS.append(ds)
        self.REPS6 = np.array(REPS, dtype=np.int32)
        self.mc6 = {}

        def mask6(v):
            key = np.asarray(v, dtype=np.int32).tobytes()
            if key in self.mc6:
                return self.mc6[key]
            vals = (C6 @ np.asarray(v, dtype=np.int32)) % 7
            hit = ((vals == 3) | (vals == 4)).astype(np.uint8)
            m = int.from_bytes(np.packbits(hit, bitorder="little").tobytes(), "little")
            self.mc6[key] = m
            return m
        self.mask6 = mask6
        ms6 = [mask6(L.K18[:, j]) for j in range(18)]
        self.lists18 = []
        for j in range(18):
            o = 0
            for k in range(18):
                if k != j:
                    o |= ms6[k]
            U = self.ALL6 & ~o
            nb = (len(C6) + 7) // 8
            bits = np.unpackbits(np.frombuffer(int(U).to_bytes(nb, "little"), dtype=np.uint8),
                                 bitorder="little")[:len(C6)]
            Us = C6[bits.astype(bool)]
            vals = (self.REPS6 @ Us.T) % 7
            ok = ((vals == 3) | (vals == 4)).all(axis=1)
            self.lists18.append(np.nonzero(ok)[0].astype(np.int32))
        self.orig18 = [L.K18[:, j].copy() for j in range(18)]
        # ---- n9 feasible lists via 342-bit masks
        self.REPS3 = np.array([[int(x) for x in M.reps_nonzero_F7(3)]], dtype=np.int64) if False else None
        r3 = []
        for x in M.reps_nonzero_F7(3):
            r3.append([(x // 7 ** i) % 7 for i in range(3)])
        self.REPS3 = np.array(r3, dtype=np.int64)  # 171 reps
        # 342 nonzero c rows (exclude zero)
        idxc = np.arange(1, 343, dtype=np.int64)
        C3 = np.empty((342, 3), dtype=np.int64)
        for i in range(3):
            C3[:, i] = (idxc // 7 ** i) % 7
        self.C3 = C3

        def mask3(v):
            vals = (C3 @ np.asarray(v, dtype=np.int64)) % 7
            m = 0
            for i in range(342):
                if vals[i] in (3, 4):
                    m |= (1 << i)
            return m
        self.mask3 = mask3
        ms3 = [mask3(L.K9[:, j]) for j in range(9)]
        ALL3 = (1 << 342) - 1
        self.lists9 = []
        for j in range(9):
            o = 0
            for k in range(9):
                if k != j:
                    o |= ms3[k]
            U = ALL3 & ~o
            li = []
            for ri, rv in enumerate(self.REPS3):
                m = mask3(rv)
                if (m & U) == U:
                    li.append(ri)
            self.lists9.append(np.array(li, dtype=np.int32))
        self.orig9 = [L.K9[:, j].copy() for j in range(9)]
        self.rng_w = M.reps_nonzero_F7(3)


def init_env():
    global ENV
    if ENV is None:
        ENV = MixEnv()


def rec_min(top, R, rec, cap=30):
    if len(top) < cap:
        top.append((R, json.dumps(rec)))
        top.sort(key=lambda x: x[0])
    elif R < top[-1][0]:
        top[-1] = (R, json.dumps(rec))
        top.sort(key=lambda x: x[0])


def worker(args):
    wid, mode, seed, budget, rpath = args
    init_env()
    E = ENV
    B = E.B
    rng = np.random.default_rng(seed)
    t0 = time.time()
    bref = E.bref
    stats = {"mode": mode, "worker": wid, "seed": seed, "evals": 0,
             "below": 0, "ties": 0, "near": 0, "best_R": bref, "best": None,
             "errors": 0, "elapsed": 0.0}
    top = []
    while time.time() - t0 < budget:
        if mode == "f1multi":
            W = np.zeros((3, 18), dtype=np.int64)
            k = int(rng.integers(2, 7))
            cols = rng.choice(18, size=k, replace=False)
            for j in cols:
                if rng.random() < 0.8:
                    w = np.array([(int(x) // 7 ** i) % 7 for i in range(3) for x in [E.rng_w[int(rng.integers(len(E.rng_w)))]]])
                else:
                    w = rng.integers(0, 7, size=3)
                W[:, int(j)] = w
            r = B.eval_F1(W)
            rec = {"kind": "f1multi", "W": W.tolist(), "D": r["D_size"],
                   "R_phi": r["R_phi"], "R2": r["R2"]}
        elif mode == "f2sample":
            U = np.zeros((6, 9), dtype=np.int64)
            k = int(rng.integers(1, 4))
            cols = rng.choice(9, size=k, replace=False)
            for j in cols:
                if rng.random() < 0.5:
                    r = int(rng.integers(len(E.REPS3)))
                    u = np.array([E.REPS3[r, i] for i in range(3)] + [0, 0, 0], dtype=np.int64)
                    perm = rng.permutation(6)
                    u = u[perm]
                    U[:, int(j)] = u
                else:
                    U[:, int(j)] = rng.integers(0, 7, size=6)
            r, D, wt = B.eval_F2(U)
            rec = {"kind": "f2sample", "U": U.tolist(), "D": r["D_size"],
                   "R_phi": r["R_phi"], "R2": r["R2"]}
        elif mode == "mixA":
            # choose a column weighted by feasible list size, sample a *new* u'
            colweights = np.array([len(x) for x in E.lists18], dtype=np.float64)
            j = int(rng.choice(18, p=colweights / colweights.sum()))
            li = E.lists18[j]
            for _try in range(20):
                u = E.REPS6[int(li[rng.integers(len(li))])]
                if not np.array_equal(u % 7, E.orig18[j] % 7):
                    break
            else:
                continue
            wcode = E.rng_w[int(rng.integers(len(E.rng_w)))]
            w = np.array([(wcode // 7 ** i) % 7 for i in range(3)], dtype=np.int64)
            K18p = L.K18.copy()
            K18p[:, j] = u
            DAp, wtAp = L.D_mitm(K18p)
            W = np.zeros((3, 18), dtype=np.int64)
            W[:, j] = w
            # targets for F1 with modified DA'
            t = (W @ DAp.T.astype(np.int64)) % 7
            keys = L.encode_mod7(t.T)
            # D_F1_keys uses self.D18/wt18; replicate with DA'
            counts = B.counts9[keys].astype(np.int64)
            total = int(counts.sum())
            rowsA = np.repeat(np.arange(len(keys), dtype=np.int64), counts)
            cum = np.cumsum(counts) - counts
            within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
            idx9 = np.repeat(B.starts9[keys], counts) + within
            D = np.empty((total, 27), dtype=np.int8)
            D[:, :18] = DAp[rowsA]
            D[:, 18:] = B.T9_sorted[idx9]
            wt = (wtAp[rowsA].astype(np.int32) + B.wt9_sorted[idx9].astype(np.int32)).astype(np.int16)
            rr = L.trie_stats(D, wt)
            r = rr
            rec = {"kind": "mixA", "j": j, "u": u.tolist(), "w": w.tolist(),
                   "D_A": int(len(DAp)), "D": r["D_size"], "R_phi": r["R_phi"], "R2": r["R2"]}
        elif mode == "mixB":
            colweights = np.array([len(x) for x in E.lists9], dtype=np.float64)
            j = int(rng.choice(9, p=colweights / colweights.sum()))
            li = E.lists9[j]
            for _try in range(20):
                rv = E.REPS3[int(li[rng.integers(len(li))])]
                b = rv.copy()
                if not np.array_equal(b % 7, E.orig9[j] % 7):
                    break
            else:
                continue
            U = np.zeros((6, 9), dtype=np.int64)
            # random nonzero U vector (dense or sparse)
            if rng.random() < 0.5:
                rr = int(rng.integers(len(E.REPS3)))
                u = np.array([E.REPS3[rr, i] for i in range(3)] + [0, 0, 0], dtype=np.int64)
                U[:, j] = u[rng.permutation(6)]
                if not U[:, j].any():
                    continue
            else:
                U[:, j] = rng.integers(0, 7, size=6)
                if not U[:, j].any():
                    continue
            K9p = L.K9.copy()
            K9p[:, j] = b
            DBp, wtBp, _ = L.D_rref(K9p)
            # targets per dB in DB'
            t = (-(U @ DBp.T.astype(np.int64))) % 7
            keys = L.encode_mod7(t.T)
            uniq = {}
            for kk in keys.tolist():
                if kk not in uniq:
                    uniq[kk] = B.L_A_for_target(L.decode_key(np.int64(kk), 6))
            partsA = []
            partsB = []
            wts = []
            for i, kk in enumerate(keys.tolist()):
                A = uniq[kk]
                m = len(A)
                partsA.append(A)
                partsB.append(np.tile(DBp[i], (m, 1)))
                wts.append(np.count_nonzero(A, axis=1).astype(np.int32) + int(wtBp[i]))
            DA = np.concatenate(partsA) if partsA else np.zeros((0, 18), dtype=np.int8)
            DB = np.concatenate(partsB) if partsB else np.zeros((0, 9), dtype=np.int8)
            D = np.empty((len(DA), 27), dtype=np.int8)
            D[:, :18] = DA
            D[:, 18:] = DB
            wt = np.concatenate(wts).astype(np.int16)
            r = L.trie_stats(D, wt)
            rec = {"kind": "mixB", "j": j, "b": b.tolist(), "Ucol": U[:, j].tolist(),
                   "D_B": int(len(DBp)), "D": r["D_size"], "R_phi": r["R_phi"], "R2": r["R2"]}
        else:
            raise ValueError(mode)
        stats["evals"] += 1
        R = float(r["R_phi"])
        rec["R_phi"] = R
        if R < bref - 1e-12:
            stats["below"] += 1
            stats["best_R"] = min(stats["best_R"], R)
            stats["best"] = rec
        elif abs(R - bref) <= 1e-12:
            stats["ties"] += 1
        if R < bref + 0.01:
            stats["near"] += 1
        rec_min(top, R, rec)
    stats["top"] = [json.loads(x[1]) for x in top[:12]]
    stats["elapsed"] = round(time.time() - t0, 2)
    with open(rpath, "w") as f:
        json.dump(stats, f, indent=1)
    return {k: stats[k] for k in ("evals", "below", "ties", "near", "best_R", "elapsed", "mode", "worker")}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "f1multi"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 30.0
    seed0 = int(sys.argv[4]) if len(sys.argv) > 4 else 910701
    t0 = time.time()
    init_env()
    E = ENV
    print("mode", mode, "baseline", repr(E.bref), "lists18", [len(x) for x in E.lists18],
          "lists9", [len(x) for x in E.lists9], "workers", nproc, "budget", budget, flush=True)
    tasks = [(w, mode, seed0 + w, budget, str(OUT / f"05_mix_{mode}_w{w}.json")) for w in range(nproc)]
    with mp.get_context("fork").Pool(nproc) as pool:
        res = pool.map(worker, tasks)
    summ = {"mode": mode, "seed0": seed0, "workers": nproc, "budget": budget,
            "baseline_R": E.bref, "results": res,
            "total_evals": sum(r["evals"] for r in res),
            "total_below": sum(r["below"] for r in res),
            "total_ties": sum(r["ties"] for r in res),
            "best_R": min(r["best_R"] for r in res),
            "seconds": round(time.time() - t0, 2)}
    summ["improved"] = bool(summ["best_R"] < E.bref - 1e-12)
    with open(OUT / f"05_mix_{mode}_summary.json", "w") as f:
        json.dump(summ, f, indent=1)
    print("DONE", mode, "evals", summ["total_evals"], "below", summ["total_below"],
          "best", repr(summ["best_R"]), "sec", summ["seconds"], flush=True)
