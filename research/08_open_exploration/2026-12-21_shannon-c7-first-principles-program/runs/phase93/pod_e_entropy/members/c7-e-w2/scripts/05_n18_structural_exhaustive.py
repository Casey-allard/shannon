#!/usr/bin/env python3
"""p93-w2: exhaustive local structural sweeps around n18 baseline K18.

Modes (all exact hitting validation via per-word hit tables; exact D+trie
evaluation for every valid candidate):
  * entries : exhaustive single-entry edits (648) and two-entry edits
              (C(108,2)*36 = 208008) of the 6x18 generator matrix;
  * shears  : exhaustive column shears v_j -> v_j + d v_i (1836) and
              column scalings v_j -> a v_j, a=2..6 (90);
  * all     : entries then shears.
Fresh seed tag 930301 (deterministic enumeration).  Writes outputs/05_*.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import multiprocessing as mp
import itertools
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import fast18 as F

OUT = HERE.parent / "outputs"
G = {}


def build_globals():
    if "C6" in G:
        return
    idx = np.arange(1, 7 ** 6, dtype=np.int64)
    C6 = np.empty((len(idx), 6), dtype=np.uint8)
    for i in range(6):
        C6[:, i] = ((idx // 7 ** i) % 7).astype(np.uint8)
    T = []
    for i in range(6):
        ti = np.empty((7, len(C6)), dtype=np.uint8)
        for a in range(7):
            ti[a] = (C6[:, i].astype(np.uint16) * a % 7).astype(np.uint8)
        T.append(ti)
    G["C6"] = C6
    G["T"] = T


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


BASE = {}


def init_base():
    build_globals()
    K = L.K18.astype(np.int32)
    H = np.empty((len(G["C6"]), 18), dtype=np.uint8)
    for j in range(18):
        H[:, j] = hit_tab(K[:, j])
    BASE["K"] = K
    BASE["H"] = H
    BASE["counts"] = H.sum(axis=1, dtype=np.int16)


def valid_repl(cols, newh_list):
    """cols: list of changed column indices; newh_list: corresponding hit arrays."""
    cnt = BASE["counts"].copy()
    H = BASE["H"]
    for j, nh in zip(cols, newh_list):
        cnt += nh.astype(np.int16) - H[:, j].astype(np.int16)
    return bool(cnt.min() > 0)


def work(task):
    """task: (mode, list_of_specs).  Returns list of result rows."""
    kind, specs = task
    E = F.Fast18C()
    K0 = BASE["K"]
    H = BASE["H"]
    out = []
    for sp in specs:
        if kind == "entry1":
            r, j, a = sp
            v = K0[:, j].copy()
            v[r] = a
            nh = hit_tab(v)
            if not valid_repl([j], [nh]):
                continue
            Kp = K0.copy(); Kp[:, j] = v
        elif kind == "entry2":
            r1, j1, a1, r2, j2, a2 = sp
            if j1 == j2:
                v = K0[:, j1].copy(); v[r1] = a1; v[r2] = a2
                nh = hit_tab(v)
                if not valid_repl([j1], [nh]):
                    continue
                Kp = K0.copy(); Kp[:, j1] = v
            else:
                v1 = K0[:, j1].copy(); v1[r1] = a1
                v2 = K0[:, j2].copy(); v2[r2] = a2
                nh1 = hit_tab(v1); nh2 = hit_tab(v2)
                if not valid_repl([j1, j2], [nh1, nh2]):
                    continue
                Kp = K0.copy(); Kp[:, j1] = v1; Kp[:, j2] = v2
        elif kind == "shear":
            j, i, d = sp
            v = (K0[:, j] + d * K0[:, i]) % 7
            nh = hit_tab(v)
            if not valid_repl([j], [nh]):
                continue
            Kp = K0.copy(); Kp[:, j] = v
        elif kind == "scale":
            j, a = sp
            v = (K0[:, j] * a) % 7
            nh = hit_tab(v)
            if not valid_repl([j], [nh]):
                continue
            Kp = K0.copy(); Kp[:, j] = v
        else:
            raise ValueError(kind)
        r = E.eval_K(Kp)
        out.append({"kind": kind, "spec": list(sp), "R_phi": float(r["R_phi"]),
                    "R2": float(r["R2"]), "D": int(r["D_size"]),
                    "delta": float(r["R_phi"])})
    # add delta w.r.t. base once known? caller computes
    return out


def make_tasks(kind, chunk=800):
    K = BASE["K"]
    specs = []
    if kind == "entry1":
        for j in range(18):
            for r in range(6):
                orig = int(K[r, j])
                for a in range(7):
                    if a != orig:
                        specs.append((r, j, a))
        base_delta = 0.0
    elif kind == "entry2":
        pos = [(r, j) for j in range(18) for r in range(6)]
        for p in range(len(pos)):
            r1, j1 = pos[p]
            o1 = int(K[r1, j1])
            for q in range(p + 1, len(pos)):
                r2, j2 = pos[q]
                o2 = int(K[r2, j2])
                for a1 in range(7):
                    if a1 == o1:
                        continue
                    for a2 in range(7):
                        if a2 == o2:
                            continue
                        specs.append((r1, j1, a1, r2, j2, a2))
        base_delta = 0.0
    elif kind == "shear":
        for j in range(18):
            for i in range(18):
                if i == j:
                    continue
                for d in range(1, 7):
                    specs.append((j, i, d))
        base_delta = 0.0
    elif kind == "scale":
        for j in range(18):
            for a in range(2, 7):
                specs.append((j, a))
        base_delta = 0.0
    else:
        raise ValueError(kind)
    return kind, [specs[s:s + chunk] for s in range(0, len(specs), chunk)], len(specs)


def run_mode(kind, nproc):
    t0 = time.time()
    E0 = F.Fast18C()
    baseE = E0.eval_K(L.K18)
    bref = float(baseE["R_phi"])
    _, chunks, ntot = make_tasks(kind)
    tasks = [(kind, c) for c in chunks]
    print(kind, "total proposals", ntot, "chunks", len(tasks), "workers", nproc,
          "base", repr(bref), flush=True)
    with mp.get_context("fork").Pool(nproc, initializer=init_base) as pool:
        rl = pool.map(work, tasks, chunksize=1)
    rows = [x for r in rl for x in r]
    for r in rows:
        r["delta"] = r["R_phi"] - bref
    rows.sort(key=lambda r: r["R_phi"])
    below = [r for r in rows if r["delta"] < -1e-10]
    ties = [r for r in rows if abs(r["delta"]) <= 1e-10]
    res = {"mode": kind, "proposals_total": ntot, "valid_evaluated": len(rows),
           "below": len(below), "ties": len(ties), "base_R": bref,
           "best": rows[0] if rows else None, "top30": rows[:30],
           "below_list": below[:30],
           "seconds": round(time.time() - t0, 2)}
    with open(OUT / f"05_n18_{kind}.json", "w") as f:
        json.dump(res, f, indent=1)
    print("DONE", kind, {k: res[k] for k in ("proposals_total", "valid_evaluated",
                                               "below", "ties", "seconds")},
          "best", rows[0] if rows else None, flush=True)
    return res


def main():
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    init_base()
    modes = ["entry1", "entry2", "shear", "scale"] if what == "all" else what.split(",")
    summ = {}
    for kind in modes:
        summ[kind] = run_mode(kind, nproc)
    with open(OUT / "05_n18_structural_summary.json", "w") as f:
        json.dump(summ, f, indent=1)
    print("ALLDONE", flush=True)


if __name__ == "__main__":
    main()
