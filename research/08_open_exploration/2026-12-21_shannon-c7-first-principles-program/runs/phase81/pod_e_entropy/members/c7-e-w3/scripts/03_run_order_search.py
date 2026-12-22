#!/usr/bin/env python3
"""c7-e-w3 Phase81: run the independent C++ order evaluator/searcher on the
factors n6(D11), n12(D153), n15(D563), n21(D7721).

Outputs:
  outputs/03_cpp_validation.json   C++ vs numpy cross-check on random orders
  outputs/03_search_<factor>.json  exhaustive single-move + SA/ILS results
"""
from __future__ import annotations
import importlib
import json
import os
import struct
import subprocess
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
TMP = os.path.join(os.path.dirname(HERE), "outputs", "work")
sys.path.insert(0, HERE)
L = importlib.import_module("00_lib")


def write_data(path, D, wt):
    D = np.asarray(D, dtype=np.int8)
    m, n = D.shape
    dig = np.where(D == 0, 0, np.where(D == 1, 1, 2)).astype(np.uint8)
    w = L.weights_from_wt(wt, n)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * L.LN1U
    with open(path, "wb") as f:
        f.write(struct.pack("<ii", m, n))
        f.write(struct.pack("<d", target))
        f.write(dig.tobytes())
        f.write(p.astype(np.float64).tobytes())
    return {"m": m, "n": n, "target": target, "Z": Z, "Ea": Ea}


def main():
    os.makedirs(TMP, exist_ok=True)
    exe = os.path.join(HERE, "03_order_search")
    factors = [
        ("n6", L.K6), ("n12", L.K12), ("n15", L.K15), ("n21", L.K21),
    ]
    val = {}
    rng = np.random.default_rng(20261222)
    for name, K in factors:
        n = np.asarray(K).shape[1]
        if name == "n21":
            D, _ = L.D_mitm(K, split=10)
        else:
            D = L.D_brute(K)
        wt = L.signed_weight(D)
        dat = os.path.join(TMP, "D_%s.bin" % name)
        info = write_data(dat, D, wt)
        # validation orders
        orders = [list(range(n))]
        for _ in range(6):
            orders.append([int(x) for x in rng.permutation(n)])
        opath = os.path.join(TMP, "orders_%s.txt" % name)
        with open(opath, "w") as f:
            for o in orders:
                f.write(" ".join(map(str, o)) + "\n")
        cp = subprocess.run([exe, "eval", dat, opath], capture_output=True, text=True)
        if cp.returncode != 0:
            raise RuntimeError("cpp eval failed: " + cp.stderr)
        rows = [[float(x) for x in line.split()] for line in cp.stdout.strip().splitlines()]
        w = L.weights_from_wt(wt, n)
        diffs = []
        for o, row in zip(orders, rows):
            st = L.trie_stats(D, wt, order=np.array(o), weights=w)
            diffs.append({"R_phi": abs(row[0] - st["R_phi"]),
                          "R2": abs(row[1] - st["R2"]),
                          "R_J": abs(row[2] - st["R_J"])})
        val[name] = {"data_info": info, "n_orders": len(orders),
                     "max_abs_diffs": {k: max(d[k] for d in diffs) for k in diffs[0]},
                     "ok_1e-11": all(max(d[k] for d in diffs) < 1e-11 for k in diffs[0])}
        print("validate", name, val[name]["max_abs_diffs"], val[name]["ok_1e-11"], flush=True)
    with open(os.path.join(OUT, "03_cpp_validation.json"), "w") as f:
        json.dump(val, f, indent=1)

    # searches
    configs = {
        "n6": (11, 3000),
        "n12": (22, 12000),
        "n15": (33, 20000),
        "n21": (20261222, 40000),
    }
    for name, (seed, steps) in configs.items():
        dat = os.path.join(TMP, "D_%s.bin" % name)
        outp = os.path.join(OUT, "03_search_%s.json" % name)
        t = time.time()
        cp = subprocess.run([exe, "search", dat, str(seed), str(steps), outp],
                            capture_output=True, text=True)
        print(name, "search rc", cp.returncode, cp.stdout.strip(), cp.stderr.strip()[-300:],
              "wall", round(time.time() - t, 2), flush=True)


if __name__ == "__main__":
    main()
