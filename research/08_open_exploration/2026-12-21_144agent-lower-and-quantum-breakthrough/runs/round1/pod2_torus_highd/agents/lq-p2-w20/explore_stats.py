#!/usr/bin/env python3
"""Exploration: validity rates, |F| statistics, and valid H_7 construction.

Deterministic integer arithmetic only for every reported count.
"""
import json
import time
import numpy as np
import qlib

OUT = {}


def stats_random(k, n_valid_target, seed, max_trials):
    rng = np.random.default_rng(seed)
    N = 7 ** (13 - k)
    rec = {"k": k, "N_G": N, "trials": 0, "valid": 0, "F": [], "A": [], "maxfiber": []}
    t0 = time.time()
    while rec["valid"] < n_valid_target and rec["trials"] < max_trials:
        rec["trials"] += 1
        b, piv = qlib.random_subspace(k, rng=rng)
        t = time.time()
        ok, info = qlib.subspace_avoids_cube(b)
        if not ok:
            continue
        rec["valid"] += 1
        proj = qlib.project_setup(b, piv)
        idx = qlib.cube_coset_indices(proj)
        cnt = np.bincount(idx, minlength=N)
        F = int((cnt > 0).sum())
        rec["F"].append(F)
        rec["A"].append(int(N - F))
        rec["maxfiber"].append(int(cnt.max()))
        rec["last_valid_time"] = round(time.time() - t, 3)
        if rec["valid"] % 5 == 0:
            print("k", k, "valid", rec["valid"], "trials", rec["trials"],
                  "F", F, "A", N - F, "elapsed", round(time.time() - t0, 1), flush=True)
    rec["elapsed_s"] = round(time.time() - t0, 2)
    rec["valid_rate"] = rec["valid"] / rec["trials"] if rec["trials"] else None
    rec["mean_F"] = float(np.mean(rec["F"])) if rec["F"] else None
    rec["min_F"] = int(min(rec["F"])) if rec["F"] else None
    rec["max_F"] = int(max(rec["F"])) if rec["F"] else None
    rec["mean_A"] = float(np.mean(rec["A"])) if rec["A"] else None
    return rec


def find_H7(seed, max_rounds=100, verbose=True):
    """Construct H_7 (dim 7) with H_7 ∩ B = {0} by extending a valid H_6.

    If H_6 valid and g is a coset in G_6 = F_7^13/H_6 with all six nonzero
    multiples a*g (a=1..6) not hit by the cube, then H_7 = <H_6, h_g> is valid.
    """
    rng = np.random.default_rng(seed)
    N6 = 7 ** 7
    t0 = time.time()
    log = []
    H6seen = 0
    for rnd in range(max_rounds):
        # sample a valid H_6
        while True:
            b6, piv6 = qlib.random_subspace(6, rng=rng)
            ok, _ = qlib.subspace_avoids_cube(b6)
            if ok:
                break
        H6seen += 1
        proj6 = qlib.project_setup(b6, piv6)
        idx = qlib.cube_coset_indices(proj6)
        hit = np.zeros(N6, dtype=bool)
        hit[idx] = True
        A = np.flatnonzero(~hit)
        # find lines g with a*g in A for a=1..6
        good = []
        if A.size:
            digits = qlib.decode_indices(A, 7)
            okmask = np.ones(A.size, dtype=bool)
            for a in range(2, 7):
                enc = qlib.encode_digits((a * digits) % 7)
                okmask &= ~hit[enc]
            gidx = A[okmask]
            good = gidx.tolist()
        entry = {"round": rnd, "A6_size": int(A.size), "good_lines": len(good),
                 "elapsed": round(time.time() - t0, 2)}
        log.append(entry)
        if verbose:
            print("H7 round", rnd, entry, flush=True)
        if good:
            g = good[0]
            dg = qlib.decode_indices(np.array([g]), 7)[0]
            h = np.zeros(13, dtype=np.int64)
            h[proj6["npiv"]] = dg
            M = np.vstack([b6.astype(np.int64), h[None, :]])
            R, piv7 = qlib.rref_mod7(M)
            R = np.array(R, dtype=np.int8)
            ok7, info7 = qlib.subspace_avoids_cube(R)
            assert ok7, ("H7 invalid!", info7)
            return {"H7": R.tolist(), "piv7": piv7, "H6": b6.tolist(), "piv6": piv6,
                    "g": int(g), "log": log, "valid": True,
                    "elapsed": round(time.time() - t0, 2)}
    return {"H7": None, "log": log, "valid": False, "elapsed": round(time.time() - t0, 2)}


if __name__ == "__main__":
    which = __import__("sys").argv[1] if len(__import__("sys").argv) > 1 else "all"
    if which in ("all", "k6"):
        print("=== k=6 random valid H ===")
        OUT["k6"] = stats_random(6, 20, seed=20261221, max_trials=400)
        print(json.dumps({x: OUT["k6"][x] for x in ("k", "N_G", "trials", "valid",
              "valid_rate", "mean_F", "min_F", "max_F", "mean_A", "elapsed_s")}, indent=1))
    if which in ("all", "k5"):
        print("=== k=5 random valid H ===")
        OUT["k5"] = stats_random(5, 8, seed=20261222, max_trials=60)
        print(json.dumps({x: OUT["k5"][x] for x in ("k", "N_G", "trials", "valid",
              "valid_rate", "mean_F", "min_F", "max_F", "mean_A", "elapsed_s")}, indent=1))
    if which in ("all", "h7"):
        print("=== H7 construction ===")
        OUT["h7"] = find_H7(seed=20261223, max_rounds=30)
        if OUT["h7"]["valid"]:
            R = np.array(OUT["h7"]["H7"], dtype=np.int8)
            piv7 = OUT["h7"]["piv7"]
            proj7 = qlib.project_setup(R, piv7)
            N7 = 7 ** 6
            idx7 = qlib.cube_coset_indices(proj7)
            hit7 = np.zeros(N7, dtype=bool)
            hit7[idx7] = True
            OUT["h7"]["F7_size"] = int(hit7.sum())
            OUT["h7"]["A7_size"] = int(N7 - hit7.sum())
            print("H7 found: F7", OUT["h7"]["F7_size"], "A7", OUT["h7"]["A7_size"],
                  "elapsed", OUT["h7"]["elapsed"])
            with open("h7_candidate.json", "w") as f:
                json.dump(OUT["h7"], f, indent=1)
    with open("explore_stats_output.json", "w") as f:
        json.dump(OUT, f, indent=1)
    print("saved explore_stats_output.json")
