#!/usr/bin/env python3
"""Stage 23 Cycle 2 — Target 3 GPU Blitz: C_7^5 / Z_5 Distinct-367 Crystal Hunt & W>=368 Strata Check!
Tests ALL fixed-point strata of C_7^5 / Z_5 (3,269 indep orbits) directly in SMEM on RTX 4090 (< 60s total!):
  1. Stratum r=3 fixed points (0, 2, 4): need >= 73 w=5 orbits -> 368 (INSTANT Wave27!)
  2. Stratum r=0 fixed points (empty):   need >= 74 w=5 orbits -> 370 (INSTANT Wave27!)
  3. Stratum r=2 dist-2 fixed pair (0,2): ZERO ref367 images exist here! Need >= 73 -> DISTINCT 367!
  4. Stratum r=2 dist-3 fixed pair (0,3) with 24 randomized hitting-set cuts deleting 1 random orbit from
     each of the 8 ref367 copies containing (0,3) -> hunts for ANY distinct 367 sharing (0,3)!
  5. Positive control on unblocked (0,3) -> verifies instant recovery of 73 (367)!
"""
import json
import os
import random
import subprocess
import time
import numpy as np

BASE  = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
TMP   = f"{BASE}/.tmp_work_wa"
BIN   = f"{TMP}/s23c2_highN_weighted_csr_forge"


def write_induced_unweighted_qgraph(path, active_ids, adj):
    a2i = {u: i for i, u in enumerate(active_ids)}
    edges = []
    for i, u in enumerate(active_ids):
        for v in adj[u]:
            if v in a2i and a2i[v] > i:
                edges.append((i, a2i[v]))
    n = len(active_ids)
    with open(path, "w") as f:
        f.write(f"{n} {len(edges)} 0 1\n")
        f.write(" ".join(["1"] * n) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    return n, len(edges)


def run_csr(qpath, out_json, target, rounds=24, steps=60000, B=512, seed=23501):
    cmd = [BIN, "--qgraph", qpath, "--B", str(B), "--rounds", str(rounds), "--steps", str(steps),
           "--scan-div", "1", "--target", str(target), "--seed", str(seed), "--out", out_json]
    p = subprocess.run(cmd, capture_output=True, text=True, check=True)
    wj = json.load(open(out_json))
    return int(wj["total_weight"]), wj["vertex_ids"]


def main():
    meta = json.load(open(f"{TMP}/c7_5_Z5_ref367_56imgs.json"))
    n = meta["n"]
    weights = meta["weights"]
    reps = meta["rep_x"]
    imgs56 = [set(x) for x in meta["imgs56"]]
    # Read edges from .tmp_work_wa/c7_5_Z5_full_3269v.qgraph
    adj = [set() for _ in range(n)]
    with open(f"{TMP}/c7_5_Z5_full_3269v.qgraph") as f:
        f.readline(); f.readline()
        for line in f:
            u, v = map(int, line.split())
            adj[u].add(v); adj[v].add(u)

    fixed_ids = [i for i in range(n) if weights[i] == 1]
    fixed_by_val = {reps[i][0]: i for i in fixed_ids}
    w5_ids = [i for i in range(n) if weights[i] == 5]

    report = {"strata": [], "pair03_blocked_trials": [], "distinct_367_found": []}

    # 1. Positive control: unblocked (0, 3) -> must recover 73 (= 367)!
    def test_stratum(tag, fvals, target_k, rounds=32, seed=23501):
        forb = set(fixed_ids)
        for fv in fvals:
            forb |= adj[fixed_by_val[fv]]
        act = [u for u in w5_ids if u not in forb]
        qp = f"{TMP}/d5z5_{tag}.qgraph"
        oj = f"{TMP}/d5z5_{tag}_out.json"
        nv, ne = write_induced_unweighted_qgraph(qp, act, adj)
        t0 = time.time()
        best_k, sel = run_csr(qp, oj, target_k, rounds=rounds, steps=60000, B=512, seed=seed)
        best_W = len(fvals) + 5 * best_k
        orbs = set([fixed_by_val[fv] for fv in fvals] + [act[i] for i in sel])
        in_ref56 = (orbs in imgs56)
        dt = round(time.time() - t0, 2)
        entry = {"tag": tag, "fixed_vals": list(fvals), "n_active": nv, "n_edges": ne,
                 "best_k": best_k, "best_W": best_W, "in_ref56": in_ref56, "sec": dt}
        print(f"  [{tag:18s}] active={nv:4d} best_k={best_k:2d} => best_W={best_W:3d} in_ref56={in_ref56} ({dt}s)", flush=True)
        if best_W >= 367 and not in_ref56:
            wout = f"{BASE}/witness_wa_s23c2_d5_Z5_DISTINCT_{tag}_W{best_W}.json"
            with open(wout, "w") as fw:
                json.dump({"tag": tag, "W": best_W, "orbs": sorted(orbs), "rep_x": [reps[o] for o in sorted(orbs)], "weights": [weights[o] for o in sorted(orbs)]}, fw, indent=2)
            entry["saved_witness"] = wout
            report["distinct_367_found"].append(entry)
            print(f"  *** ALERT: DISTINCT Z_5 CRYSTAL W={best_W} FOUND -> {wout} ***", flush=True)
        return entry

    print("=== C_7^5 / Z_5 Fixed-Point Strata GPU Blitz ===", flush=True)
    report["strata"].append(test_stratum("posctrl_03", (0, 3), 73, rounds=16, seed=23500))
    report["strata"].append(test_stratum("stratum_024_r3", (0, 2, 4), 73, rounds=32, seed=23501))
    report["strata"].append(test_stratum("stratum_empty_r0", (), 74, rounds=32, seed=23502))
    report["strata"].append(test_stratum("stratum_02_r2", (0, 2), 73, rounds=48, seed=23503))

    # 2. 16 randomized hitting-set blocks on the 8 ref367 images containing (0, 3)!
    f0, f3 = fixed_by_val[0], fixed_by_val[3]
    forb03 = set(fixed_ids) | adj[f0] | adj[f3]
    base_act = [u for u in w5_ids if u not in forb03]
    imgs03 = [sorted(img - {f0, f3}) for img in imgs56 if f0 in img and f3 in img]
    print(f"\n=== (0,3) Hitting-Set Blocked Trials ({len(imgs03)} ref367 copies, 16 trials x 16 rounds) ===", flush=True)
    rng = random.Random(23599)
    for ti in range(16):
        # Delete 1 random orbit from each of the 8 copies (strictly forbids ALL 8 ref367 copies!)
        blocked = set(rng.choice(im) for im in imgs03)
        act = [u for u in base_act if u not in blocked]
        qp = f"{TMP}/d5z5_blk03_{ti}.qgraph"
        oj = f"{TMP}/d5z5_blk03_{ti}_out.json"
        write_induced_unweighted_qgraph(qp, act, adj)
        t0 = time.time()
        best_k, sel = run_csr(qp, oj, 73, rounds=16, steps=60000, B=512, seed=23600 + ti)
        best_W = 2 + 5 * best_k
        orbs = set([f0, f3] + [act[i] for i in sel])
        in_ref56 = (orbs in imgs56)
        dt = round(time.time() - t0, 2)
        tr = {"trial": ti, "n_blocked": len(blocked), "best_k": best_k, "best_W": best_W, "in_ref56": in_ref56, "sec": dt}
        print(f"  [blk03 #{ti:02d}] blocked={len(blocked)} best_k={best_k} => best_W={best_W} in_ref56={in_ref56} ({dt}s)", flush=True)
        if best_W >= 367 and not in_ref56:
            wout = f"{BASE}/witness_wa_s23c2_d5_Z5_DISTINCT_blk03_{ti}_W{best_W}.json"
            with open(wout, "w") as fw:
                json.dump({"trial": ti, "W": best_W, "orbs": sorted(orbs), "rep_x": [reps[o] for o in sorted(orbs)], "weights": [weights[o] for o in sorted(orbs)]}, fw, indent=2)
            tr["saved_witness"] = wout
            report["distinct_367_found"].append(tr)
            print(f"  *** ALERT: DISTINCT Z_5 CRYSTAL W={best_W} FOUND -> {wout} ***", flush=True)
        report["pair03_blocked_trials"].append(tr)

    out_rep = f"{BASE}/wa_s23c2_d5_z5_gpu_hunt_results.json"
    with open(out_rep, "w") as f:
        json.dump(report, f, indent=2)
    print(f"\n[C_7^5/Z_5 GPU HUNT COMPLETE] distinct_found={len(report['distinct_367_found'])} -> {out_rep}", flush=True)


if __name__ == "__main__":
    main()
