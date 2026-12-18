#!/usr/bin/env python3
"""Stage 23 Cycle 1 — Wedge A Wave 4: Sparse-Tail Coherent Circulants & Non-Product d=7 Superfluid Surge.
1. Strikes ALL 6 Wedge B Wave 4 sparse-tail .qgraph feeds in SMEM:
   - d=5 cyc(0,0,0,2,3) & cyc(0,0,2,0,3) (3,125v, avg_deg=37.173 < W_{55555}, LP=385.49)
   - d=7 W_{55555} lift circ(1,3,6,6,0,0,0) on Z7Z2 (5,515v) & Z7 (11,097v) (box_deg=166.69, LP=3,965.10 > Wave26^7!)
   - d=7 sparse palindromic circ(3,1,6,0,0,6,1) on Z7Z2 (5,480v) & Z7 (11,069v) (box_deg=179.60, LP=4,151.83!)
2. Lifts the best Z7Z2 / Z7 witness of circ(1,3,6,6,0,0,0) into the FULL 78,125v unquotiented box and runs
   symmetry-breaking + 50% pure-cold cavity-melt Superfluid (`c7_d6_d7_cavity_superfluid_forge`)!
3. Resumes the non-product 3,536 superfluid liquid inside W_L x W_{5555} (78,125v) to break past 3,564 = 33*108!
"""
import json
import os
import subprocess
import time
from itertools import product
import numpy as np

BASE  = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
TMP   = f"{BASE}/.tmp_work_wa"
FEEDS = f"{BASE}/feeds"

os.makedirs(TMP, exist_ok=True)


def check_gpu():
    out = subprocess.check_output(
        ["nvidia-smi", "--query-gpu=memory.used,memory.free,utilization.gpu", "--format=csv,noheader"],
        text=True,
    ).strip()
    print(f"  [GPU] {out}", flush=True)
    return out


def run_job(name, cmd, out_file=None):
    print(f"\n==================== {name} ====================", flush=True)
    gpu_before = check_gpu()
    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    lines = []
    for line in p.stdout:
        print(line, end="", flush=True)
        lines.append(line.rstrip())
    rc = p.wait()
    dt = time.time() - t0
    if rc != 0:
        print(f"  [ERROR] {name} exited rc={rc}", flush=True)
    done_line = next((l for l in reversed(lines) if "[DONE]" in l or "TARGET REACHED" in l), lines[-1] if lines else "")
    return {
        "name": name, "rc": rc, "sec": round(dt, 2),
        "gpu_before": gpu_before, "out_file": out_file,
        "summary": done_line, "cmd": " ".join(cmd),
    }


def lift_d7_witness_to_txt(w_json_path, meta_json_path, out_txt_path):
    wj = json.load(open(w_json_path))
    mj = json.load(open(meta_json_path))
    reps = np.array(mj["rep_x"], dtype=np.int64)[wj["vertex_ids"]]
    sym_mode = mj["sym_mode"]
    imgs = []
    for s in range(7):
        sh = np.roll(reps, -s, axis=1)
        imgs.append(sh)
        if sym_mode in ("Z7Z2", "D7Z2"):
            imgs.append((-sh) % 7)
        if sym_mode == "D7Z2":
            rv = sh[:, ::-1]
            imgs.append(rv)
            imgs.append((-rv) % 7)
    stacked = np.vstack(imgs)
    p7 = np.array([7 ** (6 - k) for k in range(7)], dtype=np.int64)
    _, uidx = np.unique(stacked @ p7, return_index=True)
    lifted = stacked[np.sort(uidx)]
    with open(out_txt_path, "w") as f:
        for row in lifted:
            f.write(" ".join(map(str, row.tolist())) + "\n")
    return int(lifted.shape[0])


def build_1366000_full_mask(out_mask_path):
    mj = json.load(open(f"{FEEDS}/c7_7_W57_sparse_Z7Z2_1366000.meta.json"))
    Ainv = np.array(mj["Ainv"], dtype=np.int64)
    keep_K = mj["keep_K"]
    Y = np.array(list(product(keep_K, repeat=7)), dtype=np.int64)  # (78125, 7)
    X = (Y @ Ainv.T) % 7
    with open(out_mask_path, "w") as f:
        for row in X:
            f.write(" ".join(map(str, row.tolist())) + "\n")
    return int(X.shape[0])


def main():
    res = []
    # 1. All 6 sparse-tail SMEM CSR .qgraph strikes
    jobs = [
        ("c7_5_sparse_cyc_00023_3125v",    512, 48, 60000, 368,  23501),
        ("c7_5_sparse_cyc_00203_3125v",    512, 48, 60000, 368,  23502),
        ("c7_7_W57_sparse_Z7Z2_1366000",   512, 60, 60000, 3905, 23503),
        ("c7_7_W57_sparse_Z7_1366000",     256, 60, 60000, 3905, 23504),
        ("c7_7_W57_sparse_Z7Z2_3160061",   512, 48, 60000, 3905, 23505),
        ("c7_7_W57_sparse_Z7_3160061",     256, 48, 60000, 3905, 23506),
    ]
    for nm, B_val, rds, stp, tgt, sd in jobs:
        qp = f"{FEEDS}/{nm}.qgraph"
        out = f"{BASE}/witness_wa_s23_w4_{nm}.json"
        if not os.path.exists(qp):
            print(f"  [SKIP] missing {qp}", flush=True)
            continue
        cmd = [
            f"{TMP}/s23_highN_weighted_csr_forge", "--qgraph", qp,
            "--B", str(B_val), "--rounds", str(rds), "--steps", str(stp),
            "--scan-div", "1", "--target", str(tgt), "--seed", str(sd), "--out", out,
        ]
        res.append(run_job(f"S23_w4_{nm}", cmd, out))

    # 2. Full unquotiented 78,125v W_circ(1,3,6,6,0,0,0) symmetry-breaking release + 50% pure cold!
    mask_1366 = f"{TMP}/mask_c7_7_W57_1366000_78125v.txt"
    n_mask = build_1366000_full_mask(mask_1366)
    print(f"Built full 1366000 mask: {n_mask} vertices -> {mask_1366}", flush=True)
    seeds_1366 = []
    for nm in ("c7_7_W57_sparse_Z7Z2_1366000", "c7_7_W57_sparse_Z7_1366000"):
        wj = f"{BASE}/witness_wa_s23_w4_{nm}.json"
        mj = f"{FEEDS}/{nm}.meta.json"
        if os.path.exists(wj):
            sf = f"{TMP}/seed_lifted_{nm}.txt"
            nl = lift_d7_witness_to_txt(wj, mj, sf)
            print(f"  Lifted {nm} -> {nl} vertices ({sf})", flush=True)
            seeds_1366.append(sf)

    out_1366_full = f"{BASE}/witness_wa_s23_w4_d7_W57_1366000_full78125v.txt"
    cmd_1366 = [
        f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "7", "--fc", "0",
        "--mask-file", mask_1366,
        "--B", "160", "--rounds", "28", "--steps", "8000", "--scan-div", "3",
        "--target", "3904", "--cold-pct", "50", "--seed", "23511", "--out", out_1366_full,
    ]
    if seeds_1366:
        cmd_1366 += ["--seed-files", ",".join(seeds_1366)]
    res.append(run_job("S23_w4_d7_W57_1366000_full78125v", cmd_1366, out_1366_full))

    # 3. Non-product Superfluid Surge on W_L x W_5555 (78,125v) resuming the 3,536 climbing liquid!
    seed_np = f"{BASE}/witness_wa_s23_d7mask_c7_7_WL_x_W5555_78125v.txt"
    mask_wl5555 = f"{TMP}/mask_c7_7_WL_x_W5555_78125v.txt"
    if os.path.exists(seed_np) and os.path.exists(mask_wl5555):
        out_np = f"{BASE}/witness_wa_s23_w4_d7_WLxW5555_nonprod_surge.txt"
        cmd_np = [
            f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "7", "--fc", "0",
            "--mask-file", mask_wl5555,
            "--seed-files", seed_np,
            "--B", "160", "--rounds", "32", "--steps", "8000", "--scan-div", "3",
            "--target", "3904", "--cold-pct", "15", "--seed", "23512", "--out", out_np,
        ]
        res.append(run_job("S23_w4_d7_WLxW5555_nonprod_surge", cmd_np, out_np))

    with open(f"{BASE}/wa_s23_wave4_sparse_results.json", "w") as f:
        json.dump(res, f, indent=2)
    print(f"\n[WAVE 4 COMPLETE] {len(res)} runs written to wa_s23_wave4_sparse_results.json", flush=True)


if __name__ == "__main__":
    main()
