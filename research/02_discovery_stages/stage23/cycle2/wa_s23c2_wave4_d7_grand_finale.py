#!/usr/bin/env python3
"""Stage 23 Cycle 2 — Wedge A Wave 4 Grand Finale:
1. Builds W_{6^7}(6,1,3,6,0,0,0) / Z_7 (~39,700 indep orbs, K_6={1..6}) + exact shifted 3,403 seed
   and runs zero-CSR C_7^7/Z_7 Superfluid Forge (50% seeded from 3,403 + 50% pure cold)!
2. Lifts ALL Cycle 2 d=7 Z_7 champions (3,404 W67_1360000_Z7Z2, 3,403 W57_6136000_Z7, 3,398 chiral full cold,
   + Run 4A winner) into FULL 116,809-orbit C_7^7 / Z_7 and runs a 96-round B=256 84-way Aut-aligned
   XOR+POPCOUNT multi-basin superfluid surge chasing >= 3,689 / 3,906!
"""
import json
import os
import subprocess
import time
from itertools import product
import numpy as np

BASE  = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
TMP   = f"{BASE}/.tmp_work_wa"
FEEDS = f"{BASE}/feeds"
BIN_Z7 = f"{TMP}/c7_d7_z7_quotient_superfluid_forge"

os.makedirs(TMP, exist_ok=True)


def run_job(name, cmd, out_file):
    print(f"\n==================== {name} ====================", flush=True)
    gpu_before = subprocess.check_output(
        ["nvidia-smi", "--query-gpu=memory.used,memory.free,utilization.gpu", "--format=csv,noheader"], text=True
    ).strip()
    print(f"  [GPU] {gpu_before}", flush=True)
    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    lines = []
    for l in p.stdout:
        print(l, end="", flush=True)
        lines.append(l.rstrip())
    rc = p.wait()
    done = next((l for l in reversed(lines) if "[DONE]" in l or "TARGET REACHED" in l), lines[-1] if lines else "")
    return {"name": name, "rc": rc, "sec": round(time.time() - t0, 2), "gpu_before": gpu_before, "out_file": out_file, "summary": done}


def export_z7_reps_from_feed_witness(w_json_path, meta_json_path, out_txt_path, shift_x=0):
    wj = json.load(open(w_json_path))
    mj = json.load(open(meta_json_path))
    sym = mj["sym_mode"]
    reps = np.array(mj["rep_x"], dtype=np.int64)[wj["vertex_ids"]]
    all_pts = []
    for r in reps:
        all_pts.append((r + shift_x) % 7)
        if sym in ("Z7Z2", "D7Z2"):
            all_pts.append(((-r) % 7 + shift_x) % 7)
    with open(out_txt_path, "w") as f:
        for r in all_pts:
            f.write(" ".join(map(str, r.tolist())) + "\n")
    return len(all_pts)


def main():
    res = []

    # 1. Build W_{6^7}(6,1,3,6,0,0,0) / Z_7 mask (K_6 = {1,2,3,4,5,6}, symmetric under -I)
    #    Notice 6+1+3+6 = 16 == 2 mod 7, inv(2, 7) = 4.
    #    In W_{5^7}, y in {0,1,2,5,6} (omits {3,4}). Shifting y -> y + 4 maps {0,1,2,5,6} -> {4,5,6,2,3} subset {1..6}!
    #    Since A*(t*1) = (2*t)*1, choosing t = 4 * inv(2) = 16 == 2 mod 7 shifts ALL y by +4 mod 7!
    mj_6136 = json.load(open(f"{FEEDS}/c7_7_W57_coh_Z7_6136000.meta.json"))
    A = np.array(mj_6136["A"], dtype=np.int64)
    Ainv = np.array(mj_6136["Ainv"], dtype=np.int64)
    row_sum = int(sum(mj_6136["circ_row"])) % 7
    shift_t = (4 * pow(row_sum, -1, 7)) % 7
    print(f"W_6^7(6,1,3,6,0,0,0): row_sum={row_sum}, exact shift_t={shift_t} (y_shift={(row_sum*shift_t)%7})", flush=True)

    # Generate all 6^7 = 279,936 vertices y in {1..6}^7 -> x = Ainv y mod 7, take Z_7 canonical reps
    Y6 = np.array(list(product([1, 2, 3, 4, 5, 6], repeat=7)), dtype=np.int64)
    X6 = (Y6 @ Ainv.T) % 7
    p7 = np.array([7**6, 7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
    c_min = np.min(np.stack([np.roll(X6, -s, axis=1) @ p7 for s in range(7)], axis=1), axis=1)
    _, uidx = np.unique(c_min, return_index=True)
    reps_6136 = X6[uidx]
    mask_6136 = f"{TMP}/mask_W67_6136000_Z7.txt"
    with open(mask_6136, "w") as f:
        for r in reps_6136:
            f.write(" ".join(map(str, r.tolist())) + "\n")
    print(f"Exported W_6^7(6,1,3,6,0,0,0)/Z_7 mask: {len(reps_6136)} Z_7-orbits -> {mask_6136}", flush=True)

    seed_6136_shifted = f"{TMP}/seed_W67_6136000_shifted3403.txt"
    export_z7_reps_from_feed_witness(
        f"{BASE}/witness_wa_s23c2_d7_c7_7_W57_coh_Z7_6136000.json",
        f"{FEEDS}/c7_7_W57_coh_Z7_6136000.meta.json",
        seed_6136_shifted, shift_x=shift_t,
    )

    out_4a = f"{BASE}/witness_wa_s23c2_w4_W67_6136000_Z7"
    res.append(run_job("S23C2_w4a_W67_6136000_Z7_39k", [
        BIN_Z7, "--mask-file", mask_6136, "--seed-files", seed_6136_shifted,
        "--B", "256", "--rounds", "44", "--steps", "14000", "--scan-div", "1",
        "--cold-pct", "50", "--target", "3906", "--seed", "23981", "--out", out_4a,
    ], out_4a + ".json"))

    # 2. Export ALL top Cycle 2 d=7 Z_7 seeds for FULL 116,809-orbit C_7^7/Z_7 multi-basin 96-round surge!
    seed_3404 = f"{TMP}/seed_full_W67_1360000_3404.txt"
    export_z7_reps_from_feed_witness(
        f"{BASE}/witness_wa_s23c2_d7_c7_7_W67_coh_Z7Z2_1360000.json",
        f"{FEEDS}/c7_7_W67_coh_Z7Z2_1360000.meta.json",
        seed_3404, shift_x=0,
    )
    seed_3403 = f"{TMP}/seed_full_W57_6136000_3403.txt"
    export_z7_reps_from_feed_witness(
        f"{BASE}/witness_wa_s23c2_d7_c7_7_W57_coh_Z7_6136000.json",
        f"{FEEDS}/c7_7_W57_coh_Z7_6136000.meta.json",
        seed_3403, shift_x=0,
    )
    seed_3398 = f"{TMP}/seed_full_cold_3398.txt"
    w3398 = json.load(open(f"{BASE}/witness_wa_s23c2_C7_7_Z7_cold.json"))
    with open(seed_3398, "w") as f:
        for r in w3398["rep_x"]:
            f.write(" ".join(map(str, r)) + "\n")
    seed_4a = f"{TMP}/seed_full_w4a.txt"
    w4a = json.load(open(out_4a + ".json"))
    with open(seed_4a, "w") as f:
        for r in w4a["rep_x"]:
            f.write(" ".join(map(str, r)) + "\n")

    seeds_all = ",".join([seed_3398, seed_3403, seed_3404, seed_4a])
    out_4b = f"{BASE}/witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep"
    res.append(run_job("S23C2_w4b_C7_7_Z7_multibasin_96rd", [
        BIN_Z7, "--seed-files", seeds_all,
        "--B", "256", "--rounds", "96", "--steps", "16000", "--scan-div", "1",
        "--cold-pct", "20", "--target", "3906", "--seed", "23982", "--out", out_4b,
    ], out_4b + ".json"))

    # 3. Also run pure continuation from our climbing chiral 3,398 basin ALONE (so coherent crystals can't trap it!)
    out_4c = f"{BASE}/witness_wa_s23c2_w4_C7_7_Z7_chiral_surge"
    res.append(run_job("S23C2_w4c_C7_7_Z7_chiral_96rd", [
        BIN_Z7, "--seed-files", seed_3398,
        "--B", "256", "--rounds", "96", "--steps", "16000", "--scan-div", "1",
        "--cold-pct", "15", "--target", "3906", "--seed", "23983", "--out", out_4c,
    ], out_4c + ".json"))

    with open(f"{BASE}/wa_s23c2_wave4_d7_grand_finale_results.json", "w") as f:
        json.dump(res, f, indent=2)
    print(f"\n[WAVE 4 GRAND FINALE COMPLETE] {len(res)} runs saved.", flush=True)


if __name__ == "__main__":
    main()
