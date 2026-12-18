#!/usr/bin/env python3
"""Stage 22 Cycle 2 — Wedge A GPU Campaign Orchestrator (Waves 2, 3, 4).
Runs sequentially on RTX 4090 (<250 MiB VRAM per job, checks nvidia-smi before every launch),
logs live unbuffered progress, and records verified JSON summaries.
"""
import argparse, json, os, re, subprocess, sys, time

BASE = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
TMP  = f"{BASE}/.tmp_work_wa"
FEEDS = f"{BASE}/feeds"
C1   = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"

def check_gpu():
    out = subprocess.check_output(
        ["nvidia-smi", "--query-gpu=memory.used,memory.free,utilization.gpu", "--format=csv,noheader"],
        text=True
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
        print(f"  [ERROR] {name} exited with rc={rc}", flush=True)
    done_line = next((l for l in reversed(lines) if "[DONE]" in l or "TARGET REACHED" in l), lines[-1] if lines else "")
    return {
        "name": name,
        "rc": rc,
        "sec": round(dt, 2),
        "gpu_before": gpu_before,
        "out_file": out_file,
        "summary": done_line,
        "cmd": " ".join(cmd),
    }

def run_wave2():
    res = []
    # 1. WL x WL Z3-diag (5,193v, w in {1,3}) — Wedge B #492 GOLDMINE!
    out = f"{BASE}/witness_wa_c2_d6_WLxWL_Z3diag.json"
    res.append(run_job("W2.1_WLxWL_Z3diag_5193v", [
        f"{TMP}/weighted_csr_superfluid_forge",
        "--qgraph", f"{FEEDS}/c7_6_WL_x_WL_Z3diag_5193v.qgraph",
        "--B", "512", "--rounds", "40", "--steps", "60000", "--target", "1110", "--seed", "22201",
        "--out", out
    ], out))

    # 2. WL x WL Z3xZ3 (1,849v, w in {1,3,9})
    out = f"{BASE}/witness_wa_c2_d6_WLxWL_Z3xZ3.json"
    res.append(run_job("W2.2_WLxWL_Z3xZ3_1849v", [
        f"{TMP}/weighted_csr_superfluid_forge",
        "--qgraph", f"{FEEDS}/c7_6_WL_x_WL_Z3xZ3_1849v.qgraph",
        "--B", "512", "--rounds", "32", "--steps", "60000", "--target", "1110", "--seed", "22202",
        "--out", out
    ], out))

    # 3. WL x WL full (15,625v, SMEM!)
    out = f"{BASE}/witness_wa_c2_d6_WLxWL_15625v.json"
    res.append(run_job("W2.3_WLxWL_15625v", [
        f"{TMP}/general_csr_superfluid_forge",
        "--qgraph", f"{FEEDS}/c7_6_WL_x_WL_15625v.qgraph",
        "--B", "256", "--rounds", "40", "--steps", "60000", "--target", "1110", "--seed", "22203",
        "--out", out
    ], out))

    # 4. Wedge B's 4 asymmetric sheared boxes (15,625v & 18,750v, ALL SMEM!)
    for tag, qfn, sfn in [
        ("W2.4_W555555_1109", "c7_6_W555555_wa_d6_func_1109_15625v.qgraph", "seed_ids_c7_6_W555555_wa_d6_func_1109_15625v.txt"),
        ("W2.5_W555556_1109", "c7_6_W555556_wa_d6_func_1109_18750v.qgraph", "seed_ids_c7_6_W555556_wa_d6_func_1109_18750v.txt"),
        ("W2.6_W555555_1098", "c7_6_W555555_wa_d6_func_np_1098_15625v.qgraph", "seed_ids_c7_6_W555555_wa_d6_func_np_1098_15625v.txt"),
        ("W2.7_W555556_1098", "c7_6_W555556_wa_d6_func_np_1098_18750v.qgraph", "seed_ids_c7_6_W555556_wa_d6_func_np_1098_18750v.txt"),
    ]:
        out = f"{BASE}/witness_wa_c2_d6_{tag}.json"
        res.append(run_job(tag, [
            f"{TMP}/general_csr_superfluid_forge",
            "--qgraph", f"{FEEDS}/{qfn}",
            "--seed-ids", f"{TMP}/{sfn}",
            "--B", "256", "--rounds", "24", "--steps", "50000", "--target", "1110", "--seed", "22204",
            "--out", out
        ], out))

    # 5. Coupled 2-plane K_{7/2} waveguides (Wedge B #489 51% base cut!) & bilayer33
    out = f"{BASE}/witness_wa_c2_d6_twoplane_1107.txt"
    res.append(run_job("W2.8_d6_twoplane_1107_fc0", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "6", "--fc", "0", "--mask", "twoplane_1107",
        "--B", "192", "--rounds", "28", "--steps", "30000", "--target", "1110", "--seed", "22208",
        "--seed-file", f"{C1}/witness_wa_d6_1107.txt",
        "--out", out
    ], out))

    out = f"{BASE}/witness_wa_c2_d6_twoplane_1098_fc1.txt"
    res.append(run_job("W2.9_d6_twoplane_1098_fc1", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "6", "--fc", "1", "--mask", "twoplane_1098",
        "--B", "192", "--rounds", "24", "--steps", "30000", "--target", "1110", "--seed", "22209",
        "--seed-file", f"{C1}/witness_wa_d6_func_np_1098.txt",
        "--out", out
    ], out))

    out = f"{BASE}/witness_wa_c2_d6_bilayer33_fc0.txt"
    res.append(run_job("W2.10_d6_bilayer33_fc0", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "6", "--fc", "0", "--mask", "bilayer33",
        "--B", "192", "--rounds", "24", "--steps", "30000", "--target", "1110", "--seed", "22210",
        "--seed-file", f"{C1}/witness_wa_d6_func_np_1098.txt",
        "--out", out
    ], out))

    with open(f"{BASE}/wa_c2_wave2_d6_results.json", "w") as f:
        json.dump(res, f, indent=2)
    return res

def run_wave2b():
    res = []
    # 1. Deep multi-seed strike on WLxWL_Z3diag_5193v (already hit 1,107 in 28s -> chase 1,110!)
    for sidx, sv in enumerate(["22251", "22252"]):
        out = f"{BASE}/witness_wa_c2_d6_WLxWL_Z3diag_deep{sidx+1}.json"
        res.append(run_job(f"W2B.1{chr(97+sidx)}_WLxWL_Z3diag_deep{sidx+1}", [
            f"{TMP}/weighted_csr_superfluid_forge",
            "--qgraph", f"{FEEDS}/c7_6_WL_x_WL_Z3diag_5193v.qgraph",
            "--B", "512", "--rounds", "80", "--steps", "80000", "--target", "1110", "--seed", sv,
            "--out", out
        ], out))

    # 2. Break Z_3 symmetry on the 1,107 crystal inside full WL x WL (15,625v SMEM!)
    out = f"{BASE}/witness_wa_c2_d6_WLxWL_15625v_from1107.json"
    res.append(run_job("W2B.2_WLxWL_15625v_from1107", [
        f"{TMP}/general_csr_superfluid_forge",
        "--qgraph", f"{FEEDS}/c7_6_WL_x_WL_15625v.qgraph",
        "--seed-ids", f"{TMP}/seed_ids_WLxWL_15625v_from_1107.txt",
        "--B", "256", "--rounds", "40", "--steps", "60000", "--target", "1110", "--seed", "22253",
        "--out", out
    ], out))

    # 3. Release 1,107 Z_3-diag crystal into FULL unconstrained C_7^6 (117,649v) -> chase 1,110!
    out = f"{BASE}/witness_wa_c2_d6_full_from_WLxWL1107.txt"
    res.append(run_job("W2B.3_d6_full_fc0_from_WLxWL1107", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "6", "--fc", "0", "--mask", "none",
        "--B", "192", "--rounds", "32", "--steps", "30000", "--target", "1110", "--seed", "22254",
        "--seed-file", f"{TMP}/seed_d6_WLxWL_Z3diag_1107.txt",
        "--out", out
    ], out))

    # 4. Also release 1,107 Z_3-diag crystal with strict fc=3 (all-6-axes zero-triple) in full C_7^6!
    out = f"{BASE}/witness_wa_c2_d6_fc3_from_WLxWL1107.txt"
    res.append(run_job("W2B.4_d6_full_fc3_from_WLxWL1107", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "6", "--fc", "3", "--mask", "none",
        "--B", "192", "--rounds", "24", "--steps", "30000", "--target", "1110", "--seed", "22255",
        "--seed-file", f"{TMP}/seed_d6_WLxWL_Z3diag_1107.txt",
        "--out", out
    ], out))

    with open(f"{BASE}/wa_c2_wave2b_wlxwl_results.json", "w") as f:
        json.dump(res, f, indent=2)
    return res

def run_wave3():
    res = []
    # 1. Direct unconstrained d=7 push from 3,686 -> 3,687+!
    out = f"{BASE}/witness_wa_c2_d7_from3686.txt"
    res.append(run_job("W3.1_d7_fc0_from_3686", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "7", "--fc", "0", "--mask", "none",
        "--B", "64", "--rounds", "16", "--steps", "6000", "--scan-div", "4", "--target", "3800", "--seed", "22301",
        "--seed-file", f"{TMP}/seed_d7_3686.txt",
        "--out", out
    ], out))

    # 2. Unconstrained release from our fresh d=7 pure func-graph crystal (witness_wa_c2_d7_func.txt)!
    if os.path.exists(f"{BASE}/witness_wa_c2_d7_func.txt"):
        out = f"{BASE}/witness_wa_c2_d7_release_from_func.txt"
        res.append(run_job("W3.2_d7_fc0_release_from_func", [
            f"{TMP}/c7_d7_d6_superfluid_forge",
            "--d", "7", "--fc", "0", "--mask", "none",
            "--B", "64", "--rounds", "16", "--steps", "6000", "--scan-div", "4", "--target", "3800", "--seed", "22302",
            "--seed-file", f"{BASE}/witness_wa_c2_d7_func.txt",
            "--out", out
        ], out))

    # 3. Pure K_{7/2} func-graph from 367*10 = 3,670!
    out = f"{BASE}/witness_wa_c2_d7_func_from3670.txt"
    res.append(run_job("W3.3_d7_fc1_from_3670", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "7", "--fc", "1", "--mask", "none",
        "--B", "64", "--rounds", "16", "--steps", "6000", "--scan-div", "4", "--target", "3800", "--seed", "22303",
        "--seed-file", f"{TMP}/seed_d7_func_3670.txt",
        "--out", out
    ], out))

    # 4. Wedge B #489 99.35% 5/7 waveguide mask wg7_0000013 from 3,686!
    out = f"{BASE}/witness_wa_c2_d7_wg7_0000013.txt"
    res.append(run_job("W3.4_d7_wg7_0000013_fc0", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "7", "--fc", "0", "--mask", "wg7_0000013",
        "--B", "64", "--rounds", "14", "--steps", "6000", "--scan-div", "4", "--target", "3800", "--seed", "22304",
        "--seed-file", f"{TMP}/seed_d7_3686.txt",
        "--out", out
    ], out))

    with open(f"{BASE}/wa_c2_wave3_d7_results.json", "w") as f:
        json.dump(res, f, indent=2)
    return res

def run_wave4():
    res = []
    # 1. QRHO5 with exact Aut(QRHO5)-aligned crossover (16,807v SMEM!)
    out = f"{BASE}/witness_wa_c2_qrho5_aligned.json"
    res.append(run_job("W4.1_QRHO5_aligned", [
        f"{TMP}/c5_superfluid_forge",
        "--mode", "qrho5", "--B", "256", "--rounds", "40", "--steps", "50000",
        "--target", "165", "--wbias", "0", "--seed", "22401", "--out", out
    ], out))

    # 2. C_5 x C_7^3 (1,715v SMEM): size (>=75), quad (>=1110), baseR5 (>12143), s15 (>1643048719)
    for tag, obj, tgt, sf, wb in [
        ("W4.2_C5_d3_size", "size", "75", "", "0"),
        ("W4.3_C5_d3_quad", "quad", "1110", "", "1"),
        ("W4.4_C5_d3_baseR5", "baseR5", "12144", f"{TMP}/seed_c5_d3_12143.txt", "1"),
        ("W4.5_C5_d3_s15", "s15", "1643048720", f"{TMP}/seed_c5_d3_12143.txt", "1"),
    ]:
        out = f"{BASE}/witness_wa_c2_{tag}.json"
        cmd = [f"{TMP}/c5_superfluid_forge", "--mode", "c5", "--d", "3", "--obj", obj,
               "--B", "512", "--rounds", "28", "--steps", "50000", "--target", tgt, "--wbias", wb,
               "--seed", "22402", "--out", out]
        if sf: cmd += ["--seed-file", sf]
        res.append(run_job(tag, cmd, out))

    # 3. C_5 x C_7^4 (12,005v SMEM): size (>=247), quad (>=12144), baseR5 (>39684), s15 (>5359696580)
    for tag, obj, tgt, sf, wb in [
        ("W4.6_C5_d4_size", "size", "247", "", "0"),
        ("W4.7_C5_d4_quad", "quad", "12144", "", "1"),
        ("W4.8_C5_d4_baseR5", "baseR5", "39685", f"{TMP}/seed_c5_d4_39684.txt", "1"),
        ("W4.9_C5_d4_s15", "s15", "5359696581", f"{TMP}/seed_c5_d4_39684.txt", "1"),
    ]:
        out = f"{BASE}/witness_wa_c2_{tag}.json"
        cmd = [f"{TMP}/c5_superfluid_forge", "--mode", "c5", "--d", "4", "--obj", obj,
               "--B", "256", "--rounds", "32", "--steps", "40000", "--target", tgt, "--wbias", wb,
               "--seed", "22406", "--out", out]
        if sf: cmd += ["--seed-file", sf]
        res.append(run_job(tag, cmd, out))

    # 4. FULL C_5 x C_7^5 (84,035v L2-resident): cold size (>=822), quad from baseR5 (>=135093), baseR5 (>134753)
    out = f"{BASE}/witness_wa_c2_C5_d5_size_cold.json"
    res.append(run_job("W4.10_C5_d5_size_cold", [
        f"{TMP}/c5_superfluid_forge", "--mode", "c5", "--d", "5", "--obj", "size",
        "--B", "128", "--rounds", "24", "--steps", "20000", "--target", "822", "--wbias", "0",
        "--seed", "22410", "--out", out
    ], out))

    out = f"{BASE}/witness_wa_c2_C5_d5_quad_baseR5.json"
    res.append(run_job("W4.11_C5_d5_quad_baseR5", [
        f"{TMP}/c5_superfluid_forge", "--mode", "c5", "--d", "5", "--obj", "quad",
        "--B", "128", "--rounds", "24", "--steps", "20000", "--target", "135093", "--wbias", "1",
        "--seed-file", f"{TMP}/seed_c5_d5_baseR5_split.txt",
        "--seed", "22411", "--out", out
    ], out))

    out = f"{BASE}/witness_wa_c2_C5_d5_baseR5.json"
    res.append(run_job("W4.12_C5_d5_baseR5", [
        f"{TMP}/c5_superfluid_forge", "--mode", "c5", "--d", "5", "--obj", "baseR5",
        "--B", "128", "--rounds", "20", "--steps", "20000", "--target", "134754", "--wbias", "1",
        "--seed-file", f"{TMP}/seed_c5_d5_baseR5_full.txt",
        "--seed", "22412", "--out", out
    ], out))

    # 5. Paley(13) x C_7^{3,4} probes
    out = f"{BASE}/witness_wa_c2_P13_d3.json"
    res.append(run_job("W4.13_Paley13_d3", [
        f"{TMP}/c5_superfluid_forge", "--mode", "paley13", "--d", "3", "--obj", "size",
        "--B", "256", "--rounds", "24", "--steps", "40000", "--target", "121", "--wbias", "0",
        "--seed", "22413", "--out", out
    ], out))

    out = f"{BASE}/witness_wa_c2_P13_d4.json"
    res.append(run_job("W4.14_Paley13_d4", [
        f"{TMP}/c5_superfluid_forge", "--mode", "paley13", "--d", "4", "--obj", "size",
        "--B", "128", "--rounds", "20", "--steps", "25000", "--target", "398", "--wbias", "0",
        "--seed", "22414", "--out", out
    ], out))

    with open(f"{BASE}/wa_c2_wave4_a1_results.json", "w") as f:
        json.dump(res, f, indent=2)
    return res

def run_wave5():
    res = []
    # 1. Full C_5 x C_7^5 balanced push directly from Stage 20's 759 record!
    out = f"{BASE}/witness_wa_c2_C5_d5_size_from759.json"
    res.append(run_job("W5.1_C5_d5_size_from759", [
        f"{TMP}/c5_superfluid_forge", "--mode", "c5", "--d", "5", "--obj", "size",
        "--B", "128", "--rounds", "24", "--steps", "20000", "--target", "822", "--wbias", "0",
        "--seed-file", f"{TMP}/seed_c5_d5_759.txt",
        "--seed", "22501", "--out", out
    ], out))

    # 2. Deep QRHO5_aligned push from 148!
    out = f"{BASE}/witness_wa_c2_qrho5_from148.json"
    res.append(run_job("W5.2_QRHO5_from148", [
        f"{TMP}/c5_superfluid_forge", "--mode", "qrho5",
        "--B", "256", "--rounds", "60", "--steps", "60000", "--target", "165", "--wbias", "0",
        "--seed-file", f"{TMP}/seed_qrho5_148.txt",
        "--seed", "22502", "--out", out
    ], out))

    # 3. WL x WL (15,625v SMEM) push directly from 1,108 -> 1,109/1,110!
    out = f"{BASE}/witness_wa_c2_d6_WLxWL_15625v_from1108.json"
    res.append(run_job("W5.3_WLxWL_15625v_from1108", [
        f"{TMP}/general_csr_superfluid_forge",
        "--qgraph", f"{FEEDS}/c7_6_WL_x_WL_15625v.qgraph",
        "--seed-ids", f"{TMP}/seed_ids_WLxWL_15625v_from_1108.txt",
        "--B", "256", "--rounds", "48", "--steps", "60000", "--target", "1110",
        "--seed", "22503", "--out", out
    ], out))

    # 4. Full C_7^6 release directly from WLxWL 1,108 -> 1,110!
    out = f"{BASE}/witness_wa_c2_d6_full_from_WLxWL1108.txt"
    res.append(run_job("W5.4_d6_full_from_WLxWL1108", [
        f"{TMP}/c7_d7_d6_superfluid_forge",
        "--d", "6", "--fc", "0", "--mask", "none",
        "--B", "192", "--rounds", "24", "--steps", "30000", "--target", "1110",
        "--seed-file", f"{BASE}/witness_wa_c2_d6_WLxWL_1108.txt",
        "--seed", "22504", "--out", out
    ], out))

    with open(f"{BASE}/wa_c2_wave5_finale_results.json", "w") as f:
        json.dump(res, f, indent=2)
    return res

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--wave", choices=["2", "2b", "3", "4", "5", "all"], required=True)
    args = ap.parse_args()
    if args.wave in ("2", "all"): run_wave2()
    if args.wave in ("2b", "all"): run_wave2b()
    if args.wave in ("3", "all"): run_wave3()
    if args.wave in ("4", "all"): run_wave4()
    if args.wave in ("5", "all"): run_wave5()
