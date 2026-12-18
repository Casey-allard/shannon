#!/usr/bin/env python3
"""Stage 23 Cycle 1 — Wedge A GPU Campaign Orchestrator.
Prepares ephemeral seed/mask files in .tmp_work_wa/, checks nvidia-smi before every GPU launch,
executes Wave d6 (border-relaxed sheared squares + full multi-basin cavity melt),
Wave d7_full (multi-basin Aut-aligned d=7 fc=0 & fc=1), and Wave feeds (auto-sweeps all
Wedge B d=7/d=5 quotient & sheared-box feeds in research/02_discovery_stages/stage23/cycle1/feeds/).
"""
import argparse, glob, json, os, subprocess, sys, time

BASE   = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
TMP    = f"{BASE}/.tmp_work_wa"
FEEDS  = f"{BASE}/feeds"
S22C1  = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
S22C2  = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
S20E   = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

os.makedirs(TMP, exist_ok=True)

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
        print(f"  [ERROR] {name} exited rc={rc}", flush=True)
    done_line = next((l for l in reversed(lines) if "[DONE]" in l or "TARGET REACHED" in l), lines[-1] if lines else "")
    return {
        "name": name, "rc": rc, "sec": round(dt, 2),
        "gpu_before": gpu_before, "out_file": out_file,
        "summary": done_line, "cmd": " ".join(cmd),
    }

def prep_d6_d7_seeds_and_masks():
    # 1. Extract seed_1108_ids for all Wedge B border-relaxed d=6 qgraphs
    for p in sorted(glob.glob(f"{FEEDS}/c7_6_*.meta.json")):
        d = json.load(open(p))
        nm = d["name"]
        if "seed_1108_ids" in d:
            with open(f"{TMP}/seed_1108_{nm}.txt", "w") as f:
                f.write(" ".join(map(str, d["seed_1108_ids"])) + "\n")
    # 2. Build mask file for WL_x_C7_3 (42,875v) from its meta.json V_A
    wl_c73_meta = f"{FEEDS}/c7_6_WL_x_C7_3_42875v.meta.json"
    if os.path.exists(wl_c73_meta):
        d = json.load(open(wl_c73_meta))
        VA = d["V_A"]
        with open(f"{TMP}/mask_WL_x_C7_3.txt", "w") as f:
            for a in VA:
                a_s = f"{a[0]} {a[1]} {a[2]}"
                for x3 in range(7):
                    for x4 in range(7):
                        for x5 in range(7):
                            f.write(f"{a_s} {x3} {x4} {x5}\n")
    # 3. Export d=7 seed_d7_3686.txt
    w7 = json.load(open(f"{S20E}/witness_c3_c7_d7.json"))
    with open(f"{TMP}/seed_d7_3686.txt", "w") as f:
        for v in w7["vertices"]:
            f.write(" ".join(map(str, v[1])) + "\n")
    # 4. Also check if Wedge B exported V_A, V_B meta.jsons for d=7 sheared products (W_L x W_5555 / W_5566)
    for p in sorted(glob.glob(f"{FEEDS}/c7_7_*meta.json")):
        d = json.load(open(p))
        nm = d["name"]
        if "V_A" in d and "V_B" in d and not os.path.exists(f"{FEEDS}/{nm}.qgraph"):
            with open(f"{TMP}/mask_{nm}.txt", "w") as f:
                for a in d["V_A"]:
                    a_s = " ".join(map(str, a))
                    for b in d["V_B"]:
                        f.write(a_s + " " + " ".join(map(str, b)) + "\n")

def run_wave_d6():
    prep_d6_d7_seeds_and_masks()
    res = []
    # 1-4: Wedge B border-relaxed sheared squares (18,750v, 22,500v, 22,500v SMEM; 27,000v L2)
    for nm, B_val, rds, stp in [
        ("c7_6_WL_x_W556_18750v",   256, 48, 60000),
        ("c7_6_W556_x_W556_22500v", 256, 48, 60000),
        ("c7_6_WL_x_W566_22500v",   256, 48, 60000),
        ("c7_6_WL_x_W666_27000v",   192, 40, 50000),
    ]:
        qp = f"{FEEDS}/{nm}.qgraph"
        sp = f"{TMP}/seed_1108_{nm}.txt"
        out = f"{BASE}/witness_wa_s23_d6_{nm}.json"
        if os.path.exists(qp):
            cmd = [f"{TMP}/s23_highN_weighted_csr_forge", "--qgraph", qp,
                   "--B", str(B_val), "--rounds", str(rds), "--steps", str(stp),
                   "--target", "1110", "--cold-pct", "20", "--seed", "23201", "--out", out]
            if os.path.exists(sp): cmd += ["--seed-ids", sp]
            res.append(run_job(f"S23_d6_{nm}", cmd, out))

    # 5: W_L x C_7^3 (42,875v via mask-file, 0 CSR!)
    if os.path.exists(f"{TMP}/mask_WL_x_C7_3.txt"):
        out = f"{BASE}/witness_wa_s23_d6_WL_x_C7_3.txt"
        res.append(run_job("S23_d6_WL_x_C7_3_42875v", [
            f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "6", "--fc", "0",
            "--mask-file", f"{TMP}/mask_WL_x_C7_3.txt",
            "--seed-files", f"{S22C2}/witness_wa_c2_d6_WLxWL_1108.txt",
            "--B", "256", "--rounds", "32", "--steps", "35000", "--target", "1110",
            "--cold-pct", "15", "--seed", "23205", "--out", out
        ], out))

    # 6: Full C_7^6 multi-basin Aut-aligned + spatial cavity melt mixing ALL 5 Cycle 1 & 2 melted basins!
    seeds_d6 = ",".join([
        f"{S22C1}/witness_wa_d6_func_1109.txt",
        f"{S22C2}/witness_wa_c2_d6_WLxWL_1108.txt",
        f"{S22C2}/witness_wa_c2_d6_full_from_WLxWL1107.txt",
        f"{S22C1}/witness_wa_d6_notriples_1106.txt",
        f"{S22C2}/witness_wa_c2_d6_twoplane_1098_fc1.txt",
    ])
    out = f"{BASE}/witness_wa_s23_d6_full_multibasin.txt"
    res.append(run_job("S23_d6_full_multibasin_cavity", [
        f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "6", "--fc", "0",
        "--seed-files", seeds_d6,
        "--B", "256", "--rounds", "40", "--steps", "35000", "--target", "1110",
        "--cold-pct", "10", "--seed", "23206", "--out", out
    ], out))

    with open(f"{BASE}/wa_s23_wave_d6_results.json", "w") as f:
        json.dump(res, f, indent=2)
    return res

def run_wave_d7_full():
    prep_d6_d7_seeds_and_masks()
    res = []
    # 0a. Seeded W_L x W_5555 (78,125v) melting directly from exact 33*108 = 3,564 product seed!
    if os.path.exists(f"{TMP}/mask_c7_7_WL_x_W5555_78125v.txt") and os.path.exists(f"{TMP}/seed_d7_WLxW5555_3564.txt"):
        out = f"{BASE}/witness_wa_s23_d7_WLxW5555_seeded3564.txt"
        res.append(run_job("S23_d7_WLxW5555_seeded3564", [
            f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "7", "--fc", "0",
            "--mask-file", f"{TMP}/mask_c7_7_WL_x_W5555_78125v.txt",
            "--seed-files", f"{TMP}/seed_d7_WLxW5555_3564.txt",
            "--B", "160", "--rounds", "28", "--steps", "8000", "--scan-div", "3",
            "--target", "3904", "--cold-pct", "10", "--seed", "23311", "--out", out
        ], out))

    # 0b. Seeded W_L x W_5566 (112,500v, LP=4,003.31!) melting directly from exact 33*108 = 3,564 product seed!
    if os.path.exists(f"{TMP}/mask_c7_7_WL_x_W5566_112500v.txt") and os.path.exists(f"{TMP}/seed_d7_WLxW5555_3564.txt"):
        out = f"{BASE}/witness_wa_s23_d7_WLxW5566_seeded3564.txt"
        res.append(run_job("S23_d7_WLxW5566_seeded3564", [
            f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "7", "--fc", "0",
            "--mask-file", f"{TMP}/mask_c7_7_WL_x_W5566_112500v.txt",
            "--seed-files", f"{TMP}/seed_d7_WLxW5555_3564.txt",
            "--B", "160", "--rounds", "28", "--steps", "8000", "--scan-div", "3",
            "--target", "3904", "--cold-pct", "10", "--seed", "23312", "--out", out
        ], out))

    # 1. Full C_7^7 unconstrained multi-basin Aut-aligned + cavity melt (B=192 on 24 GiB idle GPU!)
    seeds_d7 = ",".join([
        f"{S22C2}/witness_wa_c2_d7_release_from_func.txt",
        f"{TMP}/seed_d7_3686.txt",
        f"{S22C2}/witness_wa_c2_d7_func.txt",
        f"{S22C2}/witness_wa_c2_d7_wg7_0000013.txt",
    ])
    out = f"{BASE}/witness_wa_s23_d7_full_multibasin_fc0.txt"
    res.append(run_job("S23_d7_full_multibasin_fc0", [
        f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "7", "--fc", "0",
        "--seed-files", seeds_d7,
        "--B", "192", "--rounds", "20", "--steps", "6000", "--scan-div", "4",
        "--target", "3904", "--cold-pct", "0", "--seed", "23301", "--out", out
    ], out))

    # 2. Pure K_{7/2} function-graph d=7 push 3,684 -> 3,686/3,687!
    out = f"{BASE}/witness_wa_s23_d7_func_fc1.txt"
    res.append(run_job("S23_d7_func_cavity_fc1", [
        f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "7", "--fc", "1",
        "--seed-files", f"{S22C2}/witness_wa_c2_d7_func.txt",
        "--B", "192", "--rounds", "20", "--steps", "6000", "--scan-div", "4",
        "--target", "3904", "--cold-pct", "0", "--seed", "23302", "--out", out
    ], out))

    with open(f"{BASE}/wa_s23_wave_d7_full_results.json", "w") as f:
        json.dump(res, f, indent=2)
    return res

def run_wave_feeds():
    """Auto-discover and strike ALL remaining Wedge B feeds (d=7 quotients, W_L x W_5555/5566, d=5 circulants, W55555^2)!"""
    prep_d6_d7_seeds_and_masks()
    res = []
    already_d6 = {"c7_6_WL_x_W556_18750v", "c7_6_W556_x_W556_22500v", "c7_6_WL_x_W566_22500v", "c7_6_WL_x_W666_27000v"}
    qgraphs = sorted(glob.glob(f"{FEEDS}/*.qgraph"))
    if os.path.exists(f"{TMP}/c7_7_D7xZ2_full_12662v.qgraph"):
        qgraphs.append(f"{TMP}/c7_7_D7xZ2_full_12662v.qgraph")
    for qp in qgraphs:
        nm = os.path.basename(qp).replace(".qgraph", "")
        if nm in already_d6:
            continue
        # Read header to pick optimal B, rounds, steps, target!
        with open(qp) as f:
            hdr = list(map(int, f.readline().split()))
        N, M, _, max_w = hdr[0], hdr[1], hdr[2], hdr[3]
        if N <= 16384:
            B_val, rds, stp, sdiv = 512 if N <= 8000 else 256, 48, 60000, 1
        elif N <= 30000:
            B_val, rds, stp, sdiv = 192, 40, 45000, 1
        elif N <= 85000:
            B_val, rds, stp, sdiv = 128, 28, 20000, 3
        else:
            B_val, rds, stp, sdiv = 96, 20, 15000, 4
        tgt = 3905 if ("c7_7" in nm or "_7_" in nm or "5_7" in nm or "5p7" in nm) else (
              135093 if ("d10" in nm or "W55555_x" in nm or "pow10" in nm) else (
              368 if ("c7_5" in nm or "_5_" in nm or "5p5" in nm or "6p5" in nm) else 1110))
        out = f"{BASE}/witness_wa_s23_feed_{nm}.json"
        cmd = [f"{TMP}/s23_highN_weighted_csr_forge", "--qgraph", qp,
               "--B", str(B_val), "--rounds", str(rds), "--steps", str(stp),
               "--scan-div", str(sdiv), "--target", str(tgt), "--seed", "23401", "--out", out]
        # Check if meta.json carries any seed_ids
        mp = f"{FEEDS}/{nm}.meta.json"
        if os.path.exists(mp):
            md = json.load(open(mp))
            for sk in ("seed_ids", "seed_3686_ids", "seed_3684_ids", "seed_1108_ids", "seed_367_ids"):
                if sk in md and md[sk]:
                    sf = f"{TMP}/seed_{nm}.txt"
                    with open(sf, "w") as sfh: sfh.write(" ".join(map(str, md[sk])) + "\n")
                    cmd += ["--seed-ids", sf, "--cold-pct", "35"]
                    break
        res.append(run_job(f"S23_feed_{nm}", cmd, out))

    # Also run any d=7 mask-only feeds (e.g. W_L x W_5555 / W_L x W_5566 exported as V_A, V_B)
    for mf in sorted(glob.glob(f"{TMP}/mask_c7_7_*.txt")):
        nm = os.path.basename(mf).replace("mask_", "").replace(".txt", "")
        out = f"{BASE}/witness_wa_s23_d7mask_{nm}.txt"
        res.append(run_job(f"S23_d7mask_{nm}", [
            f"{TMP}/c7_d6_d7_cavity_superfluid_forge", "--d", "7", "--fc", "0",
            "--mask-file", mf,
            "--B", "128", "--rounds", "24", "--steps", "8000", "--scan-div", "3",
            "--target", "3904", "--cold-pct", "100", "--seed", "23451", "--out", out
        ], out))

    with open(f"{BASE}/wa_s23_wave_feeds_results.json", "w") as f:
        json.dump(res, f, indent=2)
    return res

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--wave", choices=["d6", "d7_full", "feeds", "all"], required=True)
    args = ap.parse_args()
    if args.wave in ("d6", "all"): run_wave_d6()
    if args.wave in ("d7_full", "all"): run_wave_d7_full()
    if args.wave in ("feeds", "all"): run_wave_feeds()
