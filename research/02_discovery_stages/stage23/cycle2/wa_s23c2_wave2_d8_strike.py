#!/usr/bin/env python3
"""Stage 23 Cycle 2 — Wedge A Wave 2: d = 8 >= 12,144 World-Record SMEM Strike!
Runs BOTH seeded (cavity-melt around 12,111 / 11,946 / 11,913) AND 100% pure-cold (non-product liquid!)
campaigns across ALL FOUR 100%-SMEM d=8 strong-product quotient feeds in research/02_discovery_stages/stage23/cycle2/feeds/:
  1. c7_8_WLxW66666_Z6xZ5  (28,880 orbs, SMEM!, exact 33*367 = 12,111 seed!) -> Seeded + Pure Cold
  2. c7_8_WLxW55555_Z3xZ5  (26,617 orbs, SMEM!, LP=12,922, vartheta'=12,774) -> Seeded + Pure Cold
  3. c7_8_WLxW55555_Z6xZ5  (11,761 orbs, SMEM!, LP=12,542)                   -> Seeded + Pure Cold
  4. c7_8_WLxW55555_Z3xZ10 (13,029 orbs, SMEM!, LP=12,868)                   -> Seeded + Pure Cold
"""
import json
import os
import subprocess
import time

BASE  = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
TMP   = f"{BASE}/.tmp_work_wa"
FEEDS = f"{BASE}/feeds"
BIN   = f"{TMP}/s23c2_highN_weighted_csr_forge"

os.makedirs(TMP, exist_ok=True)


def check_gpu():
    out = subprocess.check_output(
        ["nvidia-smi", "--query-gpu=memory.used,memory.free,utilization.gpu", "--format=csv,noheader"],
        text=True,
    ).strip()
    print(f"  [GPU] {out}", flush=True)
    return out


def run_job(name, cmd, out_file):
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
    done = next((l for l in reversed(lines) if "[DONE]" in l or "TARGET REACHED" in l), lines[-1] if lines else "")
    return {
        "name": name, "rc": rc, "sec": round(dt, 2),
        "gpu_before": gpu_before, "out_file": out_file,
        "summary": done, "cmd": " ".join(cmd),
    }


def main():
    # Export seed_ids from meta.json for all 4 SMEM d=8 qgraphs
    feeds = [
        # (name, B_smem, rounds_seeded, steps_seeded, rounds_cold, steps_cold)
        ("c7_8_WLxW66666_Z6xZ5",  128, 48, 50000, 48, 50000),
        ("c7_8_WLxW55555_Z3xZ5",  128, 48, 50000, 48, 50000),
        ("c7_8_WLxW55555_Z6xZ5",  256, 48, 60000, 48, 60000),
        ("c7_8_WLxW55555_Z3xZ10", 256, 48, 60000, 48, 60000),
    ]
    res = []
    sd = 23801
    for nm, B_val, r_s, st_s, r_c, st_c in feeds:
        qp = f"{FEEDS}/{nm}.qgraph"
        mp = f"{FEEDS}/{nm}.meta.json"
        if not os.path.exists(qp):
            print(f"  [SKIP] missing {qp}", flush=True)
            continue
        md = json.load(open(mp))
        sp = f"{TMP}/seed_{nm}.txt"
        with open(sp, "w") as f:
            f.write(" ".join(map(str, md["seed_ids"])) + "\n")

        # 1. Seeded + 25% cold cavity-melt push targeting >= 12,144 (and 12,721 Wave27!)
        out_s = f"{BASE}/witness_wa_s23c2_d8_{nm}_seeded.json"
        res.append(run_job(f"S23C2_d8_{nm}_seeded", [
            BIN, "--qgraph", qp, "--seed-ids", sp,
            "--B", str(B_val), "--rounds", str(r_s), "--steps", str(st_s),
            "--scan-div", "1", "--cold-pct", "25", "--target", "12721",
            "--seed", str(sd), "--out", out_s,
        ], out_s))
        sd += 1

        # 2. 100% Pure Cold non-product superfluid liquid push!
        out_c = f"{BASE}/witness_wa_s23c2_d8_{nm}_cold.json"
        res.append(run_job(f"S23C2_d8_{nm}_cold", [
            BIN, "--qgraph", qp,
            "--B", str(B_val), "--rounds", str(r_c), "--steps", str(st_c),
            "--scan-div", "1", "--cold-pct", "100", "--target", "12721",
            "--seed", str(sd), "--out", out_c,
        ], out_c))
        sd += 1

    with open(f"{BASE}/wa_s23c2_wave2_d8_results.json", "w") as f:
        json.dump(res, f, indent=2)
    print(f"\n[WAVE 2 d=8 SMEM COMPLETE] {len(res)} runs saved.", flush=True)


if __name__ == "__main__":
    main()
