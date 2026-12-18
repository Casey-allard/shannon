#!/usr/bin/env python3
"""Stage 23 Cycle 2 — Wedge A Wave 2C: Zero-Z_5-Penalty d = 8 Hybrid Strike!
Runs (W_L/Z_6) [box] unquotiented W_{55555} (59,375 orbs, avg_deg~265, exact 33*367 = 12,111 seed!)
and  (W_L/Z_3) [box] unquotiented W_{55555} (134,375 orbs, avg_deg~305, exact 33*367 = 12,111 seed!)
BOTH seeded (melting 12,111) AND pure cold (non-product liquid!) with MAX_SLIST=5120!
"""
import json
import subprocess
import time

BASE = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
TMP  = f"{BASE}/.tmp_work_wa"
BIN  = f"{TMP}/s23c2_sp_slist5120"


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


def main():
    res = []
    for tag, B_val, rds, stp, sdiv, sd0 in [
        ("c7_8_WL_Z6_x_W55555_unq", 160, 40, 14000, 1, 23951),
        ("c7_8_WL_Z3_x_W55555_unq", 128, 36, 12000, 2, 23961),
    ]:
        sp = f"{TMP}/{tag}.spgraph"
        sf = f"{TMP}/seed_{tag}.txt"
        out_s = f"{BASE}/witness_wa_s23c2_d8_{tag}_seeded.json"
        res.append(run_job(f"S23C2_d8_{tag}_seeded", [
            BIN, "--spgraph", sp, "--seed-ids", sf, "--B", str(B_val),
            "--rounds", str(rds), "--steps", str(stp), "--scan-div", str(sdiv),
            "--cold-pct", "20", "--target", "12721", "--seed", str(sd0), "--out", out_s
        ], out_s))
        out_c = f"{BASE}/witness_wa_s23c2_d8_{tag}_cold.json"
        res.append(run_job(f"S23C2_d8_{tag}_cold", [
            BIN, "--spgraph", sp, "--B", str(B_val),
            "--rounds", str(rds), "--steps", str(stp), "--scan-div", str(sdiv),
            "--cold-pct", "100", "--target", "12721", "--seed", str(sd0 + 1), "--out", out_c
        ], out_c))
    with open(f"{BASE}/wa_s23c2_wave2c_d8_unq_results.json", "w") as f:
        json.dump(res, f, indent=2)
    print(f"\n[WAVE 2C d=8 UNQ COMPLETE] {len(res)} runs saved.", flush=True)


if __name__ == "__main__":
    main()
