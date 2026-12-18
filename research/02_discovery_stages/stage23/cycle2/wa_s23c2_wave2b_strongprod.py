#!/usr/bin/env python3
"""Stage 23 Cycle 2 — Wedge A Wave 2B: Zero-CSR Strong-Product d = 8 >= 12,144 World-Record Strike!
Exports compact .spgraph files (in .tmp_work_wa/) and runs s23c2_strongprod_quotient_forge on:
  1. c7_8_WLxW66666_Z3xZ5 (43 x 1,520 = 65,360 orbs, exact 12,111 seed, 103 deg1 / 2,499 deg2 cavities!) -> Seeded + Cold
  2. c7_8_WLxC75_Z6xZ5    (19 x 3,269 = 62,111 orbs, exact 12,111 seed, full C_7^5/Z_5!)                  -> Seeded + Cold
  3. c7_8_WLxC75_Z3xZ5    (43 x 3,269 = 140,567 orbs, exact 12,111 seed, NO -I on W_L & full C_7^5/Z_5!)  -> Seeded
"""
import json
import os
import subprocess
import time

BASE  = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
TMP   = f"{BASE}/.tmp_work_wa"
FEEDS = f"{BASE}/feeds"
BIN   = f"{TMP}/s23c2_strongprod_quotient_forge"

os.makedirs(TMP, exist_ok=True)


def write_spgraph(path, wA, adjA, wB, adjB):
    with open(path, "w") as f:
        f.write(f"{len(wA)} {len(wB)}\n")
        f.write(" ".join(map(str, wA)) + "\n")
        f.write(" ".join(map(str, wB)) + "\n")
        for nbs in adjA:
            f.write(f"{len(nbs)}" + ("" if not nbs else " " + " ".join(map(str, nbs))) + "\n")
        for nbs in adjB:
            f.write(f"{len(nbs)}" + ("" if not nbs else " " + " ".join(map(str, nbs))) + "\n")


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
    m_z3w6 = json.load(open(f"{FEEDS}/c7_8_WLxW66666_Z3xZ5.meta.json"))
    m_z6c5 = json.load(open(f"{FEEDS}/c7_8_WLxC75_Z6xZ5.meta.json"))

    # 1. Export c7_8_WLxW66666_Z3xZ5.spgraph (43 x 1,520 = 65,360v)
    sp1 = f"{TMP}/c7_8_WLxW66666_Z3xZ5.spgraph"
    sd1 = f"{TMP}/seed_sp_WLxW66666_Z3xZ5.txt"
    write_spgraph(sp1, m_z3w6["weights_A"], m_z3w6["adj_A"], m_z3w6["weights_B"], m_z3w6["adj_B"])
    with open(sd1, "w") as f: f.write(" ".join(map(str, m_z3w6["seed_ids"])) + "\n")

    # 2. Export c7_8_WLxC75_Z6xZ5.spgraph (19 x 3,269 = 62,111v)
    sp2 = f"{TMP}/c7_8_WLxC75_Z6xZ5.spgraph"
    sd2 = f"{TMP}/seed_sp_WLxC75_Z6xZ5.txt"
    write_spgraph(sp2, m_z6c5["weights_A"], m_z6c5["adj_A"], m_z6c5["weights_B"], m_z6c5["adj_B"])
    with open(sd2, "w") as f: f.write(" ".join(map(str, m_z6c5["seed_ids"])) + "\n")

    # 3. Export c7_8_WLxC75_Z3xZ5.spgraph (43 x 3,269 = 140,567v) combining W_L/Z_3 + full C_7^5/Z_5!
    sp3 = f"{TMP}/c7_8_WLxC75_Z3xZ5.spgraph"
    sd3 = f"{TMP}/seed_sp_WLxC75_Z3xZ5.txt"
    nB3 = len(m_z6c5["weights_B"])
    seed3 = [a * nB3 + b for a in m_z3w6["seed_A"] for b in m_z6c5["seed_B"]]
    write_spgraph(sp3, m_z3w6["weights_A"], m_z3w6["adj_A"], m_z6c5["weights_B"], m_z6c5["adj_B"])
    with open(sd3, "w") as f: f.write(" ".join(map(str, seed3)) + "\n")
    print(f"Exported 3 .spgraph files (65360v, 62111v, 140567v; seed3={len(seed3)} orbs)", flush=True)

    # First run quick compute-sanitizer memcheck on sp1 (B=8, rounds=1, steps=200)!
    print("\n--- compute-sanitizer memcheck on s23c2_strongprod_quotient_forge ---", flush=True)
    subprocess.check_call([
        "/usr/local/cuda/bin/compute-sanitizer", "--tool", "memcheck",
        BIN, "--spgraph", sp1, "--seed-ids", sd1, "--B", "8", "--rounds", "1", "--steps", "200", "--scan-div", "2"
    ])

    res = []
    # Strike 1: WLxW66666_Z3xZ5 (65,360v, 103 deg1 cavities around 12,111!) Seeded + Cold
    out1s = f"{BASE}/witness_wa_s23c2_d8_WLxW66666_Z3xZ5_seeded.json"
    res.append(run_job("S23C2_d8_WLxW66666_Z3xZ5_seeded", [
        BIN, "--spgraph", sp1, "--seed-ids", sd1, "--B", "192", "--rounds", "40", "--steps", "16000",
        "--scan-div", "1", "--cold-pct", "20", "--target", "12721", "--seed", "23911", "--out", out1s
    ], out1s))
    out1c = f"{BASE}/witness_wa_s23c2_d8_WLxW66666_Z3xZ5_cold.json"
    res.append(run_job("S23C2_d8_WLxW66666_Z3xZ5_cold", [
        BIN, "--spgraph", sp1, "--B", "192", "--rounds", "40", "--steps", "16000",
        "--scan-div", "1", "--cold-pct", "100", "--target", "12721", "--seed", "23912", "--out", out1c
    ], out1c))

    # Strike 2: WLxC75_Z6xZ5 (62,111v, full C_7^5/Z_5!) Seeded
    out2s = f"{BASE}/witness_wa_s23c2_d8_WLxC75_Z6xZ5_seeded.json"
    res.append(run_job("S23C2_d8_WLxC75_Z6xZ5_seeded", [
        BIN, "--spgraph", sp2, "--seed-ids", sd2, "--B", "192", "--rounds", "36", "--steps", "14000",
        "--scan-div", "1", "--cold-pct", "20", "--target", "12721", "--seed", "23913", "--out", out2s
    ], out2s))

    # Strike 3: WLxC75_Z3xZ5 (140,567v, NO -I on W_L & full C_7^5/Z_5!) Seeded
    out3s = f"{BASE}/witness_wa_s23c2_d8_WLxC75_Z3xZ5_seeded.json"
    res.append(run_job("S23C2_d8_WLxC75_Z3xZ5_seeded", [
        BIN, "--spgraph", sp3, "--seed-ids", sd3, "--B", "160", "--rounds", "36", "--steps", "12000",
        "--scan-div", "2", "--cold-pct", "15", "--target", "12721", "--seed", "23914", "--out", out3s
    ], out3s))

    with open(f"{BASE}/wa_s23c2_wave2b_strongprod_results.json", "w") as f:
        json.dump(res, f, indent=2)
    print(f"\n[WAVE 2B STRONG-PRODUCT COMPLETE] {len(res)} runs saved.", flush=True)


if __name__ == "__main__":
    main()
