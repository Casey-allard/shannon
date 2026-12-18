#!/usr/bin/env python3
"""Stage 23 Cycle 2 — Wedge A Wave 3: Coherent (1,3,6) d = 7 5^7 & 6^7 World-Record Strike!
Strikes ALL 10 Wedge B Wave 1B coherent (1,3,6) .qgraph feeds in 100% DYNAMIC SMEM:
  - circ(6,1,3,6,0,0,0) (deg=166.54, LP=4,034.29 > Wave26^7!): Z7Z2 (5,519v) & Z7 (11,113v)
  - circ(1,3,6,0,6,0,0) (deg=166.23, LP=3,984.52 > Wave26^7!): Z7Z2 (5,508v) & Z7 (11,091v)
  - circ(1,3,6,1,6,0,0) (deg=175.19, LP=4,263.62 -> 3.3002^7!): Z7Z2 (5,502v) & Z7 (11,090v)
  - circ(1,3,6,0,0,0,0) (pure wt-3, deg=161.38, LP=3,808.00): Z7Z2 (5,502v) & Z7 (11,107v)
  - W_{6^7}(1,3,6,6,0,0,0)/Z7Z2 (19,692v SMEM!) & W_{6^7}(1,3,6,0,0,0,0)/Z7Z2 (19,705v SMEM!)
PLUS zero-CSR full Z_7 strikes on relaxed coherent 6^7 boxes (NO -I reversal!):
  - W_{6^7}(1,3,6,6,0,0,0)/Z7 (39,732v, seeded from shifted 3,320 + 40% cold!)
  - W_{6^7}(1,3,6,0,0,0,0)/Z7 (39,736v, seeded from best 5^7 1360000/Z7 + 50% cold!)
"""
import json
import os
import subprocess
import time

BASE  = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
TMP   = f"{BASE}/.tmp_work_wa"
FEEDS = f"{BASE}/feeds"
BIN_CSR = f"{TMP}/s23c2_highN_weighted_csr_forge"
BIN_Z7  = f"{TMP}/c7_d7_z7_quotient_superfluid_forge"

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


def main():
    res = []
    # 1. All 10 SMEM .qgraph coherent (1,3,6) d=7 feeds
    qjobs = [
        ("c7_7_W57_coh_Z7Z2_6136000", 512, 48, 60000, 3906, 23701),
        ("c7_7_W57_coh_Z7_6136000",   256, 48, 60000, 3906, 23702),
        ("c7_7_W57_coh_Z7Z2_1360600", 512, 48, 60000, 3906, 23703),
        ("c7_7_W57_coh_Z7_1360600",   256, 48, 60000, 3906, 23704),
        ("c7_7_W57_coh_Z7Z2_1361600", 512, 48, 60000, 3906, 23705),
        ("c7_7_W57_coh_Z7_1361600",   256, 48, 60000, 3906, 23706),
        ("c7_7_W57_coh_Z7Z2_1360000", 512, 48, 60000, 3906, 23707),
        ("c7_7_W57_coh_Z7_1360000",   256, 48, 60000, 3906, 23708),
        ("c7_7_W67_coh_Z7Z2_1366000", 192, 48, 50000, 3906, 23709),
        ("c7_7_W67_coh_Z7Z2_1360000", 192, 48, 50000, 3906, 23710),
    ]
    for nm, B_val, rds, stp, tgt, sd in qjobs:
        qp = f"{FEEDS}/{nm}.qgraph"
        mp = f"{FEEDS}/{nm}.meta.json"
        if not os.path.exists(qp):
            print(f"  [SKIP] missing {qp}", flush=True)
            continue
        out = f"{BASE}/witness_wa_s23c2_d7_{nm}.json"
        cmd = [
            BIN_CSR, "--qgraph", qp, "--B", str(B_val), "--rounds", str(rds), "--steps", str(stp),
            "--scan-div", "1", "--target", str(tgt), "--seed", str(sd), "--out", out,
        ]
        # Attach seed_ids if meta has them (e.g. W67_coh_Z7Z2_1366000!)
        if os.path.exists(mp):
            md = json.load(open(mp))
            if md.get("seed_ids"):
                sf = f"{TMP}/seed_{nm}.txt"
                with open(sf, "w") as f: f.write(" ".join(map(str, md["seed_ids"])) + "\n")
                cmd += ["--seed-ids", sf, "--cold-pct", "40"]
        res.append(run_job(f"S23C2_d7_{nm}", cmd, out))

    # 2. Relaxed coherent W_{6^7}/Z_7 (39,732v & 39,736v — NO -I reversal!) via zero-CSR C_7^7/Z_7 forge!
    for nm, sd_val in [
        ("c7_7_W67_coh_Z7_1366000", 23721),
        ("c7_7_W67_coh_Z7_1360000", 23722),
    ]:
        mp = f"{FEEDS}/{nm}.meta.json"
        if not os.path.exists(mp):
            continue
        md = json.load(open(mp))
        mf = f"{TMP}/mask_{nm}.txt"
        with open(mf, "w") as f:
            for r in md["rep_x"]:
                f.write(" ".join(map(str, r)) + "\n")
        out_p = f"{BASE}/witness_wa_s23c2_d7_{nm}"
        cmd = [
            BIN_Z7, "--mask-file", mf, "--B", "256", "--rounds", "40", "--steps", "14000",
            "--scan-div", "1", "--target", "3906", "--seed", str(sd_val), "--out", out_p,
        ]
        if md.get("seed_ids"):
            sf = f"{TMP}/seed_{nm}_reps.txt"
            with open(sf, "w") as f:
                for idx in md["seed_ids"]:
                    f.write(" ".join(map(str, md["rep_x"][idx])) + "\n")
            cmd += ["--seed-files", sf, "--cold-pct", "40"]
        else:
            cmd += ["--cold-pct", "100"]
        res.append(run_job(f"S23C2_d7_{nm}_Z7", cmd, out_p + ".json"))

    with open(f"{BASE}/wa_s23c2_wave3_d7_coherent_results.json", "w") as f:
        json.dump(res, f, indent=2)
    print(f"\n[WAVE 3 COHERENT d=7 COMPLETE] {len(res)} runs saved.", flush=True)


if __name__ == "__main__":
    main()
