#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge A Strike A1-2:
1. Deep Z_5 push (2.05B ops) targeting alpha_{Z_5}(C_7^5) >= 368 (73*5+3 or 74*5=370).
2. Full GPU Superfluid Tabu sweep over all 38 top open Order-12 (incl. 3+2 non-axis-fixing),
   Order-8, and Order-4 B_5 classes, auto-promoting any >= 345 class to 2.05B ops!
"""
import json, os, subprocess, time

BIN = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wa/orbit_superfluid_tabu"
TMP = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wa"
OUT = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wa_b5_open_sweep.json"


def parse_final(stdout_txt):
    best_W, best_S, conf = 0, 0, -1
    for ln in stdout_txt.splitlines():
        if ln.startswith("[FINAL VERIFY]"):
            for tok in ln.replace(",", "").split():
                if tok.startswith("best_W="):
                    best_W = int(tok.split("=")[1])
                elif tok.startswith("|S|="):
                    best_S = int(tok.split("=")[1])
                elif tok.startswith("conflicts="):
                    conf = int(tok.split("=")[1])
    return best_W, best_S, conf


def main():
    t0 = time.time()
    print("=== DEEP Z_5 PUSH (target 368, 2.05B ops) ===", flush=True)
    r = subprocess.run(
        [BIN, f"{TMP}/graphs/z5_ctrl.gbin", "--basins", "512", "--rounds", "40",
         "--steps", "100000", "--target", "368", "--seed", "55501",
         "--out", f"{TMP}/z5_deep368_best.txt"],
        capture_output=True, text=True, check=True,
    )
    for ln in r.stdout.splitlines():
        if "NEW BEST" in ln or "FINAL VERIFY" in ln or "TARGET" in ln or "rd= 40" in ln:
            print(" ", ln, flush=True)
    z5_W, z5_S, z5_c = parse_final(r.stdout)

    manifest = json.load(open(f"{TMP}/b5_open_manifest.json"))
    results = []
    print(f"\n=== SWEEPING ALL {len(manifest)} OPEN ORDER-12/8/4 B_5 CLASSES ===", flush=True)
    for idx, rec in enumerate(manifest):
        name = rec["name"]
        out_w = f"{TMP}/best_{name}.txt"
        t1 = time.time()
        p = subprocess.run(
            [BIN, rec["path"], "--basins", "256", "--rounds", "15",
             "--steps", "60000", "--target", "368", "--seed", str(22000 + idx),
             "--out", out_w],
            capture_output=True, text=True, check=True,
        )
        best_W, best_S, conf = parse_final(p.stdout)
        dt = time.time() - t1
        row = dict(rec)
        row.update({"best_W": best_W, "best_S": best_S, "conflicts": conf, "sec": round(dt, 2)})
        tag = "  *** >=368 HIT!! ***" if best_W >= 368 else ("  [>=345 PROMOTE!]" if best_W >= 345 else "")
        print(f"  [{idx+1:2d}/{len(manifest)}] ord={rec['order']:2d} cls={rec['cls_id']:3d} "
              f"split={rec['split']} n={rec['n']:4d} lp={rec['lp_ub']:6.1f} -> "
              f"best_W={best_W} (|S|={best_S}, conf={conf}) in {dt:.1f}s{tag}", flush=True)

        if best_W >= 345 and best_W < 368:
            print(f"    -> Promoting {name} to 2.05B-op deep strike!", flush=True)
            p2 = subprocess.run(
                [BIN, rec["path"], "--basins", "512", "--rounds", "40",
                 "--steps", "100000", "--target", "368", "--seed", str(99000 + idx),
                 "--out", out_w],
                capture_output=True, text=True, check=True,
            )
            for ln in p2.stdout.splitlines():
                if "NEW BEST" in ln or "FINAL VERIFY" in ln or "TARGET" in ln:
                    print("     ", ln, flush=True)
            dW, dS, dc = parse_final(p2.stdout)
            row["deep_best_W"] = dW
            row["deep_best_S"] = dS
            row["deep_conflicts"] = dc
            if dW > row["best_W"]:
                row["best_W"] = dW
                row["best_S"] = dS
                row["conflicts"] = dc

        results.append(row)
        with open(OUT, "w") as f:
            json.dump({
                "elapsed_sec": round(time.time() - t0, 2),
                "z5_deep": {"best_W": z5_W, "best_S": z5_S, "conflicts": z5_c},
                "results": results,
            }, f, indent=2)

    mx = max(x["best_W"] for x in results)
    print(f"\nSweep complete in {time.time() - t0:.1f}s. Max open B_5 best_W = {mx}", flush=True)


if __name__ == "__main__":
    main()
