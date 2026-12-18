#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge A Rocket Strike (Cross-Pollinated from Wedge B #477):
1. High-d irreducible linear quotients (d=7 [7,3]_7 targeting M=11 -> 3,773 > 3,686 & M=12 -> 4,116 > Wave26^7;
   d=8 [8,4]_7 targeting M=6 -> 14,406 > Wave26^8) via RTX 4090 Superfluid Tabu!
2. 100% Asymmetric 5-Plane Sheared Waveguide Boxes of C_7^5:
   - c7_5_W55555_3125v (3,125v, avg_deg 37.6) -> targeting alpha(C_7^5) >= 368!
   - c7_5_W55566_4500v (4,500v, avg_deg 57.5) -> targeting alpha(C_7^5) >= 368!
   - c7_5_W555_6125v   (6,125v, avg_deg 79.8) -> targeting alpha(C_7^5) >= 368!
"""
import json, os, subprocess, time

TMP = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wa"
BIN = os.path.join(TMP, "orbit_superfluid_tabu_6k")
MAN = json.load(open(os.path.join(TMP, "graphs_rocket", "manifest.json")))
OUT = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wa_rocket_strike_results.json"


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
    # Order: d7/d8 linquot first (instant world-record shots!), then W55555, W55566, W555!
    ordered = [r for r in MAN if r["group"] == "linquot"] + [r for r in MAN if r["group"] == "wgbox"]
    results = []

    print(f"=== RTX 4090 ROCKET STRIKE ({len(ordered)} TARGETS) ===", flush=True)
    for idx, rec in enumerate(ordered):
        name = rec["name"]
        grp = rec["group"]
        if grp == "linquot":
            if "d7_k3" in name:
                target = 12   # 11 -> 3,773 (+87 record!), 12 -> 4,116 (Wave 27!)
                rounds, steps, basins = 35, 80000, 512
            else:
                target = 6    # 6 -> 14,406 (Wave 27!)
                rounds, steps, basins = 25, 80000, 512
        else:
            target = 368      # 368 -> Instant Wave 27!
            rounds, steps, basins = 45, 100000, 512

        out_w = os.path.join(TMP, f"rocket_{name}_best.txt")
        t1 = time.time()
        p = subprocess.run(
            [BIN, rec["path"], "--basins", str(basins), "--rounds", str(rounds),
             "--steps", str(steps), "--target", str(target),
             "--seed", str(88000 + idx), "--out", out_w],
            capture_output=True, text=True, check=True,
        )
        best_red, best_S, conf = parse_final(p.stdout)
        best_actual = best_red * rec["gcd"]
        dt = time.time() - t1

        # Print trajectory highlights
        for ln in p.stdout.splitlines():
            if "NEW BEST" in ln or "TARGET" in ln or "FINAL VERIFY" in ln:
                print(f"    {ln}", flush=True)

        row = dict(rec)
        row.update({
            "target": target, "best_red": best_red, "best_actual": best_actual,
            "best_S": best_S, "conflicts": conf, "sec": round(dt, 2),
        })
        hit = (
            ("d7_k3" in name and best_red >= 11)
            or ("d8_k4" in name and best_red >= 6)
            or (grp == "wgbox" and best_red >= 368)
        )
        tag = "  *** WORLD RECORD / WAVE 27 BREAKTHROUGH!! ***" if hit else ""
        print(f"  [{idx+1}/{len(ordered)}] {name:34s} -> best={best_actual} ({best_red}*{rec['gcd']}, conf={conf}) in {dt:.1f}s{tag}", flush=True)
        results.append(row)
        with open(OUT, "w") as f:
            json.dump({"elapsed_sec": round(time.time() - t0, 2), "results": results}, f, indent=2)

    print(f"\nRocket strike complete in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
