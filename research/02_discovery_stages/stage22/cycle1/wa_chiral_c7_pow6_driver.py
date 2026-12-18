#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Cross-Pollinated Chiral Frobenius Aff(F_7) C_7^6 GPU Forge Driver:
Converts Wedge B's chiral_c7_pow6_feeds/*.qgraph to .gbin and hammers all open
Frobenius/Order-49 quotients on RTX 4090 via orbit_superfluid_tabu_6k targeting
alpha(C_7^6) >= 1,110 (53*21 = 1,113, 23*49 = 1,127, 27*42 = 1,134)!
"""
import glob, json, math, os, struct, subprocess, sys, time
import numpy as np

SRC_DIR = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/chiral_c7_pow6_feeds"
TMP_DIR = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wa"
DST_DIR = os.path.join(TMP_DIR, "graphs_chiral6")
BIN = os.path.join(TMP_DIR, "orbit_superfluid_tabu_6k")
OUT_JSON = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wa_chiral_c7_pow6_results.json"


def convert_all():
    os.makedirs(DST_DIR, exist_ok=True)
    manifest = []
    for qp in sorted(glob.glob(f"{SRC_DIR}/*.qgraph")):
        name = os.path.basename(qp).replace(".qgraph", "")
        if name.startswith("F294_") or name.startswith("F147_"):
            continue  # already proved OPT <= 980 by Wedge B
        with open(qp) as f:
            hdr = f.readline().split()
            n, m_edges, n_clq, order = map(int, hdr)
            weights = list(map(int, f.readline().split()))
            assert len(weights) == n
            W = (n + 63) // 64
            adj_bits = np.zeros((n, W), dtype=np.uint64)
            for _ in range(m_edges):
                u, v = map(int, f.readline().split())
                if u != v:
                    adj_bits[u, v >> 6] |= (np.uint64(1) << np.uint64(v & 63))
                    adj_bits[v, u >> 6] |= (np.uint64(1) << np.uint64(u & 63))
        g = 0
        for w in weights:
            g = math.gcd(g, w)
        w_red = [w // g for w in weights]
        out_p = os.path.join(DST_DIR, f"{name}.gbin")
        with open(out_p, "wb") as f:
            f.write(struct.pack("<iii", n, W, 0))
            np.array(w_red, dtype=np.int32).tofile(f)
            adj_bits.tofile(f)
        target_red = (1110 + g - 1) // g
        rec = {
            "name": name, "n": n, "m_edges": m_edges, "order": order,
            "gcd": g, "w_max_red": max(w_red), "target_red": target_red,
            "target_actual": target_red * g, "path": out_p,
            "meta_path": qp.replace(".qgraph", ".meta.json"),
        }
        manifest.append(rec)
        print(f"  [CONVERTED] {name:20s}: n={n:4d}, m={m_edges:7d}, gcd={g:2d}, "
              f"w_max_red={max(w_red)}, target={target_red} (={target_red*g})", flush=True)
    with open(os.path.join(DST_DIR, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"Total converted: {len(manifest)} open chiral d=6 quotients.", flush=True)
    return manifest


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


def run_gpu_sweep():
    manifest = json.load(open(os.path.join(DST_DIR, "manifest.json")))
    t0 = time.time()
    results = []
    # Prioritize L49 (unweighted 2401v, 23*49=1127!), F42, F84, then F21 (4851v)!
    priority = {"L49": 0, "F42": 1, "F84": 2, "F21": 3}
    manifest.sort(key=lambda r: (priority.get(r["name"].split("_")[0], 9), r["n"]))

    print(f"\n=== RTX 4090 CHIRAL FROBENIUS C_7^6 STRIKE ({len(manifest)} QUOTIENTS, TARGET >= 1,110) ===", flush=True)
    for idx, rec in enumerate(manifest):
        name = rec["name"]
        out_w = os.path.join(TMP_DIR, f"chiral6_{name}_best.txt")
        rounds = 35 if rec["n"] <= 2500 else 25
        steps = 80000
        basins = 512
        t1 = time.time()
        p = subprocess.run(
            [BIN, rec["path"], "--basins", str(basins), "--rounds", str(rounds),
             "--steps", str(steps), "--target", str(rec["target_red"]),
             "--seed", str(66000 + idx), "--out", out_w],
            capture_output=True, text=True, check=True,
        )
        best_red, best_S, conf = parse_final(p.stdout)
        best_actual = best_red * rec["gcd"]
        dt = time.time() - t1
        row = dict(rec)
        row.update({
            "best_red": best_red, "best_actual": best_actual,
            "best_S": best_S, "conflicts": conf, "sec": round(dt, 2),
        })
        tag = "  *** WORLD RECORD >= 1,110!! ***" if best_actual >= 1110 else ("  [HOT >= 1,078]" if best_actual >= 1078 else "")
        print(f"  [{idx+1:2d}/{len(manifest)}] {name:20s} n={rec['n']:4d} -> best={best_actual:4d} "
              f"({best_red}*{rec['gcd']}, |S|={best_S}, conf={conf}) in {dt:.1f}s{tag}", flush=True)

        # If >= 1,078 and < 1,110, run an extra 2.56B-op deep seed!
        if 1078 <= best_actual < 1110:
            print(f"    -> Promoting {name} to extra deep 50-round strike!", flush=True)
            p2 = subprocess.run(
                [BIN, rec["path"], "--basins", "512", "--rounds", "50",
                 "--steps", "100000", "--target", str(rec["target_red"]),
                 "--seed", str(77000 + idx), "--out", out_w + ".deep"],
                capture_output=True, text=True, check=True,
            )
            d_red, d_S, d_c = parse_final(p2.stdout)
            d_act = d_red * rec["gcd"]
            row["deep_actual"] = d_act
            if d_act > best_actual:
                row["best_actual"] = d_act
                row["best_red"] = d_red
                row["best_S"] = d_S
                os.replace(out_w + ".deep", out_w)
            print(f"    -> Deep result: {d_act} ({d_red}*{rec['gcd']})", flush=True)

        results.append(row)
        with open(OUT_JSON, "w") as f:
            json.dump({"elapsed_sec": round(time.time() - t0, 2), "results": results}, f, indent=2)

    mx = max(x["best_actual"] for x in results)
    print(f"\nChiral C_7^6 strike complete in {time.time() - t0:.1f}s. Best = {mx}", flush=True)


if __name__ == "__main__":
    if "--convert-only" in sys.argv:
        convert_all()
    else:
        if not os.path.isfile(os.path.join(DST_DIR, "manifest.json")):
            convert_all()
        run_gpu_sweep()
