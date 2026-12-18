#!/usr/bin/env python3
"""Round 2B: Fine-granularity d=7 k=1 (|L|=7, N_cosets=117649) + d=8 Track 1 PGL(2,7)/AGL(3,2)/7+1."""
import os
import subprocess
import sys
import time
from track1_groups import (
    write_gens,
    sign_cocycles_h1,
    gen_pgl2,
    gen_psl2,
    gen_psl2_7_fano,
    gen_agl3_2_on8,
)
from run_track1_probe import lift_perms, neg_id_gen, embed_block
from decode_coset_and_check import decode_coset_solution

BASE = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits"
ENGINE = os.path.join(BASE, "a2_engine")
DEEP = os.path.join(BASE, "coset_deep")
RES = os.path.join(BASE, "results")


def run_d7_k1():
    print("\n=== Round 2B: d=7, k=1 (|L|=7, N_cosets=117649) ===")
    cands = [
        [1, 1, 2, 2, 2, 3, 3],
        [1, 2, 2, 2, 3, 3, 3],
        [1, 1, 1, 2, 2, 3, 3],
        [1, 1, 2, 2, 3, 3, 3],
        [1, 2, 2, 3, 3, 3, 3],
        [1, 1, 1, 2, 3, 3, 3],
    ]
    best_m = 0
    for idx, v in enumerate(cands):
        P_flat = []
        for i in range(6):
            row = [(-v[i + 1]) % 7, 0, 0, 0, 0, 0, 0]
            row[i + 1] = 1
            P_flat.extend(row)
        pfile = os.path.join(RES, f"P_d7_k1_{idx}.txt")
        gfile = os.path.join(RES, f"G_d7_k1_{idx}.a2gr")
        rfile = os.path.join(RES, f"R_d7_k1_{idx}.reps")
        with open(pfile, "w") as f:
            f.write(" ".join(str(x) for x in P_flat) + "\n")
        t0 = time.time()
        gp = subprocess.run([ENGINE, "coset_graph", "7", "1", pfile, gfile, "10"], capture_output=True, text=True, check=True)
        deg = [kv.split("=")[1] for kv in gp.stdout.split() if kv.startswith("deg_sp=")][0]
        dp = subprocess.run([DEEP, gfile, "4000", str(2000 + idx), rfile, "10"], capture_output=True, text=True, check=True)
        dparts = dict(kv.split("=") for kv in dp.stdout.split() if "=" in kv)
        wt = int(dparts["best_wt"])
        cosets = int(dparts["num_selected"])
        print(f"  [d=7 k=1] v={v} deg_sp={deg} -> cosets={cosets} M={wt} ({time.time()-t0:.1f}s)")
        try:
            os.remove(gfile)
        except OSError:
            pass
        if wt > best_m:
            best_m = wt
            sol = [int(x) for x in open(rfile).read().split()]
            decode_coset_solution(7, 1, P_flat, sol, os.path.join(RES, f"decoded_coset_d7_k1_M{wt}"), meta={"v": v, "cosets": cosets})
    print(f">>> Best d=7, k=1: M={best_m}")


def run_d8_t1():
    print("\n=== Round 2B: d=8 Track 1 Non-Abelian Orbits (5,764,801 verts) ===")
    cases = []
    for name, pg in [
        ("PGL2_7", gen_pgl2(7)),
        ("PSL2_7_8pt", gen_psl2(7)),
        ("AGL3_2", gen_agl3_2_on8()),
    ]:
        for mask, lg in sign_cocycles_h1(pg, 8, max_order=2000):
            cases.append((f"{name}_s{mask}", lg))
            cases.append((f"{name}_s{mask}_neg", lg + [neg_id_gen(8)]))
    # 7+1 asymmetric: PSL2_7 on 0..6 + free 7!
    for mask, lg7 in sign_cocycles_h1(gen_psl2_7_fano(), 7):
        cases.append((f"PSL2_7_7p1_free_s{mask}", embed_block(lg7, 7, [], 1)))

    best_m = 0
    for tag, gens in cases:
        gfile = os.path.join(RES, f"r2_d8_{tag}.gens")
        graph_file = os.path.join(RES, f"r2_d8_{tag}.a2gr")
        reps_file = os.path.join(RES, f"r2_d8_{tag}.reps")
        write_gens(gens, 8, gfile)
        t0 = time.time()
        p = subprocess.run([ENGINE, "orbit", "8", gfile, graph_file, "25000", "10"], capture_output=True, text=True)
        if p.returncode != 0:
            print(f"[SKIP] d=8 {tag}: {p.stderr.strip()}")
            continue
        parts = dict(kv.split("=") for kv in p.stdout.split()[1:] if "=" in kv)
        surv_m = int(parts["surv_orbits"])
        H_ord = int(parts["|H|"])
        edges = int(parts["edges"])
        if surv_m == 0 or surv_m > 35000:
            print(f"[SKIP_SIZE] d=8 {tag:24s} |H|={H_ord} surv_m={surv_m}")
            try:
                os.remove(graph_file)
            except OSError:
                pass
            continue
        dp = subprocess.run([DEEP, graph_file, "4000", "3000", reps_file, "10"], capture_output=True, text=True, check=True)
        dparts = dict(kv.split("=") for kv in dp.stdout.split() if "=" in kv)
        obj = int(dparts["best_wt"])
        nsel = int(dparts["num_selected"])
        print(f"[R2 T1 d=8] {tag:24s} |H|={H_ord:4d} M_orb={surv_m:5d} E={edges:8d} -> obj={obj:5d} (sel={nsel}, {time.time()-t0:.1f}s)")
        try:
            os.remove(graph_file)
        except OSError:
            pass
        if obj > best_m:
            best_m = obj
        if obj >= 9000:
            dec_file = os.path.join(RES, f"decoded_r2_d8_{tag}_M{obj}.txt")
            subprocess.run([ENGINE, "decode_orbit", "8", gfile, reps_file, dec_file, "25000"], check=True)
    print(f">>> Best d=8 Track 1: M={best_m}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "d7k1"):
        run_d7_k1()
    if mode in ("all", "d8t1"):
        run_d8_t1()
