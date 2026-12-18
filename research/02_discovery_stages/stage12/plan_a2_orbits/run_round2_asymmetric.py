#!/usr/bin/env python3
"""Round 2 Track 1 Asymmetric / Low-Order Non-Abelian Orbit Sweep using coset_deep CSR solver."""
import os
import subprocess
import sys
import time
from track1_groups import (
    write_gens,
    sign_cocycles_h1,
    gen_cyclic,
    gen_dihedral,
    gen_agl1,
    gen_f21_on7,
    gen_psl2,
)
from run_track1_probe import (
    lift_perms,
    embed_block,
    embed_coupled_sign,
    perm_parity,
    gen_s3_wr_c2_on6,
)
from verify_witness import verify_points

BASE = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits"
ENGINE = os.path.join(BASE, "a2_engine")
DEEP = os.path.join(BASE, "coset_deep")
RES = os.path.join(BASE, "results")


def run_deep_case(d, tag, gens, iters=6000, decode_thresh=0):
    gfile = os.path.join(RES, f"r2_d{d}_{tag}.gens")
    graph_file = os.path.join(RES, f"r2_d{d}_{tag}.a2gr")
    reps_file = os.path.join(RES, f"r2_d{d}_{tag}.reps")
    write_gens(gens, d, gfile)
    p = subprocess.run(
        [ENGINE, "orbit", str(d), gfile, graph_file, "25000", "10"],
        capture_output=True,
        text=True,
    )
    if p.returncode != 0:
        print(f"[SKIP] d={d} {tag}: {p.stderr.strip()}")
        return None
    parts = dict(kv.split("=") for kv in p.stdout.split()[1:] if "=" in kv)
    surv_m = int(parts["surv_orbits"])
    surv_wt = int(parts["surv_wt"])
    H_ord = int(parts["|H|"])
    edges = int(parts["edges"])
    is_ab = int(parts["abelian"])
    if surv_m == 0 or surv_m > 45000:
        print(f"[SKIP_SIZE] d={d} {tag:26s} |H|={H_ord} surv_m={surv_m}")
        return None

    t0 = time.time()
    dp = subprocess.run(
        [DEEP, graph_file, str(iters), "777", reps_file, "10"],
        capture_output=True,
        text=True,
        check=True,
    )
    # parse best_wt=...
    dparts = dict(kv.split("=") for kv in dp.stdout.split() if "=" in kv)
    obj = int(dparts["best_wt"])
    nsel = int(dparts["num_selected"])
    print(
        f"[R2 T1 d={d}] {tag:26s} |H|={H_ord:3d} ab={is_ab} M_orb={surv_m:5d} "
        f"E={edges:8d} -> obj={obj:5d} (sel={nsel}, {time.time()-t0:.1f}s)"
    )
    try:
        os.remove(graph_file)
    except OSError:
        pass
    if obj >= decode_thresh:
        dec_file = os.path.join(RES, f"decoded_r2_d{d}_{tag}_M{obj}.txt")
        subprocess.run(
            [ENGINE, "decode_orbit", str(d), gfile, reps_file, dec_file, "25000"],
            check=True,
        )
    return obj


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "d6"):
        print("\n=== Round 2 Track 1 d=6 Asymmetric / Low-Order Groups ===")
        cases6 = []
        # 5+1: C5, D5, F20 on coords 0..4 + FREE axis 5 (no -I!)
        cases6.append(("C5p1_free", embed_block(lift_perms(gen_cyclic(5), 5), 5, [], 1)))
        for mask, lg5 in sign_cocycles_h1(gen_dihedral(5), 5):
            cases6.append((f"D5p1_free_s{mask}", embed_block(lg5, 5, [], 1)))
        for mask, lg5 in sign_cocycles_h1(gen_agl1(5), 5):
            cases6.append((f"F20p1_free_s{mask}", embed_block(lg5, 5, [], 1)))
        # 4+2: D4, A4, S4 on 0..3 + FREE 4,5
        for name, pg in [("D4", gen_dihedral(4)), ("A4", [(1,2,0,3),(1,0,3,2)]), ("S4", [(1,2,3,0),(1,0,2,3)])]:
            for mask, lg4 in sign_cocycles_h1(pg, 4):
                cases6.append((f"{name}p2_free_s{mask}", embed_block(lg4, 4, [], 2)))
        # 6D transitive low-order: S3 on 6 pts (2 blocks), A4 on 6 pts (edges of K4)
        s3_on6 = [(1, 2, 0, 4, 5, 3), (1, 0, 2, 4, 3, 5)]
        for mask, lg6 in sign_cocycles_h1(s3_on6, 6):
            cases6.append((f"S3diag6_s{mask}", lg6))
        # A4 acting transitively on 6 edges of K4: {01,02,03,12,13,23}
        # Perm (0,1,2) -> (01->12->20, 03->13->23) = (3,0,4,1,5,2)? Let's build cleanly:
        edges = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
        eidx = {e: i for i, e in enumerate(edges)}
        def edge_perm(vp):
            res = []
            for a, b in edges:
                na, nb = vp[a], vp[b]
                if na > nb: na, nb = nb, na
                res.append(eidx[(na, nb)])
            return tuple(res)
        a4_on6 = [edge_perm((1,2,0,3)), edge_perm((1,0,3,2))]
        s4_on6 = [edge_perm((1,2,3,0)), edge_perm((1,0,2,3))]
        for name, pg in [("A4_K4edges", a4_on6), ("S4_K4edges", s4_on6)]:
            for mask, lg6 in sign_cocycles_h1(pg, 6):
                cases6.append((f"{name}_s{mask}", lg6))
        # S3wrC2_s2 (which got 965) deeper!
        for mask, lg6 in sign_cocycles_h1(gen_s3_wr_c2_on6(), 6):
            if mask == 2:
                cases6.append(("S3wrC2_s2_deep", lg6))

        best6 = 0
        for tag, gens in cases6:
            obj = run_deep_case(6, tag, gens, iters=6000, decode_thresh=1050)
            if obj and obj > best6:
                best6 = obj
        print(f">>> Round 2 d=6 Best: {best6}")

    if mode in ("all", "d7"):
        print("\n=== Round 2 Track 1 d=7 Asymmetric / Low-Order Groups ===")
        cases7 = []
        # F21_s0 (which had 34,545 orbits!) and D7
        cases7.append(("F21_s0_deep", lift_perms(gen_f21_on7(), 7)))
        for mask, lg7 in sign_cocycles_h1(gen_dihedral(7), 7):
            cases7.append((f"D7_s{mask}", lg7))
        # 6+1 asymmetric (free axis 6!)
        for mask, lg6 in sign_cocycles_h1(gen_s3_wr_c2_on6(), 6):
            if mask in (0, 2):
                cases7.append((f"S3wrC2_6p1_free_s{mask}", embed_block(lg6, 6, [], 1)))
        for mask, lg6 in sign_cocycles_h1(gen_psl2(5), 6):
            if mask == 1:
                cases7.append(("PSL2_5_6p1_free_s1", embed_block(lg6, 6, [], 1)))
        for mask, lg6 in sign_cocycles_h1(gen_dihedral(6), 6):
            cases7.append((f"D6_6p1_free_s{mask}", embed_block(lg6, 6, [], 1)))
        # 5+2 asymmetric (free axes 5,6!)
        for mask, lg5 in sign_cocycles_h1(gen_agl1(5), 5):
            cases7.append((f"F20_5p2_free_s{mask}", embed_block(lg5, 5, [], 2)))

        best7 = 0
        for tag, gens in cases7:
            obj = run_deep_case(7, tag, gens, iters=5000, decode_thresh=3500)
            if obj and obj > best7:
                best7 = obj
        print(f">>> Round 2 d=7 Best: {best7}")


if __name__ == "__main__":
    main()
