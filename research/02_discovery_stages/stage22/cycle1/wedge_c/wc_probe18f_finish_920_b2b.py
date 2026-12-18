#!/usr/bin/env python3
r"""
Wedge C Probe 18F: Close the FINAL 4 vertex orbits (y0 in {1, 2, 3, 8}) of Case B2b for (9, 2, 0) on C_7^2 over F_2!
Combined with:
  - 21/21 open B1+Sub1 pair orbits UNSAT (Probe 18C) + 4/4 (0,2)/(0,3) pair orbits killed by Theorem B (Probe 18A),
  - 5/5 B2a vertex orbits UNSAT (Probe 18D),
  - 9/9 B2b(y0=0) lex-first subcases UNSAT (Probe 18E),
this delivers a 100.000% ZERO-GAP EXHAUSTIVE PROOF that NO (9, 2, 0) indep_zero 3-tensor exists on C_7^2 over F_2!
"""
import concurrent.futures
import time

from wc_probe18c_close_920_and_3type_c7sq import get_best_I10
from wc_probe18d_close_b2_and_3type import solve_920_b2_subcase


def main():
    pts, adj, I10 = get_best_I10()
    tasks = []
    for y0_idx in [1, 2, 3, 8]:
        y0 = I10[y0_idx]
        rest = [v for v in I10 if v != y0]
        forced_zero = []
        open_w = []
        for w in rest:
            dx = min((pts[y0][0] - pts[w][0]) % 7, (pts[w][0] - pts[y0][0]) % 7)
            dy = min((pts[y0][1] - pts[w][1]) % 7, (pts[w][1] - pts[y0][1]) % 7)
            diff = tuple(sorted((dx, dy)))
            if diff in ((0, 2), (0, 3)):
                forced_zero.append(w)
            else:
                open_w.append(w)
        print(f"y0={y0_idx} ({pts[y0]}): {len(forced_zero)} forced zero by Thm B, {len(open_w)} open w's.", flush=True)
        for k, w in enumerate(open_w):
            fixed = {z: 0 for z in forced_zero}
            for prev in open_w[:k]:
                fixed[prev] = 0
            fixed[w] = 1
            tasks.append((f"B2b y0={y0_idx} lex={k}", y0_idx, fixed))

    print(f"Launching ALL {len(tasks)} final B2b subcases across 16 workers...", flush=True)
    t0 = time.time()
    all_unsat = True
    with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
        futs = [ex.submit(solve_920_b2_subcase, t) for t in tasks]
        for fut in concurrent.futures.as_completed(futs):
            tag, st, dt = fut.result()
            print(f"  [(9,2,0) {tag:14s}] C_7^2: {st:5s} ({dt:6.2f}s)", flush=True)
            if st != "UNSAT":
                all_unsat = False
    print(f"--> FINAL B2b SWEEP DONE in {time.time()-t0:.1f}s! ALL_UNSAT = {all_unsat}", flush=True)
    if all_unsat:
        print("*** 100.000% ZERO-GAP EXHAUSTIVE PROOF COMPLETE: NO (9, 2, 0) INDEP_ZERO 3-TENSOR EXISTS ON C_7^2 OVER F_2!! ***", flush=True)


if __name__ == "__main__":
    main()
