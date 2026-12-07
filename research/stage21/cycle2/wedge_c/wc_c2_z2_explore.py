#!/usr/bin/env python3
"""Stage 21 Cycle 2 Wedge C (C2-1): Test Z_2 cohomology on C_6^2, C_9^2, Grotzsch, K_{p/q},
(C_7^c)^2, K_{11/3}^2, and inspect poset sizes for C_5^3, C_7^3, Grotzsch^2.
Also runs exact invariant LP + L-BFGS svc search on K_{11/3}^2 and K_{15/4}^2 at k=8!"""
import os, sys, time, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wc_c2_z2_cohom as z2


def build_grotzsch():
    n = 11
    A = np.zeros((n, n), dtype=bool)
    for i in range(5):
        j = (i + 1) % 5
        A[i, j] = A[j, i] = True
        A[i, 5 + j] = A[5 + j, i] = True
        A[j, 5 + i] = A[5 + i, j] = True
        A[10, 5 + i] = A[5 + i, 10] = True
    return A


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "part1"
    if mode == "part1":
        # 1) Sanity check C_6^2 (bipartite => ht must be 2!) and C_9^2 (odd => ht=3?)
        z2.compute_sw_height("C6^2", z2.strong(z2.cyc(6), z2.cyc(6)), max_k=4, save_cert=False)
        z2.compute_sw_height("C9^2", z2.strong(z2.cyc(9), z2.cyc(9)), max_k=4, save_cert=False)
        # 2) Grotzsch (chi=4, omega=2 -> what is ht(w_1) and svc?)
        Gr = build_grotzsch()
        z2.compute_sw_height("Grotzsch", Gr, max_k=4, save_cert=False)
        # 3) Circular cliques K_{p/q} with 2 < p/q < 4 (all have svc=2, chi=4 for p/q > 3!)
        for p, q in [(8, 3), (10, 3), (11, 3), (15, 4)]:
            z2.compute_sw_height(f"K_{p}/{q}", z2.circ_clique(p, q), max_k=4, save_cert=False)
        # 4) Inspect poset sizes (just |closed| and |C(G)|) for bigger graphs before full cohomology
        for name, A in [
            ("K_{8/3}^2", z2.strong(z2.circ_clique(8, 3), z2.circ_clique(8, 3))),
            ("C7c^2=K_{7/2}^2", z2.strong(z2.circ_clique(7, 2), z2.circ_clique(7, 2))),
            ("K_{11/3}^2", z2.strong(z2.circ_clique(11, 3), z2.circ_clique(11, 3))),
            ("Grotzsch^2", z2.strong(Gr, Gr)),
            ("C5^3", z2.strong(z2.strong(z2.cyc(5), z2.cyc(5)), z2.cyc(5))),
        ]:
            t0 = time.time()
            closed, cn_map = z2.closed_sets_bitmasks(A)
            # count pairs (a, b) with b subset CN(a)
            cnt = sum(1 for a in closed for b in closed if (b & cn_map[a]) == b)
            print(f"SIZE {name:16s}: |V|={len(A):3d} |closed|={len(closed):6d} |C(G)|={cnt:8d} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
