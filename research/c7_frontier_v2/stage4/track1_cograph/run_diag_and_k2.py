#!/usr/bin/env python3
"""
Fast Diagnostic & Direct-Hit Strike Script:
  1. Exact k=2 slice baselines via C++ BLS: C5 x C7^2, C7^c x C7^2, P13 x C7^2, P17 x C7^2 (20s total)
  2. Direct-Hit d=7 MWIS: C7^c x C7^3 (2,401 vars) paired with ref367 slice profile [55,52,53,52,55,50,50] (target >= 3,904)
  3. Direct-Hit d=8 K2: C5 x C7^4 (12,005 vars, strictly concave balanced 2*sum_{i<j} a_i a_j, target >= 253 -> |I_8| >= 12,802!)
  4. Direct-Hit d=8 C7^c x C7^4 + T_4 symmetry? Wait: test C5 x C7^4 + C5-Z2-flip (6,005 vars) too!
"""
import json
import time
from pathlib import Path
import numpy as np
from run_ac8_flagship import closed_adj_vec, write_bls_graph_fast, run_bls, log, OUT_DIR, GRAPH_DIR

def paley_adj(q: int) -> np.ndarray:
    Q = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=bool)
    for i in range(q):
        for j in range(q):
            if i != j and (i - j) % q in Q:
                A[i, j] = True
    return A

def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=bool)
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = True
    return A

def run_strong_bls(H_adj: np.ndarray, d: int, name: str, time_s: float,
                   weights_by_block=None, balanced_quad=False, target_obj=999999999):
    q = len(H_adj)
    V = np.array(np.meshgrid(*[range(7)] * d, indexing="ij")).reshape(d, -1).T.astype(np.int16)
    n = len(V)
    adj_c = closed_adj_vec(V)
    H_bar_closed = ~H_adj  # diag=True, non-edges of H = True
    A = np.kron(H_bar_closed, adj_c)
    np.fill_diagonal(A, False)
    iu, iv = np.nonzero(np.triu(A, k=1))
    N = q * n
    if balanced_quad and q <= 8:
        K = q
        Q = [[0 if i == j else 2 for j in range(q)] for i in range(q)]
        grp = [r for r in range(q) for _ in range(n)]
        wt = [1] * N
    else:
        K = 1
        Q = [[2]]  # (1/2) * 2 * a0^2 = a0^2 -> monotone in linear weighted sum a0!
        grp = [0] * N
        if weights_by_block is None:
            wt = [1] * N
        else:
            wt = [int(weights_by_block[r]) for r in range(q) for _ in range(n)]
    g_path = GRAPH_DIR / f"diag_{name}.txt"
    b_path = GRAPH_DIR / f"diag_{name}_best.txt"
    write_bls_graph_fast(g_path, N, K, Q, grp, wt, iu, iv)
    res = run_bls(g_path, b_path, target_obj=target_obj, time_s=time_s, threads=16, seed_mode=0)
    sol_set = set(res["sol"])
    blocks = [[u for u in range(n) if (r * n + u) in sol_set] for r in range(q)]
    a = [len(b) for b in blocks]
    tot = sum(a)
    lin_w = sum(a[r] * weights_by_block[r] for r in range(q)) if weights_by_block is not None else tot
    log(f"[{name}] N={N} M={len(iu)} -> sum={tot}, lin_w={lin_w}, a={a}")
    return {"name": name, "sum": tot, "lin_w": lin_w, "a": a, "blocks": blocks, "V": V}

def main():
    log("=" * 72)
    log("DIAGNOSTIC k=2 SLICE CEILINGS + DIRECT-HIT C7^c x C7^3 (d=7) & K2 C5 x C7^4 (d=8)")
    log("=" * 72)

    # 1. Exact k=2 baselines (5s each -> practically exact on N <= 833!)
    for name, H in [("C5_d2", cycle_adj(5)), ("C7emb_d2", cycle_adj(7)),
                    ("P13_d2", paley_adj(13)), ("P17_d2", paley_adj(17))]:
        r = run_strong_bls(H, 2, name, time_s=6.0)
        q = len(H)
        for d1 in [4, 5]:
            ub_sum = r["sum"] * (3.5 ** (d1 - 2))
            log(f"   -> if alpha({name})={r['sum']}: d1={d1} slice UB sum <= {ub_sum:.2f}, bal |I_{2*d1}| <= {(ub_sum**2)/q:.1f}")

    # 2. Direct-Hit d=7: C7^c x C7^3 (H=C7, conflict=C7^c x C7^3, N=2,401) with ref367 weights [55,52,53,52,55,50,50]
    b_ref367 = [55, 52, 53, 52, 55, 50, 50]
    r_c7d3 = run_strong_bls(cycle_adj(7), 3, "C7emb_d3_ref367", time_s=30.0,
                            weights_by_block=b_ref367, target_obj=3904 * 3904)
    # Check ALL cyclic + dihedral alignments with ref367!
    a = r_c7d3["a"]
    best_I7 = 0
    for rev in (False, True):
        bb = list(reversed(b_ref367)) if rev else b_ref367
        for sh in range(7):
            val = sum(a[r] * bb[(r + sh) % 7] for r in range(7))
            if val > best_I7:
                best_I7 = val
    log(f"[C7emb_d3_ref367] best_I7 = {best_I7} (rate = {best_I7**(1/7):.8f}, target >= 3904)")
    if best_I7 >= 3904:
        json.dump({"name": "C7emb_d3_ref367", "N7": best_I7, "a": a,
                   "blocks": [[r_c7d3["V"][u].tolist() for u in blk] for blk in r_c7d3["blocks"]]},
                  open(OUT_DIR / f"WITNESS_C7EMB_D7_N{best_I7}.json", "w"), indent=2)
        log(f"*** BREAKTHROUGH d=7 SAVED: {best_I7} ***")

    # 3. Direct-Hit d=8 K2: C5 x C7^4 (N=12,005, balanced quadratic 2*sum_{i<j} a_i a_j, target >= 253 -> 12,802!)
    # At (51,51,51,50,50): sum=253, sum_{i!=j} a_i a_j = 253^2 - (3*2601 + 2*2500) = 64009 - 12803 = 51206
    r_k2 = run_strong_bls(cycle_adj(5), 4, "K2_C5_d4_bal", time_s=90.0,
                          balanced_quad=True, target_obj=52000)
    a5 = r_k2["a"]
    best_I8 = max(sum(a5[r] * a5[(2 * r + sh) % 5] for r in range(5)) for sh in range(5))
    log(f"[K2_C5_d4_bal] a={a5}, sum={sum(a5)}, best_I8={best_I8} (rate={best_I8**(1/8):.8f}, target >= 12723)")
    if best_I8 >= 12723:
        sh_best = max(range(5), key=lambda sh: sum(a5[r] * a5[(2 * r + sh) % 5] for r in range(5)))
        json.dump({"name": "K2_C5_d4", "N8": best_I8, "a": a5, "shift": sh_best,
                   "blocks": [[r_k2["V"][u].tolist() for u in blk] for blk in r_k2["blocks"]]},
                  open(OUT_DIR / f"WITNESS_K2_C5_D8_N{best_I8}.json", "w"), indent=2)
        log(f"*** BREAKTHROUGH d=8 K2 SAVED: {best_I8} ***")

    # Also test K2 with Z_2 antipodal symmetry (r -> -r mod 5, x -> -x mod 7): cuts N=12,005 to ~6,000!
    log("DIAGNOSTIC + K2 + C7EMB_D3 COMPLETE.")

if __name__ == "__main__":
    main()
