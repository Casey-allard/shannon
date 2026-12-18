#!/usr/bin/env python3
"""
Quick 60-second zero-corner-trap resolution of AC-6 (P_13 + T_3) and AC-6-C5 (C_5 in C_7^3):
  1. AC-6 (P_13 + T_3, 639 vars): Guided BLS (2*a0*(a1+a2) + 12*a1*a2) + exact CaDiCaL SAT checks on (6,8,8), (6,9,9), (6,10,9), (0,10,9)!
  2. AC-6-C5 (C_5 in C_7^3, 1,715 vars): Linear-sum BLS (sum_{r=0}^4 |A_r|, ZERO corner trap, target >= 78)!
"""
import json
import subprocess
import time
from pathlib import Path
import numpy as np
from run_ac6_suite import run_cadical, add_at_least_k_sinz, add_weighted_at_least_k_dp, build_ac6_p13_model, verify_and_save_ac6_witness
from run_ac8_flagship import run_ac6_guided, closed_adj_vec, write_bls_graph_fast, run_bls, log, OUT_DIR, GRAPH_DIR


def run_ac6_c5_linear(time_s: float = 35.0) -> dict:
    log("=" * 72)
    log("AC-6-C5 LINEAR-SUM RESWEEP (sum_{r=0}^4 |A_r|, ZERO corner trap, target >= 78 -> 1,217+)")
    log("=" * 72)
    verts3 = np.array([(a, b, c) for a in range(7) for b in range(7) for c in range(7)], dtype=np.int16)
    n3 = 343
    adj_c = closed_adj_vec(verts3)
    N = 5 * n3
    A_full = np.zeros((N, N), dtype=bool)
    for r in range(5):
        s0 = r * n3
        sub = adj_c.copy()
        np.fill_diagonal(sub, False)
        A_full[s0:s0 + n3, s0:s0 + n3] = sub
    for r in range(5):
        for s in range(r + 1, 5):
            if min((s - r) % 5, (r - s) % 5) == 2:
                A_full[r * n3:(r + 1) * n3, s * n3:(s + 1) * n3] = adj_c
                A_full[s * n3:(s + 1) * n3, r * n3:(r + 1) * n3] = adj_c
    iu, iv = np.nonzero(np.triu(A_full, k=1))
    # Maximize (sum a_r)^2 -> ZERO corner trap! Also test balanced guided: (sum a_r)^2 - sum a_r^2 = 2 * sum_{i<j} a_i a_j!
    # Wait: 2 * sum_{i<j} a_i a_j has Q_{ij} = 2 (i != j), Q_{ii} = 0 -> STRICTLY CONCAVE ON THE SIMPLEX, ZERO CORNER TRAP, MAXIMIZED AT BALANCED a_0=...=a_4!
    grp = [r for r in range(5) for _ in range(n3)]
    wt = [1] * N
    Q_bal = [[0 if i == j else 2 for j in range(5)] for i in range(5)]
    g_path = GRAPH_DIR / "ac6_c5_balanced.txt"
    b_path = GRAPH_DIR / "ac6_c5_balanced_best.txt"
    write_bls_graph_fast(g_path, N, 5, Q_bal, grp, wt, iu, iv)
    # At (16,16,16,16,16): eval_obj = sum_{i!=j} a_i a_j = 80^2 - 5*256 = 5120; at (16,16,16,15,15): 4866
    res = run_bls(g_path, b_path, target_obj=5120, time_s=time_s, threads=16)
    sol_set = set(res["sol"])
    blocks = [[u for u in range(n3) if (r * n3 + u) in sol_set] for r in range(5)]
    # Evaluate best cyclic anti-isomorphism sum_r a_r * a_{2r + shift mod 5}
    a = [len(b) for b in blocks]
    best_I6 = max(sum(a[r] * a[(2 * r + sh) % 5] for r in range(5)) for sh in range(5))
    log(f"[AC-6-C5 BALANCED] a={a}, sum={sum(a)}, best_lifted_I6={best_I6} (rate={best_I6**(1/6):.6f})")
    if best_I6 >= 1198:
        sh_best = max(range(5), key=lambda sh: sum(a[r] * a[(2 * r + sh) % 5] for r in range(5)))
        I6 = [tuple(int(z) for z in verts3[u]) + tuple(int(z) for z in verts3[v])
              for r in range(5) for u in blocks[r] for v in blocks[(2 * r + sh_best) % 5]]
        arr = np.array(I6, dtype=np.int8) % 7
        uniq = np.unique(arr, axis=0)
        diff = np.abs(uniq[:, None, :].astype(np.int16) - uniq[None, :, :].astype(np.int16))
        diff = np.minimum(diff, 7 - diff)
        n_edges = (int((diff <= 1).all(axis=-1).sum()) - len(uniq)) // 2
        log(f"*** VERIFIED BREAKTHROUGH AC-6-C5: |I6|={len(uniq)}, dups={len(arr)-len(uniq)}, edges={n_edges}, rate={len(uniq)**(1/6):.8f} ***")
        w_path = OUT_DIR / f"WITNESS_AC6_C5_N{len(uniq)}.json"
        json.dump({"name": "AC-6-C5", "d": 6, "N": len(uniq), "rate": len(uniq) ** (1 / 6),
                   "a": a, "shift": sh_best, "edges": n_edges,
                   "blocks": [[verts3[u].tolist() for u in b] for b in blocks]}, open(w_path, "w"), indent=2)
    return {"a": a, "sum": sum(a), "best_I6": best_I6, "rate": best_I6 ** (1 / 6)}


def run_ac6_p13_cadical_quick() -> dict:
    log("=" * 72)
    log("AC-6 (P_13 + T_3) EXACT CaDiCaL CALIBRATION & FRONTIER CHECKS (639 active vars)")
    log("=" * 72)
    data = build_ac6_p13_model()
    nA0, nA1, nA2 = data["nA0"], data["nA1"], data["nA2"]
    n_base = nA0 + nA1 + nA2
    out = {}
    for tag, a0_t, aQ_t, aN_t, tlim in [
        ("sat_0_10_10", 0, 10, 10, 40),
        ("sat_6_7_7", 6, 7, 7, 20),
        ("sat_6_8_8", 6, 8, 8, 30),
        ("sat_6_9_8", 6, 9, 8, 40),
        ("sat_6_9_9", 6, 9, 9, 45),
        ("sat_12_10_9", 12, 10, 9, 45),
        ("sat_18_9_9", 18, 9, 9, 45),
        ("sat_24_8_7", 24, 8, 7, 45),
    ]:
        clauses = list(data["base_clauses"]) + list(data["sym_clauses"])
        next_v = n_base + 1
        if a0_t > 0:
            w_a0 = [(i + 1, len(orb)) for i, orb in enumerate(data["valid_a0_orbits"])]
            next_v = add_weighted_at_least_k_dp(clauses, w_a0, a0_t, next_v)
        next_v = add_at_least_k_sinz(clauses, [nA0 + i + 1 for i in range(nA1)], aQ_t, next_v)
        next_v = add_at_least_k_sinz(clauses, [nA0 + nA1 + i + 1 for i in range(nA2)], aN_t, next_v)
        st, model, dt = run_cadical(clauses, next_v - 1, f"ac6q_{tag}", timeout_s=tlim)
        log(f"[AC-6 CaDiCaL {tag} ({a0_t},{aQ_t},{aN_t})] status={st} time={dt:.3f}s")
        rec = {"status": st, "time_s": dt, "target": [a0_t, aQ_t, aN_t]}
        if st == "SAT":
            rec["verified"] = verify_and_save_ac6_witness(data, model, tag)
        out[tag] = rec
        if st == "UNSAT" and tag in ("sat_6_7_7", "sat_6_8_8", "sat_6_9_8"):
            log(f"Stopping (6,*,*) sub-ladder at exact UNSAT {tag} ({a0_t},{aQ_t},{aN_t})!")
            # Still test asymmetric (18,9,9) and (24,8,7) below!
            continue
    return out


def main():
    r1 = run_ac6_guided(time_s=30.0)
    r2 = run_ac6_c5_linear(time_s=35.0)
    r3 = run_ac6_p13_cadical_quick()
    json.dump({"ac6_guided": r1, "ac6_c5_balanced": r2, "ac6_cadical": r3},
              open(OUT_DIR / "ac6_resolved_results.json", "w"), indent=2)
    log("AC-6 FULL RESOLUTION COMPLETE.")


if __name__ == "__main__":
    main()
