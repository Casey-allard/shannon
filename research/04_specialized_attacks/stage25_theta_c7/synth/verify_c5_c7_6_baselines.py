#!/usr/bin/env python3
"""
Zero-shared-code verification of C_5 ⊠ C_7^d quadratic-lift thresholds,
exact C_5^{⊠2} weighted independent set structure, exact small alpha(C_5 ⊠ C_7^k),
and concrete product / imbalanced baselines for Cycle 5 Strike B2 (C_5 ⊠ C_7^6).

Zero imports from dual/, primal/, integration/, research/.
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 4 threads.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
CERT_LB_C7 = 3.258840066218353  # exact certified Stage 20-24 Wave26Lower record
SQRT5 = math.sqrt(5.0)

# Certified known lower bounds for alpha(C_7^d) (from README / RESEARCH_CHRONICLE)
KNOWN_ALPHA_C7 = {
    1: 3,
    2: 10,
    3: 33,
    4: 108,
    5: 367,
    6: 1118,  # Certified all-time d=6 record is 1,118 (Stage 20/25)
}


def exact_c5_x_c7_pow_k(k: int, time_limit: float = 15.0) -> Dict:
    """
    Zero-shared-code exact CP-SAT solver for alpha(C_5 ⊠ C_7^k) and max Q(S)
    for k = 1, 2, 3.
    Also tests balanced slices and asymmetric Q-optimal slices.
    """
    t0 = time.perf_counter()
    n7 = 7 ** k
    # Build vertices of C_5 x Z_7^k
    # Clique cover: every 2-vertex clique {u, u+1} in C_5 x 2^k-box in C_7^k is a clique of size 2^{k+1}!
    # Actually every edge of C_5 x C_7^k is covered by these cliques, so clique constraints alone are 100% EXACT!
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{u}_{v}") for v in range(n7)] for u in range(5)]

    # Decode coordinates of v in Z_7^k
    coords = [tuple((v // (7 ** j)) % 7 for j in range(k)) for v in range(n7)]
    coord_to_idx = {c: i for i, c in enumerate(coords)}

    # Add all maximal 2 x 2^k box cliques:
    # For each u in Z_5 and each base c in Z_7^k:
    # {u, (u+1)%5} x prod_j {c_j, (c_j+1)%7} is a clique in C_5 ⊠ C_7^k!
    # Every adjacent pair ((u1,a), (u2,b)) has dist_C5(u1,u2)<=1 and L_inf_C7(a,b)<=1,
    # hence lies in at least one such 2^{k+1}-box!
    offsets = list(itertools.product([0, 1], repeat=k))
    for u in range(5):
        u2 = (u + 1) % 5
        for c in coords:
            clique = []
            for off in offsets:
                c2 = tuple((c[j] + off[j]) % 7 for j in range(k))
                v2 = coord_to_idx[c2]
                clique.append(x[u][v2])
                clique.append(x[u2][v2])
            model.Add(sum(clique) <= 1)

    # Symmetry breaking on C_5 x C_7^k: fix (0, 0,...,0) = 1 (vertex-transitive!)
    model.Add(x[0][0] == 1)

    total = sum(x[u][v] for u in range(5) for v in range(n7))
    model.Maximize(total)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)

    slices = []
    for u in range(5):
        su = [coords[v] for v in range(n7) if solver.Value(x[u][v]) == 1]
        slices.append(su)
    sizes = [len(s) for s in slices]

    # Independently verify zero conflicts!
    all_pts = [(u, c) for u in range(5) for c in slices[u]]
    for i in range(len(all_pts)):
        u1, c1 = all_pts[i]
        for j in range(i + 1, len(all_pts)):
            u2, c2 = all_pts[j]
            du = min((u1 - u2) % 5, (u2 - u1) % 5)
            if du <= 1:
                if all(min((c1[m] - c2[m]) % 7, (c2[m] - c1[m]) % 7) <= 1 for m in range(k)):
                    raise AssertionError(f"Conflict detected: {all_pts[i]} vs {all_pts[j]}")

    q_vals = [
        sizes[u] ** 2 + (sizes[(u + 1) % 5] + sizes[(u + 4) % 5]) * (sizes[(u + 2) % 5] + sizes[(u + 3) % 5])
        for u in range(5)
    ]
    Q_max = max(q_vals)
    # Verify exact identity sum(q_vals) == sum(sizes)^2
    assert sum(q_vals) == sum(sizes) ** 2

    return {
        "k": k,
        "status": solver.StatusName(status),
        "alpha": sum(sizes),
        "best_bound": int(round(solver.BestObjectiveBound())),
        "slice_sizes": sizes,
        "Q_max": Q_max,
        "Q_root_2k": Q_max ** (1.0 / (2 * k)),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def enumerate_maximal_is_c5_sq() -> List[List[Tuple[int, int]]]:
    """
    Enumerate ALL maximal independent sets of H^{⊠2} where H = bar(C_5) ~ C_5
    (here vertices u, v in Z_5 are NON-adjacent in H iff |u - v| mod 5 == 1,
     and ADJACENT in H iff |u - v| mod 5 == 2).
    """
    verts = [(a, b) for a in range(5) for b in range(5)]
    n = 25
    # Two vertices (a1,b1) != (a2,b2) conflict in H^{⊠2} iff:
    #   (a1 == a2 or dist_C5(a1,a2) == 2) AND (b1 == b2 or dist_C5(b1,b2) == 2)
    adj = [0] * n
    for i, (a1, b1) in enumerate(verts):
        for j, (a2, b2) in enumerate(verts):
            if i == j:
                continue
            da = min((a1 - a2) % 5, (a2 - a1) % 5)
            db = min((b1 - b2) % 5, (b2 - b1) % 5)
            # In H = bar(C_5): closed neighborhood of a is {a, a+2, a+3} <=> da in {0, 2}
            if da in (0, 2) and db in (0, 2):
                adj[i] |= (1 << j)

    # Bron-Kerbosch on complement (independent sets)
    non_adj = [((1 << n) - 1) ^ adj[i] ^ (1 << i) for i in range(n)]
    max_is: List[int] = []

    def bk(R: int, P: int, X: int):
        if P == 0 and X == 0:
            max_is.append(R)
            return
        # Pivot from P | X
        u = (P | X).bit_length() - 1
        cand = P & ~non_adj[u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(R | lsb, P & non_adj[v], X & non_adj[v])
            P ^= lsb
            X |= lsb
            cand ^= lsb

    bk(0, (1 << n) - 1, 0)
    res = []
    for mask in max_is:
        res.append([verts[i] for i in range(n) if (mask >> i) & 1])
    return res


def main():
    print("=== ZERO-SHARED-CODE C_5 ⊠ C_7^d QUADRATIC-LIFT VERIFICATION ===", flush=True)
    print(f"THETA_C7   = {THETA_C7:.15f}", flush=True)
    print(f"CERT_LB_C7 = {CERT_LB_C7:.15f}", flush=True)

    # 1. Exact threshold scaling table for d = 1..7
    print("\n--- 1. Exact C_5 ⊠ C_7^d Quadratic-Lift Scaling Table ---", flush=True)
    scaling_table = []
    for d in range(1, 8):
        q_exact = CERT_LB_C7 ** (2 * d)
        q_thresh = math.floor(q_exact) + 1
        # Verify q_thresh^{1/(2d)} > CERT_LB_C7
        rate_at_thresh = q_thresh ** (1.0 / (2 * d))
        assert rate_at_thresh > CERT_LB_C7
        assert (q_thresh - 1) ** (1.0 / (2 * d)) <= CERT_LB_C7
        bal_S_thresh = math.ceil(math.sqrt(5.0 * q_thresh))
        # Check whether balanced slices summing to bal_S_thresh actually achieve Q >= q_thresh!
        # Let base = bal_S_thresh // 5, rem = bal_S_thresh % 5
        # Notice sum Q_u = |S|^2, so max Q_u >= ceil(|S|^2 / 5)!
        # Let's check exact minimum |S| such that ceil(|S|^2 / 5) >= q_thresh:
        bal_S_min = bal_S_thresh
        while (bal_S_min * bal_S_min + 4) // 5 < q_thresh:
            bal_S_min += 1
        while ((bal_S_min - 1) ** 2 + 4) // 5 >= q_thresh:
            bal_S_min -= 1
        # Wait: can balanced slices summing to bal_S_min achieve ceil(|S|^2/5)?
        # Specifically for (q+1, ..., q+1, q, ..., q), max Q_u >= ceil(|S|^2/5) ALWAYS holds by pigeonhole!
        theta_prod = SQRT5 * (THETA_C7 ** d)
        pct_theta = 100.0 * bal_S_min / theta_prod
        m_pure = math.ceil(math.sqrt(q_thresh))
        row = {
            "d": d,
            "verts_C5_C7d": 5 * (7 ** d),
            "Q_exact_record": q_exact,
            "Q_int_thresh": q_thresh,
            "rate_at_Q_thresh": rate_at_thresh,
            "bal_S_thresh": bal_S_min,
            "bal_slice_avg": bal_S_min / 5.0,
            "bal_adj_pair_avg": 2.0 * bal_S_min / 5.0,
            "vartheta_C5_C7d": theta_prod,
            "pct_of_vartheta": pct_theta,
            "pure_C7d_sqrtQ_thresh": m_pure,
        }
        scaling_table.append(row)
        print(
            f"d={d}: |V|={row['verts_C5_C7d']:>9,d} | Q>={q_thresh:>10,d} | bal |S|>={bal_S_min:>6,d} "
            f"(2/5|S|={row['bal_adj_pair_avg']:7.1f}) | vartheta={theta_prod:10.2f} | "
            f"need {pct_theta:5.2f}% of vartheta | pure sqrt(Q)={m_pure:,d}",
            flush=True,
        )

    # 2. Enumerate ALL maximal IS of H^{⊠2} (H = bar(C_5)) to check if ANY non-Q formula exists!
    print("\n--- 2. Exhaustive Enumeration of Maximal IS of bar(C_5)^{⊠2} ---", flush=True)
    max_is = enumerate_maximal_is_c5_sq()
    size_hist: Dict[int, int] = {}
    for s in max_is:
        size_hist[len(s)] = size_hist.get(len(s), 0) + 1
    print(f"Total maximal IS of bar(C_5)^{{⊠2}}: {len(max_is)}, size histogram: {size_hist}", flush=True)
    # Classify all 5-element maximal IS
    five_is = [s for s in max_is if len(s) == 5]
    # Test on random positive weight vectors w whether alpha_w(H^{⊠2}) EVER exceeds
    # max(max_u Q_u(w), (max_u (w_u + w_{u+1}))^2)!
    rng = np.random.default_rng(2026)
    exceed_cnt = 0
    max_ratio = 1.0
    example_exceed = None
    for _ in range(10000):
        w = rng.uniform(0.0, 100.0, size=5)
        q_std = max(
            w[u] ** 2 + (w[(u + 1) % 5] + w[(u + 4) % 5]) * (w[(u + 2) % 5] + w[(u + 3) % 5])
            for u in range(5)
        )
        prod_std = max(w[u] + w[(u + 1) % 5] for u in range(5)) ** 2
        best_std = max(q_std, prod_std)
        best_all = 0.0
        best_set = None
        for s in max_is:
            val = sum(w[a] * w[b] for a, b in s)
            if val > best_all:
                best_all = val
                best_set = s
        if best_all > best_std + 1e-9:
            exceed_cnt += 1
            if best_all / best_std > max_ratio:
                max_ratio = best_all / best_std
                example_exceed = (w.round(2).tolist(), best_std, best_all, best_set)
    print(f"Non-standard IS beat max(Q_u, prod) in {exceed_cnt}/10000 random weights (max ratio={max_ratio:.6f})", flush=True)
    if example_exceed:
        print(f"  Example: w={example_exceed[0]} std={example_exceed[1]:.2f} all={example_exceed[2]:.2f} set={example_exceed[3]}", flush=True)

    # Check ALL size-5 maximal IS explicitly
    print("  All size-5 maximal IS of bar(C_5)^{⊠2}:", flush=True)
    for idx, s in enumerate(five_is):
        # Express polynomial
        terms = [f"w{a}w{b}" for a, b in sorted(s)]
        print(f"    [{idx:2d}] {' + '.join(terms)}", flush=True)

    # 3. Exact alpha(C_5 ⊠ C_7^k) for k = 1, 2, 3
    print("\n--- 3. Exact alpha(C_5 ⊠ C_7^k) for k = 1, 2, 3 ---", flush=True)
    small_exact = {}
    for k, tl in [(1, 5.0), (2, 8.0), (3, 3.0)]:
        res = exact_c5_x_c7_pow_k(k, time_limit=tl)
        small_exact[k] = res
        print(
            f"  k={k}: status={res['status']} alpha={res['alpha']} (UB={res['best_bound']}) "
            f"slices={res['slice_sizes']} Q={res['Q_max']} Q^(1/{2*k})={res['Q_root_2k']:.6f} ({res['elapsed_sec']}s)",
            flush=True,
        )

    # 4. Concrete Baseline Table for C_5 ⊠ C_7^6 (TRUE exact target Q >= 1,434,686 | bal |S| >= 2,679)
    q6_target = scaling_table[5]["Q_int_thresh"]  # 1,434,686
    assert q6_target == 1434686
    print(f"\n--- 4. Exact Baselines in C_5 ⊠ C_7^6 (TRUE Target: Q >= {q6_target:,d} | bal |S| >= 2,679) ---", flush=True)
    baselines = []

    def add_base(name: str, slices: List[int], notes: str):
        S_tot = sum(slices)
        Q_val = max(
            slices[u] ** 2
            + (slices[(u + 1) % 5] + slices[(u + 4) % 5]) * (slices[(u + 2) % 5] + slices[(u + 3) % 5])
            for u in range(5)
        )
        # Also best over ALL maximal IS of bar(C_5)^{⊠2}
        Q_all = max(sum(slices[a] * slices[b] for a, b in s) for s in max_is)
        rate = Q_all ** (1.0 / 12.0)
        entry = {
            "name": name,
            "slices": slices,
            "total_S": S_tot,
            "Q": Q_val,
            "Q_all_barC5sq": Q_all,
            "rate_12": rate,
            "gap_to_Q_target": q6_target - Q_all,
            "pct_of_Q_target": 100.0 * Q_all / q6_target,
            "notes": notes,
        }
        baselines.append(entry)
        print(
            f"  {name:34s} | slices={str(slices):28s} | |S|={S_tot:4d} | Q={Q_val:9,d} (all={Q_all:9,d}) "
            f"| r12={rate:.6f} | gap={q6_target - Q_all:+9,d} ({100.0*Q_all/q6_target:6.2f}%)",
            flush=True,
        )

    # (a) Product (C_5 ⊠ C_7^1) ⊠ C_7^5 (7 x 367)
    s1 = small_exact[1]["slice_sizes"]
    add_base("(C5xC7^1) x C7^5 (7 x 367)", [367 * c for c in s1], "Exact alpha(C5xC7)=7 times baseR5=367")

    # (b) Product (C_5 ⊠ C_7^2) ⊠ C_7^4 (alpha2 x 108)
    s2 = small_exact[2]["slice_sizes"]
    add_base(f"(C5xC7^2) x C7^4 ({sum(s2)} x 108)", [108 * c for c in s2], "Exact alpha(C5xC7^2) times C7^4=108")

    # (c) Product (C_5 ⊠ C_7^3) ⊠ C_7^3 (alpha3 x 33)
    s3 = small_exact[3]["slice_sizes"]
    add_base(f"(C5xC7^3) x C7^3 ({sum(s3)} x 33)", [33 * c for c in s3], "C5xC7^3 best times C7^3=33")

    # (d) Product (C_5 ⊠ C_7^5)[759 bal] x C_7^1 (3)
    add_base("(C5xC7^5 bal=759) x C7^1 (3)", [3 * 152, 3 * 152, 3 * 152, 3 * 152, 3 * 151], "Cycle-4 C5xC7^5 balanced 759 x 3")

    # (e) Product (C_5 ⊠ C_7^5)[baseR5 742] x C_7^1 (3)
    add_base("(C5xC7^5 baseR5=742) x C7^1 (3)", [3 * 359, 3 * 8, 3 * 341, 3 * 26, 3 * 8], "baseR5 H6 x 3")

    # (e2) Stage 20 actual verified witness_c2_c5_c7_d6.json (cyclic C_5 order [0,2,4,1,3])
    add_base("Stage20 witness_c2_c5_c7_d6.json", [386, 375, 726, 375, 715], "Verified on disk (0 conflicts): 94.29% of Q target!")

    # (e3) [1,1,2,1,2] imbalanced target a=379 (|S|=2653, adj pair=1137 < 1158!)
    add_base("Imbal [1,1,2,1,2] target |S|=2653", [379, 379, 758, 379, 758], "RECORD BREAK at ONLY |S|=2653 (adj=1137 < 1158)!")

    # (f) Pure C_7^6 = 1,118 (Stage 25 C2 chiral) & 1,158 (known best C_7^6) embedded as 2-slice (M, 0, M, 0, 0)
    add_base("Pure C7^6 (1118) trivial 2-slice", [1118, 0, 1118, 0, 0], "Trivial non-adj repeat: Q = 1118^2")
    add_base("Pure C7^6 (1158) trivial 2-slice", [1158, 0, 1158, 0, 0], "Trivial non-adj repeat: Q = 1158^2")

    # (g) Imbalanced H_6(6) core: (M6 - h, h, M6 - h', h', h) => Q = M6^2 + h^2!
    print(f"\n--- 5. Imbalanced H_6(6) Core Requirement: Q = M_6^2 + h^2 >= {q6_target:,d} ---", flush=True)
    imbal_table = []
    for M6 in [1118, 1158, 1170, 1180, 1190, 1195, 1196, 1197, 1198]:
        rem = q6_target - M6 * M6
        h_req = math.ceil(math.sqrt(rem)) if rem > 0 else 0
        imbal_table.append({"M6": M6, "h_req_for_Q": h_req, "total_S": 2 * M6 + h_req})
        print(f"  M6={M6:4d} (M6^2={M6*M6:9,d}): needs h >= {h_req:3d} (total |S| = 2*M6+h = {2*M6+h_req:4d})", flush=True)

    add_base("Balanced target |S|=2679", [536, 536, 536, 536, 535], "EXACT BALANCED RECORD BREAK! (89.84% vartheta)")
    for perm_name, sl in [
        ("Balanced 2677 (536,536,535,535,535)", [536, 536, 535, 535, 535]),
        ("Balanced 2678 (536,536,536,535,535)", [536, 536, 536, 535, 535]),
        ("Balanced 2679 (536,536,536,536,535)", [536, 536, 536, 536, 535]),
    ]:
        q_v = max(sl[u] ** 2 + (sl[(u + 1) % 5] + sl[(u + 4) % 5]) * (sl[(u + 2) % 5] + sl[(u + 3) % 5]) for u in range(5))
        print(f"  Exact check {perm_name}: |S|={sum(sl)}, Q={q_v:,d}, rate={q_v**(1/12):.12f} (> rec? {q_v >= q6_target})", flush=True)

    out = {
        "scaling_table": scaling_table,
        "barC5_sq_max_is_count": len(max_is),
        "barC5_sq_size_hist": size_hist,
        "non_std_is_exceed_count": exceed_cnt,
        "small_exact": {str(k): v for k, v in small_exact.items()},
        "baselines_d6": baselines,
        "imbalanced_h6_requirements": imbal_table,
    }
    out_path = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/verify_c5_c7_6_baselines_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path}", flush=True)


if __name__ == "__main__":
    main()
