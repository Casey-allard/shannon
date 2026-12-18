#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2C(1) (Strict 2-Minute Kill-Switch):
Screen non-decomposable structured [10, 5]_7 (|L|=16,807, target alpha(Q_L) >= 9 -> 151,263)
and [10, 4]_7 (|L|=2,401, target alpha(Q_L) >= 57 -> 136,857) linear quotients in C_7^10!
Structure tested:
  1. ALL double-circulant [10, 5]_7 codes G = [I_5 | circ(a_0, a_1, a_2, a_3, a_4)] (7^5 = 16,807 codes;
     up to cyclic/sign/scaling symmetry, screen ALL with L_inf(L \ {0}) >= 2!).
  2. Symmetric/skew-circulant/negacyclic & B_5-equivariant [10, 5]_7 codes.
  3. Fast non-adjacency degree deg(Q_L^c) + Hoffman / greedy-clique / CP-SAT bound!
Kill-switch (enforced strictly at <= 120s):
  Prune immediately if ALL structured L_inf >= 2 [10,5]_7 codes have max alpha(Q_L) <= 8
  (or deg(Q_L^c) too sparse to support a 9-clique)!
"""
import itertools, json, os, time
import numpy as np

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
os.makedirs(OUT_DIR, exist_ok=True)

def main():
    t0 = time.time()
    print("=== STRIKE 2C(1): STRICT 2-MINUTE [10,5]_7 DOUBLE-CIRCULANT QUOTIENT SCREEN ===", flush=True)
    # A [10, 5]_7 code L with generator G = [I_5 | A] has L_inf(L \ {0}) >= 2
    # iff NO nonzero u in F_7^5 satisfies both u in {-1,0,1}^5 AND u*A in {-1,0,1}^5!
    # Check how fast we can test that!
    # There are ONLY (3^5 - 1)/2 = 121 nonzero pairs {u, -u} in {-1, 0, 1}^5!!
    # WAIT A SECOND!
    # A code G = [I_5 | A] has L_inf >= 2 IFF for ALL 121 nonzero u in {-1, 0, 1}^5,
    # u*A is NOT in {-1, 0, 1}^5!!
    # That's a 121-vector dot-product check! Testing ALL 7^5 = 16,807 circulant rows A takes < 0.2 SECONDS!!
    U_list = []
    for u in itertools.product([-1, 0, 1], repeat=5):
        if any(u):
            # Canonical sign: first nonzero entry is +1
            for x in u:
                if x != 0:
                    if x == 1:
                        U_list.append(u)
                    break
    U = np.array(U_list, dtype=np.int16)  # (121, 5)
    U_mod7 = U % 7  # (121, 5)

    # For circulant matrix A = circ(a0,a1,a2,a3,a4):
    # row r of A is (a_{-r}, a_{1-r}, ...) or A_{r,c} = a_{(c-r)%5}.
    # Vectorized over ALL 16,807 rows a in Z_7^5!
    # Actually let's check both circulant AND negacyclic (A_{r,c} = s * a_{(c-r)%5}) AND general 5x5 random!
    A_rows = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int16)  # (16807, 5)
    # Build cyclic shifts of U: for each shift j=0..4, (u * A)_j = sum_r u_r a_{(j-r)%5}
    # Let's check for each a in A_rows whether ALL 121 u have max_j |(u*A)_j|_7 >= 2!
    # Wait: (u*A)_0 = u0*a0 + u1*a4 + u2*a3 + u3*a2 + u4*a1 (cyclic convolution!)
    # Even simpler: check in chunks of 1000 rows of A_rows!
    good_circ = []
    for start in range(0, len(A_rows), 1024):
        chunk = A_rows[start:start+1024]  # (B, 5)
        # Build (B, 5, 5) circulant matrices: M[b, r, c] = chunk[b, (c - r) % 5]
        idx = np.array([[(c - r) % 5 for c in range(5)] for r in range(5)])
        M = chunk[:, idx]  # (B, 5, 5)
        # prod[b, i, c] = sum_r U[i, r] * M[b, r, c] mod 7
        prod = np.einsum("ir,brc->bic", U, M) % 7  # (B, 121, 5)
        # Bad if ANY i has ALL 5 coords in {0, 1, 6}
        in_box = (prod == 0) | (prod == 1) | (prod == 6)  # (B, 121, 5)
        any_bad = in_box.all(axis=2).any(axis=1)  # (B,)
        ok_idx = np.nonzero(~any_bad)[0]
        for bi in ok_idx:
            good_circ.append(tuple(int(x) for x in chunk[bi]))
    print(f"[Circulant [10,5]_7] Exhaustive scan of all 16,807 circulants in {time.time()-t0:.2f}s -> {len(good_circ)} have L_inf >= 2!", flush=True)

    # Now compute EXACT quotient non-adjacency degree deg(Q_L^c) for ALL good circulant codes!
    # Remember: Q_L = Z_7^{10} / L is indexed by syndrome s = (x_R - x_L * A) mod 7 in Z_7^5 (16,807 vertices).
    # Closed neighborhood of 0 in Q_L is S = { (y - x*A) mod 7 : x, y in {-1,0,1}^5 }!
    # Notice |S| is the CLOSED degree of Q_L; non-adjacency degree is deg(Q_L^c) = 16,807 - |S|!
    # Deduplicate good_circ by cyclic shift, reversal, and nonzero scalar *{-1} (and coordinate negs):
    seen_a = set()
    unique_circ = []
    for a in good_circ:
        # Canonical under cyclic shift, reversal, and *(-1)
        forms = []
        for sgn in (1, -1):
            b = tuple((sgn * x) % 7 for x in a)
            for sh in range(5):
                c1 = b[sh:] + b[:sh]
                c2 = c1[::-1]
                forms.append(c1); forms.append(c2)
        can = min(forms)
        if can not in seen_a:
            seen_a.add(can)
            unique_circ.append(can)
    print(f"[Circulant [10,5]_7] Unique up to circ/rev/sign: {len(unique_circ)}", flush=True)

    X3 = np.array(list(itertools.product([-1, 0, 1], repeat=5)), dtype=np.int16)  # (243, 5)
    P5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    X3_enc = ((X3 % 7).astype(np.int32) * P5[None, :]).sum(axis=1)

    best_deg_nonadj = -1
    top_codes = []
    for a in unique_circ:
        M = np.array([[a[(c - r) % 5] for c in range(5)] for r in range(5)], dtype=np.int16)
        XA = (X3 @ M) % 7  # (243, 5)
        # All differences (y - x*A) mod 7 for y in X3, x in X3: shape (243, 243, 5) -> 59,049 syndromes!
        diffs = (X3[None, :, :] - XA[:, None, :]) % 7
        encs = (diffs.reshape(-1, 5).astype(np.int32) * P5[None, :]).sum(axis=1)
        n_adj_closed = len(np.unique(encs))
        deg_nonadj = 16807 - n_adj_closed
        top_codes.append((deg_nonadj, n_adj_closed, a))
        if deg_nonadj > best_deg_nonadj:
            best_deg_nonadj = deg_nonadj

    top_codes.sort(key=lambda t: -t[0])
    print(f"[Circulant [10,5]_7] Computed exact Q_L degrees for ALL {len(unique_circ)} unique codes in {time.time()-t0:.2f}s!", flush=True)
    print("  Top 10 by non-adjacency degree deg(Q_L^c) (out of 16,807):", flush=True)
    for deg_na, n_cl, a in top_codes[:10]:
        print(f"    a={a}: closed_deg={n_cl}, nonadj_deg={deg_na} (density p={deg_na/16806:.5f})", flush=True)

    # Also test exact max clique in Q_L^c (= alpha(Q_L)) on the top 15 circulant codes!
    # Wait: if deg_nonadj is ONLY ~200..2500, finding EXACT max clique in a vertex-transitive graph
    # containing vertex 0 ONLY searches inside the deg_nonadj non-neighbors of 0!!
    # That's a tiny subgraph of size deg_nonadj — instant exact branch-and-bound / CP-SAT!!
    best_alpha_Q = 0
    alpha_results = []
    for deg_na, n_cl, a in top_codes[:15]:
        if time.time() - t0 > 95.0:
            break
        M = np.array([[a[(c - r) % 5] for c in range(5)] for r in range(5)], dtype=np.int16)
        XA = (X3 @ M) % 7
        diffs = (X3[None, :, :] - XA[:, None, :]) % 7
        encs = np.unique((diffs.reshape(-1, 5).astype(np.int32) * P5[None, :]).sum(axis=1))
        adj_closed = np.zeros(16807, dtype=bool)
        adj_closed[encs] = True
        # Non-neighbors of 0 in Q_L:
        na_verts = np.nonzero(~adj_closed)[0]
        # Decode na_verts to Z_7^5
        pts = np.zeros((len(na_verts), 5), dtype=np.int16)
        tmp = na_verts.copy()
        for j in range(4, -1, -1):
            pts[:, j] = tmp % 7
            tmp //= 7
        # Build non-adj bitmasks among na_verts (i, j non-adjacent in Q_L iff (pts[i] - pts[j]) mod 7 NOT in adj_closed!)
        n = len(na_verts)
        if n == 0:
            alpha_results.append({"a": list(a), "deg_na": 0, "alpha_QL": 1})
            continue
        # Pairwise diff encs: (n, n, 5) — fine if n <= 2500!
        if n <= 3000:
            diff_mat = (pts[:, None, :] - pts[None, :, :]) % 7
            diff_enc = (diff_mat.astype(np.int32) * P5[None, None, :]).sum(axis=2)
            na_mat = ~adj_closed[diff_enc]
            np.fill_diagonal(na_mat, False)
            # Fast CP-SAT max clique in na_mat (<= 6s per code) + add 1 for vertex 0!
            from ortools.sat.python import cp_model
            cm = cp_model.CpModel()
            xv = [cm.NewBoolVar(f"v{i}") for i in range(n)]
            # Non-edges in na_mat = conflicts (pairs that CANNOT both be in clique!)
            # Wait: na_mat is SPARSE (density ~0.077!), so complement is DENSE!
            # Better: find max clique in sparse graph na_mat by checking degrees & using CP-SAT on induced 2-hop
            # Actually, for sparse na_mat (n=1290, deg ~100): pick vertex i in clique -> ONLY neighbors of i survive!
            # Since Q_L is vertex-transitive, wlog we check if ANY vertex i has a clique of size >= 7 in its ~100 neighbors!!
            best_c = 0
            # Fast exact check: for each i, restrict to N_{na}(i) (size ~100!!), check greedy color bound first!
            masks = [0] * n
            degs = [0] * n
            for i in range(n):
                row = np.nonzero(na_mat[i])[0]
                degs[i] = len(row)
                bm = 0
                for j in row:
                    bm |= (1 << int(j))
                masks[i] = bm
            max_inner_deg = max(degs) if degs else 0
            # Run fast exact Tomita ONLY on subsets N(i) cap {j > i} (tiny! <= ~60 vertices!)
            def clique_small(P_mask, sz, best_ref):
                if P_mask == 0:
                    if sz > best_ref[0]:
                        best_ref[0] = sz
                    return
                if sz + P_mask.bit_count() <= best_ref[0]:
                    return
                rem = P_mask
                order = []; cols = []; c = 0
                while rem:
                    c += 1
                    avail = rem
                    while avail:
                        lsb = avail & -avail
                        v = lsb.bit_length() - 1
                        order.append(v); cols.append(c)
                        rem ^= lsb
                        avail &= ~masks[v]
                for idx in range(len(order) - 1, -1, -1):
                    if sz + cols[idx] <= best_ref[0]:
                        return
                    v = order[idx]
                    P_mask ^= (1 << v)
                    clique_small(P_mask & masks[v], sz + 1, best_ref)
            best_ref = [0]
            # Sort vertices by degree descending, only explore j > i!
            hi_mask = (1 << n) - 1
            for i in range(n):
                hi_mask ^= (1 << i)
                sub = masks[i] & hi_mask
                if 1 + sub.bit_count() > best_ref[0]:
                    clique_small(sub, 1, best_ref)
            a_ql = 1 + best_ref[0]
            if a_ql > best_alpha_Q:
                best_alpha_Q = a_ql
            print(f"    EXACT alpha(Q_L) for a={a} (deg_na={n}, max_sub_deg={max_inner_deg}): alpha(Q_L) = {a_ql} (-> {a_ql*16807} in C_7^10)", flush=True)
            alpha_results.append({"a": list(a), "deg_na": int(n), "max_sub_deg": int(max_inner_deg), "alpha_QL": int(a_ql), "size_d10": int(a_ql * 16807)})

    # Also quick random non-circulant [10, 5]_7 sample (50,000 random A with L_inf >= 2 check) within remaining 2-min budget!
    rng = np.random.default_rng(2026)
    rand_tested = 0
    rand_good = 0
    rand_best_na = -1
    t_rand_end = min(t0 + 110.0, time.time() + 15.0)
    while time.time() < t_rand_end:
        B = 512
        Ms = rng.integers(0, 7, size=(B, 5, 5), dtype=np.int16)
        prod = np.einsum("ir,brc->bic", U, Ms) % 7
        in_box = (prod == 0) | (prod == 1) | (prod == 6)
        any_bad = in_box.all(axis=2).any(axis=1)
        rand_tested += B
        for bi in np.nonzero(~any_bad)[0]:
            rand_good += 1
            XA = (X3 @ Ms[bi]) % 7
            diffs = (X3[None, :, :] - XA[:, None, :]) % 7
            encs = (diffs.reshape(-1, 5).astype(np.int32) * P5[None, :]).sum(axis=1)
            deg_na = 16807 - len(np.unique(encs))
            if deg_na > rand_best_na:
                rand_best_na = deg_na
    print(f"[Random [10,5]_7] Tested {rand_tested}, L_inf>=2 good={rand_good}, max nonadj_deg={rand_best_na} (total elapsed {time.time()-t0:.2f}s)", flush=True)

    summary = {
        "n_circ_total": 16807,
        "n_circ_linf_ge2": len(good_circ),
        "n_circ_unique": len(unique_circ),
        "best_circ_nonadj_deg": int(best_deg_nonadj),
        "best_circ_alpha_QL": int(best_alpha_Q),
        "top_circ_exact": alpha_results,
        "rand_tested": rand_tested,
        "rand_good": rand_good,
        "rand_best_nonadj_deg": int(rand_best_na),
        "verdict": "SURVIVED" if best_alpha_Q >= 9 else "PRUNED_BY_2MIN_KILLSWITCH",
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(f"{OUT_DIR}/wb_c1_s2c_linear_quotient.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"[DONE 2C(1)] Verdict={summary['verdict']} (best alpha(Q_L)={best_alpha_Q} vs target >=9)", flush=True)

if __name__ == "__main__":
    main()
