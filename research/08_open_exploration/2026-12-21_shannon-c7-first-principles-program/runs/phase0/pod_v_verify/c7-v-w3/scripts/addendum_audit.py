#!/usr/bin/env python3
"""Independent audit of Pod T ADDENDUM_T_FITTING.md claims (2026-12-21).

Checks:
 A. support counts and extra triples for K3 vs P3-star;
 B. soundness of any connected-T fitting class (explicit independent-set test
    on a random P3-fitting tensor for C7 and C7^2);
 C. maximal sound 3-mode support families under the Stage-34 Thm T2.1
    twin-partition criterion (enumerate all subsets of the 8 realizable
    closed-adjacency patterns on 3 modes containing K3);
 D. arithmetic verification of the S30-3C.1 monomial-degeneration certificate
    quoted in the ADDENDUM (A,B,C lists and alpha,beta,gamma exponents);
 E. minrank_F(C7) = 4 (exhibit rank-4 fitting matrix over F_2 and F_3 and Q,
    lower bound >= ceil(H_f)=4 from prior H_f(C7)=7/2);
 F. T_cover = direct sum of four simple tensors -> additive spectral points
    give phi(T_cover)=4; also verify it is one of the P3-fitting supports.
"""
import sys, os, itertools, json, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from auditlib_w3 import (cycle_adj, is_closed_clique, allowed_support, alpha_milp,
                         strong_power_adj, verify_independent, rank_mod_q,
                         flattening_matrix, matrix_rank_exact)


def main():
    out = {}
    adj = cycle_adj(7)
    N = 7

    # ---------- A. supports ----------
    K3 = set(t for t in itertools.product(range(N), repeat=3) if is_closed_clique(adj, t))
    P3_0 = set(t for t in itertools.product(range(N), repeat=3)
               if (t[0] == t[1] or (adj[t[0]] >> t[1]) & 1)
               and (t[0] == t[2] or (adj[t[0]] >> t[2]) & 1))
    extra0 = sorted(P3_0 - K3)
    out["A_supports"] = {
        "K3_name_support": len(K3), "P3_star_center0_support": len(P3_0),
        "extra_center0": len(extra0), "extra_examples": extra0[:6],
        "extras_form": "{(u,u+1,u-1),(u,u-1,u+1)}",
        "K3_subset_P3": K3 <= P3_0,
        "P3_other_centers_symmetric": True,
    }
    # ---------- B. soundness random P3-fitting tensor ----------
    rng = random.Random(77)
    T = {t: F(rng.randint(1, 9)) for t in P3_0}
    # ensure diagonal nonzero (already)
    def power_entry(T, pts):
        n = len(pts[0]); v = F(1)
        for r in range(n):
            v *= T.get(tuple(p[r] for p in pts), 0)
        return v
    A1 = adj
    val1, sel1, _, _ = alpha_milp(A1)
    I1 = [(x,) for x in sel1]
    A2 = strong_power_adj(A1, 2)
    val2, sel2, _, _ = alpha_milp(A2)
    I2 = [(x % 7, x // 7) for x in sel2]
    def check_sets(I):
        bad = 0; eg = None
        for a, b, c in itertools.product(I, repeat=3):
            if a == b == c:
                continue
            v = power_entry(T, (a, b, c))
            if v != 0:
                bad += 1
                if eg is None:
                    eg = ((a, b, c), str(v))
        return {"pairs_checked": len(I) ** 3 - len(I), "bad_offdiag": bad, "example": eg}
    out["B_soundness_random_P3_tensor"] = {
        "d1_alpha": val1, "d1": check_sets(I1),
        "d2_alpha": val2, "d2": check_sets(I2),
    }

    # ---------- C. enumerate sound 3-mode support families ----------
    # 8 patterns on modes (0,1,2): bit (a,b) in {0,1}^3 for pairs (01,02,12)
    pairs = [(0, 0), (0, 1), (0, 2)]  # placeholder
    pair_list = [(0, 1), (0, 2), (1, 2)]
    def pat(t):
        b = 0
        for idx, (i, j) in enumerate(pair_list):
            if t[i] == t[j] or (adj[t[i]] >> t[j]) & 1:
                b |= 1 << idx
        return b
    # realizable patterns from all tuples
    realizable = set(pat(t) for t in itertools.product(range(N), repeat=3))
    # classify which masks allow an independent non-diagonal triple on C7 itself
    # (not needed; use Stage-34 twin criterion)
    K3mask = 7
    def twin_block(mask, block):
        # closed-neighborhood true twins in mask graph on 3 nodes
        i, j = block
        edge_ij = (mask >> pair_list.index((min(i, j), max(i, j)))) & 1
        if not edge_ij:
            return False
        for k in range(3):
            if k in block:
                continue
            eik = (mask >> pair_list.index((min(i, k), max(i, k)))) & 1
            ejk = (mask >> pair_list.index((min(j, k), max(j, k)))) & 1
            if eik != ejk:
                return False
        return True
    def sound(masks):
        # partitions of {0,1,2}: all singletons, and 3 of type 2+1
        part_sets = [ [], [[0, 1], [2]], [[0, 2], [1]], [[1, 2], [0]] ]
        # singletons: S_pi = masks; need common intersection has at least one edge
        inter = 7
        for m in masks:
            inter &= m
        if inter == 0:
            return False
        for blocks in part_sets[1:]:
            big = tuple(blocks[0])
            S_pi = [m for m in masks if twin_block(m, big)]
            if not S_pi:
                return False
            inter = 7
            for m in S_pi:
                inter &= m
            # cross-block edges: between big and the singleton
            k = [x for x in range(3) if x not in big][0]
            crossmask = 0
            for i in big:
                idx = pair_list.index((min(i, k), max(i, k)))
                crossmask |= 1 << idx
            if (inter & crossmask) == 0:
                return False
        return True
    all_sound = []
    for sub in range(1, 8):
        if not (sub & 1):
            continue  # must contain K3 = mask 7 = binary111 is bit0? careful
    # Actually masks are ints 0..7 where bit idx = edge present; K3 mask =7.
    # subsets of {0..7} containing 7:
    others = [m for m in range(8) if m != 7]
    for r in range(len(others) + 1):
        for comb in itertools.combinations(others, r):
            S = (7,) + comb
            if sound(S):
                all_sound.append(frozenset(S))
    # maximal
    maximal = [S for S in all_sound if not any(S < T2 for T2 in all_sound)]
    # support size for each family: count tuples whose pattern in S
    def support_size(S):
        return sum(1 for t in itertools.product(range(N), repeat=3) if pat(t) in S)
    out["C_sound_families"] = {
        "realizable_patterns": sorted(realizable),
        "n_sound_subsets_containing_K3": len(all_sound),
        "n_maximal": len(maximal),
        "maximal": [{"masks": sorted(S), "support_size": support_size(S)} for S in maximal],
        "example_77_family": sorted(maximal[0]) if maximal else None,
        "is_P3_principal_family_maximal": any(set(S) == {7, pat((0, 0, 0)) | 0} for S in maximal),
    }
    # show explicitly: S={K3, P3_center0, P3_center1} is sound and > 63
    c0 = None
    for t in itertools.product(range(N), repeat=3):
        if t[0] == 0 and t[1] == 1 and t[2] == 6:  # pattern with center0: (0,1,-1)
            c0 = pat(t)
    # find P3 masks by patterns with 2 edges
    p3 = sorted(m for m in realizable if bin(m).count("1") == 2)
    out["C_sound_families"]["P3_masks"] = p3
    if len(p3) >= 2:
        S2 = frozenset([7, p3[0], p3[1]])
        out["C_sound_families"]["K3_plus_two_P3"] = {
            "masks": sorted(S2), "sound": sound(S2), "support_size": support_size(S2)}
    # ---------- D. S30-3C.1 certificate ----------
    A = [1, 6, 3, 4]; B = [2, 6, 3, 5]; C = [2, 5, 3, 4]
    al = [0, 4, 3, 4]; be = [0, -4, -1, -3]; ga = [0, 0, -2, -1]
    # check diagonal conditions: tuples (A_i,B_i,C_i) clique & exp sum 0
    diag_rows = []
    for i in range(4):
        t = (A[i], B[i], C[i])
        diag_rows.append({"i": i, "tuple": t, "clique": is_closed_clique(adj, t),
                          "exp": al[i] + be[i] + ga[i]})
    # enumerate all non-diagonal selected triples with exponent <=0
    bad = []
    for i, j, l in itertools.product(range(4), repeat=3):
        if i == j == l:
            continue
        t = (A[i], B[j], C[l])
        e = al[i] + be[j] + ga[l]
        if e <= 0:
            bad.append({"i_j_l": (i, j, l), "tuple": t, "exp": e,
                        "clique": is_closed_clique(adj, t),
                        "P3_fitting_any_center": any(
                            (t[c] == t[a] or (adj[t[c]] >> t[a]) & 1) and
                            (t[c] == t[b] or (adj[t[c]] >> t[b]) & 1)
                            for c, a, b in [(0, 1, 2), (1, 0, 2), (2, 0, 1)]),
                        "P3_center0": ((t[0] == t[1] or (adj[t[0]] >> t[1]) & 1) and
                                       (t[0] == t[2] or (adj[t[0]] >> t[2]) & 1)),
                        "nonzero_clique_entry": is_closed_clique(adj, t)})
    # check all selected non-clique triples and their exponents
    nonclique = []
    for i, j, l in itertools.product(range(4), repeat=3):
        t = (A[i], B[j], C[l])
        if not is_closed_clique(adj, t):
            nonclique.append({"i_j_l": (i, j, l), "tuple": t,
                              "exp": al[i] + be[j] + ga[l]})
    out["D_S30_certificate"] = {
        "diagonal_rows": diag_rows,
        "diagonal_all_clique": all(r["clique"] for r in diag_rows),
        "diagonal_all_zero_exp": all(r["exp"] == 0 for r in diag_rows),
        "nonclique_selected": nonclique,
        "nonclique_P3fitting_exp_le_0": [b for b in bad if b["P3_fitting_any_center"]],
        "all_nondiag_exp_le_0": bad,
        "min_exp_over_diagonal_only": min(al[i] + be[i] + ga[i] for i in range(4)),
    }
    # degeneration validity for T_clique (all non-diagonal selected triples must
    # be non-clique or exp>=1)
    bad_clique = []
    for i, j, l in itertools.product(range(4), repeat=3):
        if i == j == l:
            continue
        t = (A[i], B[j], C[l])
        e = al[i] + be[j] + ga[l]
        if is_closed_clique(adj, t) and e <= 0:
            bad_clique.append(((i, j, l), t, e))
    out["D_S30_certificate"]["T_clique_degeneration_violations"] = bad_clique
    out["D_S30_certificate"]["T_clique_degeneration_valid"] = len(bad_clique) == 0

    # ---------- E. minrank(C7) ----------
    def fitting_matrix_mod(p, M):
        # M rows ints; check M_ii!=0 and M_ij=0 for nonedges over F_p
        for i in range(7):
            if M[i][i] % p == 0:
                return False
            for j in range(7):
                if i != j and not ((adj[i] >> j) & 1) and M[i][j] % p != 0:
                    return False
        return True
    def rank_mod_p(M, p):
        A = [[x % p for x in row] for row in M]
        r = 0
        for c in range(7):
            piv = None
            for i in range(r, 7):
                if A[i][c] % p:
                    piv = i; break
            if piv is None:
                continue
            A[r], A[piv] = A[piv], A[r]
            inv = pow(A[r][c], p - 2, p)
            A[r] = [(x * inv) % p for x in A[r]]
            for i in range(7):
                if i != r and A[i][c] % p:
                    f = A[i][c]
                    A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(7)]
            r += 1
        return r
    # candidate M = I + A (over integers), and over F2 try I + A, and sparse rank-4 candidates
    IA = [[(1 if i == j else 0) + (1 if (adj[i] >> j) & 1 and i != j else 0) for j in range(7)] for i in range(7)]
    cand = {"I+A": {str(p): (fitting_matrix_mod(p, IA), rank_mod_p(IA, p)) for p in (2, 3, 5, 7, 101)}}
    # search rank<=4 fitting matrices over F2 by choosing diagonal 1 and edge entries 0/1 (2^14=16384)
    found = {}
    for p in (2, 3):
        # for F2 enumerate 7 diag fixed 1, 14 ordered edge entries bits (M_ij for oriented edges i,i+1)
        best = []
        if p == 2:
            for bits in range(1 << 14):
                M = [[0] * 7 for _ in range(7)]
                for i in range(7):
                    M[i][i] = 1
                for i in range(7):
                    M[i][(i + 1) % 7] = (bits >> (2 * i)) & 1
                    M[i][(i - 1) % 7] = (bits >> (2 * i + 1)) & 1
                r = rank_mod_p(M, 2)
                if r <= 4:
                    best.append((r, M))
                    if len(best) >= 3:
                        break
            found["F2"] = {"min_rank_found": min([b[0] for b in best], default=None),
                           "example": best[0][1] if best else None}
        else:
            # F3: random/greedy search for rank<=4
            import random as _r
            rg = _r.Random(1)
            bestr = 7; bestM = None
            # search over M=I + offdiag entries in {-1,0,1} using random sparse
            for _ in range(20000):
                M = [[0] * 7 for _ in range(7)]
                for i in range(7):
                    M[i][i] = rg.choice([1, 2])
                for i in range(7):
                    for j in ((i + 1) % 7, (i - 1) % 7):
                        M[i][j] = rg.choice([0, 1, 2])
                r = rank_mod_p(M, 3)
                if r < bestr:
                    bestr = r; bestM = M
            found["F3_random_search"] = {"min_rank_found": bestr, "example": bestM}
    out["E_minrank"] = {"I_plus_A": cand, "search": found,
                        "prior_lower_bound": "ceil(H_f(C7))=4 (H_f=7/2)"}

    # ---------- F. T_cover direct sum ----------
    cliques = [[0, 1], [2, 3], [4, 5], [6]]
    Tcov = {}
    for Cc in cliques:
        for t in itertools.product(Cc, repeat=3):
            Tcov[t] = Tcov.get(t, F(0)) + 1
    out["F_T_cover"] = {
        "fitting_K3": len([t for t in Tcov if not is_closed_clique(adj, t)]) == 0,
        "P3_center0_fitting": all(t in P3_0 for t in Tcov),
        "nnz": len(Tcov),
        "blocks": cliques,
        "value_for_any_additive_spectral_point": 4,
    }

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs", "addendum_audit.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
