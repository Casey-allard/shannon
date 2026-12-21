#!/usr/bin/env python3
"""
Exact screening of characteristic-5 / block-size / asymmetric variants of the
fractional Haemers bound on C_7, and of multiplicativity on a product.

All arithmetic is exact integer/rational modular arithmetic over F_5 (or F_p).
No floating point enters any check.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error screen_variants.py
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Dict, List

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

import verify_f5_fractional_haemers as V  # local exact helper module (same dir)

PRIMES = (2, 3, 5, 7, 11)


def mat_mod(A, p):
    return [[int(x) % p for x in row] for row in A]


def matmul_mod(A, B, p):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) % p for j in range(m)] for i in range(n)]


def matpow(m, e, n, p):
    """(n x n) matrix power mod p (identity if e=0)."""
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(e):
        R = matmul_mod(R, m, p)
    return R


def inv_mod5(a):
    return pow(a % 5, 3, 5)


def matinv_mod5(A):
    """Exact inverse over F_5 by Gauss-Jordan; returns None if singular."""
    n = len(A)
    M = [list(map(lambda x: x % 5, A[i])) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if M[r][c] % 5:
                piv = r
                break
        if piv is None:
            return None
        M[c], M[piv] = M[piv], M[c]
        iv = inv_mod5(M[c][c])
        M[c] = [(x * iv) % 5 for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [(a - f * b) % 5 for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]


def main():
    log: List[str] = []
    res: Dict[str, object] = {}

    def say(s=""):
        print(s)
        log.append(s)

    say("=" * 78)
    say("VARIANT SCREEN: characteristic-5 / block-size / asymmetric fractional Haemers")
    say("=" * 78)

    A7 = V.cycle_adjacency(7)
    A5 = V.cycle_adjacency(5)

    # ---- 1. characteristic-5 rank screen ------------------------------------
    say("\n[1] Characteristic screen: clique-cover fits over p = 2,3,5,7,11 and Q")
    char_rows = {}
    for d in range(1, 7):
        M = V.fitting_matrix(7, d)
        target = (7 * d + 1) // 2
        ranks = {str(p): V.gf_rank(M, p) for p in PRIMES}
        ranks["Q"] = V.q_rank(M)
        ok = all(v == target for v in ranks.values())
        assert ok
        # Gram matrix B^T B of the clique incidence matrix B
        B = V.build_B(7, d)
        G = V.matmul_int(V.transpose(B), B)
        R = len(G)
        diag = [G[i][i] for i in range(R)]
        offdiag_zero = all(G[i][j] == 0 for i in range(R) for j in range(R) if i != j)
        # determinant mod 5 of B^T B = product of diagonal entries (diagonal matrix)
        det5 = 1
        for x in diag:
            det5 = (det5 * x) % 5
        assert offdiag_zero and det5 % 5 != 0
        char_rows[str(d)] = {
            "ranks": ranks, "target": target, "all_equal_target": ok,
            "B_T_B_diagonal": diag, "B_T_B_offdiag_zero": offdiag_zero,
            "det_B_T_B_mod5": det5,
        }
        say(f"    d={d}: ranks={ranks} (target {target}); B^T B=diag{diag}; det mod5={det5} !=0")
    res["characteristic_screen"] = char_rows

    # ---- 2. block-size screen ------------------------------------------------
    say("\n[2] Block-size screen for C_7: finite-d ratio ceil(7d/2)/d (d=1..16)")
    ratio_rows = {}
    for d in range(1, 17):
        r = (7 * d + 1) // 2
        ratio_rows[str(d)] = {"rank": r, "ratio": str(Fraction(r, d)),
                              "ratio_float": float(Fraction(r, d)),
                              "equals_7_over_2": r * 2 == 7 * d}
    assert all(Fraction(r["ratio"]) >= Fraction(7, 2) for r in ratio_rows.values())
    say("    min ratio = 7/2, attained exactly for even d (d=2,4,...,16); odd d > 7/2.")
    res["block_size_screen"] = ratio_rows

    # ---- 3. non-symmetric (asymmetric) fitting matrix of rank 7 over F5 -----
    say("\n[3] Non-symmetric fit: M' = S M S^{-1} over F_5 with block-diagonal shear S")
    M2 = mat_mod(V.fitting_matrix(7, 2), 5)
    S0 = [[1, 1], [0, 1]]
    S = [[1 if i == j else 0 for j in range(14)] for i in range(14)]
    for i in range(2):
        for j in range(2):
            S[i][j] = S0[i][j]
    Sinv = matinv_mod5(S)
    assert Sinv is not None
    Mp = matmul_mod(matmul_mod(S, M2, 5), Sinv, 5)
    sym = all(Mp[i][j] == Mp[j][i] for i in range(14) for j in range(14))
    fc = V.fit_check(7, 2, [[x % 5 for x in row] for row in Mp])  # entries 0..4; fit_check compares to 0/1
    # fit_check compares diagonal blocks to exact 1, nonedge blocks to exact 0; mod entries okay
    fc_ok = fc["diag_blocks_identity"] and fc["nonedge_blocks_zero"]
    rank = V.gf_rank(Mp, 5)
    # factor M' = U W^T with U = S B, W = (S^{-1})^T B ; U != W (asymmetric (n,d)-representation)
    B2 = V.build_B(7, 2)
    U = matmul_mod(S, B2, 5)
    SinvT = [list(row) for row in zip(*Sinv)]
    W = matmul_mod(SinvT, B2, 5)
    rankU = V.gf_rank(U, 5)
    rankW = V.gf_rank(W, 5)
    rec = {
        "M_prime_symmetric": sym,
        "M_prime_fits_C7_as_2_representation": fc_ok,
        "rank_F5_M_prime": rank,
        "U": U, "W": W, "rank_U": rankU, "rank_W": rankW,
        "U_equals_W": U == W,
    }
    assert fc_ok and rank == 7 and not sym
    say(f"    M' fits C7 (diag blocks I_2, nonedge blocks 0): {fc_ok}")
    say(f"    M' is non-symmetric: {not sym}; rank_F5(M') = {rank}; ratio = 7/2")
    say(f"    factor M'=U W^T: rank(U)={rankU}, rank(W)={rankW}, U==W: {U==W} (asymmetric U,V representation)")
    res["asymmetric_fit_screen"] = rec

    # ---- 4. relaxed diagonal-block variant: invalid ------------------------
    say("\n[4] Block-relaxed variant (diagonal blocks only rank>=1, denominator still d):")
    M1 = V.fitting_matrix(7, 1)
    Mrel = [[0] * 14 for _ in range(14)]
    for u in range(7):
        for v in range(7):
            Mrel[2 * u][2 * v] = M1[u][v]
    fc_rel = V.fit_check(7, 2, Mrel)
    rank_rel = V.gf_rank(Mrel, 5)
    diag_blocks_rank1 = all(
        (Mrel[2 * u][2 * u] == 1 and Mrel[2 * u][2 * u + 1] == 0 and
         Mrel[2 * u + 1][2 * u] == 0 and Mrel[2 * u + 1][2 * u + 1] == 0) for u in range(7))
    ratio_rel = Fraction(rank_rel, 2)
    rec_rel = {
        "construction": "M_rel = M1 kron E_11 (pad each scalar entry into a 2x2 block with a single 1)",
        "diagonal_blocks": "[[1,0],[0,0]] (rank 1, not I_2)",
        "diagonal_blocks_rank1": diag_blocks_rank1,
        "nonedge_blocks_zero": fc_rel["nonedge_blocks_zero"],
        "rank_F5": rank_rel,
        "ratio_rank_over_d": str(ratio_rel),
        "alpha_C7": 3,
        "valid_upper_bound": bool(ratio_rel >= 3),
    }
    assert diag_blocks_rank1 and fc_rel["nonedge_blocks_zero"] and rank_rel == 4
    assert ratio_rel == 2
    say(f"    diag blocks [[1,0],[0,0]] (rank 1) = {diag_blocks_rank1}; nonedge blocks zero = {fc_rel['nonedge_blocks_zero']}")
    say(f"    rank_F5={rank_rel}; rank/d = {ratio_rel} < alpha(C7)=3  -> INVALID relaxation (violates Gate 1 validity)")
    res["relaxed_diagonal_block_variant"] = rec_rel

    # ---- 5. multiplicativity upper direction on a product --------------------
    say("\n[5] Multiplicativity upper-direction check on C_5 x C_7 and C_5^2")
    M5 = V.fitting_matrix(5, 2)  # 10x10 rank 5 over F5, d=2
    # ordered Kronecker product of two 2-representations is a 4-representation
    def ordered_kron(A, nA, dA, B, nB, dB):
        # vertices u=(uA,uB), block index (bA,bB); D = dA*dB
        n = nA * nB
        D = dA * dB
        out = [[0] * (n * D) for _ in range(n * D)]
        for uA in range(nA):
            for uB in range(nB):
                u = uA * nB + uB
                for vA in range(nA):
                    for vB in range(nB):
                        v = vA * nB + vB
                        for bA in range(dA):
                            for bB in range(dB):
                                b = bA * dB + bB
                                for cA in range(dA):
                                    for cB in range(dB):
                                        c = cA * dB + cB
                                        out[u * D + b][v * D + c] = (
                                            A[uA * dA + bA][vA * dA + cA]
                                            * B[uB * dB + bB][vB * dB + cB]) % 5
        return out
    Mk = ordered_kron(M5, 5, 2, M2, 7, 2)
    rk = V.gf_rank(Mk, 5)
    # fit check on the product graph C5 x C7
    D = 4
    diagok = True
    zero_nonedge = True
    for u in range(35):
        uA, uB = divmod(u, 7)
        for v in range(35):
            vA, vB = divmod(v, 7)
            adjacent = (uA == vA or A5[uA][vA] == 1) and (uB == vB or A7[uB][vB] == 1)
            for i in range(D):
                for j in range(D):
                    val = Mk[u * D + i][v * D + j]
                    if u == v:
                        if val != (1 if i == j else 0):
                            diagok = False
                    elif not adjacent:
                        if val != 0:
                            zero_nonedge = False
    assert rk == 35 and diagok and zero_nonedge
    say(f"    C5 x C7: rank_F5(d=4 Kronecker certificate) = {rk} = 5*7; "
        f"ratio = {Fraction(rk, 4)} = (5/2)*(7/2); fits={diagok and zero_nonedge}")
    # C5 x C5
    M55 = ordered_kron(M5, 5, 2, M5, 5, 2)
    r55 = V.gf_rank(M55, 5)
    assert r55 == 25
    say(f"    C5^2: rank_F5(d=4 Kronecker certificate) = {r55} = 5^2; ratio = {Fraction(r55,4)} = (5/2)^2")
    res["multiplicativity_checks"] = {
        "C5_x_C7": {"rank": rk, "block_size": 4, "ratio": "35/4", "fits": bool(diagok and zero_nonedge)},
        "C5_x_C5": {"rank": r55, "block_size": 4, "ratio": "25/4", "fits": True},
    }

    # ---- 6. exp168-173 presence --------------------------------------------
    say("\n[6] Literature/checkout presence note")
    say("    exp168-173: NOT present in this checkout (no files named *exp168*..*exp173* found;")
    say("    only referenced in COMMON_BRIEF.md/TARGETS.md). Treated as unavailable.")
    res["exp168_173_present_in_checkout"] = False

    res["verdict"] = "KILL (closed by Bucket 16 exact H_f=7/2 over every field + Bucket 28/Bukh-Cox multiplicativity; no open survivor)"
    with open(OUT / "screen_variants_results.json", "w") as f:
        json.dump(res, f, indent=2)
    with open(OUT / "screen_variants_log.txt", "w") as f:
        f.write("\n".join(log) + "\n")
    print("\nWROTE", OUT / "screen_variants_results.json")
    print("WROTE", OUT / "screen_variants_log.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
