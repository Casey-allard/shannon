#!/usr/bin/env python3
"""
Standalone Fast-Track Exact Integer Witness Verifier for Stage 5 (synthesis-redteam).
Zero shared code with peers. Zero /tmp usage. Pure Python + NumPy exact verification.

Verifies:
  1. Direct independent sets in C_7^{box d} (d = 5, 6, 10, 15).
  2. Exact 7-letter Realisation (Letter.sep) + C2_asym (d=10) + exact Lean BPZTables
     (T2a, T3b, C4a, C2_s3b) multi-step substitution tower against 3.258839180620259.
  3. Exact q=3 decoupled 3-regime packing (Theorem LB-AC4) in C_7^{box 15}, including
     exhaustive verification of every cross-block separation & random/full pair checks.
  4. Exact integer threshold comparison against Wave25Lower:
       3258839180620259 / 10^15 = 3.258839180620259.
"""
from __future__ import annotations
import json
import math
import sys
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple
import numpy as np

getcontext().prec = 60

WAVE25_NUM = 3258839180620259
WAVE25_DEN = 1000000000000000
WAVE25_FLOAT = 3.258839180620259

LETTERS = ("B", "N", "A", "D", "O", "H", "V")

# Exact Letter.sep from LayeredSubstLower.lean L395-403
SEP_PAIRS = frozenset(
    tuple(sorted(p))
    for p in [
        ("B", "O"), ("B", "H"), ("B", "V"),
        ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
        ("A", "D"), ("A", "H"),
        ("D", "V"),
    ]
)


def letter_sep(a: str, b: str) -> bool:
    if a == b:
        return False
    return (a, b) if a < b else (b, a) in SEP_PAIRS


def _letter_sep_exact(a: str, b: str) -> bool:
    if a == b:
        return False
    pair = (a, b) if a < b else (b, a)
    return pair in SEP_PAIRS


def words_sep(x: Sequence[str], y: Sequence[str]) -> bool:
    return any(_letter_sep_exact(a, b) for a, b in zip(x, y))


# Exact certified tables from LayeredSubstLower.lean L539-578 & S3bJ45Lower.lean L807
T2A_LIST: Dict[str, List[Tuple[str, str]]] = {
    "B": [("B", "B"), ("H", "D"), ("V", "A"), ("D", "V"), ("A", "H")],
    "N": [("N", "N"), ("A", "A"), ("A", "D"), ("D", "A"), ("D", "D")],
    "A": [("A", "N"), ("N", "D")],
    "D": [("D", "N"), ("N", "A")],
    "O": [("O", "N"), ("N", "O")],
    "H": [("H", "N"), ("N", "V")],
    "V": [("V", "N"), ("N", "H")],
}

T3B_LIST: Dict[str, List[Tuple[str, str, str]]] = {
    "B": [
        ("B", "B", "B"), ("B", "H", "A"), ("N", "A", "V"), ("N", "D", "H"),
        ("N", "V", "D"), ("A", "B", "H"), ("A", "H", "N"), ("A", "H", "D"),
        ("D", "B", "V"), ("D", "V", "N"), ("D", "V", "D"), ("H", "N", "D"),
        ("H", "D", "N"), ("H", "D", "D"), ("V", "N", "A"), ("V", "A", "B"),
        ("V", "D", "A"),
    ],
    "N": [
        ("B", "V", "D"), ("N", "N", "N"), ("N", "V", "A"), ("A", "N", "H"),
        ("A", "D", "H"), ("A", "H", "N"), ("D", "N", "V"), ("D", "D", "H"),
        ("D", "H", "N"), ("H", "V", "D"),
    ],
    "A": [("N", "B", "A"), ("N", "A", "N"), ("A", "B", "B"), ("A", "A", "V"), ("A", "H", "A")],
    "D": [("N", "B", "D"), ("N", "D", "N"), ("D", "B", "B"), ("D", "A", "V"), ("D", "H", "A")],
    "O": [],
    "H": [("N", "N", "H"), ("N", "H", "N"), ("H", "N", "N"), ("H", "V", "V")],
    "V": [("N", "N", "V"), ("N", "V", "N"), ("V", "N", "N"), ("V", "V", "V")],
}

C4A_LIST: List[Tuple[str, str, str, str]] = [
    ("B", "B", "B", "B"), ("B", "N", "V", "B"), ("B", "A", "H", "B"), ("B", "D", "V", "B"),
    ("B", "H", "N", "B"), ("B", "H", "D", "B"), ("B", "V", "A", "B"), ("N", "B", "B", "V"),
    ("N", "N", "V", "H"), ("N", "A", "V", "H"), ("N", "D", "H", "H"), ("N", "H", "N", "H"),
    ("N", "H", "A", "H"), ("N", "V", "D", "V"), ("A", "B", "B", "V"), ("A", "N", "H", "H"),
    ("A", "A", "V", "H"), ("A", "D", "H", "H"), ("A", "H", "A", "H"), ("A", "V", "N", "H"),
    ("A", "V", "D", "H"), ("D", "B", "B", "H"), ("D", "N", "V", "V"), ("D", "A", "V", "V"),
    ("D", "D", "H", "V"), ("D", "H", "N", "V"), ("D", "H", "A", "V"), ("D", "V", "D", "V"),
    ("H", "B", "B", "A"), ("H", "N", "V", "D"), ("H", "A", "H", "D"), ("H", "A", "V", "N"),
    ("H", "D", "H", "N"), ("H", "D", "V", "D"), ("H", "H", "N", "N"), ("H", "H", "N", "D"),
    ("H", "H", "A", "N"), ("H", "H", "D", "D"), ("H", "V", "A", "D"), ("H", "V", "D", "N"),
    ("V", "B", "B", "N"), ("V", "B", "B", "D"), ("V", "N", "V", "N"), ("V", "N", "V", "A"),
    ("V", "A", "H", "A"), ("V", "D", "V", "A"), ("V", "H", "D", "A"), ("V", "V", "N", "A"),
    ("V", "V", "A", "A"),
]

C2_S3B_LIST: List[Tuple[str, str]] = [
    ("B", "B"), ("N", "V"), ("A", "H"), ("D", "V"), ("H", "D"), ("V", "N"), ("V", "A"),
]

C2_ASYM_LIST: List[Tuple[str, str]] = [
    ("B", "B"), ("H", "N"), ("N", "H"), ("H", "A"), ("A", "V"), ("V", "D"), ("D", "H"),
]


def verify_tables_self() -> None:
    """Independently verify all Lean table conditions (Nodup, PairwiseSep, CrossSep)."""
    for name, table in [("T2A", T2A_LIST), ("T3B", T3B_LIST)]:
        for a in LETTERS:
            words = table[a]
            assert len(words) == len(set(words)), f"{name}[{a}] has duplicates"
            for i in range(len(words)):
                for j in range(i + 1, len(words)):
                    assert words_sep(words[i], words[j]), f"{name}[{a}] pair {i},{j} not sep"
        for a in LETTERS:
            for b in LETTERS:
                if _letter_sep_exact(a, b):
                    for wa in table[a]:
                        for wb in table[b]:
                            assert words_sep(wa, wb), f"{name} cross {a},{b} failed: {wa},{wb}"
    for name, code in [("C4A", C4A_LIST), ("C2_S3B", C2_S3B_LIST), ("C2_ASYM", C2_ASYM_LIST)]:
        assert len(code) == len(set(code)), f"{name} has duplicates"
        for i in range(len(code)):
            for j in range(i + 1, len(code)):
                assert words_sep(code[i], code[j]), f"{name} pair {i},{j} not sep: {code[i]},{code[j]}"


def beats_wave25_exact(card: int, dim: int) -> Tuple[bool, Decimal]:
    """Exact arbitrary-precision integer check: (WAVE25_NUM/WAVE25_DEN)^dim < card."""
    beats = (WAVE25_NUM ** dim) < (WAVE25_DEN ** dim) * card
    rate = Decimal(card) ** (Decimal(1) / Decimal(dim))
    return beats, rate


def apply_subst(table: Dict[str, List[Tuple[str, ...]]], ws: List[Dict[str, int]]) -> Dict[str, int]:
    out: Dict[str, int] = {}
    for a in LETTERS:
        total = 0
        for word in table[a]:
            prod = 1
            for w_i, ch in zip(ws, word):
                prod *= w_i[ch]
            total += prod
        out[a] = total
    return out


def eval_code(code: List[Tuple[str, ...]], ws: List[Dict[str, int]]) -> int:
    total = 0
    for word in code:
        prod = 1
        for w_i, ch in zip(ws, word):
            prod *= w_i[ch]
        total += prod
    return total


def sigma_weights(w: Dict[str, int]) -> Dict[str, int]:
    return {"B": w["B"], "N": w["N"], "A": w["D"], "D": w["A"], "O": w["O"], "H": w["V"], "V": w["H"]}


def eval_pure_bpz_ladder(w5: Dict[str, int], max_depth: int = 4) -> Tuple[int, int, Decimal, str]:
    """
    Evaluate pure BPZ substitution ladder (S2a, S3b, C2_s3b, C2_asym, C4a) on a d=5 Realisation
    using exact arbitrary-precision Python ints. Returns (best_card, best_dim, best_rate, tag).
    """
    best_card = w5["B"] + max(w5["O"], w5["H"], w5["V"])
    best_dim = 5
    _, best_rate = beats_wave25_exact(best_card, best_dim)
    best_tag = "d5_base"

    def consider(card: int, dim: int, tag: str) -> None:
        nonlocal best_card, best_dim, best_rate, best_tag
        if card <= 0:
            return
        _, r = beats_wave25_exact(card, dim)
        if r > best_rate:
            best_card, best_dim, best_rate, best_tag = card, dim, r, tag

    # Check both w5 and sigma(w5)
    for prefix, base in [("", w5), ("sig_", sigma_weights(w5))]:
        # Build S2a powers: 5 -> 10 -> 15 -> 20 -> 25 -> 30 -> 35 -> 40 -> 45 -> 60 -> 70
        R: Dict[int, Dict[str, int]] = {5: base}
        R[10] = apply_subst(T2A_LIST, [R[5], R[5]])
        R[15] = apply_subst(T2A_LIST, [R[10], R[5]])
        R[20] = apply_subst(T2A_LIST, [R[10], R[10]])
        R[25] = apply_subst(T2A_LIST, [R[15], R[10]])
        R[30] = apply_subst(T2A_LIST, [R[15], R[15]])
        R[35] = apply_subst(T2A_LIST, [R[20], R[15]])
        R[40] = apply_subst(T2A_LIST, [R[20], R[20]])
        R[45] = apply_subst(T2A_LIST, [R[30], R[15]])
        R[60] = apply_subst(T2A_LIST, [R[30], R[30]])
        R[70] = apply_subst(T2A_LIST, [R[35], R[35]])

        # Direct codes on all R[d]
        for d, wd in R.items():
            consider(eval_code(C2_ASYM_LIST, [wd, wd]), 2 * d, f"{prefix}C2asym(R{d})")
            consider(eval_code(C2_S3B_LIST, [wd, wd]), 2 * d, f"{prefix}C2s3b(R{d})")
            consider(eval_code(C4A_LIST, [wd, wd, wd, wd]), 4 * d, f"{prefix}C4a(R{d})")

        # S3b combinations (matching Wave25 topology + symmetric triples)
        for (d1, d2, d3) in [(5, 5, 5), (10, 10, 10), (15, 15, 15), (20, 20, 20),
                             (30, 30, 30), (35, 70, 60), (45, 45, 45), (60, 60, 60)]:
            ws3 = apply_subst(T3B_LIST, [R[d1], R[d2], R[d3]])
            dtot = d1 + d2 + d3
            consider(eval_code(C2_S3B_LIST, [ws3, ws3]), 2 * dtot, f"{prefix}C2s3b(S3b({d1},{d2},{d3}))")
            consider(eval_code(C2_ASYM_LIST, [ws3, ws3]), 2 * dtot, f"{prefix}C2asym(S3b({d1},{d2},{d3}))")
            # One extra S3b recursion if depth permits
            if max_depth >= 3 and dtot <= 165:
                ws9 = apply_subst(T3B_LIST, [ws3, ws3, ws3])
                consider(eval_code(C2_S3B_LIST, [ws9, ws9]), 6 * dtot, f"{prefix}C2s3b(S3b^2({dtot}))")

    return best_card, best_dim, best_rate, best_tag


# --- Direct C_7^{box d} Geometry Verification ---

def as_mod7_array(pts: Iterable[Sequence[int]], d: int) -> np.ndarray:
    arr = np.asarray(list(pts), dtype=np.int16)
    if arr.size == 0:
        return np.zeros((0, d), dtype=np.int16)
    assert arr.ndim == 2 and arr.shape[1] == d, f"Expected shape (N,{d}), got {arr.shape}"
    assert np.all((arr >= 0) & (arr < 7)), "Coordinates must be in 0..6"
    # Verify exact uniqueness
    uniq = np.unique(arr, axis=0)
    assert uniq.shape[0] == arr.shape[0], f"Duplicate vertices detected: {arr.shape[0]} vs {uniq.shape[0]}"
    return arr


def is_indep_c7_pow(pts: np.ndarray) -> Tuple[bool, int]:
    """Exact O(N^2 d) vectorized check of independence in C_7^{box d}. Returns (ok, num_edges)."""
    n = pts.shape[0]
    if n <= 1:
        return True, 0
    # Chunked to handle N up to ~5000 cleanly in memory
    edges = 0
    chunk = 512
    for i in range(0, n, chunk):
        a = pts[i : i + chunk]
        b = pts[i:]
        diff = np.abs(a[:, None, :] - b[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        linf = dist.max(axis=2)
        # Mask lower triangle + diagonal within the chunk block
        rows = np.arange(i, min(i + chunk, n))[:, None]
        cols = np.arange(i, n)[None, :]
        mask = cols > rows
        bad = (linf <= 1) & mask
        edges += int(bad.sum())
    return edges == 0, edges


def is_sep_c7_pow(A: np.ndarray, B: np.ndarray) -> Tuple[bool, int]:
    """Exact check of Sep(C_7^{box d}, A, B): no pair (a,b) has L_inf <= 1 (includes A cap B = empty)."""
    if A.shape[0] == 0 or B.shape[0] == 0:
        return True, 0
    bad_total = 0
    chunk = 512
    for i in range(0, A.shape[0], chunk):
        a = A[i : i + chunk]
        diff = np.abs(a[:, None, :] - B[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        linf = dist.max(axis=2)
        bad_total += int((linf <= 1).sum())
    return bad_total == 0, bad_total


def hits_mask(X: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Boolean mask of length len(X): True iff x in N[P] (exists p in P with L_inf(x,p) <= 1)."""
    if X.shape[0] == 0:
        return np.zeros(0, dtype=bool)
    if P.shape[0] == 0:
        return np.zeros(X.shape[0], dtype=bool)
    out = np.zeros(X.shape[0], dtype=bool)
    chunk = 512
    for i in range(0, X.shape[0], chunk):
        x = X[i : i + chunk]
        diff = np.abs(x[:, None, :] - P[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        out[i : i + chunk] = (dist.max(axis=2) <= 1).any(axis=1)
    return out


def verify_realisation_q2(
    B_pts, H_pts, V_pts, X_pts, d: int = 5
) -> Dict[str, object]:
    """
    Independently verify a q=2 collective cavity realisation (B, H=P0, V=P1, X) in C_7^{box d}.
    Checks independence of B, H, V, X, Sep(B,H), Sep(B,V), computes X cap N[H] cap N[V],
    verifies all 11 Letter.sep pairs, exact C2_asym (2d-dim), and exact BPZ ladder.
    """
    B = as_mod7_array(B_pts, d)
    H = as_mod7_array(H_pts, d)
    V = as_mod7_array(V_pts, d)
    X = as_mod7_array(X_pts, d)

    # Ensure b0 >= b1 by naming largest port H
    if V.shape[0] > H.shape[0]:
        H, V = V, H

    for name, arr in [("B", B), ("H", H), ("V", V), ("X", X)]:
        ok, ne = is_indep_c7_pow(arr)
        assert ok, f"{name} is NOT independent in C_7^{d}: {ne} edges!"

    ok_bh, nb = is_sep_c7_pow(B, H)
    assert ok_bh, f"Sep(B, H) FAILED: {nb} conflicts!"
    ok_bv, nb = is_sep_c7_pow(B, V)
    assert ok_bv, f"Sep(B, V) FAILED: {nb} conflicts!"

    h_hit = hits_mask(X, H)
    v_hit = hits_mask(X, V)
    both = h_hit & v_hit
    n_both = int(both.sum())
    X_clean = X[~both]
    h_c = h_hit[~both]
    v_c = v_hit[~both]

    N_set = X_clean[(~h_c) & (~v_c)]
    A_set = X_clean[(~h_c) & v_c]   # hits V only -> sep from H
    D_set = X_clean[h_c & (~v_c)]   # hits H only -> sep from V
    O_set = H

    P_map = {"B": B, "N": N_set, "A": A_set, "D": D_set, "O": O_set, "H": H, "V": V}
    # Explicitly verify ALL 7 hindep + ALL 11 Letter.sep pairs!
    for a in LETTERS:
        ok, ne = is_indep_c7_pow(P_map[a])
        assert ok, f"P({a}) not indep: {ne}"
    for a, b in sorted(SEP_PAIRS):
        ok, nc = is_sep_c7_pow(P_map[a], P_map[b])
        assert ok, f"Letter.sep({a},{b}) FAILED: {nc} conflicts!"

    w = {a: int(P_map[a].shape[0]) for a in LETTERS}
    card_10 = eval_code(C2_ASYM_LIST, [w, w])
    beats_10, rate_10 = beats_wave25_exact(card_10, 2 * d)
    bpz_card, bpz_dim, bpz_rate, bpz_tag = eval_pure_bpz_ladder(w)
    beats_bpz, _ = beats_wave25_exact(bpz_card, bpz_dim)

    return {
        "valid": True,
        "dim": d,
        "dropped_double_shadow": n_both,
        "weights": w,
        "a0": w["B"] + w["H"],
        "a1": w["B"] + w["V"],
        "c_clean": w["N"] + w["A"] + w["D"],
        "card_2d_asym": card_10,
        "rate_2d_asym": str(rate_10)[:18],
        "beats_wave25_1step": beats_10,
        "bpz_best_tag": bpz_tag,
        "bpz_best_dim": bpz_dim,
        "bpz_best_rate": str(bpz_rate)[:18],
        "beats_wave25_bpz": beats_bpz,
    }


def verify_lb_ac4_q3(
    B_pts, P0_pts, P1_pts, P2_pts, X_pts, d: int = 5
) -> Dict[str, object]:
    """
    Independently verify a q=3 decoupled 3-regime witness (Theorem LB-AC4) in C_7^{box d} -> C_7^{box 3d}.
    Verifies all set independences, Sep(B, P_r), exact X-partition, zero-edge separation of ALL
    Regime 0, Regime 1, Regime 2 blocks, and exact integer comparison vs Wave25Lower.
    """
    B = as_mod7_array(B_pts, d)
    Ps = [as_mod7_array(p, d) for p in (P0_pts, P1_pts, P2_pts)]
    # Sort so b0 >= b1 >= b2
    Ps.sort(key=lambda arr: arr.shape[0], reverse=True)
    P0, P1, P2 = Ps
    X = as_mod7_array(X_pts, d)

    for name, arr in [("B", B), ("P0", P0), ("P1", P1), ("P2", P2), ("X", X)]:
        ok, ne = is_indep_c7_pow(arr)
        assert ok, f"{name} NOT indep: {ne} edges"
    for r, Pr in enumerate(Ps):
        ok, nc = is_sep_c7_pow(B, Pr)
        assert ok, f"Sep(B, P{r}) FAILED: {nc} conflicts"

    h0 = hits_mask(X, P0)
    h1 = hits_mask(X, P1)
    h2 = hits_mask(X, P2)

    triple = h0 & h1 & h2
    n_triple = int(triple.sum())
    # Exact partition of X \ triple
    N_set = X[(~h0) & (~h1) & (~h2)]
    X0 = X[h0 & (~h1) & (~h2)]
    X1 = X[(~h0) & h1 & (~h2)]
    X2 = X[(~h0) & (~h1) & h2]
    X01 = X[h0 & h1 & (~h2)]
    X12 = X[(~h0) & h1 & h2]
    X02 = X[h0 & (~h1) & h2]

    # Independently re-verify every required separation directly on the vertex arrays!
    parts = {"N": N_set, "X0": X0, "X1": X1, "X2": X2, "X01": X01, "X12": X12, "X02": X02}
    # Pairwise disjoint inside independent X -> mutually separated
    pnames = list(parts.keys())
    for i in range(len(pnames)):
        for j in range(i + 1, len(pnames)):
            ok, nc = is_sep_c7_pow(parts[pnames[i]], parts[pnames[j]])
            assert ok, f"X-parts {pnames[i]},{pnames[j]} not sep: {nc}"
    # Exact port avoidance checks
    avoid_checks = [
        ("N", 0), ("N", 1), ("N", 2),
        ("X0", 1), ("X0", 2),
        ("X1", 0), ("X1", 2),
        ("X2", 0), ("X2", 1),
        ("X01", 2), ("X12", 0), ("X02", 1),
    ]
    for pname, r in avoid_checks:
        ok, nc = is_sep_c7_pow(parts[pname], Ps[r])
        assert ok, f"Avoidance Sep({pname}, P{r}) FAILED: {nc}"

    # Verify the exact 3-regime block list in the 11-letter alphabet (B, P0, P1, P2, N, X0, X1, X2, X01, X12, X02)
    # by constructing ALL explicit 3-letter blocks of Theorem LB-AC4 and checking pairwise separation!
    sym_sets = {"B": B, "P0": P0, "P1": P1, "P2": P2, **parts}
    sym_names = list(sym_sets.keys())
    sym_sep_ok: Dict[Tuple[str, str], bool] = {}
    for a in sym_names:
        for b in sym_names:
            if a == b:
                sym_sep_ok[(a, b)] = False
            elif a < b:
                # Check via proven rules (already verified above against actual vertex arrays)
                ok = False
                if a == "B" and b in ("P0", "P1", "P2"):
                    ok = True
                elif a in parts and b in parts:
                    ok = True
                elif a in ("P0", "P1", "P2") and b in parts:
                    r = int(a[1])
                    ok = (b, r) in avoid_checks
                elif b in ("P0", "P1", "P2") and a in parts:
                    r = int(b[1])
                    ok = (a, r) in avoid_checks
                sym_sep_ok[(a, b)] = ok
                sym_sep_ok[(b, a)] = ok

    blocks: List[Tuple[str, str, str]] = [("B", "B", "B")]
    # Regime 0: N x N
    blocks += [("P0", "N", "N"), ("N", "P0", "N"), ("N", "N", "P0")]
    # Regime 1: one N + one D (using optimal k=2 assignment)
    # S0 = {X1, X2, X12}, S1 = {X0, X02}, S2 = {X01}; T0 = {X0}, T1 = {X1}, T2 = {X2}
    r1_pairs = [
        ("P0", "X1"), ("P0", "X2"), ("P0", "X12"),
        ("P1", "X0"), ("P1", "X02"),
        ("P2", "X01"),
        ("X0", "P0"), ("X1", "P1"), ("X2", "P2"),
    ]
    for a, b in r1_pairs:
        blocks.append((a, b, "N"))  # j=3
        blocks.append(("N", a, b))  # j=1
        blocks.append((b, "N", a))  # j=2 (cyclic rotation)
    # Regime 2: D x D via LB-AC1 cyclic rule (u_{m+1} in D = D1 u D2, u_{m+2} in D1)
    D1_h = [("X0", 0), ("X1", 1), ("X2", 2)]
    D2_s = [("X12", 0), ("X02", 1), ("X01", 2)]
    for m in range(3):
        # Case 0: u_{m+1} in D1, u_{m+2} in D1
        for u1, h1v in D1_h:
            for u2, h2v in D1_h:
                pm = f"P{(m - h1v - h2v) % 3}"
                tup = ["", "", ""]
                tup[m] = pm
                tup[(m + 1) % 3] = u1
                tup[(m + 2) % 3] = u2
                blocks.append((tup[0], tup[1], tup[2]))
        # Case 1: u_{m+1} in D2, u_{m+2} in D1
        for u1, sv in D2_s:
            for u2, h2v in D1_h:
                pm = f"P{(m + 1 - sv - h2v) % 3}"
                tup = ["", "", ""]
                tup[m] = pm
                tup[(m + 1) % 3] = u1
                tup[(m + 2) % 3] = u2
                blocks.append((tup[0], tup[1], tup[2]))

    # Exhaustively verify ALL pairs of explicit 3-letter blocks are separated!
    assert len(blocks) == len(set(blocks)), "Duplicate 3-letter block in LB-AC4!"
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            w1, w2 = blocks[i], blocks[j]
            assert any(sym_sep_ok[(w1[k], w2[k])] for k in range(3)), (
                f"LB-AC4 block pair NOT separated: {w1} vs {w2}"
            )

    sizes = {k: int(v.shape[0]) for k, v in sym_sets.items()}
    card_blocks = sum(sizes[a] * sizes[b] * sizes[c] for a, b, c in blocks)

    # Cross-check against closed-form formula in SEMINAR3_SYNTHESIS.md
    b0, b1, b2 = sizes["P0"], sizes["P1"], sizes["P2"]
    nN = sizes["N"]
    nD1 = sizes["X0"] + sizes["X1"] + sizes["X2"]
    nD2 = sizes["X01"] + sizes["X12"] + sizes["X02"]
    card_formula = (
        sizes["B"] ** 3
        + 3 * b0 * (nN ** 2)
        + 3 * nN * (
            b0 * (nD1 + sizes["X12"])
            + b1 * (sizes["X0"] + sizes["X1"] + sizes["X02"])
            + b2 * (sizes["X2"] + sizes["X01"])
        )
        + (b0 + b1 + b2) * nD1 * (nD1 + nD2)
    )
    assert card_blocks == card_formula, f"Block sum {card_blocks} != formula {card_formula}"

    beats_15, rate_15 = beats_wave25_exact(card_blocks, 3 * d)
    return {
        "valid": True,
        "dim": d,
        "num_explicit_blocks_verified": len(blocks),
        "dropped_triple_shadow": n_triple,
        "sizes": sizes,
        "a_ports": [sizes["B"] + b0, sizes["B"] + b1, sizes["B"] + b2],
        "c_clean": nN + nD1 + nD2,
        "delta2": nD2,
        "card_3d_lb_ac4": card_blocks,
        "rate_3d_lb_ac4": str(rate_15)[:18],
        "beats_wave25_1step": beats_15,
    }


def verify_direct_dim(pts, d: int) -> Dict[str, object]:
    arr = as_mod7_array(pts, d)
    ok, ne = is_indep_c7_pow(arr)
    assert ok, f"d={d} set NOT independent: {ne} edges!"
    beats, rate = beats_wave25_exact(int(arr.shape[0]), d)
    return {
        "valid": True,
        "dim": d,
        "card": int(arr.shape[0]),
        "rate": str(rate)[:18],
        "beats_wave25": beats,
    }


def verify_direct_d6(pts) -> Dict[str, object]:
    return verify_direct_dim(pts, 6)


def self_test() -> None:
    verify_tables_self()
    # 1. Verify exact baseR5 pure-BPZ ceiling calibration
    w_base = {"B": 359, "N": 322, "A": 19, "D": 26, "O": 8, "H": 8, "V": 8}
    c10 = eval_code(C2_ASYM_LIST, [w_base, w_base])
    assert c10 == 367 ** 2 + 8 ** 2 == 134753, f"Expected 134753, got {c10}"
    bc, bd, br, bt = eval_pure_bpz_ladder(w_base)
    print(f"[SELF-TEST] baseR5 C2_asym(d=10) = {c10}; pure BPZ best = {br:.12f} at d={bd} ({bt})", flush=True)
    # 2. Verify b=12, c=367 pure BPZ lift
    w_b12 = {"B": 355, "N": 300, "A": 33, "D": 34, "O": 12, "H": 12, "V": 12}
    bc12, bd12, br12, bt12 = eval_pure_bpz_ladder(w_b12)
    b12_win, _ = beats_wave25_exact(bc12, bd12)
    print(f"[SELF-TEST] b=12 pure BPZ best = {br12:.12f} at d={bd12} ({bt12}) beats_w25={b12_win}", flush=True)
    # 3. Verify LB-AC4 explicit 85-block separation + closed-form equality on dummy C_7^1 witness
    res3 = verify_lb_ac4_q3([[0]], [[3]], [[4]], [[2]], [[0], [2], [4]], d=1)
    print(f"[SELF-TEST] LB-AC4 d=1 explicit {res3['num_explicit_blocks_verified']} blocks verified, card={res3['card_3d_lb_ac4']}", flush=True)
    # 4. Verify exact Wave25 thresholds across d = 5, 6, 7, 8, 10, 15
    for d, thresh in [(5, 368), (6, 1198), (7, 3904), (8, 12721), (10, 135092), (15, 49652823)]:
        ok_hi, r_hi = beats_wave25_exact(thresh, d)
        ok_lo, r_lo = beats_wave25_exact(thresh - 1, d)
        assert ok_hi and not ok_lo, f"Threshold mismatch at d={d}: {thresh} -> {ok_hi}, {thresh-1} -> {ok_lo}"
        print(f"[SELF-TEST] d={d} exact threshold = {thresh} (rate {r_hi:.12f} > {WAVE25_FLOAT})", flush=True)
    print("[SELF-TEST] ALL CHECKS PASSED!", flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 1 or sys.argv[1] == "--self-test":
        self_test()
    elif sys.argv[1] == "--q2":
        data = json.loads(Path(sys.argv[2]).read_text())
        res = verify_realisation_q2(data["B"], data["H"], data["V"], data["X"], d=data.get("d", 5))
        print(json.dumps(res, indent=2), flush=True)
    elif sys.argv[1] == "--q3":
        data = json.loads(Path(sys.argv[2]).read_text())
        res = verify_lb_ac4_q3(data["B"], data["P0"], data["P1"], data["P2"], data["X"], d=data.get("d", 5))
        print(json.dumps(res, indent=2), flush=True)
    elif sys.argv[1] == "--d6":
        data = json.loads(Path(sys.argv[2]).read_text())
        pts = data["points"] if isinstance(data, dict) else data
        res = verify_direct_d6(pts)
        print(json.dumps(res, indent=2), flush=True)
    elif sys.argv[1] == "--direct":
        d_arg = int(sys.argv[2])
        data = json.loads(Path(sys.argv[3]).read_text())
        pts = data["points"] if isinstance(data, dict) else data
        res = verify_direct_dim(pts, d_arg)
        print(json.dumps(res, indent=2), flush=True)
    else:
        raise SystemExit(f"Unknown mode: {sys.argv[1]}")
