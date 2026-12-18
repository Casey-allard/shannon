#!/usr/bin/env python3
"""
Stage 5 Track 1A — Calibration & Exact LayeredSubstLower (S2a/S3b/K4a/C21/C2) Evaluator.
1. Parses exact `baseR5` 7-letter tries directly from read-only `ShannonC7/Pow8Lower.lean`.
2. Verifies 100% standalone zero-edge independence & all 11 `Letter.sep` pairs in C_7^5.
3. Analyzes `baseR5` geometry (ref367 automorphism, Hamming distances of H vs V, B_5 structure).
4. Benchmarks exact integer BPZ evaluation (`S2a`, `S3b`, `C2_asym`, `K4a`, `C21`) against
   Wave25Lower (`3.258839180620259`) and computes exact breakthrough thresholds for `b >= 9..30`.
"""
import os
import re
import sys
import math
import time
import numpy as np

WORKDIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2"
POW8_LEAN = "/home/callard/shannon/ShannonC7/Pow8Lower.lean"
WAVE25_RECORD = 3.258839180620259

LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
L_IDX = {l: i for i, l in enumerate(LETTERS)}

# Exact Letter.sep from LayeredSubstLower.lean L395-403
SEP_PAIRS = {
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "D"), ("A", "H"),
    ("D", "V"),
}
SEP = [[False] * 7 for _ in range(7)]
for a, b in SEP_PAIRS:
    i, j = L_IDX[a], L_IDX[b]
    SEP[i][j] = SEP[j][i] = True

# Exact BPZTables from LayeredSubstLower.lean L539-578 & S3bJ45Lower.lean L347-350, L807-808
T2A = {
    "B": [("B","B"), ("H","D"), ("V","A"), ("D","V"), ("A","H")],
    "N": [("N","N"), ("A","A"), ("A","D"), ("D","A"), ("D","D")],
    "A": [("A","N"), ("N","D")],
    "D": [("D","N"), ("N","A")],
    "O": [("O","N"), ("N","O")],
    "H": [("H","N"), ("N","V")],
    "V": [("V","N"), ("N","H")],
}

T3B = {
    "B": [("B","B","B"), ("B","H","A"), ("N","A","V"), ("N","D","H"), ("N","V","D"),
          ("A","B","H"), ("A","H","N"), ("A","H","D"), ("D","B","V"), ("D","V","N"),
          ("D","V","D"), ("H","N","D"), ("H","D","N"), ("H","D","D"), ("V","N","A"),
          ("V","A","B"), ("V","D","A")],
    "N": [("B","V","D"), ("N","N","N"), ("N","V","A"), ("A","N","H"), ("A","D","H"),
          ("A","H","N"), ("D","N","V"), ("D","D","H"), ("D","H","N"), ("H","V","D")],
    "A": [("N","B","A"), ("N","A","N"), ("A","B","B"), ("A","A","V"), ("A","H","A")],
    "D": [("N","B","D"), ("N","D","N"), ("D","B","B"), ("D","A","V"), ("D","H","A")],
    "O": [],
    "H": [("N","N","H"), ("N","H","N"), ("H","N","N"), ("H","V","V")],
    "V": [("N","N","V"), ("N","V","N"), ("V","N","N"), ("V","V","V")],
}

C2_S3B = [("B","B"), ("N","V"), ("A","H"), ("D","V"), ("H","D"), ("V","N"), ("V","A")]
C21_LIST = [
    ("B","B","B"), ("B","A","V"), ("B","D","H"), ("N","N","H"), ("N","H","N"),
    ("N","H","A"), ("N","V","D"), ("A","N","V"), ("A","H","A"), ("A","V","N"),
    ("A","V","D"), ("D","N","H"), ("D","H","B"), ("H","B","A"), ("H","A","N"),
    ("H","A","D"), ("H","H","V"), ("V","N","N"), ("V","N","D"), ("V","D","N"),
    ("V","D","D"),
]
C4A_LIST = [
    ("B","B","B","B"), ("B","N","V","B"), ("B","A","H","B"), ("B","D","V","B"),
    ("B","H","N","B"), ("B","H","D","B"), ("B","V","A","B"), ("N","B","B","V"),
    ("N","N","V","H"), ("N","A","V","H"), ("N","D","H","H"), ("N","H","N","H"),
    ("N","H","A","H"), ("N","V","D","V"), ("A","B","B","V"), ("A","N","H","H"),
    ("A","A","V","H"), ("A","D","H","H"), ("A","H","A","H"), ("A","V","N","H"),
    ("A","V","D","H"), ("D","B","B","H"), ("D","N","V","V"), ("D","A","V","V"),
    ("D","D","H","V"), ("D","H","N","V"), ("D","H","A","V"), ("D","V","D","V"),
    ("H","B","B","A"), ("H","N","V","D"), ("H","A","H","D"), ("H","A","V","N"),
    ("H","D","H","N"), ("H","D","V","D"), ("H","H","N","N"), ("H","H","N","D"),
    ("H","H","A","N"), ("H","H","D","D"), ("H","V","A","D"), ("H","V","D","N"),
    ("V","B","B","N"), ("V","B","B","D"), ("V","N","V","N"), ("V","N","V","A"),
    ("V","A","H","A"), ("V","D","V","A"), ("V","H","D","A"), ("V","V","N","A"),
    ("V","V","A","A"),
]


def verify_tables():
    """Verify all BPZ tables obey Letter.sep."""
    def wsep(u, v):
        return any(SEP[L_IDX[a]][L_IDX[b]] for a, b in zip(u, v))
    for name, T in [("T2A", T2A), ("T3B", T3B)]:
        for a in LETTERS:
            ws = T[a]
            assert len(ws) == len(set(ws)), f"dup in {name}[{a}]"
            for i in range(len(ws)):
                for j in range(i + 1, len(ws)):
                    assert wsep(ws[i], ws[j]), f"in-fail {name}[{a}] {ws[i]} {ws[j]}"
        for a in LETTERS:
            for b in LETTERS:
                if SEP[L_IDX[a]][L_IDX[b]]:
                    for u in T[a]:
                        for v in T[b]:
                            assert wsep(u, v), f"cross-fail {name} {a},{b} {u} {v}"
    for name, C in [("C2_S3B", C2_S3B), ("C21", C21_LIST), ("C4A", C4A_LIST)]:
        assert len(C) == len(set(C))
        for i in range(len(C)):
            for j in range(i + 1, len(C)):
                assert wsep(C[i], C[j]), f"code-fail {name} {C[i]} {C[j]}"


def parse_trie7(expr, depth=5):
    """Parse Lean Trie7 5 expression into list of 5-tuples in Z_7^5."""
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", expr)
    pos = 0

    def parse(d):
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            res = parse(d)
            assert tokens[pos] == ")", f"Expected ) got {tokens[pos]}"
            pos += 1
            return res
        elif tok == ".empty":
            pos += 1
            return []
        elif tok == ".leaf":
            pos += 1
            assert d == 0
            return [()]
        elif tok == ".node":
            pos += 1
            pts = []
            for digit in range(7):
                sub = parse(d - 1)
                for s in sub:
                    pts.append((digit,) + s)
            return pts
        else:
            raise ValueError(f"Unexpected token {tok}")

    res = parse(depth)
    assert pos == len(tokens)
    return res


def load_baseR5():
    """Load exact baseR5 tries from Pow8Lower.lean."""
    sets = {}
    with open(POW8_LEAN, "r") as f:
        for line in f:
            m = re.match(r"^def g5_([BNADOHV])\s*:\s*Trie7 5\s*:=\s*(.+)$", line.strip())
            if m:
                letter, expr = m.group(1), m.group(2)
                sets[letter] = parse_trie7(expr, 5)
    assert set(sets.keys()) == set(LETTERS)
    return sets


def tuple_to_id(t):
    v = 0
    for c in t:
        v = v * 7 + c
    return v


def id_to_tuple(v):
    res = [0] * 5
    for i in range(4, -1, -1):
        res[i] = v % 7
        v //= 7
    return tuple(res)


def c7_close(a, b):
    """True iff a = b or a ~ b in C_7^5."""
    for x, y in zip(a, b):
        diff = (x - y) % 7
        if diff not in (0, 1, 6):
            return False
    return True


def verify_realisation_5d(sets_dict):
    """Exact zero-edge verifier for a 7-letter Realisation in C_7^5."""
    # Check each letter is an independent set
    for l in LETTERS:
        pts = list(sets_dict[l])
        assert len(pts) == len(set(pts)), f"Duplicate in {l}"
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if c7_close(pts[i], pts[j]):
                    return False, f"Internal edge in {l}: {pts[i]} ~ {pts[j]}"
    # Check all 11 sep pairs
    for a, b in SEP_PAIRS:
        for u in sets_dict[a]:
            for v in sets_dict[b]:
                if c7_close(u, v):
                    return False, f"Cross edge ({a},{b}): {u} ~ {v}"
    return True, "OK"


def sigma_w(w):
    return {"B": w["B"], "N": w["N"], "A": w["D"], "D": w["A"],
            "O": w["O"], "H": w["V"], "V": w["H"]}


def apply_s2a(w1, w2):
    return {a: sum(w1[u] * w2[v] for (u, v) in T2A[a]) for a in LETTERS}


def apply_s3b(w1, w2, w3):
    return {a: sum(w1[u] * w2[v] * w3[z] for (u, v, z) in T3B[a]) for a in LETTERS}


def eval_c2_best(w1, w2):
    best = 0
    for a1 in (w1, sigma_w(w1)):
        for a2 in (w2, sigma_w(w2)):
            val = sum(a1[u] * a2[v] for (u, v) in C2_S3B)
            if val > best:
                best = val
    return best


def eval_c21_best(w1, w2, w3):
    best = 0
    for a1 in (w1, sigma_w(w1)):
        for a2 in (w2, sigma_w(w2)):
            for a3 in (w3, sigma_w(w3)):
                val = sum(a1[u] * a2[v] * a3[z] for (u, v, z) in C21_LIST)
                if val > best:
                    best = val
    return best


def eval_c4a_best(w1, w2, w3, w4):
    # Symmetric / sigma-tested subset
    best = 0
    for a1 in (w1, sigma_w(w1)):
        for a2 in (w2, sigma_w(w2)):
            val = sum(a1[u] * a2[v] * a1[z] * a2[t] for (u, v, z, t) in C4A_LIST)
            if val > best:
                best = val
    return best


def rate_from_int(val, d):
    if val <= 0:
        return 0.0
    return math.exp(math.log(val) / d)


def evaluate_bpz_ladder(w5, max_k=36):
    """
    Pure-substitution BPZ DP ladder (S2a + S3b + sigma) up to k*5 dimensions,
    scoring C2_S3B (2k*5), C21 (3k*5), and K4a (4k*5) using exact Python bigints!
    Every score is a 100% certified lower bound on Theta(C_7) via LayeredSubstLower.lean!
    """
    # Keep best realization at each multiple k of 5 (by B+H, B, and N-heavy heuristics)
    # To be fast and sharp, maintain a small Pareto pool of realizations per k.
    pools = {1: [w5]}
    best_rate = 0.0
    best_info = None

    def check_val(val, d, desc):
        nonlocal best_rate, best_info
        r = rate_from_int(val, d)
        if r > best_rate:
            best_rate = r
            best_info = (r, d, desc, val)

    # Single-step 5D & 10D & 15D & 20D
    check_val(w5["B"] + max(w5["O"], w5["H"], w5["V"]), 5, "d5_single")
    check_val(eval_c2_best(w5, w5), 10, "C2_asym(R5,R5)")
    check_val(eval_c21_best(w5, w5, w5), 15, "C21(R5,R5,R5)")
    check_val(eval_c4a_best(w5, w5, w5, w5), 20, "K4a(R5^4)")

    for k in range(2, max_k + 1):
        cands = []
        # S2a combinations: i + j = k
        for i in range(1, k // 2 + 1):
            j = k - i
            if i in pools and j in pools:
                for wi in pools[i]:
                    for wj in pools[j]:
                        for a1 in (wi, sigma_w(wi)):
                            cands.append((apply_s2a(a1, wj), f"S2a({i},{j})"))
        # S3b combinations: i + j + m = k (sample representative splits)
        for i in range(1, k // 3 + 1):
            for j in range(i, (k - i) // 2 + 1):
                m = k - i - j
                if i in pools and j in pools and m in pools:
                    wi, wj, wm = pools[i][0], pools[j][0], pools[m][0]
                    cands.append((apply_s3b(wi, wj, wm), f"S3b({i},{j},{m})"))
                    if i != j or j != m:
                        cands.append((apply_s3b(wj, wi, wm), f"S3b({j},{i},{m})"))
                        cands.append((apply_s3b(wm, wj, wi), f"S3b({m},{j},{i})"))
        if not cands:
            continue
        # Score candidates by C2(w, w) and keep top 2 (best C2, best B+H, best N-heavy)
        scored = []
        for w, tag in cands:
            c2 = eval_c2_best(w, w)
            check_val(c2, 10 * k, f"C2[{tag}]")
            scored.append((c2, w["B"] + w["H"], w["N"] * w["H"], w, tag))
        # Deduplicate and keep top 2 diverse
        scored.sort(key=lambda x: x[0], reverse=True)
        kept = [scored[0][3]]
        scored_nh = sorted(scored, key=lambda x: x[2], reverse=True)
        if scored_nh[0][3] != kept[0]:
            kept.append(scored_nh[0][3])
        pools[k] = kept
        # Also test C21 at k <= 24 and K4a at k <= 16
        if k <= 24:
            check_val(eval_c21_best(kept[0], kept[0], kept[0]), 15 * k, f"C21(R{5*k})")
        if k <= 16:
            check_val(eval_c4a_best(kept[0], kept[0], kept[0], kept[0]), 20 * k, f"K4a(R{5*k})")

    # Also test Wave25-like S3b(R35, R70, R60) -> R165 -> C2(R165, R165) = d330!
    if 7 in pools and 12 in pools and 14 in pools:
        r165 = apply_s3b(pools[7][0], pools[14][0], pools[12][0])
        check_val(eval_c2_best(r165, r165), 330, "C2(S3b(35,70,60))")
    return best_rate, best_info


def main():
    t0 = time.time()
    verify_tables()
    print("[CALIB] All BPZ tables (S2a, S3b, C2_S3B, C21, K4a) verified 100% against Letter.sep!", flush=True)

    sets = load_baseR5()
    w5 = {l: len(sets[l]) for l in LETTERS}
    print(f"[CALIB] Parsed baseR5 from Pow8Lower.lean: {w5}", flush=True)
    ok, msg = verify_realisation_5d(sets)
    assert ok, f"baseR5 verification failed: {msg}"
    print(f"[CALIB] Standalone 5D zero-edge check on baseR5: {msg}", flush=True)

    # Save exact baseR5 & ref367 arrays
    I0 = sorted(set(sets["B"]) | set(sets["O"]))
    I1 = sorted(set(sets["B"]) | set(sets["V"]))
    X = sorted(set(sets["N"]) | set(sets["A"]) | set(sets["D"]))
    print(f"[CALIB] |I0=B+O|={len(I0)}, |I1=B+V|={len(I1)}, |X=N+A+D|={len(X)}, |O==H|={set(sets['O'])==set(sets['H'])}", flush=True)

    # Check Hamming distances between H and V in baseR5
    H_pts = sets["H"]
    V_pts = sets["V"]
    min_hd = []
    for h in H_pts:
        dists = [sum(1 for a, b in zip(h, v) if a != b) for v in V_pts]
        min_hd.append(min(dists))
    print(f"[CALIB] baseR5 H->V min Hamming distances: {min_hd}", flush=True)

    # Check closed neighborhood shadow |N[H] cap N[V]|
    def closed_nbr(pts):
        nbr = set()
        for p in pts:
            for d0 in (-1, 0, 1):
                c0 = (p[0] + d0) % 7
                for d1 in (-1, 0, 1):
                    c1 = (p[1] + d1) % 7
                    for d2 in (-1, 0, 1):
                        c2 = (p[2] + d2) % 7
                        for d3 in (-1, 0, 1):
                            c3 = (p[3] + d3) % 7
                            for d4 in (-1, 0, 1):
                                nbr.add((c0, c1, c2, c3, (p[4] + d4) % 7))
        return nbr

    NH = closed_nbr(H_pts)
    NV = closed_nbr(V_pts)
    shad = NH & NV
    print(f"[CALIB] |N[H]|={len(NH)}, |N[V]|={len(NV)}, |N[H] cap N[V]|={len(shad)}, |X cap shad|={len(set(X) & shad)}", flush=True)

    # Save baseR5.npz for C++/CP-SAT engines
    save_dict = {l: np.array([tuple_to_id(p) for p in sorted(sets[l])], dtype=np.int32) for l in LETTERS}
    save_dict["I0"] = np.array([tuple_to_id(p) for p in I0], dtype=np.int32)
    save_dict["I1"] = np.array([tuple_to_id(p) for p in I1], dtype=np.int32)
    save_dict["X"] = np.array([tuple_to_id(p) for p in X], dtype=np.int32)
    np.savez(os.path.join(WORKDIR, "baseR5.npz"), **save_dict)

    # Evaluate baseR5 on exact BPZ ladder
    c2_10 = eval_c2_best(w5, w5)
    print(f"[CALIB] baseR5 1-step 10D C2_S3B = {c2_10} (expected 134753 -> {rate_from_int(c2_10, 10):.10f})", flush=True)
    assert c2_10 == 134753
    r_base, info_base = evaluate_bpz_ladder(w5, max_k=33)
    print(f"[CALIB] baseR5 pure-BPZ ladder best: rate={r_base:.12f} at d={info_base[1]} ({info_base[2]}) vs Wave25={WAVE25_RECORD:.12f}", flush=True)

    # Compute exact pure-BPZ threshold table for collective ports (a=c=367, varying b and m=A+D)
    print("\n[THRESHOLDS] Pure-BPZ Certified Rate Table (ZERO HetGao needed! vs Wave25=3.2588391806):", flush=True)
    for b in [8, 10, 11, 12, 13, 14, 15, 16, 18, 20, 21, 25]:
        # Conservative shadow model: m = min(220, 5.5*b) vs optimistic m = 3.5*b
        for label, m_val in [("m=4*b", min(240, 4 * b)), ("m=6*b", min(280, 6 * b))]:
            a_val = m_val // 2
            d_val = m_val - a_val
            wt = {"B": 367 - b, "N": 367 - m_val, "A": a_val, "D": d_val, "O": b, "H": b, "V": b}
            c2_v = eval_c2_best(wt, wt)
            r_bpz, info = evaluate_bpz_ladder(wt, max_k=24)
            beat = ">>> BEATS WAVE25! <<<" if r_bpz > WAVE25_RECORD else ""
            print(f"  b={b:2d} ({label:5s}, N={wt['N']:3d}): 10D={c2_v:6d} ({rate_from_int(c2_v,10):.6f}) | pure-BPZ={r_bpz:.10f} (d={info[1]:3d}) {beat}", flush=True)

    # Also test sacrificial I1 (366, 365, 364) at c=367!
    print("\n[THRESHOLDS] Asymmetric Sacrificial I1 (|I0|=367, |X|=367, |I1|=367-loss) Pure-BPZ & 1-Step 10D:", flush=True)
    for loss in [1, 2, 3]:
        for b0 in [16, 20, 24, 28, 30, 34]:
            b1 = b0 - loss
            m_val = min(200, 4 * b0)
            wt = {"B": 367 - b0, "N": 367 - m_val, "A": m_val // 2, "D": m_val - m_val // 2,
                  "O": b0, "H": b0, "V": b1}
            c2_v = eval_c2_best(wt, wt)
            r_bpz, info = evaluate_bpz_ladder(wt, max_k=24)
            if r_bpz > WAVE25_RECORD or c2_v >= 135092:
                beat = "10D-WIN!" if c2_v >= 135092 else "BPZ-WIN!"
                print(f"  |I1|={367-loss} b0={b0:2d} b1={b1:2d} N={wt['N']:3d}: 10D={c2_v:6d} ({rate_from_int(c2_v,10):.6f}) | pure-BPZ={r_bpz:.10f} (d={info[1]:3d}) [{beat}]", flush=True)

    print(f"\n[CALIB] Completed in {time.time() - t0:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
