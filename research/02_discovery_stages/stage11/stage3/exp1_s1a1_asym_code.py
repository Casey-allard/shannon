#!/usr/bin/env python3
"""
Stage 11 Tier 1 Rank #1 (S1-A1):
Exact non-factorized 6-letter {B, N, A, D, H, V} asymmetric Code LP & CP-SAT (q = 3, 4, 5, 6)
over (R40_w26, R55_w26, R75_w26) and sigma-flipped variants.

Uses the exact 6-clique formulation of G_conf = C_5 + pendant(B-N):
Maximal cliques of G_conf are exactly:
  {(B,N), (B,A), (B,D), (A,V), (V,H), (H,D)}  ->  6^q cliques in G_conf^{boxtimes q}.
Every solution is verified bit-for-bit with exact arbitrary-precision integers and Letter.sep!
"""
import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

getcontext().prec = 100

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage11/stage3")
W26_NUM = 3258840066218353
W26_DEN = 10**15
W26_FLOAT = W26_NUM / W26_DEN

# 6 usable letters (O is strictly dominated by H,V with identical w(O)=w(H)=w(V))
L6 = ["B", "N", "A", "D", "H", "V"]
LIDX6 = {c: i for i, c in enumerate(L6)}

# Letter.sep table verbatim from ShannonC7/LayeredSubstLower.lean:395-403
SEP_PAIRS = {
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "N"), ("A", "D"), ("A", "H"),
    ("D", "N"), ("D", "A"), ("D", "V"),
    ("O", "B"), ("O", "N"),
    ("H", "B"), ("H", "N"), ("H", "A"),
    ("V", "B"), ("V", "N"), ("V", "D"),
}
for a, b in list(SEP_PAIRS):
    assert (b, a) in SEP_PAIRS

SEP6 = [[((a, b) in SEP_PAIRS) for b in L6] for a in L6]
# 6 maximal cliques of G_conf (non-separated pairs, including diagonal check)
CLIQUES6 = [
    (LIDX6["B"], LIDX6["N"]),
    (LIDX6["B"], LIDX6["A"]),
    (LIDX6["B"], LIDX6["D"]),
    (LIDX6["A"], LIDX6["V"]),
    (LIDX6["V"], LIDX6["H"]),
    (LIDX6["H"], LIDX6["D"]),
]
for i in range(6):
    for j in range(i, 6):
        conflict = not SEP6[i][j]
        in_cliq = any((i in cl and j in cl) for cl in CLIQUES6)
        assert conflict == in_cliq, (L6[i], L6[j], conflict, in_cliq)

# Exact weights from ShannonC7/Wave26Lower.lean (B, N, A, D, O, H, V)
W_DICT = {
    "R40": (
        40,
        (
            305564702669106036481,
            173163274405857354631,
            90485703077848268788,
            66124167633812196422,
            26172418934562312832,
            26172418934562312832,
            26172418934562312832,
        ),
    ),
    "R55": (
        55,
        (
            15095006132130513456436466279,
            7756416602590035449322890546,
            3621363284625776170915774755,
            4960316593082396501799764986,
            1380537163061282577916726312,
            1380537163061282577916726312,
            1380537163061282577916726312,
        ),
    ),
    "R75": (
        75,
        (
            275393380062379167515397396275745368759,
            134268205017348437979723829051990313366,
            68260236504875820949185434962533571071,
            94373154584569393168771671947248531226,
            25509179255762471292038591454462328344,
            25509179255762471292038591454462328344,
            25509179255762471292038591454462328344,
        ),
    ),
}


def sigma_7(w):
    return (w[0], w[1], w[3], w[2], w[4], w[6], w[5])


def to_6(w):
    # (B, N, A, D, H, V)
    return (w[0], w[1], w[2], w[3], w[5], w[6])


for name, (dim, wt) in list(W_DICT.items()):
    W_DICT[f"{name}_sig"] = (dim, sigma_7(wt))

M340_W26 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441


def int_rate_floor(val: int, d: int, digits: int = 15) -> str:
    den = 10**digits
    # Binary search largest integer num with num^d <= val * den^d
    lo = 0
    hi = 4 * den
    target = val * (den**d)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**d <= target:
            lo = mid
        else:
            hi = mid
    s = f"{lo:0{digits+1}d}"
    return s[:-digits] + "." + s[-digits:]


def build_clique_matrix(q: int):
    """Build exact sparse 6^q x 6^q clique incidence matrix: row=clique, col=word."""
    n_vars = 6**q
    pow6 = [6 ** (q - 1 - k) for k in range(q)]
    # Each clique (c_0,...,c_{q-1}) expands over 2^q binary choices of which endpoint in (a_k, b_k)
    n_rows = 6**q
    bits = np.array(list(itertools.product([0, 1], repeat=q)), dtype=np.int32)  # (2^q, q)
    cl_tuples = np.array(list(itertools.product(range(6), repeat=q)), dtype=np.int32)  # (6^q, q)
    pairs = np.array(CLIQUES6, dtype=np.int32)  # (6, 2)

    # Row-by-row chunks to keep RAM tiny
    rows_list = []
    cols_list = []
    cl_pairs = pairs[cl_tuples]  # (6^q, q, 2)
    # Vectorized index computation: for each binary mask `m`, pick cl_pairs[:, :, bit]
    pow6_np = np.array(pow6, dtype=np.int32)
    for b_idx in range(1 << q):
        bvec = bits[b_idx]  # (q,)
        cols = np.zeros(n_rows, dtype=np.int32)
        for ax in range(q):
            cols += cl_pairs[:, ax, bvec[ax]] * pow6_np[ax]
        rows_list.append(np.arange(n_rows, dtype=np.int32))
        cols_list.append(cols)
    rows = np.concatenate(rows_list)
    cols = np.concatenate(cols_list)
    data = np.ones(len(rows), dtype=np.float64)
    A_ub = coo_matrix((data, (rows, cols)), shape=(n_rows, n_vars)).tocsc()
    return A_ub, cl_pairs, pow6_np


def compute_word_weights(slot_names):
    q = len(slot_names)
    D = sum(W_DICT[s][0] for s in slot_names)
    w6_slots = [to_6(W_DICT[s][1]) for s in slot_names]
    weights = [1]
    for k in range(q):
        wk = w6_slots[k]
        weights = [prev * wk[i] for prev in weights for i in range(6)]
    return D, weights


def verify_words_sep(words):
    for a in range(len(words)):
        wa = words[a]
        for b in range(a + 1, len(words)):
            wb = words[b]
            assert any(SEP6[x][y] for x, y in zip(wa, wb)), f"Non-sep pair {wa} {wb}"
    # Also verify self non-sep? Wait: a codeword in Code is ONE copy per word! Distinct words must be sep!


def solve_1d_clique_lp(w6):
    """Exact 6-variable fractional packing LP on G_conf^{(6)} = C_5 + (B-N)."""
    A1 = np.zeros((6, 6), dtype=np.float64)
    for r, (u, v) in enumerate(CLIQUES6):
        A1[r, u] = 1.0
        A1[r, v] = 1.0
    wm = max(w6)
    c1 = -np.array([float(Decimal(w) / Decimal(wm)) for w in w6], dtype=np.float64)
    res = linprog(c1, A_ub=A1, b_ub=np.ones(6), bounds=(0.0, 1.0), method="highs")
    assert res.success, res.message
    return float(-res.fun) * Decimal(wm), res.x if False else (Decimal(str(-res.fun)) * Decimal(wm), res.x)


def factorized_lp(slot_names):
    """Exact multiplicative clique-LP value Alpha*(G_conf^{boxtimes q}) = prod_k Alpha*(G_conf, w_k) in 1ms."""
    A1 = np.zeros((6, 6), dtype=np.float64)
    for r, (u, v) in enumerate(CLIQUES6):
        A1[r, u] = 1.0
        A1[r, v] = 1.0
    D = sum(W_DICT[s][0] for s in slot_names)
    tot_val = Decimal(1)
    vec_x = np.array([1.0], dtype=np.float64)
    for s in slot_names:
        w6 = to_6(W_DICT[s][1])
        wm = max(w6)
        c1 = -np.array([float(Decimal(w) / Decimal(wm)) for w in w6], dtype=np.float64)
        res = linprog(c1, A_ub=A1, b_ub=np.ones(6), bounds=(0.0, 1.0), method="highs")
        assert res.success, res.message
        tot_val *= Decimal(str(-res.fun)) * Decimal(wm)
        vec_x = np.kron(vec_x, res.x)
    lp_rate_base = math.exp(float(tot_val.ln() / Decimal(D)))
    return lp_rate_base, vec_x


def w26_unfolded_q6_indices():
    """Unfold Wave26 S3b -> C2 into disjoint 6-letter words matching M340_W26 bit-for-bit."""
    S3B_FILE = {
        "B": [("B","B","B"),("B","H","A"),("N","A","V"),("N","D","H"),("N","V","D"),("A","B","H"),("A","H","N"),("A","H","D"),("D","B","V"),("D","V","N"),("D","V","D"),("H","N","D"),("H","D","N"),("H","D","D"),("V","N","A"),("V","A","B"),("V","D","A")],
        "N": [("B","V","D"),("N","N","N"),("N","V","A"),("A","N","H"),("A","D","H"),("A","H","N"),("D","N","V"),("D","D","H"),("D","H","N"),("H","V","D")],
        "A": [("N","B","A"),("N","A","N"),("A","B","B"),("A","A","V"),("A","H","A")],
        "D": [("N","B","D"),("N","D","N"),("D","B","B"),("D","A","V"),("D","H","A")],
        "H": [("N","N","H"),("N","H","N"),("H","N","N"),("H","V","V")],
        "V": [("N","N","V"),("N","V","N"),("V","N","N"),("V","V","V")],
    }
    C2_PAIR = [("B","B"),("N","V"),("A","H"),("D","V"),("H","D"),("V","N"),("V","A")]
    pow6 = [6**5, 6**4, 6**3, 6**2, 6, 1]
    idxs = []
    for a, b in C2_PAIR:
        for t1 in S3B_FILE[a]:
            for t2 in S3B_FILE[b]:
                w = tuple(LIDX6[c] for c in (t1 + t2))
                idxs.append(sum(w[k] * pow6[k] for k in range(6)))
    assert len(idxs) == len(set(idxs))
    return idxs


def solve_instance(label, slot_names, A_ub, cl_pairs, pow6_np, cp_time=90.0):
    t0 = time.time()
    q = len(slot_names)
    n_vars = 6**q
    D, weights = compute_word_weights(slot_names)
    w_max = max(weights)

    scale_float = [float(Decimal(w) / Decimal(w_max)) for w in weights]
    lp_rate_base, lp_x = factorized_lp(slot_names)

    print(f"\n[{label}] q={q} D={D} slots={slot_names} | LP={lp_rate_base:.12f} (vs W26={W26_FLOAT:.12f})", flush=True)
    if lp_rate_base <= W26_FLOAT + 1e-13:
        print(f"  -> Pruned by exact LP upper bound <= W26!", flush=True)
        return {
            "label": label, "q": q, "D": D, "slots": slot_names,
            "lp_rate": lp_rate_base, "pruned_by_lp": True,
            "exact_rate": None, "beats_w26": False,
        }

    # Build integer objective scaled to 10^12 per unit of w_max (max sum <= 729 * 10^12 < 10^15 << 2^62)
    SCALE = 10**12
    obj_int = [int(Decimal(w * SCALE) // Decimal(w_max)) for w in weights]

    # Greedy warm start ordered by fractional LP * weight
    order = sorted(range(n_vars), key=lambda idx: (lp_x[idx] * scale_float[idx], scale_float[idx]), reverse=True)
    word_tuples = list(itertools.product(range(6), repeat=q))
    greedy_chosen = []
    for idx in order:
        if weights[idx] == 0:
            continue
        w = word_tuples[idx]
        if all(any(SEP6[a][b] for a, b in zip(w, word_tuples[j])) for j in greedy_chosen):
            greedy_chosen.append(idx)

    warm_chosen = greedy_chosen
    if label == "q6_W26_d340":
        w26_idx = w26_unfolded_q6_indices()
        assert sum(weights[i] for i in w26_idx) == M340_W26
        verify_words_sep([word_tuples[i] for i in w26_idx])
        if sum(weights[i] for i in w26_idx) > sum(weights[i] for i in greedy_chosen):
            warm_chosen = w26_idx
            print(f"  [Warm-Start] Using exact Wave26 S3b->C2 unfolded Code ({len(warm_chosen)} words, exact=3.258840066218353)", flush=True)

    # CP-SAT with 6^q AddAtMostOne clique constraints
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n_vars)]
    for i in warm_chosen:
        model.AddHint(x[i], 1)

    A_csr = A_ub.tocsr()
    indptr = A_csr.indptr
    indices = A_csr.indices
    for r in range(A_csr.shape[0]):
        cols = indices[indptr[r]:indptr[r + 1]]
        model.AddAtMostOne([x[int(c)] for c in cols])

    model.Maximize(sum(obj_int[i] * x[i] for i in range(n_vars) if obj_int[i] > 0))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = cp_time
    solver.parameters.log_search_progress = False
    status = solver.Solve(model)
    status_name = solver.StatusName(status)

    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen_idx = [i for i in range(n_vars) if solver.Value(x[i]) == 1]
    else:
        chosen_idx = warm_chosen

    if sum(weights[i] for i in warm_chosen) > sum(weights[i] for i in chosen_idx):
        chosen_idx = warm_chosen

    chosen_words = [word_tuples[i] for i in chosen_idx]
    verify_words_sep(chosen_words)
    exact_sum = sum(weights[i] for i in chosen_idx)
    exact_rate_str = int_rate_floor(exact_sum, D, 15)
    ub_scaled = solver.BestObjectiveBound() if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else (10**18)
    ub_exact = (Decimal(str(ub_scaled)) / Decimal(SCALE)) * Decimal(w_max)
    ub_rate = math.exp(float(ub_exact.ln() / Decimal(D)))
    beats = (exact_sum ** 340) > (M340_W26 ** D)

    chosen_str = ["".join(L6[c] for c in w) for w in chosen_words]
    print(
        f"  -> CP-SAT status={status_name} | words={len(chosen_words)} | "
        f"exact_rate={exact_rate_str} | dual_ub={ub_rate:.12f} | beats_W26={beats} | elapsed={time.time()-t0:.1f}s",
        flush=True,
    )
    print(f"     sample words (first 12): {chosen_str[:12]}", flush=True)
    return {
        "label": label, "q": q, "D": D, "slots": slot_names,
        "lp_rate": lp_rate_base, "pruned_by_lp": False,
        "cpsat_status": status_name, "n_words": len(chosen_words),
        "exact_card_str": str(exact_sum), "exact_rate": exact_rate_str,
        "dual_ub_rate": ub_rate, "beats_w26": beats,
        "words": chosen_str, "elapsed_s": time.time() - t0,
    }


def main():
    print("=== STAGE 11 TIER 1 RANK #1 (S1-A1): 6-LETTER ASYMMETRIC CODE CP-SAT ===", flush=True)
    print(f"Wave26 certified baseline: D=340, card={M340_W26}, rate={int_rate_floor(M340_W26, 340, 15)}", flush=True)
    assert int_rate_floor(M340_W26, 340, 15) == "3.258840066218353"

    mats = {}
    for q in (3, 4, 5, 6):
        t_b = time.time()
        mats[q] = build_clique_matrix(q)
        print(f"Built clique matrix q={q}: shape={mats[q][0].shape}, nnz={mats[q][0].nnz} in {time.time()-t_b:.2f}s", flush=True)

    runs = [
        ("q3_R40_R75_R55", ["R40", "R75", "R55"], 15.0),
        ("q4_R40_R75_R55_R75", ["R40", "R75", "R55", "R75"], 20.0),
        ("q4_R75_R75_R55_R55", ["R75", "R75", "R55", "R55"], 20.0),
        ("q4_R75_all", ["R75", "R75", "R75", "R75"], 20.0),
        ("q4_R40_R75_R55_R75s", ["R40", "R75", "R55", "R75_sig"], 20.0),
        ("q5_R40_R75_R55_R75_R55", ["R40", "R75", "R55", "R75", "R55"], 45.0),
        ("q5_R75_all", ["R75", "R75", "R75", "R75", "R75"], 45.0),
        ("q6_W26_d340", ["R40", "R75", "R55", "R40", "R75", "R55"], 120.0),
        ("q6_W26_halfsig_d340", ["R40", "R75", "R55", "R40_sig", "R75_sig", "R55_sig"], 90.0),
        ("q6_R75_all_d450", ["R75", "R75", "R75", "R75", "R75", "R75"], 90.0),
    ]

    results = []
    any_beat = False
    for lbl, slots, tmax in runs:
        q = len(slots)
        A_ub, cl_pairs, pow6_np = mats[q]
        res = solve_instance(lbl, slots, A_ub, cl_pairs, pow6_np, cp_time=tmax)
        results.append(res)
        if res["beats_w26"]:
            any_beat = True

    with open(OUT_DIR / "exp1_s1a1.json", "w") as f:
        json.dump({"any_beat_w26": any_beat, "runs": results}, f, indent=2)
    print(f"\n[EXP1 DONE] any_beat_w26={any_beat} -> exp1_s1a1.json", flush=True)


if __name__ == "__main__":
    main()
