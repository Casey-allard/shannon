#!/usr/bin/env python3
"""
Stage 5 Track 1C — Coupled 2-Replica B_5 Displacive Phason CP-SAT Engine (q=2)
Directly targets beating Wave25Lower.lean (3.258839180620259) via:
  (A) Exact Lean 4 pure-BPZ (S2a / S3b / K4a) tower rate > 3.258839180620259, AND/OR
  (B) Exact 1-step 10D |I_10^asym| >= 135,092 (LB-S3-1 + P0-dominant asymmetric code).

Sweeps:
  1. Calibration: exact T5_fn(ref367) + baseR5 -> verify 134,753 and exact pure-BPZ 3.258818.
  2. Strike 1C-A1: Fixed I0 = ref367, Fixed X = T5_fn(ref367) (and top D_7 wr S_5 symmetries),
     solve for collective I1 on B_5 K=2,3,4,6 + Hamming-4/5 diagonal shifts (|I1| in {367,366,365,364}),
     maximizing exact pure-BPZ rate & |I_10^asym|!
  3. Strike 1C-A2: BOTH I0 and I1 FREE on B_5 K=2,3,4 (764..1,528 verts) against fixed X = T(ref367)!
"""
import json
import math
import os
import re
import sys
import time
from datetime import datetime
import numpy as np
from ortools.sat.python import cp_model

BASE_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2"
LOG_PATH = os.path.join(BASE_DIR, "track1c.log")
ALIGN_JSON = os.path.join(BASE_DIR, "b5_aligned_ref367.json")
TANDON_LEAN = "/home/callard/shannon/ShannonC7/TandonDataLower.lean"
WAVE25_RATE = 3.258839180620259
WAVE25_D10 = 135092

# Exact certified Lean 4 BPZTables (LayeredSubstLower.lean L539-576)
# Letters: 0:B, 1:N, 2:A, 3:D, 4:O, 5:H, 6:V
L2I = {"B": 0, "N": 1, "A": 2, "D": 3, "O": 4, "H": 5, "V": 6}
SIGMA_PERM = [0, 1, 3, 2, 4, 6, 5]  # A<->D, H<->V

T2A = {
    0: [(0, 0), (5, 3), (6, 2), (3, 6), (2, 5)],
    1: [(1, 1), (2, 2), (2, 3), (3, 2), (3, 3)],
    2: [(2, 1), (1, 3)],
    3: [(3, 1), (1, 2)],
    4: [(4, 1), (1, 4)],
    5: [(5, 1), (1, 6)],
    6: [(6, 1), (1, 5)],
}

T3B = {
    0: [(0,0,0),(0,5,2),(1,2,6),(1,3,5),(1,6,3),(2,0,5),(2,5,1),(2,5,3),(3,0,6),(3,6,1),(3,6,3),
        (5,1,3),(5,3,1),(5,3,3),(6,1,2),(6,2,0),(6,3,2)],
    1: [(0,6,3),(1,1,1),(1,6,2),(2,1,5),(2,3,5),(2,5,1),(3,1,6),(3,3,5),(3,5,1),(5,6,3)],
    2: [(1,0,2),(1,2,1),(2,0,0),(2,2,6),(2,5,2)],
    3: [(1,0,3),(1,3,1),(3,0,0),(3,2,6),(3,5,2)],
    4: [],
    5: [(1,1,5),(1,5,1),(5,1,1),(5,6,6)],
    6: [(1,1,6),(1,6,1),(6,1,1),(6,6,6)],
}

C4A = [
    (0,0,0,0),(0,1,6,0),(0,2,5,0),(0,3,6,0),(0,5,1,0),(0,5,3,0),(0,6,2,0),
    (1,0,0,6),(1,1,6,5),(1,2,6,5),(1,3,5,5),(1,5,1,5),(1,5,2,5),(1,6,3,6),
    (2,0,0,6),(2,1,5,5),(2,2,6,5),(2,3,5,5),(2,5,2,5),(2,6,1,5),(2,6,3,5),
    (3,0,0,5),(3,1,6,6),(3,2,6,6),(3,3,5,6),(3,5,1,6),(3,5,2,6),(3,6,3,6),
    (5,0,0,2),(5,1,6,3),(5,2,5,3),(5,2,6,1),(5,3,5,1),(5,3,6,3),(5,5,1,1),
    (5,5,1,3),(5,5,2,1),(5,5,3,3),(5,6,2,3),(5,6,3,1),(6,0,0,1),(6,0,0,3),
    (6,1,6,1),(6,1,6,2),(6,2,5,2),(6,3,6,2),(6,5,3,2),(6,6,1,2),(6,6,2,2),
]

# Exact 2-letter code C2_s3b (same as C2_opt: (B,B), (H,N), (H,A), (N,V), (A,V), (V,D), (D,H))
C2_OPT = [(0,0),(5,1),(5,2),(1,6),(2,6),(6,3),(3,5)]
C2_ASYM = [(0,0),(5,1),(5,2),(1,5),(3,5),(2,6),(6,3)]  # Wait: check (N,H) vs (D,H)!
# Wait: check C2_ASYM pairs:
#   P0=H(5), P1=V(6); A(2)=hits V only (avoids H), D(3)=hits H only (avoids V)!
#   Wait: in Letter.sep:
#     sep H A = true (H avoids A!), sep V D = true (V avoids D!), sep H D = false, sep V A = false!
#   So S0 (avoids H) = N(1) u A(2), T0 (avoids V) = N(1) u D(3);
#      S1 (avoids V) = D(3),        T1 (avoids H) = A(2)!
#   Check (H, N), (H, A), (V, D), (N, H), (D, H), (A, V):
#     (H, N) vs (N, H): c1 H-N=T, c2 N-H=T OK!
#     (H, A) vs (N, H): c1 H-N=T, c2 A-H=T OK!
#     (H, A) vs (D, H): c2 A-H=T OK!
#     (H, N) vs (D, H): c2 N-H=T OK!
#     (H, N) vs (A, V): c1 H-A=T, c2 N-V=T OK!
#     (H, A) vs (A, V): c1 H-A=T OK!
#     (V, D) vs (N, H): c1 V-N=T, c2 D-H=F -> c1 OK!
#     (V, D) vs (D, H): c1 V-D=T OK!
#     (V, D) vs (A, V): c2 D-V=T OK!
#     (V, D) vs (H, N): c2 D-N=T OK!
#     (V, D) vs (H, A): c2 D-A=T OK!
#   ALL 21 PAIRS 100% SEPARATED! Exact weight = B^2 + H*(2N + A + D) + V*(A + D)!
C2_H_DOM = [(0,0),(5,1),(5,2),(1,5),(3,5),(6,3),(2,6)]
C2_V_DOM = [(0,0),(6,1),(6,3),(1,6),(2,6),(5,2),(3,5)]


def log(msg):
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as fp:
        fp.write(line + "\n")
        fp.flush()


def encode5(v):
    return (((v[0] * 7 + v[1]) * 7 + v[2]) * 7 + v[3]) * 7 + v[4]


def decode5(idx):
    out = [0] * 5
    for j in range(4, -1, -1):
        out[j] = idx % 7
        idx //= 7
    return tuple(out)


def build_c7_5_adj_table():
    coords = np.array([decode5(i) for i in range(16807)], dtype=np.int16)
    offsets = np.array(np.unravel_index(np.arange(243), (3,) * 5)).T - 1
    nbrs = (coords[:, None, :] + offsets[None, :, :]) % 7
    weights = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    adj_table = np.sum(nbrs * weights[None, None, :], axis=2).astype(np.int32)
    return coords, adj_table


def verify_indep5_ids(ids, adj_table):
    s = set(ids)
    if len(s) != len(ids):
        return False
    for u in ids:
        for nb in adj_table[u]:
            if nb != u and int(nb) in s:
                return False
    return True


def apply_s2a(w1, w2):
    out = [0] * 7
    for a in range(7):
        s = 0
        for i, j in T2A[a]:
            s += w1[i] * w2[j]
        out[a] = s
    return out


def apply_s3b(w1, w2, w3):
    out = [0] * 7
    for a in range(7):
        s = 0
        for i, j, k in T3B[a]:
            s += w1[i] * w2[j] * w3[k]
        out[a] = s
    return out


def apply_sigma(w):
    return [w[SIGMA_PERM[a]] for a in range(7)]


def apply_code(ws, code):
    total = 0
    for tup in code:
        p = 1
        for idx, letter in enumerate(tup):
            p *= ws[idx][letter]
        total += p
    return total


def eval_pure_bpz_tower(w5):
    """
    Evaluate EXACT pure-kernel Lean 4 BPZ substitution tower (ZERO HetGao!)
    over Realisation weights w5 = [B, N, A, D, O, H, V] (and its sigma-swap).
    Returns (best_rate, best_desc, theta_ceiling_rate, detail_dict).
    """
    # Try both original w5 and sigma(w5) (swaps A<->D, H<->V) in case H != V or A != D
    best_rate = 0.0
    best_desc = ""
    details = {}
    for tag, r5 in [("orig", list(w5)), ("sig", apply_sigma(w5))]:
        r5s = apply_sigma(r5)
        # Level 10: S2a(r5, r5) and S2a(r5, r5s)
        r10_aa = apply_s2a(r5, r5)
        r10_as = apply_s2a(r5, r5s)
        # Direct 10D codes
        for cname, code in [("C2_opt", C2_OPT), ("C2_H", C2_H_DOM), ("C2_V", C2_V_DOM)]:
            c10 = apply_code([r5, r5], code)
            rt = c10 ** 0.1
            if rt > best_rate:
                best_rate, best_desc = rt, f"{tag}:{cname}(d=10,N={c10})"
        # Level 15: S3b(r5, r5, r5) & variants
        r15_a = apply_s3b(r5, r5, r5)
        r15_b = apply_s3b(r5, r5s, r5)
        r15_c = apply_s3b(r5, r5, r5s)
        # Pick best R15 by B+H
        r15 = max([r15_a, r15_b, r15_c], key=lambda w: w[0] + max(w[5], w[6]))
        r10 = max([r10_aa, r10_as], key=lambda w: w[0] + max(w[5], w[6]))

        # Level 20: K4a on r5^4 AND S2a(r10, r10)
        c20_k4 = apply_code([r5, r5, r5, r5], C4A)
        rt20 = c20_k4 ** (1.0 / 20.0)
        if rt20 > best_rate:
            best_rate, best_desc = rt20, f"{tag}:K4a(d=20)"

        # Recursive tower: S2a and S3b up to d=405 (exact big-int Python arithmetic!)
        pool = {5: r5, 10: r10, 15: r15}
        # Build d=20, 25, 30, 35, 45, 60, 70, 90, 135, 165, 270, 330, 405
        pool[20] = max([apply_s2a(r10, r10), apply_s2a(r10, apply_sigma(r10)),
                        apply_s3b(r5, r5, r10), apply_s3b(r5, r10, r5)],
                       key=lambda w: w[0] + max(w[5], w[6]))
        pool[25] = max([apply_s3b(r5, r10, r10), apply_s3b(r10, r5, r10)],
                       key=lambda w: w[0] + max(w[5], w[6]))
        pool[30] = max([apply_s2a(r15, r15), apply_s2a(r15, apply_sigma(r15)),
                        apply_s3b(r10, r10, r10), apply_s3b(r5, r10, r15)],
                       key=lambda w: w[0] + max(w[5], w[6]))
        pool[35] = max([apply_s3b(r5, r15, r15), apply_s3b(r10, r10, r15), apply_s3b(r15, r10, r10)],
                       key=lambda w: w[0] + max(w[5], w[6]))
        pool[45] = max([apply_s3b(r15, r15, r15), apply_s3b(r15, apply_sigma(r15), r15)],
                       key=lambda w: w[0] + max(w[5], w[6]))
        pool[60] = max([apply_s2a(pool[30], pool[30]), apply_s3b(r15, r15, pool[30]),
                        apply_s3b(pool[20], pool[20], pool[20])],
                       key=lambda w: w[0] + max(w[5], w[6]))
        pool[70] = max([apply_s2a(pool[35], pool[35]), apply_s3b(pool[20], pool[20], pool[30]),
                        apply_s3b(pool[25], pool[25], pool[20])],
                       key=lambda w: w[0] + max(w[5], w[6]))
        pool[90] = max([apply_s2a(pool[45], pool[45]), apply_s3b(pool[30], pool[30], pool[30])],
                       key=lambda w: w[0] + max(w[5], w[6]))
        pool[135] = apply_s3b(pool[45], pool[45], pool[45])
        pool[165] = apply_s3b(pool[35], pool[70], pool[60])
        pool[270] = apply_s3b(pool[90], pool[90], pool[90])

        for d, w in pool.items():
            # Direct d-dim independent sets: B+H, B+V, N+A+D
            cand_d = max(w[0] + w[5], w[0] + w[6], w[1] + w[2] + w[3])
            if cand_d > 0:
                rt = math.exp(math.log(cand_d) / d)
                if rt > best_rate:
                    best_rate, best_desc = rt, f"{tag}:R{d}(direct)"
            # 2*d via C2_H_DOM / C2_V_DOM / C2_OPT
            for cname, code in [("C2_opt", C2_OPT), ("C2_H", C2_H_DOM), ("C2_V", C2_V_DOM)]:
                c2d = apply_code([w, w], code)
                if c2d > 0:
                    rt2 = math.exp(math.log(c2d) / (2 * d))
                    if rt2 > best_rate:
                        best_rate, best_desc = rt2, f"{tag}:{cname}(R{d}->d={2*d})"
            # 4*d via K4a (for d <= 165)
            if d <= 165:
                c4d = apply_code([w, w, w, w], C4A)
                if c4d > 0:
                    rt4 = math.exp(math.log(c4d) / (4 * d))
                    if rt4 > best_rate:
                        best_rate, best_desc = rt4, f"{tag}:K4a(R{d}->d={4*d})"
        details[tag] = best_rate

    # Also compute exact weighted Lovasz theta ceiling on Gamma_6
    B, N, A, D, O, H, V = w5
    wB_rem = B - N
    if wB_rem <= 0 or min(A, D, H, V) <= 0:
        theta_rate = max(B + max(H, V), N + A + D) ** 0.2
    else:
        w = [float(wB_rem), float(A), float(V), float(H), float(D)]
        non_edges = [(0, 2), (2, 4), (4, 1), (1, 3), (3, 0)]
        lo = max(w[i] + w[j] for i, j in non_edges) + 1e-9
        hi = sum(w) + 1.0
        def asum(T):
            s = 0.0
            for i, j in non_edges:
                val = min(1.0, max(0.0, math.sqrt((w[i]*w[j])/((T-w[i])*(T-w[j])))))
                s += math.acos(val)
            return s
        if asum(lo) >= math.pi:
            T_star = lo
        else:
            for _ in range(70):
                mid = 0.5 * (lo + hi)
                if asum(mid) < math.pi: lo = mid
                else: hi = mid
            T_star = 0.5 * (lo + hi)
        theta_rate = (N + T_star) ** 0.2

    return best_rate, best_desc, theta_rate


def evaluate_triple(I0_ids, I1_ids, X_ids, adj_table):
    """Exact verification + full scoring (q=2 symmetric/asymmetric + pure-BPZ Lean tower)."""
    s0, s1 = set(I0_ids), set(I1_ids)
    B = s0 & s1
    H = s0 - B
    V = s1 - B
    if len(V) > len(H):
        H, V = V, H
    mH = np.zeros(16807, dtype=bool)
    for u in H: mH[adj_table[u]] = True
    mV = np.zeros(16807, dtype=bool)
    for u in V: mV[adj_table[u]] = True

    N_ids, A_ids, D_ids, drop_ids = [], [], [], []
    for x in X_ids:
        hH, hV = bool(mH[x]), bool(mV[x])
        if not hH and not hV:
            N_ids.append(x)
        elif hV and not hH:
            A_ids.append(x)  # sep from H!
        elif hH and not hV:
            D_ids.append(x)  # sep from V!
        else:
            drop_ids.append(x)

    nB, nN, nA, nD, nH, nV = len(B), len(N_ids), len(A_ids), len(D_ids), len(H), len(V)
    w5 = [nB, nN, nA, nD, nH, nH, nV]  # O := H (100% valid Realisation!)
    i10_sym = nB * nB + (nH + nV) * (nN + nA + nD)
    i10_asym = nB * nB + nH * (2 * nN + nA + nD) + nV * (nA + nD)
    bpz_rate, bpz_desc, theta_rate = eval_pure_bpz_tower(w5)
    return {
        "w5": w5, "a0": nB + nH, "a1": nB + nV, "c": nN + nA + nD, "drop": len(drop_ids),
        "I10_sym": i10_sym, "I10_asym": i10_asym, "rate_10": max(i10_sym, i10_asym) ** 0.1,
        "bpz_rate": bpz_rate, "bpz_desc": bpz_desc, "theta_rate": theta_rate,
        "BEATS_WAVE25": (bpz_rate > WAVE25_RATE) or (max(i10_sym, i10_asym) >= WAVE25_D10),
    }


def T5_fn(v):
    w0, w1, w2, w3, w4 = v
    return ((2 - w1) % 7, w3 % 7, w0 % 7, (2 - w2) % 7, w4 % 7)


def apply_sym(verts, perm, signs, shift):
    out = []
    for v in verts:
        nv = tuple((signs[j] * v[perm[j]] + shift[j]) % 7 for j in range(5))
        out.append(nv)
    return out


def build_b5_candidates(pts_real, K_box, ref_ids, add_hamming_45=False):
    """Build candidate Z_7^5 vertex set from top-K floor/ceil corners of B_5 (+ optional Hamming-4/5 shifts)."""
    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T
    cand_set = set(ref_ids)
    for m in range(len(pts_real)):
        x = pts_real[m]
        fl = np.floor(x)
        frac = x - fl
        d2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
        order = np.argsort(d2)[:K_box]
        for idx in order:
            v = tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))
            cand_set.add(encode5(v))
    if add_hamming_45:
        # Add all Hamming-5 corner shifts (+-1)^5 of ref_ids? 367*32 = 11,744 -> subset near vacancies!
        # Better: add all (+-1)^5 shifts of sites whose L2 distance to nearest vacancy is small!
        ref_coords = [decode5(u) for u in ref_ids]
        signs5 = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T * 2 - 1  # {-1, +1}^5
        for v in ref_coords:
            for s in signs5:
                nv = tuple((v[j] + int(s[j])) % 7 for j in range(5))
                cand_set.add(encode5(nv))
    return sorted(cand_set)


def solve_q2_fixed_I0_X(I0_ids, X_ids, cand_ids, adj_table, min_a1, min_b0,
                        allow_drop=0, w_b=100, w_N=15, w_a1=300, max_time=15.0, workers=32):
    """
    CP-SAT: Fix I0 (size 367) and X (size 367). Choose independent set I1 subset cand_ids
    with |I1| >= min_a1, |I0 \ I1| >= min_b0, at most allow_drop vertices of X in N[P0] cap N[P1].
    Objective maximizes w_b * b0 + w_N * |N| + w_a1 * |I1| - 500 * drops!
    """
    sI0 = set(I0_ids)
    cand_list = sorted(set(cand_ids) | sI0)
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    I0_idx = [c2i[u] for u in I0_ids]
    ext_idx = [i for i, u in enumerate(cand_list) if u not in sI0]

    # Build adjacency among cand_list
    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj_table[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z = [model.NewBoolVar(f"z_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z[i] + z[j] <= 1)

    # Size and port size constraints
    a1_expr = sum(z)
    b0_expr = sum(1 - z[i] for i in I0_idx)  # |I0 \ I1| = |P0|
    model.Add(a1_expr >= min_a1)
    model.Add(b0_expr >= min_b0)

    # Double-shadow constraints for each x in X_ids!
    h0 = [model.NewBoolVar(f"h0_{k}") for k in range(len(X_ids))]
    h1 = [model.NewBoolVar(f"h1_{k}") for k in range(len(X_ids))]
    isN = [model.NewBoolVar(f"N_{k}") for k in range(len(X_ids))]
    drops = []

    for k, x in enumerate(X_ids):
        nbs = adj_table[x]
        p0_hits = []
        p1_hits = []
        for nb in nbs:
            nb_int = int(nb)
            ci = c2i.get(nb_int)
            if ci is not None:
                if nb_int in sI0:
                    p0_hits.append(ci)  # hits P0 iff z[ci] == 0
                else:
                    p1_hits.append(ci)  # hits P1 iff z[ci] == 1
        # h0[k] >= 1 - z[ci] for each ci in p0_hits
        for ci in p0_hits:
            model.Add(h0[k] + z[ci] >= 1)
        if not p0_hits:
            model.Add(h0[k] == 0)
        # h1[k] >= z[ci] for each ci in p1_hits
        for ci in p1_hits:
            model.Add(h1[k] >= z[ci])
        if not p1_hits:
            model.Add(h1[k] == 0)

        if allow_drop == 0:
            model.Add(h0[k] + h1[k] <= 1)
        else:
            dk = model.NewBoolVar(f"drop_{k}")
            model.Add(h0[k] + h1[k] <= 1 + dk)
            drops.append(dk)

        model.Add(isN[k] + h0[k] <= 1)
        model.Add(isN[k] + h1[k] <= 1)

    if allow_drop > 0:
        model.Add(sum(drops) <= allow_drop)

    obj = w_b * b0_expr + w_N * sum(isN) + w_a1 * a1_expr
    if drops:
        obj = obj - 400 * sum(drops)
    model.Maximize(obj)

    # Warm-start hint: I1 = I0 (always feasible at b0=0, helps presolve if min_b0==0)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = workers
    solver.parameters.linearization_level = 0
    t0 = time.time()
    status = solver.Solve(model)
    el = time.time() - t0
    sname = solver.StatusName(status)
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, sname, el

    I1_ids = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
    assert verify_indep5_ids(I1_ids, adj_table), "BUG: I1 not independent!"
    ev = evaluate_triple(I0_ids, I1_ids, X_ids, adj_table)
    ev["I0_ids"] = list(I0_ids)
    ev["I1_ids"] = I1_ids
    ev["X_ids"] = list(X_ids)
    ev["status"] = sname
    ev["elapsed"] = round(el, 2)
    return ev, sname, el


def solve_q2_both_free_X(X_ids, cand_ids, adj_table, min_a0, min_a1, min_b0,
                         w_b=100, w_N=15, max_time=30.0, workers=32):
    """
    CP-SAT: BOTH I0 and I1 are FREE inside B_5 candidate pool cand_ids (~764..1,528 verts!)
    against fixed X (size 367), with ZERO double-shadow (X cap N[P0] cap N[P1] = empty)!
    """
    cand_list = sorted(set(cand_ids))
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)
    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj_table[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z0 = [model.NewBoolVar(f"z0_{i}") for i in range(M)]
    z1 = [model.NewBoolVar(f"z1_{i}") for i in range(M)]
    # p0[i] = 1 iff z0[i]=1 and z1[i]=0; p1[i] = 1 iff z1[i]=1 and z0[i]=0
    p0 = [model.NewBoolVar(f"p0_{i}") for i in range(M)]
    p1 = [model.NewBoolVar(f"p1_{i}") for i in range(M)]

    for i, j in edges:
        model.Add(z0[i] + z0[j] <= 1)
        model.Add(z1[i] + z1[j] <= 1)

    for i in range(M):
        # p0[i] >= z0[i] - z1[i], p0[i] <= z0[i], p0[i] <= 1 - z1[i]
        model.Add(p0[i] >= z0[i] - z1[i])
        model.Add(p0[i] <= z0[i])
        model.Add(p0[i] + z1[i] <= 1)
        model.Add(p1[i] >= z1[i] - z0[i])
        model.Add(p1[i] <= z1[i])
        model.Add(p1[i] + z0[i] <= 1)

    model.Add(sum(z0) >= min_a0)
    model.Add(sum(z1) >= min_a1)
    model.Add(sum(p0) >= min_b0)
    model.Add(sum(p0) >= sum(p1))  # symmetry breaking b0 >= b1

    h0 = [model.NewBoolVar(f"h0_{k}") for k in range(len(X_ids))]
    h1 = [model.NewBoolVar(f"h1_{k}") for k in range(len(X_ids))]
    isN = [model.NewBoolVar(f"N_{k}") for k in range(len(X_ids))]

    for k, x in enumerate(X_ids):
        hits = [c2i[int(nb)] for nb in adj_table[x] if int(nb) in c2i]
        for ci in hits:
            model.Add(h0[k] >= p0[ci])
            model.Add(h1[k] >= p1[ci])
        if not hits:
            model.Add(h0[k] == 0)
            model.Add(h1[k] == 0)
        model.Add(h0[k] + h1[k] <= 1)
        model.Add(isN[k] + h0[k] <= 1)
        model.Add(isN[k] + h1[k] <= 1)

    model.Maximize(w_b * sum(p0) + w_N * sum(isN) + 250 * sum(z0) + 250 * sum(z1))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = workers
    solver.parameters.linearization_level = 0
    t0 = time.time()
    status = solver.Solve(model)
    el = time.time() - t0
    sname = solver.StatusName(status)
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, sname, el

    I0_ids = [cand_list[i] for i in range(M) if solver.Value(z0[i]) == 1]
    I1_ids = [cand_list[i] for i in range(M) if solver.Value(z1[i]) == 1]
    assert verify_indep5_ids(I0_ids, adj_table) and verify_indep5_ids(I1_ids, adj_table)
    ev = evaluate_triple(I0_ids, I1_ids, X_ids, adj_table)
    ev["I0_ids"] = I0_ids
    ev["I1_ids"] = I1_ids
    ev["X_ids"] = list(X_ids)
    ev["status"] = sname
    ev["elapsed"] = round(el, 2)
    return ev, sname, el


def save_breakthrough(tag, ev):
    path = os.path.join(BASE_DIR, f"BREAKTHROUGH_{tag}.json")
    out = {k: v for k, v in ev.items()}
    out["I0_coords"] = [decode5(u) for u in ev["I0_ids"]]
    out["I1_coords"] = [decode5(u) for u in ev["I1_ids"]]
    out["X_coords"] = [decode5(u) for u in ev["X_ids"]]
    with open(path, "w") as fp:
        json.dump(out, fp)
    log(f"*** BREAKTHROUGH SAVED TO {path} ***")
    log(f"    w5={ev['w5']} a=({ev['a0']},{ev['a1']}) c={ev['c']} drop={ev['drop']} "
        f"I10_asym={ev['I10_asym']} (r10={ev['rate_10']:.7f}) BPZ={ev['bpz_rate']:.9f} [{ev['bpz_desc']}]")


def parse_trie7(expr, depth=5):
    tokens = re.findall(r'\.node|\.empty|\.leaf|\(|\)', expr)
    pos = 0
    out = []
    def parse(prefix):
        nonlocal pos
        if tokens[pos] == '(':
            pos += 1; parse(prefix); pos += 1; return
        tok = tokens[pos]; pos += 1
        if tok == '.empty': return
        if tok == '.leaf': out.append(tuple(prefix)); return
        for digit in range(7): parse(prefix + [digit])
    parse([])
    return out


def load_exact_tandon_X():
    text = open(TANDON_LEAN, "r").read()
    parts = {}
    for name in ["tX05", "tXV5", "tXH5"]:
        m = re.search(rf"def {name}\s*:\s*Trie7 5\s*:=\s*(.+)", text)
        assert m, f"Missing {name}"
        parts[name] = parse_trie7(m.group(1).strip(), depth=5)
    return sorted(set(parts["tX05"]) | set(parts["tXV5"]) | set(parts["tXH5"]))


def main():
    log("=== STAGE 5 TRACK 1C-A: COUPLED 2-REPLICA B_5 PHASON CP-SAT ENGINE ===")
    coords, adj_table = build_c7_5_adj_table()
    al = json.load(open(ALIGN_JSON))
    pts_real = np.array(al["pts_real"], dtype=np.float64)
    I_orig = [tuple(v) for v in al["I_orig"]]
    I0_base = sorted(set(tuple(v) for v in al["B_tandon"]) | set(tuple(v) for v in al["PH_tandon"]))
    I1_base = sorted(set(tuple(v) for v in al["B_tandon"]) | set(tuple(v) for v in al["PV_tandon"]))
    X_tandon = load_exact_tandon_X()

    I_orig_ids = [encode5(v) for v in I_orig]
    I0_base_ids = [encode5(v) for v in I0_base]
    I1_base_ids = [encode5(v) for v in I1_base]
    X_tandon_ids = [encode5(v) for v in X_tandon]
    assert len(X_tandon_ids) == 367 and verify_indep5_ids(X_tandon_ids, adj_table)

    # 1. Exact calibration on baseR5 with exact 367-vertex X = tX05 u tXV5 u tXH5
    ev_base = evaluate_triple(I0_base_ids, I1_base_ids, X_tandon_ids, adj_table)
    log(f"[Calib baseR5] w5={ev_base['w5']} I10={ev_base['I10_asym']} (r10={ev_base['rate_10']:.7f}) "
        f"pure_BPZ={ev_base['bpz_rate']:.9f} [{ev_base['bpz_desc']}] theta_ceil={ev_base['theta_rate']:.7f}")
    assert ev_base["I10_sym"] == 134753 and ev_base["c"] == 367 and ev_base["drop"] == 0

    best_overall = ev_base
    best_overall_tag = "baseR5"

    # Build candidate pools of increasing B_5 phason radius
    cand_K2 = build_b5_candidates(pts_real, 2, I_orig_ids)
    cand_K3 = build_b5_candidates(pts_real, 3, I_orig_ids)
    cand_K4 = build_b5_candidates(pts_real, 4, I_orig_ids)
    cand_K6 = build_b5_candidates(pts_real, 6, I_orig_ids)
    cand_K8 = build_b5_candidates(pts_real, 8, I_orig_ids)
    log(f"[B_5 Candidate Pools] |K2|={len(cand_K2)}, |K3|={len(cand_K3)}, |K4|={len(cand_K4)}, |K6|={len(cand_K6)}, |K8|={len(cand_K8)}")

    # 2. STRIKE 1C-A1: Fixed I0 = I_orig (and I0_base), Fixed X = X_tandon, sweep K=2,3,4,6,8 and min_a1 in {367,366,365,364}!
    log("--- [Strike 1C-A1] Fixed I0 = ref367, Fixed X = T5_fn(ref367), sweeping K=2..8 and |I1| in {367,366,365,364} ---")
    configs = [
        ("K2_a367_b9",  I_orig_ids, cand_K2, 367, 9,  0, 100, 15, 10.0),
        ("K3_a367_b9",  I_orig_ids, cand_K3, 367, 9,  0, 100, 15, 15.0),
        ("K4_a367_b9",  I_orig_ids, cand_K4, 367, 9,  0, 100, 15, 20.0),
        ("K4_a367_b12", I_orig_ids, cand_K4, 367, 12, 0, 120, 12, 25.0),
        ("K4_a367_Nopt",I_orig_ids, cand_K4, 367, 8,  0,  40, 35, 20.0),
        ("K6_a367_b10", I_orig_ids, cand_K6, 367, 10, 0, 100, 15, 30.0),
        ("K4_a366_b12", I_orig_ids, cand_K4, 366, 12, 0, 100, 15, 20.0),
        ("K4_a365_b16", I_orig_ids, cand_K4, 365, 16, 0, 100, 15, 20.0),
        ("K6_a365_b16", I_orig_ids, cand_K6, 365, 16, 0, 100, 15, 30.0),
        ("K4_a364_b20", I_orig_ids, cand_K4, 364, 20, 0, 100, 15, 20.0),
        ("K6_a364_b20", I_orig_ids, cand_K6, 364, 20, 0, 100, 15, 30.0),
        ("K8_a367_b10", I_orig_ids, cand_K8, 367, 10, 0, 100, 15, 35.0),
        ("K8_a365_b16", I_orig_ids, cand_K8, 365, 16, 0, 100, 15, 35.0),
        # Also anchored on I0_base (= B u PH)!
        ("K4_baseI0_a367_b9",  I0_base_ids, cand_K4, 367, 9,  0, 100, 15, 20.0),
        ("K6_baseI0_a367_b10", I0_base_ids, cand_K6, 367, 10, 0, 100, 15, 30.0),
        ("K6_baseI0_a365_b16", I0_base_ids, cand_K6, 365, 16, 0, 100, 15, 30.0),
    ]
    for tag, i0_ids, cands, ma1, mb0, adrop, wb, wn, tmax in configs:
        ev, sname, el = solve_q2_fixed_I0_X(
            i0_ids, X_tandon_ids, cands, adj_table, ma1, mb0,
            allow_drop=adrop, w_b=wb, w_N=wn, max_time=tmax, workers=32
        )
        if ev is None:
            log(f"  [{tag:20s}] {sname} ({el:.2f}s)")
        else:
            flag = " *** BEATS WAVE25!! ***" if ev["BEATS_WAVE25"] else ""
            log(f"  [{tag:20s}] {sname:8s} ({el:5.2f}s) | w5={ev['w5']} a=({ev['a0']},{ev['a1']}) c={ev['c']} "
                f"I10={ev['I10_asym']} BPZ={ev['bpz_rate']:.9f} [{ev['bpz_desc']}] ceil={ev['theta_rate']:.7f}{flag}")
            if ev["bpz_rate"] > best_overall["bpz_rate"]:
                best_overall = ev
                best_overall_tag = tag
            if ev["BEATS_WAVE25"]:
                save_breakthrough(tag, ev)

    # 3. STRIKE 1C-A2: BOTH I0 and I1 FREE on B_5 K=2,3,4 against X_tandon!
    log("--- [Strike 1C-A2] BOTH I0 & I1 FREE on B_5 (K=2,3,4) against X = T5_fn(ref367) ---")
    for tag, cands, ma0, ma1, mb0, tmax in [
        ("FREE_K2_367_367_b9",  cand_K2, 367, 367, 9,  30.0),
        ("FREE_K3_367_367_b10", cand_K3, 367, 367, 10, 45.0),
        ("FREE_K3_367_366_b12", cand_K3, 367, 366, 12, 45.0),
        ("FREE_K3_367_365_b16", cand_K3, 367, 365, 16, 45.0),
        ("FREE_K4_367_367_b10", cand_K4, 367, 367, 10, 60.0),
        ("FREE_K4_367_365_b16", cand_K4, 367, 365, 16, 60.0),
    ]:
        ev, sname, el = solve_q2_both_free_X(
            X_tandon_ids, cands, adj_table, ma0, ma1, mb0, max_time=tmax, workers=32
        )
        if ev is None:
            log(f"  [{tag:20s}] {sname} ({el:.2f}s)")
        else:
            flag = " *** BEATS WAVE25!! ***" if ev["BEATS_WAVE25"] else ""
            log(f"  [{tag:20s}] {sname:8s} ({el:5.2f}s) | w5={ev['w5']} a=({ev['a0']},{ev['a1']}) c={ev['c']} "
                f"I10={ev['I10_asym']} BPZ={ev['bpz_rate']:.9f} [{ev['bpz_desc']}] ceil={ev['theta_rate']:.7f}{flag}")
            if ev["bpz_rate"] > best_overall["bpz_rate"]:
                best_overall = ev
                best_overall_tag = tag
            if ev["BEATS_WAVE25"]:
                save_breakthrough(tag, ev)

    log(f"=== TRACK 1C-A SUMMARY: best={best_overall_tag} BPZ={best_overall['bpz_rate']:.9f} "
        f"I10={best_overall['I10_asym']} w5={best_overall['w5']} (Wave25={WAVE25_RATE}) ===")


if __name__ == "__main__":
    main()
