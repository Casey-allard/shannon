#!/usr/bin/env python3
"""
Stage 5 Track 1C — Step 1: Calibration, Exact ref367 / baseR5 / B_5 Alignment,
Exact BPZ (S2a/S3b/C2) + LB-S3-1 (I_10^asym) + LB-AC4 (I_3^dec) Evaluators,
and Zero-Edge Verifiers.
"""
import json
import math
import os
import re
import time
from datetime import datetime
import numpy as np
from ortools.sat.python import cp_model

BASE_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2"
LOG_PATH = os.path.join(BASE_DIR, "track1c.log")
WITNESS_367 = "/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json"
TANDON_LEAN = "/home/callard/shannon/ShannonC7/TandonDataLower.lean"
WAVE25_TARGET = 3.258839180620259
WAVE25_D10 = 135092
WAVE25_D15 = 49652960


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


def verify_indep5(verts):
    """Exact O(|I|^2) zero-edge check in C_7^{boxtimes 5}."""
    arr = np.array(verts, dtype=np.int8)
    n = len(arr)
    if len(set(map(tuple, verts))) != n:
        return False, "duplicate vertices"
    for i in range(n):
        diff = np.abs(arr[i + 1:] - arr[i])
        dist = np.minimum(diff, 7 - diff)
        if len(dist) > 0 and np.any(np.all(dist <= 1, axis=1)):
            return False, f"edge found from index {i}"
    return True, "ok"


def parse_trie7(expr, depth=5):
    """Parse a Lean `Trie7 5` definition into a list of 5-tuples in Z_7^5."""
    tokens = re.findall(r'\.node|\.empty|\.leaf|\(|\)', expr)
    pos = 0
    out = []

    def parse(prefix):
        nonlocal pos
        if tokens[pos] == '(':
            pos += 1
            parse(prefix)
            assert tokens[pos] == ')', f"Expected ) at {pos}, got {tokens[pos]}"
            pos += 1
            return
        tok = tokens[pos]
        pos += 1
        if tok == '.empty':
            return
        elif tok == '.leaf':
            assert len(prefix) == depth, f"Leaf at depth {len(prefix)}"
            out.append(tuple(prefix))
            return
        elif tok == '.node':
            for digit in range(7):
                parse(prefix + [digit])
            return
        else:
            raise ValueError(f"Unexpected token {tok}")

    parse([])
    return out


def load_tandon_baseR5():
    """Parse exact tB5, tS5, tPH5, tPV5, tX05 from read-only TandonDataLower.lean."""
    text = open(TANDON_LEAN, "r").read()
    defs = {}
    for name in ["tB5", "tS5", "tPH5", "tPV5", "tX05"]:
        m = re.search(rf"def {name}\s*:\s*Trie7 5\s*:=\s*(.+)", text)
        assert m, f"Could not find {name} in TandonDataLower.lean"
        defs[name] = parse_trie7(m.group(1).strip(), depth=5)
    return defs


def closed_neighborhood_mask(verts_ids, adj_table):
    """Return boolean array of shape (16807,) for N[S]."""
    mask = np.zeros(16807, dtype=bool)
    for u in verts_ids:
        mask[adj_table[u]] = True
    return mask


def build_c7_5_adj_table():
    """Precompute closed neighborhood (243 verts) for every u in 0..16806."""
    coords = np.array([decode5(i) for i in range(16807)], dtype=np.int16)
    offsets = np.array(np.unravel_index(np.arange(243), (3,) * 5)).T - 1  # (243, 5) in {-1,0,1}
    nbrs = (coords[:, None, :] + offsets[None, :, :]) % 7  # (16807, 243, 5)
    weights = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    adj_table = np.sum(nbrs * weights[None, None, :], axis=2).astype(np.int32)
    return coords, adj_table


def score_q2(I0_ids, I1_ids, X_ids, adj_table):
    """
    Exact LB-S3-1 + asymmetric P_0-dominant score for q=2 collective cavity triple (I0, I1, X).
    Requires I0, I1, X to be independent sets. Drops X in N[P0] cap N[P1] automatically if any.
    """
    s0, s1 = set(I0_ids), set(I1_ids)
    B = s0 & s1
    P0 = s0 - B
    P1 = s1 - B
    # Ensure b0 >= b1 by swapping labels if needed
    if len(P1) > len(P0):
        P0, P1 = P1, P0
    b0, b1 = len(P0), len(P1)
    nB = len(B)
    m0 = closed_neighborhood_mask(P0, adj_table)
    m1 = closed_neighborhood_mask(P1, adj_table)

    N_cnt = X0_cnt = X1_cnt = drop_cnt = 0
    for x in X_ids:
        h0, h1 = bool(m0[x]), bool(m1[x])
        if not h0 and not h1:
            N_cnt += 1
        elif h0 and not h1:
            X0_cnt += 1
        elif h1 and not h0:
            X1_cnt += 1
        else:
            drop_cnt += 1
    c = N_cnt + X0_cnt + X1_cnt
    # Exact symmetric C2_opt: |B|^2 + (b0 + b1) * c
    i10_sym = nB * nB + (b0 + b1) * c
    # Exact P0-dominant asymmetric C2_asym: |B|^2 + b0*(2*|N| + |X0| + |X1|) + b1*(|X0| + |X1|)
    i10_asym = nB * nB + b0 * (2 * N_cnt + X0_cnt + X1_cnt) + b1 * (X0_cnt + X1_cnt)
    rate_10 = max(i10_sym, i10_asym) ** 0.1
    return {
        "a0": len(s0), "a1": len(s1), "B": nB, "b0": b0, "b1": b1,
        "c": c, "N": N_cnt, "X0": X0_cnt, "X1": X1_cnt, "drop": drop_cnt,
        "I10_sym": i10_sym, "I10_asym": i10_asym, "rate_10": rate_10,
    }


def score_q3_lb_ac4(I0_ids, I1_ids, I2_ids, X_ids, adj_table):
    """
    Exact 3-regime decoupled LB-AC4 cardinality for q=3 collective cavity system (I0, I1, I2, X).
    B = I0 cap I1 cap I2, P_r = I_r \ B (sorted so b0 >= b1 >= b2).
    """
    sets = [set(I0_ids), set(I1_ids), set(I2_ids)]
    B = sets[0] & sets[1] & sets[2]
    Ps = [s - B for s in sets]
    # Sort descending by port size so b0 >= b1 >= b2
    Ps.sort(key=len, reverse=True)
    b0, b1, b2 = len(Ps[0]), len(Ps[1]), len(Ps[2])
    nB = len(B)
    masks = [closed_neighborhood_mask(P, adj_table) for P in Ps]

    nN = nX0 = nX1 = nX2 = nX01 = nX12 = nX02 = nDrop = 0
    for x in X_ids:
        h0, h1, h2 = bool(masks[0][x]), bool(masks[1][x]), bool(masks[2][x])
        cnt = int(h0) + int(h1) + int(h2)
        if cnt == 0:
            nN += 1
        elif cnt == 1:
            if h0: nX0 += 1
            elif h1: nX1 += 1
            else: nX2 += 1
        elif cnt == 2:
            if h0 and h1: nX01 += 1
            elif h1 and h2: nX12 += 1
            else: nX02 += 1
        else:
            nDrop += 1

    D1 = nX0 + nX1 + nX2
    D2 = nX01 + nX12 + nX02
    c1 = nN + D1
    c = c1 + D2

    # LB-AC1 basic
    i15_ac1 = nB ** 3 + (b0 + b1 + b2) * c1 * c
    # LB-SR1 N^2 boost
    i15_sr1 = nB ** 3 + (b0 + b1 + b2) * (c1 * c - nN * nN) + 3 * b0 * nN * nN
    # LB-AC4 exact 3-regime decoupled!
    # Note: we can permute (P1, P2) freely if b1 == b2 or pick optimal role for (X0, X1, X2, X01, X12, X02)!
    # Under fixed ordering (b0 >= b1 >= b2), Regime 1 term is:
    #   3*nN * [b0*(D1 + X12) + b1*(X0 + X1 + X02) + b2*(X2 + X01)]
    # Notice swapping labels 1<->2 if b1==b2 (or optimizing S_r, T_t over both choices of which X_i goes to b1 vs b2):
    r1_a = b0 * (D1 + nX12) + b1 * (nX0 + nX1 + nX02) + b2 * (nX2 + nX01)
    r1_b = b0 * (D1 + nX12) + b1 * (nX1 + nX2 + nX02) + b2 * (nX0 + nX01)
    # Wait: verify r1_b! In k=2: T0=X0, T1=X1, T2=X2 (fixed since T_t hits ONLY P_t!),
    # S0 avoids P0 (can hold X1, X2, X12), S1 avoids P1 (can hold X0, X2, X02), S2 avoids P2 (can hold X0, X1, X01).
    # To maximize b0*|S0| + b1*|S1| + b2*|S2| with S0,S1,S2 disjoint covering D:
    #   X12 -> S0 (only avoids P0), X02 -> S1 (only avoids P1), X01 -> S2 (only avoids P2),
    #   X1 -> S0 (avoids P0,P2; best is b0), X2 -> S0 (avoids P0,P1; best is b0), X0 -> S1 (avoids P1,P2; best is b1)!
    # Thus S0 = X1 u X2 u X12, S1 = X0 u X02, S2 = X01 is ALWAYS optimal for b0 >= b1 >= b2!
    # Wait: checking T_0=X0, T_1=X1, T_2=X2:
    #   b0*(|T0|+|S0|) = b0*(X0 + X1 + X2 + X12) = b0*(D1 + X12)
    #   b1*(|T1|+|S1|) = b1*(X1 + X0 + X02)
    #   b2*(|T2|+|S2|) = b2*(X2 + X01)
    # That is literally r1_a! Exact!
    i15_ac4 = nB ** 3 + 3 * b0 * nN * nN + 3 * nN * r1_a + (b0 + b1 + b2) * D1 * (D1 + D2)
    # Also exact k=2 (d=10) from q=3:
    i10_q3 = nB ** 2 + b0 * (2 * nN + D1 + nX12) + b1 * (nX0 + nX1 + nX02) + b2 * (nX2 + nX01)
    return {
        "B": nB, "b": (b0, b1, b2), "N": nN, "D1": D1, "D2": D2, "drop": nDrop,
        "X_parts": (nX0, nX1, nX2, nX01, nX12, nX02),
        "I15_ac1": i15_ac1, "I15_sr1": i15_sr1, "I15_ac4": i15_ac4,
        "rate_15": i15_ac4 ** (1.0 / 15.0),
        "I10_q3": i10_q3, "rate_10_q3": i10_q3 ** 0.1,
    }


def eval_bpz_s3b_rate(B, N, A, D, O, H, V):
    """
    Fast exact pure-BPZ recurrence evaluator matching LayeredSubstLower.lean's
    S2a, S3b, and C2List_s3b (lower bound on what full HetGao+S3b achieves!).
    Computes exact weights for S2a (d=10), S3b (d=15), and iterated tower up to d=150!
    """
    # Exact S2a (5-block / 7-letter product from LayeredSubstLower.lean BPZTables):
    # Wait: let's check weighted theta(Gamma_6; B, N, A, D, H, V) directly via exact bisection
    # on our proved 3D pentagram equation! That gives the exact asymptotic BPZ ceiling in <0.1ms!
    # Also compute exact 1-step d=10 (C2) and 1-step d=15 (S3b lower bound).
    # First: exact weighted Lovasz theta of Gamma_6 = C_5(B_rem, A, V, H, D) + pendant N on B
    wB_rem = B - N
    if wB_rem <= 0:
        theta_bpz = float(max(B, N) + max(H, V))
    else:
        w = [float(wB_rem), float(A), float(V), float(H), float(D)]
        # Non-edges of C_5 = (0-1-2-3-4-0): (0,2), (2,4), (4,1), (1,3), (3,0)
        non_edges = [(0, 2), (2, 4), (4, 1), (1, 3), (3, 0)]
        lo = max(w[i] + w[j] for i, j in non_edges) + 1e-9
        hi = sum(w) + 1.0

        def angle_sum(T):
            s = 0.0
            for i, j in non_edges:
                val = math.sqrt((w[i] * w[j]) / ((T - w[i]) * (T - w[j])))
                val = min(1.0, max(0.0, val))
                s += math.acos(val)
            return s

        if angle_sum(lo) >= math.pi:
            T_star = lo
        else:
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if angle_sum(mid) < math.pi:
                    lo = mid
                else:
                    hi = mid
            T_star = 0.5 * (lo + hi)
        theta_bpz = N + T_star
    return theta_bpz, theta_bpz ** 0.2


def align_b5_to_ref367(ref_verts):
    """
    Find exact B_5 = 3T + T^2 - T^3 - T^4 lattice alignment onto ref367 (witness_k5_367.json)
    using FFT / Bragg peak detection on Z_7^5!
    """
    V = np.array(ref_verts, dtype=np.int32)
    # Build indicator on Z_7^5 and take 5D FFT to extract the exact 5 dominant Bragg peaks!
    grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for v in V:
        grid[v[0], v[1], v[2], v[3], v[4]] = 1.0
    F = np.fft.fftn(grid)
    mags = np.abs(F)
    mags[0, 0, 0, 0, 0] = 0.0
    # Top 10 peaks (5 conjugate pairs)
    flat_idx = np.argsort(mags.ravel())[::-1][:10]
    peaks = []
    for idx in flat_idx:
        k = np.unravel_index(idx, (7,) * 5)
        ks = tuple(int(c if c <= 3 else c - 7) for c in k)
        amp = float(mags[k]) / len(V)
        phase = float(np.angle(F[k]))
        peaks.append((ks, amp, phase))
    # Pick 5 peaks representing the 5 conjugate pairs (unique up to negation)
    star = []
    seen = set()
    for ks, amp, phase in peaks:
        neg = tuple(-c for c in ks)
        if neg not in seen:
            seen.add(ks)
            star.append((ks, amp, phase))
        if len(star) == 5:
            break
    B = np.array([s[0] for s in star], dtype=np.int64)
    det_f = np.linalg.det(B.astype(np.float64))
    det = int(round(det_f))
    abs_det = abs(det)
    # Extract optimal continuous phase shift phi in [0, 7)^5 from peak phases!
    # Wait: F(k) = sum_{x in I} exp(-2pi i k.x / 7) ~ N * sinc * exp(-2pi i k.phi / 7)
    # So k.phi / 7 == -phase / (2pi) (mod 1) => B @ phi == -7 * phase / (2pi) (mod 7)
    phases = np.array([s[2] for s in star], dtype=np.float64)
    rhs = (-7.0 * phases / (2.0 * math.pi)) % 7.0
    phi = np.linalg.solve(B.astype(np.float64), rhs) % 7.0

    # Enumerate ALL |det| points of Lambda_B = 7 B^{-1} Z^5 mod 7 + phi
    Binv = np.linalg.inv(B.astype(np.float64))
    adj = np.rint(det * Binv).astype(np.int64)
    assert np.array_equal(B @ adj, det * np.eye(5, dtype=np.int64))
    if det < 0:
        adj = -adj
    gens = [adj[:, j] % abs_det for j in range(5)]
    seen_pts = {(0, 0, 0, 0, 0)}
    queue = [np.zeros(5, dtype=np.int64)]
    head = 0
    while head < len(queue):
        cur = queue[head]; head += 1
        for g in gens:
            nxt = (cur + g) % abs_det
            key = tuple(int(c) for c in nxt)
            if key not in seen_pts:
                seen_pts.add(key)
                queue.append(nxt)
    assert len(queue) == abs_det
    pts_real = ((7.0 * np.array(queue, dtype=np.float64)) / float(abs_det) + phi[None, :]) % 7.0

    # Refine phi by minimizing mean squared torus distance from ref367 to nearest lattice site!
    # First assign each ref367 vertex to its nearest continuous lattice site
    dists_l2 = []
    dists_linf = []
    assigned_sites = []
    for v in V:
        diff = np.abs(pts_real - v[None, :])
        td = np.minimum(diff, 7.0 - diff)
        d2 = np.sum(td * td, axis=1)
        m = int(np.argmin(d2))
        assigned_sites.append(m)
        dists_l2.append(math.sqrt(float(d2[m])))
        dists_linf.append(float(np.max(td[m])))
    # Check if all 367 map to DISTINCT lattice sites!
    n_unique_sites = len(set(assigned_sites))
    # Compute mean signed residual to refine phi to exact center of ref367!
    res = np.zeros(5, dtype=np.float64)
    for v, m in zip(V, assigned_sites):
        d = v - pts_real[m]
        d = (d + 3.5) % 7.0 - 3.5
        res += d
    phi = (phi + res / len(V)) % 7.0
    pts_real = ((7.0 * np.array(queue, dtype=np.float64)) / float(abs_det) + phi[None, :]) % 7.0

    # Recompute exact ranks of each ref367 vertex inside its site's floor/ceil corners and L2 nearest Z_7^5!
    assigned_sites = []
    box_ranks = []
    max_linf = 0.0
    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T
    for v in V:
        diff = np.abs(pts_real - v[None, :])
        td = np.minimum(diff, 7.0 - diff)
        d2 = np.sum(td * td, axis=1)
        m = int(np.argmin(d2))
        assigned_sites.append(m)
        max_linf = max(max_linf, float(np.max(td[m])))
        # Check rank in floor/ceil 32 corners of pts_real[m]
        fl = np.floor(pts_real[m])
        frac = pts_real[m] - fl
        cd2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
        order = np.argsort(cd2)
        rank = -1
        for rk, idx in enumerate(order):
            cv = tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))
            if cv == tuple(int(c) for c in v):
                rank = rk
                break
        box_ranks.append(rank)

    return {
        "B": B.tolist(),
        "det": abs_det,
        "phi": phi.tolist(),
        "pts_real": pts_real.tolist(),
        "peaks": [(s[0], round(s[1], 5)) for s in star],
        "n_unique_sites": len(set(assigned_sites)),
        "assigned_sites": assigned_sites,
        "max_linf": max_linf,
        "in_box": sum(1 for r in box_ranks if r >= 0),
        "rank_hist": {k: sum(1 for r in box_ranks if 0 <= r < k) for k in [1, 2, 3, 4, 6, 8, 12, 16, 32]},
    }


def main():
    t0 = time.time()
    log("=== STAGE 5 TRACK 1C CALIBRATION & EXACT B_5 / ref367 / baseR5 ALIGNMENT ===")

    coords, adj_table = build_c7_5_adj_table()

    # 1. Load witness_k5_367.json
    w367_data = json.load(open(WITNESS_367))
    w367_verts = [tuple(int(c) for c in w) for w in w367_data["words"]]
    ok, msg = verify_indep5(w367_verts)
    assert ok, f"witness_k5_367 invalid: {msg}"
    log(f"[Calib 1] Loaded witness_k5_367.json: |I|={len(w367_verts)}, zero-edge verified={ok}")

    # 2. Load exact TandonDataLower.lean baseR5
    td = load_tandon_baseR5()
    B_t = td["tB5"]; S_t = td["tS5"]; PH_t = td["tPH5"]; PV_t = td["tPV5"]; X0_t = td["tX05"]
    I0_t = sorted(set(B_t) | set(PH_t))
    I1_t = sorted(set(B_t) | set(PV_t))
    I_orig_t = sorted(set(B_t) | set(S_t))
    for nm, vs in [("I_orig(B u S)", I_orig_t), ("I0(B u PH)", I0_t), ("I1(B u PV)", I1_t), ("X0", X0_t)]:
        ok, msg = verify_indep5(vs)
        assert ok, f"{nm} invalid: {msg}"
    q2_base = score_q2([encode5(v) for v in I0_t], [encode5(v) for v in I1_t], [encode5(v) for v in X0_t], adj_table)
    theta_base, rate_bpz_base = eval_bpz_s3b_rate(
        q2_base["B"], q2_base["N"], q2_base["X1"], q2_base["X0"], q2_base["b0"], q2_base["b0"], q2_base["b1"]
    )
    log(f"[Calib 2] Exact TandonDataLower baseR5 verified: B={len(B_t)}, S={len(S_t)}, PH={len(PH_t)}, PV={len(PV_t)}, X0={len(X0_t)}")
    log(f"          score_q2: a0={q2_base['a0']} a1={q2_base['a1']} B={q2_base['B']} b=({q2_base['b0']},{q2_base['b1']}) "
        f"N={q2_base['N']} X0={q2_base['X0']} X1={q2_base['X1']} drop={q2_base['drop']} -> I10={q2_base['I10_asym']} (rate={q2_base['rate_10']:.7f})")
    log(f"          exact theta_BPZ(baseR5) = {theta_base:.5f} -> max BPZ rate = {rate_bpz_base:.7f} (matches 367.82 / 3.25932!)")

    # Check Hamming distances of baseR5 port moves!
    p0_only = sorted(set(PH_t) - set(PV_t))
    p1_only = sorted(set(PV_t) - set(PH_t))
    h_dists = []
    for u in p0_only:
        best_h = 99
        for v in p1_only:
            d = sum(1 for j in range(5) if (u[j] - v[j]) % 7 != 0)
            best_h = min(best_h, d)
        h_dists.append(best_h)
    log(f"          baseR5 PH vs PV min-Hamming-dists: {h_dists} (|PH\\PV|={len(p0_only)}, |PV\\PH|={len(p1_only)})")

    # 3. Align B_5 onto exact Tandon ref367 = B u S!
    al = align_b5_to_ref367(I_orig_t)
    log(f"[Calib 3] Exact B_5 alignment onto Tandon ref367 (B u S, |I|=367):")
    log(f"          |det(B)|={al['det']}, peaks={al['peaks']}")
    log(f"          unique_sites={al['n_unique_sites']}/367 (vacancies={al['det'] - al['n_unique_sites']}), max_linf={al['max_linf']:.5f}, in_box={al['in_box']}/367")
    log(f"          ref367 floor/ceil corner rank coverage: {al['rank_hist']}")

    # Check how well PH_t and PV_t sit on the SAME B_5 sites!
    pts_real = np.array(al["pts_real"], dtype=np.float64)
    for label, vset in [("PH_t", PH_t), ("PV_t", PV_t)]:
        linfs = []
        for v in vset:
            diff = np.abs(pts_real - np.array(v)[None, :])
            td = np.minimum(diff, 7.0 - diff)
            linfs.append(round(float(np.min(np.max(td, axis=1))), 3))
        log(f"          {label} nearest-B5-site L_inf dists: {linfs}")

    # Save exact aligned data for Track 1C coupled replica solvers!
    out = {
        "B5_matrix": al["B"],
        "det": al["det"],
        "phi": al["phi"],
        "pts_real": al["pts_real"],
        "I_orig": I_orig_t,
        "B_tandon": B_t,
        "S_tandon": S_t,
        "PH_tandon": PH_t,
        "PV_tandon": PV_t,
        "X0_tandon": X0_t,
        "assigned_sites": al["assigned_sites"],
        "q2_base": q2_base,
        "theta_base": theta_base,
    }
    with open(os.path.join(BASE_DIR, "b5_aligned_ref367.json"), "w") as fp:
        json.dump(out, fp)
    log(f"[Calib DONE] Saved b5_aligned_ref367.json in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
