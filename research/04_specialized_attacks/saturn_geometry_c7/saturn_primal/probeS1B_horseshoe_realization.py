#!/usr/bin/env python3
"""
Probe S1B: Saturn Bi-Flank Horseshoe Realization of (H_6 / H_7, Letter.sep)
in d = 5 (Pentagon), d = 6 (North Hexagon), and d = 7 (Septagon).
CPU-only (16 threads, ZERO GPU). 100% zero-sampling exact verification.
"""
import json
import math
import os
import time
import numpy as np
import cvxpy as cp

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/saturn_primal"

LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
SEP_PAIRS = [
    (0, 4), (0, 5), (0, 6),           # B sep O, H, V
    (1, 2), (1, 3), (1, 4), (1, 5), (1, 6),  # N sep A, D, O, H, V
    (2, 3), (2, 5),                   # A sep D, H
    (3, 6),                           # D sep V
]
SEP_MAT = np.zeros((7, 7), dtype=bool)
for _i, _j in SEP_PAIRS:
    SEP_MAT[_i, _j] = SEP_MAT[_j, _i] = True


def theta_w_H7(w):
    """Exact weighted Lovasz theta_w(H_7) via Clarabel SDP."""
    w = np.asarray(w, dtype=float)
    active = [i for i in range(7) if w[i] > 0]
    if not active:
        return 0.0
    m = len(active)
    wa = np.sqrt(w[active])
    X = cp.Variable((m, m), PSD=True)
    cons = [cp.trace(X) == 1]
    for a in range(m):
        for b in range(a + 1, m):
            if not SEP_MAT[active[a], active[b]]:
                cons.append(X[a, b] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(wa, wa), X))), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)


def s2a_step(w):
    """Exact s2aFam substitution step from ShannonC7/TandonLower.lean."""
    B, N, A, D, O, H, V = w
    B2 = B * B + H * D + V * A + D * V + A * H
    N2 = N * N + (A + D) * (A + D)
    A2 = A * N + N * D
    D2 = D * N + N * A
    O2 = O * N + N * O
    H2 = H * N + N * V
    V2 = V * N + N * H
    return [B2, N2, A2, D2, O2, H2, V2]


def s2a_asymptotic_lb(w, d, steps=6):
    """
    Sound lower bound on Theta(C_7) obtained by iterating s2aFam `steps` times
    (taking max valid independent union at each level, e.g. B+H, B+V, B+O, N+A+D).
    """
    cur = [int(x) for x in w]
    best_lb = 0.0
    for k in range(steps + 1):
        dim = d * (1 << k)
        B, N, A, D, O, H, V = cur
        best_card = max(B + H, B + V, B + O, N + A + D)
        if best_card > 0:
            lb = math.exp(math.log(best_card) / dim)
            if lb > best_lb:
                best_lb = lb
        if k < steps:
            cur = s2a_step(cur)
    return best_lb


def decode_z7(verts_int, d):
    arr = np.asarray(verts_int, dtype=np.int64)
    coords = np.zeros((len(arr), d), dtype=np.int8)
    tmp = arr.copy()
    for j in range(d - 1, -1, -1):
        coords[:, j] = tmp % 7
        tmp //= 7
    return coords


def encode_z7(coords):
    d = coords.shape[1]
    out = np.zeros(coords.shape[0], dtype=np.int64)
    for j in range(d):
        out = out * 7 + coords[:, j].astype(np.int64)
    return out


def lee_adj_matrix(cX, cY):
    """Returns boolean matrix (|X|, |Y|) where entry (i,j) is True iff max_k d_Lee <= 1."""
    if len(cX) == 0 or len(cY) == 0:
        return np.zeros((len(cX), len(cY)), dtype=bool)
    diff = np.abs(cX[:, None, :].astype(np.int16) - cY[None, :, :].astype(np.int16))
    lee = np.minimum(diff, 7 - diff)
    return np.all(lee <= 1, axis=2)


def verify_realization_exact(P_dict, d):
    """
    100% zero-sampling exact verification of a (Letter, Letter.sep) realization in C_7^d.
    """
    t0 = time.time()
    coords = {}
    weights = []
    for name in LETTERS:
        pts = P_dict[name]
        if len(pts) != len(set(pts)):
            return {"verified": False, "reason": f"duplicate in {name}"}
        if any(v < 0 or v >= 7 ** d for v in pts):
            return {"verified": False, "reason": f"out of range in {name}"}
        coords[name] = decode_z7(pts, d)
        weights.append(len(pts))

    # 1. Verify internal independence of each P[a]
    internal_edges = {}
    for name in LETTERS:
        c = coords[name]
        n = len(c)
        edges = 0
        chunk = 256
        for i in range(0, n, chunk):
            ci = c[i:i + chunk]
            cj = c[i:]
            adj = lee_adj_matrix(ci, cj)
            for r in range(len(ci)):
                adj[r, :r + 1] = False
            edges += int(np.sum(adj))
        internal_edges[name] = edges
        if edges > 0:
            return {"verified": False, "reason": f"internal edges in {name}: {edges}"}

    # 2. Verify all 11 separated pairs
    sep_errors = {}
    for i, j in SEP_PAIRS:
        ni, nj = LETTERS[i], LETTERS[j]
        ci, cj = coords[ni], coords[nj]
        err = 0
        chunk = 256
        for a in range(0, len(ci), chunk):
            adj = lee_adj_matrix(ci[a:a + chunk], cj)
            err += int(np.sum(adj))
        sep_errors[f"{ni}-{nj}"] = err
        if err > 0:
            return {"verified": False, "reason": f"sep violation {ni}-{nj}: {err}"}

    return {
        "verified": True,
        "weights": weights,
        "total_internal_edges": sum(internal_edges.values()),
        "total_sep_errors": sum(sep_errors.values()),
        "verify_sec": round(time.time() - t0, 4),
    }


def closed_neighborhood_coords(c_vec):
    """Generate all 3^d neighbors of a single point c_vec in Z_7^d."""
    d = len(c_vec)
    grids = [np.array([(int(c) - 1) % 7, int(c), (int(c) + 1) % 7], dtype=np.int8) for c in c_vec]
    mesh = np.meshgrid(*grids, indexing="ij")
    return np.stack([m.ravel() for m in mesh], axis=1)


def find_free_of_B(cB, cH, d):
    """
    Find all vertices in (Union_{u in H} N[u]) that are separated from B.
    Because S_1 = B U H is maximal (or near-maximal), this captures the entire
    horseshoe pocket Free(B) around H in milliseconds even for d = 7!
    """
    cands_list = [closed_neighborhood_coords(u) for u in cH]
    cands = np.vstack(cands_list)
    ids = np.unique(encode_z7(cands))
    c_uniq = decode_z7(ids, d)

    # Filter out any vertex adjacent to B (chunked for speed)
    free_mask = np.ones(len(c_uniq), dtype=bool)
    chunk = 512
    for i in range(0, len(cB), chunk):
        if not np.any(free_mask):
            break
        active_idx = np.where(free_mask)[0]
        adj = lee_adj_matrix(c_uniq[active_idx], cB[i:i + chunk])
        hit = np.any(adj, axis=1)
        free_mask[active_idx[hit]] = False
    return ids[free_mask], c_uniq[free_mask]


def greedy_mis_prefer_disjoint(free_ids, free_coords, h_set, rng):
    """
    Find a large independent set V subset Free(B) preferring vertices NOT in H
    (so H and V occupy opposite flanks of the horseshoe pocket).
    """
    n = len(free_ids)
    if n == 0:
        return np.array([], dtype=np.int64), np.zeros((0, free_coords.shape[1]), dtype=np.int8)
    adj = lee_adj_matrix(free_coords, free_coords)
    np.fill_diagonal(adj, False)
    deg = adj.sum(axis=1)

    in_h = np.array([int(v) in h_set for v in free_ids], dtype=bool)
    # Score: prefer not in H, then lower degree, with tiny random tie-break
    order = np.argsort(in_h.astype(float) * 1000.0 + deg + rng.uniform(0, 0.5, size=n))

    alive = np.ones(n, dtype=bool)
    chosen = []
    for idx in order:
        if alive[idx]:
            chosen.append(idx)
            alive[idx] = False
            alive[adj[idx]] = False
    chosen = np.array(chosen, dtype=np.int64)
    return free_ids[chosen], free_coords[chosen]


def optimize_horseshoe_realization(S1_ints, d, time_sec, seed=42):
    """
    Optimize a Saturn Bi-Flank Horseshoe Realization of (H_7, sep) in C_7^d
    starting from a verified independent set S1_ints.
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)
    S1_ids = np.array(sorted(set(S1_ints)), dtype=np.int64)
    cS1 = decode_z7(S1_ids, d)
    n1 = len(S1_ids)

    # Baseline single-set realization: B = S1, rest empty -> theta_w = n1
    best = {
        "theta_w": float(n1),
        "theta_root": float(n1 ** (1.0 / d)),
        "s2a_lb": float(n1 ** (1.0 / d)),
        "weights": [n1, 0, 0, 0, 0, 0, 0],
        "P": {name: ([] if name != "B" else S1_ids.tolist()) for name in LETTERS},
    }

    # Pocket sizes to test (small balanced pockets allow |V| == |H| and min(A,D) > H!)
    if d == 5:
        h_sizes = [2, 3, 4, 6, 8, 10, 12]
    elif d == 6:
        h_sizes = [2, 4, 6, 8, 10, 12, 16]
    else:
        h_sizes = [2, 4, 6, 8, 12, 16]

    trials = 0
    sdp_evals = 0
    while time.time() - t0 < time_sec:
        trials += 1
        h = int(rng.choice(h_sizes))
        if h >= n1:
            continue

        # Carve horseshoe pocket H subset S1 via localized vortex or meandering contour
        if rng.random() < 0.7:
            center = cS1[rng.integers(n1)]
            diff = np.abs(cS1.astype(np.int16) - center[None, :].astype(np.int16))
            l1 = np.minimum(diff, 7 - diff).sum(axis=1) + rng.uniform(0, 0.5, size=n1)
            h_idx = np.argpartition(l1, h)[:h]
        else:
            ks = rng.integers(-2, 3, size=(2, d))
            cs = rng.uniform(-1.0, 1.0, size=2)
            phis = rng.uniform(0, 2 * np.pi, size=2)
            psi = np.zeros(n1)
            for r in range(2):
                psi += cs[r] * np.cos((2 * np.pi / 7.0) * (cS1 @ ks[r]) + phis[r])
            h_idx = np.argpartition(psi, h)[:h]

        mask_B = np.ones(n1, dtype=bool)
        mask_B[h_idx] = False
        B_ids = S1_ids[mask_B]
        cB = cS1[mask_B]
        H_ids = S1_ids[h_idx]
        cH = cS1[h_idx]
        h_set = set(int(v) for v in H_ids)

        free_ids, free_coords = find_free_of_B(cB, cH, d)
        if len(free_ids) <= h:
            continue

        # Find opposite-flank V subset Free(B) (preferring |V| >= h and disjoint from H)
        V_ids, cV = greedy_mis_prefer_disjoint(free_ids, free_coords, h_set, rng)
        overlap_hv = len(set(int(v) for v in V_ids) & h_set)
        if len(V_ids) == 0 or overlap_hv == len(V_ids):
            continue

        # Sweep counter-propagating chiral automorphisms S2 = g(S1)
        n_auto = 60 if d <= 6 else 24
        best_local_score = -1.0
        best_local_cand = None

        for _ in range(n_auto):
            if time.time() - t0 >= time_sec:
                break
            perm = rng.permutation(d)
            sgn = rng.choice([1, 6], size=d)
            shift = rng.integers(0, 7, size=d)
            cS2 = (cS1[:, perm].astype(np.int16) * sgn[None, :] + shift[None, :]) % 7
            cS2 = cS2.astype(np.int8)

            adj_H = np.any(lee_adj_matrix(cS2, cH), axis=1)
            adj_V = np.any(lee_adj_matrix(cS2, cV), axis=1)

            mN = (~adj_H) & (~adj_V)
            mA = (~adj_H) & adj_V
            mD = adj_H & (~adj_V)

            wB = len(B_ids)
            wN = int(np.sum(mN))
            wA = int(np.sum(mA))
            wD = int(np.sum(mD))
            wH = len(H_ids)
            wV = len(V_ids)

            if wA == 0 or wD == 0:
                continue

            # Balanced 5-cycle score: theta_w(H_6) > max(B+H, N+A+D) requires BOTH A, D large and N+A+D near n1!
            score = (wN + wA + wD) * 2.0 + min(wA, wD) * 5.0 + min(wH, wV) * 3.0 + (wH * wD + wV * wA) / max(1, wB)
            if score > best_local_score:
                best_local_score = score
                best_local_cand = (cS2, mN, mA, mD, [wB, wN, wA, wD, 0, wH, wV])

        if best_local_cand is not None:
            cS2, mN, mA, mD, w = best_local_cand
            # Check if O = Free(B) \cap Free(N) is non-empty!
            cN = cS2[mN]
            if len(free_coords) > 0 and len(cN) > 0:
                adj_free_N = np.any(lee_adj_matrix(free_coords, cN), axis=1)
                o_cands_ids = free_ids[~adj_free_N]
                o_cands_c = free_coords[~adj_free_N]
                if len(o_cands_ids) > 0:
                    O_ids, _ = greedy_mis_prefer_disjoint(o_cands_ids, o_cands_c, set(), rng)
                    w[4] = len(O_ids)
                else:
                    O_ids = np.array([], dtype=np.int64)
            else:
                O_ids = np.array([], dtype=np.int64)

            th = theta_w_H7(w)
            sdp_evals += 1
            th_root = th ** (1.0 / d)
            if th_root > best["theta_root"] + 1e-12:
                lb = s2a_asymptotic_lb(w, d, steps=5)
                best = {
                    "theta_w": th,
                    "theta_root": th_root,
                    "s2a_lb": lb,
                    "weights": w,
                    "P": {
                        "B": B_ids.tolist(),
                        "N": encode_z7(cS2[mN]).tolist(),
                        "A": encode_z7(cS2[mA]).tolist(),
                        "D": encode_z7(cS2[mD]).tolist(),
                        "O": O_ids.tolist(),
                        "H": H_ids.tolist(),
                        "V": V_ids.tolist(),
                    },
                }

    best["trials"] = trials
    best["sdp_evals"] = sdp_evals
    best["elapsed_sec"] = round(time.time() - t0, 3)
    return best


def parse_trie7_5_from_lean(lean_path, def_name):
    """Read-only parser for `def <def_name> : Trie7 5 := ...` in TandonDataLower.lean."""
    with open(lean_path, "r") as f:
        for line in f:
            if line.startswith(f"def {def_name} : Trie7 5 :="):
                expr = line.split(":=", 1)[1].strip()
                break
        else:
            raise ValueError(f"{def_name} not found in {lean_path}")

    tokens = expr.replace("(", " ( ").replace(")", " ) ").split()
    pos = 0

    def parse(depth, prefix):
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            res = parse(depth, prefix)
            assert tokens[pos] == ")", f"Expected ) got {tokens[pos]}"
            pos += 1
            return res
        elif tok == ".empty":
            pos += 1
            return []
        elif tok == ".leaf":
            pos += 1
            val = 0
            for c in prefix:
                val = val * 7 + c
            return [val]
        elif tok == ".node":
            pos += 1
            out = []
            for digit in range(7):
                out.extend(parse(depth + 1, prefix + [digit]))
            return out
        else:
            raise ValueError(f"Unexpected token {tok}")

    return parse(0, [])


def main():
    t_all = time.time()
    out = {
        "probe": "S1B_saturn_horseshoe_H6_H7_realization",
        "benchmarks": {},
        "dimensions": {},
    }

    # 1. Exact baseR5 benchmark
    w_baseR5 = [359, 322, 19, 26, 0, 8, 8]
    th_baseR5 = theta_w_H7(w_baseR5)
    lb_baseR5 = s2a_asymptotic_lb(w_baseR5, 5, steps=6)
    out["benchmarks"]["baseR5"] = {
        "d": 5,
        "weights": w_baseR5,
        "theta_w": th_baseR5,
        "theta_root": th_baseR5 ** (1.0 / 5.0),
        "s2a_lb": lb_baseR5,
        "wave26_certified_lb": 3.258840066218353,
    }
    print(f"[BENCH] baseR5: theta_w={th_baseR5:.8f}, root^(1/5)={th_baseR5**(1/5):.8f}, s2a_lb={lb_baseR5:.8f}", flush=True)

    # Extract certified 367-crystal (tB5 U tPH5) read-only from TandonDataLower.lean
    lean_path = "/home/callard/shannon/ShannonC7/TandonDataLower.lean"
    tB5 = parse_trie7_5_from_lean(lean_path, "tB5")
    tPH5 = parse_trie7_5_from_lean(lean_path, "tPH5")
    crystal367 = sorted(set(tB5 + tPH5))
    print(f"[INFO] Parsed read-only tB5 ({len(tB5)}) U tPH5 ({len(tPH5)}) = {len(crystal367)}", flush=True)

    # Build exact verified 10-set in C_7^2 (Korobov w=(1,3)) and assert 0 edges
    c7_2_10_coords = np.array(
        [[int(math.floor(7.0 * t / 10.0 + 0.5)) % 7, int(math.floor(7.0 * 3.0 * t / 10.0 + 0.5)) % 7] for t in range(10)],
        dtype=np.int8,
    )
    adj2 = lee_adj_matrix(c7_2_10_coords, c7_2_10_coords)
    np.fill_diagonal(adj2, False)
    assert int(np.sum(adj2)) == 0, "C_7^2 10-set failed self-check!"
    c7_2_10 = encode_z7(c7_2_10_coords).tolist()
    crystal3670 = [a * (7 ** 5) + b for a in c7_2_10 for b in crystal367]

    # 2. Run realizations across d=5 (cold & 367-crystal), d=6 (North Hexagon), d=7 (cold & 3670)
    with open(os.path.join(OUT_DIR, "witness_d5.json")) as f: s5_cold = json.load(f)["vertices_int"]
    with open(os.path.join(OUT_DIR, "witness_d6.json")) as f: s6_hex = json.load(f)["vertices_int"]
    with open(os.path.join(OUT_DIR, "witness_d7.json")) as f: s7_cold = json.load(f)["vertices_int"]

    configs = [
        ("d5_saturn_cold", 5, s5_cold, 15.0),
        ("d5_crystal367", 5, crystal367, 30.0),
        ("d6_hexagon", 6, s6_hex, 30.0),
        ("d7_saturn_cold", 7, s7_cold, 20.0),
        ("d7_septagon_3670", 7, crystal3670, 35.0),
    ]

    for key, d, S1, t_cap in configs:
        print(f"[S1B] Optimizing {key} (|S1|={len(S1)}, time_cap={t_cap}s)...", flush=True)
        res = optimize_horseshoe_realization(S1, d, t_cap, seed=900 + d * 31 + len(key))
        ver = verify_realization_exact(res["P"], d)
        assert ver["verified"], f"S1B {key} verification FAILED: {ver}"

        summary = {
            "d": d,
            "seed_cardinality": len(S1),
            "seed_root": float(len(S1) ** (1.0 / d)),
            "weights": res["weights"],
            "theta_w": res["theta_w"],
            "theta_root": res["theta_root"],
            "s2a_lb": res["s2a_lb"],
            "beats_baseR5_theta_root": (res["theta_root"] > out["benchmarks"]["baseR5"]["theta_root"]),
            "beats_wave26_lb": (res["s2a_lb"] > 3.258840066218353),
            "trials": res["trials"],
            "sdp_evals": res["sdp_evals"],
            "elapsed_sec": res["elapsed_sec"],
            "verification": ver,
        }
        out["dimensions"][key] = summary
        print(
            f"[S1B DONE] {key}: w={res['weights']} theta_w={res['theta_w']:.6f} "
            f"root={res['theta_root']:.8f} s2a_lb={res['s2a_lb']:.8f} "
            f"verified={ver['verified']} (0 int edges, 0 sep errs)",
            flush=True,
        )

    out["total_wall_sec"] = round(time.time() - t_all, 3)
    out_path = os.path.join(OUT_DIR, "probeS1B_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[DONE] Wrote verified Probe S1B results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
