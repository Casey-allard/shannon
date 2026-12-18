#!/usr/bin/env python3
"""
Round 3 Tasks 1A & 1B Master RTX 4090 + Perron Driver:
  - Task 1A (TOP LB-2 Escalation): k=2 Paley(13) = Paley(13)^c x C_7^2 x Paley(13) (8,281v)
    Target |E| >= 139, rho > 10.620 => rho^{1/2} > 3.25884 (vs Lovasz UB 143.09).
    Runs BOTH uniform Gibbs Crystal Forge + multi-swap GPU + non-uniform Perron passes!
  - Task 1B(i): Single non-VT catalysts:
    * Soliton-Strip S_41 = C_7^2 \ (2x4) (41v, 11,767v, A=1.1049, ratio=1.1500)
    * H_40 (40v, 11,200v, A=1.0443) — EXPLICITLY exports BOTH max-|E| (>=126!) AND max-rho witnesses!
    * Andrasfai(5) (14v, 7-resonant, 1,372v) at k=1 & k=2 (9,604v!)
"""
import itertools
import json
import math
import struct
import subprocess
import time
from collections import deque
from pathlib import Path
import numpy as np

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
BIN_GIBBS = OUT / "r3_lb2_gibbs_gpu"
BIN_SWAP  = OUT / "lb2_catalytic_gpu"
W26 = 3.258840066218353

def complement(A):
    C = 1 - A; np.fill_diagonal(C, 0); return C

def graph_paley(p):
    qr = set((x * x) % p for x in range(1, p))
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr: A[i, j] = 1
    return A

def graph_c7():
    A = np.zeros((7, 7), dtype=np.int8)
    for i in range(7): A[i, (i+1)%7] = A[i, (i-1)%7] = 1
    return A

def graph_c7sq():
    pts = list(itertools.product(range(7), repeat=2))
    A = np.zeros((49, 49), dtype=np.int8)
    for i in range(49):
        for j in range(i + 1, 49):
            if all(min((pts[i][k]-pts[j][k])%7, (pts[j][k]-pts[i][k])%7) <= 1 for k in range(2)):
                A[i, j] = A[j, i] = 1
    return A

def graph_h40():
    pts = [p for p in itertools.product(range(7), repeat=2) if max(min(p[0],7-p[0]), min(p[1],7-p[1])) >= 2]
    A = np.zeros((40, 40), dtype=np.int8)
    for i in range(40):
        for j in range(i + 1, 40):
            if all(min((pts[i][k]-pts[j][k])%7, (pts[j][k]-pts[i][k])%7) <= 1 for k in range(2)):
                A[i, j] = A[j, i] = 1
    return A

def graph_s41():
    """Mind 4's Soliton-Strip S_41 = C_7^2 \ (2x4 rectangle {0,1} x {0,1,2,3})."""
    pts = [p for p in itertools.product(range(7), repeat=2) if not (p[0] in (0, 1) and p[1] in (0, 1, 2, 3))]
    assert len(pts) == 41
    A = np.zeros((41, 41), dtype=np.int8)
    for i in range(41):
        for j in range(i + 1, 41):
            if all(min((pts[i][k]-pts[j][k])%7, (pts[j][k]-pts[i][k])%7) <= 1 for k in range(2)):
                A[i, j] = A[j, i] = 1
    return A

def graph_andrasfai(k):
    """Andrasfai(k): circulant on Z_{3k-1} with step set {j : j == 1 (mod 3)}."""
    n = 3 * k - 1
    steps = [j for j in range(1, n) if j % 3 == 1]
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for s in steps:
            A[i, (i + s) % n] = 1
    assert np.all(A == A.T), "Not symmetric!"
    return A

def build_prod3_csr(A_L, A_M, A_R, path):
    """CSR of A_L x A_M x A_R, vid = (u * nM + m) * nR + v."""
    nL, nM, nR = A_L.shape[0], A_M.shape[0], A_R.shape[0]
    nv = nL * nM * nR
    cL = [np.flatnonzero(A_L[u] | (np.arange(nL) == u)).tolist() for u in range(nL)]
    cM = [np.flatnonzero(A_M[m] | (np.arange(nM) == m)).tolist() for m in range(nM)]
    cR = [np.flatnonzero(A_R[v] | (np.arange(nR) == v)).tolist() for v in range(nR)]
    row_ptr = [0]
    col_idx = []
    for u in range(nL):
        for m in range(nM):
            for v in range(nR):
                vid = (u * nM + m) * nR + v
                for u2 in cL[u]:
                    bu = u2 * nM
                    for m2 in cM[m]:
                        bum = (bu + m2) * nR
                        for v2 in cR[v]:
                            w = bum + v2
                            if w != vid:
                                col_idx.append(w)
                row_ptr.append(len(col_idx))
    with open(path, "wb") as f:
        f.write(struct.pack("<ii", nv, len(col_idx)))
        f.write(np.array(row_ptr, dtype=np.int32).tobytes())
        f.write(np.array(col_idx, dtype=np.int32).tobytes())
    return nv, len(col_idx)

def read_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 0)[0]
    off = 4; out = []
    for _ in range(n):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        out.append(list(struct.unpack_from(f"<{l}i", data, off))); off += 4 * l
    return out

def decode_M(ids, nL, nM, nR):
    M = np.zeros((nL, nR), dtype=np.int32)
    edges = []
    for vid in ids:
        um, v = divmod(vid, nR)
        u, m = divmod(um, nM)
        M[u, v] += 1
        edges.append((u, m, v))
    return M, edges

def verify_0edge_prod3(A_L, A_M, A_R, edges):
    for i in range(len(edges)):
        u1, m1, v1 = edges[i]
        for j in range(i + 1, len(edges)):
            u2, m2, v2 = edges[j]
            if (u1 == u2 or A_L[u1, u2]) and (m1 == m2 or A_M[m1, m2]) and (v1 == v2 or A_R[v1, v2]):
                return False
    return True

def spec_rad(M):
    return float(np.max(np.abs(np.linalg.eigvals(M.astype(np.float64)))))

def perron_lr(M):
    n = M.shape[0]
    r = np.ones(n)/n; l = np.ones(n)/n; Mp = M.astype(np.float64) + 1e-4*np.eye(n)
    for _ in range(200):
        r = Mp @ r; r /= (np.linalg.norm(r) + 1e-12)
        l = Mp.T @ l; l /= (np.linalg.norm(l) + 1e-12)
    return np.abs(l), np.abs(r)

def run_catalyst_full(name, A_H, k_step, start_M, cap_M, secs_gibbs=40.0, secs_swap=20.0, seed=9001):
    t0 = time.time()
    n = A_H.shape[0]
    A_Hc = complement(A_H)
    A_M = graph_c7() if k_step == 1 else graph_c7sq()
    nM = A_M.shape[0]
    gpath = OUT / f"r3_csr_{name}.bin"
    opath = OUT / f"r3_out_{name}.bin"
    bpath = OUT / f"r3_bias_{name}.bin"
    wpath = OUT / f"r3_w_{name}.bin"
    nv, nnz = build_prod3_csr(A_Hc, A_M, A_H, gpath)
    print(f"\n================ TASK 1A/1B: {name} (k={k_step}, |V(H)|={n}, NV={nv}, NNZ={nnz}) ================", flush=True)

    best_rho_rate = 0.0; best_rho_E = 0; best_rho_edges = []; best_rho_M = None
    best_card_E = 0; best_card_rate = 0.0; best_card_edges = []

    def harvest(sols, tag):
        nonlocal best_rho_rate, best_rho_E, best_rho_edges, best_rho_M, best_card_E, best_card_rate, best_card_edges
        top_r = 0.0; top_e = 0
        for s in sols:
            M, ed = decode_M(s, n, nM, n)
            rho = spec_rad(M)
            rate = rho ** (1.0 / k_step)
            if rate > top_r: top_r = rate
            if len(s) > top_e: top_e = len(s)
            if rate > best_rho_rate + 1e-9:
                assert verify_0edge_prod3(A_Hc, A_M, A_H, ed), f"CONFLICT in {name}!"
                best_rho_rate, best_rho_E, best_rho_edges, best_rho_M = rate, len(s), ed, M
            if len(s) > best_card_E or (len(s) == best_card_E and rate > best_card_rate):
                assert verify_0edge_prod3(A_Hc, A_M, A_H, ed), f"CONFLICT in {name}!"
                best_card_E, best_card_rate, best_card_edges = len(s), rate, ed
        print(f"  [{tag}] batch max|E|={top_e}, max_rate={top_r:.6f} | OVERALL best_rate={best_rho_rate:.6f} (|E|={best_rho_E}), max|E|={best_card_E} (rate={best_card_rate:.6f})", flush=True)

    # Pass 1: Uniform Fixed-Cardinality Gibbs Crystal Forge (melts past local barriers!)
    subprocess.run([str(BIN_GIBBS), str(gpath), "none", str(opath), "128", str(secs_gibbs),
                    str(start_M), str(cap_M), "1.0", "0.06", "0.0", str(seed)], check=True)
    harvest(read_pack(opath), "Gibbs-Unif")

    # Pass 2: Uniform Multi-Swap GPU
    subprocess.run([str(BIN_SWAP), str(gpath), "unif", str(opath), "128", str(secs_swap), str(seed + 1)], check=True)
    harvest(read_pack(opath), "Swap-Unif")

    # Pass 3 & 4: Iterative Perron-Reweighted Multi-Swap + Biased Gibbs (explicitly breaks flat VT symmetry!)
    rng = np.random.default_rng(seed + 100)
    for it in range(3):
        if it == 0:
            # Concentrated symmetry-breaking bias: neighborhood in H + noise
            wv = np.ones(n) + 2.0 * A_H[0] + 0.3 * rng.random(n)
            W_uv = np.outer(wv, wv)
        elif it == 1 and best_rho_M is not None:
            l, r = perron_lr(best_rho_M)
            if np.std(l) < 1e-3:
                # Degree-in-H inverse bias (emphasize low-deg states of S_41 / H_40!) or random exp
                degs = A_H.sum(axis=1).astype(np.float64)
                if np.std(degs) > 1e-3:
                    wv = np.exp(-0.5 * (degs - degs.mean()) / (degs.std() + 1e-6))
                else:
                    wv = np.exp(rng.normal(0.0, 0.9, size=n))
                W_uv = np.outer(wv, wv)
            else:
                W_uv = np.outer(l, r)
        else:
            # High-concentration subset (concentrate on ~n/2 states!)
            wv = np.where(rng.random(n) < 0.5, 4.0, 0.3)
            W_uv = np.outer(wv, wv)

        W_norm = W_uv / (np.max(W_uv) + 1e-12)
        W_int = np.maximum(1, np.round(600.0 * W_norm)).astype(np.int32)
        w_flat = np.repeat(W_int[:, None, :], nM, axis=1).reshape(nv).astype(np.int32)
        wpath.write_bytes(w_flat.tobytes())
        subprocess.run([str(BIN_SWAP), str(gpath), str(wpath), str(opath), "128", str(max(12.0, secs_swap * 0.7)), str(seed + 10 + it)], check=True)
        harvest(read_pack(opath), f"Swap-Perron-{it+1}")

        # Also run a short Biased Gibbs burst on Pass 1 for k=2 Paley(13) / S_41 / H_40!
        if it == 1:
            b_flat = np.repeat(W_norm[:, None, :], nM, axis=1).reshape(nv).astype(np.float32)
            bpath.write_bytes(b_flat.tobytes())
            subprocess.run([str(BIN_GIBBS), str(gpath), str(bpath), str(opath), "128", str(max(15.0, secs_gibbs * 0.5)),
                            str(max(start_M - 8, 10)), str(cap_M), "0.9", "0.06", "0.18", str(seed + 50)], check=True)
            harvest(read_pack(opath), "Gibbs-Perron")

    for p in (gpath, opath, bpath, wpath): p.unlink(missing_ok=True)

    # Export BOTH best-rho AND max-|E| witnesses cleanly (resolving Round 2 H_40 audit flag!)
    out = {
        "name": name, "k_step": k_step, "n_H": n, "nv": nv,
        "best_rho_rate": best_rho_rate, "best_rho_raw": best_rho_rate ** k_step,
        "best_rho_E": best_rho_E, "beats_w26": bool(best_rho_rate > W26),
        "max_card_E": best_card_E, "max_card_avg_deg": best_card_E / n,
        "max_card_rate": best_card_rate, "max_card_raw": best_card_rate ** k_step,
        "best_rho_edges": best_rho_edges,
        "max_card_edges": best_card_edges,
    }
    out_file = OUT / f"r3_lb2_{name}.json"
    out_file.write_text(json.dumps(out))
    print(f"==> FINAL {name}: best_rate={best_rho_rate:.6f} (rho={best_rho_rate**k_step:.6f}, |E|={best_rho_E}) | max|E|={best_card_E} (rate={best_card_rate:.6f}) -> {out_file.name} ({time.time()-t0:.1f}s)", flush=True)
    return out

if __name__ == "__main__":
    # Verify Mind 4's S_41 and Andrasfai(5) basic properties first
    S41 = graph_s41()
    H40 = graph_h40()
    P13 = graph_paley(13)
    AND5 = graph_andrasfai(5)
    print(f"Verified graphs: P13={P13.shape[0]}v (deg={P13.sum(axis=1)[0]}), S41={S41.shape[0]}v (deg={S41.sum(axis=1).min()}..{S41.sum(axis=1).max()}), H40={H40.shape[0]}v, And5={AND5.shape[0]}v (deg={AND5.sum(axis=1)[0]})", flush=True)

    # 1. Task 1A (TOP LB-2 Escalation): k=2 Paley(13) (8,281v, target |E|>=139, rho>10.620!)
    run_catalyst_full("k2_paley13", P13, k_step=2, start_M=126, cap_M=142, secs_gibbs=45.0, secs_swap=25.0, seed=9101)

    # 2. Task 1B(i): Non-VT Soliton-Strip S_41 (11,767v, A=1.1049)
    run_catalyst_full("k1_s41", S41, k_step=1, start_M=120, cap_M=145, secs_gibbs=35.0, secs_swap=20.0, seed=9201)

    # 3. Task 1B(i): Non-VT H_40 (11,200v) — explicitly exports BOTH max-|E| (>=126!) AND max-rho!
    run_catalyst_full("k1_h40", H40, k_step=1, start_M=118, cap_M=136, secs_gibbs=30.0, secs_swap=20.0, seed=9301)

    # 4. Task 1B(i) bonus: 7-resonant Andrasfai(5) at k=1 (1,372v) & k=2 (9,604v, Lovasz UB=154.10, target |E|>=149!)
    run_catalyst_full("k1_andrasfai5", AND5, k_step=1, start_M=40, cap_M=48, secs_gibbs=15.0, secs_swap=10.0, seed=9401)
    run_catalyst_full("k2_andrasfai5", AND5, k_step=2, start_M=134, cap_M=152, secs_gibbs=35.0, secs_swap=20.0, seed=9501)
