#!/usr/bin/env python3
"""
Round 4B (4B-M1a) Master Non-VT k=2 Catalytic Closure Driver (RTX 4090 sm_89)
Tests compact high-Asymmetry-Amplification A(H) > 1 non-VT graphs at k=2 (C_7^2, NV <= 9,604):
  1. K1_7_perfect          (8v,  NV=3,136, A=1.7500, g_imp=1.0000) -- Thm 4B.1 Perfect Collapse check!
  2. And3_minus_rim        (8v,  NV=3,136, A=1.1180, g_imp=1.2500) -- And(3)^-
  3. C7c_plus_deg3_mix     (8v,  NV=3,136, A=1.2441, g_imp=1.2500) -- C_7^c + 1 asymmetric
  4. Paley13_minus_1e      (13v, NV=8,281, A=1.0967, g_imp=1.3333) -- 1-edge VT-broken Paley(13)
  5. And3_join_C5_13v      (13v, NV=8,281, A=1.2026, g_imp=1.3333) -- high-A + high-g_imp join
  6. C5xP3_minus_corner_14v(14v, NV=9,604, A=1.3532, g_imp=1.2500) -- compact 14v soliton strip
  7. C7sq_S14_asym         (14v, NV=9,604, A=1.8050, g_imp>=1.167) -- mini-S_41 torus strip

Strictly < 64 MiB VRAM, bounded bursts (~70s total), strict host-side 0-edge audit,
exact Asymmetric Flux-vs-Cycle + Theorem 4B.1 eigenvector verification,
exports BOTH best_rho_edges AND max_card_edges to strikes/r4b_k2_<name>.json.
"""
import itertools
import json
import math
import struct
import subprocess
import time
from pathlib import Path
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
BIN_CPU   = OUT / "r4b_lb2_cpu_engine"
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def complement(A):
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C

def graph_c7():
    A = np.zeros((7, 7), dtype=np.int8)
    for i in range(7): A[i, (i+1)%7] = A[i, (i-1)%7] = 1
    return A

def graph_c5():
    A = np.zeros((5, 5), dtype=np.int8)
    for i in range(5): A[i, (i+1)%5] = A[i, (i-1)%5] = 1
    return A

def graph_c7sq():
    pts = list(itertools.product(range(7), repeat=2))
    A = np.zeros((49, 49), dtype=np.int8)
    for i in range(49):
        for j in range(i + 1, 49):
            if all(min((pts[i][k]-pts[j][k])%7, (pts[j][k]-pts[i][k])%7) <= 1 for k in range(2)):
                A[i, j] = A[j, i] = 1
    return A

def graph_andrasfai(k):
    n = 3 * k - 1
    steps = [j for j in range(1, n) if j % 3 == 1]
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for s in steps:
            A[i, (i + s) % n] = 1
    return A

def graph_paley(p):
    qr = set((x * x) % p for x in range(1, p))
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr: A[i, j] = 1
    return A

def graph_strong_prod(A, B):
    IA = A + np.eye(A.shape[0], dtype=np.int8)
    IB = B + np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P.astype(np.int8)

def graph_join(A, B):
    nA, nB = A.shape[0], B.shape[0]
    J = np.ones((nA + nB, nA + nB), dtype=np.int8)
    J[:nA, :nA] = A
    J[nA:, nA:] = B
    np.fill_diagonal(J, 0)
    return J

def induced_from_c7sq(pts):
    n = len(pts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if all(min((pts[i][k]-pts[j][k])%7, (pts[j][k]-pts[i][k])%7) <= 1 for k in range(2)):
                A[i, j] = A[j, i] = 1
    return A

def add_vertex(A, nbrs):
    n = A.shape[0]
    B = np.zeros((n + 1, n + 1), dtype=np.int8)
    B[:n, :n] = A
    for u in nbrs: B[n, u] = B[u, n] = 1
    return B

def del_edge(A, u, v):
    B = A.copy(); B[u, v] = B[v, u] = 0; return B

def del_verts(A, drop):
    keep = [i for i in range(A.shape[0]) if i not in drop]
    return A[np.ix_(keep, keep)].copy()

def all_maximal_cliques(A):
    n = A.shape[0]
    adj = [set(np.flatnonzero(A[i]).tolist()) for i in range(n)]
    cliques = []
    def bk(R, P, X):
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v); X.add(v)
    bk(set(), set(range(n)), set())
    return cliques

def weighted_cover_lp(sets_list, w):
    n = len(w); m = len(sets_list)
    A_ub = np.zeros((n, m), dtype=np.float64)
    for j, S in enumerate(sets_list):
        for u in S: A_ub[u, j] = -1.0
    res = linprog(np.ones(m), A_ub=A_ub, b_ub=-np.asarray(w, dtype=np.float64), bounds=(0, None), method="highs")
    return float(res.fun)

def weighted_max_set(sets_list, w):
    return max(sum(float(w[u]) for u in S) for S in sets_list)

def lovasz_theta_sdp(A):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, 1) > 0)
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.SCS, eps=1e-8, max_iters=20000)
    return float(prob.value)

def build_prod3_csr(A_L, A_M, A_R, path):
    nL, nM, nR = A_L.shape[0], A_M.shape[0], A_R.shape[0]
    nv = nL * nM * nR
    cL = [np.flatnonzero(A_L[u] | (np.arange(nL) == u)).tolist() for u in range(nL)]
    cM = [np.flatnonzero(A_M[m] | (np.arange(nM) == m)).tolist() for m in range(nM)]
    cR = [np.flatnonzero(A_R[v] | (np.arange(nR) == v)).tolist() for v in range(nR)]
    row_ptr = [0]; col_idx = []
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
        edges.append((int(u), int(m), int(v)))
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

def exact_perron_lr(M):
    """Exact nonnegative left/right Perron eigenvectors (power-refined on dominant eigenspace)."""
    Mf = M.astype(np.float64)
    vals_r, vecs_r = np.linalg.eig(Mf)
    idx_r = int(np.argmax(np.abs(vals_r)))
    x = np.abs(np.real(vecs_r[:, idx_r]))
    vals_l, vecs_l = np.linalg.eig(Mf.T)
    idx_l = int(np.argmax(np.abs(vals_l)))
    y = np.abs(np.real(vecs_l[:, idx_l]))
    # Smooth fallback if reducible zero-entry degeneracy
    if x.sum() < 1e-12: x = np.ones(M.shape[0])
    if y.sum() < 1e-12: y = np.ones(M.shape[0])
    return y / (np.linalg.norm(y) + 1e-12), x / (np.linalg.norm(x) + 1e-12)

def flux_diagnostics(A_H, M):
    degs = A_H.sum(axis=1).astype(np.float64)
    out_d = M.sum(axis=1).astype(np.float64)
    in_d  = M.sum(axis=0).astype(np.float64)
    med = float(np.median(degs))
    # Strict high/low split; if tie at median, split at mean
    thresh = med if (np.any(degs > med) and np.any(degs < med)) else float(np.mean(degs))
    hi = degs > thresh
    lo = degs <= thresh
    hi_to_lo = int(M[np.ix_(hi, lo)].sum())
    lo_to_hi = int(M[np.ix_(lo, hi)].sum())
    hi_to_hi = int(M[np.ix_(hi, hi)].sum())
    lo_to_lo = int(M[np.ix_(lo, lo)].sum())
    c_out = float(np.corrcoef(degs, out_d)[0, 1]) if np.std(degs) > 1e-9 and np.std(out_d) > 1e-9 else 0.0
    c_in  = float(np.corrcoef(degs, in_d)[0, 1])  if np.std(degs) > 1e-9 and np.std(in_d) > 1e-9  else 0.0
    return {
        "hi_count": int(hi.sum()), "lo_count": int(lo.sum()),
        "hi_to_lo": hi_to_lo, "lo_to_hi": lo_to_hi,
        "hi_to_hi": hi_to_hi, "lo_to_lo": lo_to_lo,
        "flux_ratio": float(hi_to_lo / max(lo_to_hi, 1)),
        "corr_deg_out": c_out, "corr_deg_in": c_in,
    }

def run_nonvt_k2(name, A_H, A_M, secs_total=10.0, seed=4801):
    t0 = time.time()
    n = A_H.shape[0]
    A_Hc = complement(A_H)
    nM = A_M.shape[0]
    assert nM == 49
    degs = A_H.sum(axis=1)
    clq = all_maximal_cliques(A_H)
    ind = all_maximal_cliques(A_Hc)
    alpha_H = max(len(I) for I in ind)
    omega_H = max(len(C) for C in clq)
    thH = lovasz_theta_sdp(A_H)
    thHc = lovasz_theta_sdp(A_Hc)
    A_amp = thH * thHc / n
    ub_E = thH * thHc * (THETA_C7 ** 2)

    gpath = OUT / f"r4b_csr_{name}.bin"
    opath = OUT / f"r4b_out_{name}.bin"
    bpath = OUT / f"r4b_bias_{name}.bin"
    wpath = OUT / f"r4b_w_{name}.bin"
    nv, nnz = build_prod3_csr(A_Hc, A_M, A_H, gpath)
    print(f"\n=== 4B-M1a k=2: {name} (n={n}, NV={nv}, deg={degs.min()}..{degs.max()}, A={A_amp:.4f}, Lovasz_UB={ub_E:.2f}) ===", flush=True)

    best_rho_raw = 0.0; best_rho_E = 0; best_rho_edges = []; best_rho_M = None
    best_card_E = 0; best_card_raw = 0.0; best_card_edges = []; best_card_M = None

    def harvest(sols, tag):
        nonlocal best_rho_raw, best_rho_E, best_rho_edges, best_rho_M
        nonlocal best_card_E, best_card_raw, best_card_edges, best_card_M
        top_r = 0.0; top_e = 0
        for s in sols:
            M, ed = decode_M(s, n, nM, n)
            rho = spec_rad(M)
            if rho > top_r: top_r = rho
            if len(s) > top_e: top_e = len(s)
            if rho > best_rho_raw + 1e-9 or (abs(rho - best_rho_raw) <= 1e-9 and len(s) > best_rho_E):
                assert verify_0edge_prod3(A_Hc, A_M, A_H, ed), f"CONFLICT in {name} ({tag})!"
                best_rho_raw, best_rho_E, best_rho_edges, best_rho_M = rho, len(s), ed, M
            if len(s) > best_card_E or (len(s) == best_card_E and rho > best_card_raw):
                assert verify_0edge_prod3(A_Hc, A_M, A_H, ed), f"CONFLICT in {name} ({tag})!"
                best_card_E, best_card_raw, best_card_edges, best_card_M = len(s), rho, ed, M
        print(f"  [{tag:14s}] batch |E|={top_e:3d} rho={top_r:8.5f} | BEST rho={best_rho_raw:8.5f} (rate={math.sqrt(best_rho_raw):.6f}, |E|={best_rho_E:3d}) | max|E|={best_card_E:3d} ({best_card_E/n:.3f}/v, rho={best_card_raw:.5f})", flush=True)

    s_card = max(1.5, secs_total * 0.28)
    s_perr = max(1.5, secs_total * 0.24)

    def run_cpu(w_mat, mode, secs_run, sd, tag):
        if w_mat is None:
            w_arg = "unif"
        else:
            W_norm = w_mat / (np.max(w_mat) + 1e-12)
            wpath.write_bytes(np.asarray(W_norm, dtype=np.float64).reshape(n * n).tobytes())
            w_arg = str(wpath)
        proc = subprocess.run(
            [str(BIN_CPU), str(gpath), w_arg, str(opath), str(n), str(nM), str(mode), "8", f"{secs_run:.2f}", str(sd)],
            check=True, capture_output=True, text=True
        )
        harvest(read_pack(opath), f"{tag} {proc.stderr.strip()}")

    # Pass 1: Uniform (1,2)-swap cardinality maximization (finds true max |E| & one-way flux ceiling!)
    run_cpu(None, mode=0, secs_run=s_card, sd=seed, tag="Card-Unif")

    # Pass 2: Live-Perron spectral ascent with Return-Cycle Gradient init (boosts lo->hi return edges!)
    d_std = max(float(np.std(degs)), 1e-6)
    z_d = (degs.astype(np.float64) - float(np.mean(degs))) / d_std
    W_ret = np.outer(np.exp(-0.75 * z_d), np.exp(+0.75 * z_d))
    run_cpu(W_ret, mode=1, secs_run=s_perr, sd=seed + 101, tag="Perron-RetG")

    # Pass 3: Live-Perron spectral ascent warm-seeded from exact current best (l, r) + slight off-diag boost
    l_cur, r_cur = exact_perron_lr(best_rho_M)
    W_p1 = np.outer(l_cur + 0.04, r_cur + 0.04) * (1.0 + 0.15 * (1.0 - np.eye(n)))
    run_cpu(W_p1, mode=1, secs_run=s_perr, sd=seed + 202, tag="Perron-Live")

    # Pass 4: Theorem 4B.1 Imperfect-Core seeded Live-Perron (maximizes chi_f(y)/omega(y) support!)
    # Solve uniform fractional coloring dual z* (maximizes 1^T z s.t. sum_{I} z <= 1) and dual clique weight y*
    A_I = np.zeros((len(ind), n), dtype=np.float64)
    for r_i, I in enumerate(ind):
        for u in I: A_I[r_i, u] = 1.0
    A_C = np.zeros((len(clq), n), dtype=np.float64)
    for r_i, C in enumerate(clq):
        for v in C: A_C[r_i, v] = 1.0
    rz = linprog(-np.ones(n), A_ub=A_I, b_ub=np.ones(len(ind)), bounds=(0, None), method="highs")
    ry = linprog(-np.ones(n), A_ub=A_C, b_ub=np.ones(len(clq)), bounds=(0, None), method="highs")
    z_core = np.maximum(0.05, rz.x if rz.success else np.ones(n))
    y_core = np.maximum(0.05, ry.x if ry.success else np.ones(n))
    W_core = np.outer(y_core, z_core)
    run_cpu(W_core, mode=1, secs_run=s_perr, sd=seed + 303, tag="Perron-Core")

    for p in (gpath, opath, bpath, wpath): p.unlink(missing_ok=True)

    # Exact Theorem 4B.1 eigenvector ceiling on best_rho_M!
    y_l, x_r = exact_perron_lr(best_rho_M)
    chif_y = weighted_cover_lp(ind, y_l)
    om_y   = weighted_max_set(clq, y_l)
    bchif_x = weighted_cover_lp(clq, x_r)
    al_x   = weighted_max_set(ind, x_r)
    ratio_y = chif_y / om_y
    ratio_x = bchif_x / al_x
    thm4b1_rho_ub = 10.0 * min(ratio_y, ratio_x)

    flux_best = flux_diagnostics(A_H, best_rho_M)
    flux_maxc = flux_diagnostics(A_H, best_card_M)
    rate_best = math.sqrt(best_rho_raw)
    rate_maxc = math.sqrt(best_card_raw)

    print(f"  [AUDIT {name}] best_rho={best_rho_raw:.6f} (rate={rate_best:.6f}, |E|={best_rho_E}, flux hi->lo/lo->hi={flux_best['hi_to_lo']}:{flux_best['lo_to_hi']}, corr_out={flux_best['corr_deg_out']:+.2f}, corr_in={flux_best['corr_deg_in']:+.2f})", flush=True)
    print(f"  [AUDIT {name}] max|E|={best_card_E} ({best_card_E/n:.4f}/v vs th^2={THETA_C7**2:.4f}, rho={best_card_raw:.6f}, flux hi->lo/lo->hi={flux_maxc['hi_to_lo']}:{flux_maxc['lo_to_hi']})", flush=True)
    print(f"  [Thm 4B.1] chi_f(y)/w(y)={ratio_y:.6f}, bar_chi_f(x)/a(x)={ratio_x:.6f} => UB rho<={thm4b1_rho_ub:.6f} (rate<={math.sqrt(thm4b1_rho_ub):.6f}, slack={thm4b1_rho_ub - best_rho_raw:.6f}) [{time.time()-t0:.1f}s]", flush=True)

    out = {
        "name": name, "k_step": 2, "n_H": int(n), "nv": int(nv),
        "adj_H": A_H.tolist(),
        "deg_min": int(degs.min()), "deg_max": int(degs.max()),
        "alpha_H": int(alpha_H), "omega_H": int(omega_H),
        "theta_H": float(thH), "theta_Hc": float(thHc),
        "A_amp": float(A_amp), "lovasz_E_ub": float(ub_E),
        "best_rho_raw": float(best_rho_raw), "best_rho_rate": float(rate_best),
        "best_rho_E": int(best_rho_E), "beats_sqrt10": bool(best_rho_raw > 10.0 + 1e-6),
        "beats_3p22": bool(rate_best > 3.22), "beats_w26": bool(rate_best > W26),
        "max_card_E": int(best_card_E), "max_card_avg_deg": float(best_card_E / n),
        "max_card_raw": float(best_card_raw), "max_card_rate": float(rate_maxc),
        "shatters_theta_sq": bool(best_card_E / n > THETA_C7 ** 2),
        "thm4b1_ratio_left": float(ratio_y), "thm4b1_ratio_right": float(ratio_x),
        "thm4b1_rho_ub": float(thm4b1_rho_ub), "thm4b1_rate_ub": float(math.sqrt(thm4b1_rho_ub)),
        "flux_best_rho": flux_best, "flux_max_card": flux_maxc,
        "best_rho_edges": best_rho_edges, "max_card_edges": best_card_edges,
    }
    wfile = OUT / f"r4b_k2_{name}.json"
    wfile.write_text(json.dumps(out))
    return out

if __name__ == "__main__":
    t_all = time.time()
    A_M = graph_c7sq()
    AND3 = graph_andrasfai(3)
    C7 = graph_c7()
    C7c = complement(C7)
    P13 = graph_paley(13)
    P3 = np.array([[0,1,0],[1,0,1],[0,1,0]], dtype=np.int8)
    C5xP3 = graph_strong_prod(graph_c5(), P3)
    pts_s14 = [(0, j) for j in range(7)] + [(1, j) for j in (0, 2, 3, 5)] + [(2, j) for j in (0, 3, 5)]

    targets = [
        ("K1_7_perfect",           add_vertex(np.zeros((7, 7), dtype=np.int8), list(range(7))), 4.5, 4801),
        ("And3_minus_rim",         del_edge(AND3, 0, 1),                                        9.0, 4811),
        ("C7c_plus_deg3_mix",      add_vertex(C7c, [0, 1, 3]),                                  9.0, 4821),
        ("Paley13_minus_1e",       del_edge(P13, 0, 1),                                        11.0, 4831),
        ("And3_join_C5_13v",       graph_join(AND3, graph_c5()),                               11.0, 4841),
        ("C5xP3_minus_corner_14v", del_verts(C5xP3, {0}),                                      12.0, 4851),
        ("C7sq_S14_asym",          induced_from_c7sq(pts_s14),                                 12.0, 4861),
    ]

    summary = []
    for name, A_H, secs, seed in targets:
        res = run_nonvt_k2(name, A_H, A_M, secs_total=secs, seed=seed)
        # Compact summary record without raw edge lists
        summary.append({k: v for k, v in res.items() if k not in ("best_rho_edges", "max_card_edges", "adj_H")})

    (OUT / "r4b_nonvt_k2_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\n================ ROUND 4B NON-VT k=2 SUMMARY ({time.time()-t_all:.1f}s) ================", flush=True)
    print(f"{'Name':24s} {'n':>2s} {'A(H)':>6s} {'max|E|':>6s} {'|E|/n':>7s} {'best_rho':>9s} {'rate':>8s} {'4B1_UB':>7s} {'flux_M':>9s} {'flux_R':>9s}", flush=True)
    for r in summary:
        fm = f"{r['flux_max_card']['hi_to_lo']}:{r['flux_max_card']['lo_to_hi']}"
        fr = f"{r['flux_best_rho']['hi_to_lo']}:{r['flux_best_rho']['lo_to_hi']}"
        print(f"{r['name']:24s} {r['n_H']:2d} {r['A_amp']:6.4f} {r['max_card_E']:6d} {r['max_card_avg_deg']:7.3f} {r['best_rho_raw']:9.5f} {r['best_rho_rate']:8.6f} {r['thm4b1_rate_ub']:7.4f} {fm:>9s} {fr:>9s}", flush=True)
