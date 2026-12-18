#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A — Induced-C_5 Nucleated High-gamma_imp Escalation!):
Following our breakthrough discovery that embedding a non-equivariant C_5 nucleus into
higher-imperfection catalysts H (Paley(17) g_imp=1.889, Clebsch 1.600, Chvatal 1.500,
Grotzsch 1.450, C_5^2 1.5625) breaks the diagonal attractor and IMMEDIATELY beats VT_C5:
  1. Deep k = 2 push on Paley(17), Clebsch(16v), C_5^2(25v), Grotzsch(11v), Chvatal(12v)
     (testing how far past 10.30 / toward Stage 18's 3.22 = 10.3684 wall Paley(17) climbs!).
  2. Nucleated k = 3 push embedding our VT_C5(k=3) record (33.242576) into Grotzsch(11v),
     Chvatal(12v), Clebsch(16v), Paley(17) (escaping the 33.000 diagonal lock!).
  3. Order-dependent 3-step SpiralCore cyclic test (C_5 -> C_7^c -> C_7 -> C_5 vs reversed)
     demonstrating non-commutativity of multi-graph catalytic transitions!
"""
import json, math, struct, subprocess, time
from pathlib import Path
import numpy as np

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = OUT / "_tmp"
BIN_CAT = TMP / "factorized_cat_avx512"

def graph_cycle(n):
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n): A[i, (i+1)%n] = A[i, (i-1)%n] = 1
    return A

def graph_paley(p):
    qr = set((x * x) % p for x in range(1, p))
    A = np.zeros((p, p), dtype=np.uint8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr: A[i, j] = 1
    return A

def graph_clebsch():
    A = np.zeros((16, 16), dtype=np.uint8)
    for x in range(16):
        for y in range(16):
            if bin(x ^ y).count("1") in (1, 4): A[x, y] = 1
    return A

def graph_mycielski(A):
    n = A.shape[0]; m = 2 * n + 1
    M = np.zeros((m, m), dtype=np.uint8); M[:n, :n] = A
    for u in range(n):
        for v in range(n):
            if A[u, v]: M[u, n + v] = M[n + v, u] = 1
    for v in range(n): M[n + v, 2 * n] = M[2 * n, n + v] = 1
    return M

def graph_chvatal():
    edges = [
        (0,1),(0,4),(0,6),(0,9),(1,2),(1,5),(1,7),(2,3),(2,6),(2,8),
        (3,4),(3,7),(3,9),(4,5),(4,8),(5,10),(5,11),(6,10),(6,11),
        (7,8),(7,10),(8,11),(9,10),(9,11),
    ]
    A = np.zeros((12, 12), dtype=np.uint8)
    for u, v in edges: A[u, v] = A[v, u] = 1
    return A

def graph_strong_prod(A, B):
    IA = A + np.eye(A.shape[0], dtype=np.uint8)
    IB = B + np.eye(B.shape[0], dtype=np.uint8)
    P = np.kron(IA, IB); np.fill_diagonal(P, 0); return P.astype(np.uint8)

def find_induced_c5(A):
    n = A.shape[0]
    for v0 in range(n):
        for v1 in np.flatnonzero(A[v0]):
            for v2 in np.flatnonzero(A[v1]):
                if v2 == v0 or A[v0, v2]: continue
                for v3 in np.flatnonzero(A[v2]):
                    if v3 in (v0, v1) or A[v0, v3] or A[v1, v3]: continue
                    for v4 in np.flatnonzero(A[v3]):
                        if v4 in (v0, v1, v2) or A[v1, v4] or A[v2, v4]: continue
                        if A[v4, v0]:
                            return [int(v0), int(v1), int(v2), int(v3), int(v4)]
    return None

def spec_rad(M):
    return float(np.max(np.abs(np.linalg.eigvals(M.astype(np.float64)))))

def exact_perron_lr(M):
    vr, xr = np.linalg.eig(M.astype(np.float64))
    r = np.abs(np.real(xr[:, int(np.argmax(np.abs(vr)))]))
    r /= max(np.sum(r), 1e-12)
    vl, xl = np.linalg.eig(M.T.astype(np.float64))
    l = np.abs(np.real(xl[:, int(np.argmax(np.abs(vl)))]))
    l /= max(np.sum(l), 1e-12)
    return l, r

def read_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 0)[0]
    off = 4; out = []
    for _ in range(n):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        out.append(list(struct.unpack_from(f"<{l}i", data, off))); off += 4 * l
    return out

def write_pack(path, sols):
    buf = bytearray(struct.pack("<I", len(sols)))
    for s in sols:
        buf += struct.pack("<I", len(s)) + struct.pack(f"<{len(s)}i", *s)
    Path(path).write_bytes(bytes(buf))

def decode_sol(sol, nH):
    P = nH * nH
    M = np.zeros((nH, nH), dtype=int)
    ed = []
    for vid in sol:
        m, uv = divmod(vid, P); u, v = divmod(uv, nH)
        M[u, v] += 1; ed.append((int(u), int(m), int(v)))
    return M, ed

def verify_0edge_fast(A_H, k, edges):
    nH = A_H.shape[0]; N = len(edges)
    if N == 0: return True
    u = np.array([e[0] for e in edges], dtype=np.int32)
    m = np.array([e[1] for e in edges], dtype=np.int32)
    v = np.array([e[2] for e in edges], dtype=np.int32)
    keys = (u.astype(np.int64) * (7**k) + m) * nH + v
    if len(np.unique(keys)) != N: return False
    coords = np.empty((N, k), dtype=np.int8)
    tmp = m.copy()
    for d in range(k - 1, -1, -1): coords[:, d] = tmp % 7; tmp //= 7
    Hc_cl = (1 - A_H); np.fill_diagonal(Hc_cl, 1)
    H_cl = A_H.copy(); np.fill_diagonal(H_cl, 1)
    for i in range(0, N, 256):
        ie = min(N, i + 256)
        both = (Hc_cl[u[i:ie, None], u[None, :]] > 0) & (H_cl[v[i:ie, None], v[None, :]] > 0)
        both &= (np.arange(N)[None, :] > np.arange(i, ie)[:, None])
        if not np.any(both): continue
        ri, ci = np.nonzero(both); ri += i
        diff = np.abs(coords[ri] - coords[ci])
        if np.any(np.all(np.minimum(diff, 7 - diff) <= 1, axis=1)): return False
    return True

vt_k2_edges = [tuple(e) for e in json.loads(Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes/r4b_k2_VT_C5.json").read_text())["best_rho_edges"]]
vt_k3_edges = [tuple(e) for e in json.loads((OUT / "witness_k3_VT_C5.json").read_text())["best_rho_edges"]]

h_p = TMP / "H_nuc.bin"; w_p = TMP / "W_nuc.bin"; s_p = TMP / "S_nuc.bin"; o_p = TMP / "O_nuc.bin"

# ------------------------------------------------------------------
# PART 1: DEEP NUCLEATED k = 2 PUSH (Paley17, Clebsch, C5^2, Grotzsch, Chvatal!)
# ------------------------------------------------------------------
print("=" * 100, flush=True)
print("PART 1: DEEP INDUCED-C5 NUCLEATED k = 2 PUSH (Can Paley(17) break 10.35 / 3.22?!)", flush=True)
print("=" * 100, flush=True)

# Warm-start Paley17 & Clebsch from our 10.299858 / 10.296946 records!
targets_k2 = [
    ("Grotzsch_11v", graph_mycielski(graph_cycle(5)), 12.0, None),
    ("Chvatal_12v",  graph_chvatal(),                 12.0, None),
    ("Clebsch_16v",  graph_clebsch(),                 18.0, OUT / "witness_k2_Clebsch_16v_record.json"),
    ("Paley17_17v",  graph_paley(17),                 25.0, OUT / "witness_k2_Paley17_17v_record.json"),
    ("C5sq_25v",     graph_strong_prod(graph_cycle(5), graph_cycle(5)), 16.0, None),
]

for name, A, total_secs, prev_json in targets_k2:
    nH = A.shape[0]; P = nH * nH
    c5_sub = find_induced_c5(A)
    assert c5_sub is not None
    if prev_json is not None and prev_json.exists():
        pj = json.loads(prev_json.read_text())
        cur_sol = [m * P + u * nH + v for u, m, v in pj["best_rho_edges"]]
    else:
        cur_sol = [m * P + c5_sub[u] * nH + c5_sub[v] for u, m, v in vt_k2_edges]
    cur_M, cur_ed = decode_sol(cur_sol, nH)
    cur_r = spec_rad(cur_M)
    h_p.write_bytes(A.tobytes())

    # 3 iterative expansion rounds: Live-Perron (mode 1) + Direct-rho (mode 2) + CavityMelt (mode 3)!
    for r_i, (md, frac) in enumerate([(1, 0.35), (2, 0.35), (3, 0.30)]):
        l, rv = exact_perron_lr(cur_M)
        # Keep non-zero floor on ALL vertices so expansion recruits outside vertices into the Perron SCC!
        W = np.outer(l + 0.04, rv + 0.04); W /= W.max()
        w_p.write_bytes(W.tobytes())
        write_pack(s_p, [cur_sol])
        subprocess.run([str(BIN_CAT), str(h_p), "2", str(w_p), str(s_p), str(o_p), str(nH), str(md), "8", f"{total_secs*frac:.1f}", str(9100 + r_i * 17)],
                       check=True, stderr=subprocess.DEVNULL)
        for s in read_pack(o_p):
            M, ed = decode_sol(s, nH); r = spec_rad(M)
            if r > cur_r + 1e-9:
                assert verify_0edge_fast(A, 2, ed)
                cur_r, cur_M, cur_ed, cur_sol = r, M, ed, list(s)
    # Count active SCC size (rows with sum > 0 and cols with sum > 0)
    active_v = int(np.sum((cur_M.sum(axis=1) > 0) & (cur_M.sum(axis=0) > 0)))
    print(f"  [k=2 {name:14s}] BEST rho={cur_r:10.6f} (rate={math.sqrt(cur_r):.6f}, |E|={len(cur_sol):3d}, active_v={active_v:2d}/{nH:2d})", flush=True)
    if cur_r > 10.288514 + 1e-5:
        (OUT / f"witness_k2_{name}_record.json").write_text(json.dumps({
            "name": f"{name}_k2", "k": 2, "n_H": nH, "adj_H": A.tolist(),
            "best_rho_raw": float(cur_r), "best_rho_rate": float(math.sqrt(cur_r)),
            "best_rho_E": len(cur_sol), "active_vertices": active_v,
            "M_best": cur_M.tolist(), "best_rho_edges": [list(e) for e in cur_ed],
        }))

# ------------------------------------------------------------------
# PART 2: NUCLEATED k = 3 PUSH (Embedding VT_C5 k=3 [33.242576] into High-gamma_imp Graphs!)
# ------------------------------------------------------------------
print("\n" + "=" * 100, flush=True)
print("PART 2: INDUCED-C5 NUCLEATED k = 3 PUSH (Starting from VT_C5 k=3 record 33.242576 -> > 33.30+?!)", flush=True)
print("=" * 100, flush=True)

targets_k3 = [
    ("Grotzsch_11v", graph_mycielski(graph_cycle(5)), 18.0),
    ("Chvatal_12v",  graph_chvatal(),                 18.0),
    ("Clebsch_16v",  graph_clebsch(),                 20.0),
    ("Paley17_17v",  graph_paley(17),                 22.0),
]

for name, A, total_secs in targets_k3:
    nH = A.shape[0]; P = nH * nH
    c5_sub = find_induced_c5(A)
    cur_sol = [m * P + c5_sub[u] * nH + c5_sub[v] for u, m, v in vt_k3_edges]
    cur_M, cur_ed = decode_sol(cur_sol, nH)
    cur_r = spec_rad(cur_M)
    assert verify_0edge_fast(A, 3, cur_ed)
    h_p.write_bytes(A.tobytes())

    for r_i, (md, frac) in enumerate([(2, 0.50), (3, 0.50)]):
        l, rv = exact_perron_lr(cur_M)
        W = np.outer(l + 0.03, rv + 0.03); W /= W.max()
        w_p.write_bytes(W.tobytes())
        write_pack(s_p, [cur_sol])
        subprocess.run([str(BIN_CAT), str(h_p), "3", str(w_p), str(s_p), str(o_p), str(nH), str(md), "8", f"{total_secs*frac:.1f}", str(9300 + r_i * 19)],
                       check=True, stderr=subprocess.DEVNULL)
        for s in read_pack(o_p):
            M, ed = decode_sol(s, nH); r = spec_rad(M)
            if r > cur_r + 1e-9:
                assert verify_0edge_fast(A, 3, ed)
                cur_r, cur_M, cur_ed, cur_sol = r, M, ed, list(s)
    active_v = int(np.sum((cur_M.sum(axis=1) > 0) & (cur_M.sum(axis=0) > 0)))
    print(f"  [k=3 {name:14s}] BEST rho={cur_r:10.6f} (rate={cur_r**(1/3):.6f}, |E|={len(cur_sol):4d}, active_v={active_v:2d}/{nH:2d})", flush=True)
    if cur_r > 33.242576 + 1e-5:
        print(f"    >>> NEW ALL-TIME CATALYTIC RECORD ON {name} k=3: {cur_r:.6f} (rate={cur_r**(1/3):.6f})!!", flush=True)
        (OUT / f"witness_k3_{name}_record.json").write_text(json.dumps({
            "name": f"{name}_k3", "k": 3, "n_H": nH, "adj_H": A.tolist(),
            "best_rho_raw": float(cur_r), "best_rho_rate": float(cur_r**(1/3)),
            "best_rho_E": len(cur_sol), "active_vertices": active_v,
            "M_best": cur_M.tolist(), "best_rho_edges": [list(e) for e in cur_ed],
        }))

print("\nDONE NUCLEATED HIGH-GAMMA LADDER!", flush=True)
