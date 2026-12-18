#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A):
  1. Test factorized AVX-512 Engine v2 (modes 0, 1, 2, 3) across ALL high-gamma_imp (>= 1.25)
     catalysts at k = 2 AND top winners at k = 3!
     Catalysts:
       - C_5 (k=2 check, k=3 DEEP strike with Col03-Fiber-Feedback + exact 5x33 seeds!)
       - And(4) (11v, g_imp = 1.375)
       - Grotzsch M(C_5) (11v, g_imp = 1.450)
       - Chvatal (12v, g_imp = 1.500)
       - Paley(13) (13v, g_imp = 1.444)
       - Clebsch (16v, g_imp = 1.600)
       - Paley(17) (17v, g_imp = 1.889!) at k = 2 AND k = 3!
       - C_5^2 (25v, g_imp = 1.5625) at k = 2!
       - SpiralCore-inspired 3-step cyclic non-associative automaton (C_5 -> Grotzsch -> Clebsch?
         or asymmetric Fano-induced 14v/15v non-Cayley graph!)
  2. Export exact 0-conflict witness JSONs for every new record!
"""
import itertools
import json
import math
import re
import struct
import subprocess
import time
from pathlib import Path
import numpy as np

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = OUT / "_tmp"
BIN = TMP / "factorized_cat_avx512"
FIBER_BIN = TMP / "fiber_mis_avx512"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def graph_cycle(n):
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n): A[i, (i+1)%n] = A[i, (i-1)%n] = 1
    return A

def complement(A):
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C.astype(np.uint8)

def graph_paley(p):
    qr = set((x * x) % p for x in range(1, p))
    A = np.zeros((p, p), dtype=np.uint8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr: A[i, j] = 1
    return A

def graph_andrasfai(k):
    n = 3 * k - 1
    steps = [j for j in range(1, n) if j % 3 == 1]
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n):
        for s in steps: A[i, (i + s) % n] = 1
    return A

def graph_mycielski(A):
    n = A.shape[0]; m = 2 * n + 1
    M = np.zeros((m, m), dtype=np.uint8)
    M[:n, :n] = A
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

def graph_clebsch():
    A = np.zeros((16, 16), dtype=np.uint8)
    for x in range(16):
        for y in range(16):
            if bin(x ^ y).count("1") in (1, 4): A[x, y] = 1
    return A

def graph_strong_prod(A, B):
    IA = A + np.eye(A.shape[0], dtype=np.uint8)
    IB = B + np.eye(B.shape[0], dtype=np.uint8)
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P.astype(np.uint8)

def graph_kneser(n, k):
    verts = list(itertools.combinations(range(n), k))
    m = len(verts)
    A = np.zeros((m, m), dtype=np.uint8)
    for i in range(m):
        si = set(verts[i])
        for j in range(i + 1, m):
            if si.isdisjoint(verts[j]): A[i, j] = A[j, i] = 1
    return A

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
        m, uv = divmod(vid, P)
        u, v = divmod(uv, nH)
        M[u, v] += 1
        ed.append((int(u), int(m), int(v)))
    return M, ed

def verify_0edge(A_H, k, edges):
    nH = A_H.shape[0]
    seen = set()
    coords = []
    for u, m, v in edges:
        assert 0 <= u < nH and 0 <= v < nH and 0 <= m < 7**k
        assert (u, m, v) not in seen
        seen.add((u, m, v))
        c = []; tmp = m
        for _ in range(k): c.append(tmp % 7); tmp //= 7
        coords.append((u, tuple(c), v))
    N = len(coords)
    for i in range(N):
        u1, c1, v1 = coords[i]
        for j in range(i + 1, N):
            u2, c2, v2 = coords[j]
            if (u1 == u2 or A_H[u1, u2] == 0) and (v1 == v2 or A_H[v1, v2] == 1):
                adj_m = True
                for d in range(k):
                    diff = abs(c1[d] - c2[d])
                    if 2 <= diff <= 5: adj_m = False; break
                if adj_m: return False
    return True

def parse_lean_trie(def_name):
    txt = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    m = re.search(rf"def\s+{def_name}\s*:\s*Trie7\s+\d+\s*:=", txt)
    rest = txt[m.end():]
    end_m = re.search(r"\n(?:def |theorem |private |/--)", rest)
    body = rest[:end_m.start()] if end_m else rest
    for i in range(7):
        sn = f"ps367Slice{i}"
        if sn in body and def_name != sn:
            ms = re.search(rf"def\s+{sn}\s*:\s*Trie7\s+4\s*:=", txt)
            rs = txt[ms.end():]
            es = re.search(r"\n(?:def |theorem |private |/--)", rs)
            body = body.replace(sn, "(" + (rs[:es.start()] if es else rs) + ")")
    tokens = re.findall(r"\.node|\.leaf|\.empty|\(|\)", body)
    pos = [0]
    def p():
        while pos[0] < len(tokens) and tokens[pos[0]] == "(":
            pos[0] += 1; res = p(); assert tokens[pos[0]] == ")"; pos[0] += 1; return res
        tok = tokens[pos[0]]; pos[0] += 1
        if tok == ".empty": return []
        if tok == ".leaf": return [()]
        if tok == ".node":
            pts = []
            for d in range(7):
                for t in p(): pts.append((d,) + t)
            return pts
    return p()

def pts_to_ids(pts):
    out = []
    for t in pts:
        v = 0
        for c in t: v = v * 7 + c
        out.append(v)
    return out

# ------------------------------------------------------------------
# PART 1: HIGH-GAMMA_IMP (>= 1.25) NON-EQUIVARIANT STRIKES AT k = 2!
# ------------------------------------------------------------------
print("=" * 100, flush=True)
print("PART 1: HIGH-GAMMA_IMP (>= 1.25) NON-EQUIVARIANT LIVE-PERRON STRIKES AT k = 2 (C_7^2, alpha=10)", flush=True)
print("=" * 100, flush=True)

h_path = TMP / "H.bin"
w_path = TMP / "W.bin"
s_path = TMP / "S.bin"
o_path = TMP / "O.bin"

high_gamma_k2 = [
    ("C5",           graph_cycle(5),                5.0),
    ("Petersen_10v", graph_kneser(5, 2),            6.0),
    ("And4_11v",     graph_andrasfai(4),            7.0),
    ("Grotzsch_11v", graph_mycielski(graph_cycle(5)), 7.0),
    ("Chvatal_12v",  graph_chvatal(),               8.0),
    ("Paley13_13v",  graph_paley(13),               8.0),
    ("Clebsch_16v",  graph_clebsch(),              10.0),
    ("Paley17_17v",  graph_paley(17),              12.0),
    ("C5sq_25v",     graph_strong_prod(graph_cycle(5), graph_cycle(5)), 12.0),
]

k2_summary = []
for name, A, secs in high_gamma_k2:
    nH = A.shape[0]
    h_path.write_bytes(A.tobytes())
    # Pass 1: Fast Live-Perron (mode 1) from uniform + perturbed weights
    subprocess.run([str(BIN), str(h_path), "2", "unif", "none", str(o_path), str(nH), "1", "8", f"{secs*0.6:.1f}", "2101"],
                   check=True, stderr=subprocess.DEVNULL)
    sols = read_pack(o_path)
    best_r = 0.0; best_e = 0; best_M = None; best_ed = None; best_s = None; max_c = 0
    for s in sols:
        M, ed = decode_sol(s, nH)
        r = spec_rad(M)
        if len(s) > max_c: max_c = len(s)
        if r > best_r + 1e-9 or (abs(r - best_r) <= 1e-9 and len(s) > best_e):
            best_r, best_e, best_M, best_ed, best_s = r, len(s), M, ed, s
    # Pass 2: Focused Perron polish (mode 1 with exact Perron l*r^T weight + mode 2 direct-rho if nH <= 17!)
    l, rv = exact_perron_lr(best_M)
    W = np.outer(l + 0.02, rv + 0.02); W /= W.max()
    w_path.write_bytes(W.astype(np.float64).tobytes())
    write_pack(s_path, [best_s])
    p2_mode = 2 if nH <= 17 else 1
    subprocess.run([str(BIN), str(h_path), "2", str(w_path), str(s_path), str(o_path), str(nH), str(p2_mode), "8", f"{secs*0.4:.1f}", "2102"],
                   check=True, stderr=subprocess.DEVNULL)
    for s in read_pack(o_path):
        M, ed = decode_sol(s, nH)
        r = spec_rad(M)
        if len(s) > max_c: max_c = len(s)
        if r > best_r + 1e-9 or (abs(r - best_r) <= 1e-9 and len(s) > best_e):
            best_r, best_e, best_M, best_ed, best_s = r, len(s), M, ed, s
    assert verify_0edge(A, 2, best_ed), f"CONFLICT in {name} k=2!"
    rt = math.sqrt(best_r)
    print(f"  {name:14s} (n={nH:2d}, NV={nH*nH*49:5d}): best_rho={best_r:9.5f} (rate={rt:.6f}, |E|={best_e:3d}, max|E|={max_c:3d})", flush=True)
    k2_summary.append({"name": name, "n": nH, "k": 2, "best_rho": best_r, "rate": rt, "E": best_e, "max_E": max_c})
    if best_r > 10.288514 + 1e-5:
        print(f"    >>> NEW k=2 CATALYTIC RECORD ON {name}: {best_r:.6f} ({rt:.6f}) > VT_C5 10.288514!", flush=True)
        (OUT / f"witness_k2_{name}.json").write_text(json.dumps({
            "name": f"{name}_k2", "k": 2, "n_H": nH, "adj_H": A.tolist(),
            "best_rho_raw": best_r, "best_rho_rate": rt, "best_rho_E": best_e,
            "M_best": best_M.tolist(), "best_rho_edges": [list(e) for e in best_ed],
        }))

# ------------------------------------------------------------------
# PART 2: DEEP k = 3 ESCALATION (VT_C5 WITH COL03-FIBER-FEEDBACK + Paley17 / Clebsch / Chvatal / Grotzsch!)
# ------------------------------------------------------------------
print("\n" + "=" * 100, flush=True)
print("PART 2: DEEP k = 3 STRIKES — VT_C5 (Col03-Fiber-Feedback + 5x33 + Spatial Melt) & High-gamma_imp!", flush=True)
print("=" * 100, flush=True)

C5 = graph_cycle(5)
h_path.write_bytes(C5.tobytes())

# Build Col03-Fiber-Feedback seed for VT_C5 k=3 using Lean's exact 73-IS of C_5 x C_7^3!
lean_73 = [
    (0, 0, 1, 3), (0, 1, 4, 3), (0, 1, 6, 4), (0, 3, 4, 2), (0, 3, 6, 3),
    (0, 4, 3, 4), (0, 5, 5, 4), (0, 6, 0, 0), (0, 6, 2, 1), (1, 0, 4, 0),
    (1, 1, 1, 0), (1, 1, 6, 1), (1, 2, 2, 2), (1, 2, 3, 0), (1, 3, 0, 1),
    (1, 3, 1, 4), (1, 3, 5, 0), (1, 4, 2, 1), (1, 5, 1, 3), (1, 5, 4, 1),
    (1, 5, 6, 2), (1, 6, 3, 3), (2, 0, 1, 3), (2, 0, 6, 3), (2, 1, 4, 2),
    (2, 2, 6, 3), (2, 3, 4, 2), (2, 4, 3, 4), (2, 5, 5, 4), (2, 6, 0, 0),
    (2, 6, 2, 1), (3, 0, 3, 4), (3, 0, 5, 0), (3, 1, 0, 0), (3, 1, 2, 1),
    (3, 2, 1, 3), (3, 2, 3, 4), (3, 2, 5, 0), (3, 3, 0, 0), (3, 4, 1, 3),
    (3, 4, 6, 2), (3, 5, 4, 2), (4, 0, 4, 2), (4, 1, 6, 2), (4, 2, 4, 2),
    (4, 3, 2, 1), (4, 4, 5, 4), (4, 5, 0, 0), (4, 5, 2, 1), (4, 5, 3, 4),
    (4, 6, 1, 3), (4, 6, 6, 2), (5, 0, 0, 0), (5, 0, 2, 1), (5, 1, 1, 3),
    (5, 1, 3, 4), (5, 1, 5, 4), (5, 2, 0, 0), (5, 3, 1, 3), (5, 3, 3, 4),
    (5, 3, 6, 2), (5, 4, 4, 2), (5, 6, 5, 4), (6, 1, 4, 1), (6, 1, 6, 2),
    (6, 2, 2, 1), (6, 3, 5, 0), (6, 4, 0, 0), (6, 4, 2, 1), (6, 5, 1, 3),
    (6, 6, 3, 4), (6, 6, 4, 1), (6, 6, 6, 2),
]
# Map C_5 -> C_5^c via u -> (2*u) % 5, place one copy on col 0 and a shifted copy on col 3!
seed_col03_k3 = []
for a, b, c, u in lean_73:
    u_hc = (2 * u) % 5
    m0 = a * 49 + b * 7 + c
    seed_col03_k3.append(m0 * 25 + (u_hc * 5 + 0))
    m3 = ((a + 2) % 7) * 49 + ((b + 3) % 7) * 7 + ((c + 1) % 7)
    seed_col03_k3.append(m3 * 25 + (u_hc * 5 + 3))
_, ed_check = decode_sol(seed_col03_k3, 5)
assert verify_0edge(C5, 3, ed_check), "Col03 fiber seed conflict!"
print(f"Verified Col03-Fiber-Feedback k=3 seed: |E|={len(seed_col03_k3)} (2 x 73 = 146 on cols {{0,3}})!", flush=True)

# Also load previous best VT_C5 k=3 (33.239671) and exact 5x33 diagonal seed!
prev_k3 = json.loads((OUT / "witness_k3_VT_C5.json").read_text())
best_r3 = prev_k3["best_rho_raw"]
best_e3 = prev_k3["best_rho_E"]
best_M3 = np.array(prev_k3["M_best"], dtype=int)
best_ed3 = [tuple(e) for e in prev_k3["best_rho_edges"]]
best_s3 = [m * 25 + u * 5 + v for u, m, v in best_ed3]
max_c3 = prev_k3["max_card_E"]
max_c3_r = prev_k3["max_card_rho"]
max_c3_ed = [tuple(e) for e in prev_k3["max_card_edges"]]

c7_3_33 = pts_to_ids(parse_lean_trie("c7Pow3Trie"))
assert len(c7_3_33) == 33
seed_diag3 = [(((m // 49 + u) % 7) * 49 + (((m // 7) % 7 + 2*u) % 7) * 7 + ((m % 7 + 3*u) % 7)) * 25 + u * 5 + u
              for u in range(5) for m in c7_3_33]

# Load exact VT_C5 k=2 optimal Perron outer product for asymmetric gentle seeding!
r4b_c5 = json.loads(Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes/r4b_k2_VT_C5.json").read_text())
M_c5_k2 = np.zeros((5, 5), dtype=float)
for u, m, v in r4b_c5["best_rho_edges"]: M_c5_k2[u, v] += 1.0
lk2, rk2 = exact_perron_lr(M_c5_k2)
W_asym = np.outer(lk2 + 0.04, rk2 + 0.04); W_asym /= W_asym.max()

def harvest_k3(sols, tag):
    global best_r3, best_e3, best_M3, best_ed3, best_s3, max_c3, max_c3_r, max_c3_ed
    tr = 0.0; te = 0
    for s in sols:
        M, ed = decode_sol(s, 5)
        r = spec_rad(M)
        if r > tr: tr = r
        if len(s) > te: te = len(s)
        if r > best_r3 + 1e-9 or (abs(r - best_r3) <= 1e-9 and len(s) > best_e3):
            assert verify_0edge(C5, 3, ed)
            best_r3, best_e3, best_M3, best_ed3, best_s3 = r, len(s), M, ed, list(s)
        if len(s) > max_c3 or (len(s) == max_c3 and r > max_c3_r):
            assert verify_0edge(C5, 3, ed)
            max_c3, max_c3_r, max_c3_ed = len(s), r, ed
    print(f"  [VT_C5 k=3 {tag:14s}] batch |E|={te:3d} rho={tr:9.5f} (rt={tr**(1/3):.6f}) | "
          f"BEST rho={best_r3:9.5f} (rt={best_r3**(1/3):.6f}, |E|={best_e3}, max|E|={max_c3})", flush=True)

# 5 diverse v2 passes on VT_C5 k=3 (~50s total!):
# 1. Mode 1 (fast Live-Perron!) from Col03-Fiber-Feedback seed + W_asym!
write_pack(s_path, [seed_col03_k3, best_s3])
w_path.write_bytes(W_asym.astype(np.float64).tobytes())
subprocess.run([str(BIN), str(h_path), "3", str(w_path), str(s_path), str(o_path), "5", "1", "8", "10.0", "3201"], check=True)
harvest_k3(read_pack(o_path), "Col03-FastLP")

# 2. Mode 1 (fast Live-Perron!) COLD with W_asym (matching Stage 18's symmetry breaking!)
subprocess.run([str(BIN), str(h_path), "3", str(w_path), "none", str(o_path), "5", "1", "8", "10.0", "3202"], check=True)
harvest_k3(read_pack(o_path), "Cold-FastLP")

# 3. Mode 0 (FIXED random plateau max-card!) from best_s3 + seed_diag3 + seed_col03_k3!
write_pack(s_path, [best_s3, seed_diag3, seed_col03_k3])
subprocess.run([str(BIN), str(h_path), "3", "unif", str(s_path), str(o_path), "5", "0", "8", "10.0", "3203"], check=True)
harvest_k3(read_pack(o_path), "FixedMaxCard")

# 4. Mode 3 (Spatial-Cavity Fluid Melt!) from best_s3 + seed_col03_k3!
l3, r3 = exact_perron_lr(best_M3)
W3 = np.outer(l3 + 0.02, r3 + 0.02); W3 /= W3.max()
w_path.write_bytes(W3.astype(np.float64).tobytes())
write_pack(s_path, [best_s3, seed_col03_k3, seed_diag3])
subprocess.run([str(BIN), str(h_path), "3", str(w_path), str(s_path), str(o_path), "5", "3", "8", "12.0", "3204"], check=True)
harvest_k3(read_pack(o_path), "CavityMelt")

# 5. Mode 2 (Direct-rho Polish!) from best_s3!
l3, r3 = exact_perron_lr(best_M3)
W3 = np.outer(l3 + 0.015, r3 + 0.015); W3 /= W3.max()
w_path.write_bytes(W3.astype(np.float64).tobytes())
write_pack(s_path, [best_s3])
subprocess.run([str(BIN), str(h_path), "3", str(w_path), str(s_path), str(o_path), "5", "2", "8", "10.0", "3205"], check=True)
harvest_k3(read_pack(o_path), "DirectPolish")

print(f"\n>>> UPDATED VT_C5 k=3 CHAMPION: rho={best_r3:.6f} (rate={best_r3**(1/3):.6f}, lift={(best_r3/33-1)*100:+.3f}%, |E|={best_e3}), max|E|={max_c3}", flush=True)
print(f"M3_best:\n{best_M3}", flush=True)
print(f"row_sums={best_M3.sum(axis=1).tolist()}, col_sums={best_M3.sum(axis=0).tolist()}", flush=True)

(OUT / "witness_k3_VT_C5.json").write_text(json.dumps({
    "name": "VT_C5_k3", "k": 3, "n_H": 5, "nv": 8575, "adj_H": C5.tolist(),
    "best_rho_raw": float(best_r3), "best_rho_rate": float(best_r3 ** (1.0 / 3.0)),
    "lift_over_33_pct": float((best_r3 / 33.0 - 1.0) * 100.0),
    "best_rho_E": int(best_e3), "M_best": best_M3.tolist(),
    "max_card_E": int(max_c3), "max_card_rho": float(max_c3_r),
    "best_rho_edges": [list(e) for e in best_ed3],
    "max_card_edges": [list(e) for e in max_c3_ed],
}))

# Also strike top 3 high-gamma_imp catalysts at k = 3: Grotzsch(11v), Chvatal(12v), Paley17(17v)!
print("\n=== High-gamma_imp Catalysts at k = 3 (C_7^3, alpha=33) ===", flush=True)
for name, A, secs in [
    ("Grotzsch_11v", graph_mycielski(graph_cycle(5)), 10.0),
    ("Chvatal_12v",  graph_chvatal(),                 10.0),
    ("Clebsch_16v",  graph_clebsch(),                 12.0),
    ("Paley17_17v",  graph_paley(17),                 14.0),
]:
    nH = A.shape[0]
    h_path.write_bytes(A.tobytes())
    # Warm-start diagonal 33-IS + cold threads!
    P = nH * nH
    sd = [(((m // 49 + u) % 7) * 49 + (((m // 7) % 7 + 2*u) % 7) * 7 + ((m % 7 + 3*u) % 7)) * P + u * nH + u
          for u in range(nH) for m in c7_3_33]
    write_pack(s_path, [sd])
    subprocess.run([str(BIN), str(h_path), "3", "unif", str(s_path), str(o_path), str(nH), "1", "8", f"{secs:.1f}", "3301"],
                   check=True, stderr=subprocess.DEVNULL)
    best_r = 0.0; best_e = 0; best_M = None; best_ed = None; max_c = 0
    for s in read_pack(o_path):
        M, ed = decode_sol(s, nH)
        r = spec_rad(M)
        if len(s) > max_c: max_c = len(s)
        if r > best_r + 1e-9 or (abs(r - best_r) <= 1e-9 and len(s) > best_e):
            best_r, best_e, best_M, best_ed = r, len(s), M, ed
    assert verify_0edge(A, 3, best_ed), f"CONFLICT in {name} k=3!"
    print(f"  {name:14s} (n={nH:2d}, NV={P*343:6d}): best_rho={best_r:9.5f} (rate={best_r**(1/3):.6f}, |E|={best_e:4d}, max|E|={max_c:4d})", flush=True)
    if best_r > 33.0 + 1e-5:
        (OUT / f"witness_k3_{name}.json").write_text(json.dumps({
            "name": f"{name}_k3", "k": 3, "n_H": nH, "adj_H": A.tolist(),
            "best_rho_raw": best_r, "best_rho_rate": best_r**(1/3), "best_rho_E": best_e,
            "M_best": best_M.tolist(), "best_rho_edges": [list(e) for e in best_ed],
        }))

(OUT / "k2_high_gamma_summary.json").write_text(json.dumps(k2_summary, indent=2))
print("\nDONE PART 1 & PART 2!", flush=True)
