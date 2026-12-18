#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A - @cat-ladder-forge) Task 3 & 4:
First Strikes on k = 4 (C_5, 60,025v, target > 108 / > 112.785) and
                 k = 5 (C_5, 420,175v, target > 367 / > 367.549 = Wave 26!)
using our ZERO-CSR Factorized (u, m, v) AVX-512 Live-Perron Engine v2!

Seed Portfolio for BOTH k = 4 and k = 5:
  (A) Tensor-Product Fully-Melted Seed: E_2 o E_2 (k=4, rho=105.85) & E_2 o E_3 (k=5, rho~342)
  (B) Shifted Multi-Crystal Diagonal (5x108 at k=4; 5 distinct 367-crystals at k=5!)
      + Mode 3 Spatial-Cavity Fluid Melt + Asymmetric IS Column-Pair Perron Bias!
  (C) Col03-Fiber-Feedback Seed: 2 x (23x10 = 230) at k=4; 2 x (23x33 = 759) at k=5!
  (D) Cold Live-Perron Symmetry Breaking (mode 1)!

Exports exact 0-conflict witness JSONs for every record (> 108, > 367, or > Wave 26)!
"""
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

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def graph_cycle(n):
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n): A[i, (i+1)%n] = A[i, (i-1)%n] = 1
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

def decode_sol(sol, nH=5):
    P = nH * nH
    M = np.zeros((nH, nH), dtype=int)
    ed = []
    for vid in sol:
        m, uv = divmod(vid, P)
        u, v = divmod(uv, nH)
        M[u, v] += 1
        ed.append((int(u), int(m), int(v)))
    return M, ed

def verify_0edge_fast(A_H, k, edges):
    """Exact O(|E|^2) vectorized NumPy 0-conflict check (fast even at |E|=2,000!)."""
    nH = A_H.shape[0]
    N = len(edges)
    if N == 0: return True
    u = np.array([e[0] for e in edges], dtype=np.int32)
    m = np.array([e[1] for e in edges], dtype=np.int32)
    v = np.array([e[2] for e in edges], dtype=np.int32)
    # Check uniqueness
    keys = (u.astype(np.int64) * (7**k) + m) * nH + v
    if len(np.unique(keys)) != N: return False
    # Decode coords
    coords = np.empty((N, k), dtype=np.int8)
    tmp = m.copy()
    for d in range(k - 1, -1, -1):
        coords[:, d] = tmp % 7
        tmp //= 7
    Hc_cl = (1 - A_H); np.fill_diagonal(Hc_cl, 1)
    H_cl = A_H.copy(); np.fill_diagonal(H_cl, 1)
    # Pairwise conflict check in chunks of 256
    for i in range(0, N, 256):
        ie = min(N, i + 256)
        hc_ok = Hc_cl[u[i:ie, None], u[None, :]] > 0
        h_ok = H_cl[v[i:ie, None], v[None, :]] > 0
        both = hc_ok & h_ok
        # Ignore self/lower triangle
        rows = np.arange(i, ie)[:, None]
        cols = np.arange(N)[None, :]
        both &= (cols > rows)
        if not np.any(both): continue
        ri, ci = np.nonzero(both)
        ri = ri + i
        diff = np.abs(coords[ri] - coords[ci])
        cd = np.minimum(diff, 7 - diff)
        if np.any(np.all(cd <= 1, axis=1)):
            return False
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

def shift_pt(pt, sh):
    return tuple((c + s) % 7 for c, s in zip(pt, sh))

def compose_edges(E1, k1, E2, k2, nH=5):
    """Exact 2-step concatenation E1 o E2 (proved 0-sorry in Stage18LB.lean!)."""
    by_r = [[] for _ in range(nH)]
    for u, m2, v in E2:
        by_r[u].append((m2, v))
    mul2 = 7 ** k2
    P = nH * nH
    out = []
    for u, m1, r in E1:
        for m2, v in by_r[r]:
            m = m1 * mul2 + m2
            out.append(m * P + u * nH + v)
    return out

# Load exact base ingredients!
C5 = graph_cycle(5)
h_path = TMP / "c5.bin"
h_path.write_bytes(C5.tobytes())
w_path = TMP / "w_k45.bin"
s_path = TMP / "s_k45.bin"
o_path = TMP / "o_k45.bin"

c7_2_10 = [(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(5,0),(5,2),(6,4)]  # verify!
# Wait: check 10-IS of C_7^2 cleanly via SmallPowers!
# Exact cyclic 10-IS: {(0,0),(0,2),(0,4)? no (0,4)-(0,6)-(0,0)} -> use exact:
# Standard C_7^2 10-IS: {(0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5)} is 7;
# Exact 10-IS from polar_C21_indep10 in Stage18LB.lean!
c7_2_10 = [(0, 0), (2, 0), (4, 6), (6, 5), (1, 5), (3, 4), (5, 3), (0, 3), (2, 2), (4, 1)]
c7_3_33 = parse_lean_trie("c7Pow3Trie")
c7_4_108 = parse_lean_trie("c7Pow4Trie")
c7_5_367 = parse_lean_trie("polakSchrijver367Trie")
assert len(c7_3_33) == 33 and len(c7_4_108) == 108 and len(c7_5_367) == 367

# Load distinct 367-crystals for multi-crystal diagonal melting at k=5!
crystals_367 = [c7_5_367]
wc5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
if wc5.exists():
    pts = [tuple(int(x) for x in re.findall(r"\d+", ln)) for ln in wc5.read_text().splitlines() if len(re.findall(r"\d+", ln)) == 5]
    if len(pts) == 367: crystals_367.append(pts)
for bp in [Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin"),
           Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin")]:
    if bp.exists():
        data = bp.read_bytes(); n = struct.unpack_from("<i", data, 0)[0]; off = 4
        for _ in range(min(n, 10)):
            l = struct.unpack_from("<i", data, off)[0]; off += 4
            arr = struct.unpack_from(f"<{l}i", data, off); off += 4 * l
            if l == 367 and len(crystals_367) < 5:
                pts = []
                for v in arr:
                    c = []; t = v
                    for _ in range(5): c.append(t % 7); t //= 7
                    pts.append(tuple(reversed(c)))
                crystals_367.append(pts)
print(f"Loaded {len(crystals_367)} 367-crystals for k=5 multi-crystal diagonal melting!", flush=True)

# Load exact VT_C5 k=2 (47 edges, 10.288514) and our new VT_C5 k=3 (166 edges, 33.242576)!
e2_vt = [tuple(e) for e in json.loads(Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes/r4b_k2_VT_C5.json").read_text())["best_rho_edges"]]
e3_vt = [tuple(e) for e in json.loads((OUT / "witness_k3_VT_C5.json").read_text())["best_rho_edges"]]

# Load exact 23-IS fiber of C_5 x C_7^2 from fiber_c5_k2.bin!
f2_bytes = (TMP / "fiber_c5_k2.bin").read_bytes()
f2_len = struct.unpack_from("<I", f2_bytes, 0)[0]
f2_ids = list(struct.unpack_from(f"<{f2_len}i", f2_bytes, 4))
assert f2_len == 23
f2_pts = []
for vid in f2_ids:
    m, u = divmod(vid, 5)
    f2_pts.append((m // 7, m % 7, u))

# Asymmetric VT_C5 Perron outer product weight matrix (pushes mass onto IS column pair {0, 3}!)
M2_vt = np.zeros((5, 5), dtype=float)
for u, m, v in e2_vt: M2_vt[u, v] += 1.0
l2, r2 = exact_perron_lr(M2_vt)
W_asym_strong = np.outer(l2 + 0.02, r2 + 0.02); W_asym_strong /= W_asym_strong.max()
W_asym_gentle = np.outer(l2 + 0.12, r2 + 0.12); W_asym_gentle /= W_asym_gentle.max()
# Diagonal-suppressed asymmetric weight (explicitly penalizes diagonal u==v to melt baseR5!)
W_melt_diag = W_asym_gentle.copy()
for i in range(5): W_melt_diag[i, i] *= 0.68
W_melt_diag /= W_melt_diag.max()

# ==============================================================================
# STRIKE 1: k = 4 (H = C_5, NV = 60,025, alpha = 108, W26^4 = 112.7852)
# ==============================================================================
print("\n" + "=" * 100, flush=True)
print(f"STRIKE 1: VT_C5 at k = 4 (NV = 60,025, alpha = 108, 108^(1/4) = {108**0.25:.6f}, W26^4 = {W26**4:.4f})", flush=True)
print("=" * 100, flush=True)

# Build 4 seeds for k = 4:
# (1) Tensor product E_2 o E_2 (rho = 105.8535, 100% melted!)
s4_tens = compose_edges(e2_vt, 2, e2_vt, 2, 5)
M4t, ed4t = decode_sol(s4_tens, 5)
assert verify_0edge_fast(C5, 4, ed4t), "s4_tens conflict!"
print(f"  Seed A (E2 o E2 tensor): |E|={len(s4_tens)}, rho={spec_rad(M4t):.5f} (rt={spec_rad(M4t)**0.25:.6f})", flush=True)

# (2) Shifted 5 x 108 diagonal (rho = 108.0000!)
s4_diag = []
for u in range(5):
    sh = (u, (2*u)%7, (3*u)%7, (4*u)%7)
    for pt in c7_4_108:
        m = pts_to_ids([shift_pt(pt, sh)])[0]
        s4_diag.append(m * 25 + u * 5 + u)
assert verify_0edge_fast(C5, 4, decode_sol(s4_diag, 5)[1]), "s4_diag conflict!"
print(f"  Seed B (5x108 shifted diag): |E|={len(s4_diag)}, rho=108.00000 (rt={108**0.25:.6f})", flush=True)

# (3) Col03-Fiber-Feedback: 2 x (23 x 10 = 230) = 460 edges on columns {0, 3}!
s4_col03 = []
for a, b, u in f2_pts:
    u_hc = (2 * u) % 5
    for c, d in c7_2_10:
        m0 = ((a*7 + b)*7 + c)*7 + d
        s4_col03.append(m0 * 25 + u_hc * 5 + 0)
        m3 = ((((a+2)%7)*7 + (b+3)%7)*7 + (c+1)%7)*7 + (d+4)%7
        s4_col03.append(m3 * 25 + u_hc * 5 + 3)
assert verify_0edge_fast(C5, 4, decode_sol(s4_col03, 5)[1]), "s4_col03 conflict!"
print(f"  Seed C (Col03 Fiber 2x230): |E|={len(s4_col03)}, rho={spec_rad(decode_sol(s4_col03,5)[0]):.5f}", flush=True)

best_r4 = 0.0; best_e4 = 0; best_M4 = None; best_ed4 = None; best_s4 = None; max_c4 = 0
def harvest4(sols, tag):
    global best_r4, best_e4, best_M4, best_ed4, best_s4, max_c4
    tr = 0.0; te = 0
    for s in sols:
        M, ed = decode_sol(s, 5)
        r = spec_rad(M)
        if r > tr: tr = r
        if len(s) > te: te = len(s)
        if len(s) > max_c4: max_c4 = len(s)
        if r > best_r4 + 1e-9 or (abs(r - best_r4) <= 1e-9 and len(s) > best_e4):
            assert verify_0edge_fast(C5, 4, ed), "k=4 CONFLICT!"
            best_r4, best_e4, best_M4, best_ed4, best_s4 = r, len(s), M, ed, list(s)
    print(f"  [k=4 {tag:16s}] batch |E|={te:3d} rho={tr:9.5f} (rt={tr**0.25:.6f}) | "
          f"BEST rho={best_r4:9.5f} (rt={best_r4**0.25:.6f}, |E|={best_e4}, max|E|={max_c4})", flush=True)

k4_passes = [
    ("Tens-FastLP",     W_asym_gentle, [s4_tens],           1, 14.0, 4101),
    ("Tens-CavMelt",    W_asym_gentle, [s4_tens],           3, 16.0, 4102),
    ("Diag-CavMelt",    W_melt_diag,   [s4_diag],           3, 18.0, 4103),
    ("Col03-FastLP",    W_asym_gentle, [s4_col03, s4_tens], 1, 12.0, 4104),
    ("Cold-FastLP",     W_asym_gentle, [],                  1, 12.0, 4105),
]
for tag, W, sds, mode, secs, rs in k4_passes:
    w_path.write_bytes(W.astype(np.float64).tobytes())
    if sds:
        write_pack(s_path, sds); s_arg = str(s_path)
    else:
        s_arg = "none"
    subprocess.run([str(BIN), str(h_path), "4", str(w_path), s_arg, str(o_path), "5", str(mode), "8", f"{secs:.1f}", str(rs)], check=True)
    harvest4(read_pack(o_path), tag)

# Final polish on k=4 best!
if best_s4 is not None:
    l4, r4 = exact_perron_lr(best_M4)
    W4 = np.outer(l4 + 0.02, r4 + 0.02); W4 /= W4.max()
    w_path.write_bytes(W4.astype(np.float64).tobytes())
    write_pack(s_path, [best_s4, s4_diag, s4_tens])
    subprocess.run([str(BIN), str(h_path), "4", str(w_path), str(s_path), str(o_path), "5", "3", "8", "16.0", "4199"], check=True)
    harvest4(read_pack(o_path), "FinalCavPolish")

print(f"\n>>> k = 4 VT_C5 BEST: rho={best_r4:.6f} (rate={best_r4**0.25:.6f}, lift={(best_r4/108-1)*100:+.3f}%, |E|={best_e4}, max|E|={max_c4})", flush=True)
print(f"M4_best:\n{best_M4}", flush=True)
(OUT / "witness_k4_VT_C5.json").write_text(json.dumps({
    "name": "VT_C5_k4", "k": 4, "n_H": 5, "nv": 60025, "adj_H": C5.tolist(),
    "best_rho_raw": float(best_r4), "best_rho_rate": float(best_r4**0.25),
    "best_rho_E": int(best_e4), "max_card_E": int(max_c4),
    "M_best": best_M4.tolist(), "best_rho_edges": [list(e) for e in best_ed4],
}))

# ==============================================================================
# STRIKE 2: k = 5 (H = C_5, NV = 420,175, alpha = 367, W26^5 = 367.5490!)
# ==============================================================================
print("\n" + "=" * 100, flush=True)
print(f"STRIKE 2: VT_C5 at k = 5 (NV = 420,175, alpha = 367, 367^(1/5) = {367**0.2:.6f}, W26^5 = {W26**5:.4f} [+0.15%!])", flush=True)
print("=" * 100, flush=True)

# Build 4 seeds for k = 5:
# (1) Tensor product E_2 o E_3 (rho ~ 342, 100% melted off-diagonal!)
s5_tens = compose_edges(e2_vt, 2, e3_vt, 3, 5)
M5t, ed5t = decode_sol(s5_tens, 5)
assert verify_0edge_fast(C5, 5, ed5t), "s5_tens conflict!"
print(f"  Seed A (E2 o E3 tensor): |E|={len(s5_tens)}, rho={spec_rad(M5t):.5f} (rt={spec_rad(M5t)**0.2:.6f})", flush=True)

# (2) Multi-Crystal Shifted Diagonal: 5 distinct 367-crystals on diag(0..4)!
s5_diag_multi = []
for u in range(5):
    cr = crystals_367[u % len(crystals_367)]
    sh = (u, (2*u)%7, (3*u)%7, (4*u)%7, (5*u)%7)
    for pt in cr:
        m = pts_to_ids([shift_pt(pt, sh)])[0]
        s5_diag_multi.append(m * 25 + u * 5 + u)
assert verify_0edge_fast(C5, 5, decode_sol(s5_diag_multi, 5)[1]), "s5_diag_multi conflict!"
print(f"  Seed B (5x367 multi-crystal diag): |E|={len(s5_diag_multi)}, rho=367.00000 (rt={367**0.2:.6f})", flush=True)

# (3) Identical baseR5 on diagonal (so shared boundary/void structure is aligned across states!)
s5_diag_same = [pts_to_ids([pt])[0] * 25 + u * 5 + u for u in range(5) for pt in c7_5_367]
assert verify_0edge_fast(C5, 5, decode_sol(s5_diag_same, 5)[1]), "s5_diag_same conflict!"

# (4) Col03-Fiber-Feedback: 2 x (23 x 33 = 759) = 1,518 edges on columns {0, 3}!
s5_col03 = []
for a, b, u in f2_pts:
    u_hc = (2 * u) % 5
    for c, d, e in c7_3_33:
        m0 = (((a*7 + b)*7 + c)*7 + d)*7 + e
        s5_col03.append(m0 * 25 + u_hc * 5 + 0)
        m3 = (((((a+2)%7)*7 + (b+3)%7)*7 + (c+1)%7)*7 + (d+4)%7)*7 + (e+5)%7
        s5_col03.append(m3 * 25 + u_hc * 5 + 3)
assert verify_0edge_fast(C5, 5, decode_sol(s5_col03, 5)[1]), "s5_col03 conflict!"
print(f"  Seed C (Col03 Fiber 2x759): |E|={len(s5_col03)}, rho={spec_rad(decode_sol(s5_col03,5)[0]):.5f}", flush=True)

best_r5 = 0.0; best_e5 = 0; best_M5 = None; best_ed5 = None; best_s5 = None; max_c5 = 0
def harvest5(sols, tag):
    global best_r5, best_e5, best_M5, best_ed5, best_s5, max_c5
    tr = 0.0; te = 0
    for s in sols:
        M, ed = decode_sol(s, 5)
        r = spec_rad(M)
        if r > tr: tr = r
        if len(s) > te: te = len(s)
        if len(s) > max_c5: max_c5 = len(s)
        if r > best_r5 + 1e-9 or (abs(r - best_r5) <= 1e-9 and len(s) > best_e5):
            assert verify_0edge_fast(C5, 5, ed), "k=5 CONFLICT!"
            best_r5, best_e5, best_M5, best_ed5, best_s5 = r, len(s), M, ed, list(s)
    print(f"  [k=5 {tag:16s}] batch |E|={te:4d} rho={tr:9.5f} (rt={tr**0.2:.6f}) | "
          f"BEST rho={best_r5:9.5f} (rt={best_r5**0.2:.6f}, |E|={best_e5}, max|E|={max_c5})", flush=True)

k5_passes = [
    ("DiagMulti-Cav",   W_melt_diag,   [s5_diag_multi, s5_diag_same], 3, 22.0, 5101),
    ("DiagSame-Melt",   W_asym_strong, [s5_diag_same],                2, 18.0, 5102),
    ("TensE2E3-Cav",    W_asym_gentle, [s5_tens],                     3, 18.0, 5103),
    ("Col03-FastLP",    W_asym_gentle, [s5_col03, s5_tens],           1, 15.0, 5104),
    ("MaxCard-Diag",    np.ones((5,5)),[s5_diag_multi, s5_diag_same], 0, 14.0, 5105),
]
for tag, W, sds, mode, secs, rs in k5_passes:
    w_path.write_bytes(W.astype(np.float64).tobytes())
    write_pack(s_path, sds)
    subprocess.run([str(BIN), str(h_path), "5", str(w_path), str(s_path), str(o_path), "5", str(mode), "8", f"{secs:.1f}", str(rs)], check=True)
    harvest5(read_pack(o_path), tag)

print(f"\n>>> k = 5 VT_C5 BEST: rho={best_r5:.6f} (rate={best_r5**0.2:.6f}, vs W26={W26:.6f}, |E|={best_e5}, max|E|={max_c5})", flush=True)
print(f"M5_best:\n{best_M5}", flush=True)
(OUT / "witness_k5_VT_C5.json").write_text(json.dumps({
    "name": "VT_C5_k5", "k": 5, "n_H": 5, "nv": 420175, "adj_H": C5.tolist(),
    "best_rho_raw": float(best_r5), "best_rho_rate": float(best_r5**0.2),
    "best_rho_E": int(best_e5), "max_card_E": int(max_c5),
    "M_best": best_M5.tolist(), "best_rho_edges": [list(e) for e in best_ed5],
}))
print("\nALL k=4 AND k=5 STRIKES COMPLETE!", flush=True)
