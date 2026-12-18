#!/usr/bin/env python3
"""
Stage 19 Cycle 1 — Validation & Escalation Driver for Factorized AVX-512 Live-Perron Engine:
  Step A: Validate engine on VT_C5 (k=2, 1,225v) -> check reproduction/improvement of 10.288514!
  Step B: Escalate VT_C5 to k=3 (8,575v) with multi-pass Live-Perron + cold/warm asymmetric seeds!
          Measure exact k=2 -> k=3 lift (> 33? > 34? > 34.609?) and export exact 0-conflict JSON!
"""
import json
import math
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
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A

def spec_rad(M):
    vals = np.linalg.eigvals(M.astype(np.float64))
    return float(np.max(np.abs(vals)))

def exact_perron_lr(M):
    vals_r, vecs_r = np.linalg.eig(M.astype(np.float64))
    ir = int(np.argmax(np.abs(vals_r)))
    r = np.abs(np.real(vecs_r[:, ir]))
    r = r / max(np.sum(r), 1e-12)
    vals_l, vecs_l = np.linalg.eig(M.T.astype(np.float64))
    il = int(np.argmax(np.abs(vals_l)))
    l = np.abs(np.real(vecs_l[:, il]))
    l = l / max(np.sum(l), 1e-12)
    return l, r

def read_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 0)[0]
    off = 4
    out = []
    for _ in range(n):
        l = struct.unpack_from("<I", data, off)[0]
        off += 4
        arr = list(struct.unpack_from(f"<{l}i", data, off))
        off += 4 * l
        out.append(arr)
    return out

def write_pack(path, sols):
    buf = bytearray(struct.pack("<I", len(sols)))
    for s in sols:
        buf += struct.pack("<I", len(s))
        buf += struct.pack(f"<{len(s)}i", *s)
    Path(path).write_bytes(bytes(buf))

def decode_sol(sol, nH):
    P = nH * nH
    M = np.zeros((nH, nH), dtype=int)
    edges = []
    for vid in sol:
        m, uv = divmod(vid, P)
        u, v = divmod(uv, nH)
        M[u, v] += 1
        edges.append((int(u), int(m), int(v)))
    return M, edges

def verify_0edge(A_H, k, edges):
    nH = A_H.shape[0]
    seen = set()
    # Decode m coordinates once
    coords = []
    for u, m, v in edges:
        assert 0 <= u < nH and 0 <= v < nH and 0 <= m < 7**k
        assert (u, m, v) not in seen, "DUPLICATE EDGE!"
        seen.add((u, m, v))
        c = []
        tmp = m
        for _ in range(k):
            c.append(tmp % 7)
            tmp //= 7
        coords.append((u, tuple(c), v))
    N = len(coords)
    for i in range(N):
        u1, c1, v1 = coords[i]
        for j in range(i + 1, N):
            u2, c2, v2 = coords[j]
            # Adjacent in H^c x C_7^k x H iff:
            #   (u1==u2 or !H[u1,u2]) AND (v1==v2 or H[v1,v2]) AND c7_closed_adj(c1, c2)
            if (u1 == u2 or A_H[u1, u2] == 0) and (v1 == v2 or A_H[v1, v2] == 1):
                adj_m = True
                for d in range(k):
                    diff = abs(c1[d] - c2[d])
                    if 2 <= diff <= 5:
                        adj_m = False
                        break
                if adj_m:
                    return False
    return True

# ------------------------------------------------------------------
# STEP A: Sanity-check factorized AVX-512 engine on VT_C5 k=2 (3s!)
# ------------------------------------------------------------------
C5 = graph_cycle(5)
h_path = TMP / "c5.bin"
h_path.write_bytes(C5.tobytes())
w_path = TMP / "w_c5.bin"
o_path = TMP / "out_c5.bin"
s_path = TMP / "seed_c5.bin"

print("=== STEP A: Sanity-check Factorized AVX-512 Engine on VT_C5 (k=2, 1,225v) ===", flush=True)
# Asymmetric IS-column bias (matching VT_C5 optimal columns {0, 3})
W0 = np.outer([1.4, 0.7, 0.7, 1.4, 1.4], [2.4, 0.3, 0.3, 2.4, 0.3])
W0 /= W0.max()
w_path.write_bytes(W0.astype(np.float64).tobytes())
subprocess.run([str(BIN), str(h_path), "2", str(w_path), "none", str(o_path), "5", "1", "8", "3.0", "1902"], check=True)
sols2 = read_pack(o_path)
best_r2 = 0.0; best_e2 = 0; best_M2 = None; best_ed2 = None
for s in sols2:
    M, ed = decode_sol(s, 5)
    r = spec_rad(M)
    if r > best_r2 + 1e-9 or (abs(r - best_r2) <= 1e-9 and len(s) > best_e2):
        assert verify_0edge(C5, 2, ed)
        best_r2, best_e2, best_M2, best_ed2 = r, len(s), M, ed
print(f"[k=2 check] best_rho={best_r2:.6f} (rate={math.sqrt(best_r2):.6f}, |E|={best_e2}) vs Stage18 10.288514", flush=True)
print(f"M2:\n{best_M2}", flush=True)

# ------------------------------------------------------------------
# STEP B: Escalate VT_C5 to k=3 (8,575v) — Multi-Basin Deep Strike!
# ------------------------------------------------------------------
print("\n=== STEP B: Escalate VT_C5 to k=3 (8,575v, alpha=33, 33^(1/3)=3.207534, W26^3=34.6090) ===", flush=True)
# Build a diagonal seed from exact 33-IS of C_7^3!
# Let's construct an exact 33-IS of C_7^3 right here (known exact algebraic/greedy-verified or parse SmallPowers.lean!)
def get_c7_3_33():
    # Parse from SmallPowers.lean or generate via exact shift-verified list
    import re
    txt = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    # Find c7CubeWitness33 or similar
    m = re.search(r"def\s+(\w*33\w*)\s*:\s*Trie7\s+3\s*:=", txt)
    if m:
        rest = txt[m.end():]
        end_m = re.search(r"\n(?:def |theorem |private |/--)", rest)
        body = rest[:end_m.start()] if end_m else rest
        tokens = re.findall(r"\.node|\.leaf|\.empty|\(|\)", body)
        pos = [0]
        def parse():
            while pos[0] < len(tokens) and tokens[pos[0]] == '(':
                pos[0] += 1; res = parse(); assert tokens[pos[0]] == ')'; pos[0] += 1; return res
            tok = tokens[pos[0]]; pos[0] += 1
            if tok == '.empty': return []
            if tok == '.leaf': return [()]
            if tok == '.node':
                pts = []
                for d in range(7):
                    for t in parse():
                        pts.append((d,) + t)
                return pts
        pts = parse()
        return [a * 49 + b * 7 + c for a, b, c in pts]
    return None

c7_3_33 = get_c7_3_33()
print(f"Loaded certified C_7^3 IS of size {len(c7_3_33) if c7_3_33 else 0}", flush=True)

# Build 4 distinct k=3 seeds:
#   Seed 0: Diagonal 5x33 (shifted by (u, 2u, 3u) mod 7)
#   Seed 1: Asymmetric diagonal (0,3,4 kept, 1,2 empty)
#   Seed 2: Product of k=2 VT_C5 (47 edges) x k=1 C_5? Wait: k=1 C_5 diagonal (3*I_5) -> rho = 30.86
#   Seed 3: Pure shifted 33 on all 5 diagonal cells (identical copy)
seeds_k3 = []
if c7_3_33 and len(c7_3_33) == 33:
    # Seed 0: distinct shifts per diagonal state
    s0 = []
    for u in range(5):
        for m in c7_3_33:
            a, rem = divmod(m, 49); b, c = divmod(rem, 7)
            m2 = ((a + u) % 7) * 49 + ((b + 2 * u) % 7) * 7 + ((c + 3 * u) % 7)
            s0.append(m2 * 25 + (u * 5 + u))
    seeds_k3.append(s0)
    # Seed 1: identical copy on diagonal
    s1 = [m * 25 + (u * 5 + u) for u in range(5) for m in c7_3_33]
    seeds_k3.append(s1)

best_r3 = 0.0; best_e3 = 0; best_M3 = None; best_ed3 = None; best_sol3 = None
best_c3 = 0; best_c3_r = 0.0; best_c3_ed = None

def harvest3(sols, tag):
    global best_r3, best_e3, best_M3, best_ed3, best_sol3, best_c3, best_c3_r, best_c3_ed
    top_r = 0.0; top_e = 0
    for s in sols:
        M, ed = decode_sol(s, 5)
        r = spec_rad(M)
        if r > top_r: top_r = r
        if len(s) > top_e: top_e = len(s)
        if r > best_r3 + 1e-9 or (abs(r - best_r3) <= 1e-9 and len(s) > best_e3):
            assert verify_0edge(C5, 3, ed), "CONFLICT in k=3!"
            best_r3, best_e3, best_M3, best_ed3, best_sol3 = r, len(s), M, ed, list(s)
        if len(s) > best_c3 or (len(s) == best_c3 and r > best_c3_r):
            assert verify_0edge(C5, 3, ed), "CONFLICT in k=3 card!"
            best_c3, best_c3_r, best_c3_ed = len(s), r, ed
    print(f"  [{tag:14s}] batch |E|={top_e:3d} rho={top_r:9.5f} (rt={top_r**(1/3):.6f}) | "
          f"BEST rho={best_r3:9.5f} (rt={best_r3**(1/3):.6f}, |E|={best_e3}) | max|E|={best_c3}", flush=True)

# 6 diverse passes totaling ~45s:
# Pass 1: Cold Live-Perron biased toward VT_C5's exact optimal Perron outer product (l_2 * r_2^T)!
l2, r2 = exact_perron_lr(best_M2)
W_vt2 = np.outer(l2 + 0.03, r2 + 0.03); W_vt2 /= W_vt2.max()
# Pass 2: Uniform cold Live-Perron (spontaneous symmetry breaking!)
# Pass 3: Strong IS-column-pair {0, 3} cold Live-Perron
# Pass 4: Diagonal-melt mode=2 from 5x33 seeds with W_vt2 bias
# Pass 5: Card-focused mode=0 to find max |E| (> 165!)
# Pass 6: Deep polish warm-started from best_sol3!

passes = [
    ("Cold-VT2-W",  W_vt2, "none", 1, 8.0, 3001),
    ("Cold-Unif",   None,  "none", 1, 8.0, 3002),
    ("Cold-Col03",  W0,    "none", 1, 8.0, 3003),
    ("Melt-5x33",   W_vt2, "seed", 2, 10.0, 3004),
    ("MaxCard",     None,  "seed", 0, 6.0, 3005),
]
for tag, W, sd_flag, mode, secs, rng_s in passes:
    if W is not None:
        w_path.write_bytes(W.astype(np.float64).tobytes())
        w_arg = str(w_path)
    else:
        w_arg = "unif"
    if sd_flag == "seed" and seeds_k3:
        write_pack(s_path, seeds_k3)
        s_arg = str(s_path)
    else:
        s_arg = "none"
    subprocess.run([str(BIN), str(h_path), "3", w_arg, s_arg, str(o_path), "5", str(mode), "8", str(secs), str(rng_s)],
                   check=True)
    harvest3(read_pack(o_path), tag)

# Final 2 deep polish passes from best_sol3!
for pi in range(2):
    l3, r3 = exact_perron_lr(best_M3)
    W3 = np.outer(l3 + 0.015, r3 + 0.015); W3 /= W3.max()
    w_path.write_bytes(W3.astype(np.float64).tobytes())
    write_pack(s_path, [best_sol3] + seeds_k3)
    subprocess.run([str(BIN), str(h_path), "3", str(w_path), str(s_path), str(o_path), "5", "2", "8", "10.0", str(3100 + pi)],
                   check=True)
    harvest3(read_pack(o_path), f"Polish-{pi+1}")

print(f"\nFINAL VT_C5 k=3: best_rho={best_r3:.6f} (rate={best_r3**(1/3):.6f}, lift={(best_r3/33.0-1)*100:+.3f}%, |E|={best_e3}), max|E|={best_c3}", flush=True)
print(f"M3_best:\n{best_M3}", flush=True)
print(f"row_sums={best_M3.sum(axis=1).tolist()}, col_sums={best_M3.sum(axis=0).tolist()}", flush=True)

# Export exact 0-conflict witness JSON!
out_json = {
    "name": "VT_C5_k3", "k": 3, "n_H": 5, "nv": 8575, "adj_H": C5.tolist(),
    "best_rho_raw": float(best_r3), "best_rho_rate": float(best_r3 ** (1.0 / 3.0)),
    "lift_over_33_pct": float((best_r3 / 33.0 - 1.0) * 100.0),
    "best_rho_E": int(best_e3), "M_best": best_M3.tolist(),
    "max_card_E": int(best_c3), "max_card_rho": float(best_c3_r),
    "best_rho_edges": [list(e) for e in best_ed3],
    "max_card_edges": [list(e) for e in best_c3_ed],
}
(OUT / "witness_k3_VT_C5.json").write_text(json.dumps(out_json))
print(f"Saved {OUT / 'witness_k3_VT_C5.json'} (0-conflict verified!)", flush=True)
