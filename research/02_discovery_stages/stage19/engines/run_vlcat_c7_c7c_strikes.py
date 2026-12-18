#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A — HOT STRIKE!):
Exact Bipartite VL-CAT-JOIN (C_7 -> C_7^c -> C_7) AVX-512 Strikes:
  1. (k1, k2) = (2, 3) [total k = 5, Wave 26 target = 367.5490, weighted-Lovasz ceiling = 368.5146!]:
     - Optimize M_1 in I((C_7^c)^2 x C_7^2) (NV=2,401, warm-started from exact 49-IS J_7 -> rho=367.000!)
       paired with top high-spread 367-crystals M_2 (c1_d5_12, c1_d5_6, polakSchrijver367)!
     - Then ALTERNATE: fix best M_1, optimize M_2 in I(C_7^5) (NV=16,807, warm-started from 367-crystal!)
       maximizing rho(M_2 M_1) = rho(M_1 M_2)!
  2. (k1, k2) = (2, 2) [total k = 4, alpha = 108, W26^4 = 112.7852]:
     - Same alternating (M_1, M_2) optimization starting from (J_7, c7Pow4Trie 108 -> rho=108.000)!
  3. (k1, k2) = (3, 3) [total k = 6, alpha >= 1,109, W26^6 = 1,197.784]:
     - Optimize M_1 in I((C_7^c)^2 x C_7^3) (NV=16,807, theta=162.566, starts at >= 147 -> 1101+!)
       paired with 367-crystals M_2 (if |E_1| >= 160 or aligned rho > 1,197.784 => WORLD RECORD!!).
  4. Order-Dependent 3-Step SpiralCore Cyclic Test: (C_5 -> C_7^c -> C_7 -> C_5) vs (C_5 -> C_7 -> C_7^c -> C_5)!
"""
import itertools, json, math, re, struct, subprocess, time
from pathlib import Path
import numpy as np

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = OUT / "_tmp"
BIN = TMP / "vlcat_bipartite_avx512"
W26 = 3.258840066218353

def graph_c7():
    A = np.zeros((7, 7), dtype=np.uint8)
    for i in range(7): A[i, (i+1)%7] = A[i, (i-1)%7] = 1
    return A

def complement(A):
    C = 1 - A; np.fill_diagonal(C, 0); return C.astype(np.uint8)

def spec_rad(M):
    return float(np.max(np.abs(np.linalg.eigvals(M.astype(np.float64)))))

def read_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 0)[0]
    off = 4; out = []
    for _ in range(n):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        out.append(list(struct.unpack_from(f"<{l}i", data, off))); off += 4 * l
    return out

def write_seed(path, sol):
    Path(path).write_bytes(struct.pack("<I", len(sol)) + struct.pack(f"<{len(sol)}i", *sol))

def decode_bip(sol, nL, nR):
    P = nL * nR
    M = np.zeros((nL, nR), dtype=int)
    ed = []
    for vid in sol:
        m, uv = divmod(vid, P)
        u, v = divmod(uv, nR)
        M[u, v] += 1
        ed.append((int(u), int(m), int(v)))
    return M, ed

def verify_bip_0edge(GL, GR, k, edges):
    N = len(edges)
    if N == 0: return True
    u = np.array([e[0] for e in edges], dtype=np.int32)
    m = np.array([e[1] for e in edges], dtype=np.int32)
    v = np.array([e[2] for e in edges], dtype=np.int32)
    nR = GR.shape[0]
    keys = (u.astype(np.int64) * (7**k) + m) * nR + v
    if len(np.unique(keys)) != N: return False
    coords = np.empty((N, k), dtype=np.int8)
    tmp = m.copy()
    for d in range(k - 1, -1, -1): coords[:, d] = tmp % 7; tmp //= 7
    GL_cl = GL.copy(); np.fill_diagonal(GL_cl, 1)
    GR_cl = GR.copy(); np.fill_diagonal(GR_cl, 1)
    for i in range(0, N, 256):
        ie = min(N, i + 256)
        both = (GL_cl[u[i:ie, None], u[None, :]] > 0) & (GR_cl[v[i:ie, None], v[None, :]] > 0)
        both &= (np.arange(N)[None, :] > np.arange(i, ie)[:, None])
        if not np.any(both): continue
        ri, ci = np.nonzero(both); ri += i
        diff = np.abs(coords[ri] - coords[ci])
        if np.any(np.all(np.minimum(diff, 7 - diff) <= 1, axis=1)): return False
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

C7 = graph_c7()
C7c = complement(C7)
p_c7 = TMP / "c7.bin"; p_c7.write_bytes(C7.tobytes())
p_c7c = TMP / "c7c.bin"; p_c7c.write_bytes(C7c.tobytes())
p_m2 = TMP / "m2.bin"
p_sd = TMP / "bip_sd.bin"
p_out = TMP / "bip_out.bin"

# Exact J_7 seed for (C_7^c)^2 x C_7^2: (u, m=u*7+v, v) -> vid = m*49 + u*7 + v!
j7_sol = [(u * 7 + v) * 49 + (u * 7 + v) for u in range(7) for v in range(7)]
assert verify_bip_0edge(C7c, C7c, 2, decode_bip(j7_sol, 7, 7)[1])

# Load c1_d5_12 (highest weighted-Lovasz 367-crystal, ceiling=368.5146!) & polakSchrijver367 & c7Pow4Trie (108)!
bpath = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin")
data = bpath.read_bytes(); n_cr = struct.unpack_from("<i", data, 0)[0]; off = 4
crystals_367 = []
for idx in range(min(n_cr, 15)):
    l = struct.unpack_from("<i", data, off)[0]; off += 4
    arr = struct.unpack_from(f"<{l}i", data, off); off += 4 * l
    if l == 367:
        pts = []
        for v in arr:
            c = []; t = v
            for _ in range(5): c.append(t % 7); t //= 7
            pts.append(tuple(reversed(c)))
        crystals_367.append((f"c1_d5_{idx}", pts))
crystals_367.append(("ps367", parse_lean_trie("polakSchrijver367Trie")))

def crystal_to_M2_and_sol(pts, ci, cj):
    """Map d-dim IS of C_7^d to M_2 (7x7) and BipGraph vid list for C_7 x C_7^{d-2} x C_7."""
    d = len(pts[0])
    other = [x for x in range(d) if x != ci and x != cj]
    M2 = np.zeros((7, 7), dtype=int)
    sol = []
    for p in pts:
        u, v = p[ci], p[cj]
        m = 0
        for ax in other: m = m * 7 + p[ax]
        M2[u, v] += 1
        sol.append(m * 49 + u * 7 + v)
    return M2, sol

# ==============================================================================
# STRIKE 1: VL-CAT-JOIN (C_7 -> C_7^c -> C_7) at (k1, k2) = (2, 3) [k = 5, W26^5 = 367.5490!]
# ==============================================================================
print("=" * 100, flush=True)
print("STRIKE 1: VL-CAT-JOIN (C_7 -> C_7^c -> C_7) at (k1, k2) = (2, 3) [k = 5, W26^5 = 367.5490!]", flush=True)
print("=" * 100, flush=True)

targets_5 = [
    ("c1_d5_12", dict(crystals_367)["c1_d5_12"], 2, 4),
    ("c1_d5_6",  dict(crystals_367)["c1_d5_6"],  1, 3),
    ("ps367",    dict(crystals_367)["ps367"],    0, 1),
]

best_k5_vl = 367.0
for cname, pts, ci, cj in targets_5:
    M2, sol2 = crystal_to_M2_and_sol(pts, ci, cj)
    assert verify_bip_0edge(C7, C7, 3, decode_bip(sol2, 7, 7)[1])
    print(f"\n--- Alternating (M_1, M_2) on {cname} coords=({ci},{cj}), |E2|={len(sol2)} ---", flush=True)
    cur_M1 = np.ones((7, 7), dtype=int)
    cur_sol1 = list(j7_sol)
    cur_M2 = M2.copy()
    cur_sol2 = list(sol2)
    for rnd in range(3):
        # Step A: Optimize M_1 (k1=2, NV=2,401) for fixed cur_M2!
        p_m2.write_bytes(cur_M2.astype(np.float64).tobytes())
        write_seed(p_sd, cur_sol1)
        subprocess.run([str(BIN), str(p_c7c), "7", str(p_c7c), "7", "2", str(p_m2), str(p_sd), str(p_out), "8", "5.0", str(7000 + rnd * 10)], check=True)
        sols = read_pack(p_out)
        br = spec_rad(cur_M1 @ cur_M2); bM1 = cur_M1; bs1 = cur_sol1
        for s in sols:
            M1, ed1 = decode_bip(s, 7, 7)
            r = spec_rad(M1 @ cur_M2)
            if r > br + 1e-9:
                assert verify_bip_0edge(C7c, C7c, 2, ed1)
                br, bM1, bs1 = r, M1, s
        cur_M1, cur_sol1 = bM1, bs1
        print(f"  [rnd {rnd+1}A opt M1] |E1|={len(cur_sol1):2d} rho(M1 M2)={br:9.5f} (rt={br**0.2:.6f})", flush=True)

        # Step B: Optimize M_2 (k2=3, NV=16,807, C_7^5!) for fixed cur_M1!
        # Note: rho(M_2 M_1) == rho(M_1 M_2)!
        p_m2.write_bytes(cur_M1.astype(np.float64).tobytes())
        write_seed(p_sd, cur_sol2)
        subprocess.run([str(BIN), str(p_c7), "7", str(p_c7), "7", "3", str(p_m2), str(p_sd), str(p_out), "8", "6.0", str(7005 + rnd * 10)], check=True)
        sols = read_pack(p_out)
        bM2 = cur_M2; bs2 = cur_sol2
        for s in sols:
            M2n, ed2 = decode_bip(s, 7, 7)
            r = spec_rad(cur_M1 @ M2n)
            if r > br + 1e-9:
                assert verify_bip_0edge(C7, C7, 3, ed2)
                br, bM2, bs2 = r, M2n, s
        cur_M2, cur_sol2 = bM2, bs2
        print(f"  [rnd {rnd+1}B opt M2] |E2|={len(cur_sol2):3d} rho(M1 M2)={br:9.5f} (rt={br**0.2:.6f})", flush=True)
        if br > best_k5_vl + 1e-6:
            best_k5_vl = br
            print(f"  >>> NEW RECORD > 367 ON VL-CAT-JOIN (2,3): rho={br:.6f} (rt={br**0.2:.6f})!!", flush=True)
            (OUT / f"witness_vlcat_c7c7c_k5_{cname}.json").write_text(json.dumps({
                "name": f"vlcat_c7_c7c_2_3_{cname}", "k_tot": 5, "rho": br, "rate": br**0.2,
                "M1": cur_M1.tolist(), "M2": cur_M2.tolist(),
                "E1": [list(e) for e in decode_bip(cur_sol1, 7, 7)[1]],
                "E2": [list(e) for e in decode_bip(cur_sol2, 7, 7)[1]],
            }))

# ==============================================================================
# STRIKE 2: VL-CAT-JOIN (C_7 -> C_7^c -> C_7) at (k1, k2) = (2, 2) [k = 4, alpha = 108!]
# ==============================================================================
print("\n" + "=" * 100, flush=True)
print("STRIKE 2: VL-CAT-JOIN (C_7 -> C_7^c -> C_7) at (k1, k2) = (2, 2) [k = 4, alpha = 108, W26^4 = 112.785]", flush=True)
print("=" * 100, flush=True)

pts108 = parse_lean_trie("c7Pow4Trie")
M2_4, sol2_4 = crystal_to_M2_and_sol(pts108, 0, 1)
assert verify_bip_0edge(C7, C7, 2, decode_bip(sol2_4, 7, 7)[1])
cur_M1 = np.ones((7, 7), dtype=int); cur_sol1 = list(j7_sol)
cur_M2 = M2_4.copy(); cur_sol2 = list(sol2_4)
for rnd in range(3):
    p_m2.write_bytes(cur_M2.astype(np.float64).tobytes())
    write_seed(p_sd, cur_sol1)
    subprocess.run([str(BIN), str(p_c7c), "7", str(p_c7c), "7", "2", str(p_m2), str(p_sd), str(p_out), "8", "5.0", str(7400 + rnd)], check=True)
    br = spec_rad(cur_M1 @ cur_M2)
    for s in read_pack(p_out):
        M1n, ed1 = decode_bip(s, 7, 7); r = spec_rad(M1n @ cur_M2)
        if r > br + 1e-9: assert verify_bip_0edge(C7c, C7c, 2, ed1); br, cur_M1, cur_sol1 = r, M1n, s
    p_m2.write_bytes(cur_M1.astype(np.float64).tobytes())
    write_seed(p_sd, cur_sol2)
    subprocess.run([str(BIN), str(p_c7), "7", str(p_c7), "7", "2", str(p_m2), str(p_sd), str(p_out), "8", "5.0", str(7410 + rnd)], check=True)
    for s in read_pack(p_out):
        M2n, ed2 = decode_bip(s, 7, 7); r = spec_rad(cur_M1 @ M2n)
        if r > br + 1e-9: assert verify_bip_0edge(C7, C7, 2, ed2); br, cur_M2, cur_sol2 = r, M2n, s
    print(f"  [k=4 rnd {rnd+1}] |E1|={len(cur_sol1):2d} |E2|={len(cur_sol2):3d} rho(M1 M2)={br:9.5f} (rt={br**0.25:.6f})", flush=True)
    if br > 108.0001:
        print(f"  >>> NEW RECORD > 108 AT k = 4 ON VL-CAT-JOIN (2,2): rho={br:.6f} (rt={br**0.25:.6f})!!", flush=True)
        (OUT / "witness_vlcat_c7c7c_k4.json").write_text(json.dumps({
            "name": "vlcat_c7_c7c_2_2", "k_tot": 4, "rho": br, "rate": br**0.25,
            "M1": cur_M1.tolist(), "M2": cur_M2.tolist(),
            "E1": [list(e) for e in decode_bip(cur_sol1, 7, 7)[1]],
            "E2": [list(e) for e in decode_bip(cur_sol2, 7, 7)[1]],
        }))

# ==============================================================================
# STRIKE 3: VL-CAT-JOIN (C_7 -> C_7^c -> C_7) at (k1, k2) = (3, 3) [k = 6, alpha >= 1,109, W26^6 = 1,197.784!]
# ==============================================================================
print("\n" + "=" * 100, flush=True)
print("STRIKE 3: VL-CAT-JOIN (C_7 -> C_7^c -> C_7) at (k1, k2) = (3, 3) [k = 6, d6=1109, W26^6=1197.784!]", flush=True)
print("=" * 100, flush=True)

# Seed M_1 in (C_7^c)^2 x C_7^3 with exact 147-IS = {(u, (u, v, z), v) : u,v in Z_7, z in {0,2,4}} -> M_1 = 3 * J_7!
seed_147 = [((u * 7 + v) * 7 + z) * 49 + (u * 7 + v) for u in range(7) for v in range(7) for z in (0, 2, 4)]
assert verify_bip_0edge(C7c, C7c, 3, decode_bip(seed_147, 7, 7)[1])
M2_5, sol2_5 = crystal_to_M2_and_sol(dict(crystals_367)["c1_d5_12"], 2, 4)
print(f"  Init M1=3*J_7 (|E1|=147), M2=c1_d5_12 (|E2|=367): rho(M1 M2) = {spec_rad((3*np.ones((7,7)))@M2_5):.4f} (rt={(3*367)**(1/6):.6f})", flush=True)

p_m2.write_bytes(M2_5.astype(np.float64).tobytes())
write_seed(p_sd, seed_147)
subprocess.run([str(BIN), str(p_c7c), "7", str(p_c7c), "7", "3", str(p_m2), str(p_sd), str(p_out), "8", "14.0", "7601"], check=True)
best_r6 = 0.0; best_e6 = 0; best_M1_6 = None; best_s1_6 = None; max_c6 = 0
for s in read_pack(p_out):
    M1n, ed1 = decode_bip(s, 7, 7); r = spec_rad(M1n @ M2_5)
    if len(s) > max_c6: max_c6 = len(s)
    if r > best_r6 + 1e-9 or (abs(r - best_r6) <= 1e-9 and len(s) > best_e6):
        assert verify_bip_0edge(C7c, C7c, 3, ed1)
        best_r6, best_e6, best_M1_6, best_s1_6 = r, len(s), M1n, s
print(f"  [k=6 Pass 1 (seeded 147)] max|E1|={max_c6:3d} (vs theta=162.57), best rho(M1 M2)={best_r6:9.4f} (rt={best_r6**(1/6):.6f}, |E1|={best_e6})", flush=True)

# Pass 2: COLD search on (C_7^c)^2 x C_7^3 (escaping 3*J_7!)
subprocess.run([str(BIN), str(p_c7c), "7", str(p_c7c), "7", "3", str(p_m2), "none", str(p_out), "8", "14.0", "7602"], check=True)
for s in read_pack(p_out):
    M1n, ed1 = decode_bip(s, 7, 7); r = spec_rad(M1n @ M2_5)
    if len(s) > max_c6: max_c6 = len(s)
    if r > best_r6 + 1e-9 or (abs(r - best_r6) <= 1e-9 and len(s) > best_e6):
        assert verify_bip_0edge(C7c, C7c, 3, ed1)
        best_r6, best_e6, best_M1_6, best_s1_6 = r, len(s), M1n, s
print(f"  [k=6 Pass 2 (cold)      ] max|E1|={max_c6:3d} (vs theta=162.57), best rho(M1 M2)={best_r6:9.4f} (rt={best_r6**(1/6):.6f}, |E1|={best_e6})", flush=True)
if best_M1_6 is not None:
    print(f"  Best M1 (k=6):\n{best_M1_6}", flush=True)
    if best_r6 > 1109.0:
        print(f"  >>> NEW RECORD > 1,109 AT k = 6 ON VL-CAT-JOIN (3,3): rho={best_r6:.5f} (rt={best_r6**(1/6):.6f})!!", flush=True)
        (OUT / "witness_vlcat_c7c7c_k6.json").write_text(json.dumps({
            "name": "vlcat_c7_c7c_3_3", "k_tot": 6, "rho": best_r6, "rate": best_r6**(1/6),
            "M1": best_M1_6.tolist(), "M2": M2_5.tolist(),
            "E1": [list(e) for e in decode_bip(best_s1_6, 7, 7)[1]],
            "E2": [list(e) for e in decode_bip(sol2_5, 7, 7)[1]],
        }))
print("\nDONE VL-CAT-JOIN STRIKES!", flush=True)
