#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A — HOT ESCALATION OF OUR BRAND-NEW k=6 RECORD 1,116 > 1,109!):
Push VL-CAT-JOIN (C_7 -> C_7^c -> C_7) at (k1, k2) = (3, 3) [total k = 6, W26^6 = 1,197.784]:
  - Start from our verified 0-conflict k=6 record witness_vlcat_c7c7c_k6.json (rho = 1,116.000, rt = 3.220654)!
  - Run 6 alternating Live-Perron AVX-512 rounds optimizing M_2 (in C_7^5, 16,807v) and M_1 (in (C_7^c)^2 x C_7^3, 16,807v)
    TOGETHER to see how far past 1,116 (toward 1,197.78 = Wave 26!) co-aligned (M_1, M_2) climbs!
  - Also run an exact 3-step Order-Dependent SpiralCore Cyclic Test:
    C_5 -> C_7^c -> C_7 -> C_5 vs C_5 -> C_7 -> C_7^c -> C_5 at k = (1, 1, 1) and (2, 2, 2)!
"""
import json, math, struct, subprocess, time
from pathlib import Path
import numpy as np

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = OUT / "_tmp"
BIN = TMP / "vlcat_bipartite_avx512"
W26 = 3.258840066218353

def graph_cycle(n):
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n): A[i, (i+1)%n] = A[i, (i-1)%n] = 1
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
    P = nL * nR; M = np.zeros((nL, nR), dtype=int); ed = []
    for vid in sol:
        m, uv = divmod(vid, P); u, v = divmod(uv, nR)
        M[u, v] += 1; ed.append((int(u), int(m), int(v)))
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

C7 = graph_cycle(7); C7c = complement(C7); C5 = graph_cycle(5); C5c = complement(C5)
p_c7 = TMP / "c7.bin"; p_c7.write_bytes(C7.tobytes())
p_c7c = TMP / "c7c.bin"; p_c7c.write_bytes(C7c.tobytes())
p_c5 = TMP / "c5.bin"; p_c5.write_bytes(C5.tobytes())
p_c5c = TMP / "c5c.bin"; p_c5c.write_bytes(C5c.tobytes())
p_m2 = TMP / "m2_alt.bin"; p_sd = TMP / "sd_alt.bin"; p_out = TMP / "out_alt.bin"

# Load our verified k=6 record (1,116.000!)
w6 = json.loads((OUT / "witness_vlcat_c7c7c_k6.json").read_text())
cur_M1 = np.array(w6["M1"], dtype=int)
cur_M2 = np.array(w6["M2"], dtype=int)
cur_sol1 = [m * 49 + u * 7 + v for u, m, v in w6["E1"]]
cur_sol2 = [m * 49 + u * 7 + v for u, m, v in w6["E2"]]
cur_rho = spec_rad(cur_M1 @ cur_M2)
print(f"=== PUSHING VL-CAT-JOIN (C_7 -> C_7^c -> C_7) (3, 3) [k=6]: start rho={cur_rho:.6f} (rt={cur_rho**(1/6):.6f}, W26^6={W26**6:.3f}) ===", flush=True)

for rnd in range(6):
    # Optimize M_2 in C_7^5 (16,807v) for fixed cur_M1!
    p_m2.write_bytes(cur_M1.astype(np.float64).tobytes())
    write_seed(p_sd, cur_sol2)
    subprocess.run([str(BIN), str(p_c7), "7", str(p_c7), "7", "3", str(p_m2), str(p_sd), str(p_out), "8", "8.0", str(8100 + rnd * 20)],
                   check=True, stderr=subprocess.DEVNULL)
    for s in read_pack(p_out):
        M2n, ed2 = decode_bip(s, 7, 7)
        r = spec_rad(cur_M1 @ M2n)
        if r > cur_rho + 1e-9:
            assert verify_bip_0edge(C7, C7, 3, ed2)
            cur_rho, cur_M2, cur_sol2 = r, M2n, list(s)
    print(f"  [rnd {rnd+1}A opt M2 (C_7^5)] |E2|={len(cur_sol2):3d} rho(M1 M2)={cur_rho:10.5f} (rt={cur_rho**(1/6):.6f})", flush=True)

    # Optimize M_1 in (C_7^c)^2 x C_7^3 (16,807v) for fixed cur_M2!
    p_m2.write_bytes(cur_M2.astype(np.float64).tobytes())
    write_seed(p_sd, cur_sol1)
    subprocess.run([str(BIN), str(p_c7c), "7", str(p_c7c), "7", "3", str(p_m2), str(p_sd), str(p_out), "8", "8.0", str(8110 + rnd * 20)],
                   check=True, stderr=subprocess.DEVNULL)
    for s in read_pack(p_out):
        M1n, ed1 = decode_bip(s, 7, 7)
        r = spec_rad(M1n @ cur_M2)
        if r > cur_rho + 1e-9:
            assert verify_bip_0edge(C7c, C7c, 3, ed1)
            cur_rho, cur_M1, cur_sol1 = r, M1n, list(s)
    print(f"  [rnd {rnd+1}B opt M1 (C7c^2)] |E1|={len(cur_sol1):3d} rho(M1 M2)={cur_rho:10.5f} (rt={cur_rho**(1/6):.6f})", flush=True)

print(f"\n>>> FINAL k=6 VL-CAT-JOIN (3,3) CHAMPION: rho={cur_rho:.6f} (rate={cur_rho**(1/6):.6f}, |E1|={len(cur_sol1)}, |E2|={len(cur_sol2)})", flush=True)
print(f"M1:\n{cur_M1}\nM2:\n{cur_M2}", flush=True)
(OUT / "witness_vlcat_c7c7c_k6.json").write_text(json.dumps({
    "name": "vlcat_c7_c7c_3_3", "k_tot": 6, "rho": float(cur_rho), "rate": float(cur_rho**(1/6)),
    "M1": cur_M1.tolist(), "M2": cur_M2.tolist(),
    "E1": [list(e) for e in decode_bip(cur_sol1, 7, 7)[1]],
    "E2": [list(e) for e in decode_bip(cur_sol2, 7, 7)[1]],
}))

# ------------------------------------------------------------------
# BONUS: Order-Dependent 3-Step Cyclic Test (C_5 -> C_7^c -> C_7 -> C_5 vs C_5 -> C_7 -> C_7^c -> C_5) at k=(2,2,2)!
# ------------------------------------------------------------------
print("\n=== ORDER-DEPENDENT 3-STEP SPIRALCORE CYCLIC TEST AT k = (2, 2, 2) ===", flush=True)
# Forward cycle F: C_5 --(E01 in C5c x C7^2 x C7c)--> C_7^c --(E12 in C7 x C7^2 x C7)--> C_7 --(E20 in C7c x C7^2 x C5)--> C_5
# Reverse cycle R: C_5 --(R01 in C5c x C7^2 x C7)--> C_7 --(R12 in C7c x C7^2 x C7c)--> C_7^c --(R20 in C7 x C7^2 x C5)--> C_5
# Notice:
#   In Forward F: step 1->2 is C_7^4 (alpha=108!), while steps 0->1 and 2->0 are C_5 x C_7^2 x C_7^c (theta=24.61 * 2.11 = 51.9)!
#   In Reverse R: step 1->2 is (C_7^c)^2 x C_7^2 (alpha=49!), while steps 0->1 and 2->0 are C_5 x C_7^2 x C_7 (theta=24.61 * 3.32 = 81.6)!
# Let's optimize BOTH cycles by alternating the 3 bipartite steps (5s each, 2 rounds)!
def opt_3cycle(label, steps_GL_GR):
    # steps_GL_GR: list of 3 tuples (p_GL, nL, p_GR, nR, GL_arr, GR_arr)
    Ms = [np.ones((nL, nR), dtype=int) for _, nL, _, nR, _, _ in steps_GL_GR]
    sols = [None, None, None]
    best_r = 0.0
    for rnd in range(3):
        for s_idx in range(3):
            pL, nL, pR, nR, GL, GR = steps_GL_GR[s_idx]
            # Companion matrix is M_{s+1} @ M_{s+2} (shape nR x nL)!
            comp = Ms[(s_idx + 1) % 3].astype(np.float64) @ Ms[(s_idx + 2) % 3].astype(np.float64)
            p_m2.write_bytes(comp.tobytes())
            if sols[s_idx] is not None:
                write_seed(p_sd, sols[s_idx]); s_arg = str(p_sd)
            else:
                s_arg = "none"
            subprocess.run([str(BIN), str(pL), str(nL), str(pR), str(nR), "2", str(p_m2), s_arg, str(p_out), "8", "3.0", str(8500 + rnd*10 + s_idx)],
                           check=True, stderr=subprocess.DEVNULL)
            br = spec_rad(Ms[s_idx] @ comp) if sols[s_idx] is not None else 0.0
            for cand in read_pack(p_out):
                Mc, edc = decode_bip(cand, nL, nR)
                rc = spec_rad(Mc @ comp)
                if rc > br + 1e-9:
                    assert verify_bip_0edge(GL, GR, 2, edc)
                    br = rc; Ms[s_idx] = Mc; sols[s_idx] = list(cand)
        best_r = spec_rad(Ms[0] @ Ms[1] @ Ms[2])
    print(f"  [{label}] |E|={[len(s) for s in sols]}, rho(M0 M1 M2)={best_r:10.4f} (rate={best_r**(1/6):.6f})", flush=True)
    return best_r, [len(s) for s in sols]

opt_3cycle("Fwd: C5->C7c->C7->C5", [
    (p_c5c, 5, p_c7c, 7, C5c, C7c),
    (p_c7,  7, p_c7,  7, C7,  C7),
    (p_c7c, 7, p_c5,  5, C7c, C5),
])
opt_3cycle("Rev: C5->C7->C7c->C5", [
    (p_c5c, 5, p_c7,  7, C5c, C7),
    (p_c7c, 7, p_c7c, 7, C7c, C7c),
    (p_c7,  7, p_c5,  5, C7,  C5),
])
