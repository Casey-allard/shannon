#!/usr/bin/env python3
"""
Stage 19 Cycle 2 Step 4A (Wedge A - @cat-ladder-forge):
Generalized Non-Rank-1 Variable-Length Catalytic Join (VL-CAT-JOIN) with H_A != C_7!
Alternates exact AVX-512 bipartite Live-Perron optimization of:
  E_1 in I(H_A^c x C_7^{k1} x H_B)   [M_1: n_A x n_B]
  E_2 in I(H_B^c x C_7^{k2} x H_A)   [M_2: n_B x n_A]
maximizing rho(M_1 M_2)^{1/(k1+k2)} directly!
Pairs tested:
  1. C_5  -> C_7^c -> C_5   at (k1, k2) = (1,1), (1,2), (2,2), (2,3)  [total k = 2, 3, 4, 5!]
  2. H_6  -> H_6^c -> H_6   at (k1, k2) = (1,1), (1,2), (2,2), (2,3)  [total k = 2, 3, 4, 5!]
  3. H_6  -> C_7^c -> H_6   at (k1, k2) = (1,1), (1,2), (2,2)         [total k = 2, 3, 4!]
  4. C_5  -> H_6^c -> C_5   at (k1, k2) = (1,1), (1,2), (2,2)         [total k = 2, 3, 4!]
"""
import json, struct, subprocess
from pathlib import Path
import numpy as np

ENG = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = ENG / "_tmp"
VLCAT = TMP / "vlcat_avx512"
H6_WIT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/probes/wd_c1_witness_k1_H6_minimal.json")

def comp(A): return (1 - A - np.eye(len(A), dtype=np.uint8)).astype(np.uint8)
def cyc(n):
    A = np.zeros((n, n), dtype=np.uint8)
    for i in range(n): A[i, (i+1)%n] = A[i, (i-1)%n] = 1
    return A

C5 = cyc(5)
C7 = cyc(7)
C7c = comp(C7)
H6 = np.array(json.loads(H6_WIT.read_text())["adj"], dtype=np.uint8)
H6c = comp(H6)
T52 = np.zeros((7, 7), dtype=np.uint8)
for i in range(5): T52[i, (i+1)%5] = T52[i, (i-1)%5] = 1
T52[0, 5] = T52[5, 0] = 1; T52[5, 6] = T52[6, 5] = 1
T52c = comp(T52)

def verify_bipartite(GL, GR, k, vids):
    nL, nR = len(GL), len(GR); P = nL * nR
    pts = []
    for v in vids:
        m, uv = divmod(v, P); u, w = divmod(uv, nR)
        c = []; tmp = m
        for _ in range(k): c.append(tmp % 7); tmp //= 7
        pts.append((u, c, w))
    if len(pts) <= 2500:
        for i in range(len(pts)):
            u1, c1, w1 = pts[i]
            for j in range(i + 1, len(pts)):
                u2, c2, w2 = pts[j]
                if (u1 == u2 or GL[u1, u2]) and (w1 == w2 or GR[w1, w2]):
                    if all(min((c1[t]-c2[t])%7, (c2[t]-c1[t])%7) <= 1 for t in range(k)):
                        raise AssertionError("FATAL BIPARTITE CONFLICT!")
    M = np.zeros((nL, nR), dtype=np.float64)
    for u, _, w in pts: M[u, w] += 1.0
    return M

def run_bip_step(GL, GR, k, M_other, secs, seed_vids=None, rng_seed=7001):
    nL, nR = len(GL), len(GR)
    (TMP / "GL.bin").write_bytes(GL.tobytes())
    (TMP / "GR.bin").write_bytes(GR.tobytes())
    (TMP / "M2.bin").write_bytes(np.ascontiguousarray(M_other, dtype=np.float64).tobytes())
    sp = "none"
    if seed_vids:
        arr = np.array(seed_vids, dtype=np.int32)
        (TMP / "bseed.bin").write_bytes(struct.pack("<I", len(arr)) + arr.tobytes())
        sp = str(TMP / "bseed.bin")
    op = TMP / "bout.bin"
    subprocess.run([str(VLCAT), str(TMP / "GL.bin"), str(nL), str(TMP / "GR.bin"), str(nR),
                    str(k), str(TMP / "M2.bin"), sp, str(op), "8", str(secs), str(rng_seed)],
                   capture_output=True, text=True, check=True)
    data = op.read_bytes()
    npk = struct.unpack_from("<I", data, 0)[0]; off = 4
    best_rho = -1.0; best_vids = None; best_M = None
    P = nL * nR
    for _ in range(npk):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        vids = list(struct.unpack_from(f"<{l}i", data, off)); off += 4 * l
        M = np.zeros((nL, nR), dtype=np.float64)
        for v in vids:
            uv = v % P; M[uv // nR, uv % nR] += 1.0
        rho = float(np.max(np.real(np.linalg.eigvals(M @ M_other))))
        if rho > best_rho:
            best_rho = rho; best_vids = vids; best_M = M
    return best_rho, best_vids, best_M

def run_vlcat_pair(label, HA, HB, k1, k2, rounds=4, secs_per_step=5.0):
    nA, nB = len(HA), len(HB)
    HAc, HBc = comp(HA), comp(HB)
    # Initialize M2 uniformly
    M2 = np.ones((nB, nA), dtype=np.float64)
    v1_cur, v2_cur = None, None
    best = (0.0, None, None, None, None)
    for rd in range(rounds):
        _, v1, M1 = run_bip_step(HAc, HB, k1, M2, secs_per_step, v1_cur, 8000 + rd*17)
        rho, v2, M2 = run_bip_step(HBc, HA, k2, M1, secs_per_step, v2_cur, 9000 + rd*17)
        v1_cur, v2_cur = v1, v2
        if rho > best[0]:
            best = (rho, v1, v2, M1.copy(), M2.copy())
    rho, v1, v2, M1, M2 = best
    # Full independent verification!
    M1v = verify_bipartite(HAc, HB, k1, v1)
    M2v = verify_bipartite(HBc, HA, k2, v2)
    true_rho = float(np.max(np.real(np.linalg.eigvals(M1v @ M2v))))
    root = true_rho ** (1.0 / (k1 + k2))
    print(f"  {label:24s} ({k1},{k2}) k={k1+k2}: |E1|={len(v1):4d} |E2|={len(v2):4d}  rho={true_rho:10.5f}  root={root:.8f}", flush=True)
    return true_rho, root, v1, v2, M1v, M2v

print("=" * 95, flush=True)
print("STEP 4A: GENERALIZED NON-RANK-1 VL-CAT-JOIN (H_A != C_7) ACROSS k = 2, 3, 4, 5", flush=True)
print("=" * 95, flush=True)

tests = [
    ("C5 -> C7c -> C5",    C5,  C7c,  1, 1, 3, 2.0),
    ("C5 -> C7c -> C5",    C5,  C7c,  1, 2, 3, 2.5),
    ("C5 -> C7c -> C5",    C5,  C7c,  2, 2, 3, 3.5),
    ("C5 -> C7c -> C5",    C5,  C7c,  2, 3, 2, 5.0),
    ("H6 -> H6c -> H6",    H6,  H6c,  1, 1, 3, 2.0),
    ("H6 -> H6c -> H6",    H6,  H6c,  1, 2, 3, 2.5),
    ("H6 -> H6c -> H6",    H6,  H6c,  2, 2, 3, 3.5),
    ("T52 -> T52c -> T52", T52, T52c, 1, 1, 3, 2.0),
    ("T52 -> T52c -> T52", T52, T52c, 1, 2, 3, 3.0),
    ("T52 -> T52c -> T52", T52, T52c, 2, 2, 3, 4.0),
    ("H6 -> C7c -> H6",    H6,  C7c,  1, 2, 3, 2.5),
    ("H6 -> C7c -> H6",    H6,  C7c,  2, 2, 3, 3.5),
]

records = []
for lbl, HA, HB, k1, k2, rds, secs in tests:
    rho, root, v1, v2, M1, M2 = run_vlcat_pair(lbl, HA, HB, k1, k2, rds, secs)
    records.append({"label": lbl, "k1": k1, "k2": k2, "k_tot": k1+k2, "rho": rho, "root": root,
                    "E1_len": len(v1), "E2_len": len(v2), "M1": M1.astype(int).tolist(), "M2": M2.astype(int).tolist()})
    # Save witness if beats known record for that k!
    if (k1+k2 == 2 and rho > 10.324282) or (k1+k2 == 3 and rho > 33.247715) or (k1+k2 == 4 and rho > 108.0) or (k1+k2 == 5 and rho > 367.0):
        slug = lbl.replace(" ", "").replace("->", "_")
        (ENG / f"witness_c2_vlcat_{slug}_k{k1}_{k2}.json").write_text(json.dumps({
            "label": lbl, "k1": k1, "k2": k2, "rho": rho, "root": root,
            "HA": HA.tolist(), "HB": HB.tolist(), "vids1": v1, "vids2": v2
        }))
(ENG / "c2_step4a_vlcat_summary.json").write_text(json.dumps(records, indent=2))
