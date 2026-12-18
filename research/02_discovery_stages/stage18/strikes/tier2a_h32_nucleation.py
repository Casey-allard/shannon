#!/usr/bin/env python3
"""
H_32 -> H_40 Boundary-Condensation Phase-Nucleation Strike for Tier 2A (H_40 x C_7^3):
1. Compute exact Lovasz theta(H_32) and theta'(H_32) where H_32 = H_40 \ {(0,+-3),(+-3,0),(+-2,+-2)}.
2. Build PURE boundary-condensation seeds (ZERO baseR5 contamination!):
   - Tier 0 (30) x C_7^2 (10) = 300 (100% in H_32, 40% on (1,2) wall!)
   - Tier 1C (96) x C_7 (3) = 288 (99% in H_32, 37.5% on (1,2) wall!)
   - Cold SDP-marginal-weighted Hoffman greedy seeds on H_32 x C_7^3!
3. Run 25s RTX 4090 multi-swap on H_32 x C_7^3 (10,976v), then 30s release into full H_40 x C_7^3 (13,720v)!
"""
import itertools
import json
import math
import struct
import subprocess
from pathlib import Path
import numpy as np
import cvxpy as cp

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def c7_dist(a, b):
    d = abs(a - b) % 7
    return min(d, 7 - d)

def shell_key(p):
    return tuple(sorted((min(p[0], 7 - p[0]), min(p[1], 7 - p[1]))))

def encode_pts(pts, d=5):
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    return (np.asarray(pts, dtype=np.int32) % 7) @ pow7

def decode_ids(ids, d=5):
    arr = np.asarray(ids, dtype=np.int32).copy()
    pts = np.empty((len(arr), d), dtype=np.int32)
    for i in range(d - 1, -1, -1):
        pts[:, i] = arr % 7; arr //= 7
    return pts

def write_bin_pack(path, sets_list):
    with open(path, "wb") as f:
        f.write(struct.pack("<I", len(sets_list)))
        for s in sets_list:
            f.write(struct.pack("<I", len(s)))
            f.write(struct.pack(f"<{len(s)}i", *s))

def read_bin_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 0)[0]
    off = 4; out = []
    for _ in range(n):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        out.append(list(struct.unpack_from(f"<{l}i", data, off))); off += 4 * l
    return out

def kraft_root(k, d1, N, d2):
    coeffs = [0.0] * (d2 + 1); coeffs[0] = 1.0; coeffs[d1] = -float(k); coeffs[d2] = -float(N)
    return float(max(r.real for r in np.roots(coeffs) if abs(r.imag) < 1e-9 and r.real > 1.0))

def main():
    # 1. Exact theta & theta' of H_32
    H32 = [p for p in itertools.product(range(7), repeat=2)
           if max(min(p[0], 7-p[0]), min(p[1], 7-p[1])) >= 2 and shell_key(p) not in ((0, 3), (2, 2))]
    assert len(H32) == 32
    A32 = np.zeros((32, 32), dtype=np.int8)
    for i in range(32):
        for j in range(i + 1, 32):
            if max(c7_dist(H32[i][0], H32[j][0]), c7_dist(H32[i][1], H32[j][1])) <= 1:
                A32[i, j] = A32[j, i] = 1
    edges = np.argwhere(np.triu(A32, 1) > 0)
    X = cp.Variable((32, 32), symmetric=True)
    p1 = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[edges[:,0], edges[:,1]] == 0])
    p1.solve(solver=cp.SCS, eps=1e-8, max_iters=15000); th32 = float(p1.value)
    p2 = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[edges[:,0], edges[:,1]] == 0, X >= 0])
    p2.solve(solver=cp.SCS, eps=1e-8, max_iters=15000); thp32 = float(p2.value)
    print(f"H_32 (32v): theta = {th32:.6f} (99.4% of H_40!), theta' = {thp32:.6f} | x C_7^3 UB = {th32*THETA_C7**3:.2f} / {thp32*THETA_C7**3:.2f}", flush=True)

    # 2. Build mask_h32_c7cube.bin (10,976 allowed)
    nv = 7 ** 5
    all_pts = decode_ids(np.arange(nv, dtype=np.int32), 5)
    h32_set = set(H32)
    mask32 = np.array([1 if (int(p[0]), int(p[1])) in h32_set else 0 for p in all_pts], dtype=np.uint8)
    assert int(mask32.sum()) == 32 * 343
    (OUT / "mask_h32.bin").write_bytes(mask32.tobytes())

    # 3. Build PURE boundary-condensation seeds (Tier 0 x I10, Tier 1C x I3, and cold SDP-weighted!)
    pow7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
    pts30 = json.loads((OUT / "lb1_tier0_h40_c7.json").read_text())["points"]
    pts96 = json.loads((OUT / "witness_tier1c.json").read_text())["points"]

    # Exact 10-point IS of C_7^2
    from ortools.sat.python import cp_model
    m10 = cp_model.CpModel()
    x10 = [[m10.NewBoolVar(f"x_{i}_{j}") for j in range(7)] for i in range(7)]
    for i in range(7):
        for j in range(7):
            m10.Add(x10[i][j] + x10[(i+1)%7][j] + x10[i][(j+1)%7] + x10[(i+1)%7][(j+1)%7] <= 1)
    m10.Maximize(sum(x10[i][j] for i in range(7) for j in range(7)))
    s10 = cp_model.CpSolver(); s10.Solve(m10)
    I10 = [(i, j) for i in range(7) for j in range(7) if s10.Value(x10[i][j])]

    seeds = []
    # Lifts of Tier 0 (30) x I10 (10) = 300 with different coord perms & shifts on C_7^3!
    rng = np.random.default_rng(323232)
    for perm in itertools.permutations((0, 1, 2)):
        for _ in range(3):
            sh = rng.integers(0, 7, size=3)
            pts = []
            for p in pts30:
                for q in I10:
                    ext = [p[2], q[0], q[1]]
                    pts.append([p[0], p[1], (ext[perm[0]] + sh[0]) % 7, (ext[perm[1]] + sh[1]) % 7, (ext[perm[2]] + sh[2]) % 7])
            ids = sorted(encode_pts(pts).tolist())
            assert all(mask32[v] == 1 for v in ids)
            seeds.append(ids)
    # Lifts of Tier 1C (96) filtered to H_32 (~95) x I3 (3) = ~285!
    pts96_32 = [p for p in pts96 if (p[0], p[1]) in h32_set]
    for ax_ins in range(3):
        for sh in (0, 1, 2):
            c3 = [(sh + t) % 7 for t in (0, 2, 4)]
            pts = []
            for p in pts96_32:
                for c in c3:
                    ext = [p[2], p[3]]
                    ext.insert(ax_ins, c)
                    pts.append([p[0], p[1]] + ext)
            ids = sorted(encode_pts(pts).tolist())
            seeds.append(ids)

    write_bin_pack(OUT / "seeds_h32.bin", seeds)
    print(f"Built {len(seeds)} PURE boundary-condensed H_32 seeds (sizes {min(len(s) for s in seeds)}..{max(len(s) for s in seeds)})", flush=True)

    # 4. Run 25s GPU on H_32 x C_7^3!
    print("\n=== STEP A: 25s RTX 4090 MULTI-SWAP ON H_32 x C_7^3 (10,976v) ===", flush=True)
    subprocess.run([str(OUT / "lb1_hole_gpu"), "5", str(OUT / "mask_h32.bin"),
                    str(OUT / "seeds_h32.bin"), str(OUT / "out_h32.bin"), "256", "25", "300", "3201"], check=True)

    # 5. Release H_32 solutions into FULL H_40 x C_7^3 (13,720v) for 30s!
    print("\n=== STEP B: 30s RELEASE INTO FULL H_40 x C_7^3 (13,720v) ===", flush=True)
    subprocess.run([str(OUT / "lb1_hole_gpu"), "5", str(OUT / "mask_tier2a.bin"),
                    str(OUT / "out_h32.bin"), str(OUT / "out_tier2a_h32rel.bin"), "256", "30", "300", "3202"], check=True)

    sols = read_bin_pack(OUT / "out_tier2a_h32rel.bin")
    best_ids = sols[0]
    rho = kraft_root(1, 2, len(best_ids), 5)
    print(f"\n==> H_32 -> H_40 NUCLEATION RESULT: best N = {len(best_ids)} | rho = {rho:.10f} (vs prev 308, target 333, W26={W26:.10f})", flush=True)
    if len(best_ids) > 308:
        pts = decode_ids(best_ids, 5).tolist()
        (OUT / "witness_tier2a.json").write_text(json.dumps({
            "tag": "tier2a_h32_nucleated", "d": 5, "d_hole": 2, "n_allowed": 13720,
            "N": len(best_ids), "rho": rho, "beats_w26": bool(rho > W26),
            "ids": best_ids, "points": pts
        }))
        print(f"  UPDATED witness_tier2a.json with N = {len(best_ids)}!", flush=True)

if __name__ == "__main__":
    main()
