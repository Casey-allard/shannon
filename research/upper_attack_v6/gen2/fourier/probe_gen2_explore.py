#!/usr/bin/env python3
"""Quick pure-numpy Phase A exploratory probe for Gen 2:
1. Fiber-size & isolated/maximal-fiber fractions across S1..S5, S5_lin, C5^2.
2. Exact zonotope Fourier & independence verification for S5_lin (m=2, k=3).
"""
import math
import numpy as np

NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
data = np.load(NPZ)
theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

print("=== 1. Exact 1D-Fiber Size & Isolated Size-3 Fractions ===")
for name in ["S1", "S2", "S3", "S4", "S5", "S5_lin"]:
    pts = data[name]
    m, d = pts.shape
    rho = m / (theta7 ** d)
    gap = -math.log(rho)
    # Average over all d coordinates j
    c1_tot = c2_tot = c3_tot = 0
    for j in range(d):
        # group by other d-1 coords
        other = np.delete(pts, j, axis=1)
        if d == 1:
            counts = np.array([m])
        else:
            _, counts = np.unique(other, axis=0, return_counts=True)
        c1_tot += int(np.sum(counts == 1))
        c2_tot += int(np.sum(counts == 2))
        c3_tot += int(np.sum(counts == 3))
    # Fraction of codewords in fibers of size 1, 2, 3
    f1 = c1_tot / (d * m)
    f2 = 2 * c2_tot / (d * m)
    f3 = 3 * c3_tot / (d * m)
    lb_iso = f3 * math.log(theta7 / 3.0)
    # Also check k=d-1 induced projection graph degree stats on coord j=0
    if d >= 2:
        other0 = np.delete(pts, 0, axis=1)
        uniq_u, counts0 = np.unique(other0, axis=0, return_counts=True)
        # count isolated vertices in G_proj = C_7^{d-1}[uniq_u]
        n_u = len(uniq_u)
        iso_cnt = 0
        iso_pts = 0
        for i in range(n_u):
            diff = np.abs(uniq_u - uniq_u[i])
            adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
            adj[i] = False
            if not np.any(adj):
                iso_cnt += 1
                iso_pts += int(counts0[i])
        iso_lb = sum(
            (int(counts0[i]) / m) * math.log(theta7 / int(counts0[i]))
            for i in range(n_u)
            if not np.any(np.all((np.abs(uniq_u - uniq_u[i]) <= 1) | (np.abs(uniq_u - uniq_u[i]) == 6), axis=1) & (np.arange(n_u) != i))
        )
    else:
        iso_cnt = 1; iso_pts = m; iso_lb = math.log(theta7 / m)
    print(
        f"{name:7s} d={d} |S|={m:3d} gap={gap:.5f} | "
        f"1D fiber mass (s1,s2,s3)=({f1:.3f},{f2:.3f},{f3:.3f}) | "
        f"size3_LB={lb_iso:.5f} | all_iso_proj(j=0): {iso_cnt}/{len(counts0) if d>=2 else 1} "
        f"(pts={iso_pts}/{m}), iso_LB={iso_lb:.5f} ({100*iso_lb/gap:.1f}% of gap)"
    )

print("\n=== 2. Check S5_lin Systematic Parity-Check & Zonotope Z(A) in C7^2 ===")
pts_lin = data["S5_lin"]
# Find basis of S5_lin over F_7 (3x5 generator matrix)
G_rows = []
for p in pts_lin:
    if np.all(p == 0):
        continue
    # check if p in span of G_rows mod 7
    if len(G_rows) == 0:
        G_rows.append(p.copy())
    else:
        M = np.array(G_rows + [p], dtype=np.int64) % 7
        # row reduce mod 7
        R = M.copy()
        rank = 0
        for col in range(5):
            piv = None
            for r in range(rank, len(R)):
                if R[r, col] % 7 != 0:
                    piv = r; break
            if piv is None: continue
            R[[rank, piv]] = R[[piv, rank]]
            inv = pow(int(R[rank, col]), -1, 7)
            R[rank] = (R[rank] * inv) % 7
            for r in range(len(R)):
                if r != rank and R[r, col] != 0:
                    R[r] = (R[r] - R[r, col] * R[rank]) % 7
            rank += 1
        if rank > len(G_rows):
            G_rows.append(p.copy())
        if len(G_rows) == 3:
            break
G = np.array(G_rows, dtype=np.int64) % 7
# RREF of G = [I_3 | P] -> H = [-P^T | I_2]
R = G.copy()
piv_cols = []
row = 0
for col in range(5):
    piv = None
    for r in range(row, 3):
        if R[r, col] % 7 != 0:
            piv = r; break
    if piv is None: continue
    R[[row, piv]] = R[[piv, row]]
    inv = pow(int(R[row, col]), -1, 7)
    R[row] = (R[row] * inv) % 7
    for r in range(3):
        if r != row and R[r, col] != 0:
            R[r] = (R[r] - R[r, col] * R[row]) % 7
    piv_cols.append(col)
    row += 1
free_cols = [c for c in range(5) if c not in piv_cols]
A = (-R[:, free_cols].T) % 7  # 2 x 3 matrix A in H = [I_2 | A] (with cols reordered)
print(f"Systematic A (2x3) for S5_lin: {A.tolist()}")
# Generate Z(A) = {A b : b in {0,1}^3}
Z = np.array([(A @ np.array([(mask >> j) & 1 for j in range(3)])) % 7 for mask in range(8)])
# Check independence in C7^2
ok = True
for i in range(8):
    for j in range(i + 1, 8):
        diff = np.abs(Z[i] - Z[j])
        if np.all((diff == 0) | (diff == 1) | (diff == 6)):
            ok = False
print(f"|Z(A)| = {len(np.unique(Z, axis=0))}, independent in C7^2: {ok}, points: {Z.tolist()}")
