r"""Step 15 — Probe 5: Exact Cauchy-Davenport Multi-Value Partition of Sigma(M_H5)
for all 8 projective directions v in P^1(F_7), and exact Z_common vs Z_exc anatomy
on DenseV shears M = M_H5^{oplus t} + u v^T (t = 2, 3)!
"""

from __future__ import annotations

import math
from itertools import product

import numpy as np

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR7 = 1.0 + 2.0 * BETA0
F0 = 7.0 / (VBAR7 * VBAR7)


def main():
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    H5 = np.hstack([np.eye(2, dtype=np.int64), M_H5])

    # Collect all preimages (a, b) in {-1, 0, 1}^4 for every z in F_7^2
    preim = {}
    for ab in product([-1, 0, 1], repeat=4):
        a = np.array(ab[:2], dtype=np.int64)
        b = np.array(ab[2:], dtype=np.int64)
        z = tuple(int(x) for x in (a + M_H5 @ b) % Q)
        preim.setdefault(z, []).append(b)

    print(f"Total |Sigma(M_H5)| = {len(preim)} (|Z(M_H5)| = {49 - len(preim)})")
    # Check all 8 projective directions v in P^1(F_7): (0,1) and (1, c) for c=0..6
    dirs = [(0, 1)] + [(1, c) for c in range(Q)]
    cos_tab = [1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi * k / Q) for k in range(Q)]

    print("\n=== 1. EXACT CAUCHY-DAVENPORT PARTITION OF Sigma(M_H5) BY DIRECTION v ===")
    for v in dirs:
        va = np.array(v, dtype=np.int64)
        hist = {}
        singles_by_z0 = {0: [], 1: [], 2: [], 3: []}
        for z, bs in preim.items():
            vals = set(int((va @ b) % Q) for b in bs)
            k = len(vals)
            hist[k] = hist.get(k, 0) + 1
            if k == 1:
                z0_abs = min(z[0], Q - z[0])
                singles_by_z0[z0_abs].append((z, next(iter(vals))))
        # Compute exact sum of (1 + 2 beta0 cos(2pi z0 / 7)) over Sigma_1(v) (excluding z0=+-3 where it is 0!)
        n_s0 = len(singles_by_z0[0])
        n_s1 = len(singles_by_z0[1])
        n_s2 = len(singles_by_z0[2])
        n_s3 = len(singles_by_z0[3])
        n_pos = n_s0 + n_s1 + n_s2  # single-value points with psi_BUT > 0!
        # Also compute exact 1-block alpha(Sigma_1_pos) / sum of psi_BUT on Sigma_1!
        tag = "BAD " if v in [(1, 3), (1, 4), (1, 5), (1, 6)] else "GOOD"
        print(
            f"  [{tag}] v={v}: |vals| hist={dict(sorted(hist.items()))} | "
            f"|Sigma_1|={hist.get(1,0):2d} [z0=0:{n_s0}, +-1:{n_s1}, +-2:{n_s2}, +-3:{n_s3}] (psi_BUT>0: {n_pos})"
        )
        if v in [(1, 3), (1, 4), (1, 5), (1, 6), (1, 0)]:
            print(f"       z0=0 singles: {[z for z, _ in singles_by_z0[0]]}")
            print(f"       z0=+-1 singles: {[z for z, _ in singles_by_z0[1]]}")
            print(f"       z0=+-2 singles: {[z for z, _ in singles_by_z0[2]]}")

    # 2. Check the EXACT 1-block restricted LP / Schrijver dual on Sigma_1(v)!
    # Wait: what is the MAXIMUM of sum_{w in Sigma_1} ...?
    # Even better: check on an ACTUAL r=4 and r=6 DenseV shear (v = [1,3,...]) how many holes in Z_exc exist,
    # and what max_{z in Z(M)} (7^{2t} * psi_quot(z)) ACTUALLY is!
    print("\n=== 2. EXACT max_{z in Z(M)} 7^{2t} psi_quot(z) ON ACTUAL r=4, r=6 DenseV SHEARS ===")
    import sys
    sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
    from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref

    def is_ef(M):
        r = M.shape[0]
        B = np.array(list(product([-1, 0, 1], repeat=r)), dtype=np.int64)
        B = B[np.any(B != 0, axis=1)]
        A = (-B @ M.T) % Q
        return not bool(np.any(np.all((A == 0) | (A == 1) | (A == 6), axis=1)))

    for t in [2, 3]:
        r = 2 * t
        M0 = np.kron(np.eye(t, dtype=np.int64), M_H5) % Q
        v = np.array([1, 3] * t, dtype=np.int64) % Q
        rng = np.random.default_rng(1500 + r)
        # Precompute 7^{2t} * psi_BUT(z) for all z in F_7^{2t}
        coords = np.array(list(product(range(Q), repeat=r)), dtype=np.int64)
        pows = Q ** np.arange(r - 1, -1, -1, dtype=np.int64)
        c_arr = np.array(cos_tab)
        psi_but = np.ones(Q**r, dtype=np.float64)
        for i in range(t):
            psi_but *= c_arr[coords[:, 2 * i]]

        cnt = 0
        for _ in range(400):
            u = rng.integers(1, Q, size=r)
            M = (M0 + np.outer(u, v)) % Q
            if gf7_rank_and_rref(M)[0] < r or not is_ef(M):
                continue
            cnt += 1
            data = build_soft_tile_and_core(M)
            Z_mask = data["Z_mask"]
            # Compute psi_quot(z) = (1/7) sum_{lam=0..6} psi_but(z - lam*u)
            psi_quot = np.zeros(Q**r, dtype=np.float64)
            for lam in range(Q):
                sh = ((coords - lam * u) % Q) @ pows
                psi_quot += psi_but[sh]
            psi_quot /= float(Q)
            pq_Z = psi_quot[Z_mask]
            n_zero = int(np.sum(pq_Z < 1e-12))
            n_gt1 = int(np.sum(pq_Z > 1.0))
            max_pq_Z = float(np.max(pq_Z))
            pq_0 = float(psi_quot[0])
            # Also check if u is in Z(M)!
            u_idx = int(u @ pows)
            u_in_Z = bool(Z_mask[u_idx])
            print(
                f"  t={t} (r={r}) Shear #{cnt} u={u.tolist()}: |Z|={int(np.sum(Z_mask)):4d}, "
                f"Z_com(pq=0)={n_zero:4d}, Z(pq>1)={n_gt1:4d}, "
                f"pq(0)={pq_0:.4f} (vbar^t/7={VBAR7**t/7:.4f}), max_Z pq={max_pq_Z:.4f}, u_in_Z={u_in_Z}"
            )
            if cnt >= 5:
                break


if __name__ == "__main__":
    main()
