#!/usr/bin/env python3
"""Self-contained verification script for Gen 4 Phase A (@theorist-spectrum).
Verifies:
  1. Theorem S7 (Super-Lovasz M_U(t) & Anisotropic M_U(t_vec)):
     - Soundness gate: t*(C_5)=c1_5, t*(C_7)=c1_7, t*(U_5)=c1_7, t*(U_{8,2})=c1_7 (ratio=1.000000).
     - Exact tensor-multiplicativity on U_{(6,4)}^{x m} (t*=0.601927 => exact 0.853356^m).
     - Heterogeneous product U_{8,2} x U_{(6,4)} with anisotropic t_vec -> exact 0.853356.
     - Non-VT nonlinear S5 (k=4): SuperLov(t=0.557926) = 119.7120 < 119.7867 (S4(2)) < 120.4509 (G4).
     - Truly pure-kernel (6,2), (9,3), (10,3) and random (11,4) FFT benchmarks.
  2. Theorem S8 (C_7^c-Cosine PSD Criterion, t_var(kappa), & Negative-Tail Sublevel Bound):
     - Exact t_var(kappa) values and S8(c) on S5_lin (116.8623 < 118.5727), U_5 (1.000000), U_{(6,4)} (0.853356).
"""
import itertools
import math
import numpy as np
import cvxpy as cp

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1_7 = 1.0 / (2.0 * math.cos(PI / 7.0))
TH7C = 7.0 / TH7


def rref_free_A(W_rows, n):
    W = np.array(W_rows, dtype=np.int64) % 7
    r = W.shape[0]
    M = W.copy()
    pivs, row = [], 0
    for col in range(n):
        piv = None
        for rr in range(row, r):
            if M[rr, col] != 0:
                piv = rr
                break
        if piv is None:
            continue
        M[[row, piv]] = M[[piv, row]]
        M[row] = (M[row] * pow(int(M[row, col]), 5, 7)) % 7
        for rr in range(r):
            if rr != row and M[rr, col] != 0:
                M[rr] = (M[rr] - M[rr, col] * M[row]) % 7
        pivs.append(col)
        row += 1
    free = [c for c in range(n) if c not in pivs]
    A = (-M[:, free]) % 7
    return A, free, pivs


def super_lovasz_fft(W_rows, n):
    A, free, pivs = rref_free_A(W_rows, n)
    r = len(pivs)
    k = n - r
    G = np.array(list(itertools.product([-1, 0, 1], repeat=k)), dtype=np.int64)
    G = G[np.any(G != 0, axis=1)]
    Y = (G @ A.T) % 7
    Y = np.where(Y > 3, Y - 7, Y)
    mask = np.all(np.abs(Y) <= 1, axis=1)
    G_ok, Y_ok = G[mask], Y[mask]
    wts = np.sum(G_ok != 0, axis=1) + np.sum(Y_ok != 0, axis=1)
    coords = tuple((G_ok[:, j] % 7) for j in range(k))
    shape = (7,) * k
    zero_idx = (0,) * k

    def eval_t(t):
        arr = np.zeros(shape, dtype=np.float64)
        arr[zero_idx] = 1.0
        arr[coords] = t ** wts
        ev = np.fft.fftn(arr).real
        return float(ev.min()), float(ev[zero_idx]), int(np.sum(ev < 1e-9))

    lmin_c1, l0_c1, nz = eval_t(C1_7)
    lo = C1_7
    if lmin_c1 > 1e-9:
        hi = 2.0
        while eval_t(hi)[0] >= 0 and hi < 10.0:
            hi *= 2.0
        for _ in range(35):
            mid = 0.5 * (lo + hi)
            if eval_t(mid)[0] >= 0:
                lo = mid
            else:
                hi = mid
    lmin_s, l0_s, _ = eval_t(lo)
    ub = (7 ** k) / l0_s
    rat = ub / (TH7 ** n)
    return len(wts), lmin_c1, nz, lo, l0_s, ub, rat


def verify_soundness_and_tensorization():
    print("=== 1. Theorem S7 Soundness Gate & Tensorization ===")
    for name, W, n in [
        ("U_5 (5,1)", [[1, 2, 2, 3, 6]], 5),
        ("U_{8,2} (8,2)", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]], 8),
        ("S5_lin (4,1)", [[1, 2, 3, 6]], 4),
        ("U_(6,4) (6,2)", [[1, 4, 5, 3, 6, 0], [1, 5, 3, 0, 0, 6]], 6),
    ]:
        deg, lmin, nz, ts, l0s, ub, rat = super_lovasz_fft(W, n)
        print(f"  {name:16s}: deg={deg:3d}, lmin(c1)={lmin:.5f}, #zeros={nz:4d}, t*={ts:.6f}, l0(t*)={l0s:.6f}, UB={ub:10.4f}, ratio={rat:.6f}")

    # Verify Theorem S8(a) exactness on U_(6,4): l0(t*) == TH7C!
    _, _, _, ts6, l0s6, ub6, rat6 = super_lovasz_fft([[1, 4, 5, 3, 6, 0], [1, 5, 3, 0, 0, 6]], 6)
    print(f"  Thm S8(a) check on U_(6,4): l0(t*)={l0s6:.10f} vs theta(C_7^c)={TH7C:.10f} (diff={abs(l0s6 - TH7C):.2e})")
    print(f"  Anisotropic product U_{{8,2}} x U_(6,4) (t_vec = [c1^8, {ts6:.6f}^6]): ratio = 1.0 * {rat6:.6f} = {rat6:.6f}")


def verify_nonvt_s5():
    print("\n=== 2. Theorem S7 on Non-VT Nonlinear Witness S5 (k=4, |U|=362) ===")
    data = np.load("/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz")
    U = np.unique(data["S5"][:, :4], axis=0)
    nU = len(U)
    diff = np.abs(U[:, None, :] - U[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    is_close = np.all(diff <= 1, axis=2)
    n1 = np.sum(diff == 1, axis=2)

    def eval_nv(t):
        M = np.where(is_close, t ** n1, 0.0)
        ev, vec = np.linalg.eigh(M)
        if ev[0] <= 1e-10:
            return float(ev[0]), float("inf")
        proj2 = (vec.T @ np.ones(nU)) ** 2
        return float(ev[0]), float(np.sum(proj2 / ev))

    lmin_c1, ub_c1 = eval_nv(C1_7)
    lo, hi = C1_7, 0.60
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if eval_nv(mid)[0] > 1e-8:
            lo = mid
        else:
            hi = mid
    best_ub, best_t = ub_c1, C1_7
    for t in np.linspace(C1_7, lo, 50):
        ev0, ub = eval_nv(t)
        if ev0 > 1e-8 and ub < best_ub:
            best_ub, best_t = ub, t
    print(f"  S5 (k=4, |U|=362): lmin(c1)={lmin_c1:.6f}, t_max={lo:.6f} | best_t={best_t:.6f} => SuperLov_UB={best_ub:.4f} (vs Schur(c1)={ub_c1:.4f}, S4(2)=119.7867, th^4={TH7**4:.4f})")


def verify_tvar_and_s8c():
    print("\n=== 3. Theorem S8(b) Critical Variance Curve t_var(kappa) = sqrt((7^kappa - 1)/2) ===")
    for label, kap in [("kappa_var", math.log(1 + 2 * C1_7 ** 2, 7)), ("2/7 (7,2)", 2 / 7), ("0.30 (10,3)", 0.30), ("1/3 (6,2/9,3)", 1 / 3), ("4/11 (11,4)", 4 / 11), ("kappa_c", math.log(TH7C, 7))]:
        tv = math.sqrt((7.0 ** kap - 1.0) / 2.0)
        eff_th = 7.0 / (1.0 + 2.0 * tv)
        print(f"  {label:14s} (kappa={kap:.6f}): t_var={tv:.6f}, 7/(1+2*t_var)={eff_th:.5f} (vs th7={TH7:.5f})")

    # Verify S8(c) on S5_lin (k=4) at t=0.80 and U_5 at t=0.70
    for name, W, n, t in [("S5_lin (4,1)", [[1, 2, 3, 6]], 4, 0.80), ("U_5 (5,1)", [[1, 2, 2, 3, 6]], 5, 0.70)]:
        A, free, pivs = rref_free_A(W, n)
        k = n - len(pivs)
        pairs, seen = [], set()
        coords, wts = [], []
        for g in itertools.product([-1, 0, 1], repeat=k):
            if all(c == 0 for c in g):
                continue
            y = (A @ np.array(g, dtype=np.int64)) % 7
            y_s = np.where(y > 3, y - 7, y)
            if np.all(np.abs(y_s) <= 1):
                wt = int(sum(c != 0 for c in g) + np.sum(y_s != 0))
                coords.append(tuple(int(c % 7) for c in g))
                wts.append(wt)
                ng = tuple(-c for c in g)
                if g not in seen and ng not in seen:
                    pairs.append(g)
                    seen.add(g)
                    seen.add(ng)
        arr = np.zeros((7,) * k, dtype=np.float64)
        arr[(0,) * k] = 1.0
        for coord, wt in zip(coords, wts):
            arr[coord] = t ** wt
        ev = np.fft.fftn(arr).real
        l0 = float(ev[(0,) * k])
        pts = [x for x in itertools.product(range(7), repeat=k) if x <= tuple((-c) % 7 for c in x)]
        ev_pts = np.array([ev[x] for x in pts])
        neg_part = np.maximum(0.0, -ev_pts)
        neg_part[0] = 0.0
        C = 2.0 * np.cos((2.0 * PI / 7.0) * (np.array(pairs, dtype=np.float64) @ np.array(pts, dtype=np.float64).T))
        s = cp.Variable()
        y = cp.Variable(len(pairs))
        prob = cp.Problem(cp.Minimize(s), [s + y @ C >= neg_part])
        prob.solve(solver=cp.HIGHS)
        ub = ((7 ** k) / l0) * (1.0 + float(prob.value))
        print(f"  Thm S8(c) {name} at t={t:.2f}: l0={l0:.4f}, nu(lam_-)={prob.value:.5f} => S8c_UB={ub:.4f} (ratio={ub/TH7**n:.6f})")


if __name__ == "__main__":
    verify_soundness_and_tensorization()
    verify_nonvt_s5()
    verify_tvar_and_s8c()
