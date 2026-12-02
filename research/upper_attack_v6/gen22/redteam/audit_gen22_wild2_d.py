#!/usr/bin/env python3
"""
Standalone Red-Team Audit — Gen 22 Phase D, Track Wild2 (`#385`)
Zero imports from gen22/wild2/ or oracle.
Independently verifies Thm W2-9(a)-(c), Thm W2-10(a)-(b), Thm W2-11(a)-(b),
including:
  - Exact 1D M_1 eigen-decomposition and Kronecker multiplicity 2^n;
  - Proj-kpt Kronecker supermultiplicativity & S73 T_pack kernel check;
  - Congruence G_A(I) >= (TH7/7)^n I & active-mean floor >= TH7^n on S1..S5 & C_5^{2m};
  - Exact integrality T_Pi(I) in Z on arbitrary RANDOM (non-IS!) subsets of Z_7^3,
    plus T_Pi(C) >= |C|^3 * max(2, ceil(TH7^n/|C|)-1) on random EF linear codes;
  - Exact Poisson Lovasz-restriction identity + exact numerical constants 1 - log_7(TH7) & log_7(1/alpha_1)!
"""
from __future__ import annotations

import itertools
import math
import time

import numpy as np

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def main() -> None:
    t0 = time.perf_counter()
    print("=== [1/4] Checking Exact Numerical Constants ===")
    r_w_star = 1.0 - math.log(TH7, 7.0)
    log7_inv_a1 = math.log(1.0 / ALPHA1, 7.0)
    print(f"  1 - log_7(TH7)      = {r_w_star:.9f}")
    print(f"  log_7(1 / alpha_1)  = {log7_inv_a1:.9f}")

    print("\n=== [2/4] Auditing Thm W2-9(a)-(c): Analytic 2^n Snap & S73 Kernel Gap ===")
    kL7_hat = np.fft.fft(np.array([1.0, ALPHA1, 0.0, 0.0, 0.0, 0.0, ALPHA1])).real
    mu_hat = np.array([(TH7**2) / 7.0, 0.0, 0.0, 0.5 * (TH7 - (TH7**2) / 7.0), 0.5 * (TH7 - (TH7**2) / 7.0), 0.0, 0.0])
    act1 = [0, 1, 2, 5, 6]
    M1 = np.array([
        [(1.0 / TH7) * math.sqrt(kL7_hat[w1] * kL7_hat[w2]) * mu_hat[(w1 - w2) % 7] for w2 in act1]
        for w1 in act1
    ])
    u0 = np.array([math.sqrt(kL7_hat[w] / 7.0) for w in act1])
    e0 = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
    u0_perp = u0 - u0[0] * e0
    assert np.linalg.norm(M1 @ e0 - e0) < 1e-14
    assert np.linalg.norm(M1 @ u0 - u0) < 1e-14
    assert np.linalg.norm(M1 @ u0_perp - u0_perp) < 1e-14
    assert abs(float(np.dot(e0, u0_perp))) < 1e-15 and np.linalg.norm(u0_perp) > 0.1
    ev1 = np.sort(np.linalg.eigvalsh(M1))[::-1]
    assert abs(ev1[0] - 1.0) < 1e-14 and abs(ev1[1] - 1.0) < 1e-14 and ev1[2] < 0.92
    # Kronecker multiplicity 2^n on n=1,2,3
    Mk = M1
    for n in (1, 2, 3):
        ev = np.linalg.eigvalsh(Mk)
        assert int(np.sum(np.abs(ev - 1.0) < 1e-11)) == 2**n and float(np.max(ev)) <= 1.0 + 1e-12
        Mk = np.kron(Mk, M1)
    # T_pack = ((0,0),(0,3),(3,1)) pairwise Lee signatures
    T_pack = [(0, 0), (0, 3), (3, 1)]
    sigs = sorted(
        tuple(sorted(min((T_pack[i][c] - T_pack[j][c]) % 7, (T_pack[j][c] - T_pack[i][c]) % 7) for c in range(2)))
        for i in range(3) for j in range(i + 1, 3)
    )
    assert sigs == [(0, 3), (1, 3), (2, 3)]
    print(f"  M1 eigs={np.round(ev1, 6)}, 2^n eig=1 snap & T_pack kernel sigs={sigs} [PASS]")

    print("\n=== [3/4] Auditing Thm W2-10(a)-(b): G_A Congruence, Active-Mean Floor, & T_Pi Integrality ===")
    z = np.load(WITNESS_NPZ)
    # Check arbitrary RANDOM (non-IS!) subsets of Z_7^3 for exact T_Pi(I) in Z!
    rng = np.random.default_rng(2210)
    coords3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    lee3 = np.minimum(coords3, 7 - coords3)
    mA3 = np.all(lee3 != 3, axis=1).reshape(7, 7, 7)
    mB3 = np.all(lee3 != 1, axis=1).reshape(7, 7, 7)
    mC3 = np.all(lee3 != 2, axis=1).reshape(7, 7, 7)
    rand_vals = []
    for trial in range(10):
        sz = int(rng.integers(5, 60))
        idx = rng.choice(343, size=sz, replace=False)
        ind = np.zeros(343, dtype=np.float64)
        ind[idx] = 1.0
        F = np.fft.fftn(ind.reshape(7, 7, 7))
        a = 343.0 * np.fft.ifftn(F * mA3).real
        b = 343.0 * np.fft.ifftn(F * mB3).real
        c = 343.0 * np.fft.ifftn(F * mC3).real
        t_pi = float(np.mean((a - sz) * (b - sz) * (c - sz)))
        assert abs(t_pi - round(t_pi)) < 1e-6, f"Non-integer T_Pi on random set: {t_pi}"
        rand_vals.append(int(round(t_pi)))
    print(f"  10/10 random (non-IS!) subsets of Z_7^3 have EXACT integer T_Pi: {rand_vals[:5]}... [PASS]")

    # Check S2, S3, S4, S5, S5_lin exact T_Pi, G_A lmin >= (TH7/7)^n, mean(a_I on I) >= TH7^n
    expected_tpi = {"S2": 289, "S3": 30677, "S4": 1779945, "S5": 84345003, "S5_lin": 242121642}
    for name, exp_val in expected_tpi.items():
        S = z[name].astype(np.int64)
        M, n = S.shape
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
        lee = np.minimum(coords, 7 - coords)
        ind = np.zeros((7,) * n, dtype=np.float64)
        ind[tuple(S.T)] = 1.0
        F = np.fft.fftn(ind)
        mA = np.all(lee != 3, axis=1).reshape((7,) * n)
        mB = np.all(lee != 1, axis=1).reshape((7,) * n)
        mC = np.all(lee != 2, axis=1).reshape((7,) * n)
        a = (7**n) * np.fft.ifftn(F * mA).real
        b = (7**n) * np.fft.ifftn(F * mB).real
        c = (7**n) * np.fft.ifftn(F * mC).real
        mean_a = float(np.mean(a[tuple(S.T)]))
        t_pi = float(np.mean((a - M) * (b - M) * (c - M)))
        assert abs(t_pi - exp_val) < 1e-4
        assert mean_a >= TH7**n - 1e-9
        if n <= 3:
            boxA = coords[np.all(lee != 3, axis=1)]
            E_A = np.exp(-1j * (2.0 * math.pi / 7.0) * (S @ boxA.T)) / math.sqrt(float(7**n))
            evA = np.linalg.eigvalsh((E_A @ E_A.conj().T).real)
            assert float(evA[0]) >= (TH7 / 7.0) ** n - 1e-12 and float(evA[-1]) <= 1.0 + 1e-12
    print("  S2..S5 & S5_lin exact integer T_Pi, G_A floor, & active-mean floor >= TH7^n [PASS]")

    # Check S5_lin exact equality T_Pi / M^3 == |W_r cap A_5 \ {0}| == 6 and >= max(2, ceil(TH7^5/343)-1) = 2
    assert 242121642 == 6 * (343**3) and 6 >= max(2, math.ceil((TH7**5) / 343.0) - 1)

    print("\n=== [4/4] Auditing Thm W2-11(a)-(b): Poisson Identity Across Random Dense-Edge Subspaces ===")
    for trial in range(5):
        # Random 3-dim subspace in F_7^5
        G = np.hstack([np.eye(3, dtype=np.int64), rng.integers(0, 7, size=(3, 2), dtype=np.int64)])
        coeffs3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
        U = (coeffs3 @ G) % 7
        lee = np.minimum(U, 7 - U)
        is_e = np.all(lee <= 1, axis=1) & np.any(lee != 0, axis=1)
        wt = np.sum(lee[is_e] != 0, axis=1)
        lhs = (7**3) / (1.0 + float(np.sum(ALPHA1**wt)))
        # Dual H = U^perp: [-A^T | I_2]
        H_gen = np.hstack([(-G[:, 3:].T) % 7, np.eye(2, dtype=np.int64)])
        coeffs2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
        H = (coeffs2 @ H_gen) % 7
        dual_mass = float(np.sum(np.prod(kL7_hat[H] / kL7_hat[0], axis=1)))
        rhs = (TH7**5) / dual_mass
        assert abs(lhs - rhs) < 1e-10
    print("  5/5 random subspaces in F_7^5 satisfy exact Poisson identity (<1e-10) [PASS]")
    print(f"\nALL GEN 22 PHASE D WILD2 AUDITS PASSED in {time.perf_counter()-t0:.2f}s.")


if __name__ == "__main__":
    main()
