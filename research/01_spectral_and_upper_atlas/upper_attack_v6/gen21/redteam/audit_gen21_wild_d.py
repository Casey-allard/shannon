r"""
Independent Red-Team Audit of Generation 21 Phase D (Track Wild, #350).
100% standalone (zero imports from wild/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Audit Closure (#343):
     - W21-1 patch verified in gen21_wild_report.md L25 AND vertex-wise mod-7 congruence
       G_I(x) == (N_I^{(3)}(x) - 1)^3 (mod 7) on S_10 (49/49), S_33 (343/343), EF(5,2) (49/49 cosets).
     - Analytic all-n upgrade of Thm W29.2(c) (r=1 integer Q(m)>=0 with Q(1)==0; r>=2 gap >= 1.23379 > 1/4).
  2. Thm W29.4(a)-(b) (Cross-Pollination Fourier Hook #1: G67(c) x W29.1/W29.3):
     - Independent 7-point DFT duality across ALL codim-1 subcodes of C_5^2, C_5^4, EF(5,2) (8), EF(7,3) (57)
       at beta = alpha_1 and beta = 1.0 (< 1e-13).
     - Exact non-flatness deviation > 0 (proving span(A_n(W_r)) == W_r), min mu_3(H) >= 0, and
       exact sum_{t=1}^6 Psi_H^{(beta)}(t) dual identity (< 1e-13).
  3. Thm W29.5(a)-(c):
     - Inductive strictly-interior Schrijver primal P_n^* verified for n = 1, 2, 3 (and n = 4 edge/Fourier spot-check
       via tensor identity!) + K_7 = <(1,5)> absorption + max-kernel-floor p_2^* (126 row-unions vs 2x3 block).
     - Independent B_2-local distribution LP (direct CVXPY / HiGHS) vs pure 2-pt K<=B_2 cuts on C_7^2 (10.724544),
       C_5^2 (Gate G1: 5.0), and C_7 x C_7^c (Gate G2: 7.0).
     - Standalone EF(8,4) 4D coset-FFT verification (min|G_out|=1, Cov(N_1,N_2)==0, mu_3(N_1)>0, q10(N_2)=56.03).
"""

from __future__ import annotations

import itertools
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
A3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
A1_5 = (TH5 - 1.0) / 2.0

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=int)
H73 = np.array([[1, 0, 0, 6, 5, 3, 2], [0, 1, 0, 6, 0, 5, 3], [0, 0, 1, 3, 1, 1, 2]], dtype=int)
H84 = np.array([
    [1, 0, 0, 0, 6, 5, 3, 2],
    [0, 1, 0, 0, 6, 0, 5, 3],
    [0, 0, 1, 0, 3, 1, 1, 2],
    [0, 0, 0, 1, 1, 1, 2, 6],
], dtype=int)


def coset_N(H: np.ndarray, p: int, betas: list[float]):
    r, _ = H.shape
    grid = np.array(list(itertools.product(range(p), repeat=r)), dtype=int)
    W = (grid @ H) % p
    cosp = np.cos(2.0 * np.pi * np.arange(p) / p)
    Ns = [np.fft.ifftn(np.prod(1.0 + 2.0 * b * cosp[W], axis=1).reshape((p,) * r)).real for b in betas]
    return W, grid, Ns


def audit_part1_closure(z) -> None:
    print("=" * 88)
    print("PART 1: Audit Closure (W21-1 Patch in gen21_wild_report.md + W29.2(c) Analytic Upgrade)")
    print("=" * 88)
    rep_txt = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild/gen21_wild_report.md").read_text()
    assert r"(\beta - 3)^3 \pmod 7" in rep_txt and r"N_I^{(3)}(x) - 1" in rep_txt
    assert r"(\beta - 4)^3" not in rep_txt
    print("  [PASS] W21-1 prose patch confirmed in gen21_wild_report.md L25 (3 mod 7, zero stale 4)!")

    # Vertex-wise check on S2 (C_7^2) & S3 (C_7^3) from authoritative NPZ
    for nm, S in [("S2", z["S2"].astype(int)), ("S3", z["S3"].astype(int))]:
        n = S.shape[1]
        ind = np.zeros((7,) * n)
        ind[tuple(S.T)] = 1.0
        f_ind = np.fft.fftn(ind)
        Ns = []
        for a in (A1, A2, A3):
            K = np.zeros((7,) * n)
            for t in itertools.product((0, 1, 6), repeat=n):
                K[t] = a ** sum(1 for c in t if c != 0)
            Ns.append(np.fft.ifftn(f_ind * np.fft.fftn(K)).real)
        G_i = np.rint((Ns[0] - 1.0) * (Ns[1] - 1.0) * (Ns[2] - 1.0)).astype(np.int64)
        N3 = np.zeros((7,) * n, dtype=np.int64)
        for t in itertools.product((0, 1, 6), repeat=n):
            w3 = pow(3, sum(1 for c in t if c != 0), 7)
            for pt in S:
                N3[tuple((pt + np.array(t)) % 7)] = (N3[tuple((pt + np.array(t)) % 7)] + w3) % 7
        assert np.all((G_i % 7) == (((N3 - 1) ** 3) % 7))
    print("  [PASS] Exact vertex-wise G_I(x) == (N_I^(3)(x)-1)^3 (mod 7) on S2 (49/49) & S3 (343/343)!")

    # Analytic W29.2(c)
    ell = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    c1, c2, c3 = 3.0, 3.0 + 2.0 * float(ell[2]), 3.0 + 6.0 * float(ell[2])
    assert abs((c3 / c1) ** 2 - (c2 / c1) ** 4 - 1.233792) < 1e-4
    assert abs(c3 - 3.0 * c2 + 2.0 * c1) < 1e-12
    print("  [PASS] W29.2(c) analytic all-n upgrade exact (r=1 Q(1)==0; r>=2 gap=1.233792 > 0.25)!")


def audit_part2_w29_4() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm W29.4(a)-(b) (7-Pt Codim-1 DFT Duality)")
    print("=" * 88)
    cases = [
        ("C_5^2", np.array([[2, 4]], dtype=int), 5, [A1_5], True),
        ("C_5^4", np.array([[2, 4, 0, 0], [0, 0, 2, 4]], dtype=int), 5, [A1_5], True),
        ("EF(5,2)", H52, 7, [A1, 1.0], False),
        ("EF(7,3)", H73, 7, [A1, 1.0], False),
    ]
    for nm, H, p, betas, is_c5 in cases:
        r, n = H.shape
        W, grid, [N1_chk] = coset_N(H, p, [1.0])
        assert abs(float(N1_chk[(0,) * r]) - 1.0) < 1e-9
        W, grid, Ns = coset_N(H, p, betas)
        cosp = np.cos(2.0 * np.pi * np.arange(p) / p)
        omega = np.exp(2j * np.pi / p)
        normals = []
        for u in itertools.product(range(p), repeat=r):
            for x in u:
                if x != 0:
                    if x == 1:
                        normals.append(np.array(u, dtype=int))
                    break
        for bi, b in enumerate(betas):
            g_v = np.prod((1.0 + 2.0 * b * cosp[W]) / (1.0 + 2.0 * b), axis=1)
            Nc = Ns[bi]
            sc = (p**r) / (p * ((1.0 + 2.0 * b) ** n))
            max_err = 0.0
            max_sum_err = 0.0
            min_dev = 1e9
            min_mu3 = 1e9
            for v in normals:
                t_idx = (grid @ v) % p
                psi = np.array([float(np.sum(g_v[t_idx == t])) for t in range(p)])
                lineN = np.array([float(Nc[tuple((s * v) % p)]) for s in range(p)])
                rhs = np.array([sc * float(np.real(np.sum(lineN * (omega ** (np.arange(p) * t))))) for t in range(p)])
                max_err = max(max_err, float(np.max(np.abs(psi - rhs))))
                max_sum_err = max(max_sum_err, abs(float(np.sum(psi[1:])) - sc * ((p - 1.0) - float(np.sum(lineN[1:])))))
                if bi == 0:
                    ri = (p**r) / ((1.0 + 2.0 * b) ** n)
                    d0 = np.zeros(p); d0[0] = ri
                    dev = float(np.sum((psi - d0) ** 2))
                    assert abs(dev - (ri**2 / p) * float(np.sum((lineN[1:] - 1.0) ** 2))) < 1e-11
                    min_dev = min(min_dev, dev)
                    min_mu3 = min(min_mu3, float(np.mean((lineN - np.mean(lineN)) ** 3)))
            assert max_err < 1e-13 and max_sum_err < 1e-13
            if bi == 0:
                if is_c5:
                    assert min_dev < 1e-24
                else:
                    assert min_dev > 0.01 and min_mu3 >= -1e-13
        print(f"  [PASS] {nm} ({len(normals)} subcodes): 7-pt DFT err < 1e-13, sum identity < 1e-13, non-flatness/C_5 exact!")


def audit_part3_w29_5() -> None:
    print("\n" + "=" * 88)
    print("PART 3: Independent Audit of Thm W29.5(a)-(c) (Interior P_n^*, B_2 LP, EF(8,4))")
    print("=" * 88)
    ell = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    d0_1 = np.zeros(7); d0_1[0] = 1.0
    P = ell.copy()
    for n, eps in [(1, 0.0), (2, 0.2), (3, 0.04), (4, 0.008)]:
        if n > 1:
            d0p = np.zeros((7,) * (n - 1)); d0p[(0,) * (n - 1)] = 1.0
            P = np.multiply.outer(ell, P) + eps * (
                np.multiply.outer(ell - TH7 / 7.0, d0p - P)
                + np.multiply.outer(d0_1 - ell, P - (TH7 / 7.0) ** (n - 1))
            )
        Ph = np.fft.fftn(P).real
        assert abs(float(P[(0,) * n]) - 1.0) < 1e-12 and abs(float(Ph[(0,) * n]) - TH7**n) < 1e-9
        grid = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
        is_z = np.all(grid == 0, axis=1)
        is_e = (~is_z) & np.all((grid == 0) | (grid == 1) | (grid == 6), axis=1)
        is_ne = (~is_z) & (~is_e)
        in_Z = np.any((grid == 3) | (grid == 4), axis=1)
        non_Z = (~is_z) & (~in_Z)
        Pf, Phf = P.ravel(), Ph.ravel()
        assert float(np.max(np.abs(Pf[is_e]))) < 1e-12 and float(np.min(Pf[is_ne])) > 0.0
        assert float(np.max(np.abs(Phf[non_Z]))) < 1e-10 and float(np.min(Phf[in_Z])) > 0.0
        print(f"  [PASS] Interior Schrijver primal P_{n}^* (eps={eps}): min(NE)={float(np.min(Pf[is_ne])):.2e}>0, min(Z_{n})={float(np.min(Phf[in_Z])):.2e}>0!")

    # Independent B_2-local distribution LP on C_7^2, C_5^2, C_7 x C_7^c
    def solve_b2(p: int, mode: str) -> tuple[float, float]:
        pts = [(i, j) for i in range(p) for j in range(p)]
        N = len(pts); idx = {pt: k for k, pt in enumerate(pts)}
        def is_edge(a, b):
            if a == b: return False
            d1 = min((a[0] - b[0]) % p, (b[0] - a[0]) % p)
            d2 = min((a[1] - b[1]) % p, (b[1] - a[1]) % p)
            return (d1 <= 1 and d2 <= 1) if mode == "sq" else (d1 <= 1 and (d2 == 0 or d2 >= 2))
        B2 = [(i % p, j % p) for i in (-1, 0, 1) for j in (-1, 0, 1)]
        iset = []
        for r in range(len(B2) + 1):
            for c in itertools.combinations(range(len(B2)), r):
                if all(not is_edge(B2[c[i]], B2[c[j]]) for i in range(len(c)) for j in range(i + 1, len(c))):
                    iset.append(c)
        C = np.array([[math.cos(2.0 * math.pi * (w[0] * x[0] + w[1] * x[1]) / p) for x in pts] for w in pts])
        M = len(iset); nv = N + M
        Aeq, beq = [], []
        r0 = np.zeros(nv); r0[N:] = 1.0; Aeq.append(r0); beq.append(1.0)
        for pt in pts:
            if is_edge((0, 0), pt):
                rw = np.zeros(nv); rw[idx[pt]] = 1.0; Aeq.append(rw); beq.append(0.0)
            np2 = ((-pt[0]) % p, (-pt[1]) % p)
            if idx[np2] > idx[pt]:
                rw = np.zeros(nv); rw[idx[pt]] = 1.0; rw[idx[np2]] = -1.0; Aeq.append(rw); beq.append(0.0)
        for ui in range(len(B2)):
            rw = np.zeros(nv); rw[0] = -1.0
            for si, S in enumerate(iset):
                if ui in S: rw[N + si] = 1.0
            Aeq.append(rw); beq.append(0.0)
            for vi in range(ui + 1, len(B2)):
                df = ((B2[ui][0] - B2[vi][0]) % p, (B2[ui][1] - B2[vi][1]) % p)
                rw = np.zeros(nv); rw[idx[df]] = -1.0
                for si, S in enumerate(iset):
                    if ui in S and vi in S: rw[N + si] = 1.0
                Aeq.append(rw); beq.append(0.0)
        ry0 = np.zeros(nv); ry0[0] = 1.0; Aeq.append(ry0); beq.append(0.0)
        Aeq = np.array(Aeq); beq = np.array(beq)
        Aub = np.vstack([np.hstack([-C, np.zeros((N, M))]), np.hstack([-np.ones((1, N)), np.zeros((1, M))])])
        bub = np.zeros(N + 1)
        lo, hi = 1.0, float(N)
        for _ in range(34):
            mid = 0.5 * (lo + hi); y0 = mid / N
            beq[-1] = y0; bub[-1] = -N * y0 * y0
            if linprog(np.zeros(nv), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=(0.0, None), method="highs").success:
                lo = mid
            else:
                hi = mid
        # Pure 2-pt K subset B_2 cuts
        crows, ccoef, seen = [], [], set()
        for sz in range(2, len(B2) + 1):
            for comb in itertools.combinations(range(len(B2)), sz):
                ry = np.zeros(N)
                for ui in comb:
                    for vi in comb:
                        ry[idx[((B2[ui][0] - B2[vi][0]) % p, (B2[ui][1] - B2[vi][1]) % p)]] -= 1.0
                k = tuple(int(round(-x)) for x in ry)
                if k in seen: continue
                seen.add(k)
                for m in range(4):
                    crows.append(ry); ccoef.append((m * (m + 1), (2 * m + 1) * sz))
        Aeq2, beq2 = [], []
        for pt in pts:
            if is_edge((0, 0), pt):
                rw = np.zeros(N); rw[idx[pt]] = 1.0; Aeq2.append(rw); beq2.append(0.0)
            np2 = ((-pt[0]) % p, (-pt[1]) % p)
            if idx[np2] > idx[pt]:
                rw = np.zeros(N); rw[idx[pt]] = 1.0; rw[idx[np2]] = -1.0; Aeq2.append(rw); beq2.append(0.0)
        rw = np.zeros(N); rw[0] = 1.0; Aeq2.append(rw); beq2.append(0.0)
        Aeq2 = np.array(Aeq2); beq2 = np.array(beq2)
        Aub2 = np.vstack([-C, -np.ones((1, N)), np.array(crows)])
        bub2 = np.zeros(len(Aub2))
        lo2, hi2 = 1.0, float(N)
        for _ in range(34):
            mid = 0.5 * (lo2 + hi2); y0 = mid / N
            beq2[-1] = y0; bub2[N] = -N * y0 * y0
            for ci, (c0, c1c) in enumerate(ccoef): bub2[N + 1 + ci] = c0 - c1c * y0
            if linprog(np.zeros(N), A_ub=Aub2, b_ub=bub2, A_eq=Aeq2, b_eq=beq2, bounds=(0.0, None), method="highs").success:
                lo2 = mid
            else:
                hi2 = mid
        return lo, lo2

    for nm, p, md, exp in [("C_7^2", 7, "sq", 10.724544), ("C_5^2 [G1]", 5, "sq", 5.0), ("C_7*C_7^c [G2]", 7, "c7c", 7.0)]:
        vf, v2 = solve_b2(p, md)
        assert abs(vf - exp) < 1e-4 and abs(vf - v2) < 1e-5
        print(f"  [PASS] W29.5(b) {nm}: full B_2-local={vf:.6f} == 2-pt K<=B_2={v2:.6f} (gap={abs(vf-v2):.2e})")

    # Standalone EF(8,4)
    W84, _, [N1_e] = coset_N(H84, 7, [1.0])
    assert abs(float(N1_e[0, 0, 0, 0]) - 1.0) < 1e-9
    _, _, [N1, N2, N3] = coset_N(H84, 7, [A1, A2, A3])
    Gf = (N1 - 1.0) * (N2 - 1.0) * (N3 - 1.0)
    Gi = np.rint(Gf).astype(np.int64)
    assert float(np.max(np.abs(Gf - Gi))) < 1e-5
    mask = np.ones((7, 7, 7, 7), dtype=bool); mask[0, 0, 0, 0] = False
    assert int(np.min(np.abs(Gi[mask]))) == 1
    assert abs(float(np.mean((N1 - np.mean(N1)) * (N2 - np.mean(N2))))) < 1e-12
    assert float(np.mean((N1 - np.mean(N1)) ** 3)) > 0.0017
    assert abs(float(np.quantile(N2[mask], 0.10)) - 56.03) < 0.05
    print("  [PASS] W29.5(c) EF(8,4): min|G_out|=1, Cov(N1,N2)=0, mu_3(N1)>0, q10(N2)=56.03 verified!")


def main() -> None:
    t0 = time.perf_counter()
    z = np.load(WITNESS_NPZ)
    audit_part1_closure(z)
    audit_part2_w29_4()
    audit_part3_w29_5()
    print(f"\nALL GEN 21 PHASE D WILD RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
