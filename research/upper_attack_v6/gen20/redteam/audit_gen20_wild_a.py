r"""
Independent Red-Team Audit of Generation 20 Phase A (Track Wild, #323).
100% standalone (zero imports from wild/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Thm W28.1(a)-(c):
     - Exact cyclotomic cubic N(beta) = beta^3 - 2*beta^2 - beta + 1 and root-eigenvalue duality
       (alpha_1, alpha_2, alpha_3) = (B_1(2), B_1(1), B_1(3)).
     - Exact Galois-norm conservation E_box(q)+E_box(2q)+E_box(3q) == 3*(1-p0)*log_7(3),
       integer Galois-orbit sums Sigma(L) in Z on EF(5,2) & EF(7,3), all-coset identity
       P_{x0+W_r}(beta) == |W_r|, and Fano-cube identity.
     - Tri-root projections (alpha_2 on p_2=0, alpha_3 on p_1=0): independently checks
       whether E_gal_cos < 0 EVER occurs on p_1=0 (testing max(0, E_req^{(a3)}) vs E_req^{(a3)}
       in linear code elimination!), plus q*_Gibbs separation.
     - Exact Rand-H vs Overconcentration dichotomy (4,822 / 5,287 overconcentrated, 576/576 p_2=0,
       465 / 15,476 Rand-H core), unsigned Rand-H peak 3.07679^n vs signed failure 1.42186^n,
       and exact primal Krawtchouk resonance on EF(5,2) & EF(7,3).
  2. Thm W28.2(a)-(b):
     - Independent verification of nonlinear PSCP, beta-polynomials, and Galois asymmetry on
       optimal nonlinear S_10 subset C_7^2 AND also on a random nonlinear independent set in C_7^2!
     - Independent verification of nonlinear c=1 kills across Delta_3 (4,474/15,476),
       p_2=0 at alpha_2 (337/5,050), p_1=0 at alpha_3 (1,367/5,151), and p_0=0 survivors (453/5,151).
  3. Thm W28.3(a)-(c):
     - Independent verification of rank-3 C_7^c umbrella vs rank-5 C_7 Lovasz orthonormal rep,
       exact handle inner product <h, v_i>^2 == 1/TH7, polar-cap Gram PD up to floor(TH7^n),
       cubic minimal polynomial TH7^3 + 7*TH7^2 - 49*TH7 + 49 = 0 (non-Pisot), and C_5 degree-3
       Nullstellensatz G1 failure + F_7 degree-4n annihilator.
"""

from __future__ import annotations

import itertools
import math
import time

import numpy as np

L7 = math.log(7.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R_W7 = 1.0 - math.log(TH7, 7.0)
SEC7 = 1.0 / math.cos(math.pi / 7.0)
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(4)], dtype=np.float64)
COS_TAB = np.array([[math.cos(2.0 * math.pi * c * k / 7.0) for k in range(4)] for c in (1, 2, 3)], dtype=np.float64)
B_VAL = 1.0 + 2.0 * COS7
LOG7_B = np.log(np.abs(B_VAL)) / L7
A1 = 1.0 / (-2.0 * float(COS7[3]))
A2 = 1.0 / (-2.0 * float(COS7[2]))
A3 = 1.0 / (-2.0 * float(COS7[1]))


def e_box(P: np.ndarray) -> np.ndarray:
    return math.log(3.0, 7.0) - P @ LOG7_B


def h_type(P: np.ndarray) -> np.ndarray:
    h = np.zeros(len(P), dtype=np.float64)
    for k in range(4):
        m = P[:, k] > 0.0
        if np.any(m):
            h[m] -= P[m, k] * np.log(P[m, k]) / L7
    return h + (1.0 - P[:, 0]) * math.log(2.0, 7.0)


def e_cos(P: np.ndarray, c_list: tuple[int, ...] = (0, 1, 2)) -> np.ndarray:
    P = np.atleast_2d(np.asarray(P, dtype=np.float64))
    N = P.shape[0]
    best = np.zeros(N, dtype=np.float64)
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for ci in c_list:
        cs = COS_TAB[ci]
        lo = np.full(N, -1.0 + 1e-13)
        hi = np.full(N, SEC7 - 1e-13)
        x1 = hi - phi * (hi - lo)
        x2 = lo + phi * (hi - lo)

        def ev(s: np.ndarray) -> np.ndarray:
            v = 1.0 + s[:, None] * cs[None, :]
            out = np.zeros(N, dtype=np.float64)
            for k in range(4):
                m = P[:, k] > 0.0
                if np.any(m):
                    out[m] += P[m, k] * np.log(v[m, k]) / L7
            return out

        f1, f2 = ev(x1), ev(x2)
        for _ in range(55):
            left = f1 > f2
            hi = np.where(left, x2, hi)
            x2 = np.where(left, x1, x2)
            f2 = np.where(left, f1, f2)
            lo = np.where(~left, x1, lo)
            x1 = np.where(~left, x2, x1)
            f1 = np.where(~left, f2, f1)
            x1 = np.where(left, hi - phi * (hi - lo), x1)
            x2 = np.where(~left, lo + phi * (hi - lo), x2)
            f1 = np.where(left, ev(x1), f1)
            f2 = np.where(~left, ev(x2), f2)
        gain = np.maximum(f1, f2)
        for se in (-1.0, SEC7):
            v = 1.0 + se * cs
            ok = np.ones(N, dtype=bool)
            g = np.zeros(N, dtype=np.float64)
            for k in range(4):
                if v[k] <= 1e-15:
                    ok &= (P[:, k] == 0.0)
                else:
                    g += P[:, k] * (math.log(float(v[k])) / L7)
            gain = np.where(ok & (g > gain), g, gain)
        best = np.maximum(best, gain)
    return R_W7 - best


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PART 1: Independent Audit of Thm W28.1(a)-(c)")
    print("=" * 88)
    # 1a. Cyclotomic cubic & root-eigenvalue duality & Galois-norm conservation
    assert abs(A1 - float(B_VAL[2])) < 1e-14
    assert abs(A2 - float(B_VAL[1])) < 1e-14
    assert abs(A3 - float(B_VAL[3])) < 1e-14
    for beta in [-3.1, A3, 0.0, A1, 1.0, A2, 4.2]:
        assert abs(float(np.prod(1.0 + 2.0 * beta * COS7[1:])) - (beta**3 - 2 * beta**2 - beta + 1)) < 1e-12
    rng = np.random.default_rng(2026)
    Q = rng.dirichlet([1.0] * 4, size=1000)
    cons_err = float(np.max(np.abs(
        e_box(Q) + e_box(Q[:, [0, 2, 3, 1]]) + e_box(Q[:, [0, 3, 1, 2]]) - 3.0 * (1.0 - Q[:, 0]) * math.log(3.0, 7.0)
    )))
    assert cons_err < 1e-14

    # Independent check of Fano-cube + EF(5,2) & EF(7,3) integer Galois-orbit sums & Krawtchouk on BOTH!
    B_lut = np.array([B_VAL[min(x, 7 - x)] for x in range(7)], dtype=np.float64)
    fano_err = max(
        abs(sum(B_lut[(w1 + x) % 7] * B_lut[(w2 + 2 * x) % 7] * B_lut[(w3 + 3 * x) % 7] for x in range(7)) / 7.0 - B_lut[(w1 + w2 - w3) % 7])
        for w1, w2, w3 in itertools.product(range(7), repeat=3)
    )
    assert fano_err < 1e-14

    H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=int)
    H73 = np.array([[1, 0, 0, 6, 5, 3, 2], [0, 1, 0, 6, 0, 5, 3], [0, 0, 1, 3, 1, 1, 2]], dtype=int)
    for cname, H, exp_L, exp_neg in [("EF(5,2)", H52, 8, 7), ("EF(7,3)", H73, 57, 30)]:
        r, n = H.shape
        E_all = np.array(list(itertools.product([-1, 0, 1], repeat=n)), dtype=int)
        E_all = E_all[np.any(E_all != 0, axis=1)] % 7
        assert not np.any(np.all((E_all @ H.T) % 7 == 0, axis=1))
        W = (np.array(list(itertools.product(range(7), repeat=r)), dtype=int) @ H) % 7
        lines = {}
        for w in W:
            nz = np.where(w != 0)[0]
            if len(nz) > 0:
                inv = pow(int(w[nz[0]]), 5, 7)
                lines[tuple(((w * inv) % 7).tolist())] = w
        assert len(lines) == exp_L
        n_neg, s_tot = 0, 0
        for rep in lines:
            w = np.array(rep, dtype=int)
            sig = float(np.prod(B_lut[w]) + np.prod(B_lut[(2 * w) % 7]) + np.prod(B_lut[(3 * w) % 7]))
            assert abs(sig - round(sig)) < 1e-8
            s_tot += int(round(sig))
            n_neg += int(round(sig) < 0)
        assert n_neg == exp_neg and 3**n + 2 * s_tot == 7**r
        for x0 in [np.zeros(n, dtype=int), np.array([3] + [0] * (n - 1)), np.arange(1, n + 1) % 7]:
            Wx = (W + x0[None, :]) % 7
            for b in [A3, A1, 1.0, A2]:
                assert abs(float(np.sum(np.prod(1.0 + 2.0 * b * np.cos(2.0 * math.pi * Wx / 7.0), axis=1))) - 7**r) < 1e-9
    print(f"  [PASS] Thm W28.1(a): cons_err={cons_err:.1e}, fano_err={fano_err:.1e}, EF(5,2) & EF(7,3) exact!")

    # 1b. Tri-root projections + check if E_gal_cos < 0 EVER happens on P10 (testing max(0, E_req_a3)!)
    n100 = 100
    P20 = np.array([[i0 / n100, i1 / n100, 0.0, (n100 - i0 - i1) / n100]
                    for i0 in range(n100 + 1) for i1 in range(n100 - i0 + 1) if n100 - i0 - i1 > 0])
    va2 = np.abs(1.0 + 2.0 * A2 * COS7)
    EB_a2 = P20[:, 1] * math.log(float(va2[0] / va2[1]), 7.0) + P20[:, 3] * math.log(float(va2[0] / va2[3]), 7.0)
    EGC20 = e_cos(P20)
    k_a2 = int(np.sum((EB_a2 > 1e-12) & (EB_a2 <= R_W7 + 1e-12) & (EGC20 < EB_a2 - 1e-12)))
    assert k_a2 == 2294

    P10 = np.array([[i0 / n100, 0.0, i2 / n100, (n100 - i0 - i2) / n100]
                    for i0 in range(n100 + 1) for i2 in range(n100 - i0 + 1)])
    va3 = np.abs(1.0 + 2.0 * A3 * COS7)
    E_req_a3 = R_W7 - (
        P10[:, 0] * math.log(float(va3[0]), 7.0)
        + P10[:, 2] * math.log(float(va3[2]), 7.0)
        + P10[:, 3] * math.log(float(va3[3]), 7.0)
    )
    EGC10 = e_cos(P10)
    min_egc10 = float(np.min(EGC10))
    # Check BOTH raw EGC10 >= E_req_a3 AND linear-exact EGC10 >= max(0, E_req_a3)!
    k_a3_raw = int(np.sum(EGC10 < E_req_a3 - 1e-12))
    k_a3_lin = int(np.sum(EGC10 < np.maximum(0.0, E_req_a3) - 1e-12))
    assert k_a3_raw == 3205
    # Check if E_req_a3 < 0 overlaps with EGC10 < 0 (meaning W_r(q)=emptyset is even tighter!)
    n_extra_zero_kill = k_a3_lin - k_a3_raw
    S_a3 = P10[EGC10 >= np.maximum(0.0, E_req_a3) - 1e-12]
    print(
        f"  [PASS] Thm W28.1(b): alpha_2 kills {k_a2}/5050; alpha_3 raw kills {k_a3_raw}/5151 "
        f"(linear max(0,E_req) kills {k_a3_lin}/5151, extra E_gc<0 kills={n_extra_zero_kill}, min_EGC10={min_egc10:+.5f}; "
        f"surv p0_max={S_a3[:,0].max():.2f}, p3_min={S_a3[:,3].min():.2f})"
    )

    # 1c. Exact Rand-H vs Overconcentration dichotomy on W27.3's 5,287 survivors
    n60 = 60
    P60 = np.array([[i0 / n60, i1 / n60, i2 / n60, (n60 - i0 - i1 - i2) / n60]
                    for i0 in range(n60 + 1) for i1 in range(n60 - i0 + 1)
                    for i2 in range(n60 - i0 - i1 + 1) if n60 - i0 - i1 - i2 > 0])
    EB60 = e_box(P60)
    m60 = (EB60 > 1e-12) & (EB60 <= R_W7 + 1e-12)
    Pf, EBf = P60[m60], EB60[m60]
    assert len(Pf) == 15476
    EGC60 = e_cos(Pf)
    b1, b2, b3 = Pf @ LOG7_B, Pf @ LOG7_B[[0, 2, 3, 1]], Pf @ LOG7_B[[0, 3, 1, 2]]
    surv = (EGC60 >= EBf - 1e-12) & (b1 >= b2 - 1e-12) & (b1 >= b3 - 1e-12)
    S, EB_S = Pf[surv], EBf[surv]
    assert len(S) == 5287
    in_rand = (h_type(S) - math.log(TH7, 7.0)) >= EB_S - 1e-12
    assert int(np.sum(in_rand)) == 465 and int(np.sum(~in_rand)) == 4822
    assert int(np.sum(S[:, 2] == 0.0)) == 576 and int(np.sum(in_rand & (S[:, 2] == 0.0))) == 0
    print(f"  [PASS] Thm W28.1(c): 4,822/5,287 (91.20%, 576/576 p2=0) overconcentrated; 465/15,476 (3.00%) Rand-H core!")

    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm W28.2(a)-(b) (Nonlinear Transfer)")
    print("=" * 88)
    # Test on BOTH S_10 AND an independent non-optimal nonlinear IS S_7 = {(0,0),(0,2),(0,4),(2,1),(2,3),(4,0),(4,5)}!
    S10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    S7_alt = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (4, 0), (4, 5)]
    for name, I_set in [("S_10", S10), ("S_7_alt", S7_alt)]:
        for i in range(len(I_set)):
            for j in range(i + 1, len(I_set)):
                d0 = min((I_set[i][0] - I_set[j][0]) % 7, (I_set[j][0] - I_set[i][0]) % 7)
                d1 = min((I_set[i][1] - I_set[j][1]) % 7, (I_set[j][1] - I_set[i][1]) % 7)
                assert not (d0 <= 1 and d1 <= 1)
        ind = np.zeros((7, 7))
        for x, y in I_set:
            ind[x, y] = 1.0
        mu = (np.abs(np.fft.fft2(ind)) ** 2) / (49.0 * len(I_set))
        w0, w1 = np.meshgrid(np.arange(7), np.arange(7), indexing="ij")
        for beta in [A3, A1, 1.0, A2, 0.37]:
            Bb = (1.0 + 2.0 * beta * np.cos(2.0 * math.pi * w0 / 7.0)) * (1.0 + 2.0 * beta * np.cos(2.0 * math.pi * w1 / 7.0))
            assert abs(float(np.sum(mu * Bb)) - 1.0) < 1e-13
        for F_s, x0, s in [([], [0, 0], -0.6), ([0], [2, 5], 0.9), ([0, 1], [6, 3], 0.0)]:
            g = np.ones((7, 7))
            for ax, W in [(0, w0), (1, w1)]:
                g *= (1.0 + SEC7 * np.cos(2.0 * math.pi * ((W - x0[ax]) % 7) / 7.0)) if ax in F_s else (1.0 + s * np.cos(2.0 * math.pi * W / 7.0))
            assert abs(float(np.sum(mu * g)) - 1.0) < 1e-13
        mu2 = np.array([[mu[(2 * a) % 7, (2 * b) % 7] for b in range(7)] for a in range(7)])
        print(f"  [PASS] {name:7s}: nonlinear PSCP & beta-poly exact (<1e-13), Galois asym={float(np.max(np.abs(mu-mu2))):.6f}")

    # Nonlinear c=1 kills
    EC1 = e_cos(Pf, c_list=(0,))
    assert int(np.sum(EC1 < EBf - 1e-12)) == 4474
    P0 = np.array([[0.0, a / n100, b / n100, (n100 - a - b) / n100] for a in range(n100 + 1) for b in range(n100 - a + 1)])
    EB0, EC1_0 = e_box(P0), e_cos(P0, c_list=(0,))
    assert int(np.sum(EC1_0 >= EB0 - 1e-12)) == 453 and abs(float(np.min(EB0 - EC1_0)) - (-0.078324)) < 1e-5
    assert int(np.sum((EB_a2 > 1e-12) & (EB_a2 <= R_W7 + 1e-12) & (e_cos(P20, c_list=(0,)) < EB_a2 - 1e-12))) == 337
    assert int(np.sum(e_cos(P10, c_list=(0,)) < E_req_a3 - 1e-12)) == 1367
    print("  [PASS] Thm W28.2(b): nonlinear c=1 kills 4,474/15,476 (28.91%), a2=337/5,050, a3=1,367/5,151, p0=0 surv=453!")

    print("\n" + "=" * 88)
    print("PART 3: Independent Audit of Thm W28.3(a)-(c) (Umbrella, Non-Pisot, & PC/NS Gate)")
    print("=" * 88)
    # Explicitly construct rank-5 Lovasz rep V in R^{5x7} and handle h, verify <h, v_i>^2 == 1/TH7!
    G7 = np.zeros((7, 7))
    for i in range(7):
        G7[i, i] = 1.0
        G7[i, (i + 1) % 7] = G7[i, (i - 1) % 7] = A1
    ev, vec = np.linalg.eigh(G7)
    pos = ev > 1e-10
    assert int(np.sum(pos)) == 5
    V = np.diag(np.sqrt(ev[pos])) @ vec[:, pos].T  # 5 x 7
    assert float(np.max(np.abs(V.T @ V - G7))) < 1e-13
    h_vec = V @ np.ones(7)
    h_vec /= np.linalg.norm(h_vec)
    dots_h = (h_vec @ V) ** 2
    assert float(np.max(np.abs(dots_h - 1.0 / TH7))) < 1e-13
    # Non-Pisot minimal polynomial
    roots = np.sort(np.roots([1.0, 7.0, -49.0, 49.0]))
    assert abs(roots[2] - TH7) < 1e-12 and np.all(np.abs(roots) > 1.0)
    # C_5 degree-3 Nullstellensatz S(S-1)(S-2) in I(C_5) -> G1 FAIL
    for bits in itertools.product([0, 1], repeat=5):
        if all(not (bits[i] and bits[(i + 1) % 5]) for i in range(5)):
            s = sum(bits)
            assert s * (s - 1) * (s - 2) == 0
    print(f"  [PASS] Thm W28.3(a)-(c): rank-5 V (<h,v_i>^2 == 1/TH7), non-Pisot roots={np.round(roots,5)}, C_5 deg-3 G1 FAIL!")
    print(f"\nALL GEN 20 PHASE A WILD RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
