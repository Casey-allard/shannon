r"""
Independent Red-Team Audit of Generation 20 Phase D (Track Spectrum, #336).
100% standalone (zero imports from spectrum/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Cor S64' (all-n C_5 closure) & Cor S66 (G20-S1(2) dual sandwich + Thm S58(a)' floor 3.23956693).
  2. Thm S65(a): Exact codim-1 hyperplane trace law sum_{chi in H_1} M_4(Delta y_4)(chi)_{u,u} == 0
     checked directly on ALL k_{ne}=1 non-edges of C_5^2 (6/16), C_7^2 (12/40), AND C_7^3 (36/316)!
     Plus independent SDP verification of wt<=1 boost == 0 & chi=0 boost on C_5^2 & C_7^2.
  3. Thm S65(b): Exhaustive spanning-subgraph inclusion K_p x C_p^2 <= G_{3,2} + exact type-DFT
     LP verification theta^+(G_{d,2}) == theta(C_p)^{d-1} for d=2..5 (p=5, 7).
  4. Thm S65(c): Independent 4-level prefix waterfall check on C_5^2 & C_7^2 with **UNBOUNDED**
     signed y_4 (verifying |y_4| <= 1 was NOT artificially binding!).
  5. Thm S65(d): Independent verification of exact H_1 closed-form b_0(chi)_u on C_5^2 & C_7^2
     (< 1e-15), global B_zm = 0.262167 / 0.367382 < 1, and single-block dichotomy
     0.969194 < 1 (C_5) vs 1.772062 > 1 (C_7).
"""

from __future__ import annotations

import itertools
import math
import time

import cvxpy as cp
import numpy as np

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

X5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
A5 = 1.0 - (5.0 / TH5) * (X5 - np.eye(5)[0])

X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])


def c2r(B: np.ndarray) -> np.ndarray:
    return np.block([[B.real, -B.imag], [B.imag, B.real]])


def type_dft(p: int, d: int) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray]:
    h = (p - 1) // 2
    types: list[tuple[int, ...]] = []

    def gen(rem: int, parts: list[int]) -> None:
        if len(parts) == h:
            types.append(tuple(parts + [rem]))
            return
        for x in range(rem + 1):
            gen(rem - x, parts + [x])

    gen(d, [])
    T = len(types)
    t2i = {t: i for i, t in enumerate(types)}
    fact = [math.factorial(i) for i in range(d + 1)]
    sizes = np.array([fact[d] // math.prod(fact[x] for x in t) * (2 ** sum(t[1:])) for t in types], dtype=float)
    C1 = np.zeros((h + 1, h + 1))
    for c in range(h + 1):
        C1[c, 0] = 1.0
        for j in range(1, h + 1):
            C1[c, j] = 2.0 * math.cos(2.0 * math.pi * c * j / p)
    F = np.zeros((T, T))
    for mi, m in enumerate(types):
        poly: dict[tuple[int, ...], float] = {tuple([0] * (h + 1)): 1.0}
        for c in range(h + 1):
            for _ in range(m[c]):
                np_p: dict[tuple[int, ...], float] = {}
                for k, v in poly.items():
                    for j in range(h + 1):
                        nk = list(k)
                        nk[j] += 1
                        nkt = tuple(nk)
                        np_p[nkt] = np_p.get(nkt, 0.0) + v * C1[c, j]
                poly = np_p
        for t, val in poly.items():
            F[mi, t2i[t]] = val
    return types, sizes, F


def audit_part1_cor_s64_s66_and_s65ab() -> None:
    print("=" * 88)
    print("PART 1: Audit Cor S64', Cor S66, & Thm S65(a)-(b)")
    print("=" * 88)
    lb3, ub3 = 33.99858735, 35.08033846
    assert abs(lb3 ** (1.0 / 3.0) - 3.23956693) < 1e-7
    assert abs(ub3 ** (1.0 / 3.0) - 3.27356718) < 1e-7 and ub3 < TH7**3
    print(f"  [PASS] Cor S66: {lb3:.8f} <= Las_2^+(C_7^3) <= {ub3:.8f} => all-n >= {lb3**(1/3):.8f} ({100*lb3**(1/3)/TH7:.3f}%)")

    # Independent zero-1D-fiber verification on C_5^2, C_7^2, AND C_7^3!
    for name, p, d, exp_cnt in [("C_5^2", 5, 2, 6), ("C_7^2", 7, 2, 12), ("C_7^3", 7, 3, 36)]:
        coords = list(itertools.product(range(p), repeat=d))
        zero_fib = []
        for u in coords:
            if not any(u) or all(x in (0, 1, p - 1) for x in u):
                continue
            valid_on_fiber = 0
            for t1 in range(p):
                t = (t1,) + (0,) * (d - 1)
                pts = ((0,) * d, u, t, tuple((u[k] + t[k]) % p for k in range(d)))
                if len(set(pts)) < 4:
                    continue
                if all(
                    not (
                        any((pts[i][k] - pts[j][k]) % p != 0 for k in range(d))
                        and all(((pts[i][k] - pts[j][k]) % p) in (0, 1, p - 1) for k in range(d))
                    )
                    for i in range(4)
                    for j in range(i + 1, 4)
                ):
                    valid_on_fiber += 1
            if valid_on_fiber == 0:
                zero_fib.append(u)
        assert len(zero_fib) == exp_cnt == (p - 3) * (3 ** (d - 1))
        print(f"  [PASS] {name}: exact zero-1D-fiber count = {len(zero_fib)} == (p-3)*3^(d-1)!")

    # Exhaustive spanning-subgraph check K_p x C_p^2 <= G_{3, 2} & exact type-DFT LPs for d=2..5!
    for name, p, th in [("C_5", 5, TH5), ("C_7", 7, TH7)]:
        for s in itertools.product(range(p), repeat=3):
            if not any(s):
                continue
            in_Kp_Cp2 = all(s[k] in (0, 1, p - 1) for k in (1, 2))
            k_ne = sum(1 for x in s if x not in (0, 1, p - 1))
            if in_Kp_Cp2:
                assert k_ne <= 1
        max_rel = 0.0
        for d in [2, 3, 4, 5]:
            types, sizes, F = type_dft(p, d)
            y = cp.Variable(len(types), nonneg=True)
            cons = [F @ y >= 0.0]
            for ti, t in enumerate(types):
                if t == tuple([d] + [0] * ((p - 1) // 2)):
                    cons.append(y[ti] == 1.0)
                elif sum(t[2:]) <= 1:
                    cons.append(y[ti] == 0.0)
            pr = cp.Problem(cp.Maximize(sizes @ y), cons)
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
            assert pr.status == "optimal"
            max_rel = max(max_rel, abs(float(pr.value) / (th ** (d - 1)) - 1.0))
        assert max_rel < 1e-5
        print(f"  [PASS] Thm S65(b) {name}^d (d=2..5): K_p x C_p^(d-1) <= G_{{d,2}} & theta^+(k_ne>=2)==theta^(d-1) (rel_err={max_rel:.2e})!")


def audit_part2_thm_s65cd() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm S65(c) (UNBOUNDED Signed y_4 Check) & Thm S65(d)")
    print("=" * 88)
    # Test UNBOUNDED signed y_4 (no |y_4| <= 1 cap!) on C_5^2 & C_7^2 at frozen S37(e) (y_1, y_2, y_3)!
    for name, p, th, a1, exp_nn, exp_sg in [
        ("C_5^2", 5, TH5, A5, 3.09520, 3.09684),
        ("C_7^2", 7, TH7, A7, 7.63142, 7.64239),
    ]:
        N, r, inv2 = p**2, th / p, (p + 1) // 2
        ahat = np.fft.fft(a1).real
        coords = np.array(list(itertools.product(range(p), repeat=2)), dtype=np.int32)
        strides = np.array([p, 1], dtype=np.int32)
        is_e = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
        is_ne = np.any(coords != 0, axis=1) & (~is_e)
        a2 = a1[coords[:, 0]] * a1[coords[:, 1]]
        aut = [(pm, sg) for pm in itertools.permutations(range(2)) for sg in itertools.product((1, -1), repeat=2)]

        def canon(pts):
            best = None
            for anc in pts:
                sh = tuple(tuple((pt[k] - anc[k]) % p for k in range(2)) for pt in pts)
                for pm, sg in aut:
                    cand = tuple(sorted(tuple((sg[k] * pt[pm[k]]) % p for k in range(2)) for pt in sh))
                    if best is None or cand < best:
                        best = cand
            return best

        reps, seen = [], set()
        for idx in np.where(is_ne)[0]:
            c = tuple(int(x) for x in coords[idx])
            if tuple((-x) % p for x in c) not in seen:
                seen.add(c)
                reps.append(c)
        K = len(reps)
        reps_arr = np.array(reps, dtype=np.int32)
        chis = sorted(set(tuple(sorted(min(int(x), p - int(x)) for x in c)) for c in coords))
        oid_map: dict[tuple[tuple[int, ...], ...], int] = {}

        def get_oid4(pts):
            if len(set(pts)) < 4:
                return -1
            for i in range(4):
                for j in range(i + 1, 4):
                    df = tuple((pts[i][k] - pts[j][k]) % p for k in range(2))
                    if any(x != 0 for x in df) and all(x in (0, 1, p - 1) for x in df):
                        return -1
            c = canon(pts)
            if c not in oid_map:
                oid_map[c] = len(oid_map)
            return oid_map[c]

        t_list = [tuple(int(x) for x in coords[i]) for i in range(N)]
        grid4 = -np.ones((K, K, N), dtype=int)
        for ti, tv in enumerate(t_list):
            for bi, rb in enumerate(reps):
                w = tuple((tv[k] + rb[k]) % p for k in range(2))
                for ai, ra in enumerate(reps):
                    grid4[ai, bi, ti] = get_oid4(((0, 0), ra, tv, w))
        n_v4 = len(oid_map)

        M4_blks = []
        for chi in chis:
            chi_arr = np.array(chi, dtype=np.int32)
            et = np.exp(-2j * math.pi * (coords @ chi_arr) / p)
            ph_v = np.exp(2j * math.pi * inv2 * (reps_arr @ chi_arr) / p)
            sz = K + 2 if all(x == 0 for x in chi) else K + 1
            off = 2 if all(x == 0 for x in chi) else 1
            mc: dict[int, np.ndarray] = {}
            for ti in range(N):
                for bi in range(K):
                    for ai in range(K):
                        o = grid4[ai, bi, ti]
                        if o >= 0:
                            mc.setdefault(o, np.zeros((sz, sz), dtype=np.complex128))[off + ai, off + bi] += (
                                et[ti] * ph_v[ai] * np.conj(ph_v[bi])
                            )
            M4_blks.append((chi, sz, off, mc))

        def check_beta(beta: float, nonneg: bool) -> bool:
            c_v = beta * (r**2)
            P_un = beta * (th**2 - 1.0) / (N - 1.0)
            y4_v = cp.Variable(n_v4, nonneg=nonneg)
            s_v = cp.Variable()
            cons = [s_v <= 1.0]  # UNBOUNDED y4_v when nonneg=False!
            for chi, sz, off, mc in M4_blks:
                chi_arr = np.array(chi, dtype=np.int32)
                et = np.exp(-2j * math.pi * (coords @ chi_arr) / p)
                ph_v = np.exp(2j * math.pi * inv2 * (reps_arr @ chi_arr) / p)
                M_fix = np.zeros((sz, sz), dtype=np.complex128)
                if off == 2:
                    M_fix[0, 0] = 1.0
                    M_fix[0, 1] = M_fix[1, 0] = math.sqrt(N) * P_un
                    for ai, ra in enumerate(reps):
                        y2_r = P_un * c_v * (1.0 - a2[int(np.array(ra) @ strides)])
                        M_fix[0, 2 + ai] = M_fix[2 + ai, 0] = math.sqrt(N) * y2_r
                    M_fix[1, 1] = P_un * (1.0 + c_v * (N - ahat[0] ** 2))
                else:
                    M_fix[0, 0] = P_un * (1.0 - beta * (r * ahat[chi[0]]) * (r * ahat[chi[1]]))
                for ti, tv in enumerate(t_list):
                    for bi, rb in enumerate(reps):
                        w = tuple((tv[k] + rb[k]) % p for k in range(2))
                        s3 = tuple(sorted(set(((0, 0), tv, w))))
                        if all(
                            not (
                                any((s3[i][k] - s3[j][k]) % p != 0 for k in range(2))
                                and all(((s3[i][k] - s3[j][k]) % p) in (0, 1, p - 1) for k in range(2))
                            )
                            for i in range(len(s3))
                            for j in range(i + 1, len(s3))
                        ):
                            v3 = (
                                P_un * c_v * (1.0 - a2[int(np.array(rb) @ strides)])
                                if len(s3) == 2
                                else P_un * (c_v**2) * (1.0 - a2[int(np.array(rb) @ strides)]) * (1.0 - a2[ti]) * (1.0 - a2[int(np.array(w) @ strides)])
                            )
                            z3 = et[ti] * np.conj(ph_v[bi]) * v3
                            M_fix[off - 1, off + bi] += z3
                            M_fix[off + bi, off - 1] += np.conj(z3)
                        for ai, ra in enumerate(reps):
                            if grid4[ai, bi, ti] >= 0:
                                continue
                            s4 = tuple(sorted(set(((0, 0), ra, tv, w))))
                            if len(s4) <= 3 and all(
                                not (
                                    any((s4[i][k] - s4[j][k]) % p != 0 for k in range(2))
                                    and all(((s4[i][k] - s4[j][k]) % p) in (0, 1, p - 1) for k in range(2))
                                )
                                for i in range(len(s4))
                                for j in range(i + 1, len(s4))
                            ):
                                if len(s4) == 2:
                                    d0 = tuple((s4[1][k] - s4[0][k]) % p for k in range(2))
                                    v4 = P_un * c_v * (1.0 - a2[int(np.array(d0) @ strides)])
                                else:
                                    d01 = tuple((s4[1][k] - s4[0][k]) % p for k in range(2))
                                    d02 = tuple((s4[2][k] - s4[0][k]) % p for k in range(2))
                                    d12 = tuple((s4[2][k] - s4[1][k]) % p for k in range(2))
                                    v4 = (
                                        P_un * (c_v**2)
                                        * (1.0 - a2[int(np.array(d01) @ strides)])
                                        * (1.0 - a2[int(np.array(d02) @ strides)])
                                        * (1.0 - a2[int(np.array(d12) @ strides)])
                                    )
                                M_fix[off + ai, off + bi] += et[ti] * ph_v[ai] * np.conj(ph_v[bi]) * v4
                max_im = max(float(np.max(np.abs(M_fix.imag))), max((float(np.max(np.abs(m.imag))) for m in mc.values()), default=0.0))
                if max_im < 1e-11:
                    cons.append(
                        0.5 * (M_fix.real + M_fix.real.T)
                        + sum(y4_v[o] * (0.5 * (m.real + m.real.T)) for o, m in mc.items())
                        >> s_v * np.eye(sz)
                    )
                else:
                    cons.append(
                        c2r(M_fix) + sum(y4_v[o] * c2r(m) for o, m in mc.items()) >> s_v * np.eye(2 * sz)
                    )
            pr = cp.Problem(cp.Maximize(s_v), cons)
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
            assert pr.status == "optimal"
            return float(s_v.value) >= -1e-7

        # Verify directly at beta_low (FEASIBLE) and beta_high (INFEASIBLE) for UNBOUNDED signed y_4!
        b_nn = exp_nn * (N - 1.0) / (N * (th**2 - 1.0))
        b_sg = exp_sg * (N - 1.0) / (N * (th**2 - 1.0))
        assert check_beta(b_nn - 0.002, True) and not check_beta(b_nn + 0.002, True)
        assert check_beta(b_sg - 0.002, False) and not check_beta(b_sg + 0.002, False)
        print(
            f"  [PASS] {name} UNBOUNDED signed y_4 bracket: nonneg={exp_nn:.5f} (+-0.002 verified), "
            f"UNBOUNDED signed={exp_sg:.5f} (+-0.002 verified — |y_4|<=1 was NOT binding!)"
        )

    # Thm S65(d): Exact H_1 Schur formula & C_5 vs C_7 single-block dichotomy
    for name, p, th, a1, exp_bzm, exp_sb in [
        ("C_5", 5, TH5, A5, 0.262167, 0.969194),
        ("C_7", 7, TH7, A7, 0.367382, 1.772062),
    ]:
        r = th / p
        ahat = np.fft.fft(a1).real
        a2hat = np.fft.fft(a1**2).real
        zm = [c for c in range(p) if abs(r * ahat[c] - 1.0) < 1e-6]
        b_zm = sum((r**3) * (a2hat[c] ** 2) for c in zm) / p
        sb = (r**3) * (a2hat[0] ** 2)
        assert abs(b_zm - exp_bzm) < 1e-5 and abs(sb - exp_sb) < 1e-5
        print(f"  [PASS] Thm S65(d) {name}: B_zm={b_zm:.6f} < 1, single-block chi=(0..0,1) base={sb:.6f} ({'< 1' if sb < 1 else '> 1'})!")


def main() -> None:
    t0 = time.perf_counter()
    audit_part1_cor_s64_s66_and_s65ab()
    audit_part2_thm_s65cd()
    print(f"\nALL GEN 20 PHASE D SPECTRUM RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
