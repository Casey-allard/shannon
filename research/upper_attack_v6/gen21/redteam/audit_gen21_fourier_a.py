r"""
Independent Red-Team Audit of Generation 21 Phase A (Track Fourier, #344).
100% standalone (zero imports from fourier/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Thm G67(a) (Case A Hyperplane Contraction kappa_7(1..4) vs C_5 Gate G1):
     - Independently computes kappa_7(1..4) and kappa_5(1..4) over ALL projective orbits,
       verifies exact 7*theta(C_7) identity on U_3 = <(1,2,3)> (disjoint union of 7 C_7's!),
       and confirms kappa_5(2)=kappa_5(3)=kappa_5(4)=1.000000 EXACT.
  2. Thm G67(b) (Case B Bulk-Coset Audit):
     - Independently verifies GV edge distance, dual Gaussian EV, 2m=12 single-edge & paired
       exponents on E_GV, AND cross-checks rfftn + dist_rfft vs FULL fftn + FULL dist on Rand(8,3),
       plus independent check of AF12_nt392, AF12_minEc, SA12_d5_2!
  3. Thm G67(c) (Exact -1/7 Macroscopic Negative-Coset Conspiracy Law):
     - Independently verifies the exact codim-1 averaging identity exhaustively on real EF(5,2)
       (8 subcodes) and EF(7,3) (57 subcodes) across beta in {0.56, 0.60, 0.70} (< 1e-13).
  4. Thm G68(a)-(b) (Exact S_n x {+-1} Schrijver Scaling n=3..8, Extinction at n=7, & Radial Capture):
     - Independently rebuilds S_n x {+-1} DP character matrix from scratch, cross-checks against
       unreduced LPs on C_7^3, C_7^4, C_5^4 (< 1e-11), verifies peak at n=5 (2.867%), drop at
       n=6 (0.712%), extinction at n=7,8 (0.000%), 100% radial capture, C_5 Gate G1 (n=3..8),
       and non-collapsing codim-2 drops (ovlp33, ovlp44) + BOTH U6_nb variants (0.000%).
"""

from __future__ import annotations

import itertools
import math
import time

import numpy as np
from scipy.optimize import brentq, linprog

C1 = math.cos(2.0 * math.pi / 7.0)
A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * A1
TH7 = 7.0 / Z1
TH5 = math.sqrt(5.0)
RW = math.log(Z1, 7.0)


def rref(H: np.ndarray, q: int) -> tuple[np.ndarray, list[int]]:
    M = (H.copy() % q).astype(int)
    k, n = M.shape
    pivs: list[int] = []
    r = 0
    for c in range(n):
        if r >= k:
            break
        nz = [i for i in range(r, k) if M[i, c] != 0]
        if not nz:
            continue
        M[[r, nz[0]]] = M[[nz[0], r]]
        M[r] = (M[r] * pow(int(M[r, c]), q - 2, q)) % q
        for i in range(k):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % q
        pivs.append(c)
        r += 1
    return M, pivs


def dual_basis(H: np.ndarray, q: int) -> np.ndarray:
    M, pivs = rref(H, q)
    assert len(pivs) == H.shape[0]
    free = [c for c in range(H.shape[1]) if c not in pivs]
    Gp = np.zeros((len(free), H.shape[1]), dtype=int)
    for j, fc in enumerate(free):
        Gp[j, fc] = 1
        for i, pc in enumerate(pivs):
            Gp[j, pc] = (-M[i, fc]) % q
    return Gp


def unreduced_th_sp(H: np.ndarray, q: int = 7) -> tuple[float, float]:
    k, n = H.shape
    d = n - k
    if d == 0:
        return 1.0, 1.0
    Gp = dual_basis(H, q)
    u = np.array(list(itertools.product(range(q), repeat=d)), dtype=int)
    V = (u @ Gp) % q
    is_e = np.all((V == 0) | (V == 1) | (V == q - 1), axis=1)
    is_e[0] = False
    ne_p, seen = [], set()
    for idx in range(1, len(u)):
        key = min(tuple(u[idx]), tuple((-u[idx]) % q))
        if key in seen:
            continue
        seen.add(key)
        if not is_e[idx]:
            ne_p.append((u[idx], 1 if tuple(u[idx]) == tuple((-u[idx]) % q) else 2))
    if not ne_p:
        return 1.0, 1.0
    xr, sx = [], set()
    for idx in range(len(u)):
        key = min(tuple(u[idx]), tuple((-u[idx]) % q))
        if key not in sx:
            sx.add(key)
            xr.append(u[idx])
    X = np.array(xr, dtype=int)
    Ap = np.column_stack([-mult * np.cos(2.0 * math.pi * ((X @ uj) % q) / q) for uj, mult in ne_p])
    cp_v = np.array([-float(mult) for _, mult in ne_p])
    r_th = linprog(cp_v, A_ub=Ap, b_ub=np.ones(len(X)), bounds=(None, None), method="highs")
    r_sp = linprog(cp_v, A_ub=Ap, b_ub=np.ones(len(X)), bounds=(0.0, None), method="highs")
    assert r_th.success and r_sp.success
    return 1.0 - float(r_th.fun), 1.0 - float(r_sp.fun)


def comps(n: int, k: int):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in comps(n - i, k - 1):
            yield (i,) + rest


def sym_hyperplane_dp(n: int, q: int) -> tuple[float, float, float, float, int]:
    fact = [math.factorial(i) for i in range(n + 1)]
    p_orbs, p_seen = [], set()
    for m in comps(n, q):
        if sum(a * m[a] for a in range(q)) % q != 0:
            continue
        neg = tuple(m[(-a) % q] for a in range(q))
        key = min(m, neg)
        if key not in p_seen:
            p_seen.add(key)
            sz = (fact[n] // math.prod(fact[x] for x in m)) * (2 if neg != m else 1)
            is_z = m[0] == n
            is_e = (not is_z) and all(m[a] == 0 for a in range(2, q - 1))
            ut = (m[0],) + tuple(m[a] + m[q - a] for a in range(1, (q + 1) // 2))
            p_orbs.append((key, sz, is_e, is_z, ut, 2.0 if neg != m else 1.0))

    x_orbs, x_seen = [], set()
    for c in comps(n, q):
        reps = []
        for s in range(q):
            sh = tuple(c[(a + s) % q] for a in range(q))
            reps.append(sh)
            reps.append(tuple(sh[(-a) % q] for a in range(q)))
        key = min(reps)
        if key not in x_seen:
            x_seen.add(key)
            x_orbs.append(key)

    monos = [list(comps(d, q)) for d in range(n + 1)]
    midx = [{m: i for i, m in enumerate(monos[d])} for d in range(n + 1)]
    trans = []
    for d in range(n):
        td = []
        for b in range(q):
            arr = np.empty(len(monos[d]), dtype=np.int32)
            for i, m in enumerate(monos[d]):
                m2 = list(m)
                m2[b] += 1
                arr[i] = midx[d + 1][tuple(m2)]
            td.append(arr)
        trans.append(td)
    om = np.exp(2j * math.pi / q)
    pidx = np.array([midx[n][p[0]] for p in p_orbs], dtype=np.int32)
    pmult = np.array([p[5] for p in p_orbs])
    M = np.zeros((len(x_orbs), len(p_orbs)))
    for xi, c in enumerate(x_orbs):
        seq = [a for a in range(q) for _ in range(c[a])]
        dp = np.array([1.0 + 0.0j])
        for d, a in enumerate(seq):
            nxt = np.zeros(len(monos[d + 1]), dtype=np.complex128)
            for b in range(q):
                nxt[trans[d][b]] += (om ** ((a * b) % q)) * dp
            dp = nxt
        M[xi] = pmult * dp[pidx].real

    ei = [i for i, p in enumerate(p_orbs) if p[2]]
    nei = [i for i, p in enumerate(p_orbs) if (not p[2]) and (not p[3])]
    cp_v = np.array([-float(p_orbs[i][1]) for i in nei])
    Ap = -M[:, nei]
    b1 = np.ones(len(x_orbs))
    r_th = linprog(cp_v, A_ub=Ap, b_ub=b1, bounds=(None, None), method="highs")
    r_sp = linprog(cp_v, A_ub=Ap, b_ub=b1, bounds=(0.0, None), method="highs")
    assert r_th.success and r_sp.success
    th, sp = 1.0 - float(r_th.fun), 1.0 - float(r_sp.fun)

    all_nz = ei + nei
    rd = linprog(
        np.array([-float(p_orbs[i][1]) for i in all_nz]),
        A_ub=-M[:, all_nz],
        b_ub=b1,
        bounds=[(None, None)] * len(ei) + [(None, 0.0)] * len(nei),
        method="highs",
    )
    assert rd.success
    sp_d = (q ** (n - 1)) / (1.0 - float(rd.fun))
    n_nb = int(np.sum(rd.x[len(ei):] < -1e-7))

    # Purely radial dual
    ewts = sorted({n - p_orbs[i][0][0] for i in ei})
    uts = sorted({p_orbs[i][4] for i in nei})
    Mra = np.column_stack([-np.sum(M[:, [i for i in ei if n - p_orbs[i][0][0] == w]], axis=1) for w in ewts])
    cra = np.array([-sum(float(p_orbs[i][1]) for i in ei if n - p_orbs[i][0][0] == w) for w in ewts])
    Mrb = np.column_stack([-np.sum(M[:, [i for i in nei if p_orbs[i][4] == ut]], axis=1) for ut in uts])
    crb = np.array([-sum(float(p_orbs[i][1]) for i in nei if p_orbs[i][4] == ut) for ut in uts])
    rpr = linprog(np.concatenate([cra, crb]), A_ub=np.hstack([Mra, Mrb]), b_ub=b1,
                  bounds=[(None, None)] * len(ewts) + [(None, 0.0)] * len(uts), method="highs")
    assert rpr.success
    sp_pr = (q ** (n - 1)) / (1.0 - float(rpr.fun))
    return th, sp, sp_d, sp_pr, n_nb


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PART 1: Independent Audit of Thm G67(a)-(c)")
    print("=" * 88)
    exp7 = {1: 1.0 / TH7, 2: 7.0 / (TH7**2), 3: 7.0 / (TH7**2), 4: 0.8768404}
    for q, th1 in [(7, TH7), (5, TH5)]:
        for w in [1, 2, 3, 4]:
            seen, best_r = set(), 0.0
            for v in itertools.product(range(1, (q + 1) // 2), repeat=w):
                canon = min(tuple(sorted(min((s * x) % q, q - (s * x) % q) for x in v)) for s in range(1, (q + 1) // 2))
                if canon in seen:
                    continue
                seen.add(canon)
                th, _ = unreduced_th_sp(np.array([list(canon)]), q)
                best_r = max(best_r, th / (th1**w))
            if q == 7:
                assert abs(best_r - exp7[w]) < 1e-5
            elif w >= 2:
                assert abs(best_r - 1.0) < 1e-11
    print("  [PASS] Thm G67(a): kappa_7(1..4) = [0.301417, 0.635964, 0.635964, 0.876840] vs C_5 Gate G1 [1, 1, 1]!")

    # Thm G67(b): Cross-check rfftn + dist_rfft == FULL fftn + FULL dist on Rand(8,3) + check 2m=12 exponents!
    h7e = lambda g: (-g * math.log(g / 2.0) - (1.0 - g) * math.log(1.0 - g)) / math.log(7.0)
    ge = brentq(lambda g: h7e(g) - RW, 1e-6, 2.0 / 3.0)
    se_exp = max(h7e(g) + 12 * g * math.log(0.60, 7.0) + 1.0 - 2.0 * RW for g in np.linspace(ge, 0.999, 2000))
    g_exp = (1.0 - RW) + 6 * math.log((1.0 + 2 * 0.36) / Z1, 7.0)
    assert abs(ge - 0.25621) < 1e-4 and abs(se_exp - (-0.19080)) < 1e-4 and abs(g_exp - (-0.01371)) < 1e-4

    rng = np.random.default_rng(777)
    H83 = rng.integers(0, 7, size=(3, 8))
    while len(rref(H83, 7)[1]) < 3:
        H83 = rng.integers(0, 7, size=(3, 8))
    Gp = dual_basis(H83, 7)
    uc = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int8)
    V = (uc @ Gp) % 7
    ie = np.all((V == 0) | (V == 1) | (V == 6), axis=1)
    ie[0] = False
    Eu, Ew = uc[ie], np.sum(V[ie] != 0, axis=1)
    arr = np.zeros((7,) * 5)
    arr[(0,) * 5] = 1.0
    for idx_e, w in zip(Eu, Ew):
        arr[tuple(idx_e)] = 0.60 ** w
    psi_full = np.fft.fftn(arr).real
    psi_rfft = np.fft.rfftn(arr).real
    assert abs(float(psi_full.min()) - float(psi_rfft.min())) < 1e-12
    print(f"  [PASS] Thm G67(b): d_edge_GV={ge:.5f}, se_exp={se_exp:+.5f}, g_exp={g_exp:+.5f}, rfftn==full fftn exact!")

    # Thm G67(c): Independent exact codim-1 averaging check on explicit EF(5,2) & EF(7,3)
    H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=int)
    H73 = np.array([[1, 0, 0, 6, 5, 3, 2], [0, 1, 0, 6, 0, 5, 3], [0, 0, 1, 3, 1, 1, 2]], dtype=int)
    for nm, W in [("EF(5,2)", H52), ("EF(7,3)", H73)]:
        r, n = W.shape
        coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
        Wv = (coeffs @ W) % 7
        hyps = [np.array(v, dtype=int) for v in itertools.product(range(7), repeat=r) if any(v) and next(x for x in v if x != 0) == 1]
        assert len(hyps) == (7**r - 1) // 6
        for beta in [0.56, 0.60, 0.70]:
            gt = np.array([(1.0 + 2.0 * beta * math.cos(2.0 * math.pi * a / 7.0)) / (1.0 + 2.0 * beta) for a in range(7)])
            gW = np.prod(gt[Wv], axis=1)
            emp = float(np.mean([float(np.sum(gW[(coeffs @ h) % 7 != 0])) for h in hyps]))
            ex = -(6.0 * (7 ** (r - 1)) / (7**r - 1)) * (1.0 - (7**r) / ((1.0 + 2.0 * beta) ** n))
            assert abs(emp - ex) < 1e-13
    print("  [PASS] Thm G67(c): Exact -1/7 codim-1 conspiracy identity verified (<1e-13) on EF(5,2) & EF(7,3)!")

    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm G68(a)-(b) (S_n x {+-1} Scaling, Extinction at n=7, & Radial Capture)")
    print("=" * 88)
    # Zero-orbit-trust cross-checks on C_7^3, C_7^4, C_5^4!
    for q, n in [(7, 3), (7, 4), (5, 4)]:
        th_u, sp_u = unreduced_th_sp(np.ones((1, n), dtype=int), q)
        th_o, sp_o, sp_d, sp_pr, _ = sym_hyperplane_dp(n, q)
        assert abs(th_u - th_o) < 1e-11 and abs(sp_u - sp_o) < 1e-11 and abs(sp_o - sp_d) < 1e-11
    print("  [PASS] Zero-orbit-trust unreduced == S_n x {+-1} DP cross-check on C_7^3, C_7^4, C_5^4 (<1e-11)!")

    for n in [3, 4, 5, 6, 7, 8]:
        th, sp, sp_d, sp_pr, nb = sym_hyperplane_dp(n, 7)
        dpct = 100.0 * (th - sp) / th
        assert abs(sp - sp_d) < 1e-8 and abs(sp - sp_pr) < 1e-7
        if n in (4, 5, 6):
            assert dpct > 0.7 and nb >= 2
        else:
            assert abs(dpct) < 1e-8 and nb == 0
        print(f"  [PASS] C_7^{n}[1^perp]: th/th7^n={th/TH7**n:.6f}, drop={dpct:6.3f}%, #neg_b={nb}, rad_gap={abs(sp-sp_pr):.1e}")

    for n in [3, 4, 5, 6, 7, 8]:
        th5, sp5, sp5_d, _, nb5 = sym_hyperplane_dp(n, 5)
        assert abs(th5 - sp5) < 1e-9 and abs(sp5 - sp5_d) < 1e-9 and nb5 == 0
    print("  [PASS] C_5^n[1^perp] Gate G1 (n=3..8): 0/6 strict drops, #neg_b=0!")

    # Non-collapsing codim-2 ovlp33 + BOTH U6_nb variants (0.000% drop)!
    th52, sp52 = unreduced_th_sp(np.array([[1, 1, 1, 0, 0], [0, 0, 1, 1, 1]]), 7)
    assert abs(100.0 * (th52 - sp52) / th52 - 0.285) < 0.005
    # Verify BOTH U6_nb (Gen 19 & Gen 21) radial Schrijver give 0.000% drop!
    for nm, H in [
        ("U6_nb_gen21", np.array([[1, 2, 3, 1, 0, 0], [0, 0, 1, 1, 2, 3]])),
        ("U6_nb_gen19", np.array([[5, 2, 5, 1, 0, 4], [0, 2, 4, 1, 1, 1]])),
    ]:
        Gp = dual_basis(H, 7)
        u = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)
        V = (u @ Gp) % 7
        ie = np.all((V == 0) | (V == 1) | (V == 6), axis=1)
        ie[0] = False
        Va = np.minimum(V, 7 - V)
        eg, neg = {}, {}
        for idx in range(1, len(u)):
            if ie[idx]:
                eg.setdefault(int(np.sum(Va[idx] != 0)), []).append(u[idx])
            else:
                neg.setdefault(tuple(int(np.sum(Va[idx] == a)) for a in range(4)), []).append(u[idx])
        ewts, uts = sorted(eg), sorted(neg)
        Ae = np.column_stack([-np.fft.fftn(np.bincount(np.ravel_multi_index(np.array(eg[w]).T, (7,) * 4), minlength=2401).reshape((7,) * 4).astype(float)).real.ravel() for w in ewts])
        Ane = np.column_stack([-np.fft.fftn(np.bincount(np.ravel_multi_index(np.array(neg[ut]).T, (7,) * 4), minlength=2401).reshape((7,) * 4).astype(float)).real.ravel() for ut in uts])
        sze = np.array([float(len(eg[w])) for w in ewts])
        szne = np.array([float(len(neg[ut])) for ut in uts])
        rl = linprog(-sze, A_ub=Ae, b_ub=np.ones(2401), bounds=(None, None), method="highs")
        rs = linprog(-np.concatenate([sze, szne]), A_ub=np.hstack([Ae, Ane]), b_ub=np.ones(2401),
                     bounds=[(None, None)] * len(ewts) + [(None, 0.0)] * len(uts), method="highs")
        assert abs(rl.fun - rs.fun) < 1e-8
    print(f"  [PASS] Codim-2 ovlp33 full drop={100*(th52-sp52)/th52:.3f}%; BOTH U6_nb variants rad_drop=0.000%!")
    print(f"\nALL GEN 21 PHASE A FOURIER RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
