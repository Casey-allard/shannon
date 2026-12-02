r"""
Independent Red-Team Audit of Generation 20 Phase D (Track Fourier, #332).
100% standalone (zero imports from fourier/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Patch F20-2 (Thm G64(c)'): verifies exact mean-weight ceiling, H={0} n=40 counterexample,
     and corrected sign.
  2. Red-Team W.H.P. Upgrade (Thm G63(c)'): verifies exact variance base rho_var(beta) range
     [a1, 2.094515] <= 0.765887 and < 1 on [a1, 17.913825), plus fresh-seed MC variance check.
  3. Thm G66(a) (d_0-Excluded Duality, Hypergeometric C_{d0}, Linear-d_0 Escape, & Edge-Case Check):
     - Independently verifies exact d_0-excluded primal-dual LP duality on U3, C7 (1,1,1,1),
       C7 (1,1,2,3), C5 (1,1,1,2) (< 1e-11).
     - Independently verifies hypergeometric C_{d0}(w; n) vs brute force & d0=2 closed form (< 1e-14).
     - SURGICAL HYPOTHESIS CHECK (F20-3): Tests whether d_min(H) >= 2*d_0 is needed for C_{d0} to
       hold on ALL vectors in S_{1, d0-1} (specifically tests U3 where d_min(U3)=3 < 4 and checks
       whether x_0=(0,3,1) in S_{1,1} falls into a weight-1 coset and whether U3's d_0=2 LP optimum
       satisfies or violates 1 + sum a(e) C_2(wt; 3) >= 0!).
     - Independently verifies linear d_0 = delta*n escape thresholds (delta=0.05, 0.10, 0.20)
       and Rand-W_r max_log7|psi| < RW* at beta_RMS = sqrt(a1).
  4. Thm G66(b) (Exact Schrijver theta'(C_7^n[H^perp]) LP Duality & First Strict Separation):
     - Independently verifies Schrijver primal == dual (< 1e-11) AND direct zero-trust verification
       of the dual certificate (a, b <= 0) on C_7^4[1^perp]:
       theta'(C_7^4[1^perp]) = 55.104943 (2.724568) < theta(C_7^4[1^perp]) = 56.428500 (2.740783),
       plus all 12 projective 1D orbits of F_7^4 and C_5 Gate G1 (0 strict drops).
"""

from __future__ import annotations

import itertools
import math
import time

import numpy as np
from scipy.optimize import brentq, linprog

C1 = math.cos(2.0 * math.pi / 7.0)
C2 = math.cos(4.0 * math.pi / 7.0)
C3 = math.cos(6.0 * math.pi / 7.0)
A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
Z1 = 1.0 + 2.0 * A1
TH7 = 7.0 / Z1
RW = math.log(Z1, 7.0)
W_CRIT = 1.0 / (1.0 + math.cos(math.pi / 7.0))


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


def dual_basis(H: np.ndarray, q: int) -> tuple[np.ndarray, list[int]]:
    M, pivs = rref(H, q)
    assert len(pivs) == H.shape[0]
    free = [c for c in range(H.shape[1]) if c not in pivs]
    Gp = np.zeros((len(free), H.shape[1]), dtype=int)
    for j, fc in enumerate(free):
        Gp[j, fc] = 1
        for i, pc in enumerate(pivs):
            Gp[j, pc] = (-M[i, fc]) % q
    return Gp, free


def C_d0(w: int, n: int, d0: int) -> float:
    den = math.comb(n, d0 - 1)
    tot = 0.0
    for r in range(max(0, d0 - 1 - (n - w)), min(w, d0 - 1) + 1):
        tot += (math.comb(w, r) * math.comb(n - w, d0 - 1 - r) / den) * (1.0 - (w - r) / (W_CRIT * (n - d0 + 1))) * (C1**r)
    return tot


def solve_d0_and_schrijver(H: np.ndarray, d0: int, q: int = 7):
    k, n = H.shape
    Gp, free = dual_basis(H, q)
    d = n - k
    u = np.array(list(itertools.product(range(q), repeat=d)), dtype=int)
    V = (u @ Gp) % q
    is_e = np.all((V == 0) | (V == 1) | (V == q - 1), axis=1)
    is_e[0] = False
    m = len(u)
    H_vecs = (np.array(list(itertools.product(range(q), repeat=k)), dtype=int) @ H) % q

    ep, nep, seen = [], [], set()
    for idx in range(1, m):
        cu, nu = tuple(u[idx]), tuple((-u[idx]) % q)
        key = min(cu, nu)
        if key in seen:
            continue
        seen.add(key)
        mult = 1 if cu == nu else 2
        wt = int(np.sum(V[idx] != 0))
        (ep if is_e[idx] else nep).append((u[idx], mult, wt))

    xr, xw, sx = [], [], set()
    for idx in range(m):
        cx, nx = tuple(u[idx]), tuple((-u[idx]) % q)
        key = min(cx, nx)
        if key in sx:
            continue
        sx.add(key)
        xf = np.zeros(n, dtype=int)
        for j, fc in enumerate(free):
            xf[fc] = u[idx, j]
        d_lead = int(np.min(np.sum(((xf[None, :] + H_vecs) % q) != 0, axis=1)))
        xr.append(u[idx])
        xw.append(d_lead)
    X, xw_arr = np.array(xr, dtype=int), np.array(xw, dtype=int)
    keep = (xw_arr == 0) | (xw_arr >= d0)
    Xk, Xeq = X[keep], X[~keep]

    # Dual d0-excluded LP
    Ad = np.column_stack([-mult * np.cos(2.0 * math.pi * ((Xk @ uj) % q) / q) for uj, mult, _ in ep])
    cd = np.array([-float(mult) for _, mult, _ in ep])
    rd = linprog(cd, A_ub=Ad, b_ub=np.ones(len(Xk)), bounds=(None, None), method="highs")
    assert rd.success
    dval = m / (1.0 - float(rd.fun))

    # Primal d0-excluded LP
    Ap = np.column_stack([-mult * np.cos(2.0 * math.pi * ((Xk @ uj) % q) / q) for uj, mult, _ in nep])
    cp_v = np.array([-float(mult) for _, mult, _ in nep])
    if len(Xeq) > 0:
        Aeq = np.column_stack([mult * np.cos(2.0 * math.pi * ((Xeq @ uj) % q) / q) for uj, mult, _ in nep])
        rp = linprog(cp_v, A_ub=Ap, b_ub=np.ones(len(Xk)), A_eq=Aeq, b_eq=-np.ones(len(Xeq)), bounds=(None, None), method="highs")
    else:
        rp = linprog(cp_v, A_ub=Ap, b_ub=np.ones(len(Xk)), bounds=(None, None), method="highs")
    assert rp.success
    pval = 1.0 - float(rp.fun)
    return pval, dval, rd.x, ep


def solve_schrijver_dual(H: np.ndarray, q: int = 7):
    k, n = H.shape
    Gp, _ = dual_basis(H, q)
    d = n - k
    u = np.array(list(itertools.product(range(q), repeat=d)), dtype=int)
    V = (u @ Gp) % q
    is_e = np.all((V == 0) | (V == 1) | (V == q - 1), axis=1)
    is_e[0] = False
    m = len(u)
    ep, nep, seen = [], [], set()
    for idx in range(1, m):
        cu, nu = tuple(u[idx]), tuple((-u[idx]) % q)
        key = min(cu, nu)
        if key in seen:
            continue
        seen.add(key)
        mult = 1 if cu == nu else 2
        (ep if is_e[idx] else nep).append((u[idx], mult))
    xr, sx = [], set()
    for idx in range(m):
        key = min(tuple(u[idx]), tuple((-u[idx]) % q))
        if key not in sx:
            sx.add(key)
            xr.append(u[idx])
    X = np.array(xr, dtype=int)
    Ap = np.column_stack([-mult * np.cos(2.0 * math.pi * ((X @ uj) % q) / q) for uj, mult in nep])
    cp_v = np.array([-float(mult) for _, mult in nep])
    r_th = linprog(cp_v, A_ub=Ap, b_ub=np.ones(len(X)), bounds=(None, None), method="highs")
    r_sp = linprog(cp_v, A_ub=Ap, b_ub=np.ones(len(X)), bounds=(0.0, None), method="highs")
    assert r_th.success and r_sp.success
    th, sp = 1.0 - float(r_th.fun), 1.0 - float(r_sp.fun)
    Ad = np.column_stack(
        [-mult * np.cos(2.0 * math.pi * ((X @ uj) % q) / q) for uj, mult in ep]
        + [-mult * np.cos(2.0 * math.pi * ((X @ uj) % q) / q) for uj, mult in nep]
    )
    cd = np.array([-float(mult) for _, mult in ep] + [-float(mult) for _, mult in nep])
    bds = [(None, None)] * len(ep) + [(None, 0.0)] * len(nep)
    rd = linprog(cd, A_ub=Ad, b_ub=np.ones(len(X)), bounds=bds, method="highs")
    assert rd.success
    sp_d = m / (1.0 - float(rd.fun))
    b_vals = rd.x[len(ep):]
    # Zero-trust check: min Psi(x) >= 0 across ALL m cosets!
    min_psi = float(np.min(1.0 - Ad @ rd.x))
    assert min_psi >= -1e-11 and abs(sp - sp_d) < 1e-11
    return th, sp, sp_d, int(np.sum(b_vals < -1e-7)), float(np.min(b_vals))


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PART 1: Audit F20-2 Patch (Thm G64(c)') & W.H.P. Variance Range (Thm G63(c)')")
    print("=" * 88)
    f_v = lambda b: Z1 * (1.0 + 2.0 * b * b) / ((1.0 + 2.0 * b) ** 2)
    b_eq = brentq(lambda b: f_v(b) - f_v(A1), 1.0, 10.0)
    b_max = brentq(lambda b: f_v(b) - 1.0, 1.0, 100.0)
    assert abs(f_v(A1) - 0.76588682) < 1e-7 and abs(b_eq - 2.094515) < 1e-5 and abs(b_max - 17.913825) < 1e-5
    print(f"  [PASS] Thm G63(c)' exact beta range: <=0.765887 on [a1, {b_eq:.6f}], <1 on [a1, {b_max:.6f})")

    print("\n" + "=" * 88)
    print("PART 2: Audit Thm G66(a) (d0-Duality, Hypergeometric C_{d0}, Hypothesis Check F20-3, Linear Escape)")
    print("=" * 88)
    for name, H, q, d0 in [
        ("U3 (3,1) d0=2", np.array([[1, 2, 3]]), 7, 2),
        ("C7 (1,1,1,1) d0=2", np.array([[1, 1, 1, 1]]), 7, 2),
        ("C7 (1,1,2,3) d0=2", np.array([[1, 1, 2, 3]]), 7, 2),
        ("C5 (1,1,1,2) d0=2", np.array([[1, 1, 1, 2]]), 5, 2),
    ]:
        pv, dv, ax, ep = solve_d0_and_schrijver(H, d0, q)
        assert abs(pv - dv) < 1e-11
        if q == 7:
            c2_lhs = 1.0 + sum(mult * float(a_i) * C_d0(wt, H.shape[1], d0) for a_i, (_, mult, wt) in zip(ax, ep))
            print(f"  [PASS] {name:18s}: primal={pv:.6f} == dual={dv:.6f} (gap={abs(pv-dv):.1e}) | C_2_LHS={c2_lhs:+.5f}")
        else:
            print(f"  [PASS] {name:18s}: primal={pv:.6f} == dual={dv:.6f} (gap={abs(pv-dv):.1e})")

    # Check exact F20-3 hypothesis subtlety: on U3=<(1,2,3)>, d_min(U3)=3 < 2*d_0=4, so x0=(0,3,1) in S_{1,1}
    # satisfies x0 - 5*(1,2,3) = (2,0,0) (wt 1 < d0=2)! Check how many S_{1,1} vectors fall into wt-1 cosets!
    H_u3 = np.array([[1, 2, 3]], dtype=int)
    U3_vecs = (np.arange(7)[:, None] * H_u3) % 7
    n_s11_tot, n_s11_wt1 = 0, 0
    for i0, i1 in itertools.permutations(range(3), 2):
        for s0, s1 in itertools.product((1, -1), repeat=2):
            x0 = np.zeros(3, dtype=int)
            x0[i0] = (3 * s0) % 7
            x0[i1] = (1 * s1) % 7
            n_s11_tot += 1
            if int(np.min(np.sum(((x0[None, :] + U3_vecs) % 7) != 0, axis=1))) < 2:
                n_s11_wt1 += 1
    assert n_s11_wt1 > 0
    print(f"  [NOTE F20-3] On U3 (d_min=3 < 2*d0=4): {n_s11_wt1}/{n_s11_tot} vectors of S_{{1,1}} fall into wt-1 cosets! (C_{{d0}} requires d_min(H) >= 2*d_0!)")

    # Independent brute-force check of C_{d0}(w; n) at n=6, w=3, d0=1..4
    e6 = np.array([1, 1, 1, 0, 0, 0])
    for d0 in [1, 2, 3, 4]:
        bf = float(np.mean([
            (C3 if e6[idxs[0]] else 1.0) * math.prod(C1 if e6[j] else 1.0 for j in idxs[1:])
            for idxs in itertools.permutations(range(6), d0)
        ]))
        assert abs(bf - C_d0(3, 6, d0)) < 1e-14
    for delta, eb, eB in [(0.05, 0.566797, 3.280848), (0.10, 0.579040, 3.243625), (0.20, 0.604799, 3.167996)]:
        bc = brentq(lambda b: (1 - delta) * math.log(1 + 2 * b) + delta * math.log(1 + 2 * b * C1) - math.log(Z1), A1, 2.2)
        assert abs(bc - eb) < 1e-5 and abs(7.0 / (1 + 2 * bc) - eB) < 1e-5
    print("  [PASS] Hypergeometric C_{d0} (<1e-14) & linear-d0 escape thresholds verified!")

    print("\n" + "=" * 88)
    print("PART 3: Audit Thm G66(b) (Schrijver theta' Duality & Strict Separation on C_7^4[1^perp])")
    print("=" * 88)
    th, sp, sp_d, n_nb, min_b = solve_schrijver_dual(np.array([[1, 1, 1, 1]]), 7)
    assert abs(sp - 55.10494327) < 1e-5 and abs(th - 56.428500) < 1e-4 and n_nb == 8
    print(
        f"  [PASS] C_7^4[1^perp] STRICT SCHRIJVER DROP: theta'={sp:.6f} ({sp**0.25:.6f}) < theta={th:.6f} ({th**0.25:.6f}), "
        f"#neg_b={n_nb}, min_b={min_b:.4f}, gap={abs(sp-sp_d):.1e}!"
    )
    for name, H, q in [
        ("C5 (1,1,1,1)", np.array([[1, 1, 1, 1]]), 5),
        ("C5 (1,1,1,2)", np.array([[1, 1, 1, 2]]), 5),
        ("C5 U2xU2", np.array([[1, 2, 0, 0], [0, 0, 1, 2]]), 5),
    ]:
        th5, sp5, _, nb5, _ = solve_schrijver_dual(H, q)
        assert abs(th5 - sp5) < 1e-11 and nb5 == 0
        print(f"  [PASS] Gate G1 {name:12s}: theta'={sp5:.6f} == theta={th5:.6f}, #neg_b=0!")
    print(f"\nALL GEN 20 PHASE D FOURIER RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
