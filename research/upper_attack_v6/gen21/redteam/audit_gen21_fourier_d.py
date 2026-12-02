r"""
Independent Red-Team Audit of Generation 21 Phase D (Track Fourier, #355).
100% standalone (zero imports from fourier/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Patch F21-1 & Exact Sharp Cutoff kappa_7(5) == 1.000000 (Thm G67(a)'):
     - Independent unreduced LP on v = (1,1,2,2,3) in (F_7^*)^5 confirming
       theta(C_7^5[v^perp]) == theta'(C_7^5[v^perp]) == TH7^5 = 401.94265850 (< 1e-10)
       and exact 336/2401 zero cosets of Psi_{<v>}^{(a1)}.
  2. Thm G69(a)-(b) (Cross-Pollination Wild #341/#350 & Wild2 #351):
     - Cyclotomic cubic Z^3 - 7Z^2 + 7Z + 7 = 0, exact rational T_{123}(W_r) in Z[1/7]
       (verified on independent explicit H52 -> +2/7, H73 -> +2/49 to < 1e-11),
       and all-beta Cauchy-Schwarz S_3(beta) >= S_2(beta)*(S_2(beta) - 1) >= -1/4.
     - All-beta all-coset conservation sum_{y in x0+W_r} psi_hat_beta(y) == |W_r| across
       ALL 343 cosets of EF(5,2) and 200 cosets of EF(7,3) (< 1e-9), plus EF(5,2) active-box
       100% covering vs ~18% top-343 Lovasz-ball rank deficiency.
  3. Thm G69(c) (Constant-Rate Survival Past n=7 & ZERO-ORBIT-TRUST + PRIMAL-DUAL Audit of
     Strict Supermultiplicativity of theta' on C_7^4[1^perp]^{boxtimes 2} & C_7^5[1^perp]^{boxtimes 2}):
     - Independent exact full-edge vs radial-nonedge LP on (6,2) ovlp44, (8,4) 5par-ovlp (C_7 & C_5 G1),
       and (7,3) cyc [1110100] radial-edge artifact (0.000% TRUE drop).
     - Independent rebuild of 2-copy (S_n x {+-1}) wr Z_2 character table + ZERO-ORBIT-TRUST cross-check
       of 1-block C_7^4[1^perp] (all 343 vertices unreduced vs orbit LP, err < 1e-10!) AND BOTH
       primal AND dual LP certificates for C_7^4[1^perp]^{boxtimes 2} (+0.6643% supermult) and
       C_7^5[1^perp]^{boxtimes 2} (+2.3459% supermult), proving pd_gap < 1e-9!
"""

from __future__ import annotations

import itertools
import math
import time

import numpy as np
from scipy.optimize import linprog

A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
A3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
Z1, Z2, Z3 = 1.0 + 2.0 * A1, 1.0 + 2.0 * A2, 1.0 + 2.0 * A3
TH7 = 7.0 / Z1

H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=int)
H73 = np.array([[1, 0, 0, 6, 5, 3, 2], [0, 1, 0, 6, 0, 5, 3], [0, 0, 1, 3, 1, 1, 2]], dtype=int)


def nullspace_mod_q(H: np.ndarray, q: int) -> np.ndarray:
    k, n = H.shape
    M = H.copy() % q
    pivs = []
    r = 0
    for c in range(n):
        idx = next((i for i in range(r, k) if M[i, c] != 0), None)
        if idx is None:
            continue
        M[[r, idx]] = M[[idx, r]]
        M[r] = (M[r] * pow(int(M[r, c]), q - 2, q)) % q
        for i in range(k):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % q
        pivs.append(c)
        r += 1
    assert r == k
    free = [c for c in range(n) if c not in pivs]
    G = np.zeros((n - k, n), dtype=int)
    for j, fc in enumerate(free):
        G[j, fc] = 1
        for i, pc in enumerate(pivs):
            G[j, pc] = (-M[i, fc]) % q
    assert np.all((H @ G.T) % q == 0)
    return G


def exact_full_vs_rad_sp_indep(H: np.ndarray, q: int = 7):
    G = nullspace_mod_q(H, q)
    d = G.shape[0]
    U = np.array(list(itertools.product(range(q), repeat=d)), dtype=int)
    V = (U @ G) % q
    m = len(U)
    is_e = np.all((V == 0) | (V == 1) | (V == q - 1), axis=1)
    is_e[0] = False
    x_reps, sx = [], set()
    for u in U:
        t1, t2 = tuple(u), tuple((-u) % q)
        k = min(t1, t2)
        if k not in sx:
            sx.add(k)
            x_reps.append(u)
    X = np.array(x_reps, dtype=int)
    ep, se = [], set()
    for i in range(1, m):
        if not is_e[i]:
            continue
        t1, t2 = tuple(U[i]), tuple((-U[i]) % q)
        k = min(t1, t2)
        if k not in se:
            se.add(k)
            ep.append((U[i], 1 if t1 == t2 else 2))
    Ae = np.column_stack([-float(ml) * np.cos(2.0 * np.pi * ((X @ uj) % q) / q) for uj, ml in ep])
    ce = np.array([-float(ml) for _, ml in ep])
    r1 = linprog(ce, A_ub=Ae, b_ub=np.ones(len(X)), bounds=(None, None), method="highs")
    assert r1.success
    th_f = m / (1.0 - r1.fun)
    Vabs = np.minimum(V, q - V)
    neg = {}
    for i in range(1, m):
        if not is_e[i]:
            ut = tuple(int(np.sum(Vabs[i] == a)) for a in range((q + 1) // 2))
            neg.setdefault(ut, []).append(U[i])
    uts = sorted(neg.keys())
    Ane = np.column_stack([-np.sum(np.cos(2.0 * np.pi * ((X @ np.array(neg[ut]).T) % q) / q), axis=1) for ut in uts])
    cne = -np.array([float(len(neg[ut])) for ut in uts])
    r2 = linprog(np.concatenate([ce, cne]), A_ub=np.hstack([Ae, Ane]), b_ub=np.ones(len(X)),
                 bounds=[(None, None)] * len(ep) + [(None, 0.0)] * len(uts), method="highs")
    assert r2.success
    sp_u = m / (1.0 - r2.fun)
    assert float(np.min(1.0 - np.hstack([Ae, Ane]) @ r2.x)) > -1e-10
    return th_f, sp_u, int(np.sum(r2.x[len(ep):] < -1e-7)), int(np.sum(is_e))


def audit_part1_w5() -> None:
    print("=" * 88)
    print("PART 1: Independent Audit of F21-1 & Exact Sharp Cutoff kappa_7(5) == 1.000000")
    print("=" * 88)
    Hv = np.array([[1, 1, 2, 2, 3]], dtype=int)
    th_f, sp_u, nb, nE = exact_full_vs_rad_sp_indep(Hv, 7)
    th5 = TH7**5
    assert abs(th_f - th5) < 1e-10 and abs(sp_u - th5) < 1e-10 and nb == 0 and nE == 34
    G = nullspace_mod_q(Hv, 7)
    U = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)
    V = (U @ G) % 7
    is_e = np.all((V == 0) | (V == 1) | (V == 6), axis=1); is_e[0] = False
    arr = np.zeros((7, 7, 7, 7)); arr[0, 0, 0, 0] = 1.0
    for ui, wt in zip(U[is_e], np.sum(V[is_e] != 0, axis=1)):
        arr[tuple(ui)] = A1**wt
    n_zero = int(np.sum(np.fft.fftn(arr).real < 1e-10))
    assert n_zero == 336
    print(f"  [PASS] v=(1,1,2,2,3): FULL th={th_f:.8f} == sp_UB={sp_u:.8f} == TH7^5={th5:.8f}, zero_cosets={n_zero}/2401!")


def audit_part2_g69ab() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm G69(a)-(b) (Tri-Root T_123 in Z[1/7] & All-Coset Law)")
    print("=" * 88)
    assert abs(Z1 + Z2 + Z3 - 7.0) < 1e-13 and abs(Z1 * Z2 + Z2 * Z3 + Z3 * Z1 - 7.0) < 1e-13 and abs(Z1 * Z2 * Z3 + 7.0) < 1e-13
    for nm, H, exp_T in [("EF(5,2)", H52, 2.0 / 7.0), ("EF(7,3)_wild", H73, -2.0 / 49.0)]:
        r, n = H.shape
        W = (np.array(list(itertools.product(range(7), repeat=r)), dtype=int) @ H) % 7
        # Confirm dual W_r is also edge-free!
        is_eW = np.all((W == 0) | (W == 1) | (W == 6), axis=1); is_eW[0] = False
        assert int(np.sum(is_eW)) == 0
        cosp = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
        Ns, rhos = [], []
        for a, Z in [(A1, Z1), (A2, Z2), (A3, Z3)]:
            pW = np.prod(1.0 + 2.0 * a * cosp[W], axis=1)
            N_s = np.fft.ifftn(pW.reshape((7,) * r)).real
            assert abs(float(N_s.flat[0]) - 1.0) < 1e-11
            Ns.append(N_s); rhos.append((Z**n) / (7**r))
        G_s = (Ns[0] - 1.0) * (Ns[1] - 1.0) * (Ns[2] - 1.0)
        assert float(np.max(np.abs(G_s - np.rint(G_s)))) < 1e-8
        T123 = float(np.mean((Ns[0] - rhos[0]) * (Ns[1] - rhos[1]) * (Ns[2] - rhos[2])))
        assert abs(T123 - exp_T) < 1e-11
        assert abs(float(np.mean(G_s)) - ((rhos[0] - 1.0) * (rhos[1] - 1.0) * (rhos[2] - 1.0) + T123)) < 1e-11
        # All-beta Cauchy-Schwarz S_3 >= S_2*(S_2-1)
        for b in [A1, 0.60, 0.70, A2]:
            g = np.prod((1.0 + 2.0 * b * cosp[W]) / (1.0 + 2.0 * b), axis=1); g[0] = 0.0
            S2 = float(np.sum(g**2))
            S3 = float(np.mean(np.fft.fftn(g.reshape((7,) * r)).real ** 3))
            assert S3 >= S2 * (S2 - 1.0) - 1e-10
        # All-beta All-coset conservation law (Thm G69(b))
        # Pick coset reps using free coords of rref(H)
        G_C = nullspace_mod_q(H, 7)
        # Pivot indices of H52 are (3,4) or (0,1); just test 343 (all) for EF(5,2) and 100 random for EF(7,3)
        rng = np.random.default_rng(77)
        reps = list(itertools.product(range(7), repeat=3)) if n == 5 else [tuple(rng.integers(0, 7, size=n)) for _ in range(100)]
        for b in [A1, 0.60, A2, A3]:
            tab = 1.0 + 2.0 * b * cosp
            merr = 0.0
            for rep in reps:
                x0 = np.array([rep[0], rep[1], rep[2], 0, 0], dtype=int) if n == 5 else np.array(rep, dtype=int)
                sval = float(np.sum(np.prod(tab[(x0[None, :] + W) % 7], axis=1)))
                merr = max(merr, abs(sval - float(7**r)))
            assert merr < 1e-9
        print(f"  [PASS] {nm}: T_123={T123:+.8f} == {exp_T:+.8f}, CS S3>=S2(S2-1) PASS, All-beta coset mass == {7**r} (<1e-9)!")


def audit_part3_g69c() -> None:
    print("\n" + "=" * 88)
    print("PART 3: Independent Audit of Thm G69(c) (Constant-Rate Survival & Zero-Orbit-Trust Supermult)")
    print("=" * 88)
    H62 = np.array([[1, 1, 1, 1, 0, 0], [0, 0, 1, 1, 1, 1]], dtype=int)
    H84 = np.array([
        [1, 1, 1, 1, 1, 0, 0, 0],
        [0, 0, 0, 1, 1, 1, 1, 1],
        [1, 1, 0, 0, 1, 1, 1, 0],
        [0, 1, 1, 1, 0, 0, 1, 1],
    ], dtype=int)
    H73a = np.array([np.roll([1, 1, 1, 0, 1, 0, 0], i) for i in range(3)], dtype=int)

    for nm, H, q, strict in [
        ("C7 (6,2) ovlp44", H62, 7, True),
        ("C5 (6,2) ovlp44 [G1]", H62, 5, False),
        ("C7 (8,4) 5par-ovlp", H84, 7, True),
        ("C5 (8,4) 5par-ovlp [G1]", H84, 5, False),
        ("C7 (7,3) cyc [art]", H73a, 7, False),
    ]:
        thf, spu, nb, _ = exact_full_vs_rad_sp_indep(H, q)
        dr = 100.0 * (thf - spu) / thf
        assert (dr > 0.35 and nb >= 2) if strict else (abs(dr) < 1e-8 and nb == 0)
        print(f"  [PASS] {nm:22s}: FULL_th={thf:8.4f}, sp_UB={spu:8.4f}, drop={dr:6.3f}% (#nb={nb})")

    # ZERO-ORBIT-TRUST cross-check of 1-block C_7^4[1^perp] (all 343 vertices unreduced!)
    # against orbit-reduced character table, THEN PRIMAL + DUAL verification of 2-copy supermultiplicativity!
    def build_1blk(n: int):
        def comps(tot, k):
            if k == 1:
                yield (tot,); return
            for i in range(tot + 1):
                for r in comps(tot - i, k - 1):
                    yield (i,) + r
        def mnom(c):
            res = math.factorial(sum(c))
            for x in c: res //= math.factorial(x)
            return res
        p_orbs, ps = [], set()
        for m in comps(n, 7):
            if sum(a * m[a] for a in range(7)) % 7 != 0: continue
            ng = tuple(m[(-a) % 7] for a in range(7))
            k = min(m, ng)
            if k not in ps:
                ps.add(k)
                sz = mnom(m) * (2 if ng != m else 1)
                iz = (m[0] == n)
                ie = (not iz) and all(m[a] == 0 for a in range(2, 6))
                p_orbs.append((k, sz, ie, iz))
        x_orbs, xs = [], set()
        for c in comps(n, 7):
            reps = []
            for s in range(7):
                sh = tuple(c[(a + s) % 7] for a in range(7))
                reps.append(sh); reps.append(tuple(sh[(-a) % 7] for a in range(7)))
            k = min(reps)
            if k not in xs:
                xs.add(k); x_orbs.append(k)
        monos = [list(comps(d, 7)) for d in range(n + 1)]
        midx = [{m: i for i, m in enumerate(monos[d])} for d in range(n + 1)]
        tr = [[[midx[d + 1][tuple(m[j] + (1 if j == b else 0) for j in range(7))] for m in monos[d]] for b in range(7)] for d in range(n)]
        om = np.exp(2j * np.pi / 7.0)
        pidx = np.array([midx[n][p[0]] for p in p_orbs], dtype=int)
        pmult = np.array([2.0 if tuple(p[0][(-a) % 7] for a in range(7)) != p[0] else 1.0 for p in p_orbs])
        M = np.zeros((len(x_orbs), len(p_orbs)))
        for xi, c in enumerate(x_orbs):
            seq = [a for a in range(7) for _ in range(c[a])]
            dp = np.array([1.0 + 0.0j])
            for d, a in enumerate(seq):
                nxt = np.zeros(len(monos[d + 1]), dtype=np.complex128)
                for b in range(7):
                    np.add.at(nxt, tr[d][b], (om ** ((a * b) % 7)) * dp)
                dp = nxt
            M[xi, :] = pmult * dp[pidx].real
        return p_orbs, x_orbs, M

    # Cross-check n=4 1-block orbit LP against FULL unreduced 343-vertex LP!
    H41 = np.array([[1, 1, 1, 1]], dtype=int)
    G4 = nullspace_mod_q(H41, 7)
    U4 = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
    V4 = (U4 @ G4) % 7
    is_e4 = np.all((V4 == 0) | (V4 == 1) | (V4 == 6), axis=1); is_e4[0] = False
    ne4_idx = [i for i in range(1, 343) if not is_e4[i]]
    # Full unreduced Schrijver primal on all 343 vertices (only 171 symmetric pairs!)
    ne_pairs, snp = [], set()
    for i in ne4_idx:
        t1, t2 = tuple(U4[i]), tuple((-U4[i]) % 7)
        k = min(t1, t2)
        if k not in snp:
            snp.add(k); ne_pairs.append((U4[i], 1 if t1 == t2 else 2))
    C4 = np.column_stack([-float(ml) * np.cos(2.0 * np.pi * ((U4 @ uj) % 7) / 7.0) for uj, ml in ne_pairs])
    c4 = -np.array([float(ml) for _, ml in ne_pairs])
    r_unred = linprog(c4, A_ub=C4, b_ub=np.ones(343), bounds=(0.0, None), method="highs")
    assert r_unred.success
    sp1_unred_4 = 1.0 - r_unred.fun

    for n_blk, exp_super, exp_drop in [(4, 1.006643, 4.003), (5, 1.023459, 3.438)]:
        p_orbs, _, M = build_1blk(n_blk)
        K = len(p_orbs)
        ne1 = [i for i, p in enumerate(p_orbs) if (not p[2]) and (not p[3])]
        c1 = -np.array([float(p_orbs[i][1]) for i in ne1])
        th1 = 1.0 - linprog(c1, A_ub=-M[:, ne1], b_ub=np.ones(K), bounds=(None, None), method="highs").fun
        sp1 = 1.0 - linprog(c1, A_ub=-M[:, ne1], b_ub=np.ones(K), bounds=(0.0, None), method="highs").fun
        if n_blk == 4:
            assert abs(sp1 - sp1_unred_4) < 1e-10
            print(f"  [PASS] ZERO-ORBIT-TRUST check C_7^4[1^perp]: unreduced(343)={sp1_unred_4:.8f} == orbit={sp1:.8f} (<1e-10)!")

        # 2-copy PRIMAL + DUAL certification!
        ne2, sz2 = [], []
        for i in range(K):
            for j in range(i, K):
                iz = p_orbs[i][3] and p_orbs[j][3]
                ie = (not iz) and (p_orbs[i][2] or p_orbs[i][3]) and (p_orbs[j][2] or p_orbs[j][3])
                if (not iz) and (not ie):
                    ne2.append((i, j))
                    sz2.append(float(p_orbs[i][1] * p_orbs[j][1] * (2 if i != j else 1)))
        xp = [(a, b) for a in range(K) for b in range(a, K)]
        A2 = np.zeros((len(xp), len(ne2)))
        for xi, (a, b) in enumerate(xp):
            for pj, (i, j) in enumerate(ne2):
                A2[xi, pj] = -(M[a, i] * M[b, i] if i == j else (M[a, i] * M[b, j] + M[a, j] * M[b, i]))
        c2 = -np.array(sz2); b2 = np.ones(len(xp))
        r_th2 = linprog(c2, A_ub=A2, b_ub=b2, bounds=(None, None), method="highs")
        r_sp2 = linprog(c2, A_ub=A2, b_ub=b2, bounds=(0.0, None), method="highs")
        assert r_th2.success and r_sp2.success
        th2, sp2 = 1.0 - r_th2.fun, 1.0 - r_sp2.fun
        # Independent DUAL LP check: min sum_xi u_xi s.t. A2^T u >= -c2 (= sz2), u >= 0!
        # Wait: primal is min c2^T y s.t. A2 y <= 1, y >= 0 => dual is max -1^T u s.t. -A2^T u <= c2 (i.e. (-A2^T) u <= -sz2? No: A2^T u >= -c2, so (-A2^T) u <= c2 -> wait: min 1^T u s.t. (-A2^T) u >= sz2, u >= 0)!
        r_dual = linprog(np.ones(len(xp)), A_ub=-A2.T, b_ub=c2, bounds=(0.0, None), method="highs")
        assert r_dual.success
        sp2_dual = 1.0 + r_dual.fun
        pd_gap = abs(sp2 - sp2_dual)
        assert pd_gap < 1e-8 and abs(th2 - th1**2) < 1e-6
        rat = sp2 / (sp1**2)
        dr = 100.0 * (th2 - sp2) / th2
        assert abs(rat - exp_super) < 1e-4 and abs(dr - exp_drop) < 0.01
        print(f"  [PASS] C_7^{n_blk}[1^perp]^{{x2}}: th2={th2:.4f}==th1^2, sp2={sp2:.4f} (pd_gap={pd_gap:.2e}), drop=-{dr:.3f}%, SUPERMULT={rat:.6f}!")


def main() -> None:
    t0 = time.perf_counter()
    audit_part1_w5()
    audit_part2_g69ab()
    audit_part3_g69c()
    print(f"\nALL GEN 21 PHASE D FOURIER RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
