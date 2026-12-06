#!/usr/bin/env python3
"""Round 1 Probe L3: Non-Abelian PSL(2,7) / SL(2,7) / Cubic-Residue / B_21 Nonlinear Gluings."""

import math
import time
import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26 = 3258840066218353.0 / 1e15


def check_c7_indep_exact(pts):
    pts = np.asarray(pts, dtype=np.int8) % 7
    M, d = pts.shape
    if M <= 1:
        return True
    for i in range(0, M, 512):
        end = min(M, i + 512)
        blk = pts[i:end]
        rem = pts[i:]
        m = np.ones((end - i, len(rem)), dtype=bool)
        for ax in range(d):
            diff = np.abs(blk[:, None, ax] - rem[None, :, ax])
            m &= (diff <= 1) | (diff == 6)
            if not np.any(m):
                break
        for r in range(end - i):
            m[r, r] = False
        if np.any(m):
            return False
    return True


def spectral_audit(pts):
    pts = np.asarray(pts, dtype=np.int64) % 7
    M, d = pts.shape
    grid = np.zeros((7,) * d, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0
    F = np.fft.fftn(grid)
    P = np.abs(F) ** 2
    P_ac = P.copy()
    P_ac[(0,) * d] = 0.0
    maxF_M = math.sqrt(float(np.max(P_ac))) / M
    coords = np.array(np.meshgrid(*([np.arange(7)] * d), indexing="ij")).reshape(d, -1).T
    hw = np.sum(coords != 0, axis=1)
    n3 = np.sum((coords == 3) | (coords == 4), axis=1)
    P_flat = P.ravel()
    ac_tot = (7.0 ** d) * M - M * M
    e_012 = float(np.sum(P_flat[(hw > 0) & (n3 == 0)]))
    e_12 = float(np.sum(P_flat[(hw == 1) | (hw == 2)]))
    lov = (THETA ** d) * M - M * M
    eff = ((7.0 ** d) * lov / e_012) ** (1.0 / d) if e_012 > 0 else 0.0
    return dict(M=M, rate=M ** (1.0 / d), maxF_M=maxF_M, ac1d2d=100.0 * e_12 / ac_tot, effMult=eff)


def build_sl2_7():
    """All 336 matrices (a,b,c,d) in SL(2, F_7), and 168 in PSL(2,7) (canonical rep)."""
    sl = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if (a * d - b * c) % 7 == 1:
                        sl.append((a, b, c, d))
    sl = np.array(sl, dtype=np.int64)
    # Canonical PSL(2,7) rep: first nonzero entry in {1,2,3}
    psl = []
    seen = set()
    for row in sl:
        neg = tuple((-row) % 7)
        t = tuple(row)
        canon = min(t, neg)
        if canon not in seen:
            seen.add(canon)
            psl.append(list(canon))
    return sl, np.array(psl, dtype=np.int64)


def greedy_mis_pts(pts, rng, trials=5):
    pts = np.asarray(pts, dtype=np.int8) % 7
    N, d = pts.shape
    adj = [[] for _ in range(N)]
    for i in range(0, N, 512):
        end = min(N, i + 512)
        blk = pts[i:end]
        rem = pts[i:]
        m = np.ones((end - i, len(rem)), dtype=bool)
        for ax in range(d):
            diff = np.abs(blk[:, None, ax] - rem[None, :, ax])
            m &= (diff <= 1) | (diff == 6)
            if not np.any(m):
                break
        for r in range(end - i):
            m[r, r] = False
        rows, cols = np.where(m)
        for r, c in zip(rows, cols):
            u = i + int(r)
            v = i + int(c)
            if v > u:
                adj[u].append(v)
                adj[v].append(u)
    degs = np.array([len(a) for a in adj], dtype=np.int32)
    best = []
    for _ in range(trials):
        alive = np.ones(N, dtype=bool)
        order = np.argsort(degs + rng.uniform(0, 0.5, size=N))
        chosen = []
        for u in order:
            if not alive[u]:
                continue
            chosen.append(int(u))
            alive[u] = False
            for v in adj[u]:
                alive[v] = False
        if len(chosen) > len(best):
            best = chosen
    return pts[best], float(np.mean(degs))


def main():
    t0 = time.time()
    rng = np.random.default_rng(777)
    sl, psl = build_sl2_7()
    print(f"|SL(2,7)|={len(sl)}, |PSL(2,7)|={len(psl)}")

    # 1. Induced graph on SL(2,7) in C_7^4 and PSL(2,7) in C_7^4
    mis_sl4, deg_sl4 = greedy_mis_pts(sl, rng, trials=10)
    assert check_c7_indep_exact(mis_sl4)
    print(f"[L3-1] SL(2,7) in C_7^4: avg_deg={deg_sl4:.2f}, MIS={len(mis_sl4)} (vs alpha(C_7^4)=108)")

    # 2. Embed PSL(2,7) (168 elements) into C_7^5 or C_7^6 via trace/det/cubic-residue/Mobius invariants!
    # Check trace tr=(a+d)%7, (a+2b+3c+4d), x^3 mod 7 (cubic residue!)
    # Wait: cubic residue map chi(x) = 2 * (x^3 % 7) maps F_7 -> {0, 2, 5} (indep set in C_7!)
    a, b, c, d = psl[:, 0], psl[:, 1], psl[:, 2], psl[:, 3]
    tr = (a + d) % 7
    for label, extra in [
        ("tr, 2*tr^3", np.stack([tr, (2 * (tr ** 3)) % 7], axis=1)),
        ("tr, (a-d)^2", np.stack([tr, ((a - d) ** 2) % 7], axis=1)),
        ("a^3, b^3 (scaled *2)", np.stack([(2 * (a ** 3)) % 7, (2 * (b ** 3)) % 7], axis=1)),
        ("Mobius g(0), g(1) [inf->0]", np.stack([(b * np.where(d != 0, pow_inv := np.array([0,1,4,5,2,3,6])[d], 0)) % 7,
                                                (((a + b) % 7) * np.array([0,1,4,5,2,3,6])[(c + d) % 7]) % 7], axis=1)),
    ]:
        pts6 = np.hstack([psl, extra])
        mis6, deg6 = greedy_mis_pts(pts6, rng, trials=8)
        print(f"  PSL(2,7) -> C_7^6 [{label}]: avg_deg={deg6:.2f}, MIS={len(mis6)}/168")

    # 3. Non-abelian SL(2,7)-orbit / coset gluing in C_7^6 and C_7^8:
    # Consider PSL(2,7) acting on 6D or 7D or 8D via Mobius action on P^1(F_7) = {0..6, inf}!
    # Wait: map each g in SL(2,7) to its action on {1,2,3,4,5,6} (skipping poles via 0), OR use B_21 = F_7 \rtimes (F_7^\times)^2 (order 21) acting on F_7!
    # Wait: B_21 acts on F_7^m by (u, s) -> a*u + b! What about a non-abelian semidirect product code in C_7^6, C_7^7, C_7^8:
    # Take u in F_7^m (e.g. m=4 for d=6, m=5 for d=7,8), apply NON-ABELIAN matrix product M(u) in SL(2,7) or cubic-residue twist!
    # Specifically: for u=(x,y,z,w) in F_7^4 (N=2401), let g(u) = [[1, x], [0, 1]] * [[1, 0], [y, 1]] * [[1, z], [0, 1]] * [[1, 0], [w, 1]] in SL(2,7)!
    # That's a non-abelian cocycle map F_7^4 -> SL(2,7)! Look at its upper-right & lower-left or trace as coordinates in C_7^6!
    print("\n--- [L3-2] Non-Abelian SL(2,7) Matrix-Product Cocycle on F_7^4 (d=6) & F_7^5 (d=7,8) ---")
    u4 = np.array(np.meshgrid(*([np.arange(7)] * 4), indexing="ij")).reshape(4, -1).T  # 2401 x 4
    # M1 = [[1, x],[0,1]] * [[1,0],[y,1]] = [[1+xy, x],[y, 1]]
    # M2 = [[1+zw, z],[w, 1]]
    # Prod P = M1 * M2 -> non-abelian polynomial of deg 4 in (x,y,z,w)!
    x0, x1, x2, x3 = u4[:, 0], u4[:, 1], u4[:, 2], u4[:, 3]
    m1_00 = (1 + x0 * x1) % 7
    m1_01 = x0
    m1_10 = x1
    m1_11 = np.ones_like(x0)
    m2_00 = (1 + x2 * x3) % 7
    m2_01 = x2
    m2_10 = x3
    m2_11 = np.ones_like(x0)
    p00 = (m1_00 * m2_00 + m1_01 * m2_10) % 7
    p01 = (m1_00 * m2_01 + m1_01 * m2_11) % 7
    p10 = (m1_10 * m2_00 + m1_11 * m2_10) % 7
    p11 = (m1_10 * m2_01 + m1_11 * m2_11) % 7
    # Map (u4, (p00+p11, p01-p10)) or (u4, (p00, p01)) in C_7^6
    for lbl, r2 in [
        ("SL2_cocycle_(tr, p01)", np.stack([(p00 + p11) % 7, p01], axis=1)),
        ("SL2_cocycle_(p00, p01)", np.stack([p00, p01], axis=1)),
        ("SL2_cocycle_cubic_(tr+2x3, p01)", np.stack([(p00 + p11 + 2 * (x0**3)) % 7, (p01 + 2 * (x2**3)) % 7], axis=1)),
    ]:
        pts6 = np.hstack([u4, r2])
        mis6, deg6 = greedy_mis_pts(pts6, rng, trials=5)
        aud = spectral_audit(mis6)
        print(f"  d=6 [{lbl}] avg_deg={deg6:.2f}, MIS={len(mis6)} (vs 1109), maxF/M={aud['maxF_M']:.4f}, 1D+2D={aud['ac1d2d']:.3f}%, effMult={aud['effMult']:.4f}")

    # 4. Also test d=7 (N=7^5=16,807? No, test B_21 = Z_7 \rtimes Z_3 or cubic-residue non-linear gluing on C_7^6 / C_7^7)
    # Wait: Test 2*x^3 mod 7 (cubic residue shift) inside a B_21 (non-abelian) fiber over C_7^5 / C_7^6 / C_7^7!
    # Consider C_7^7 via non-abelian F_7 \rtimes Z_3 (order 21) or F_7 \rtimes Z_6 (AGL(1,7), order 42):
    # Wait: in F_7^7, if we map (u in F_7^5) -> (u, f(u)) using cubic residues 2*(L(u))^3 mod 7 (values {0, 2, 5}),
    # notice 2*(L(u))^3 ALWAYS belongs to {0, 2, 5} (an independent set of size 3 in C_7)!
    # Wait: if we replace linear row A u by A u + 2 * (w.u)^3 * v (cubic-residue twist):
    # Let's test on d=7 (m=5, r=2, target > 3,686 / 3,904)!
    print("\n--- [L3-3] Cubic-Residue 2*x^3 & SL(2,7) Cocycle on d=7 (m=5, r=2, N=16,807, target > 3,686) ---")
    u5 = np.array(np.meshgrid(*([np.arange(7)] * 5), indexing="ij")).reshape(5, -1).T
    # Best linear [7,5]_7 A52
    A52 = np.array([[1,0],[0,1],[1,2],[2,1],[3,5]], dtype=np.int64)
    # Check cubic residue twist: f(u) = A u + 2*(u^3 mod 7) @ B
    B_cr = np.array([[1,2],[2,4],[3,1],[1,5],[4,3]], dtype=np.int64)
    for lbl, pts7 in [
        ("cubic_res_2x3", np.hstack([u5, ((u5 @ A52) + 2 * ((u5 ** 3) @ B_cr)) % 7])),
        ("SL2_5prod_tr_p01", None),
    ]:
        if pts7 is None:
            # 5-fold SL(2,7) cocycle on u5
            x0,x1,x2,x3,x4 = u5[:,0],u5[:,1],u5[:,2],u5[:,3],u5[:,4]
            # Product of 5 elementary matrices E12(x0) E21(x1) E12(x2) E21(x3) E12(x4)
            a00, a01, a10, a11 = np.ones_like(x0), x0.copy(), np.zeros_like(x0), np.ones_like(x0)
            for idx, xk in enumerate([x1, x2, x3, x4]):
                if idx % 2 == 0: # right mul by [[1,0],[xk,1]]
                    a00, a01 = (a00 + a01 * xk) % 7, a01
                    a10, a11 = (a10 + a11 * xk) % 7, a11
                else: # right mul by [[1,xk],[0,1]]
                    a00, a01 = a00, (a00 * xk + a01) % 7
                    a10, a11 = a10, (a10 * xk + a11) % 7
            pts7 = np.hstack([u5, np.stack([(a00 + a11) % 7, a01], axis=1)])
        mis7, deg7 = greedy_mis_pts(pts7, rng, trials=3)
        aud = spectral_audit(mis7)
        print(f"  d=7 [{lbl}] avg_deg={deg7:.2f}, MIS={len(mis7)} (vs 3,686 / 3,904), maxF/M={aud['maxF_M']:.4f}, 1D+2D={aud['ac1d2d']:.3f}%, effMult={aud['effMult']:.4f}")

    # 5. Also test Klein Quartic / PSL(2,7) Hurwitz (2,3,7) cosets on 7 coordinates (C_7^7)!
    # Can PSL(2,7) act on F_7^7 via Mobius on F_7 union {inf} or as a Cayley subset of C_7^7?
    # Wait: if we take a good base point v0 in F_7^7 and apply PSL(2,7) as 168 permutations of P^1(F_7) (restricted to stabilizer of inf = B_21 of size 21, OR projective coordinates):
    # Wait: 21 permutations of a single orbit gives <= 21 points; we already know from Stage 12/14 that non-abelian orbit unions in C_7^7 stall around 2,355 (wave6 PSL(2,7)) or 3,111 (F_21)!
    # What about SL(2,7) x SL(2,7) subset C_7^8 (112,896 points) - check average degree and sampling MIS!
    sl_112k_deg_sample = []
    # For a point (I, I) in SL(2,7)^2, how many neighbors in SL(2,7)^2?
    i_mat = np.array([1, 0, 0, 1], dtype=np.int64)
    d_sl = np.abs(sl - i_mat[None, :])
    nb_i = int(np.sum(np.all((d_sl <= 1) | (d_sl == 6), axis=1)))  # including self!
    # Check max/min degree of SL(2,7) in C_7^4
    degs_4 = []
    for row in sl:
        df = np.abs(sl - row[None, :])
        degs_4.append(int(np.sum(np.all((df <= 1) | (df == 6), axis=1))) - 1)
    # In SL(2,7)^2 subset C_7^8, deg(g1, g2) = (deg(g1)+1)*(deg(g2)+1) - 1!
    avg_d8_sl2 = (float(np.mean(degs_4)) + 1.0) ** 2 - 1.0
    print(f"\n[L3-4] SL(2,7) in C_7^4 degrees: min={min(degs_4)}, max={max(degs_4)}, mean={np.mean(degs_4):.2f}")
    print(f"       SL(2,7)^2 in C_7^8 (112,896 pts): mean_deg = {avg_d8_sl2:.2f} (vs target > 12,127 / 112,896 = 10.7% -> Caro-Wei gives ~112,896/(avg_deg+1) ~ {112896/(avg_d8_sl2+1):.1f})")

    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
