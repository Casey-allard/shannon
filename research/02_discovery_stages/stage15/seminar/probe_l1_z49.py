#!/usr/bin/env python3
"""Round 1 Probe L1: Z_49 / GR(49, r) Kerdock-Preparata Gray-map codes for C_7^d."""

import math
import time
import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26 = 3258840066218353.0 / 1e15


def gray_conflict_profile(phi):
    c = np.zeros(49, dtype=np.int64)
    x = np.arange(49)
    px = phi[x]
    for delta in range(1, 49):
        py = phi[(x + delta) % 49]
        dx = (px[:, 0] - py[:, 0]) % 7
        dy = (px[:, 1] - py[:, 1]) % 7
        bad = ((dx <= 1) | (dx == 6)) & ((dy <= 1) | (dy == 6))
        c[delta] = int(np.sum(bad))
    return c


def check_c7_indep_exact(pts):
    """Exact zero-float pairwise edge check on C_7^d using base-7 index or chunked comparisons."""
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


def check_subcode_fast(sub, phi):
    """For a Z_49-submodule sub (closed under -), only need to check (sub[i] + sub[0])? No, phi is NONLINEAR!
    Wait: for Z_49-submodule, we MUST check all pairs (x, x+delta) or use fast grid for d=6,8!"""
    pts = phi[sub].reshape(len(sub), -1)
    return check_c7_indep_exact(pts)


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


def main():
    t0 = time.time()
    rng = np.random.default_rng(42)
    x = np.arange(49)
    a = x % 7
    b = x // 7

    # Slope Gray maps where 7*Z_49 is an independent 7-cycle (b, 2b) or (b, 3b) or nonlinear in a
    phi_slope2 = np.stack([b, (2 * b + a) % 7], axis=1)
    phi_slope3 = np.stack([b, (3 * b + a) % 7], axis=1)
    phi_slope2_q = np.stack([(b + (a * a) % 7) % 7, (2 * b + a) % 7], axis=1)  # Wait: check bijection!
    # For phi_slope2_q: invert? Map (u, v) = (b + a^2, 2b + a) -> v - 2u = a - 2a^2 mod 7 -> NOT injective!
    # Fix bijection: (b + f(a), 2b + a) is bijection iff f'(a) != 1/2? Wait: 2*(b + f(a)) - (2b + a) = 2*f(a) - a!
    # If g(a) = 2*f(a) - a is a bijection on Z_7, then (b+f(a), 2b+a) IS a bijection!
    # E.g. 2*f(a) - a = a^3 (bijection since gcd(3,6)!=1? Wait x^3 takes {0,1,6}, NOT bijection! x^5 IS bijection mod 7! Check: gcd(5,6)=1!)
    # Let 2*f(a) - a = a^5 mod 7 => f(a) = 4*(a + a^5) mod 7!
    phi_slope2_inv5 = np.stack([(b + 4 * (a + (a ** 5) % 7)) % 7, (2 * b + a) % 7], axis=1)
    assert len({tuple(p) for p in phi_slope2_inv5}) == 49

    # Also SA Gray map keeping c[7]=c[14]=c[21]=0 AND maximizing univ_safe
    cur_phi = phi_slope2.copy()
    cur_c = gray_conflict_profile(cur_phi)
    best_phi, best_c = cur_phi.copy(), cur_c.copy()
    def score_fn(c):
        # heavily penalize c[7], c[14], c[21] > 0, then maximize univ_safe
        pen = int(c[7] + c[14] + c[21]) * 100000
        return -pen + int(np.sum(c[1:] == 0)) * 1000 - int(np.sum(c[1:] ** 2))
    cur_obj = score_fn(cur_c)
    best_obj = cur_obj
    for step in range(3000):
        i, j = rng.integers(0, 49, size=2)
        if i == j:
            continue
        cur_phi[[i, j]] = cur_phi[[j, i]]
        nc = gray_conflict_profile(cur_phi)
        nobj = score_fn(nc)
        if nobj >= cur_obj or rng.random() < math.exp((nobj - cur_obj) / max(50.0 * (1.0 - step / 3000.0), 1.0)):
            cur_obj, cur_c = nobj, nc
            if cur_obj > best_obj:
                best_obj, best_phi, best_c = cur_obj, cur_phi.copy(), nc.copy()
        else:
            cur_phi[[i, j]] = cur_phi[[j, i]]

    phis = [
        ("slope2", phi_slope2),
        ("slope3", phi_slope3),
        ("slope2_a5", phi_slope2_inv5),
        ("SA_7safe", best_phi),
    ]
    for name, phi in phis:
        c = gray_conflict_profile(phi)
        print(f"[Gray {name}] 7Z_c={[int(c[7]), int(c[14]), int(c[21])]}, univ_safe={np.sum(c[1:]==0)}/48, always_bad={np.sum(c[1:]==49)}/48, max_c={np.max(c[1:])}")

    # Test d=6 (m=3 in Z_49^3): 343-subcodes + coset unions!
    print("\n--- d=6 (m=3 in Z_49^3): 343-subcodes & K-cosets ---")
    for name, phi in phis:
        valid_343 = 0
        best_cosets = 0
        best_pts_d6 = None
        for trial in range(150):
            g1 = rng.integers(0, 49, size=3)
            g2 = rng.integers(0, 7, size=3) * 7
            u1 = np.arange(49)[:, None] * g1[None, :]
            u2 = np.arange(7)[:, None] * g2[None, :]
            sub = (u1[:, None, :] + u2[None, :, :]).reshape(-1, 3) % 49
            if len({tuple(r) for r in sub}) != 343:
                continue
            pts = phi[sub].reshape(343, 6)
            if check_c7_indep_exact(pts):
                valid_343 += 1
                coset_pts = [pts]
                for _ in range(80):
                    s = rng.integers(0, 49, size=3)
                    c_pts = phi[(sub + s[None, :]) % 49].reshape(343, 6)
                    if not check_c7_indep_exact(c_pts):
                        continue
                    if check_c7_indep_exact(np.vstack(coset_pts + [c_pts])):
                        coset_pts.append(c_pts)
                if len(coset_pts) > best_cosets:
                    best_cosets = len(coset_pts)
                    best_pts_d6 = np.vstack(coset_pts)
        print(f"  d=6 [{name}] valid_343={valid_343}/150, best_cosets={best_cosets} (M={best_cosets*343} vs 1109)")
        if best_pts_d6 is not None:
            print("    audit:", spectral_audit(best_pts_d6))

    # Test d=6 Kerdock on 49-subcodes (7^2=49, need >=23 cosets = 1,127 > 1,109, or >=25 = 1,225 > Wave26^6=1,197.8)!
    print("\n--- d=6 (m=3 in Z_49^3): 49-subcode Kerdock coset packing ---")
    for name, phi in [("slope2", phi_slope2), ("slope2_a5", phi_slope2_inv5), ("SA_7safe", best_phi)]:
        best_M_49 = 0
        best_pts_49 = None
        for trial in range(25):
            g1 = rng.integers(0, 49, size=3)
            sub = (np.arange(49)[:, None] * g1[None, :]) % 49
            if len({tuple(r) for r in sub}) != 49:
                continue
            pts = phi[sub].reshape(49, 6)
            if not check_c7_indep_exact(pts):
                continue
            coset_pts = [pts]
            for _ in range(300):
                s = rng.integers(0, 49, size=3)
                c_pts = phi[(sub + s[None, :]) % 49].reshape(49, 6)
                if not check_c7_indep_exact(c_pts):
                    continue
                if check_c7_indep_exact(np.vstack(coset_pts + [c_pts])):
                    coset_pts.append(c_pts)
            tot = len(coset_pts) * 49
            if tot > best_M_49:
                best_M_49 = tot
                best_pts_49 = np.vstack(coset_pts)
        print(f"  d=6 49-cosets [{name}] best_M={best_M_49} ({best_M_49//49} cosets vs 1109 / 1198)")
        if best_pts_49 is not None:
            print("    audit:", spectral_audit(best_pts_49))

    # Test d=8 (m=4 in Z_49^4): 2,401-subcodes (fast check using 7^8 grid or 2401 only 20 trials)
    print("\n--- d=8 (m=4 in Z_49^4): 2,401-subcodes + cosets (need 6 = 14,406 > 12,721) ---")
    for name, phi in [("slope2", phi_slope2), ("SA_7safe", best_phi)]:
        valid_2401 = 0
        best_cos_d8 = 0
        for trial in range(25):
            g1 = rng.integers(0, 49, size=4)
            g2 = rng.integers(0, 49, size=4)
            sub = (np.arange(49)[:, None, None] * g1[None, None, :] + np.arange(49)[None, :, None] * g2[None, None, :]).reshape(-1, 4) % 49
            if len(np.unique(sub, axis=0)) != 2401:
                continue
            pts = phi[sub].reshape(2401, 8)
            if check_c7_indep_exact(pts):
                valid_2401 += 1
                coset_pts = [pts]
                for _ in range(30):
                    s = rng.integers(0, 49, size=4)
                    c_pts = phi[(sub + s[None, :]) % 49].reshape(2401, 8)
                    if check_c7_indep_exact(c_pts) and check_c7_indep_exact(np.vstack(coset_pts + [c_pts])):
                        coset_pts.append(c_pts)
                best_cos_d8 = max(best_cos_d8, len(coset_pts) * 2401)
        print(f"  d=8 [{name}] valid_2401={valid_2401}/25, best_M={best_cos_d8}")

    # Test GR(49, 2) Kerdock-style trace code mapped via phi_slope2 into Z_7^{2m}
    # GR(49, 2) = Z_49[X] / (X^2 + 6X + 3) (check primitive mod 7: x^2 - x + 3 has disc 1 - 12 = -11 = 3 mod 7 (QNR!) and norm 3 (primitive? 3^1=3, 3^2=2, 3^3=6, 3^6=1 -> primitive!))
    #Wait: Teichmuller lift of X^2 - X + 3 mod 7 into Z_49: X^2 + b X + c dividing X^48 - 1!
    print("\n--- GR(49, 2) Trace Code Check (shortened to m=3, 4, 5 coords) ---")
    # Build GR(49, 2) multiplication table directly by finding basic irreducible X^2 + a X + b mod 49 dividing X^48 - 1!
    # Actually Frobenius on GR(49, 2): Hensel lift of x^2 + 6x + 3 mod 7.
    # For x^2 + ax + b = 0, roots u, v satisfy u+v = -a, uv = b. Over F_7: u^7 = v = 1 - u => u^8 = u - u^2 = 3.
    # Wait: Hensel lift to mod 49: u0^2 - u0 + 3 = 0 mod 7. Let u0^7 = u1 mod 49 where u1 = 1 - u0? No, Frobenius lifts to u^7 = u_conj mod 49!
    # Even simpler: search (A, B) mod 49 with A = 6 mod 7, B = 3 mod 7 such that X^48 = 1 mod (49, X^2 + A X + B)!
    def poly_mul(p, q, A, B):
        c0 = (p[0]*q[0] - B*p[1]*q[1]) % 49
        c1 = (p[0]*q[1] + p[1]*q[0] - A*p[1]*q[1]) % 49
        return (c0, c1)
    found_gr = None
    for dA in range(7):
        for dB in range(7):
            A = (6 + 7*dA) % 49
            B = (3 + 7*dB) % 49
            # compute (0, 1)^48
            cur = (1, 0)
            base = (0, 1)
            for _ in range(48):
                cur = poly_mul(cur, base, A, B)
            if cur == (1, 0):
                found_gr = (A, B)
                break
        if found_gr:
            break
    print(f"  Found Teichmuller poly GR(49,2): X^2 + {found_gr[0]} X + {found_gr[1]} mod 49")
    # Build Teichmuller set T (0 + 48 powers of xi)
    A_gr, B_gr = found_gr
    T = [(0, 0)]
    cur = (1, 0)
    for _ in range(48):
        T.append(cur)
        cur = poly_mul(cur, (0, 1), A_gr, B_gr)
    # Trace Tr(z) = z + sigma(z) = 2*z0 - A_gr*z1 mod 49 (since xi + xi^7 = -A_gr mod 49!)
    def tr_gr(z):
        return (2 * z[0] - A_gr * z[1]) % 49
    # Check trace values Tr(alpha * xi^i + 7 * beta * xi^i) for m=3,4,5 sampled positions!
    # Wait: Kerdock over GR(49, 2): length n=49 has codewords c_i = Tr(alpha * t_i) + gamma mod 49 (size 49^3) -> too big for d=98 unless punctured to m=3,4,5!
    # Wait: for m=3,4,5 coordinates {t_1,...,t_m} subset T, Tr(alpha * t_j) + 7*beta_j only has 49^2 = 2,401 values of alpha!
    # Check if ANY 3-coord or 4-coord subset of T gives 343 or 2401 independent words under phi_slope2!
    for m_sub, target_sz in [(3, 343), (4, 2401)]:
        ok_gr = 0
        for _ in range(40):
            idx_t = rng.choice(49, size=m_sub, replace=False)
            # 2401 values of alpha = a0 + a1*xi -> take subgroup of size 343 or all 2401!
            if m_sub == 3:
                # 7*Z_49 * xi + Z_49 -> 343 alphas
                alphas = [(a0, 7 * a1) for a0 in range(49) for a1 in range(7)]
            else:
                alphas = [(a0, a1) for a0 in range(49) for a1 in range(49)]
            cw = np.array([[tr_gr(poly_mul(al, T[idx], A_gr, B_gr)) for idx in idx_t] for al in alphas], dtype=np.int64)
            pts = phi_slope2[cw].reshape(len(alphas), 2 * m_sub)
            if check_c7_indep_exact(pts):
                ok_gr += 1
        print(f"  GR(49,2) shortened m={m_sub} (sz={target_sz}) valid={ok_gr}/40")

    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
