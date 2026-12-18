r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
THE DECISIVE ALL-n ASYMPTOTIC TEST OF GIBBS-FLAT `Las_2` (`M_2(lam) >= 0`) ON `C_5^n` AND `C_7^n`!

Tests FOUR razor-sharp questions simultaneously:
1. Exact separation of PURE PAIR BLOCK M_2^{pair}(k) vs. FULL M_2(k) (with singleton Schur complement)
   across C_5^{1..4} and C_7^{1..4}!
2. Exact 2-dim subspace u perp {1, eta(2h)} at k = 0^n on C_7^n (n = 2..40): kills ALL DC & Gtil(2h) rank-1 modes
   identically! Does K4(0)|_{perp {1, eta}} still have |eig| > r1^2, forcing exponential collapse lam_max -> 0?!
3. Exact ALL-n (n = 2..40) tensor-product test INCLUDING THE SINGLETON SCHUR COMPLEMENT
   at k = (1,1,...,1) and k = (0,...,0,3) (and mixed k)!
   Remember: on C_7^4, crit k = (0,0,0,3) hit lam_max = 0.4630 and k = (1,1,1,1) hit 0.4674
   WITH d4 < 0 AND w_sing > 0! What exact tensor-product vector replicates that negative eigenvalue
   for ALL n = 2..40?!
4. Exact diagonal-dominant / Gershgorin / Feynman diagram norm bound if lam_max DOES stay > 0, OR
   exact exponential decay rate gamma < 1 if lam_max -> 0 exponentially!!
"""
import json
import math
import os
import numpy as np
from d1_gibbs_flat_las2_exact import build_Gtil_odd_cycle
from d1_exact_tensor_k4_kill_test import build_1d_elementary_tensors, eval_exact_rayleigh_all_n


def check_pure_pair_vs_full_las2(q, n_list):
    """Compare EXACT lam_max of M_2^{pair}(k) alone vs FULL M_2(k) on C_q^n!"""
    print(f"\n=== [1] PURE PAIR BLOCK M_2^pair vs FULL M_2 ON C_{q}^n ===")
    rows = []
    for n in n_list:
        Gtil, _, r1, th, _ = build_Gtil_odd_cycle(q, n)
        N = q**n
        coords = np.array(np.unravel_index(np.arange(N), (q,) * n), dtype=np.int32).T
        pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int32)
        Gtil_flat = Gtil.reshape(N)
        neg_idx = ((-coords) % q) @ pows
        two_idx = ((2 * coords) % q) @ pows
        H_half = []
        seen = {0}
        for idx in range(1, N):
            if idx in seen: continue
            seen.add(idx); seen.add(int(neg_idx[idx]))
            if Gtil_flat[two_idx[idx]] > 0.0:
                H_half.append(idx)
        n_h = len(H_half)
        G2h = np.array([Gtil_flat[two_idx[h]] for h in H_half])
        H_half_coords = coords[np.array(H_half)]
        two_coords = (2 * coords) % q
        two_H_coords = (2 * H_half_coords) % q
        r1_n = r1**n

        W_hat = np.empty((n_h, N))
        for i, h_idx in enumerate(H_half):
            hc = coords[h_idx]
            W_hat[i] = np.fft.fftn(np.roll(Gtil, tuple(hc), tuple(range(n))) * np.roll(Gtil, tuple(-hc), tuple(range(n)))).real.reshape(N)
        Gtil_hat = np.fft.fftn(Gtil).real.reshape(N)
        G_diff2h = Gtil_flat[((two_H_coords[:, None, :] - two_H_coords[None, :, :]) % q) @ pows]
        G_sum2h = Gtil_flat[((two_H_coords[:, None, :] + two_H_coords[None, :, :]) % q) @ pows]
        G2h_pair = np.outer(G2h, G2h)

        h_stop = (q - 1) // 2
        k_test = [(0,) * n, (1,) * n, (0,) * (n - 1) + (h_stop,), (h_stop,) * n]
        if n >= 2:
            k_test.append((0,) * (n - 2) + (h_stop, h_stop))
        best_pair = (1.0, None)
        best_full = (1.0, None)
        for kr in k_test:
            k_arr = np.array(kr, dtype=np.int32)
            k_idx = int(k_arr @ pows)
            is_k0 = (k_idx == 0)
            off = 1 if is_k0 else 0
            dim = off + 1 + n_h
            As = [np.zeros((dim, dim)) for _ in range(5)]
            if is_k0:
                As[0][0, 0] = 1.0
                As[1][0, 1] = As[1][1, 0] = math.sqrt(N) * r1_n
                As[2][0, 2:] = As[2][2:, 0] = math.sqrt(N) * (r1_n**2) * G2h
            As[1][off, off] = r1_n
            As[2][off, off] = (r1_n**2) * Gtil_hat[k_idx]
            ang_kh = (2.0 * math.pi / q) * (H_half_coords @ k_arr)
            As[2][off, off + 1 :] = As[2][off + 1 :, off] = (r1_n**2) * G2h * (2.0 * np.cos(ang_kh))
            As[3][off, off + 1 :] = As[3][off + 1 :, off] = (r1_n**3) * G2h * W_hat[:, k_idx]
            np.fill_diagonal(As[2][off + 1 :, off + 1 :], (r1_n**2) * G2h)
            As[3][off + 1 :, off + 1 :] = (r1_n**3) * G2h_pair * (
                2.0 * np.cos(ang_kh[:, None] - ang_kh[None, :]) * G_diff2h
                + 2.0 * np.cos(ang_kh[:, None] + ang_kh[None, :]) * G_sum2h
            )
            u_plus_k = ((coords + k_arr[None, :]) % q) @ pows
            S4_k = ((W_hat * W_hat[:, u_plus_k]) @ np.cos((2.0 * math.pi / q) * (((two_coords + k_arr[None, :]) % q) @ H_half_coords.T))) / float(N)
            S4_k = 0.5 * (S4_k + S4_k.T)
            As[4][off + 1 :, off + 1 :] = (r1_n**4) * G2h_pair * S4_k

            # Bisect FULL M_2 and PURE PAIR M_2[off+1:, off+1:]!
            def bisect_mat(sl):
                lo, hi = 0.0, 1.0
                for _ in range(28):
                    m = 0.5 * (lo + hi)
                    M = As[0][sl, sl] + m * (As[1][sl, sl] + m * (As[2][sl, sl] + m * (As[3][sl, sl] + m * As[4][sl, sl])))
                    if float(np.linalg.eigvalsh(M)[0]) >= -1e-13:
                        lo = m
                    else:
                        hi = m
                return lo

            lf = bisect_mat(slice(0, dim))
            lp = bisect_mat(slice(off + 1, dim))
            if lf < best_full[0]: best_full = (lf, kr)
            if lp < best_pair[0]: best_pair = (lp, kr)
        print(f"  C_{q}^{n}: FULL M_2 lam_max = {best_full[0]:.6f} (k={list(best_full[1])}) | PURE PAIR M_2^pair lam_max = {best_pair[0]:.6f} (k={list(best_pair[1])})")
        rows.append({"n": n, "full_lam": best_full[0], "full_k": list(best_full[1]), "pair_lam": best_pair[0], "pair_k": list(best_pair[1])})
    return rows


def test_perp_1_and_eta_k4_all_n(q=7):
    """
    Restrict to EVEN vectors u on Z_7 orthogonal to BOTH 1 AND eta(2h) (2-dimensional subspace!).
    On this subspace:
      - ALL 0-eta, 1-eta, 2-eta-V, and external eta(2h1), eta(2h2) rank-1 DC terms VANISH IDENTICALLY!
      - ONLY genuine multi-particle connected diagrams survive!
    Check exact K4(0) eigenvalues and ALL-n Rayleigh quotients!
    """
    T2, T3, T4, eta1, r1, th, g = build_1d_elementary_tensors(q, 0)
    ev_basis = [np.eye(q)[0]]
    for h in range(1, (q + 1) // 2):
        eh = np.zeros(q); eh[h] = eh[q - h] = 1.0 / math.sqrt(2.0); ev_basis.append(eh)
    E_mat = np.column_stack(ev_basis)  # q x ((q+1)//2)
    v_one = E_mat.T @ np.ones(q)
    v_eta = E_mat.T @ np.array([eta1[(2 * h) % q] for h in range(q)])
    Q_all, _ = np.linalg.qr(np.column_stack([v_one, v_eta, np.eye(E_mat.shape[1])]))
    P_clean = E_mat @ Q_all[:, 2:]  # dim = (q-3)/2 (= 2 on C_7, 1 on C_5!)
    K4 = T4[60][1].real
    evs, vecs = np.linalg.eigh(P_clean.T @ K4 @ P_clean)
    print(f"\n=== [2] EXACT CLEAN SUBSPACE u perp {{1, eta(2h)}} AT k=0^n ON C_{q}^n (dim={P_clean.shape[1]}) ===")
    print(f"  1D K4(0)|_{{perp 1,eta}} eig/r1^2 = {np.round(evs / (r1**2), 6)}")

    # Also check ALL 64 terms of T4 on P_clean! Which mask b has largest |eig|/r1^2 on P_clean?
    max_masks = []
    for b in range(64):
        sgn, M = T4[b]
        Mc = P_clean.T @ M.real @ P_clean
        ev_b = np.linalg.eigvalsh(0.5 * (Mc + Mc.T)) / (r1**2)
        mr = max(abs(ev_b[0]), abs(ev_b[-1]))
        if mr > 1e-6:
            max_masks.append((mr, b, bin(b).count("1"), sgn, float(ev_b[0]), float(ev_b[-1])))
    max_masks.sort(reverse=True)
    print("  Top 8 non-vanishing Deg-4 masks on u perp {1, eta(2h)}:")
    for mr, b, pc, sgn, e0, e1 in max_masks[:8]:
        print(f"    mask={b:06b} (pop={pc}, sgn={sgn:+.0f}): eig/r1^2 in [{e0:+.6f}, {e1:+.6f}]")

    if q == 5:
        print("  (On C_5, dim=1 vector perp {1, eta(2h)} is supported solely on edges — skip all-n pair eval)")
        return
    # Test BOTH eigenvectors of P_clean on n = 2..30!
    u0 = P_clean @ vecs[:, 0]
    u1 = P_clean @ vecs[:, -1]
    for label, make_seq in [
        ("u_min^{otimes n} (odd n)", lambda n: [u0] * n),
        ("u_max^{n-1} otimes u_min", lambda n: [u1] * (n - 1) + [u0]),
    ]:
        print(f"  -- {label} --")
        for n in [3, 5, 9, 15, 21, 31]:
            _, (c2, c3, c4) = eval_exact_rayleigh_all_n(q, [0] * n, make_seq(n), 1.0)
            sc = r1 ** (2 * n)
            c2s, c3s, c4s = c2 / sc, c3 / sc, c4 / sc
            lr = (-c3s - math.sqrt(max(0.0, c3s * c3s - 4.0 * c2s * c4s))) / (2.0 * c4s) if c4s < 0 else math.inf
            print(f"    n={n:2d}: c2={c2s:+.4e}, c3={c3s:+.4e}, c4={c4s:+.4e} | lam_ub={lr:.4e}")


def test_full_m2_schur_tensor_all_n(q):
    """
    CRITICAL TEST #3!!
    Remember on C_7^4 at k = (1, 1, 1, 1) and k = (0, 0, 0, 3):
      - PURE PAIR block might stay PSD OR fail — AND the FULL M_2 block includes the SINGLETON row/col!
    Let's write the EXACT ALL-n tensor-product formula for FULL M_2(k; lam) including the singleton block
    for any nonzero momentum k = (k_1, ..., k_n) != 0^n!!
    Check the singleton-pair coupling vector b(k; lam) for a non-edge-masked tensor vector v_n = a - b:
      - Singleton diagonal: s(k; lam) = lam * r1^n + lam^2 * r1^{2n} * Gtil_hat(k)
          where Gtil_hat(k) = -r1^{-n} * (1 - g)^{c_h(k)} (for k != 0)!
          WAIT A SECOND!! CHECK THAT!!
            Gtil_n(u) = 1 - eta^{otimes n}(u) => for k != 0,
            Gtil_hat(k) = -eta_hat^{otimes n}(k) = -r1^{-n} * (1 - g)^{c_h(k)}!!
          SO THE SINGLETON DIAGONAL AT k != 0 IS EXACTLY:
            s(k; lam) = lam * r1^n * [ 1 - lam * (1 - g)^{c_h(k)} ]!!
      - Singleton-to-pair inner product <e_sing, M_2(k; lam) v_n>_{H_half}:
          = sum_{h in H_half} v_n(h) * [ lam^2 r1^{2n} Gtil_n(2h) * 2 cos(<k, h>) + lam^3 r1^{3n} Gtil_n(2h) W_hat(h, k) ]
          = lam^2 r1^{2n} sum_{h in Z_q^n} v_n(h) Gtil_n(2h) cos(<k, h>)
            + (1/2) lam^3 r1^{3n} sum_{h in Z_q^n} v_n(h) Gtil_n(2h) sum_{c in Z_q^n} e^{i<k, c>} Gtil_n(c - h) Gtil_n(c + h)!!
          EVERY SINGLE TERM IS AGAIN A PURE FINITE SUM (2 + 8 = 10 TERMS!!) OF 1D TENSOR PRODUCTS!!

    Now take the EXACT 2x2 Schur complement on span{e_sing, v_n}:
        M_2x2(lam) = [[ s(k; lam),  b(k; lam) ],
                      [ b(k; lam),  p(k; lam) ]]
    Its determinant s*p - b^2 < 0 IFF FULL M_2(k; lam) IS NOT PSD!!
    Test THIS EXACT 2x2 SCHUR COMPLEMENT across n = 2, 3, 4, 5, 8, 10, 15, 20, 30, 40!!
    """
    _, eta1, r1, th, g = build_Gtil_odd_cycle(q, 1)
    edge_mask = np.array([1.0 if ((2 * h) % q) in (0, 1, q - 1) else 0.0 for h in range(q)], dtype=np.float64)
    h_stop = (q - 1) // 2

    # Build exact 1D singleton-pair vectors for any k1:
    # Deg 2: Gtil(2h) cos(k1 h) = (1 - eta(2h)) * Re(e^{i k1 h}) -> 2 terms (b=0: 1, b=1: -eta(2h))
    # Deg 3: Gtil(2h) sum_c e^{i k1 c} (1 - eta(c-h))(1 - eta(c+h)) -> 8 terms!
    sp_cache = {}
    for k1 in range(q):
        v2 = []
        for b in range(2):
            sgn = -1.0 if b == 1 else 1.0
            vec = np.array([(eta1[(2 * h) % q] if b else 1.0) * np.exp(2j * math.pi * k1 * h / q) for h in range(q)], dtype=np.complex128)
            v2.append((sgn, (r1**2) * vec))
        v3 = []
        for b in range(8):
            sgn = -1.0 if (bin(b).count("1") % 2 == 1) else 1.0
            b0, b1, b2 = (b >> 0) & 1, (b >> 1) & 1, (b >> 2) & 1
            vec = np.zeros(q, dtype=np.complex128)
            for h in range(q):
                f0 = eta1[(2 * h) % q] if b0 else 1.0
                s = 0.0 + 0.0j
                for c in range(q):
                    val = np.exp(2j * math.pi * k1 * c / q)
                    if b1: val *= eta1[(c - h) % q]
                    if b2: val *= eta1[(c + h) % q]
                    s += val
                vec[h] = (r1**3) * f0 * s
            v3.append((sgn, vec))
        sp_cache[k1] = (v2, v3)

    def eval_schur_2x2(k_seq, u_seq, lam):
        n = len(k_seq)
        c_h = sum(1 for x in k_seq if x in (h_stop, q - h_stop))
        s_val = lam * (r1**n) * (1.0 - lam * ((1.0 - g) ** c_h))
        # Pair quadratic form (unnormalized on H_half!)
        w_seq = [edge_mask * u for u in u_seq]
        norm_half = 0.5 * (math.prod(float(np.dot(u, u)) for u in u_seq) - math.prod(float(np.dot(w, w)) for w in w_seq))
        p_rq, _ = eval_exact_rayleigh_all_n(q, k_seq, u_seq, lam)
        p_val = p_rq * norm_half
        # Singleton-pair inner product b_val
        b2 = 0.0 + 0.0j
        for b_idx in range(2):
            sgn = sp_cache[k_seq[0]][0][b_idx][0]
            pa = pb = 1.0 + 0.0j
            for j in range(n):
                vj = sp_cache[k_seq[j]][0][b_idx][1]
                pa *= complex(np.dot(u_seq[j], vj))
                pb *= complex(np.dot(w_seq[j], vj))
            b2 += sgn * (pa - pb)
        b3 = 0.0 + 0.0j
        for b_idx in range(8):
            sgn = sp_cache[k_seq[0]][1][b_idx][0]
            pa = pb = 1.0 + 0.0j
            for j in range(n):
                vj = sp_cache[k_seq[j]][1][b_idx][1]
                pa *= complex(np.dot(u_seq[j], vj))
                pb *= complex(np.dot(w_seq[j], vj))
            b3 += sgn * (pa - pb)
        b_val = (lam**2) * float(b2.real) + 0.5 * (lam**3) * float(b3.real)
        # Schur complement p_val - b_val^2 / s_val (normalized by norm_half * r1^{2n})
        if s_val <= 1e-15:
            return -1e30, p_val / (norm_half * (r1 ** (2 * n))), 1e30
        schur = (p_val - (b_val**2) / s_val) / (norm_half * (r1 ** (2 * n)))
        return schur, p_val / (norm_half * (r1 ** (2 * n))), (b_val**2 / s_val) / (norm_half * (r1 ** (2 * n)))

    # Self-test on C_7^2 k=(0,3)!
    if q == 7:
        # Test random u_seq on n=2, 3, 4, 8, 12, 20 to find MINIMUM lam_max(2x2 Schur) at k=(1,...,1) and k=(0,...,0,3)!
        print(f"\n=== [3] EXACT ALL-n FULL M_2 (2x2 SINGLETON-PAIR SCHUR) PROBE ON C_{q}^n ===")
        ev_basis = [np.eye(q)[0]]
        for h in range(1, (q + 1) // 2):
            eh = np.zeros(q); eh[h] = eh[q - h] = 1.0 / math.sqrt(2.0); ev_basis.append(eh)
        E_mat = np.column_stack(ev_basis)
        rng = np.random.default_rng(2026)

        for tag, k_maker in [
            ("k=(1,1,...,1) [c_3=0]", lambda n: [1] * n),
            ("k=(0,...,0,3) [c_3=1]", lambda n: [0] * (n - 1) + [h_stop]),
            ("k=(3,3,...,3) [c_3=n]", lambda n: [h_stop] * n),
        ]:
            # Optimize 1D even vector u (or pair (u0, u1) for mixed k) at n = 8 to minimize lam_max!
            best_lam8 = 0.999999
            best_us = None
            for _ in range(250):
                a = rng.normal(size=E_mat.shape[1]); a /= np.linalg.norm(a)
                u_a = E_mat @ a
                if tag.startswith("k=(0,"):
                    b = rng.normal(size=E_mat.shape[1]); b /= np.linalg.norm(b)
                    u_b = E_mat @ b
                    u_seq8 = [u_a] * 7 + [u_b]
                else:
                    u_b = u_a
                    u_seq8 = [u_a] * 8
                # Bisect lam_max in [0, 1] at n = 8
                if eval_schur_2x2(k_maker(8), u_seq8, best_lam8)[0] < 0:
                    lo, hi = 0.0, best_lam8
                    for _ in range(22):
                        m = 0.5 * (lo + hi)
                        if eval_schur_2x2(k_maker(8), u_seq8, m)[0] >= 0:
                            lo = m
                        else:
                            hi = m
                    if lo < best_lam8:
                        best_lam8 = lo
                        best_us = (u_a, u_b)
            print(f"  -- {tag}: best n=8 tensor witness gives lam_max <= {best_lam8:.6f} --")
            if best_us is not None:
                u_a, u_b = best_us
                for n in [2, 3, 4, 6, 8, 12, 16, 20, 30, 40]:
                    u_seq = ([u_a] * (n - 1) + [u_b]) if tag.startswith("k=(0,") else ([u_a] * n)
                    k_seq = k_maker(n)
                    lo, hi = 0.0, 1.0
                    for _ in range(26):
                        m = 0.5 * (lo + hi)
                        if eval_schur_2x2(k_seq, u_seq, m)[0] >= 0:
                            lo = m
                        else:
                            hi = m
                    s_at, p_at, b2s_at = eval_schur_2x2(k_seq, u_seq, min(1.0, lo + 1e-4))
                    rate = (lo * (th**n)) ** (1.0 / n) if lo > 0 else 0.0
                    print(
                        f"    n={n:2d}: lam_max <= {lo:.6e} => rate <= {rate:.6f} (th={th:.6f}) | "
                        f"pair={p_at:+.3e}, schur_sub={b2s_at:+.3e}"
                    )


def main():
    check_pure_pair_vs_full_las2(5, [1, 2, 3, 4])
    check_pure_pair_vs_full_las2(7, [1, 2, 3, 4])
    test_perp_1_and_eta_k4_all_n(5)
    test_perp_1_and_eta_k4_all_n(7)
    test_full_m2_schur_tensor_all_n(7)


if __name__ == "__main__":
    main()
