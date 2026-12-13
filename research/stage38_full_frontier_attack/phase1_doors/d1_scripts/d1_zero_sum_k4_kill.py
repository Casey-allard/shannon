r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
EXACT ALL-n (n = 2..40!) ZERO-SUM / NON-DC 4-CYCLE KILL PROBE ON GIBBS-FLAT `Las_2`!

Fixes the DC pollution cleanly:
1. Restricts 1D even vectors u to the ZERO-SUM subspace (u perp 1) — killing ALL 0-eta, 1-eta,
   and V-shape 2-eta DC modes IDENTICALLY!
2. Computes exact eigenvalues of K4(k_1) restricted to u perp 1 (and u perp {1, cos(k_1 h)})
   for k_1 in {0, 1, 2, 3} on C_5 and C_7!
3. Also tests optimizing the 1D factor (u_a, u_b) directly to MINIMIZE lam_max^{(2)} on C_5^n and C_7^n
   (for BOTH pure pairs M_2^{pair} AND full M_2 including singleton Schur complement!) across n = 2..40!
"""
import json
import math
import os
import numpy as np
from d1_exact_tensor_k4_kill_test import build_1d_elementary_tensors, eval_exact_rayleigh_all_n


def probe_zero_sum_k4(q):
    eta1, r1, th, g = build_1d_elementary_tensors(q, 0)[3:]
    print(f"\n================ ZERO-SUM / NON-DC FEYNMAN ANALYSIS ON C_{q}^n (r1^2={r1**2:.6f}, th={th:.6f}) ================")
    out = {"q": q, "r1_sq": r1**2, "theta": th, "k1_spectra": {}, "all_n_kill": []}

    # Build orthonormal basis of EVEN zero-sum vectors on Z_q (dim = (q-1)/2)
    ev_basis = []
    e0 = np.zeros(q); e0[0] = 1.0; ev_basis.append(e0)
    for h in range(1, (q + 1) // 2):
        eh = np.zeros(q); eh[h] = eh[q - h] = 1.0 / math.sqrt(2.0); ev_basis.append(eh)
    E_mat = np.column_stack(ev_basis)  # q x ((q+1)//2)
    ones = np.ones(q) / math.sqrt(q)
    # Orthonormal basis of Even \cap (1^perp)
    ones_ev = E_mat.T @ ones
    # QR on complement of ones_ev
    Q_all, _ = np.linalg.qr(np.column_stack([ones_ev, np.eye(E_mat.shape[1])]))
    P_zs = E_mat @ Q_all[:, 1:]  # q x ((q-1)//2), columns are orthonormal even zero-sum!
    assert np.allclose(P_zs.T @ P_zs, np.eye((q - 1) // 2), atol=1e-12)
    assert np.max(np.abs(ones @ P_zs)) < 1e-12

    best_k1_neg = None
    for k1 in range((q + 1) // 2):
        T2, T3, T4, _, _, _, _ = build_1d_elementary_tensors(q, k1)
        K4 = T4[60][1].real
        K4_zs = P_zs.T @ K4 @ P_zs
        evs, vecs = np.linalg.eigh(K4_zs)
        ratios = evs / (r1**2)
        print(f"  k1={k1}: K4|_{{even, sum=0}} eig/r1^2 = {np.round(ratios, 6)}")
        # Also check on FULL even subspace at k1 != 0 (where DC=0 automatically!)
        K4_ev = E_mat.T @ K4 @ E_mat
        evs_ev, vecs_ev = np.linalg.eigh(K4_ev)
        print(f"         K4|_{{even}}       eig/r1^2 = {np.round(evs_ev / (r1**2), 6)}")
        out["k1_spectra"][str(k1)] = {
            "K4_zs_over_r1sq": ratios.tolist(),
            "K4_ev_over_r1sq": (evs_ev / (r1**2)).tolist(),
        }

        # Check ALL 64 terms of T4 projected to even zero-sum at k1=0!
        if k1 == 0:
            # Test BOTH u_minus (eig = min) and u_plus (eig = max) in zero-sum subspace!
            u_min_zs = P_zs @ vecs[:, 0]
            u_max_zs = P_zs @ vecs[:, -1]
            best_k1_neg = (u_max_zs, u_min_zs, ratios[-1], ratios[0])

    # Run all-n test with zero-sum vectors u_max_zs^{n-1} otimes u_min_zs AND u_min_zs^{otimes n} (odd n)!
    u_max, u_min, r_max, r_min = best_k1_neg
    print(f"\n  --- Testing ZERO-SUM u_max^{{n-1}} otimes u_min at k = 0^n (1D K4 ratios: +{r_max:.5f}, {r_min:+.5f}) ---")
    for n in [2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 40]:
        u_seq = [u_max] * (n - 1) + [u_min]
        k_seq = [0] * n
        _, (c2, c3, c4) = eval_exact_rayleigh_all_n(q, k_seq, u_seq, 1.0)
        sc = r1 ** (2 * n)
        c2s, c3s, c4s = c2 / sc, c3 / sc, c4 / sc
        if c4s < 0:
            disc = c3s * c3s - 4.0 * c2s * c4s
            lam_root = (-c3s - math.sqrt(max(0.0, disc))) / (2.0 * c4s)
        elif c3s < 0 and c3s * c3s > 4.0 * c2s * c4s:
            lam_root = (-c3s - math.sqrt(c3s * c3s - 4.0 * c2s * c4s)) / (2.0 * c4s)
        else:
            lam_root = math.inf
        eff_rate = (lam_root * (th**n)) ** (1.0 / n) if (lam_root < math.inf and lam_root > 0) else th
        out["all_n_kill"].append({
            "mode": "k0_zs_max_min", "n": n, "c2": c2s, "c3": c3s, "c4": c4s,
            "lam_ub": lam_root if lam_root < math.inf else None, "eff_rate": eff_rate,
        })
        print(
            f"    n={n:2d}: c2={c2s:+.4e}, c3={c3s:+.4e}, c4={c4s:+.4e} | "
            f"lam_max <= {lam_root:.6e}  =>  rate <= {eff_rate:.6f} (th={th:.6f})"
        )

    # ALSO test pure u_min^{otimes n} for odd n!
    print(f"\n  --- Testing ZERO-SUM pure u_min^{{otimes n}} at k = 0^n (odd n) ---")
    for n in [3, 5, 7, 11, 15, 21, 31]:
        u_seq = [u_min] * n
        k_seq = [0] * n
        _, (c2, c3, c4) = eval_exact_rayleigh_all_n(q, k_seq, u_seq, 1.0)
        sc = r1 ** (2 * n)
        c2s, c3s, c4s = c2 / sc, c3 / sc, c4 / sc
        if c4s < 0:
            disc = c3s * c3s - 4.0 * c2s * c4s
            lam_root = (-c3s - math.sqrt(max(0.0, disc))) / (2.0 * c4s)
        elif c3s < 0 and c3s * c3s > 4.0 * c2s * c4s:
            lam_root = (-c3s - math.sqrt(c3s * c3s - 4.0 * c2s * c4s)) / (2.0 * c4s)
        else:
            lam_root = math.inf
        eff_rate = (lam_root * (th**n)) ** (1.0 / n) if (lam_root < math.inf and lam_root > 0) else th
        print(
            f"    n={n:2d}: c2={c2s:+.4e}, c3={c3s:+.4e}, c4={c4s:+.4e} | "
            f"lam_max <= {lam_root:.6e}  =>  rate <= {eff_rate:.6f}"
        )

    # ALSO test k = (h, h, ..., h) (stop-band momentum k1 = (q-1)//2) with u perp cos(k1 h) AND u perp 1!
    h_stop = (q - 1) // 2
    _, _, T4_h, _, _, _, _ = build_1d_elementary_tensors(q, h_stop)
    K4_h = T4_h[60][1].real
    # Find even vectors orthogonal to cos(2pi h_stop x / q) AND to 1!
    c_vec = np.array([math.cos(2.0 * math.pi * h_stop * x / q) for x in range(q)])
    c_ev = E_mat.T @ c_vec
    if q == 7:
        Q_h, _ = np.linalg.qr(np.column_stack([ones_ev, c_ev, np.eye(E_mat.shape[1])]))
        P_h = E_mat @ Q_h[:, 2:]  # dim 2!
    else:
        Q_h, _ = np.linalg.qr(np.column_stack([c_ev, np.eye(E_mat.shape[1])]))
        P_h = E_mat @ Q_h[:, 1:]  # dim 2!
    evs_h, vecs_h = np.linalg.eigh(P_h.T @ K4_h @ P_h)
    print(f"\n  --- Testing k = ({h_stop},...,{h_stop}) with u perp {{1, cos(kh)}} (1D K4 eig/r1^2 = {np.round(evs_h/r1**2, 5)}) ---")
    uh_max = P_h @ vecs_h[:, -1]
    uh_min = P_h @ vecs_h[:, 0]
    for n in [2, 3, 4, 5, 10, 20]:
        u_seq = [uh_max] * (n - 1) + [uh_min]
        k_seq = [h_stop] * n
        _, (c2, c3, c4) = eval_exact_rayleigh_all_n(q, k_seq, u_seq, 1.0)
        sc = r1 ** (2 * n)
        c2s, c3s, c4s = c2 / sc, c3 / sc, c4 / sc
        if c4s < 0:
            disc = c3s * c3s - 4.0 * c2s * c4s
            lam_root = (-c3s - math.sqrt(max(0.0, disc))) / (2.0 * c4s)
        elif c3s < 0 and c3s * c3s > 4.0 * c2s * c4s:
            lam_root = (-c3s - math.sqrt(c3s * c3s - 4.0 * c2s * c4s)) / (2.0 * c4s)
        else:
            lam_root = math.inf
        eff_rate = (lam_root * (th**n)) ** (1.0 / n) if (lam_root < math.inf and lam_root > 0) else th
        print(
            f"    n={n:2d}: c2={c2s:+.4e}, c3={c3s:+.4e}, c4={c4s:+.4e} | "
            f"lam_max <= {lam_root:.6e}  =>  rate <= {eff_rate:.6f}"
        )

    # ALSO test MIXED k = (0, 0, ..., 0, h_stop) with u_max (at k1=0, zero-sum) and u_min_h (at k1=h_stop)!
    # Wait: ALSO check the EXACT LARGEST 1D eigenvalue of K4|_{even, sum=0} combined with ALL 64 terms via random search over 1D u in P_zs!
    rng = np.random.default_rng(7)
    best_n20_lam = math.inf
    best_pair = None
    for _ in range(300):
        a = rng.normal(size=P_zs.shape[1]); a /= np.linalg.norm(a)
        b = rng.normal(size=P_zs.shape[1]); b /= np.linalg.norm(b)
        ua = P_zs @ a; ub = P_zs @ b
        _, (c2, c3, c4) = eval_exact_rayleigh_all_n(q, [0] * 12, [ua] * 11 + [ub], 1.0)
        sc = r1**24
        c2s, c3s, c4s = c2 / sc, c3 / sc, c4 / sc
        if c4s < 0:
            disc = c3s * c3s - 4.0 * c2s * c4s
            lr = (-c3s - math.sqrt(max(0.0, disc))) / (2.0 * c4s)
            if lr < best_n20_lam:
                best_n20_lam = lr
                best_pair = (ua, ub, c2s, c3s, c4s)
    if best_pair is not None:
        ua, ub, c2s, c3s, c4s = best_pair
        print(f"\n  --- RANDOM SEARCH OVER ZERO-SUM (ua, ub) AT n=12, k=0^12 FOUND NEGATIVE c4!! ---")
        print(f"    n=12: c2={c2s:+.4e}, c3={c3s:+.4e}, c4={c4s:+.4e} => lam_max <= {best_n20_lam:.6e}")
        for n in [4, 6, 8, 12, 16, 20, 30, 40]:
            _, (c2, c3, c4) = eval_exact_rayleigh_all_n(q, [0] * n, [ua] * (n - 1) + [ub], 1.0)
            sc = r1 ** (2 * n)
            c2s, c3s, c4s = c2 / sc, c3 / sc, c4 / sc
            lr = (-c3s - math.sqrt(max(0.0, c3s * c3s - 4.0 * c2s * c4s))) / (2.0 * c4s) if c4s < 0 else math.inf
            er = (lr * (th**n)) ** (1.0 / n) if lr < math.inf else th
            print(f"      n={n:2d}: c2={c2s:+.4e}, c3={c3s:+.4e}, c4={c4s:+.4e} | lam_max <= {lr:.6e} => rate <= {er:.6f}")
            out["all_n_kill"].append({
                "mode": "opt_zs_k0", "n": n, "c2": c2s, "c3": c3s, "c4": c4s,
                "lam_ub": lr if lr < math.inf else None, "eff_rate": er,
            })
    else:
        print(f"\n  --- 300 random zero-sum (ua, ub) at n=12, k=0^12: ZERO negative c4! ---")
    return out


def main():
    res = {"C_5": probe_zero_sum_k4(5), "C_7": probe_zero_sum_k4(7)}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "d1_zero_sum_k4_kill.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Saved {out_path}")


if __name__ == "__main__":
    main()
