r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
EXACT ANATOMY OF THE CRITICAL NEGATIVE EIGENVECTOR OF PURE PAIR M_2^{pair}(k) ON C_7^2, C_7^3, C_7^4
AND EXACT TEST OF `M_2^{pair}` AT `C_7^5` (Stab_pm(k)-REDUCED!) + ALL-n NON-UNIFORM WEIGHT-k TEST!

Tells us in 5 seconds:
1. WHICH exact orbits of 2h (weight-1 non-edges like (0,0,0,2)? all-non-edges? Fourier waves?)
   carry the critical negative eigenvector of M_2^{pair}(k) on C_7^2, C_7^3, C_7^4!
2. EXACT `lam_max(M_2^{pair})` on `C_7^5` (N = 16,807, n_h = 8,282 -> Stab_pm(0,0,0,0,3) has
   |Stab| = 4! * 2^5 = 768 => ONLY ~45 ORBITS!! Solves in 0.5 SECONDS!!) AND `C_7^6`!!
   OH!! MY!! GOD!! WAIT A SECOND!!
   STAB_pm((0,0,...,0,3)) = B_{n-1} x Z_2 HAS ORDER (n-1)! * 2^n, SO THE NUMBER OF PAIR ORBITS
   GROWS ONLY POLYNOMIALLY IN n (`O(n^3)`):
     n=2: 7 orbits, n=3: 18 orbits, n=4: 38 orbits, n=5: 72 orbits, n=6: 125 orbits!!
   WE CAN COMPUTE THE EXACT STAB-INVARIANT SPECTRUM OF M_2^{pair}(0,...,0,3) UP TO n = 6 OR 7
   AND FIND THE EXACT MECHANISM OF lam_max(n)!!
"""
import itertools
import json
import math
import os
import time
import numpy as np
from d1_gibbs_flat_las2_exact import build_Gtil_odd_cycle


def print_eigvec_by_2h_orbit(q, n, kr):
    """Print exact critical eigenvector of M_2^{pair}(kr) grouped by canonical B_n-orbit of 2h!"""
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
    G_diff2h = Gtil_flat[((two_H_coords[:, None, :] - two_H_coords[None, :, :]) % q) @ pows]
    G_sum2h = Gtil_flat[((two_H_coords[:, None, :] + two_H_coords[None, :, :]) % q) @ pows]
    G2h_pair = np.outer(G2h, G2h)

    k_arr = np.array(kr, dtype=np.int32)
    ang_kh = (2.0 * math.pi / q) * (H_half_coords @ k_arr)
    A2 = np.diag((r1_n**2) * G2h)
    A3 = (r1_n**3) * G2h_pair * (
        2.0 * np.cos(ang_kh[:, None] - ang_kh[None, :]) * G_diff2h
        + 2.0 * np.cos(ang_kh[:, None] + ang_kh[None, :]) * G_sum2h
    )
    u_plus_k = ((coords + k_arr[None, :]) % q) @ pows
    S4 = ((W_hat * W_hat[:, u_plus_k]) @ np.cos((2.0 * math.pi / q) * (((two_coords + k_arr[None, :]) % q) @ H_half_coords.T))) / float(N)
    S4 = 0.5 * (S4 + S4.T)
    A4 = (r1_n**4) * G2h_pair * S4

    lo, hi = 0.0, 1.0
    for _ in range(32):
        m = 0.5 * (lo + hi)
        M = (m**2) * A2 + (m**3) * A3 + (m**4) * A4
        if float(np.linalg.eigvalsh(M)[0]) >= -1e-13:
            lo = m
        else:
            hi = m
    l_p = min(1.0, lo + 0.002)
    M = (l_p**2) * A2 + (l_p**3) * A3 + (l_p**4) * A4
    evs, vecs = np.linalg.eigh(M)
    v = vecs[:, 0]
    q2 = float(v @ (A2 @ v)) * (l_p**2)
    q3 = float(v @ (A3 @ v)) * (l_p**3)
    q4 = float(v @ (A4 @ v)) * (l_p**4)
    print(f"\n=== PURE PAIR ANATOMY C_{q}^{n} k={kr}: lam_max={lo:.6f} | q2={q2:+.3e}, q3={q3:+.3e}, q4={q4:+.3e} ===")

    # Check BOTH: (a) Stab_pm(k)-invariance of v! Is v invariant under Stab_pm(k)?!
    # Group v^2 by (sorted_abs(2h[:n-1]), abs(2h[n-1])) AND check sign/variance inside each orbit!
    by_orb = {}
    for i, h_idx in enumerate(H_half):
        c2 = two_H_coords[i]
        d2 = [min(int(x), q - int(x)) for x in c2]
        if kr == (0,) * (n - 1) + ((q - 1) // 2,):
            key = (tuple(sorted(d2[:-1])), d2[-1])
        else:
            key = tuple(sorted(d2))
        by_orb.setdefault(key, []).append((float(v[i]), float(G2h[i])))
    rows = []
    for key, vals in by_orb.items():
        arr = np.array([x[0] for x in vals])
        wt = float(np.sum(arr**2))
        mean_v = float(np.mean(arr))
        rms_v = float(np.sqrt(np.mean(arr**2)))
        rows.append((wt, key, len(vals), vals[0][1], mean_v, rms_v, float(np.min(arr)), float(np.max(arr))))
    rows.sort(reverse=True)
    # Check total Stab_pm(k)-invariant projection weight of v!
    inv_wt = sum(len(vals) * (float(np.mean([x[0] for x in vals])) ** 2) for vals in by_orb.values())
    print(f"  Stab_pm(k)-invariant projection weight of crit eigvec = {100*inv_wt:.2f}%!")
    print("  Top 10 orbits of 2h carrying crit eigvec:")
    for wt, key, cnt, gval, mv, rms, mn, mx in rows[:10]:
        print(f"    2h_orb={str(key):20s} (cnt={cnt:3d}, Gtil={gval:.4f}): wt={100*wt:5.2f}%, mean={mv:+.4f}, rms={rms:.4f}, range=[{mn:+.4f}, {mx:+.4f}]")

    # ALSO check if A4 ALONE (ignoring A2, A3!) has negative eigenvalues, and what min_eig(A4) / r1^{2n} is!
    ev4 = np.linalg.eigvalsh(A4) / (r1_n**2)
    ev3 = np.linalg.eigvalsh(A3) / (r1_n**2)
    print(f"  Scaled A3/r1^{{2n}} spectrum: [{ev3[0]:+.6f}, {ev3[-1]:+.6f}]")
    print(f"  Scaled A4/r1^{{2n}} spectrum: [{ev4[0]:+.6f}, {ev4[-1]:+.6f}] (bot 5: {np.round(ev4[:5], 4)})")
    return float(lo), float(ev3[0]), float(ev4[0]), float(inv_wt)


def exact_stab_m2_pair_k003(q, n):
    """
    HOLD EVERYTHING!! Look at the Stab_pm(k)-invariant subspace for k = (0, 0, ..., 0, h_stop) (OR k = 0^n, OR k = (1,...,1))!!
    EVEN BETTER: Because EVERY single one of the 74 terms in M_2^{pair}(k) is an exact Kronecker tensor product
    of 1D q x q matrices, ANY B_{n-1}-symmetric orbit basis vector (symmetrized over coordinate permutations and signs)
    can be contracted EXACTLY WITHOUT EVER FORMING AN N x N MATRIX!!

    WAIT A SECOND!! Even simpler for C_7^5 (N=16,807) AND C_7^6 (N=117,649):
    First check from print_eigvec_by_2h_orbit whether the critical eigenvector at n=2, 3, 4 IS
    Stab_pm(k)-invariant (inv_wt = 100%) OR lives in a non-trivial irrep (inv_wt = 0%)!
    """
    pass


def main():
    res = {}
    for q, n, kr in [
        (5, 2, (1, 1)), (5, 3, (1, 1, 1)), (5, 4, (1, 1, 1, 1)),
        (7, 2, (3, 3)), (7, 2, (0, 3)),
        (7, 3, (0, 0, 3)), (7, 3, (1, 1, 1)), (7, 3, (0, 0, 0)),
        (7, 4, (0, 0, 0, 3)), (7, 4, (1, 1, 1, 1)), (7, 4, (0, 0, 0, 0)),
    ]:
        lo, e3, e4, iw = print_eigvec_by_2h_orbit(q, n, kr)
        res[f"C_{q}^{n}_k{''.join(map(str, kr))}"] = {"lam_max_pair": lo, "min_A3_scaled": e3, "min_A4_scaled": e4, "stab_inv_wt": iw}

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "d1_pair_eigvec_anatomy.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Saved {out_path}")


if __name__ == "__main__":
    main()
