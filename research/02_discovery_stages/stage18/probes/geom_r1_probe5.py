import math
import cmath
import itertools
import sys
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage18/probes")
from geom_r1_probe1 import parse_trie7_from_lean, is_indep


def probe_keller_twins_and_d4_anatomy():
    print("=" * 80)
    print("PROBE 5A: KELLER TWIN-PAIRS (diff = +-2 e_j) & ODD-7 SLIT ANATOMY (d=2..5)")
    print("=" * 80)
    with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as f:
        lean_txt = f.read()

    sets = [
        ("C_5^2 I_5", 5, 2, [(t, (2 * t) % 5) for t in range(5)]),
        ("C_7^2 M=10", 7, 2, [((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)]),
        ("C_7^3 M=33", 7, 3, parse_trie7_from_lean(lean_txt, "c7Pow3Trie")),
        ("C_7^4 M=108", 7, 4, parse_trie7_from_lean(lean_txt, "c7Pow4Trie")),
        ("C_7^5 PS-367", 7, 5, parse_trie7_from_lean(lean_txt, "polakSchrijver367Trie")),
    ]

    for name, n, d, S in sets:
        S_set = set(S)
        # Count Keller twin pairs (Hamming weight 1, diff +-2 e_j) and +-3 e_j (slit-separated twins!)
        twins_2 = 0
        twins_3 = 0
        # Also count 1D line occupancies m(L) in {0, 1, 2, 3} across all d * n^(d-1) lines!
        occ_hist = {0: 0, 1: 0, 2: 0, 3: 0}
        for j in range(d):
            lines = {}
            for s in S:
                key = s[:j] + s[j + 1 :]
                lines[key] = lines.get(key, 0) + 1
                # Check +2 and +3 along coord j (directed -> each undirected pair counted once!)
                s2 = list(s); s2[j] = (s2[j] + 2) % n
                if tuple(s2) in S_set:
                    twins_2 += 1
                s3 = list(s); s3[j] = (s3[j] + 3) % n
                if tuple(s3) in S_set:
                    twins_3 += 1
            n_lines = n ** (d - 1)
            occ_hist[0] += n_lines - len(lines)
            for cnt in lines.values():
                occ_hist[cnt] = occ_hist.get(cnt, 0) + 1

        # Kissing-pair Hamming distribution for d <= 4 (only pairs with L_inf == 2)
        kiss_total = 0
        if len(S) <= 400:
            for i in range(len(S)):
                si = S[i]
                for j in range(i + 1, len(S)):
                    sj = S[j]
                    linf = max(min((si[k] - sj[k]) % n, (sj[k] - si[k]) % n) for k in range(d))
                    if linf == 2:
                        kiss_total += 1
        tot_lines = d * (n ** (d - 1))
        print(f"  {name:14s}: M={len(S):3d}, Keller-twins(+-2e_j)={twins_2:4d} ({2*twins_2/len(S):.2f}/pt), "
              f"Slit-twins(+-3e_j)={twins_3:4d} ({2*twins_3/len(S):.2f}/pt), kiss_deg={2*kiss_total/len(S):.2f}")
        print(f"                  1D line occ (0/1/2/3): "
              f"{occ_hist[0]/tot_lines:.3f} / {occ_hist[1]/tot_lines:.3f} / {occ_hist[2]/tot_lines:.3f} / {occ_hist[3]/tot_lines:.3f}")

    # Check d=4 M=108 slice profile across all 4 coordinates!
    S4 = sets[3][3]
    print("\n  [5A-ii] C_7^4 M=108 slice profiles & adjacent-pair sums (vs [16]*7 => all pairs = 32):")
    for j in range(4):
        sc = [sum(1 for s in S4 if s[j] == t) for t in range(7)]
        pairs = [sc[t] + sc[(t + 1) % 7] for t in range(7)]
        print(f"    coord {j}: slices={sc}, adj-pair sums={pairs} (max={max(pairs)}, min={min(pairs)})")


def probe_c7c_chiral_3tensor():
    print("\n" + "=" * 80)
    print("PROBE 5B: C_7^c CHIRAL TRIANGLE 3-TENSOR CALIBRATION (W32.3 CHECK FOR MECHANISM 2)")
    print("=" * 80)
    # Maximal cliques of C_7^c are the 7 triangles T_t = {t, t+2, t+4} (size 3!).
    # Look at the chiral triangle operator (D_phi g)(t) = g(t) + e^{i phi} g(t+2) + e^{2i phi} g(t+4)!
    # Wait: what phase phi makes D_{-phi} o D_{+phi} proportional to L_{C_7^c}^{(1)} (Lovasz operator of C_7^c)?!
    # Check eigenvalues of L_{C_7^c}^{(1)} = I + v_1 A_{C_7^c} (where A_{C_7^c} has diffs +-2, +-3):
    # At Fourier mode k in Z_7: hat{A_{C_7^c}}(k) = 2 cos(4pi k/7) + 2 cos(6pi k/7).
    # Min eigenvalue of A_{C_7^c} is at k = +-1: 2 cos(4pi/7) + 2 cos(6pi/7) = -2 cos(3pi/7) - 2 cos(pi/7) = -2.246980 = -u_2!
    # Check: 1 + (1/u_2) * (-u_2) = 0! And at k=0: 1 + 4/u_2 = 1 + 4*0.445042 = 2.780167 -> 7 / 2.780167 = 2.5178?
    # Wait: theta(C_7^c) = 7 / theta(C_7) = 2.109916 -> 7 / theta(C_7^c) = 3.317667!
    # For C_7^c, the optimal Lovasz operator has DIFFERENT weights on diff +-2 vs diff +-3!
    # Specifically, L_{C_7^c} = I + w_2 A_{+-2} + w_3 A_{+-3} with hat{L}(k) = 1 + 2 w_2 cos(4pi k/7) + 2 w_3 cos(6pi k/7):
    # Zero at k = +-1 AND k = +-2!
    # Solve 1 + 2 w_2 cos(4pi/7) + 2 w_3 cos(6pi/7) = 0 AND 1 + 2 w_2 cos(8pi/7) + 2 w_3 cos(12pi/7) = 0!
    A_sys = np.array([
        [2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)],
        [2 * math.cos(8 * math.pi / 7), 2 * math.cos(12 * math.pi / 7)],
    ])
    w2, w3 = np.linalg.solve(A_sys, np.array([-1.0, -1.0]))
    l0 = 1.0 + 2 * w2 + 2 * w3
    l3 = 1.0 + 2 * w2 * math.cos(12 * math.pi / 7) + 2 * w3 * math.cos(18 * math.pi / 7)
    print(f"  Exact Lovasz operator of C_7^c: w_{'{+-2}'}={w2:.6f}, w_{'{+-3}'}={w3:.6f}, "
          f"lam(0)={l0:.6f} (7/lam0={7/l0:.6f} == theta(C_7^c)!), lam(+-3)={l3:.6f}")

    # Now check chiral triangle operator (D_a g)(t) = a0 g(t) + a1 g(t+2) + a2 g(t+4) killing k=+1 AND k=+2!
    # Symbol: a0 + a1 w^{2k} + a2 w^{4k} = 0 at k=1, 2 (w = e^{2pi i/7})!
    # Factor as (z - w^2)(z - w^4) = z^2 - (w^2 + w^4) z + w^6!
    w = cmath.exp(2j * math.pi / 7.0)
    # Wait: symbol at z = w^{2k} vanishes at k=1 (z=w^2) and k=2 (z=w^4)!
    # Check: a0 = w^6, a1 = -(w^2 + w^4), a2 = 1 -> normalize by a2=1:
    # Multiply by w^{-3}: a0 = w^3, a1 = -(w^{-1} + w) = -2 cos(2pi/7), a2 = w^{-3}!
    # WAIT A SECOND!! CHECK |a0|, |a1|, |a2|!!
    a0 = w**3
    a1 = -2.0 * math.cos(2.0 * math.pi / 7.0)
    a2 = w**(-3)
    for k in range(7):
        sym = a0 + a1 * (w ** (2 * k)) + a2 * (w ** (4 * k))
        if k in (1, 2):
            assert abs(sym) < 1e-14
    print(f"  EXACT CHIRAL TRIANGLE OPERATOR FOR C_7^c: a = (w^3, -2cos(2pi/7), w^-3), "
          f"kills k=+1 AND k=+2 EXACTLY!")
    # Check D_{-}(D_{+})!
    # Symbol of D_+ at k: S(k) = a0 + a1 w^{2k} + a2 w^{4k}.
    # Check |S(k)|^2: vanishes at k=1, 2, NONZERO at k=0, 3, 4, 5, 6!
    # Wait: S(k) * S(-k) vanishes at k = +-1, +-2 (EXACTLY THE LOVASZ KERNEL OF C_7^c!!)!
    # CHECK S(k) * S(-k) vs L_{C_7^c}(k)!!
    s_vals = [a0 + a1 * (w ** (2 * k)) + a2 * (w ** (4 * k)) for k in range(7)]
    prod_vals = [(s_vals[k] * s_vals[(-k) % 7]).real for k in range(7)]
    L_vals = [1.0 + 2 * w2 * math.cos(4 * math.pi * k / 7) + 2 * w3 * math.cos(6 * math.pi * k / 7) for k in range(7)]
    ratio_0 = prod_vals[0] / L_vals[0]
    err_iso = max(abs(prod_vals[k] / ratio_0 - L_vals[k]) for k in range(7))
    print(f"  CHIRAL-LOVASZ FACTORIZATION ON C_7^c: D_- o D_+ = {ratio_0:.6f} * L_{{C_7^c}} (EXACT err = {err_iso:.2e}!!)")

    # Check the cubic constant-wave ratio on C_7^c:
    # (sum (D_+ f)^3) / (sum D_3 f) where D_3 uses (a0^3, a1^3, a2^3)!
    # Wait: for f = const = theta(C_7^c) / 7:
    th_c = 7.0 / l0
    c1 = a0 + a1 + a2
    c3 = a0**3 + a1**3 + a2**3
    # For independent set g = 1_I of size M: sum_t (D_+ g)(t)^3 = c3 * M!
    # For const f = th_c / 7: sum_t (D_+ f)(t)^3 = 7 * (c1 * th_c / 7)^3 = c1^3 * th_c^3 / 49!
    ratio_c7c = (c1**3 * (th_c**2) / 49.0) / c3
    print(f"  C_7^c Chiral-Cubic DC-excess ratio (c1^3 * th_c^2 / 49) / c3 = {ratio_c7c.real:+.6f} (imag={ratio_c7c.imag:.2e})")
    # Check if real symmetrized 3-tensor on C_7^c has ALL NONNEGATIVE entries!
    # Average over +- conjugation of (a0 g0 + a1 g1 + a2 g2)^3 / c3:
    # Wait: a1 = -2 cos(2pi/7) < 0 IS NEGATIVE!! So mixed term a0^2 a1 has a NEGATIVE sign!
    terms = {}
    for (i, ai), (j, aj), (k, ak) in itertools.product(enumerate([a0, a1, a2]), repeat=3):
        key = tuple(sorted((i, j, k)))
        val = ((ai * aj * ak) / c3).real
        terms[key] = terms.get(key, 0.0) + val
    print(f"  C_7^c Real Symmetrized Triangle 3-Tensor weights (note negative signs!):")
    for k, v in sorted(terms.items()):
        print(f"    triple {k}: {v:+.6f}")


if __name__ == "__main__":
    probe_keller_twins_and_d4_anatomy()
    probe_c7c_chiral_3tensor()
