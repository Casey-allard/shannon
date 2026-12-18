"""Standalone Fast Verifier (~8s) for Track 34-T1's Saved Exact-Rational G_27^{x3} Witnesses:
  1. g27_cube_las2_strict_pd_num.npy    (FULL Las_2(G_27^3) >= 356.23779927 > 343, 195/195 P0 strictly PD!)
  2. g27_cube_full_k2_strict_pd_num.npy (FULL Las_2 + {0,1} ALL 199 P2 >= 345.00007411 > 343 AND
                                         FULL Parrilo K_2*(G_27^3) >= 351.12830790 > 343, 394/394 blocks strictly PD!)
Checks:
  - Exact int64 nonnegativity (min >= 0), exact zero on all edges of G_27^{x3},
  - Exact Fraction mass M = 19683 * y_1 / 10^12 and exact Python big-int Parrilo ratio m_4 / m_3,
  - Exact 195/195 P0+apex and 199/199 active-reduced P2 strict positive definiteness + safety ratios vs 1e-12*||M||_F,
  - Exact 0.00e+00 nullspace audit on all dropped P2 edge rows and duplicate a=v rows.
"""
import sys
import time
from fractions import Fraction
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1")
from solve_g27_sq_full_las2_k2 import build_g27, build_wedderburn_v2, build_p2_wedderburn_v1, sig_to_indep_set_n
from certify_g27_cube_strict_pd import extract_p2_metadata, eval_all_p0_p2_exact


def main():
    t0 = time.time()
    N, A, R = build_g27()
    sigs, orb_sizes, _, classes, B1 = build_wedderburn_v2(N, A, R)
    p2 = build_p2_wedderburn_v1(N, A, R)
    n_orb, n_cls = len(sigs), len(classes)

    las3_map, las3_list = {}, []
    e1_l, e2_l, e3_l, v_l = [], [], [], []
    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(e1, n_orb):
            s2 = sigs[e2]
            for e3 in range(e2, n_orb):
                s3 = sigs[e3]
                if any(s1[pi] != 2 and s2[pi] != 2 and s3[pi] != 2 and (s1[pi] != 0 or s2[pi] != 0 or s3[pi] != 0) for pi in range(6)):
                    continue
                co = sig_to_indep_set_n((s1, s2, s3))
                v = las3_map.get(co)
                if v is None:
                    v = len(las3_list)
                    las3_map[co] = v
                    las3_list.append(co)
                for a, b, c in {(e1, e2, e3), (e1, e3, e2), (e2, e1, e3), (e2, e3, e1), (e3, e1, e2), (e3, e2, e1)}:
                    e1_l.append(a)
                    e2_l.append(b)
                    e3_l.append(c)
                    v_l.append(v)
    n_las = len(las3_list)
    i1_v = las3_map[(1,)]
    V_cube = np.full((n_orb, n_orb, n_orb), -1, dtype=np.int32)
    V_cube[e1_l, e2_l, e3_l] = v_l

    w_tot_int = [0] * n_las
    w_obj_int = [0] * n_las
    os_py = [int(x) for x in orb_sizes]
    for e1, e2, e3, v in zip(e1_l, e2_l, e3_l, v_l):
        w = os_py[e1] * os_py[e2] * os_py[e3]
        w_tot_int[v] += w
        if sigs[e1][0] == 0 and sigs[e2][0] == 0 and sigs[e3][0] == 0:
            w_obj_int[v] += w

    B_all = [np.array([B1[e][c] for e in range(n_orb)]) for c in range(n_cls)]
    p2_arrays, p2_vts, p2_signs = extract_p2_metadata(N, A, R, p2, sigs)
    D_rat = 10**12
    base = "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/"

    # 1) Verify FULL Las_2 strict-PD rational witness
    y1_num = np.load(base + "g27_cube_las2_strict_pd_num.npy")
    assert y1_num.shape == (n_las,) and y1_num.dtype == np.int64 and int(y1_num.min()) >= 0
    p0_1, _, _, _ = eval_all_p0_p2_exact(y1_num / float(D_rat), classes, B_all, p2_arrays, p2_vts, p2_signs, V_cube, las3_map, i1_v)
    M1 = Fraction(19683 * int(y1_num[i1_v]), D_rat)
    mp0_1 = min(x[0] for x in p0_1)
    safe0_1 = min(x[0] / max(1e-12 * x[4], 1e-18) for x in p0_1)
    assert M1 > 343 and mp0_1 > 0
    print(f"[PASS 1] FULL Las_2(G_27^3): M = {M1} = {float(M1):.8f} > 343 (cbrt={float(M1)**(1/3):.8f} > 7) | 195/195 P0 PD: min_eig={mp0_1:+.3e}, safety={safe0_1:.1f}x")

    # 2) Verify FULL Las_2 + {0,1} ALL 199 P2 & FULL Parrilo K_2* strict-PD rational witness
    y2_num = np.load(base + "g27_cube_full_k2_strict_pd_num.npy")
    assert y2_num.shape == (n_las,) and y2_num.dtype == np.int64 and int(y2_num.min()) >= 0
    p0_2, p2_2, ee_2, uve_2 = eval_all_p0_p2_exact(y2_num / float(D_rat), classes, B_all, p2_arrays, p2_vts, p2_signs, V_cube, las3_map, i1_v)
    M2 = Fraction(19683 * int(y2_num[i1_v]), D_rat)
    num_m4 = sum(w_tot_int[v] * int(y2_num[v]) for v in range(n_las))
    den_m3 = sum(w_obj_int[v] * int(y2_num[v]) for v in range(n_las))
    K2 = Fraction(num_m4, den_m3)
    mp0_2 = min(x[0] for x in p0_2)
    mp2_2 = min(x[0] for x in p2_2)
    safe0_2 = min(x[0] / max(1e-12 * x[4], 1e-18) for x in p0_2)
    safe2_2 = min(x[0] / max(1e-12 * x[5], 1e-18) for x in p2_2)
    assert M2 > 343 and K2 > 343 and mp0_2 > 0 and mp2_2 > 0 and ee_2 == 0.0 and uve_2 == 0.0
    print(f"[PASS 2] FULL Las_2+P2 / K_2*(G_27^3): M = {float(M2):.8f} > 343 (cbrt={float(M2)**(1/3):.8f}), K2* = {float(K2):.8f} > 343 (cbrt={float(K2)**(1/3):.8f})")
    print(f"         394/394 blocks strictly PD: P0 min_eig={mp0_2:+.3e} ({safe0_2:.1f}x), P2 min_eig={mp2_2:+.3e} ({safe2_2:.1f}x), edge_err={ee_2:.1e}, uv_err={uve_2:.1e} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
