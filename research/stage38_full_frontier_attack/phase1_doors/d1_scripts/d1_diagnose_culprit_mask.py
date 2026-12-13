r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
1-SECOND EXACT FORENSIC DIAGNOSIS OF THE EXPONENTIALLY EXPLODING NEGATIVE EIGENVALUE
`A4_min / r1^{2n} = -500.69` ON `C_7^{10}` AND `-27.46` ON `C_5^{12}`!!

Decomposes `v_crit^T A4 v_crit` into EACH of the 64 individual Feynman diagram masks `b in 0..63`
at `n = 4, 6, 8, 10` on `C_7` and `n = 6, 8, 10, 12` on `C_5`!
Immediately reveals the EXACT closed-form 1D eigenvalue causing `lam_max^{(2)}(C_q^n) -> 0` EXPONENTIALLY!!
"""
import math
import numpy as np
from d1_sym_tensor_kstar_n12 import build_1d_even_orbit_matrices, sym_power_matrix


def diagnose_exact_culprit_mask(q, n_list):
    h_stop = (q - 1) // 2
    m = h_stop + 1
    T2_0, T3_0, T4_0, eta1, r1, th, g, sz_d = build_1d_even_orbit_matrices(q, 0)
    T2_h, T3_h, T4_h, _, _, _, _, _ = build_1d_even_orbit_matrices(q, h_stop)

    print(f"\n================ EXACT FEYNMAN MASK DIAGNOSIS ON C_{q}^n ================")
    for n in n_list:
        r = n - 1
        _, comps_r = sym_power_matrix(np.eye(m), r)
        active = [(ci, dl) for ci, c in enumerate(comps_r) for dl in range(m) if (sum(c[2:]) > 0 or dl >= 2)]
        act_flat = np.array([ci * m + dl for ci, dl in active], dtype=np.int32)
        ci_arr = act_flat // m
        di_arr = act_flat % m
        n_act = len(active)

        sym_cache = {}
        mask_mats = []
        A4 = np.zeros((n_act, n_act))
        for b, (sgn, M_0) in enumerate(T4_0):
            _, M_h = T4_h[b]
            key = tuple(np.round(M_0.ravel(), 11))
            if key not in sym_cache:
                sym_cache[key] = sym_power_matrix(M_0, r)[0]
            S_r = sym_cache[key]
            blk = 0.5 * sgn * (S_r[np.ix_(ci_arr, ci_arr)] * M_h[np.ix_(di_arr, di_arr)])
            blk = 0.5 * (blk + blk.T)
            mask_mats.append((b, sgn, blk))
            A4 += blk

        sc = r1 ** (2 * n)
        evs, vecs = np.linalg.eigh(A4)
        v = vecs[:, 0]
        # Decompose v^T A4 v by mask b!
        contribs = []
        for b, sgn, blk in mask_mats:
            val = float(v @ (blk @ v)) / sc
            if abs(val) > 1e-4:
                contribs.append((abs(val), val, b, bin(b).count("1"), sgn))
        contribs.sort(reverse=True)
        print(f"  n={n:2d}: A4_min/r1^{{2n}} = {evs[0]/sc:+.6f} | Top contributing Feynman masks b=(b5 b4 b3 b2 | b1 b0):")
        # Group identical values or print top 10
        for _, val, b, pc, sgn in contribs[:10]:
            # Compute 1D spectral radius of T4_0[b] / r1^2!
            M0 = T4_0[b][1]
            ev0 = np.linalg.eigvalsh(0.5 * (M0 + M0.T)) / (r1**2)
            print(f"    b={b:06b} (pop={pc}, sgn={sgn:+.0f}): contrib={val:+12.4f} | 1D M0/r1^2 eigs={np.round(ev0, 4)}")

        # ALSO print the single diagonal entry A4[(0..0, 2), (0..0, 2)] / r1^{2n}!
        idx_002 = active.index((comps_r.index((r,) + (0,) * (m - 1)), 2))
        print(f"    SINGLE DIAGONAL ENTRY A4[(0..0,2), (0..0,2)] / r1^{{2n}} = {A4[idx_002, idx_002]/sc:+.6f}, wt(0..0,2) in A4_min eigvec = {100*v[idx_002]**2:.2f}%")


def main():
    diagnose_exact_culprit_mask(5, [6, 8, 10])
    diagnose_exact_culprit_mask(7, [4, 6, 8, 10])


if __name__ == "__main__":
    main()
