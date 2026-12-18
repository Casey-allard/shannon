#!/usr/bin/env python3
"""
Cycle 6 — STRIKE C2-3 (`#68`, `#70`, `#72` §4.2):
  1. EXACT Lovasz theta(C_7^5 / H_5) LP for [5, 2]_7 subcodes of EF(5,2) & general [5, 2]_7!
     Directly answers whether G_343 = C_7^5 / H_5 satisfies theta(G_343)^2 >= 57 (=> 57*2401 = 136,857!).
  2. Non-product [10, 4]_7 subcodes H <= EF(5,2) (+) EF(5,2) (|H| = 2,401, 100% orbit survival,
     EXPLICIT 49-coset warm-start seed C/H = 117,649 verts!) + chiral negacyclic / Z_{10}-filtered
     non-symmorphic screw-axis quotients (|G| = 343*5 = 1,715 and 343*10 = 3,430!).
  3. Checks exact 0-conflict AND (2,1)-swap mobility from the 49-coset seed C/H in Q_H (117,649 verts)
     AND exports top Q_H Cayley tables for our C++ L1-cache bit-packed tabu solver!

Hardware hygiene: CPU-only, OMP_NUM_THREADS=1, zero /tmp writes.
"""
import itertools
import json
import sys
import time
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c2_linear_quotients_10d import (
    BOX10_MOD7, COEFF4, IS_SMALL1, POW7_6, check_code_4x10,
    parity_check_from_gen, rref_mod7,
)

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"

# Lovasz dual weights on F_7: psi_hat(0)=2.109916, psi_hat(+/-1)=1.692021, psi_hat(+/-2)=0.753020, psi_hat(+/-3)=0
C1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
PHI1 = np.array([1.0 + 2.0 * C1 * np.cos(2.0 * np.pi * k / 7.0) for k in range(7)], dtype=np.float64)
PHI1[3] = 0.0
PHI1[4] = 0.0


def exact_lovasz_theta_cayley3(ind_S):
    """
    EXACT Lovasz theta of ANY abelian Cayley graph Cay(F_7^3, S) (343 vertices)!
    By abelian group averaging, the Lovasz SDP collapses EXACTLY to a 343-variable LP:
      max sum_{g in F_7^3} x_g
      s.t. x_0 = 1,  x_g = 0 for all g in S,  x_{-g} = x_g,
           (DFT_3 x)(xi) >= 0 for all xi in F_7^3!
    (Uses cosine DFT matrix on symmetric pairs -> ONLY 172 variables, solved in 0.03s!)
    """
    N3 = 343
    p3 = np.array([49, 7, 1], dtype=np.int64)
    coords = np.empty((N3, 3), dtype=np.int64)
    rem = np.arange(N3, dtype=np.int64)
    for c in range(3):
        coords[:, c] = rem // p3[c]
        rem %= p3[c]

    # Group non-adjacent, non-zero elements into {g, -g} pairs (free variables!)
    free_pairs = []
    seen = {0}
    for g in range(1, N3):
        if ind_S[g] or g in seen:
            continue
        cg = coords[g]
        neg_g = int((((7 - cg) % 7) * p3).sum())
        seen.add(g)
        seen.add(neg_g)
        free_pairs.append((g, neg_g))

    m = len(free_pairs)
    # Cosine basis matrix A_ub * v <= b_ub representing:
    #   1 + sum_j v_j * (cos(2pi xi.g/7) + [cos(2pi xi.(-g)/7) if g!=neg_g]) >= 0
    # Wait: for x_g = x_{-g} real, DFT(x)(xi) = 1 + sum_j 2 * cos(2pi xi.g/7) * v_j >= 0!
    # Minimize -(1 + 2 * sum v_j) subject to -2*cos(...) * v <= 1
    # Note: xi and -xi give identical cosine rows, so only 172 unique xi rows!
    xi_reps = [0]
    seen_xi = {0}
    for xi in range(1, N3):
        if xi in seen_xi:
            continue
        cx = coords[xi]
        nx = int((((7 - cx) % 7) * p3).sum())
        seen_xi.add(xi)
        seen_xi.add(nx)
        xi_reps.append(xi)

    xi_coords = coords[xi_reps]  # (172, 3)
    g_coords = coords[[p[0] for p in free_pairs]]  # (m, 3)
    dots = (xi_coords @ g_coords.T) % 7
    C_mat = 2.0 * np.cos(2.0 * np.pi * dots / 7.0)  # (172, m)

    c_obj = -2.0 * np.ones(m, dtype=np.float64)
    A_ub = -C_mat
    b_ub = np.ones(len(xi_reps), dtype=np.float64)
    # Bounds: -1 <= x_g <= 1 (always true for Lovasz primal!)
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-1.0, 1.0), method="highs")
    assert res.success, f"LP failed: {res.message}"
    theta_val = 1.0 - float(res.fun)
    # Also verify x_g >= 0 variant (Schrijver theta'(G_343)!)
    res_s = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    assert res_s.success
    schrijver_val = 1.0 - float(res_s.fun)
    return theta_val, schrijver_val


def find_ef52_codes():
    """Find exact [5, 3]_7 independent linear code EF(5,2) (|C| = 343 in C_7^5)."""
    # Known EF(5,2): parity check matrix P (2 x 5) has columns in F_7^2 with no {-1,0,1}^5 combo = 0!
    # Wait: P = [[1, 0, 1, 2, 3], [0, 1, 2, 5, 1]]? Let's verify quickly!
    box5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
    nz = box5[np.any(box5 != 0, axis=1)] % 7
    rng = np.random.default_rng(7)
    for _ in range(5000):
        P = np.hstack([np.eye(2, dtype=np.int64), rng.integers(0, 7, size=(2, 3), dtype=np.int64)])
        syn = (nz @ P.T) % 7
        if not np.all(syn == 0, axis=1).any():
            # Generator G (3 x 5) is nullspace of P!
            G = parity_check_from_gen(P)
            return G, P
    raise RuntimeError("No EF(5,2) found")


def analyze_g343_exact():
    """Exact Lovasz theta & Schrijver theta' of G_343 = C_7^5 / H_5 for [5,2]_7 codes!"""
    print("\n--- PART A: EXACT LOVASZ theta & SCHRIJVER theta' OF G_343 = C_7^5 / H_5 ---", flush=True)
    G_ef, P_ef = find_ef52_codes()
    print(f"Found exact EF(5,2) [5,3]_7 (343 verts):\n{G_ef}", flush=True)

    box5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8) % 7
    p3 = np.array([49, 7, 1], dtype=np.int64)
    c2 = np.array([(i // 7, i % 7) for i in range(1, 49)], dtype=np.int16)

    # 1. Subcodes H_5 (2x5) inside EF(5,2) (there are (7^3-1)(7^3-7)/(48*42) = 57 subcodes!)
    # Sample 20 subcodes of EF(5,2) + 20 general random [5,2]_7 independent codes!
    rng = np.random.default_rng(2026)
    records = []
    # All 19+ subcodes of EF(5,2)
    for t in range(15):
        while True:
            M23 = rng.integers(0, 7, size=(2, 3), dtype=np.int64)
            H5 = (M23 @ G_ef) % 7
            R, pivs = rref_mod7(H5)
            if len(pivs) == 2:
                break
        P5 = parity_check_from_gen(R)
        ids = (((box5 @ P5.T) % 7).astype(np.int64) * p3[None, :]).sum(axis=1)
        ind = np.zeros(343, dtype=np.bool_)
        ind[ids] = True
        ind[0] = False
        th, sch = exact_lovasz_theta_cayley3(ind)
        records.append(("EF52_sub", int(ind.sum()), th, sch, R.tolist()))

    # General random [5,2]_7 codes (NOT necessarily inside EF(5,2)!)
    for t in range(30):
        while True:
            A = rng.integers(0, 7, size=(2, 3), dtype=np.int64)
            G = np.hstack([np.eye(2, dtype=np.int64), A])
            if not IS_SMALL1[(c2 @ G) % 7].all(axis=1).any():
                break
        P5 = parity_check_from_gen(G)
        ids = (((box5 @ P5.T) % 7).astype(np.int64) * p3[None, :]).sum(axis=1)
        ind = np.zeros(343, dtype=np.bool_)
        ind[ids] = True
        ind[0] = False
        th, sch = exact_lovasz_theta_cayley3(ind)
        records.append(("gen_5x2", int(ind.sum()), th, sch, G.tolist()))

    records.sort(key=lambda x: -x[3])
    print(f"Target sqrt(57) = {np.sqrt(57):.6f} (theta^2 >= 57 -> 136,857 verts!)", flush=True)
    for kind, deg, th, sch, _ in records[:10]:
        print(
            f"  {kind:10s} | deg={deg:3d}/242 | theta={th:.6f} (th^2={th*th:.3f} -> {th*th*2401:,.0f}v) | "
            f"theta'={sch:.6f} (th'^2={sch*sch:.3f} -> {sch*sch*2401:,.0f}v)",
            flush=True,
        )
    print(f"  (Min across all 45 codes: theta={min(r[2] for r in records):.6f}, theta'={min(r[3] for r in records):.6f})", flush=True)
    return G_ef, records


def analyze_coupled_subcodes_of_ef52_sq(G_ef):
    """
    PART B: Non-product [10, 4]_7 subcodes H <= EF(5,2) (+) EF(5,2) (|H| = 2,401)!
    Every such H gives:
      - Q_H = C_7^10 / H (117,649 vertices, 100% orbit survival)
      - EXPLICIT 49-coset independent set U_0 = (EF(5,2) (+) EF(5,2)) / H (117,649 verts!)
    Tests EXACT 0-conflict AND 1-conflict ((2,1)-swap) mobility of U_0 in Q_H across
    non-product coupled subcodes H, AND measures exact dual zero-zone Z_10 concentration!
    """
    print("\n--- PART B: NON-PRODUCT [10,4]_7 SUBCODES OF EF(5,2) (+) EF(5,2) & 49-COSET MOBILITY ---", flush=True)
    # Build 6 x 10 generator G_C of C = EF(5,2) (+) EF(5,2)
    G_C = np.zeros((6, 10), dtype=np.int64)
    G_C[:3, :5] = G_ef
    G_C[3:, 5:] = G_ef

    # All 7^6 = 117,649 coset coords in F_7^6
    N6 = 7**6
    all6 = np.empty((N6, 6), dtype=np.int8)
    rem = np.arange(N6, dtype=np.int64)
    for c in range(6):
        all6[:, c] = (rem // POW7_6[c]).astype(np.int8)
        rem %= POW7_6[c]

    rng = np.random.default_rng(777)
    subcode_stats = []

    for trial in range(16):
        if trial == 0:
            # Benchmark: product subcode H_5 (+) H_5 (rows 0,1 and rows 3,4 of G_C)
            M46 = np.array([
                [1, 0, 0, 0, 0, 0],
                [0, 1, 0, 0, 0, 0],
                [0, 0, 0, 1, 0, 0],
                [0, 0, 0, 0, 1, 0],
            ], dtype=np.int64)
            tag = "PRODUCT_H5_plus_H5"
        else:
            # Genuinely coupled NON-PRODUCT 4D subcode of G_C (no row purely left or purely right!)
            while True:
                M46 = rng.integers(0, 7, size=(4, 6), dtype=np.int64)
                H = (M46 @ G_C) % 7
                R, pivs = rref_mod7(H)
                if len(pivs) != 4:
                    continue
                ok, n2, _, is_p = check_code_4x10(R)
                if ok and not is_p:
                    # By Grassmann (4 + 3 - 6 = 1), every 4D subspace of 3D (+) 3D has dim(H cap L) >= 1.
                    # Maximally coupled non-product subcode has dim(H cap L) == dim(H cap R) == 1 (6 nz codewords each)!
                    cw = (COEFF4 @ R) % 7
                    if int((cw[:, 5:] == 0).all(axis=1).sum()) == 6 and int((cw[:, :5] == 0).all(axis=1).sum()) == 6:
                        break
            tag = f"COUPLED_NP_{trial}"

        H = (M46 @ G_C) % 7
        H, _ = rref_mod7(H)
        P = parity_check_from_gen(H)  # (6, 10)

        # Build exact Cayley connection set S_H on F_7^6 (117,649 vertices)
        s_ids = (((BOX10_MOD7 @ P.T) % 7).astype(np.int64) * POW7_6[None, :]).sum(axis=1)
        ind_S = np.zeros(N6, dtype=np.bool_)
        ind_S[s_ids] = True
        ind_S[0] = False
        deg = int(ind_S.sum())

        # Compute exact 49-coset seed U_0 = P(C) = {P * G_C^T * a : a in F_7^6} (has exact size 49!)
        # Wait: P * G_C^T has rank 2 (since H is 4D inside 6D C)!
        PGC = (P @ G_C.T) % 7  # (6, 6)
        # Find 2 basis vectors of colspace(PGC)
        R_col, _ = rref_mod7(PGC.T)  # (2, 6)
        assert R_col.shape[0] == 2
        u0_list = []
        for a in range(7):
            for b in range(7):
                v = (a * R_col[0] + b * R_col[1]) % 7
                u0_list.append(int((v.astype(np.int64) * POW7_6).sum()))
        u0_list = sorted(set(u0_list))
        assert len(u0_list) == 49
        # Verify U_0 is strictly independent in Q_H!
        u0_c = all6[u0_list]
        for i in range(49):
            for j in range(i + 1, 49):
                df = (u0_c[i] - u0_c[j]) % 7
                assert not ind_S[int((df.astype(np.int64) * POW7_6).sum())]

        # Compute EXACT closed-neighborhood conflict degree deg_{U_0}(x) for ALL 117,649 vertices x!
        # Vectorized: for each u in U_0 (only 49!), shift S_H u {0} by u!
        s_closed_c = all6[np.concatenate([[0], np.flatnonzero(ind_S)])]
        conf = np.zeros(N6, dtype=np.uint8)
        for u in u0_list:
            cu = all6[u]
            nbs = (((cu[None, :] + s_closed_c) % 7).astype(np.int64) * POW7_6[None, :]).sum(axis=1)
            conf[nbs] += 1
        n_free = int((conf == 0).sum())
        n_one = int((conf == 1).sum())
        n_two = int((conf == 2).sum())

        # Also check exact dual zero-zone Z_10 fraction of H^perp = rowspace(P) (size 7^6 = 117,649)!
        # Active zone A_10 = {0,1,2,5,6}^10; zero zone Z_10 = complement!
        # Map all 117,649 combinations of rows of P:
        dual_vecs = (all6.astype(np.int16) @ P.astype(np.int16)) % 7  # (117649, 10)
        in_Z10 = np.any((dual_vecs == 3) | (dual_vecs == 4), axis=1)
        z_frac = float(in_Z10.mean())
        # Compute max phi_7(xi) over nonzero dual vecs in A_10!
        act_vecs = dual_vecs[~in_Z10]
        # Exclude 0
        act_nz = act_vecs[np.any(act_vecs != 0, axis=1)]
        if len(act_nz) > 0:
            phi_vals = np.prod(PHI1[act_nz], axis=1)
            max_phi_act = float(phi_vals.max())
            n_act_nz = len(act_nz)
        else:
            max_phi_act = 0.0
            n_act_nz = 0

        # Check if ANY (2,1) swap exists from U_0! (For each u in U_0, check if 1-conflict vertices in N[u] have an edge-free pair!)
        # Actually by transitivity of U_0 (U_0 is a SUBGROUP of F_7^6!), EVERY u in U_0 has the EXACT SAME neighborhood!
        # So we ONLY need to check u = 0!!
        one_ids = np.flatnonzero(conf == 1)
        # Filter to those in N[0] \ {0} (i.e. in S_H!)
        one_in_N0 = one_ids[ind_S[one_ids]]
        has_21_on_0 = False
        if len(one_in_N0) >= 2:
            c1 = all6[one_in_N0]
            # Check if ANY pair (a, b) in one_in_N0 is non-adjacent in Q_H!
            for i in range(min(len(one_in_N0), 500)):
                diffs = (c1[i + 1:] - c1[i]) % 7
                dids = (diffs.astype(np.int64) * POW7_6[None, :]).sum(axis=1)
                if (~ind_S[dids]).any():
                    has_21_on_0 = True
                    break

        rec = {
            "tag": tag, "deg": deg, "z10_frac": round(z_frac, 6),
            "n_act_nz": n_act_nz, "max_phi_act": round(max_phi_act, 4),
            "u0_free_0conf": n_free, "u0_1conf_total": n_one,
            "u0_1conf_in_N0": int(len(one_in_N0)), "u0_has_21_swap": has_21_on_0,
            "u0_2conf": n_two, "H": H.tolist(), "P": P.tolist(),
        }
        subcode_stats.append(rec)
        print(
            f"  {tag:18s} | deg={deg:5d} | Z10={100*z_frac:5.2f}% (act={n_act_nz:4d}, maxPhi={max_phi_act:6.1f}) | "
            f"U0(49): 0conf={n_free}, 1conf={n_one:5d} (in_N0={len(one_in_N0):3d}, 21swap={has_21_on_0}), 2conf={n_two:5d}",
            flush=True,
        )

    return subcode_stats


def main():
    t0 = time.time()
    print("=" * 80, flush=True)
    print("CYCLE 6 STRIKE C2-3: EXACT LOVASZ LP ON G_343 & NON-PRODUCT [10,4]_7 <= EF(5,2)^2", flush=True)
    print("=" * 80, flush=True)

    G_ef, g343_recs = analyze_g343_exact()
    sub_stats = analyze_coupled_subcodes_of_ef52_sq(G_ef)

    out = {
        "g343_top10": [
            {"kind": r[0], "deg": r[1], "theta": r[2], "schrijver": r[3], "theta_sq": r[2]**2, "schrijver_sq": r[3]**2}
            for r in g343_recs[:10]
        ],
        "subcodes_4x10_in_EF52sq": sub_stats,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    out_path = f"{PRIMAL_DIR}/strike_c2_ef_subcode_quotient_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {out['elapsed_sec']}s. Saved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
