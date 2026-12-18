#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Option 2 Moonshot Probe (1-Second Clarabel SDP!):
Exact Tensorizing 4-Body Bipartite-PSD Capacity Bound Phi_{4PSD}(C_q)!

THEOREM (5-Line Tensorizing 4-Body Bipartite-PSD Upper Bound on Theta(C_q)):
Let S_valid subset Z_q^3 be ANY 1-coordinate support whose n-fold tensor product forces
x_1 = x_2 = x_3 = x_4 for every (x_1, x_2, x_3, x_4) in I^4 of any independent set I in C_q^{boxtimes n}:
  - Support A (Star, |S| = 27): u_1, u_2, u_3 in {-1, 0, +1}
  - Support B (Matching-59, |S| = 59 on C_7; 27 on C_5):
      {u_1 in {-1,0,1} AND u_2 - u_3 in {-1,0,1}} \ {(0, u, u) : dist(u, 0) >= 2}!
    Proof for Support B: u_{1,j} in {-1,0,1} for all j => x_1 = x_4;
      u_{2,j} - u_{3,j} in {-1,0,1} for all j => x_2 = x_3;
      hence (u_{1,j}, u_{2,j}, u_{3,j}) = (0, x_{2,j} - x_{1,j}, x_{2,j} - x_{1,j}) for all j;
      if x_2 != x_1 then at some j*, dist(x_{2,j*} - x_{1,j*}, 0) >= 2, where W = 0!
      Hence ONLY x_1 = x_2 = x_3 = x_4 survives!
For ANY real W supported on S_valid with W(0, 0, 0) = 1:
  |I| = sum_{x_1..x_4 in I} W^{otimes n}(x_1 - x_4, x_2 - x_4, x_3 - x_4)
      = q^{-3n} sum_{q_vec in Z_q^n} F_{q_vec}^dagger B_{q_vec}^{otimes n} F_{q_vec},
where B_q(xi_1, eta_1) := hat{W}_sym(xi_1, q - xi_1, -eta_1, eta_1 - q) is the 7x7 Hermitian
momentum-q Fourier slice of the S_4-symmetrized 4-variable Fourier transform hat{W}_sym!
If B_q >> 0 (Hermitian PSD) for ALL q in Z_q AND B_0 - c * e_0 e_0^T >> 0 (c > 0):
  By Kronecker PSD monotonicity (B_q^{otimes n} >> 0, B_0^{otimes n} >> c^n e_0^{otimes n} (e_0^{otimes n})^T):
    |I| >= q^{-3n} * c^n * |I|^4  ==>  Theta(C_q) <= (q^3 / c)^{1/3} !!
Wait: CHECK THE POWER OF q!!
  sum_{x_1..x_4 in I} W(x_1-x_4, x_2-x_4, x_3-x_4)
    = q^{-3n} sum_{xi_1, xi_2, xi_3} hat{W}(xi_1, xi_2, xi_3) I(xi_1) I(xi_2) I(xi_3) I(-xi_1-xi_2-xi_3)
  At xi_1 = xi_2 = xi_3 = 0: q^{-3n} * c^n * |I|^4  =>  |I|^3 <= (q^3 / c)^n  =>  Theta(C_q) <= (q^3 / c)^{1/3} !!
  Check for W = K^{otimes 3} (where hat{W}(0,0,0) = Z_1^3): (q^3 / Z_1^3)^{1/3} = q / Z_1 = vartheta(C_q)! EXACT!

ALSO TEST Support C (Quiet-4Body SDP at a = 9/16 & a = a_*):
  Can we add ANY valid quietness term (1 - L_a(y)) >= 0 into a tensorizing 4-body PSD bound?!
  First test pure Support A (Star-27) and Support B (Matching-59) on BOTH C_5 AND C_7!

Asymptotic Litmus Test:
If this exact Clarabel SDP achieves (7^3 / c)^{1/3} < 3.317667207395 on C_7 (while staying >= sqrt(5) on C_5),
it IMMEDIATELY proves unconditional asymptotic Theta(C_7) < vartheta(C_7) across ALL n -> infinity!

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import permutations, product
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt2_4body_psd_out.json")


def build_valid_support(q: int, mode: str) -> list[tuple[int, int, int]]:
    def is_adj_or_eq(x):
        d = min(x % q, q - (x % q))
        return d <= 1

    pts = []
    for u1, u2, u3 in product(range(q), repeat=3):
        if mode == "star":
            if is_adj_or_eq(u1) and is_adj_or_eq(u2) and is_adj_or_eq(u3):
                pts.append((u1, u2, u3))
        elif mode == "matching":
            # u1 in {-1,0,1} AND (u2 - u3) in {-1,0,1}, minus {(0, u, u) : dist(u, 0) >= 2}!
            if is_adj_or_eq(u1) and is_adj_or_eq(u2 - u3):
                if u1 == 0 and u2 == u3 and not is_adj_or_eq(u2):
                    continue
                pts.append((u1, u2, u3))
        elif mode == "matching_sym_check":
            # WAIT: what if u1 in {-1,0,1} AND u2 in {-1,0,1} AND u3 - u2 in {-1,0,1}? Subset of star+matching.
            # What about ALL (u1, u2, u3) where (x_1 - x_4) in {-1,0,1}, (x_2 - x_3) in {-1,0,1}, AND
            # if u_1 == 0, ALSO forbid (0, u2, u3) where u2, u3 are BOTH non-edges? No, x_2 = x_3 already forces u_2 == u_3!
            # Wait: what about u_1 in {-1,0,1} AND u_2 - u_3 in {-1,0,1} with u_2 = u_3 forbidden only on non-edges?
            # That IS "matching"! Can ANY larger set work?
            # Wait: what if we use a DIFFERENT constraint: W(u1, u2, u3) can be nonzero on {(0, u, u) : non-edge}
            # IF W(0, u, u) == 0 is relaxed to W(0, u, u) <= 0? NO, (-)*(-) = (+) in tensor product!
            pass
    return pts


def solve_4body_psd_sdp(q: int, mode: str, real_only_W: bool = True, symmetrize_mode: str = "S4"):
    supp = build_valid_support(q, mode)
    idx_0 = supp.index((0, 0, 0))
    n_var = len(supp)

    # Precompute the linear map from w_vec (len n_var) to the q x q Hermitian momentum-slice matrices B_m (m = 0..q-1)!
    # Recall:
    #   hat{W}(xi1, xi2, xi3) = sum_{(u1,u2,u3) in supp} w[idx] * exp(-2*pi*i*(xi1*u1 + xi2*u2 + xi3*u3)/q)
    #   For a 4-tuple (xi1, xi2, xi3, xi4) with sum == 0 mod q, the S_4-symmetrized value is:
    #     hat{W}_sym(xi1, xi2, xi3, xi4) = (1/24) sum_{perm of 4} hat{W}(p0, p1, p2)
    #   And B_m[xi1, eta1] = hat{W}_sym(xi1, (m - xi1)%q, (-eta1)%q, (eta1 - m)%q)!!
    #   WAIT A SECOND!! Check whether we ALSO get a valid bound if we ONLY symmetrize over the 4 pairs
    #   (xi1, xi2) <-> (xi2, xi1), (eta1, eta2) <-> (eta2, eta1), AND (xi1, xi2) <-> (-eta1, -eta2) (which is
    #   the subgroup of size 8 making B_m Hermitian!!)!
    #   Notice: in sum_{xi1+xi2+xi3+xi4=0} hat{W}(xi1,xi2,xi3) I(xi1) I(xi2) I(xi3) I(xi4), the product
    #   I(xi1)I(xi2)I(xi3)I(xi4) IS S_4-invariant, so ANY S_4-reweighting of hat{W} gives the EXACT SAME SUM!
    #   Even better: let alpha_p (sum alpha_p = 1) be fixed = 1/24 (S_4 symmetric)!
    #   Wait: is B_m REAL SYMMETRIC if W(-u1, -u2, -u3) = W(u1, u2, u3)?
    #   Check! If W(-u) = W(u), then hat{W}(xi) is REAL, and hat{W}_sym(-xi) = hat{W}_sym(xi),
    #   so B_m[xi1, eta1] = hat{W}_sym(xi1, m-xi1, -eta1, eta1-m)
    #                     = hat{W}_sym(-eta1, eta1-m, xi1, m-xi1)  (by S_4!)
    #                     = hat{W}_sym(eta1, m-eta1, -xi1, xi1-m)  (by negation symmetry!)
    #                     = B_m[eta1, xi1]  (REAL SYMMETRIC!!)
    #   CHECK THAT!! When W(-u) = W(u), EVERY B_m is REAL SYMMETRIC (zero complex SDP needed!!)!
    #   Let's also test WITHOUT W(-u) = W(u) (full complex Hermitian B_m) just in case chiral W beats symmetric W!

    omega = np.exp(-2j * np.pi / q)
    # Precompute hat{W}_sym tensor M_B[m, xi1, eta1, k] (complex128) for k = 0..n_var-1!
    perms4 = list(permutations(range(4)))
    M_B = np.zeros((q, q, q, n_var), dtype=np.complex128)
    for k, (u1, u2, u3) in enumerate(supp):
        for m in range(q):
            for xi1 in range(q):
                xi2 = (m - xi1) % q
                for eta1 in range(q):
                    xi3 = (-eta1) % q
                    xi4 = (eta1 - m) % q
                    tup = (xi1, xi2, xi3, xi4)
                    val = 0j
                    for p in perms4:
                        ph = (tup[p[0]] * u1 + tup[p[1]] * u2 + tup[p[2]] * u3) % q
                        val += omega ** ph
                    M_B[m, xi1, eta1, k] = val / 24.0

    # Verify M_B[m, :, :, k] is Hermitian for every m, k!
    for m in range(q):
        for k in range(n_var):
            mat = M_B[m, :, :, k]
            assert np.max(np.abs(mat - mat.conj().T)) < 1e-12, f"Not Hermitian at m={m}, k={k}!"

    # Also test BOTH real-symmetric W(-u) = W(u) (real symmetric q x q B_m!) and general complex Hermitian B_m!
    w = cp.Variable(n_var)
    c = cp.Variable()
    constraints = [w[idx_0] == 1.0]

    # Enforce W(-u) = W(u) when real_only_W=True so Im_m == 0 identically and B_m is q x q real symmetric!
    if real_only_W:
        supp_idx = {pt: i for i, pt in enumerate(supp)}
        for i, (u1, u2, u3) in enumerate(supp):
            neg = ((-u1) % q, (-u2) % q, (-u3) % q)
            j = supp_idx.get(neg)
            if j is not None and i < j:
                constraints.append(w[i] == w[j])
        e0_mat = np.zeros((q, q), dtype=np.float64)
        e0_mat[0, 0] = 1.0
        for m in range(q):
            Re_m = cp.reshape(M_B[m].real.reshape(q * q, n_var) @ w, (q, q), order="C")
            if m == 0:
                constraints.append(Re_m - c * e0_mat >> 0)
            else:
                constraints.append(Re_m >> 0)
    else:
        e0_block = np.zeros((2 * q, 2 * q), dtype=np.float64)
        e0_block[0, 0] = 1.0
        e0_block[q, q] = 1.0
        for m in range(q):
            Re_m = cp.reshape(M_B[m].real.reshape(q * q, n_var) @ w, (q, q), order="C")
            Im_m = cp.reshape(M_B[m].imag.reshape(q * q, n_var) @ w, (q, q), order="C")
            H_real = cp.bmat([[Re_m, -Im_m], [Im_m, Re_m]])
            if m == 0:
                constraints.append(H_real - c * e0_block >> 0)
            else:
                constraints.append(H_real >> 0)

    prob = cp.Problem(cp.Maximize(c), constraints)
    try:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    except Exception:
        prob.solve(solver=cp.SCS, eps=1e-8, max_iters=50000)

    c_opt = float(c.value) if c.value is not None else 0.0
    bound = ((q ** 3) / c_opt) ** (1.0 / 3.0) if c_opt > 1e-12 else float("inf")
    th_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    return {
        "q": q,
        "mode": mode,
        "n_var": n_var,
        "status": prob.status,
        "c_opt": round(c_opt, 10),
        "Phi_4PSD": round(bound, 10),
        "vartheta_Cq": round(th_q, 10),
        "diff_from_vartheta": round(bound - th_q, 10),
        "BEATS_VARTHETA": bool(bound < th_q - 1e-7),
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 7 Endgame — Option 2 Moonshot: 4-Body Bipartite-PSD Tensorizing SDP ===", flush=True)
    rows = []
    for q in [5, 7]:
        for mode in ["star", "matching"]:
            r = solve_4body_psd_sdp(q, mode)
            rows.append(r)
            tag = "BEATS VARTHETA!!" if r["BEATS_VARTHETA"] else "matches/above vartheta"
            print(
                f"  C_{q} {mode:8s} (vars={r['n_var']:2d}): status={r['status']:7s}  c_opt={r['c_opt']:.8f}  "
                f"Phi_4PSD={r['Phi_4PSD']:.8f}  vs vartheta={r['vartheta_Cq']:.8f}  (diff={r['diff_from_vartheta']:+.8f})  [{tag}]",
                flush=True,
            )

    out = {"rows": rows, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
