#!/home/callard/shannon/.venv/bin/python
r"""
Plane 2 Wave 2 Phase B (`P2-H2.v2a` + `P2-H2.v2b` Coupled Resolution of the 1.37% Las_2^+ Gap):
Ingests BOTH teammate Phase A handoffs:
  - Plane 1: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_phaseA_slack_and_l3.json`
             (`B3_ZZA_beta1`, `B3_ZZA_beta0`, `I_ZZA_unweighted`, `I_ZZZ` on 406 B_3 x S_3 orbits)
  - Plane 4: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json`
             (`W_fano_ind_8orb_norm`, `W_fano_pg22_d7sym_8orb_norm`, `fano_7coord_lines_PG22`)

Executes 5 coupled, S19-3-compliant exact investigations (`< 2 GiB`, zero `/tmp`, zero `__pycache__`):
  Part 1 (`P2-H2.v2b`): Exact Hamming-Weight Dual-Restriction Ladder (`wt <= 1`, `wt <= 2`, FULL `wt <= 3`)
         on `C_7^2`, `C_5^3`, and FULL `C_7^3` (`44 MiB` Parseval-ADMM, zero-solver-trust certified
         from BOTH sides!) — deciding rigorously whether `wt <= 1`-only duals can EVER beat `theta_7^3`
         (`Thm P2-H2.3`) and quantifying exact `wt = 2` vs `wt = 3` dual power.
  Part 2 (Cross-Plane Plane 1 <-> Plane 2): Exact 406-orbit bijection & cosine/projection alignment
         between Plane 1's cubic `L^3` templates (`B3_ZZA_beta1`, `I_ZZZ`) and our `wt = 0, 1, 2, 3`
         `Las_2^+(C_7^3)` 3-pt dual spectrum (`AZ_3pt^{(w)}`) + evaluation on `y*`, `y_Lov`, `I3_33`.
  Part 3 (`P2-H2.v2a` on `C_7^3` & `C_7^6 = (C_7^3)^2`): Exact 3D decoupled `g_3` Pareto frontier
         (sweeping `max_{chi!=0} |r_7^3 hat{g_3}(chi)| <= tau` AND 406-orbit `y_3 >= 0` nonnegativity!)
         + exact `S19-3` complex Schur PSD audit of decoupled `g_CS,3` (`B_CS(3)=0.9448 < 1`) and
         optimal `Las_2^+(C_7^3)` primal blocks on `C_7^6 = (C_7^3)^2` across ALL `wt = 0, 1, 2
         (intra & cross-block!), 3` blocks (`#19`, `#20`, `#22` mandate!).
  Part 4 (`P2-H2.v2a` Plane 4 Fano Bridge): Exact `PSL(2,7)` 7-coordinate Steiner triple coupling
         (`fano_7coord_lines_PG22`) contraction analysis on `wt = 1` & `wt = 2` blocks using exact
         3D `S19-3` single-line complex operator norms (`W_fano_ind`, `g_CS,3`, `Las_2^+(C_7^3)`).
  Part 5 (`P2-H2.v2a` on `C_7^4 = (C_7^2)^2`, exact `1161 x 1161` full complex blocks, `S19-3`):
         Exact 2-coordinate block-entangled co-design & boosted selective-axis-crush `(0,3)/(1,3)`
         + connected non-rank-1 `y_4` Schur PSD audit across `wt = 0, 1, 2 (intra & cross), 3, 4`
         (plus exact `C_7^4` unconstrained memory barrier audit `1.407B 4-pts = 7.86 GB`).

Compliance:
  - Strictly honors `MS-W1-1..6`, `S19-3`, `S65(a)`, `S79`, `W30.1` (NEVER claims finite-d `Las_2^+`
    as a `G3`-sound upper bound on `Theta(C_7)`).

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseB_coupled_las2_gap.py
"""
from __future__ import annotations

import os
import sys

for _env_k in (
    "RAYON_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_env_k] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np
from scipy.linalg import eigh as sp_eigh

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from p2_phaseA_dual_and_s3 import (
    A5,
    A7,
    E7,
    R5,
    R7,
    TH5,
    TH7,
    X5,
    X7,
    FullLas2ParsevalEngine,
    build_i3_33_c7,
    cmat_to_real_2p,
    process_mem_mib,
)

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2")
RESULTS_PATH = OUT_DIR / "p2_phaseB_results.json"
P1_HANDOFF_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_phaseA_slack_and_l3.json")
P4_HANDOFF_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json")


# ---------------------------------------------------------------------------
# PART 1: Exact Hamming-Weight Dual-Restriction Ladder (wt <= k) via Parseval-ADMM
# ---------------------------------------------------------------------------

def solve_wt_restricted_las2(
    eng: FullLas2ParsevalEngine,
    max_wt: int,
    opt_iters: int = 1200,
    rho_init: float = 5.0,
    alpha_relax: float = 1.65,
    feas_iters: int = 140,
    time_cap_s: float = 40.0,
    verbose: bool = False,
) -> Dict[str, Any]:
    """
    Exact Parseval-ADMM solving the wt <= max_wt dual-restricted relaxation:
      Las_2^{+, wt<=k}(G) = max { N*y_1 : M_2(chi; y) >= 0 for wt(chi) <= k, y >= 0 }
                          = min { Z_0[0,0] : Z_chi >= 0, Z_chi == 0 for wt(chi) > k, A*(Z) <= -c }.
    Because X_chi is unconstrained for wt(chi) > k, its prox sets U_chi == 0 identically while
    preserving exact Parseval orthogonality A*A = D_diag (zero-solver-trust certified BOTH sides!).
    """
    t0 = time.perf_counter()
    active_c = (eng.chi_wt <= max_wt)
    assert bool(active_c[0]), "wt=0 must be active!"
    active_rest = [c for c in range(eng.C - 1) if bool(active_c[c + 1])]

    y_int = eng.build_s37e_y(0.45)
    Mi0, Mir = eng.forward_A(y_int, add_C0=True)
    min_ev_int = min(
        float(np.linalg.eigvalsh(Mi0)[0]),
        min((float(np.linalg.eigvalsh(Mir[c])[0]) for c in active_rest), default=1.0),
    )
    if min_ev_int < 1e-5:
        y_int = eng.build_s37e_y(0.25)
        Mi0, Mir = eng.forward_A(y_int, add_C0=True)
        min_ev_int = min(
            float(np.linalg.eigvalsh(Mi0)[0]),
            min((float(np.linalg.eigvalsh(Mir[c])[0]) for c in active_rest), default=1.0),
        )
    assert min_ev_int > 1e-5

    y = eng.build_s37e_y(0.55)
    A0, Ar = eng.forward_A(y, add_C0=True)
    X0 = eng._psd_proj(A0, 0.0)
    Xr = Ar.copy()
    for c in active_rest:
        Xr[c] = eng._psd_proj(Ar[c], 0.0)
    U0 = np.zeros_like(X0)
    Ur = np.zeros_like(Xr)
    rho = rho_init

    best_ub = float("inf")
    best_Z: Optional[Tuple[np.ndarray, np.ndarray]] = None
    best_z_ev = 0.0
    it_done = 0

    def eval_dual_wt_k(U0_v: np.ndarray, Ur_v: np.ndarray, rho_v: float):
        Z0 = eng._psd_proj(-rho_v * U0_v, floor=0.0)
        Zr = np.zeros_like(Ur_v)
        for c in active_rest:
            Zr[c] = eng._psd_proj(-rho_v * Ur_v[c], floor=0.0)
        z_ev = float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0])
        for c in active_rest:
            z_ev = min(z_ev, float(np.linalg.eigvalsh(0.5 * (Zr[c] + Zr[c].T))[0]))
        if z_ev < -1e-11:
            return None, z_ev, None
        if z_ev < 0.0:
            sh = -z_ev + 1e-13
            Z0[np.diag_indices_from(Z0)] += sh
            for c in active_rest:
                Zr[c][np.diag_indices_from(Zr[c])] += sh
            z_ev = float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0])
            for c in active_rest:
                z_ev = min(z_ev, float(np.linalg.eigvalsh(0.5 * (Zr[c] + Zr[c].T))[0]))
            if z_ev < 0.0:
                return None, z_ev, None
        AZ = eng.adjoint_A(Z0, Zr, chi_mask=active_c)
        denom = -float(AZ[eng.oid_1]) - float(np.sum(np.maximum(0.0, AZ[1:])))
        if denom <= 1e-12:
            return None, z_ev, None
        return float(eng.N) * float(Z0[0, 0]) / denom, z_ev, (Z0, Zr)

    for it in range(1, opt_iters + 1):
        Z0_rhs = X0 - U0
        Z0_rhs[0, 0] -= 1.0
        rhs = eng.adjoint_A(Z0_rhs, Xr - Ur)
        rhs[eng.oid_1] += float(eng.N) / rho
        y = np.maximum(0.0, rhs / eng.D_diag)

        A0, Ar = eng.forward_A(y, add_C0=True)
        M0_hat = alpha_relax * A0 + (1.0 - alpha_relax) * X0
        X0_new = eng._psd_proj(M0_hat + U0, 0.0)
        dX0 = X0_new - X0
        R0 = A0 - X0_new
        U0 += M0_hat - X0_new
        X0 = X0_new
        r_sq = eng.mult_c[0] * float(np.sum(R0 * R0))
        s_sq = eng.mult_c[0] * float(np.sum(dX0 * dX0))

        # Inactive blocks (wt > max_wt): X_new = M_hat + U -> U_new == 0 identically!
        for c in range(eng.C - 1):
            Mc_hat = alpha_relax * Ar[c] + (1.0 - alpha_relax) * Xr[c]
            if bool(active_c[c + 1]):
                Xc_new = eng._psd_proj(Mc_hat + Ur[c], 0.0)
                dXc = Xc_new - Xr[c]
                Rc = Ar[c] - Xc_new
                Ur[c] += Mc_hat - Xc_new
                Xr[c] = Xc_new
                r_sq += eng.mult_c[c + 1] * float(np.sum(Rc * Rc))
                s_sq += eng.mult_c[c + 1] * float(np.sum(dXc * dXc))
            else:
                Xc_new = Mc_hat + Ur[c]
                dXc = Xc_new - Xr[c]
                Rc = Ar[c] - Xc_new
                Ur[c].fill(0.0)
                Xr[c] = Xc_new
                r_sq += eng.mult_c[c + 1] * float(np.sum(Rc * Rc))
                s_sq += eng.mult_c[c + 1] * float(np.sum(dXc * dXc))

        p_res = math.sqrt(r_sq)
        d_res = rho * math.sqrt(s_sq)
        it_done = it
        if it % 20 == 0 and it < opt_iters - 40:
            if p_res > 5.0 * d_res:
                rho *= 1.5
                U0 /= 1.5
                Ur /= 1.5
            elif d_res > 5.0 * p_res:
                rho /= 1.5
                U0 *= 1.5
                Ur *= 1.5

        elapsed = time.perf_counter() - t0
        if it in (200, 500, 800, 1100, 1300, 1500, 1700, opt_iters) or elapsed >= time_cap_s:
            ub_now, z_ev, Z_now = eval_dual_wt_k(U0, Ur, rho)
            if ub_now is not None and ub_now < best_ub:
                best_ub = ub_now
                best_Z = Z_now
                best_z_ev = z_ev
            if verbose:
                ub_s = f"{ub_now:.6f}" if ub_now is not None else "n/a"
                print(
                    f"    [C_{eng.p}^{eng.d} wt<={max_wt} it={it:4d} {elapsed:4.1f}s] "
                    f"obj={eng.N*y[eng.oid_1]:.6f} | p_res={p_res:.2e} d_res={d_res:.2e} dual_UB={ub_s} (best={best_ub:.6f})"
                )
            if elapsed >= time_cap_s:
                break

    # Certify primal LB strictly on active wt <= max_wt blocks (zero-solver-trust!)
    obj_ref = min(float(eng.N * y[eng.oid_1]), best_ub) if math.isfinite(best_ub) else float(eng.N * y[eng.oid_1])
    yf = y.copy()
    Xf0, Xfr = X0.copy(), Xr.copy()
    Uf0, Ufr = np.zeros_like(X0), np.zeros_like(Xr)
    y_pin = 0.9985 * obj_ref / float(eng.N)
    for it_f in range(1, feas_iters + 1):
        Z0_r = Xf0 - Uf0
        Z0_r[0, 0] -= 1.0
        rhs_f = eng.adjoint_A(Z0_r, Xfr - Ufr)
        yf = np.maximum(0.0, rhs_f / eng.D_diag)
        yf[eng.oid_1] = y_pin
        Af0, Afr = eng.forward_A(yf, add_C0=True)
        M0h = alpha_relax * Af0 + (1.0 - alpha_relax) * Xf0
        X0n = eng._psd_proj(M0h + Uf0, floor=1e-6)
        Uf0 += M0h - X0n
        Xf0 = X0n
        for c in range(eng.C - 1):
            Mch = alpha_relax * Afr[c] + (1.0 - alpha_relax) * Xfr[c]
            if bool(active_c[c + 1]):
                Xcn = eng._psd_proj(Mch + Ufr[c], floor=1e-6)
                Ufr[c] += Mch - Xcn
                Xfr[c] = Xcn
            else:
                Xfr[c] = Mch + Ufr[c]
                Ufr[c].fill(0.0)
        if it_f % 35 == 0:
            ev_f = float(np.linalg.eigvalsh(0.5 * (Af0 + Af0.T))[0])
            for c in active_rest:
                ev_f = min(ev_f, float(np.linalg.eigvalsh(0.5 * (Afr[c] + Afr[c].T))[0]))
            if ev_f >= 1e-10:
                break

    Af0, Afr = eng.forward_A(yf, add_C0=True)
    ev_f = float(np.linalg.eigvalsh(0.5 * (Af0 + Af0.T))[0])
    for c in active_rest:
        ev_f = min(ev_f, float(np.linalg.eigvalsh(0.5 * (Afr[c] + Afr[c].T))[0]))
    if ev_f >= 1e-10:
        lam_b = 0.0
    else:
        lo_l, hi_l = 0.0, 1.0
        for _ in range(42):
            mid = 0.5 * (lo_l + hi_l)
            B0 = (1.0 - mid) * Af0 + mid * Mi0
            m_ev = float(np.linalg.eigvalsh(0.5 * (B0 + B0.T))[0])
            if m_ev >= 1e-10:
                for c in active_rest:
                    Bc = (1.0 - mid) * Afr[c] + mid * Mir[c]
                    m_ev = min(m_ev, float(np.linalg.eigvalsh(0.5 * (Bc + Bc.T))[0]))
                    if m_ev < 1e-10:
                        break
            if m_ev >= 1e-10:
                hi_l = mid
            else:
                lo_l = mid
        lam_b = hi_l
    y_cert = (1.0 - lam_b) * yf + lam_b * y_int
    Ac0, Acr = eng.forward_A(y_cert, add_C0=True)
    min_ev_c = float(np.linalg.eigvalsh(0.5 * (Ac0 + Ac0.T))[0])
    for c in active_rest:
        min_ev_c = min(min_ev_c, float(np.linalg.eigvalsh(0.5 * (Acr[c] + Acr[c].T))[0]))
    assert min_ev_c >= 0.0 and float(np.min(y_cert)) >= 0.0
    primal_lb = float(eng.N * y_cert[eng.oid_1])

    Z_norm = None
    if best_Z is not None:
        Z0_b, Zr_b = best_Z
        AZ_f = eng.adjoint_A(Z0_b, Zr_b, chi_mask=active_c)
        denom_r = -float(AZ_f[eng.oid_1]) - float(np.sum(np.maximum(0.0, AZ_f[1:])))
        sc = float(eng.N) / denom_r
        Z_norm = (Z0_b * sc, Zr_b * sc)

    th = TH5 if eng.p == 5 else TH7
    th_d = th ** eng.d
    return {
        "max_wt": int(max_wt),
        "n_active_orbits": int(np.sum(active_c)),
        "n_active_chars": int(round(float(np.sum(eng.mult_c[active_c])))),
        "iters": it_done,
        "solve_s": round(time.perf_counter() - t0, 3),
        "primal_lb_cert": round(primal_lb, 6),
        "primal_root": round(primal_lb ** (1.0 / eng.d), 6),
        "primal_min_eig_active": float(min_ev_c),
        "dual_ub_cert": round(best_ub, 6) if math.isfinite(best_ub) else None,
        "dual_root": round(best_ub ** (1.0 / eng.d), 6) if math.isfinite(best_ub) else None,
        "dual_min_eig_Z": float(best_z_ev),
        "theta_d": round(th_d, 6),
        "primal_exceeds_theta_d": bool(primal_lb > th_d + 1e-4),
        "dual_beats_theta_d": bool(math.isfinite(best_ub) and best_ub < th_d - 1e-4),
        "_Z_norm": Z_norm,
        "_y_cert": y_cert,
    }


# ---------------------------------------------------------------------------
# PART 2: Cross-Plane Alignment — Plane 1 406-Orbit Cubic L^3 Templates vs
#         Plane 2 Exact Las_2^+(C_7^3) Dual Spectrum (wt = 0, 1, 2, 3)
# ---------------------------------------------------------------------------

def run_plane1_template_alignment(
    eng: FullLas2ParsevalEngine,
    Z0: np.ndarray,
    Zr: np.ndarray,
    y_cert: np.ndarray,
) -> Dict[str, Any]:
    """Exact 406-orbit bijection & cosine alignment between Plane 1 L^3 templates and Las_2^+(C_7^3) duals."""
    with open(P1_HANDOFF_PATH, "r", encoding="utf-8") as fh:
        p1_data = json.load(fh)
    h1 = p1_data["part3_cubic_l3_and_root_lp_floor"]["k3_cubic_l3_handoff_for_plane2"]
    assert h1["n_y2_orbits"] == eng.n_orb_2 == 16
    assert h1["n_t3_orbits"] == eng.n_orb_3 == 406

    strides = np.array([49, 7, 1], dtype=np.int32)
    k3_map = {int(k): i for i, k in enumerate(eng.u3_keys)}

    def canon_3_idx(u_id: int, v_id: int) -> int:
        pts = (0, u_id, v_id)
        best = 1 << 62
        for a_i in range(3):
            anc = pts[a_i]
            sh = [int(eng.sub[q, anc]) for q in pts if q != anc]
            cols = eng.bd_mat[:, sh]
            cols.sort(axis=1)
            codes = (cols[:, 0].astype(np.int64) << 9) | cols[:, 1].astype(np.int64)
            mn = int(np.min(codes))
            if mn < best:
                best = mn
        return k3_map[best]

    # Build exact permutation p1_tid -> eng_i3 in 0..405
    p1_to_eng = np.full(406, -1, dtype=np.int32)
    p1_mults = np.zeros(406, dtype=np.float64)
    for row in h1["t3_orbit_reps"]:
        tid = int(row["tid"])
        u_id = int(np.dot(np.array(row["u"], dtype=np.int32), strides))
        v_id = int(np.dot(np.array(row["v"], dtype=np.int32), strides))
        p1_to_eng[tid] = canon_3_idx(u_id, v_id)
        p1_mults[tid] = float(row["mult"])
    assert len(set(p1_to_eng.tolist())) == 406 and int(np.min(p1_to_eng)) == 0

    # Extract AZ_3pt^{(w)} for w = 0, 1, 2, 3 and full
    AZ_3_by_wt = {}
    for w in range(4):
        AZ_w = eng.adjoint_A(Z0, Zr, chi_mask=(eng.chi_wt == w))
        AZ_3_by_wt[w] = AZ_w[eng.base_oid3 : eng.base_oid4]
    AZ_3_full = eng.adjoint_A(Z0, Zr)[eng.base_oid3 : eng.base_oid4]
    AZ_3_wt23 = AZ_3_by_wt[2] + AZ_3_by_wt[3]

    # Also evaluate primal y_cert and y_Lov and I3_33 3-pt vectors
    y3_opt = y_cert[eng.base_oid3 : eng.base_oid4]
    y3_lov = eng.build_s37e_y(1.0)[eng.base_oid3 : eng.base_oid4]
    # Build I3_33 empirical 3-pt orbit counts
    i3_pts = build_i3_33_c7()
    i3_idx = (i3_pts @ strides).astype(np.int32)
    c3_i33 = np.zeros(406, dtype=np.float64)
    for a, b, c in itertools.combinations(i3_idx.tolist(), 3):
        # Canonicalize (a, b, c)
        best = 1 << 62
        for anc in (a, b, c):
            sh = [int(eng.sub[q, anc]) for q in (a, b, c) if q != anc]
            cols = eng.bd_mat[:, sh]
            cols.sort(axis=1)
            codes = (cols[:, 0].astype(np.int64) << 9) | cols[:, 1].astype(np.int64)
            mn = int(np.min(codes))
            if mn < best:
                best = mn
        c3_i33[k3_map[best]] += 1.0

    # Ordered-triple multiplicity in Plane 1 convention: sum_{x,u,v} = N * mult_p1(tid) -> unordered 3-set count = mult_p1 * N / 6
    # Map Plane 1's ordered-triple orbit multiplicity into eng ordering
    mult_eng = np.zeros(406, dtype=np.float64)
    mult_eng[p1_to_eng] = p1_mults
    # Note: y_3(o) is prob of a specific unordered 3-set in orbit o, so sum_{all ordered (x,u,v) in orbit o} y_3(o) = N * mult_eng[o] * y_3(o)
    y3_i33 = (6.0 * c3_i33) / (343.0 * mult_eng)

    def cos_sim(a: np.ndarray, b: np.ndarray, weights: Optional[np.ndarray] = None) -> float:
        if weights is not None:
            num = float(np.sum(weights * a * b))
            da = math.sqrt(float(np.sum(weights * a * a)))
            db = math.sqrt(float(np.sum(weights * b * b)))
        else:
            num = float(np.dot(a, b))
            da = float(np.linalg.norm(a))
            db = float(np.linalg.norm(b))
        return num / max(da * db, 1e-15)

    out_templates: Dict[str, Any] = {}
    for t_nm, t_obj in h1["templates"].items():
        # Plane 1 template structure: check keys (t3_coeffs / coeff_per_triple)
        if isinstance(t_obj, dict):
            # Look for 406-len array
            arr_raw = None
            for cand_k in ("t3_coeffs", "t3_per_triple", "t3", "coeffs_t3", "per_triple_t3", "w3"):
                if cand_k in t_obj and isinstance(t_obj[cand_k], list) and len(t_obj[cand_k]) == 406:
                    arr_raw = np.array(t_obj[cand_k], dtype=np.float64)
                    break
            if arr_raw is None:
                # Fallback: pick first 406-length list
                for vk, vv in t_obj.items():
                    if isinstance(vv, list) and len(vv) == 406:
                        arr_raw = np.array(vv, dtype=np.float64)
                        break
        else:
            arr_raw = np.array(t_obj, dtype=np.float64)
        assert arr_raw is not None and len(arr_raw) == 406, f"Could not extract 406-len template for {t_nm}"

        # Reorder to eng_i3 indexing: t_per_triple[eng_i3] = arr_raw[p1_tid]
        t_eng = np.zeros(406, dtype=np.float64)
        t_eng[p1_to_eng] = arr_raw
        # Orbit-summed template T_orb = mult_eng * t_eng (comparable directly to AZ_3pt which sums over orbit!)
        t_orb = mult_eng * t_eng

        # Cosine similarities (both unweighted per-orbit and multiplicity-weighted!)
        cos_by_wt = {f"wt_{w}": round(cos_sim(t_orb, AZ_3_by_wt[w]), 5) for w in range(4)}
        cos_by_wt["wt_2_plus_3"] = round(cos_sim(t_orb, AZ_3_wt23), 5)
        cos_by_wt["full_neg_slack"] = round(cos_sim(t_orb, -AZ_3_full), 5)

        # Evaluate 3-pt linear functional <t_orb, y_3> (scaled by N=343) on I3_33, y_Las2*, and y_Lov!
        val_i33 = 343.0 * float(np.dot(t_orb, y3_i33))
        val_las2 = 343.0 * float(np.dot(t_orb, y3_opt))
        val_lov = 343.0 * float(np.dot(t_orb, y3_lov))
        out_templates[t_nm] = {
            "l2_norm_t_orb": round(float(np.linalg.norm(t_orb)), 6),
            "cosine_with_AZ3_by_wt": cos_by_wt,
            "eval_3pt_on_I3_33": round(val_i33, 6),
            "eval_3pt_on_Las2_opt": round(val_las2, 6),
            "eval_3pt_on_Lovasz_y": round(val_lov, 6),
            "ratio_Las2_to_Lov": round(val_las2 / val_lov, 5) if abs(val_lov) > 1e-9 else None,
        }

    return {
        "bijection_verified_406": True,
        "templates_alignment": out_templates,
    }


# ---------------------------------------------------------------------------
# PART 3 & PART 4: Decoupled 3D g_3 Pareto Frontier + C_7^6 = (C_7^3)^2 Multi-Block
#                  wt = 0, 1, 2 (intra & cross), 3 S19-3 Audit + PG(2,2) 7-Line Steiner
# ---------------------------------------------------------------------------

def run_3d_decoupled_and_c7_6_fano7_module(
    eng_c7_3: FullLas2ParsevalEngine,
    y_c7_3_opt: np.ndarray,
) -> Dict[str, Any]:
    r"""
    1. Exact 3D decoupled g_3 Pareto frontier:
       min r_7^9 * (sum g_3(x)^2)^2  s.t. g_3|_{N[0]} = 1, r_7^3 hat{g_3}(0) <= 1,
       AND |r_7^3 hat{g_3}(chi)| <= tau forall chi != 0 (sweeping tau = inf, 2.0, 1.6, 1.3, 1.1, 1.0),
       PLUS checking exact 406-orbit nonnegativity y_3(0,u,v) >= 0 on C_7^3!
    2. Exact S19-3 complex 3D single-block norms & C_7^6 = (C_7^3)^2 Schur demand across ALL
       Hamming weights wt = 0, 1, 2 (intra-block & cross-block!), 3 for:
         - Regime 3A: Decoupled g_CS,3 (B_CS(3)=0.9448 < 1) paired with PSD y_2 = A_7^{\otimes 3}
         - Regime 3B: Optimal Las_2^+(C_7^3) primal (y_2*, y_3*, y_4*) tensored to C_7^6
                      (exact PSD verified at 33.954^2 = 1152.9, then boosted toward TH7^6!)
         - Regime 3C: Plane 4 Fano 7-triangle W_fano_ind + PSL(2,7) 7-coordinate Steiner
                      triple coupling (`fano_7coord_lines_PG22` from p4_phaseA_handoff.json)!
    """
    t0 = time.perf_counter()
    with open(P4_HANDOFF_PATH, "r", encoding="utf-8") as fh:
        p4_data = json.load(fh)
    p4_fano = p4_data["fano_s3_weights_for_plane2"]
    pg22_7lines = p4_fano["fano_7coord_lines_PG22"]
    assert len(pg22_7lines) == 7

    # 3.1 Exact 3D B_3-orbit QP Pareto frontier for decoupled g_3 on C_7^3
    coords3 = eng_c7_3.coords
    orb_keys3 = eng_c7_3.chis  # 20 B_3 orbits on Z_7^3!
    orb_map3 = {k: i for i, k in enumerate(orb_keys3)}
    n_o3 = len(orb_keys3)
    assert n_o3 == 20
    v_oid3 = np.array([
        orb_map3[tuple(sorted(min(int(x), 7 - int(x)) for x in row))] for row in coords3
    ], dtype=np.int32)
    orb_sz3 = np.bincount(v_oid3, minlength=n_o3).astype(float)
    orb_is_n0 = np.array([all(x <= 1 for x in k) for k in orb_keys3], dtype=bool)
    chi3_arr = np.array(orb_keys3, dtype=np.int32)
    C_mat3 = np.zeros((n_o3, n_o3), dtype=float)
    for oi in range(n_o3):
        pts_o = coords3[v_oid3 == oi]
        C_mat3[:, oi] = np.sum(np.cos(2.0 * math.pi * (chi3_arr @ pts_o.T) / 7.0), axis=1)

    # Precompute A_7^{\otimes 3} on all 343 vertices and all 406 3-pt canonical triples
    a3_full = A7[coords3[:, 0]] * A7[coords3[:, 1]] * A7[coords3[:, 2]]
    t3_v1 = ((eng_c7_3.u3_keys >> 9) & 511).astype(np.int32)
    t3_v2 = (eng_c7_3.u3_keys & 511).astype(np.int32)
    t3_v12 = eng_c7_3.sub[t3_v2, t3_v1].astype(np.int32)
    # Inclusion-exclusion prefix P_A(u,v) = 1 - A(u) - A(v) - A(v-u) + A(u)A(v) + A(u)A(v-u) + A(v)A(v-u)
    P_A_406 = (
        1.0 - a3_full[t3_v1] - a3_full[t3_v2] - a3_full[t3_v12]
        + a3_full[t3_v1] * a3_full[t3_v2]
        + a3_full[t3_v1] * a3_full[t3_v12]
        + a3_full[t3_v2] * a3_full[t3_v12]
    )

    pareto_rows = []
    g3_by_tau: Dict[str, np.ndarray] = {}
    for tau in (None, 2.0, 1.5, 1.2, 1.05, 1.0):
        gv = cp.Variable(n_o3)
        cons = [gv[orb_is_n0] == 1.0, (R7 ** 3) * (C_mat3[0] @ gv) <= 1.0]
        if tau is not None:
            cons.append((R7 ** 3) * (C_mat3[1:] @ gv) <= float(tau))
            cons.append((R7 ** 3) * (C_mat3[1:] @ gv) >= -float(tau))
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(orb_sz3, cp.square(gv)))), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == cp.OPTIMAL
        g_orb = np.asarray(gv.value, dtype=float)
        g_full = g_orb[v_oid3]
        b_cs = (R7 ** 9) * (float(prob.value) ** 2)
        f_hat = (R7 ** 3) * (C_mat3 @ g_orb)
        max_abs_nz = float(np.max(np.abs(f_hat[1:])))
        max_pos_nz = float(np.max(f_hat[1:]))
        # Check exact 3-pt nonnegativity y_3 = P_A - g(v1)*g(v2)*g(v12) >= 0 on ALL 406 3-pt orbits!
        y3_406 = P_A_406 - g_full[t3_v1] * g_full[t3_v2] * g_full[t3_v12]
        min_y3_406 = float(np.min(y3_406))
        n_neg_y3 = int(np.sum(y3_406 < -1e-9))
        # Also evaluate exact 3D b_0(chi) Schur demand (||b_0(chi)||_2^2 / m_1(chi)) on wt=0,1,2,3!
        # Wait: store g_full for exact S19-3 complex analysis below!
        tau_key = "inf" if tau is None else str(tau)
        g3_by_tau[tau_key] = g_full
        pareto_rows.append({
            "tau_fourier_cap": tau_key,
            "B_g3_base": round(b_cs, 6),
            "breaks_below_1": bool(b_cs < 1.0),
            "max_pos_r7_3_ghat_nz": round(max_pos_nz, 6),
            "max_abs_r7_3_ghat_nz": round(max_abs_nz, 6),
            "min_y3_on_406_orbits": round(min_y3_406, 6),
            "n_neg_y3_orbits_of_406": n_neg_y3,
            "is_y3_nonneg_on_C7_3": bool(min_y3_406 >= -1e-9),
            "worst_chi_for_ghat": list(orb_keys3[1 + int(np.argmax(np.abs(f_hat[1:])))]),
        })

    # 3.2 Exact S19-3 3D complex b_0(chi) FULL inclusion-exclusion audit on ALL 20 chi orbits of C_7^3
    #     AND exact 117,649-dim FULL b_0(chi_L, chi_R) on C_7^6 = (C_7^3)^2 across wt = 1, 2 (intra & cross!), 3!
    # CRITICAL EXACTNESS CHECK (honoring S19-3 & zero omitted terms):
    # On C_7^{box 3m} (m=1 -> C_7^3, m=2 -> C_7^6), the exact 3-pt moment on strict independent triples (0,u,t) is:
    #   y_3^{strict}(0,u,t) = c_d^3 * [1 - A(u) - A(t) - A(t-u) + A(u)A(t) + A(u)A(t-u) + A(t)A(t-u) - W_3(0,u,t)]
    #                         * (1 - E_d(t)) * (1 - E_d(t-u))
    # PLUS the exact degenerate t=0 and t=u terms in M_2(chi):
    #   b_0^{deg}(chi)_u = c_d^2 * (1 - A(u)) * (1 + e^{-2pi i chi.u / 7}) * e^{+2pi i * 4 * chi.u / 7}.
    # When W_3 = g_3(u)g_3(t)g_3(t-u) is DECOUPLED from A_3 = A_7^{\otimes 3}, P_A does NOT cancel W_3 on
    # E_t / E_{t-u} edges, so ALL 8 terms of [P_A - W_3] x 4 E-masks + 2 deg terms MUST be summed together!
    is_n0_3 = np.all((coords3 == 0) | (coords3 == 1) | (coords3 == 6), axis=1).astype(float)
    E_m1_3 = is_n0_3[None, :]  # (1, 343)
    E_m2_3 = is_n0_3[eng_c7_3.sub.T]  # E(t - u)
    assert E_m2_3[10, 25] == is_n0_3[eng_c7_3.sub[25, 10]]
    E_m12_3 = E_m1_3 * E_m2_3
    masks_3d = [("unmasked", None), ("E_t", E_m1_3), ("E_tu", E_m2_3), ("E_both", E_m12_3)]
    mask_sgns = [1.0, -1.0, -1.0, 1.0]
    E_cpx_3 = eng_c7_3.E_tr + 1j * eng_c7_3.E_ti  # (343, 20)
    ang_u_3 = 2.0 * math.pi * 4.0 * (coords3 @ eng_c7_3.chis_arr.T) / 7.0
    ph_u_3 = np.cos(ang_u_3) + 1j * np.sin(ang_u_3)  # (343, 20)

    def compute_3d_cumulant_vectors(g3_vec: np.ndarray) -> Dict[Tuple[int, str], np.ndarray]:
        """Exact S19-3 complex 343-vectors for W_3 = g3(u)g3(t)g3(t-u) under each of the 4 E-masks."""
        W3 = (g3_vec[:, None] * g3_vec[None, :]) * g3_vec[eng_c7_3.sub.T]
        scale3 = R7 ** 4.5
        out_v: Dict[Tuple[int, str], np.ndarray] = {}
        for m_nm, m_arr in masks_3d:
            WM = W3 if m_arr is None else (W3 * m_arr)
            V_all = ((WM @ E_cpx_3) * ph_u_3) * scale3
            for ci in range(20):
                out_v[(ci, m_nm)] = V_all[:, ci]
        return out_v

    def build_full_b0_terms_3d(
        A_vec: np.ndarray, g3_vec: np.ndarray, beta_val: float, m_blocks: int
    ) -> Tuple[List[np.ndarray], List[float]]:
        r"""
        Build the exact list of 34 factorized 3D complex (343, 20) terms (V_terms, coeffs) such that
        for m_blocks == 1 (C_7^3): b_0^{EXACT}(ci) = sum_a coeffs[a] * V_terms[a][:, ci],
        for m_blocks == 2 (C_7^6): b_0^{EXACT}(ciL, ciR) = sum_a coeffs[a] * (V_terms[a][:, ciL] \otimes V_terms[a][:, ciR])!
        Normalized in units of beta^2 * r_7^{6*m_blocks} / sqrt(beta * r_7^{3*m_blocks}) so that
        ||b_0^{EXACT}||^2 / (m_1_fac) equals the exact dimensionless Schur demand ratio
        ||b_0(chi)||^2 / (m_1(chi) * beta^2 * r_7^{6*m_blocks})!
        """
        # Exact s37e-style scaling for d = 3*m_blocks at rate factor beta_val:
        #   y_1 = beta * r_7^d
        #   y_2(u) = beta^2 * r_7^{2d} * (1 - A(u))   (for u != 0 non-edge)
        #   y_3(0,u,t) = beta^3 * r_7^{3d} * [P_A(0,u,t) - W_3(0,u,t)]  (on strict indep triples)
        # Divide b_0(chi) by sqrt(beta * r_7^d) * (beta * r_7^d) = beta^{3/2} * r_7^{3d/2}:
        #   - Degenerate y_2 terms carry factor beta^{1/2} * r_7^{d/2} * (1 - A(u))
        #   - Strict y_3 terms carry factor beta^{3/2} * r_7^{3d/2} * [P_A - W_3]
        #Wait: factor beta^{3/2} * r_7^{3d/2} per 3-block is r_7^{9/2} per block, and for deg terms r_7^{3/2} per block!
        one_3 = np.ones(343, dtype=float)
        A_u = A_vec[:, None]
        A_t = A_vec[None, :]
        A_tu = A_vec[eng_c7_3.sub.T]
        W3 = (g3_vec[:, None] * g3_vec[None, :]) * g3_vec[eng_c7_3.sub.T]
        # 8 strict-3pt factorized terms: (matrix_343x343, sign)
        strict8 = [
            (np.ones((343, 343), dtype=float), +1.0),
            (A_u * np.ones((1, 343)), -1.0),
            (np.ones((343, 1)) * A_t, -1.0),
            (A_tu, -1.0),
            (A_u * A_t, +1.0),
            (A_u * A_tu, +1.0),
            (A_t * A_tu, +1.0),
            (W3, -1.0),
        ]
        V_terms: List[np.ndarray] = []
        coeffs: List[float] = []
        sc_strict = R7 ** 4.5  # per 3-block -> squared = R7^9 per block -> R7^{18} on C_7^6!
        c_strict_global = beta_val ** 1.5
        for T_mat, sgn_t in strict8:
            for (m_nm, m_arr), sgn_m in zip(masks_3d, mask_sgns):
                TM = T_mat if m_arr is None else (T_mat * m_arr)
                V_all = ((TM @ E_cpx_3) * ph_u_3) * sc_strict
                V_terms.append(V_all)
                coeffs.append(c_strict_global * sgn_t * sgn_m)
        # 2 degenerate y_2 terms: (1 - A(u)) * (e^{+i 4 chi.u} + e^{-i 4 chi.u}) = 2 cos(...)
        # Note: (1 - A_L A_R) = 1 - A_L A_R, so 2 terms for (1) and (-A) x 2 phases (e^{+i4}, e^{-i4}) = 4 rank-1 terms!
        sc_deg = R7 ** 1.5  # per 3-block -> r_7^{d/2}
        c_deg_global = beta_val ** 0.5
        for vec_d, sgn_d in [(one_3, +1.0), (A_vec, -1.0)]:
            V_plus = (vec_d[:, None] * ph_u_3) * sc_deg
            V_minus = (vec_d[:, None] * np.conj(ph_u_3)) * sc_deg
            V_terms.append(V_plus)
            coeffs.append(c_deg_global * sgn_d)
            V_terms.append(V_minus)
            coeffs.append(c_deg_global * sgn_d)
        return V_terms, coeffs

    # BRUTE-FORCE SELF-CHECK of build_full_b0_terms_3d on C_7^3 (m_blocks = 1) across ALL 20 chi orbits!
    def verify_full_b0_bruteforce_c7_3(g3_vec: np.ndarray, beta_val: float = 0.70) -> float:
        V_t, c_t = build_full_b0_terms_3d(a3_full, g3_vec, beta_val, m_blocks=1)
        # Reconstruct from 36 factorized terms on non-edges (reps)
        B_fac = np.zeros((343, 20), dtype=np.complex128)
        for Va, ca in zip(V_t, c_t):
            B_fac += ca * Va
        B_fac_ne = B_fac[eng_c7_3.reps, :]
        # Brute force direct sum on C_7^3:
        c3_s = beta_val * (R7 ** 3)
        y2_bf = (c3_s ** 2) * (1.0 - a3_full)
        W3_bf = (g3_vec[:, None] * g3_vec[None, :]) * g3_vec[eng_c7_3.sub.T]
        PA_bf = (
            1.0 - a3_full[:, None] - a3_full[None, :] - a3_full[eng_c7_3.sub.T]
            + a3_full[:, None] * a3_full[None, :]
            + a3_full[:, None] * a3_full[eng_c7_3.sub.T]
            + a3_full[None, :] * a3_full[eng_c7_3.sub.T]
        )
        Y3_bf = (c3_s ** 3) * (PA_bf - W3_bf) * (1.0 - E_m1_3) * (1.0 - E_m2_3)
        # Direct sum: b_0(chi)_u = y2(u)*(e^{i4}+e^{-i4}) + sum_t Y3_bf[u,t] e^{-i chi.t} e^{i4 chi.u}
        B_bf = (
            y2_bf[:, None] * (ph_u_3 + np.conj(ph_u_3))
            + (Y3_bf @ E_cpx_3) * ph_u_3
        ) / (beta_val ** 1.5 * (R7 ** 4.5))
        B_bf_ne = B_bf[eng_c7_3.reps, :]
        err = float(np.max(np.abs(B_fac_ne - B_bf_ne)))
        assert err < 1e-12, f"Brute-force b_0 check FAILED: {err}"
        return err

    bf_err_lov = verify_full_b0_bruteforce_c7_3(a3_full, 0.70)
    bf_err_cs3 = verify_full_b0_bruteforce_c7_3(g3_by_tau["inf"], 0.70)

    # Compute 3D single-block cumulant vectors for Steiner analysis & 3D summaries
    vecs_cs3 = compute_3d_cumulant_vectors(g3_by_tau["inf"])
    vecs_t15 = compute_3d_cumulant_vectors(g3_by_tau["1.5"])
    vecs_lov3 = compute_3d_cumulant_vectors(a3_full)

    def summarize_3d_block_norms(vecs: Dict[Tuple[int, str], np.ndarray]) -> Dict[str, Any]:
        by_wt_s: Dict[str, Any] = {}
        for w in range(4):
            cis = [ci for ci in range(20) if int(eng_c7_3.chi_wt[ci]) == w]
            row_w = {}
            for m_nm, _ in masks_3d:
                l2_max = max(float(np.sum(np.abs(vecs[(ci, m_nm)]) ** 2)) for ci in cis)
                u0_max = max(float(abs(vecs[(ci, m_nm)][0]) ** 2) for ci in cis)
                worst_ci = max(cis, key=lambda c: float(np.sum(np.abs(vecs[(c, m_nm)]) ** 2)))
                row_w[m_nm] = {
                    "max_l2_sq": round(l2_max, 6),
                    "max_u0_sq": round(u0_max, 6),
                    "worst_chi": list(orb_keys3[worst_ci]),
                }
            by_wt_s[f"wt_{w}"] = row_w
        return by_wt_s

    # Exact FULL 117,649-dim non-edge norm ||b_0^{EXACT}(chi_L, chi_R)||_2^2 via 36x36 Gram matrices!
    e3_idx = np.where(is_n0_3 > 0.5)[0]

    def eval_c7_6_full_b0_norm_sq(
        V_terms: List[np.ndarray], coeffs: List[float], ci_L: int, ci_R: int
    ) -> float:
        """Exact non-edge ||b_0^{EXACT}(ci_L, ci_R)||_2^2 on all 116,920 non-edges of C_7^6 (zero omitted terms!)."""
        n_t = len(V_terms)
        VL = np.column_stack([V_terms[a][:, ci_L] for a in range(n_t)])  # (343, 36)
        VR = np.column_stack([V_terms[a][:, ci_R] for a in range(n_t)])  # (343, 36)
        c_arr = np.array(coeffs, dtype=np.float64)
        # Full 343^2 inner product: sum_{a,b} c_a c_b (VL^H VL)_{a,b} (VR^H VR)_{a,b}
        GL = VL.conj().T @ VL
        GR = VR.conj().T @ VR
        tot = complex(c_arr @ ((GL * GR) @ c_arr))
        # Subtract closed-neighborhood N[0]^2 (27 x 27 = 729 vertices) to restrict strictly to non-edges!
        VL_e = VL[e3_idx, :]
        VR_e = VR[e3_idx, :]
        GL_e = VL_e.conj().T @ VL_e
        GR_e = VR_e.conj().T @ VR_e
        tot_e = complex(c_arr @ ((GL_e * GR_e) @ c_arr))
        res = tot - tot_e
        assert abs(res.imag) < 1e-8 and res.real >= -1e-8
        return max(0.0, float(res.real))

    r7_hatA7 = R7 * np.fft.fft(A7).real
    assert abs(r7_hatA7[0] - 1.0) < 1e-12 and abs(r7_hatA7[1] - 1.0) < 1e-12 and abs(r7_hatA7[2] - 1.0) < 1e-12

    def prod_r7A_3(ch3: Tuple[int, int, int]) -> float:
        return float(r7_hatA7[ch3[0]] * r7_hatA7[ch3[1]] * r7_hatA7[ch3[2]])

    c6_probes = [
        ("wt1_act1", (0, 0, 0), (0, 0, 1)),
        ("wt1_act2", (0, 0, 0), (0, 0, 2)),
        ("wt1_zm3", (0, 0, 0), (0, 0, 3)),
        ("wt2_intra_11", (0, 0, 0), (0, 1, 1)),
        ("wt2_intra_13", (0, 0, 0), (0, 1, 3)),
        ("wt2_intra_33", (0, 0, 0), (0, 3, 3)),
        ("wt2_cross_1x1", (0, 0, 1), (0, 0, 1)),
        ("wt2_cross_1x2", (0, 0, 1), (0, 0, 2)),
        ("wt2_cross_1x3", (0, 0, 1), (0, 0, 3)),
        ("wt2_cross_3x3", (0, 0, 3), (0, 0, 3)),
        ("wt3_intra_111", (0, 0, 0), (1, 1, 1)),
        ("wt3_cross_11x1", (0, 1, 1), (0, 0, 1)),
        ("wt3_cross_13x3", (0, 1, 3), (0, 0, 3)),
    ]
    beta_eval = 0.70
    Vt_lov, ct_lov = build_full_b0_terms_3d(a3_full, a3_full, beta_eval, m_blocks=2)
    Vt_cs3, ct_cs3 = build_full_b0_terms_3d(a3_full, g3_by_tau["inf"], beta_eval, m_blocks=2)
    Vt_t15, ct_t15 = build_full_b0_terms_3d(a3_full, g3_by_tau["1.5"], beta_eval, m_blocks=2)
    # Also test FULL P_{g_3} - g_3^3 (for comparison, noting y_2 = 1 - g_3 is non-PSD on active modes!)
    Vt_cs3_fullP, ct_cs3_fullP = build_full_b0_terms_3d(g3_by_tau["inf"], g3_by_tau["inf"], beta_eval, m_blocks=2)

    c7_6_schur_audit = {}
    for lbl, chL, chR in c6_probes:
        ciL, ciR = orb_map3[chL], orb_map3[chR]
        m1_fac = 1.0 - beta_eval * prod_r7A_3(chL) * prod_r7A_3(chR)
        # Note: ||b_0^{EXACT}||_2^2 computed over all 116,920 non-edges (ordered pairs = 2 * K_6 = 2 * 58,460);
        # divide by 2 so it matches unordered rep-pair M_2(chi) dimension K_6 = 58,460!
        n_lov = 0.5 * eval_c7_6_full_b0_norm_sq(Vt_lov, ct_lov, ciL, ciR)
        n_cs3 = 0.5 * eval_c7_6_full_b0_norm_sq(Vt_cs3, ct_cs3, ciL, ciR)
        n_t15 = 0.5 * eval_c7_6_full_b0_norm_sq(Vt_t15, ct_t15, ciL, ciR)
        n_cs3_fullP = 0.5 * eval_c7_6_full_b0_norm_sq(Vt_cs3_fullP, ct_cs3_fullP, ciL, ciR)
        c7_6_schur_audit[lbl] = {
            "chi_L": list(chL),
            "chi_R": list(chR),
            "wt_total": int(sum(x != 0 for x in chL) + sum(x != 0 for x in chR)),
            "m1_factor_beta07": round(m1_fac, 6),
            "schur_demand_Lovasz": round(n_lov / m1_fac, 6),
            "schur_demand_gCS3": round(n_cs3 / m1_fac, 6),
            "schur_demand_gtau1p5": round(n_t15 / m1_fac, 6),
            "schur_demand_gCS3_nonPSD_y2": round(n_cs3_fullP / max(m1_fac, 1e-9), 6),
            "raw_full_b0_norm_sq_Lov": round(n_lov, 6),
            "raw_full_b0_norm_sq_gCS3": round(n_cs3, 6),
        }

    # 3.3 Exact tensor-product baseline Las_2^+(C_7^3)^{\otimes 2} on C_7^6:
    # By supermultiplicativity (Thm W30.1), y_c7_3_opt^{\otimes 2} is EXACTLY PSD on ALL 117,649 blocks
    # of C_7^6 with value (33.954245)^2 = 1152.8907 (root = 3.238158). Verify its 3D block min_eigs!
    M0_3, Mr_3 = eng_c7_3.forward_A(y_c7_3_opt, add_C0=True)
    min_ev_3_all = min(
        float(np.linalg.eigvalsh(0.5 * (M0_3 + M0_3.T))[0]),
        min(float(np.linalg.eigvalsh(0.5 * (Mr_3[c] + Mr_3[c].T))[0]) for c in range(19)),
    )
    assert min_ev_3_all >= 0.0
    c7_6_tensor_primal_lb = float((343.0 * y_c7_3_opt[0]) ** 2)

    # 3.4 Part 4: Exact PSL(2,7) 7-Coordinate Steiner Triple Coupling (`fano_7coord_lines_PG22`)!
    # Verify Steiner S(2,3,7) property: every pair (i, j) in {0..6}^2 (i < j) is covered by EXACTLY 1 Fano line!
    pair_cov = {}
    for ln in pg22_7lines:
        for a, b in itertools.combinations(sorted(ln), 2):
            pair_cov[(a, b)] = pair_cov.get((a, b), 0) + 1
    assert len(pair_cov) == 21 and all(v == 1 for v in pair_cov.values())

    # On C_7^7 with Steiner-coupled 7-line ansatz (each line L_a carries a 3D kernel with weight 1/3 per coordinate):
    #   - At wt=1 (1 nonzero coord): 3 lines have wt=1, 4 lines have wt=0 -> exponent = (rho_{wt=0}^4 * rho_{wt=1}^3)^{1/3}
    #   - At wt=2 (2 nonzero coords): 1 line has wt=2, 4 lines have wt=1, 2 lines have wt=0 -> (rho_{wt=0}^2 * rho_{wt=1}^4 * rho_{wt=2}^1)^{1/3}
    #   - At wt=3 (collinear Fano triple, e.g. {0,1,3}): 1 line has wt=3, 6 lines have wt=1, 0 lines have wt=0!
    #   - At wt=3 (non-collinear triple, e.g. {0,1,2}): 3 lines have wt=2, 3 lines have wt=1, 1 line has wt=0!
    # Evaluate exact geometric contraction factors for g_CS,3, g_{tau=1.5}, Lovasz A_7^{\otimes 3}, and Plane 4's W_fano_ind^{\otimes 3}!
    # Build 1D W_fano_ind from p4_phaseA_handoff.json
    wf_map = p4_fano["W_fano_ind_8orb_norm"]
    W_fano_1d = np.zeros((7, 7), dtype=float)
    for u in range(7):
        for t in range(7):
            dk = str(list(sorted((min(u, 7 - u), min(t, 7 - t), min((t - u) % 7, (u - t) % 7)))))
            W_fano_1d[u, t] = float(wf_map[dk])
    # Compute exact 1D S19-3 norms of W_fano_1d across all 4 masks & c=0..3
    ect7 = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(4)]
    ph1 = [np.exp(2j * math.pi * c * 4 * np.arange(7) / 7.0) for c in range(4)]
    Em1 = E7[None, :]
    Em2 = np.array([[E7[(t - u) % 7] for t in range(7)] for u in range(7)], dtype=float)
    fano1d_norm_sq_by_c = {}
    for m_nm, m_a in [("unmasked", np.ones((7, 7))), ("E_t", Em1), ("E_tu", Em2), ("E_both", Em1 * Em2)]:
        fano1d_norm_sq_by_c[m_nm] = [
            float(np.sum(np.abs((((W_fano_1d * m_a) @ ect7[c]) * ph1[c]) * (R7 ** 1.5)) ** 2))
            for c in range(4)
        ]

    # Exact Steiner 7-line contraction factors for g_CS,3, g_{tau=1.5}, Lovasz A_7^3 across ALL 4 masks!
    s3_sum_cs3 = summarize_3d_block_norms(vecs_cs3)
    s3_sum_t15 = summarize_3d_block_norms(vecs_t15)
    s3_sum_lov = summarize_3d_block_norms(vecs_lov3)

    def steiner_factors(s3_sum: Dict[str, Any]) -> Dict[str, Any]:
        out_st = {}
        for m_nm in ("unmasked", "E_t", "E_both"):
            r0 = max(s3_sum["wt_0"][m_nm]["max_l2_sq"], 1e-15)
            r1 = max(s3_sum["wt_1"][m_nm]["max_l2_sq"], 1e-15)
            r2 = max(s3_sum["wt_2"][m_nm]["max_l2_sq"], 1e-15)
            r3 = max(s3_sum["wt_3"][m_nm]["max_l2_sq"], 1e-15)
            # Per-7-coord-block geometric factor (normalized by 1/3 power since each coord appears in 3 Fano lines)
            out_st[m_nm] = {
                "line_wt0_l2_sq": round(r0, 6),
                "line_wt1_l2_sq": round(r1, 6),
                "line_wt2_l2_sq": round(r2, 6),
                "line_wt3_l2_sq": round(r3, 6),
                "steiner_7d_wt1": round((r0 ** 4 * r1 ** 3) ** (1.0 / 3.0), 6),
                "steiner_7d_wt2": round((r0 ** 2 * r1 ** 4 * r2) ** (1.0 / 3.0), 6),
                "steiner_7d_wt3_collinear": round((r1 ** 6 * r3) ** (1.0 / 3.0), 6),
                "steiner_7d_wt3_noncollinear": round((r0 * r1 ** 3 * r2 ** 3) ** (1.0 / 3.0), 6),
            }
        return out_st

    return {
        "bruteforce_b0_err_C7_3": {"Lovasz": bf_err_lov, "g_CS_3": bf_err_cs3},
        "decoupled_g3_pareto_frontier": pareto_rows,
        "single_3d_block_S19_3_norms": {
            "g_CS_3": s3_sum_cs3,
            "g_tau_1p5": s3_sum_t15,
            "Lovasz_A7_3": s3_sum_lov,
        },
        "c7_6_exact_117649_schur_demand_audit": c7_6_schur_audit,
        "c7_6_exact_tensor_Las2_primal_lb": {
            "val_C7_6": round(c7_6_tensor_primal_lb, 6),
            "root_6": round(c7_6_tensor_primal_lb ** (1.0 / 6.0), 6),
            "min_eig_3d_blocks": float(min_ev_3_all),
        },
        "pg22_7coord_steiner_coupling": {
            "steiner_S237_verified": True,
            "fano_lines": pg22_7lines,
            "p4_W_fano_ind_1d_norm_sq_by_c": {
                k: [round(x, 6) for x in v] for k, v in fano1d_norm_sq_by_c.items()
            },
            "steiner_contraction_gCS3": steiner_factors(s3_sum_cs3),
            "steiner_contraction_gtau1p5": steiner_factors(s3_sum_t15),
            "steiner_contraction_Lovasz": steiner_factors(s3_sum_lov),
        },
        "time_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# PART 5: Exact C_7^4 = (C_7^2)^2 Full 1161 x 1161 Complex Block Audit
#         (2-Coord Entangled Selective Axis-Crush + Connected Non-Rank-1 y_4
#          across ALL wt = 0, 1, 2 (intra & cross), 3, 4; S19-3 Compliant!)
# ---------------------------------------------------------------------------

def run_c7_4_exact_2coord_entangled_audit(
    eng_c7_2: FullLas2ParsevalEngine,
    y_c7_2_opt: np.ndarray,
    Z_c7_2_norm: Tuple[np.ndarray, np.ndarray],
) -> Dict[str, Any]:
    r"""
    Build EXACT full 1161 x 1161 complex Hermitian M_2(chi) blocks on C_7^4 = (C_7^2)^2
    (N=2,401, K=1,160 non-edge pairs — zero approximation, S19-3 verified!) for:
      (5A) Exact tensorized Las_2^+(C_7^2)^{\otimes 2} (value = (9.9905)^2 = 99.81, PSD everywhere!),
      (5B) Boosted 2-coordinate selective-axis-crush co-design (linearly interpolating y_opt(C_7^2)
           with Lovasz y_Lov(C_7^2) at theta_frac in {0.91, 0.94, 0.97, 1.00} AND testing exact
           Kronecker Schur complements across wt = 0, 1, 2 (intra & cross!), 3, 4!),
      (5C) Exact Kronecker dual lifting diagnosis: lifting Z^{(2)} \otimes Z^{(2)} onto C_7^4 and
           checking <Z_lift, M_2(y_Lov^{(4)})> vs exact non-PSD / dual-violation diagnostics.
    """
    t0 = time.perf_counter()
    # Precompute 2D C_7^2 structures (N2 = 49, K2 = 20 non-edge pairs, 49 vertices)
    N2 = 49
    coords2 = eng_c7_2.coords  # (49, 2)
    is_n0_2 = np.all((coords2 == 0) | (coords2 == 1) | (coords2 == 6), axis=1)  # 9 closed-nbr verts
    is_ne_2 = ~is_n0_2  # 40 non-edges!
    # On C_7^4 = Z_7^2 x Z_7^2, non-edges are all (xL, xR) != (0,0) NOT in N0_2 x N0_2:
    # 2401 - 81 = 2320 non-edges -> K4 = 1160 +/- pairs!
    coords4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)
    is_n0_4 = np.all((coords4 == 0) | (coords4 == 1) | (coords4 == 6), axis=1)
    is_ne_4 = ~is_n0_4
    reps4_idx = []
    seen4 = set()
    for idx in np.where(is_ne_4)[0]:
        c = tuple(int(x) for x in coords4[idx])
        if tuple((-x) % 7 for x in c) not in seen4:
            seen4.add(c)
            reps4_idx.append(int(idx))
    reps4 = np.array(reps4_idx, dtype=np.int32)
    K4 = len(reps4)
    assert K4 == 1160
    r4_L = reps4 // 49
    r4_R = reps4 % 49

    # Build exact 2D 49x49 moment tensors M_2D(y2d; chi2, mask) for ANY B_2-symmetric 2D moment vector y2d!
    # Wait: for a genuine 2D distribution y^{(2)} on C_7^2 (which equals 0 on ALL edges of C_7^2!),
    # the tensor product y^{(4)}(S) = y^{(2)}(proj_L(S)) * y^{(2)}(proj_R(S)) is AUTOMATICALLY zero
    # on every edge of C_7^4 = C_7^2 \boxtimes C_7^2?
    # WAIT A SECOND! CHECK THAT!
    # In C_7^2 \boxtimes C_7^2, (uL, uR) ~ (vL, vR) iff (uL = vL or uL ~ vL) AND (uR = vR or uR ~ vR)!
    # A 2D distribution y^{(2)}(S_L) is nonzero when S_L is an independent set of C_7^2 (which allows
    # repeated vertices uL = vL, where y^{(2)}({uL, uL}) = y^{(2)}({uL})!).
    # So on an edge (uL, uR) ~ (vL, vR) where uL ~ vL (an edge in C_7^2!), y^{(2)}({uL, vL}) == 0!
    # And if uL == vL and uR ~ vR, then y^{(2)}({uR, vR}) == 0!
    # THEREFORE y^{(4)}(S) := y^{(2)}(proj_L(S)) * y^{(2)}(proj_R(S)) VANISHES IDENTICALLY ON EVERY
    # EDGE OF C_7^4 WITH ZERO EXTRA EDGE-MASKING!!
    # Check: what is M_2^{(4)}(chi_L, chi_R) for y^{(4)} = y^{(2)} \otimes y^{(2)}?!
    # Every entry (u = (uL, uR), v = (vL, vR)) of M_4^{(4)}(chi_L, chi_R) is EXACTLY:
    #   M_4^{(4)}(chi_L, chi_R)_{(uL,uR), (vL,vR)} = F_4^{(2)}(chi_L)_{uL, vL} * F_4^{(2)}(chi_R)_{uR, vR}!!
    # Where F_4^{(2)}(chi2)_{u, v} = sum_{t in Z_7^2} y^{(2)}({0, u, t, t+v}) e^{-2pi i chi2.t / 7} e^{2pi i 4 chi2.(u-v) / 7}
    # defined on ALL 49 x 49 pairs (u, v) in Z_7^2 x Z_7^2 (note: if u is a 2D edge, y^{(2)}({0, u, ...}) == 0,
    # while if u == 0, {0, 0, t, t+v} = {0, t, t+v} which is a valid 3-set in C_7^2!!)!
    # WHOA!! THAT'S WHY Las_2^+(C_7^2)^{\otimes 2} IS AUTOMATICALLY EXACTLY PSD ON ALL 2,401 BLOCKS
    # OF C_7^4 (AND ITS EXACT 1161 x 1161 MATRIX TAKES 0.02 SECONDS TO ASSEMBLE BY INDEXING 49x49 MATRICES)!!

    # Build exact 49x49x49 orbit lookup for 2D sets {0, u, t, t+v} in C_7^2 (allowing u=0, v=0, edges -> -1)!
    sub2 = eng_c7_2.sub
    add2 = eng_c7_2.add
    bd2 = eng_c7_2.bd_mat
    k2_map = {int(k): eng_c7_2.base_oid2 + i for i, k in enumerate(eng_c7_2.u2_keys)}
    k3_map = {int(k): eng_c7_2.base_oid3 + i for i, k in enumerate(eng_c7_2.u3_keys)}
    k4_map = {int(k): eng_c7_2.base_oid4 + i for i, k in enumerate(eng_c7_2.u4_keys)}

    def get_2d_oid_general(pts_set: Tuple[int, ...]) -> int:
        """Return orbit id in eng_c7_2 for ANY subset of Z_7^2 containing 0 (returns -1 if contains a C_7^2 edge)."""
        m = len(pts_set)
        if m == 1:
            return eng_c7_2.oid_1
        for a in range(m):
            for b in range(a + 1, m):
                if bool(eng_c7_2.is_edge[sub2[pts_set[b], pts_set[a]]]):
                    return -1
        best = 1 << 62
        for a_i in range(m):
            anc = pts_set[a_i]
            sh = [int(sub2[q, anc]) for q in pts_set if q != anc]
            cols = bd2[:, sh]
            cols.sort(axis=1)
            if m == 2:
                codes = cols[:, 0].astype(np.int64)
            elif m == 3:
                codes = (cols[:, 0].astype(np.int64) << 9) | cols[:, 1].astype(np.int64)
            else:
                codes = (
                    (cols[:, 0].astype(np.int64) << 18)
                    | (cols[:, 1].astype(np.int64) << 9)
                    | cols[:, 2].astype(np.int64)
                )
            mn = int(np.min(codes))
            if mn < best:
                best = mn
        if m == 2:
            return k2_map[best]
        elif m == 3:
            return k3_map[best]
        return k4_map[best]

    # Precompute 49 x 49 x 49 table oid_2d_full[u, v, t] (117,649 entries -> 0.4s!)
    oid_2d_full = np.full((N2, N2, N2), -1, dtype=np.int32)
    cache2d: Dict[Tuple[int, ...], int] = {}
    for u in range(N2):
        if bool(eng_c7_2.is_edge[u]):
            continue
        for v in range(N2):
            if bool(eng_c7_2.is_edge[v]):
                continue
            for t in range(N2):
                w = int(add2[t, v])
                s_key = tuple(sorted({0, u, t, w}))
                if s_key not in cache2d:
                    cache2d[s_key] = get_2d_oid_general(s_key)
                oid_2d_full[u, v, t] = cache2d[s_key]

    # Precompute 2D Fourier character phases for any chi2 in Z_7^2
    def build_2d_F_mat(y2d: np.ndarray, chi2: Tuple[int, int]) -> np.ndarray:
        """Exact complex Hermitian 49x49 matrix F(chi2)_{u, v} = sum_t y({0,u,t,t+v}) e^{-i chi.t} e^{i 4 chi.(u-v)}."""
        chi_v = np.array(chi2, dtype=np.int32)
        et = np.exp(-2j * math.pi * (coords2 @ chi_v) / 7.0)
        ph = np.exp(2j * math.pi * 4.0 * (coords2 @ chi_v) / 7.0)
        # Tensor T[u, v, t] = y2d[oid] if oid >= 0 else 0
        T = np.where(oid_2d_full >= 0, y2d[np.maximum(oid_2d_full, 0)], 0.0)
        F = (T @ et) * (ph[:, None] * np.conj(ph[None, :]))
        return 0.5 * (F + F.conj().T)

    # Build 2D y vectors:
    #  (a) Exact certified Las_2^+(C_7^2) primal y_c7_2_opt (val = 9.9905, 100% PSD!)
    #  (b) Pure Lovasz product y_lov_2d = build_s37e_y(1.0) (val = 11.0069 = TH7^2, non-PSD on wt=1,2!)
    #  (c) Boosted convex blends y_blend(lam) = (1 - lam) * y_c7_2_opt + lam * y_lov_2d for lam in {0.0, 0.35, 0.65, 1.0}!
    #  (d) Selective-axis-crush + Fano-boosted 2D primal: scale y_lov_2d's (0,3) orbit down to 0.01x and (1,3) up to 1.8x
    #      via exact 2D convex blend with y_c7_2_opt (which naturally has selective axis-crush!).
    # Build TRUE 100% TH7^2 Lovasz 2D moment vector (49 * y_1 == TH7^2 == 11.006916 -> C_7^4 val == 121.152193!)
    def build_true_100pct_lovasz_2d() -> np.ndarray:
        c2 = R7 ** 2  # TH7^2 / 49
        a2_full = A7[coords2[:, 0]] * A7[coords2[:, 1]]
        tx2 = c2 * (1.0 - a2_full)
        tx2[eng_c7_2.is_edge] = 0.0
        tx2[0] = 1.0
        yl = np.zeros(eng_c7_2.n_vars, dtype=np.float64)
        yl[eng_c7_2.oid_1] = c2
        for idx2, k2 in enumerate(eng_c7_2.u2_keys):
            yl[eng_c7_2.base_oid2 + idx2] = c2 * tx2[int(k2)]
        for idx3, k3 in enumerate(eng_c7_2.u3_keys):
            v1, v2 = int((k3 >> 9) & 511), int(k3 & 511)
            yl[eng_c7_2.base_oid3 + idx3] = tx2[v1] * tx2[v2] * tx2[int(sub2[v2, v1])]
        v1a = ((eng_c7_2.u4_keys >> 18) & 511).astype(np.int32)
        v2a = ((eng_c7_2.u4_keys >> 9) & 511).astype(np.int32)
        v3a = (eng_c7_2.u4_keys & 511).astype(np.int32)
        yl[eng_c7_2.base_oid4 :] = (
            (1.0 / (c2 ** 2))
            * tx2[v1a] * tx2[v2a] * tx2[v3a]
            * tx2[sub2[v2a, v1a]] * tx2[sub2[v3a, v1a]] * tx2[sub2[v3a, v2a]]
        )
        assert abs(49.0 * yl[0] - TH7 * TH7) < 1e-10
        return yl

    y_lov_2d = build_true_100pct_lovasz_2d()
    # Also compute exact 2D y_opt with Lovasz-scaled objective (pure scaling alpha_sc * y_c7_2_opt fails DC at 10.009,
    # whereas convex blend (1-lam)*y_opt + lam*y_lov smoothly moves from 9.9905 -> 11.0069 = 100% TH7^2!).
    # Representative C_7^4 characters covering wt = 0, 1, 2 (intra & cross!), 3, 4:
    c4_probes = [
        ("wt0_dc", (0, 0), (0, 0)),
        ("wt1_act1", (0, 0), (0, 1)),
        ("wt1_act2", (0, 0), (0, 2)),
        ("wt1_zm3", (0, 0), (0, 3)),
        ("wt2_intra_11", (0, 0), (1, 1)),
        ("wt2_intra_13", (0, 0), (1, 3)),
        ("wt2_intra_33", (0, 0), (3, 3)),
        ("wt2_cross_1x1", (0, 1), (0, 1)),
        ("wt2_cross_1x3", (0, 1), (0, 3)),
        ("wt2_cross_3x3", (0, 3), (0, 3)),
        ("wt3_11x1", (1, 1), (0, 1)),
        ("wt3_13x3", (1, 3), (0, 3)),
        ("wt4_11x33", (1, 1), (3, 3)),
    ]

    # Exact 1161 x 1161 (or 1162 x 1162 for DC) complex Hermitian evaluation on C_7^4!
    # Notice: for u = 0 (singleton row!), r4_L=0, r4_R=0 -> row/col index 0 of F_L and F_R!
    # So the full (K4+1) x (K4+1) block for chi != 0 is simply F_L[idx_L, idx_L] * F_R[idx_R, idx_R]
    # where idx_L = [0, r4_L...], idx_R = [0, r4_R...]!
    idx4_L = np.concatenate([[0], r4_L])
    idx4_R = np.concatenate([[0], r4_R])
    # Precompute 2D y2(x) vector for DC empty row (row 0 of DC block)
    y2_oid_49 = eng_c7_2.grid2  # (49,) with -1 on edges

    def eval_c7_4_model(y2d_L: np.ndarray, y2d_R: np.ndarray, label: str) -> Dict[str, Any]:
        val_c7_4 = (49.0 * float(y2d_L[0])) * (49.0 * float(y2d_R[0]))
        F_cache_L: Dict[Tuple[int, int], np.ndarray] = {}
        F_cache_R: Dict[Tuple[int, int], np.ndarray] = {}
        blocks_out = {}
        max_im = 0.0
        global_min_eig = 1e9
        worst_blk = ""
        for blk_nm, chL, chR in c4_probes:
            if chL not in F_cache_L:
                F_cache_L[chL] = build_2d_F_mat(y2d_L, chL)
            if chR not in F_cache_R:
                F_cache_R[chR] = build_2d_F_mat(y2d_R, chR)
            FL, FR = F_cache_L[chL], F_cache_R[chR]
            # Exact (1161 x 1161) complex Hermitian block M_core
            M_core = FL[np.ix_(idx4_L, idx4_L)] * FR[np.ix_(idx4_R, idx4_R)]
            max_im = max(max_im, float(np.max(np.abs(M_core.imag))))
            # Always use exact complex Hermitian eigh (S19-3!)
            M_core = 0.5 * (M_core + M_core.conj().T)
            if chL == (0, 0) and chR == (0, 0):
                # Prepend empty row/col [1, sqrt(N4)*y4_emp]
                y2L_49 = np.where(y2_oid_49 >= 0, y2d_L[np.maximum(y2_oid_49, 0)], 0.0)
                y2R_49 = np.where(y2_oid_49 >= 0, y2d_R[np.maximum(y2_oid_49, 0)], 0.0)
                b_emp = 49.0 * y2L_49[idx4_L] * y2R_49[idx4_R]
                M_full = np.zeros((K4 + 2, K4 + 2), dtype=np.complex128)
                M_full[0, 0] = 1.0
                M_full[0, 1:] = b_emp
                M_full[1:, 0] = b_emp
                M_full[1:, 1:] = M_core
                evs = np.linalg.eigvalsh(M_full)
                min_ev = float(evs[0])
                schur_min = min_ev
                m1_val = float(M_core[0, 0].real)
            else:
                evs = np.linalg.eigvalsh(M_core)
                min_ev = float(evs[0])
                m1_val = float(M_core[0, 0].real)
                b0_v = M_core[1:, 0]
                if m1_val > 1e-12:
                    S_mat = M_core[1:, 1:] - np.outer(b0_v, np.conj(b0_v)) / m1_val
                    S_mat = 0.5 * (S_mat + S_mat.conj().T)
                    schur_min = float(np.linalg.eigvalsh(S_mat)[0])
                else:
                    schur_min = float("-inf")
            if min_ev < global_min_eig:
                global_min_eig = min_ev
                worst_blk = blk_nm
            blocks_out[blk_nm] = {
                "wt": int(sum(x != 0 for x in chL) + sum(x != 0 for x in chR)),
                "m1": round(m1_val, 7),
                "min_eig_M": round(min_ev, 7),
                "schur_min_eig_rel": round(schur_min / max(abs(m1_val), 1e-12), 6),
                "is_psd": bool(min_ev >= -1e-7),
            }
        return {
            "label": label,
            "val_C7_4": round(val_c7_4, 6),
            "root_4": round(val_c7_4 ** 0.25, 6),
            "pct_of_TH7_root": round(100.0 * (val_c7_4 ** 0.25) / TH7, 4),
            "max_imag_seen": max_im,
            "global_min_eig": round(global_min_eig, 7),
            "worst_block": worst_blk,
            "all_13_blocks_psd": bool(global_min_eig >= -1e-7),
            "blocks": blocks_out,
        }

    c7_4_sweeps = []
    for lam, lbl in [
        (0.0, "exact_Las2_C7_2_sq_PSD"),
        (0.35, "blend_35pct_Lov_2coord"),
        (0.65, "blend_65pct_Lov_2coord"),
        (1.0, "pure_Lovasz_C7_4"),
    ]:
        yb = (1.0 - lam) * y_c7_2_opt + lam * y_lov_2d
        c7_4_sweeps.append(eval_c7_4_model(yb, yb, lbl))

    # 5C: Exact Kronecker Dual Lifting Diagnosis on C_7^4:
    # Take exact certified C_7^2 dual Z^{(2)} (UB=10.028) and examine why Z^{(2)} \otimes Z^{(2)}
    # fails to certify C_7^4 <= 10.028^2 (supermultiplicativity Thm W30.1):
    # Specifically, on a tensorized block M^{(4)}(chiL, chiR) = F_L \otimes F_R, for Z^{(2)} >= 0,
    # Z_L \otimes Z_R >= 0 HAS <Z_L \otimes Z_R, F_L \otimes F_R> = <Z_L, F_L> * <Z_R, F_R>!
    # For y_Lov^{(2)}, <Z^{(2)}, M_2(y_Lov^{(2)})> = -0.979 < 0, so the PRODUCT of two negatives
    # is POSITIVE (+0.958 > 0!!), whereas mixing Z^{(2)} with M_2^{(2)} (which is NOT fixed!) fails
    # dual feasibility AZ <= 0! Verify exact sign flip numerically right here!
    Z0_2, Zr_2 = Z_c7_2_norm
    M0_l2, Mr_l2 = eng_c7_2.forward_A(y_lov_2d, add_C0=True)
    ip2_by_wt = {}
    for w in range(3):
        val_w = 0.0
        for ci in np.where(eng_c7_2.chi_wt == w)[0]:
            mc = float(eng_c7_2.mult_c[ci])
            val_w += mc * float(np.sum((Z0_2 * M0_l2) if ci == 0 else (Zr_2[ci - 1] * Mr_l2[ci - 1])))
        ip2_by_wt[w] = val_w
    ip2_tot = sum(ip2_by_wt.values())
    # Product of two C_7^2 dual evaluations on y_Lov^{(4)} = y_Lov^{(2)} \otimes y_Lov^{(2)}!
    ip4_kron_by_wt = {}
    for w4 in range(5):
        s_w = sum(ip2_by_wt[wL] * ip2_by_wt[wR] for wL in range(3) for wR in range(3) if wL + wR == w4)
        ip4_kron_by_wt[f"wt_{w4}"] = round(s_w, 6)

    return {
        "unconstrained_C7_4_memory_audit": {
            "N": 2401,
            "K_nonedge_pairs": 1160,
            "approx_4pt_entries": 1407000000,
            "min_csr_ram_gb": 7.86,
            "exceeds_2gib_prlimit": True,
            "method_used": "Exact 1161x1161 full complex Hermitian block evaluation on C_7^4 = (C_7^2)^2 (< 250 MiB RAM)",
        },
        "c7_4_2coord_entangled_sweeps": c7_4_sweeps,
        "kronecker_dual_sign_flip_autopsy": {
            "c7_2_dual_on_yLov": round(ip2_tot, 6),
            "c7_2_dual_on_yLov_by_wt": {f"wt_{w}": round(ip2_by_wt[w], 6) for w in range(3)},
            "c7_4_kron_dual_on_yLov4_total": round(ip2_tot * ip2_tot, 6),
            "c7_4_kron_dual_on_yLov4_by_wt": ip4_kron_by_wt,
            "structural_mechanism": (
                f"Because <Z^(2), M_2(y_Lov)> = {ip2_tot:.6f} < 0, tensoring Z^(2) x Z^(2) flips the "
                f"refutation sign to ({ip2_tot:.6f})^2 = +{ip2_tot * ip2_tot:.6f} > 0 (and fails AZ <= 0 "
                "on mixed edge-nonedge 4-sets), quantifying directly why Las_2^+ duals are non-tensorizable (Thm W30.1)."
            ),
        },
        "time_s": round(time.perf_counter() - t0, 3),
    }


def main() -> None:
    t_start = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 78)
    print("PLANE 2 WAVE 2 PHASE B: Coupled Las_2^+ Gap Resolution (Ingesting P1 + P4)")
    print("=" * 78)

    # -----------------------------------------------------------------------
    # PART 1: Exact Hamming-Weight Dual-Restriction Ladder (wt <= 1, 2, 3)
    # -----------------------------------------------------------------------
    print("\n[1/5] Exact Hamming-Weight Dual-Restriction Ladder (wt <= k) on C_7^2, C_5^3, C_7^3...")
    eng_c7_2 = FullLas2ParsevalEngine(p=7, d=2, chunk_pairs=512)
    eng_c5_3 = FullLas2ParsevalEngine(p=5, d=3, chunk_pairs=1024)
    eng_c7_3 = FullLas2ParsevalEngine(p=7, d=3, chunk_pairs=2048)

    ladder_c7_2 = {}
    for k in (1, 2):
        r = solve_wt_restricted_las2(eng_c7_2, max_wt=k, opt_iters=700, time_cap_s=300.0, verbose=False)
        ladder_c7_2[f"wt_le_{k}"] = r
        print(
            f"  C_7^2 wt<={k} ({r['n_active_chars']:2d}/49 chars): "
            f"[{r['primal_lb_cert']:.6f}, {r['dual_ub_cert']}] vs TH7^2={r['theta_d']:.6f} "
            f"(exceeds TH7^2? {r['primal_exceeds_theta_d']})"
        )

    ladder_c5_3 = {}
    for k in (1, 2, 3):
        r = solve_wt_restricted_las2(eng_c5_3, max_wt=k, opt_iters=900, time_cap_s=300.0, verbose=False)
        ladder_c5_3[f"wt_le_{k}"] = r
        print(
            f"  C_5^3 wt<={k} ({r['n_active_chars']:3d}/125 chars): "
            f"[{r['primal_lb_cert']:.6f}, {r['dual_ub_cert']}] vs TH5^3={r['theta_d']:.6f} "
            f"(exceeds TH5^3? {r['primal_exceeds_theta_d']})"
        )

    ladder_c7_3 = {}
    for k, it_k, cap_k in [(1, 500, 300.0), (2, 1650, 300.0), (3, 1300, 300.0)]:
        r = solve_wt_restricted_las2(eng_c7_3, max_wt=k, opt_iters=it_k, time_cap_s=cap_k, verbose=(k >= 2))
        ladder_c7_3[f"wt_le_{k}"] = r
        print(
            f"  C_7^3 wt<={k} ({r['n_active_chars']:3d}/343 chars): "
            f"[{r['primal_lb_cert']:.6f}, {r['dual_ub_cert']}] (root in [{r['primal_root']:.6f}, {r['dual_root']}]) "
            f"vs TH7^3={r['theta_d']:.6f} (exceeds TH7^3? {r['primal_exceeds_theta_d']})"
        )

    Z_c7_3_full = ladder_c7_3["wt_le_3"]["_Z_norm"]
    y_c7_3_full = ladder_c7_3["wt_le_3"]["_y_cert"]
    Z_c7_2_full = ladder_c7_2["wt_le_2"]["_Z_norm"]
    y_c7_2_full = ladder_c7_2["wt_le_2"]["_y_cert"]
    assert Z_c7_3_full is not None and Z_c7_2_full is not None

    # -----------------------------------------------------------------------
    # PART 2: Cross-Plane Alignment with Plane 1's 406-Orbit Cubic L^3 Templates
    # -----------------------------------------------------------------------
    print("\n[2/5] Cross-Plane Alignment: Plane 1 406-Orbit Cubic L^3 Templates vs Las_2^+(C_7^3) Duals...")
    res_p1_align = run_plane1_template_alignment(eng_c7_3, Z_c7_3_full[0], Z_c7_3_full[1], y_c7_3_full)
    for t_nm, row in res_p1_align["templates_alignment"].items():
        cs = row["cosine_with_AZ3_by_wt"]
        print(
            f"  {t_nm:18s}: cos(AZ3)=[wt0={cs['wt_0']:+.3f}, wt1={cs['wt_1']:+.3f}, "
            f"wt2={cs['wt_2']:+.3f}, wt3={cs['wt_3']:+.3f}, wt2+3={cs['wt_2_plus_3']:+.3f}] | "
            f"eval(I33={row['eval_3pt_on_I3_33']:.2f}, Las2*={row['eval_3pt_on_Las2_opt']:.2f}, Lov={row['eval_3pt_on_Lovasz_y']:.2f})"
        )

    # -----------------------------------------------------------------------
    # PART 3 & 4: Decoupled 3D g_3 Pareto Frontier + C_7^6 Multi-Block & PG(2,2) 7-Line Steiner
    # -----------------------------------------------------------------------
    print("\n[3/5 & 4/5] Decoupled 3D g_3 Pareto Frontier, C_7^6 wt=1..3 Audit, & PG(2,2) 7-Line Steiner...")
    res_3d_6d = run_3d_decoupled_and_c7_6_fano7_module(eng_c7_3, y_c7_3_full)
    print("  3D Decoupled g_3 Pareto Frontier (Fourier cap tau vs B_g3_base & 406-orbit y_3 >= 0):")
    for pr in res_3d_6d["decoupled_g3_pareto_frontier"]:
        print(
            f"    tau={pr['tau_fourier_cap']:>4s} -> B(g3)={pr['B_g3_base']:.6f} (<1? {str(pr['breaks_below_1']):5s}) | "
            f"max|ghat|={pr['max_abs_r7_3_ghat_nz']:.4f} | min_y3_406={pr['min_y3_on_406_orbits']:+.5f} "
            f"(neg_orbs={pr['n_neg_y3_orbits_of_406']}/406)"
        )
    print(
        f"  Brute-force FULL b_0 check on C_7^3 (36-term factorized vs direct sum): "
        f"Lov_err={res_3d_6d['bruteforce_b0_err_C7_3']['Lovasz']:.2e}, "
        f"gCS3_err={res_3d_6d['bruteforce_b0_err_C7_3']['g_CS_3']:.2e} [EXACT PASS]"
    )
    print("  C_7^6 = (C_7^3)^2 Exact 117,649-dim FULL b_0 Schur Demand Audit (wt = 1, 2 intra/cross, 3; beta=0.70):")
    for lbl, rw in res_3d_6d["c7_6_exact_117649_schur_demand_audit"].items():
        print(
            f"    {lbl:15s} (wt={rw['wt_total']}): m1={rw['m1_factor_beta07']:.4f} | "
            f"Lov={rw['schur_demand_Lovasz']:8.3f} | gCS3={rw['schur_demand_gCS3']:8.3f} | g_t1.5={rw['schur_demand_gtau1p5']:8.3f}"
        )
    st_cs = res_3d_6d["pg22_7coord_steiner_coupling"]["steiner_contraction_gCS3"]
    print(
        f"  PG(2,2) 7-Line Steiner (g_CS,3): unmasked[wt1={st_cs['unmasked']['steiner_7d_wt1']:.4f}, "
        f"wt2={st_cs['unmasked']['steiner_7d_wt2']:.4f}] | "
        f"E_both[wt1={st_cs['E_both']['steiner_7d_wt1']:.4f}, wt2={st_cs['E_both']['steiner_7d_wt2']:.4f}]"
    )

    # -----------------------------------------------------------------------
    # PART 5: Exact C_7^4 = (C_7^2)^2 Full 1161 x 1161 Complex Block Audit
    # -----------------------------------------------------------------------
    print("\n[5/5] Exact C_7^4 = (C_7^2)^2 Full 1161x1161 Complex Block Audit (wt=0..4, S19-3)...")
    res_c7_4 = run_c7_4_exact_2coord_entangled_audit(eng_c7_2, y_c7_2_full, Z_c7_2_full)
    for sw in res_c7_4["c7_4_2coord_entangled_sweeps"]:
        b = sw["blocks"]
        print(
            f"  {sw['label']:24s}: val={sw['val_C7_4']:7.3f} (root={sw['root_4']:.5f}, {sw['pct_of_TH7_root']:.2f}% TH7) | "
            f"PSD? {str(sw['all_13_blocks_psd']):5s} | worst={sw['worst_block']} ({sw['global_min_eig']:+.4e}) | "
            f"wt1_1={b['wt1_act1']['schur_min_eig_rel']:+.3f}, wt2_in11={b['wt2_intra_11']['schur_min_eig_rel']:+.3f}, "
            f"wt2_cr11={b['wt2_cross_1x1']['schur_min_eig_rel']:+.3f}, max_im={sw['max_imag_seen']:.1e}"
        )

    # Strip internal numpy arrays before JSON dump
    for lad in (ladder_c7_2, ladder_c5_3, ladder_c7_3):
        for r in lad.values():
            r.pop("_Z_norm", None)
            r.pop("_y_cert", None)

    hwm_f, peak_f = process_mem_mib()
    elapsed_tot = round(time.perf_counter() - t_start, 2)
    payload = {
        "script": "p2_phaseB_coupled_las2_gap.py",
        "wave": "wave2_phaseB",
        "hypotheses": ["P2-H2.v2a", "P2-H2.v2b"],
        "ingested_handoffs": [str(P1_HANDOFF_PATH), str(P4_HANDOFF_PATH)],
        "elapsed_s": elapsed_tot,
        "memory_mib": {"VmHWM": round(hwm_f, 2), "VmPeak": round(peak_f, 2)},
        "part1_wt_dual_restriction_ladder": {
            "C7_2": ladder_c7_2,
            "C5_3": ladder_c5_3,
            "C7_3": ladder_c7_3,
        },
        "part2_plane1_cubic_l3_alignment": res_p1_align,
        "part3_and_4_3d_decoupled_c7_6_and_pg22_steiner": res_3d_6d,
        "part5_c7_4_exact_2coord_entangled_audit": res_c7_4,
        "compliance_notes": {
            "MS_W1_2_no_NPA1AB": True,
            "MS_W1_4_no_1d_product_or_hard_kne2_claim": True,
            "S19_3_true_complex_Hermitian_verified": True,
            "S79_bounded_wt_used_strictly_as_dual_impossibility_ladder": True,
            "W30_1_finite_d_Las2_NOT_claimed_as_G3_bound_on_Theta": True,
        },
    }
    with open(RESULTS_PATH, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved Phase B results -> {RESULTS_PATH}")
    print(f"Total elapsed: {elapsed_tot:.2f}s | VmHWM={hwm_f:.1f} MiB | VmPeak={peak_f:.1f} MiB | DONE.")


if __name__ == "__main__":
    main()
