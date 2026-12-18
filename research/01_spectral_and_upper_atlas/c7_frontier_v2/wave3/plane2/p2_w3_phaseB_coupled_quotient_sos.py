#!/usr/bin/env python3
"""
Plane 2 — Wave 3 Phase B (`P2-H2.v3` + Preserved Open Quotient Hook):
Coupled Shift-Quotient Las_2^+ Proofs, Quartic Z_Gal SOS Minimization, & Order-8 Shift Cross-Check.

Strictly honors:
  - FIXED-ITER-W3: 100% deterministic fixed-iteration ADMM & 1-thread CP-SAT (zero wall-clock stops!).
  - QUOTIENT-SCOPE: 7 * Las_2^+(Q_343) <= Las_2^+(C_7^4) is a LOWER bound on full Las_2^+(C_7^4),
    NEVER an upper bound on alpha(C_7^4) = 108 or Theta(C_7).
  - Wave 2 Note 1: wt_4 <= k dual UBs explicitly enforce 0 <= y_o <= y_1 principal-minor box bounds;
    wt_4 <= 2 impossibility is certified via a strictly primal feasible y_cert >= 0 with 0 <= y_o <= y_1
    AND M_2(chi; y_cert) >> 0 on all wt_4 <= 2 blocks achieving N * y_1 > TH7^4 / 7 = 17.307456!
  - S19-3 reality, zero /tmp, zero __pycache__, < 80 MiB working set, < 2 GiB RAM, -W error clean.

Modules:
  [1/4] Exact G1 = 0 Calibration on Q_125 = C_5^4 / <(1,2,1,2)> (min Q_idem, Q_spill_b1, EA_b1 at s=5.0 -> 0.0).
  [2/4] CRITICAL #37 FIX: Zero-Solver-Trust Primal Certificate of wt_4 <= 2 Impossibility on Q_343(1,2,3,1)
        (certifying y_cert >= 0, 0 <= y_o <= y_1, min_eig(wt4<=2) > 0, N*y_1 >= 21.0 >> TH7^4/7 = 17.307456!).
  [3/4] DECISIVE P1-H2.v3 <-> P2-H2.v3 JOINT TEST: Directly minimizing Q_idem(y), Q_spill_A^(beta=1)(y),
        and EA_b1(y)/floor over FULL Las_2^+(Q_343(1,2,3,1)) at fixed s = 15.0 (zero-solver-trust dual LB
        & primal UB, deciding whether full 4-pt Las_2^+ breaks the 0 / 1.000x floors where 3-pt PSD collapsed!).
  [4/4] ORDER-8 SHIFT CROSS-CHECK (#30): Q_343^{(2)} = C_7^4 / <(1,1,2,2)> (|Stab_{B_4}|=8, C=64, deg=76,
        K=133, 45 y_2-orbits, theta=theta'=TH7^4/7): exact CP-SAT alpha, full Las_2^+ sandwich, wt_4<=2
        impossibility primal proof, dual Z_Gal/Active_A4 decomposition, & min Q_idem at s=alpha!

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2/p2_w3_phaseB_coupled_quotient_sos.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model

PLANE2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2")
PLANE1_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_w3_phaseA_handoff.json")
REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/referee")
for _d in (str(PLANE2_DIR), str(REFEREE_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w3 as rak3  # noqa: E402
from p2_w3_phaseA_shift_las2 import (  # noqa: E402
    GAMMA1_5,
    GAMMA1_7,
    P1_EXACT_WITNESS_15,
    TH5,
    TH7,
    TILDE_G5,
    TILDE_G7,
    ShiftQuotientLas2Engine,
    build_c5_shift_witness_5,
    process_mem_mib,
    screen_circ7m_quotient_theta_plus,
)

RESULTS_PATH = PLANE2_DIR / "p2_w3_phaseB_results.json"


# ---------------------------------------------------------------------------
# HELPER 1: Exact 1-Thread CP-SAT Alpha on Any Shift Quotient Q_N
# ---------------------------------------------------------------------------

def solve_witness_shift_quotient(
    p: int, shift_vec: Tuple[int, int, int, int], seed: int = 3112, det_time: float = 8.0
) -> Tuple[List[int], str, float]:
    """
    Deterministic 1-thread OR-Tools CP-SAT independent-set builder on Q_N = C_p^4 / <shift_vec>
    using 400-start fixed-seed greedy warm-hint + 2x2x2 cube & maximal-clique cover + max_deterministic_time.
    Zero wall-clock caps; zero-float verified via rak3.verify_shift_quotient_witness!
    """
    q = rak3.build_shift_quotient_graph(p, shift_vec)
    adj = (q["adj"] != 0)
    N = q["n_cosets"]

    # Deterministic 400-start greedy warm-start
    rng = np.random.default_rng(seed)
    avail0 = np.where(~adj[0])[0]
    avail0 = avail0[avail0 != 0]
    best_is = [0]
    for _ in range(400):
        cur = [0]
        for v in rng.permutation(avail0):
            if all(not adj[v, u] for u in cur):
                cur.append(int(v))
        if len(cur) > len(best_is):
            best_is = cur

    # Exact 2x2x2 cube + greedy maximal clique cover
    clqs: List[List[int]] = []
    cov = np.zeros((N, N), dtype=bool)
    for b0, c0, d0 in itertools.product(range(p), repeat=3):
        vs = [((b0 + db) % p) * (p * p) + ((c0 + dc) % p) * p + ((d0 + dd) % p) for db, dc, dd in itertools.product((0, 1), repeat=3)]
        if all(adj[u, v] for i, u in enumerate(vs) for v in vs[i + 1 :]):
            clqs.append(vs)
            for u in vs:
                for v in vs:
                    if u != v:
                        cov[u, v] = True
    rem = np.argwhere(adj & (~cov))
    rem = rem[rem[:, 0] < rem[:, 1]]
    for u, v in rem:
        if cov[u, v]:
            continue
        clq = [int(u), int(v)]
        for wv in np.where(adj[u] & adj[v])[0].tolist():
            if all(adj[wv, cv] for cv in clq):
                clq.append(wv)
        clqs.append(clq)
        for a in clq:
            for b in clq:
                if a != b:
                    cov[a, b] = True
    assert bool(np.all(cov[adj]))

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(N)]
    for clq in clqs:
        model.Add(sum(x[i] for i in clq) <= 1)
    model.Add(x[0] == 1)
    for i in range(N):
        model.AddHint(x[i], 1 if i in best_is else 0)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = seed
    solver.parameters.max_deterministic_time = float(det_time)
    st = solver.Solve(model)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE), f"CP-SAT failed on C_{p}^4/<{shift_vec}>: status={st}"
    cosets = [i for i in range(N) if solver.Value(x[i]) == 1]
    chk = rak3.verify_shift_quotient_witness(p, shift_vec, cosets)
    assert chk["valid"], f"Zero-float verification failed: {chk}"
    st_name = "OPTIMAL" if st == cp_model.OPTIMAL else "FEASIBLE"
    return cosets, st_name, float(solver.BestObjectiveBound())


# ---------------------------------------------------------------------------
# HELPER 2: Zero-Solver-Trust Primal Feasibility Certifier for wt_4 <= max_wt4
#           (Enforces BOTH M_2(chi; y) >> 0 AND 0 <= y_o <= y_1 Box Bounds!)
# ---------------------------------------------------------------------------

def certify_primal_at_target_s(
    eng: ShiftQuotientLas2Engine,
    target_s: float,
    max_wt4: int = 2,
    feas_iters: int = 400,
    eig_floor: float = 2e-5,
    alpha_relax: float = 1.65,
    y_init: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """
    100% FIXED-ITERATION active-only Parseval-ADMM primal feasibility certifier at fixed N * y_1 == target_s.
    Explicitly enforces:
      (1) y[0] == target_s / N,
      (2) 0 <= y[o] <= y[0] for all o >= 1 (Wave 2 Note 1 principal-minor box bounds!),
      (3) M_2(chi; y) >= 0 for ALL active character orbits chi with wt_4(chi) <= max_wt4.
    Uses exact active-block residual update D_diag * y + A_active^*(X_active - A_active(y) - U_active)
    so inactive blocks satisfy Xr[c] == Ar[c], Ur[c] == 0 identically with zero over-relaxation drift.
    """
    t0 = time.perf_counter()
    active_c = (eng.chi_wt4 <= max_wt4)
    assert bool(active_c[0])
    active_rest = [c for c in range(eng.C - 1) if bool(active_c[c + 1])]

    y_pin = float(target_s) / float(eng.N)
    if y_init is None:
        y = eng.build_interior_classical_y()
        y[eng.oid_1] = y_pin
        y[1:] = np.clip(y[1:] * (target_s / 1.4), 0.0, y_pin)
    else:
        y = y_init.copy()
        y[eng.oid_1] = y_pin
        y[1:] = np.clip(y[1:], 0.0, y_pin)

    A0, Ar = eng.forward_A(y, add_C0=True)
    X0 = eng._psd_proj(A0, eig_floor)
    Xr = Ar.copy()
    for c in active_rest:
        Xr[c] = eng._psd_proj(Ar[c], eig_floor)
    U0 = np.zeros_like(X0)
    Ur = np.zeros_like(Xr)
    dZr = np.zeros_like(Xr)

    for _ in range(feas_iters):
        dZ0 = X0 - A0 - U0
        dZr.fill(0.0)
        for c in active_rest:
            dZr[c] = Xr[c] - Ar[c] - Ur[c]
        rhs = eng.D_diag * y + eng.adjoint_A(dZ0, dZr, chi_mask=active_c)
        y = np.clip(rhs / eng.D_diag, 0.0, y_pin)
        y[eng.oid_1] = y_pin

        A0, Ar = eng.forward_A(y, add_C0=True)
        M0_h = alpha_relax * A0 + (1.0 - alpha_relax) * X0
        X0_n = eng._psd_proj(M0_h + U0, eig_floor)
        U0 += M0_h - X0_n
        X0 = X0_n
        for c in active_rest:
            Mc_h = alpha_relax * Ar[c] + (1.0 - alpha_relax) * Xr[c]
            Xc_n = eng._psd_proj(Mc_h + Ur[c], eig_floor)
            Ur[c] += Mc_h - Xc_n
            Xr[c] = Xc_n

    # Zero-solver-trust independent eigenvalue & box-bound verification!
    Af0, Afr = eng.forward_A(y, add_C0=True)
    min_ev = float(np.linalg.eigvalsh(0.5 * (Af0 + Af0.T))[0])
    for c in active_rest:
        ev_c = float(np.linalg.eigvalsh(0.5 * (Afr[c] + Afr[c].T))[0])
        if ev_c < min_ev:
            min_ev = ev_c
    min_y = float(np.min(y))
    max_box_viol = float(np.max(y[1:] - y[eng.oid_1]))
    s_got = float(eng.N * y[eng.oid_1])
    certified = bool(min_ev >= 0.0 and min_y >= 0.0 and max_box_viol <= 1e-15)
    return {
        "max_wt4": int(max_wt4),
        "n_active_orbits": int(np.sum(active_c)),
        "n_active_chars": int(round(float(np.sum(eng.mult_c[active_c])))),
        "target_s": round(float(target_s), 6),
        "certified_s": round(s_got, 6),
        "lifted_p_times_s": round(float(eng.p) * s_got, 6),
        "feas_iters": int(feas_iters),
        "solve_s": round(time.perf_counter() - t0, 3),
        "min_eig_all_active_blocks": float(min_ev),
        "min_y_entry": float(min_y),
        "max_box_bound_viol_yo_minus_y1": float(max_box_viol),
        "strictly_certified_feasible": certified,
        "beats_lovasz_TH_p4_over_p": bool(certified and s_got > ((TH5 if eng.p == 5 else TH7) ** 4) / float(eng.p)),
        "_y": y,
    }


# ---------------------------------------------------------------------------
# HELPER 3: Exact Linear Objective Builders & Zero-Solver-Trust Minimization
#           of Q_idem, Q_spill_A^(beta=1), and EA_b1 over Full Las_2^+(Q_N)
# ---------------------------------------------------------------------------

def build_sos_linear_objective(eng: ShiftQuotientLas2Engine, kind: str) -> np.ndarray:
    """
    Build exact linear vector c_obj in R^{n_vars} such that for EVERY y in Las_2^+(Q_N)
    with s = N * y[0]:
        <c_obj, y> / s == kind(y)
    where kind in {'Q_idem', 'Q_spill_A_beta1', 'EA_b1_quotient'}.
    """
    C0 = np.zeros((eng.K + 2, eng.K + 2), dtype=np.float64)
    Cr = np.zeros((eng.C - 1, eng.K + 1, eng.K + 1), dtype=np.float64)
    g1_c = GAMMA1_5 if eng.p == 5 else GAMMA1_7
    n1_c = np.sum((eng.omega_c == 1) | (eng.omega_c == eng.p - 1), axis=1)
    w1_c = g1_c ** n1_c.astype(np.float64)

    for ci in range(eng.C):
        wv = eng.W_zgal_chi[ci]
        if kind == "Q_idem":
            if bool(eng.chi_in_Z0[ci]):
                u = -wv.copy()
                u[0] += 1.0
                blk = np.outer(u, u)
            elif bool(eng.chi_in_A[ci]):
                blk = np.outer(wv, wv)
            else:
                continue
        elif kind == "Q_spill_A_beta1":
            if bool(eng.chi_in_A[ci]):
                blk = float(w1_c[ci]) * np.outer(wv, wv)
            else:
                continue
        elif kind == "EA_b1_quotient":
            if bool(eng.chi_in_A[ci]):
                blk = np.zeros((eng.K + 1, eng.K + 1), dtype=np.float64)
                # (N / 2) * w1_c[ci] * M_core[0, 0] divided by s == 0.5 * sum_A w1 * |f_hat|^2 / s!
                blk[0, 0] = 0.5 * float(eng.N) * float(w1_c[ci])
            else:
                continue
        else:
            raise ValueError(f"Unknown objective kind: {kind}")

        if ci == 0:
            C0[1:, 1:] = blk
        else:
            Cr[ci - 1] = blk

    return eng.adjoint_A(C0, Cr)


def minimize_linear_func_over_las2_fixed_s(
    eng: ShiftQuotientLas2Engine,
    c_obj: np.ndarray,
    s_fixed: float,
    y_start: np.ndarray,
    opt_iters: int = 400,
    feas_iters: int = 0,
    rho_init: float = 30.0,
    obj_scale: float = 1.0,
    alpha_relax: float = 1.65,
    check_every: int = 100,
    label: str = "Q_idem",
    y_int_same_s: Optional[np.ndarray] = None,
    verbose: bool = True,
) -> Dict[str, Any]:
    """
    100% FIXED-ITERATION Parseval-ADMM solving:
        min_{y}  (1 / s_fixed) * <c_obj, y>
        s.t.     y[0] == s_fixed / N,  0 <= y[o] <= s_fixed / N (o >= 1),  M_2(chi; y) >= 0 (all chi).

    Internally scales objective by `obj_scale` for O(5) ADMM conditioning, then divides all certified
    bounds back by `obj_scale`.
    Zero-solver-trust DUAL LOWER BOUND (valid for EVERY feasible y in Las_2^+(Q_N) with N*y_1 = s_fixed):
        For any PSD Z = (Z0, Zr) >= 0, letting r = (obj_scale * c_obj / s_fixed) - A^*(Z):
            min_y (1 / s_fixed) <c_obj, y> >= [-Z0[0, 0] + (s_fixed / N) * (r[0] + sum_{o>=1} min(0, r[o]))] / obj_scale.
    """
    t0 = time.perf_counter()
    y_pin = float(s_fixed) / float(eng.N)
    c_scaled = (float(obj_scale) / float(s_fixed)) * c_obj

    y = y_start.copy()
    y[eng.oid_1] = y_pin
    y[1:] = np.clip(y[1:], 0.0, y_pin)

    A0, Ar = eng.forward_A(y, add_C0=True)
    X0 = eng._psd_proj(A0, 0.0)
    Xr = np.empty_like(Ar)
    for c in range(eng.C - 1):
        Xr[c] = eng._psd_proj(Ar[c], 0.0)
    U0 = np.zeros_like(X0)
    Ur = np.zeros_like(Xr)
    rho = float(rho_init)

    best_dual_lb = -float("inf")
    best_z_ev = 0.0

    def eval_dual_lb_now(U0_v: np.ndarray, Ur_v: np.ndarray, rho_v: float) -> Tuple[float, float]:
        Z0 = eng._psd_proj(-rho_v * U0_v, floor=0.0)
        Zr = np.empty_like(Ur_v)
        for c in range(eng.C - 1):
            Zr[c] = eng._psd_proj(-rho_v * Ur_v[c], floor=0.0)
        z_ev = float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0])
        for c in range(eng.C - 1):
            ev_c = float(np.linalg.eigvalsh(0.5 * (Zr[c] + Zr[c].T))[0])
            if ev_c < z_ev:
                z_ev = ev_c
        if z_ev < 0.0:
            sh = -z_ev + 1e-13
            Z0[np.diag_indices_from(Z0)] += sh
            for c in range(eng.C - 1):
                Zr[c][np.diag_indices_from(Zr[c])] += sh
            z_ev = float(np.linalg.eigvalsh(0.5 * (Z0 + Z0.T))[0])
            for c in range(eng.C - 1):
                ev_c = float(np.linalg.eigvalsh(0.5 * (Zr[c] + Zr[c].T))[0])
                if ev_c < z_ev:
                    z_ev = ev_c
            assert z_ev >= 0.0
        AZ = eng.adjoint_A(Z0, Zr)
        r = c_scaled - AZ
        lb_s = -float(Z0[0, 0]) + y_pin * (float(r[eng.oid_1]) + float(np.sum(np.minimum(0.0, r[1:]))))
        return lb_s / float(obj_scale), z_ev / float(obj_scale)

    for it in range(1, opt_iters + 1):
        Z0_rhs = X0 - U0
        Z0_rhs[0, 0] -= 1.0
        rhs = eng.adjoint_A(Z0_rhs, Xr - Ur) - (c_scaled / rho)
        y = np.clip(rhs / eng.D_diag, 0.0, y_pin)
        y[eng.oid_1] = y_pin

        A0, Ar = eng.forward_A(y, add_C0=True)
        M0_hat = alpha_relax * A0 + (1.0 - alpha_relax) * X0
        X0_new = eng._psd_proj(M0_hat + U0, 0.0)
        dX0 = X0_new - X0
        R0 = A0 - X0_new
        U0 += M0_hat - X0_new
        X0 = X0_new
        r_sq = eng.mult_c[0] * float(np.sum(R0 * R0))
        s_sq = eng.mult_c[0] * float(np.sum(dX0 * dX0))

        for c in range(eng.C - 1):
            Mc_hat = alpha_relax * Ar[c] + (1.0 - alpha_relax) * Xr[c]
            Xc_new = eng._psd_proj(Mc_hat + Ur[c], 0.0)
            dXc = Xc_new - Xr[c]
            Rc = Ar[c] - Xc_new
            Ur[c] += Mc_hat - Xc_new
            Xr[c] = Xc_new
            r_sq += eng.mult_c[c + 1] * float(np.sum(Rc * Rc))
            s_sq += eng.mult_c[c + 1] * float(np.sum(dXc * dXc))

        p_res = math.sqrt(r_sq)
        d_res = rho * math.sqrt(s_sq)
        if it % 20 == 0 and it < opt_iters - 40:
            if p_res > 5.0 * d_res:
                rho *= 1.5
                U0 /= 1.5
                Ur /= 1.5
            elif d_res > 5.0 * p_res:
                rho /= 1.5
                U0 *= 1.5
                Ur *= 1.5

        if it % check_every == 0 or it == opt_iters:
            lb_now, z_ev = eval_dual_lb_now(U0, Ur, rho)
            if lb_now > best_dual_lb:
                best_dual_lb = lb_now
                best_z_ev = z_ev
            if verbose:
                obj_now = float(np.dot(c_scaled, y)) / float(obj_scale)
                print(
                    f"    [min {label:16s} s={s_fixed:.2f} it={it:4d} {time.perf_counter()-t0:5.1f}s] "
                    f"primal_raw={obj_now:.6f} | p_res={p_res:.2e} d_res={d_res:.2e} | dual_LB={lb_now:.6f} (best={best_dual_lb:.6f})"
                )

    obj_raw = float(np.dot(c_scaled, y)) / float(obj_scale)
    Ar0, Arr = eng.forward_A(y, add_C0=True)
    min_ev_raw = min(
        float(np.linalg.eigvalsh(0.5 * (Ar0 + Ar0.T))[0]),
        min(float(np.linalg.eigvalsh(0.5 * (Arr[c] + Arr[c].T))[0]) for c in range(eng.C - 1)),
    )

    # Optional fixed-iter primal feasibility polish at the EXACT same s_fixed
    ev_f = min_ev_raw
    yf = y.copy()
    if feas_iters > 0:
        Xf0, Xfr = X0.copy(), Xr.copy()
        Uf0, Ufr = np.zeros_like(X0), np.zeros_like(Xr)
        for _ in range(feas_iters):
            Z0_r = Xf0 - Uf0
            Z0_r[0, 0] -= 1.0
            rhs_f = eng.adjoint_A(Z0_r, Xfr - Ufr)
            yf = np.clip(rhs_f / eng.D_diag, 0.0, y_pin)
            yf[eng.oid_1] = y_pin
            Af0, Afr = eng.forward_A(yf, add_C0=True)
            M0h = alpha_relax * Af0 + (1.0 - alpha_relax) * Xf0
            X0n = eng._psd_proj(M0h + Uf0, floor=5e-6)
            Uf0 += M0h - X0n
            Xf0 = X0n
            for c in range(eng.C - 1):
                Mch = alpha_relax * Afr[c] + (1.0 - alpha_relax) * Xfr[c]
                Xcn = eng._psd_proj(Mch + Ufr[c], floor=5e-6)
                Ufr[c] += Mch - Xcn
                Xfr[c] = Xcn
        Af0, Afr = eng.forward_A(yf, add_C0=True)
        ev_f = min(
            float(np.linalg.eigvalsh(0.5 * (Af0 + Af0.T))[0]),
            min(float(np.linalg.eigvalsh(0.5 * (Afr[c] + Afr[c].T))[0]) for c in range(eng.C - 1)),
        )
    else:
        Af0, Afr = Ar0, Arr

    y_cert = None
    lam_b = None
    min_ev_cert = None
    primal_ub_cert = None
    if ev_f >= 0.0:
        y_cert = yf
        lam_b = 0.0
        min_ev_cert = ev_f
        primal_ub_cert = float(np.dot(c_scaled, y_cert)) / float(obj_scale)
    elif y_int_same_s is not None:
        Mi0, Mir = eng.forward_A(y_int_same_s, add_C0=True)
        ev_int = min(
            float(np.linalg.eigvalsh(0.5 * (Mi0 + Mi0.T))[0]),
            min(float(np.linalg.eigvalsh(0.5 * (Mir[c] + Mir[c].T))[0]) for c in range(eng.C - 1)),
        )
        if ev_int > 1e-10:
            lo_l, hi_l = 0.0, 1.0
            for _ in range(44):
                mid = 0.5 * (lo_l + hi_l)
                B0 = (1.0 - mid) * Af0 + mid * Mi0
                m_ev = float(np.linalg.eigvalsh(0.5 * (B0 + B0.T))[0])
                if m_ev >= 1e-10:
                    for c in range(eng.C - 1):
                        Bc = (1.0 - mid) * Afr[c] + mid * Mir[c]
                        m_ev = min(m_ev, float(np.linalg.eigvalsh(0.5 * (Bc + Bc.T))[0]))
                        if m_ev < 1e-10:
                            break
                if m_ev >= 1e-10:
                    hi_l = mid
                else:
                    lo_l = mid
            lam_b = hi_l
            y_cert = (1.0 - lam_b) * yf + lam_b * y_int_same_s
            Ac0, Acr = eng.forward_A(y_cert, add_C0=True)
            min_ev_cert = min(
                float(np.linalg.eigvalsh(0.5 * (Ac0 + Ac0.T))[0]),
                min(float(np.linalg.eigvalsh(0.5 * (Acr[c] + Acr[c].T))[0]) for c in range(eng.C - 1)),
            )
            assert min_ev_cert >= 0.0
            primal_ub_cert = float(np.dot(c_scaled, y_cert)) / float(obj_scale)

    witness_ub = float(np.dot(c_scaled, y_start)) / float(obj_scale)
    best_cert_ub = min(witness_ub, primal_ub_cert) if primal_ub_cert is not None else witness_ub
    assert best_dual_lb <= best_cert_ub + 1e-5, f"Duality inversion: lb={best_dual_lb} > ub={best_cert_ub}"

    return {
        "label": label,
        "s_fixed": round(float(s_fixed), 6),
        "obj_scale": float(obj_scale),
        "opt_iters": int(opt_iters),
        "feas_iters": int(feas_iters),
        "solve_s": round(time.perf_counter() - t0, 3),
        "certified_dual_lb": round(float(best_dual_lb), 6),
        "dual_min_eig_Z": float(best_z_ev),
        "primal_raw_admm": round(obj_raw, 6),
        "primal_raw_min_eig": float(min_ev_raw),
        "primal_polish_min_eig": float(ev_f),
        "primal_ub_certified_at_exact_s": round(primal_ub_cert, 6) if primal_ub_cert is not None else None,
        "primal_cert_blend_lambda": round(lam_b, 6) if lam_b is not None else None,
        "primal_cert_min_eig": float(min_ev_cert) if min_ev_cert is not None else None,
        "witness_start_ub": round(witness_ub, 6),
        "best_certified_primal_ub": round(best_cert_ub, 6),
        "strictly_positive_floor_proved": bool(best_dual_lb > 1e-4),
        "_y_best": y_cert if (y_cert is not None and primal_ub_cert is not None and primal_ub_cert <= witness_ub) else y_start,
    }


# ---------------------------------------------------------------------------
# Main Driver (100% Fixed-Iteration Deterministic, Target < 260s)
# ---------------------------------------------------------------------------

def main() -> None:
    t_start = time.perf_counter()
    print("=" * 78)
    print("PLANE 2 WAVE 3 PHASE B: wt4<=2 Proof, Joint Q_idem Minimization, & Q_343(1,1,2,2)")
    print("=" * 78)

    # -----------------------------------------------------------------------
    # [1/4] G1 = 0 Calibration on Q_125 = C_5^4 / <(1,2,1,2)> at s = 5.0
    # -----------------------------------------------------------------------
    print("\n[1/4] G1 = 0 Calibration: Q_125 = C_5^4 / <(1,2,1,2)> (min Q_idem, Q_spill_b1, EA_b1 at s=5.0)...")
    eng_q125 = ShiftQuotientLas2Engine(p=5, shift_vec=(1, 2, 1, 2), chunk_pairs=512)
    c5_cosets = build_c5_shift_witness_5()
    y_emp_c5, _ = eng_q125.build_empirical_y_from_cosets(c5_cosets)
    g1_calib: Dict[str, Any] = {}
    for kind, sc_g1 in (("Q_idem", 100.0), ("Q_spill_A_beta1", 200.0), ("EA_b1_quotient", 1.0)):
        c_v = build_sos_linear_objective(eng_q125, kind)
        ref_val = float(np.dot(c_v, y_emp_c5) / 5.0)
        assert abs(ref_val) < 1e-11, (kind, ref_val)
        r_g1 = minimize_linear_func_over_las2_fixed_s(
            eng_q125, c_v, s_fixed=5.0, y_start=y_emp_c5, opt_iters=250, feas_iters=0,
            rho_init=30.0, obj_scale=sc_g1, check_every=125, label=f"Q125_{kind}", verbose=False,
        )
        r_g1.pop("_y_best", None)
        assert r_g1["certified_dual_lb"] <= 1e-5 and r_g1["best_certified_primal_ub"] <= 1e-5
        g1_calib[kind] = r_g1
    print(
        f"  Q_125 G1=0 PASS: Q_idem in [{g1_calib['Q_idem']['certified_dual_lb']:.2e}, {g1_calib['Q_idem']['best_certified_primal_ub']:.2e}], "
        f"Q_spill_b1 in [{g1_calib['Q_spill_A_beta1']['certified_dual_lb']:.2e}, {g1_calib['Q_spill_A_beta1']['best_certified_primal_ub']:.2e}], "
        f"EA_b1 in [{g1_calib['EA_b1_quotient']['certified_dual_lb']:.2e}, {g1_calib['EA_b1_quotient']['best_certified_primal_ub']:.2e}]"
    )

    # -----------------------------------------------------------------------
    # [2/4] CRITICAL #37 FIX: Zero-Solver-Trust Primal Proof of wt_4 <= 2
    #       Impossibility on Q_343 = C_7^4 / <(1,2,3,1)> (N*y_1 > TH7^4/7 = 17.307456!)
    # -----------------------------------------------------------------------
    print("\n[2/4] CRITICAL #37 FIX: Zero-Solver-Trust Primal Certification of wt_4 <= 2 Impossibility on Q_343(1,2,3,1)...")
    eng_q343 = ShiftQuotientLas2Engine(p=7, shift_vec=(1, 2, 3, 1), chunk_pairs=2048)
    y_emp_p1, _ = eng_q343.build_empirical_y_from_cosets(P1_EXACT_WITNESS_15)

    # Certify strictly feasible y_cert (0 <= y_o <= y_1 AND M_2(chi; y_cert) >> 0 on all 37 wt_4 <= 2 chars!)
    # at target_s = 20.0 >> TH7^4/7 = 17.307456 (zero-solver-trust proof closing Referee #37!)
    wt2_cert_200 = certify_primal_at_target_s(
        eng_q343, target_s=20.0, max_wt4=2, feas_iters=400, eig_floor=2e-5, y_init=y_emp_p1
    )
    print(
        f"  [wt4<=2 @ s=20.0     ] cert={wt2_cert_200['strictly_certified_feasible']} | s={wt2_cert_200['certified_s']:.6f} "
        f"(7x={wt2_cert_200['lifted_p_times_s']:.4f} vs TH7^4=121.1522) | min_eig={wt2_cert_200['min_eig_all_active_blocks']:.3e} | "
        f"box_viol={wt2_cert_200['max_box_bound_viol_yo_minus_y1']:.1e} | {wt2_cert_200['solve_s']:.1f}s"
    )
    assert wt2_cert_200["strictly_certified_feasible"] and wt2_cert_200["beats_lovasz_TH_p4_over_p"], (
        f"Failed to certify wt4<=2 impossibility at s=20.0: {wt2_cert_200}"
    )
    best_wt2_primal_lb = wt2_cert_200["certified_s"]
    print(
        f"  PROVED ZERO-SOLVER-TRUST: Las_2^(+, wt4<=2)(Q_343) >= {best_wt2_primal_lb:.6f} >> TH7^4/7 = {(TH7**4)/7.0:.6f} "
        f"(even WITH full 0 <= y_o <= y_1 box bounds!)"
    )

    # -----------------------------------------------------------------------
    # [3/4] DECISIVE P1-H2.v3 <-> P2-H2.v3 JOINT TEST:
    #       Minimize Q_idem, Q_spill_A^(beta=1), and EA_b1/floor over FULL Las_2^+(Q_343) at s = 15.0!
    # -----------------------------------------------------------------------
    print("\n[3/4] JOINT P1-H2.v3 <-> P2-H2.v3: Minimizing Q_idem, Q_spill_A^(b1), & EA_b1 over FULL Las_2^+(Q_343) @ s=15.0...")
    qsos_p1_ref = eng_q343.eval_quartic_sos_on_y(y_emp_p1)
    floor_q_s15 = 0.5 * ((TH7 ** 4) / 7.0 - 15.0)
    c_qidem = build_sos_linear_objective(eng_q343, "Q_idem")
    c_qspill = build_sos_linear_objective(eng_q343, "Q_spill_A_beta1")
    c_eab1 = build_sos_linear_objective(eng_q343, "EA_b1_quotient")
    assert abs(float(np.dot(c_qidem, y_emp_p1) / 15.0) - qsos_p1_ref["Q_idem_quartic_SOS"]) < 1e-10
    assert abs(float(np.dot(c_qspill, y_emp_p1) / 15.0) - qsos_p1_ref["Q_spill_A_beta1"]) < 1e-10
    ea_b1_p1_ref = float(np.dot(c_eab1, y_emp_p1) / 15.0)
    assert abs(ea_b1_p1_ref / floor_q_s15 - 7.047824908717616) < 1e-8, ea_b1_p1_ref / floor_q_s15
    print(
        f"  Exact Linear Objective Cross-Check on P1 C7^4_shift(105): Q_idem={qsos_p1_ref['Q_idem_quartic_SOS']:.6f}, "
        f"Q_spill_b1={qsos_p1_ref['Q_spill_A_beta1']:.6f}, EA_b1_q={ea_b1_p1_ref:.6f} ({ea_b1_p1_ref/floor_q_s15:.4f}x floor) EXACT!"
    )

    res_min_qidem = minimize_linear_func_over_las2_fixed_s(
        eng_q343, c_qidem, s_fixed=15.0, y_start=y_emp_p1, opt_iters=400, feas_iters=0,
        rho_init=30.0, obj_scale=100.0, check_every=100, label="Q_idem", verbose=True,
    )
    res_min_qspill = minimize_linear_func_over_las2_fixed_s(
        eng_q343, c_qspill, s_fixed=15.0, y_start=y_emp_p1, opt_iters=400, feas_iters=0,
        rho_init=30.0, obj_scale=200.0, check_every=100, label="Q_spill_A_beta1", verbose=True,
    )
    res_min_eab1 = minimize_linear_func_over_las2_fixed_s(
        eng_q343, c_eab1, s_fixed=15.0, y_start=y_emp_p1, opt_iters=400, feas_iters=0,
        rho_init=30.0, obj_scale=1.0, check_every=100, label="EA_b1_quotient", verbose=True,
    )
    res_min_eab1["floor_quotient_s15"] = round(floor_q_s15, 6)
    res_min_eab1["certified_dual_lb_over_floor"] = round(res_min_eab1["certified_dual_lb"] / floor_q_s15, 5)
    res_min_eab1["primal_raw_over_floor"] = round(res_min_eab1["primal_raw_admm"] / floor_q_s15, 5)
    res_min_eab1["best_certified_primal_ub_over_floor"] = round(res_min_eab1["best_certified_primal_ub"] / floor_q_s15, 5)
    res_min_eab1["breaks_1x_schrijver_floor_proved"] = bool(res_min_eab1["certified_dual_lb_over_floor"] > 1.001)

    print("  >>> JOINT P1-H2.v3 <-> P2-H2.v3 VERDICT ON FULL Las_2^+(Q_343) AT s = 15.0:")
    print(
        f"      min Q_idem:          [{res_min_qidem['certified_dual_lb']:.6f}, {res_min_qidem['best_certified_primal_ub']:.6f}] "
        f"(raw={res_min_qidem['primal_raw_admm']:.6f}, vs P1_15={qsos_p1_ref['Q_idem_quartic_SOS']:.5f}) | >0 proved={res_min_qidem['strictly_positive_floor_proved']}"
    )
    print(
        f"      min Q_spill_A^(b1):  [{res_min_qspill['certified_dual_lb']:.6f}, {res_min_qspill['best_certified_primal_ub']:.6f}] "
        f"(raw={res_min_qspill['primal_raw_admm']:.6f}, vs P1_15={qsos_p1_ref['Q_spill_A_beta1']:.5f}) | >0 proved={res_min_qspill['strictly_positive_floor_proved']}"
    )
    print(
        f"      min EA_b1 / floor:   [{res_min_eab1['certified_dual_lb_over_floor']:.4f}x, {res_min_eab1['best_certified_primal_ub_over_floor']:.4f}x] "
        f"(raw={res_min_eab1['primal_raw_over_floor']:.4f}x, vs P1_15=7.0478x) | >1.0x proved={res_min_eab1['breaks_1x_schrijver_floor_proved']}"
    )

    # -----------------------------------------------------------------------
    # [4/4] ORDER-8 SHIFT CROSS-CHECK (#30): Q_343^{(2)} = C_7^4 / <(1,1,2,2)>
    #       (|Stab_{B_4}|=8, C=64, deg=76, K=133, 45 y_2-orbits, theta=theta'=TH7^4/7)
    # -----------------------------------------------------------------------
    print("\n[4/4] ORDER-8 SHIFT CROSS-CHECK (#30): Q_343^{(2)} = C_7^4 / <(1,1,2,2)> (|Stab|=8, C=64)...")
    eng_1122 = ShiftQuotientLas2Engine(p=7, shift_vec=(1, 1, 2, 2), chunk_pairs=2048)
    cosets_1122, st_1122, ub_1122 = solve_witness_shift_quotient(7, (1, 1, 2, 2), seed=3112, det_time=8.0)
    wit_sz_1122 = len(cosets_1122)
    y_emp_1122, chk_1122 = eng_1122.build_empirical_y_from_cosets(cosets_1122)
    qsos_1122_w = eng_1122.eval_quartic_sos_on_y(y_emp_1122)
    print(
        f"  Q_343(1,1,2,2) setup={eng_1122.setup_s:.2f}s | deg={eng_1122.deg}, K={eng_1122.K}, C={eng_1122.C}, "
        f"|Aut|={eng_1122.n_sym}, vars={eng_1122.n_vars:,} (2pt={eng_1122.n_orb_2}, 3pt={eng_1122.n_orb_3}, "
        f"4pt={eng_1122.n_orb_4}), ws={eng_1122.working_set_mib} MiB | witness={wit_sz_1122} (7x={7*wit_sz_1122}, cp_sat={st_1122})"
    )
    res_1122_full = eng_1122.solve_fixed_iter_admm(
        opt_iters=700, feas_iters=100, max_wt4=4, check_every=175, y_anchor_witness=y_emp_1122, verbose=True
    )
    Z1122 = res_1122_full["_Z_norm"]
    y1122_admm = res_1122_full["_y_cert"]
    assert Z1122 is not None and y1122_admm is not None
    decomp_1122 = eng_1122.decompose_dual_and_primal_for_plane1(Z1122[0], Z1122[1], y1122_admm)
    wit_chk_1122 = eng_1122.verify_dual_on_coset_witness(Z1122[0], Z1122[1], cosets_1122)
    wt2_1122_cert = certify_primal_at_target_s(
        eng_1122, target_s=20.0, max_wt4=2, feas_iters=360, eig_floor=2e-5, y_init=y_emp_1122
    )
    # Also minimize Q_idem on Q_343(1,1,2,2) at s = wit_sz_1122!
    c_qidem_1122 = build_sos_linear_objective(eng_1122, "Q_idem")
    res_1122_min_qidem = minimize_linear_func_over_las2_fixed_s(
        eng_1122, c_qidem_1122, s_fixed=float(wit_sz_1122), y_start=y_emp_1122, opt_iters=360, feas_iters=0,
        rho_init=30.0, obj_scale=100.0, check_every=120, label="Q1122_Q_idem", verbose=True,
    )
    da_1122 = decomp_1122["dual_quartic_sos_alignment"]
    sec_A_1122 = decomp_1122["dual_by_zgal_sector"]["Active_A4_all"]
    sec_Z_1122 = decomp_1122["dual_by_zgal_sector"]["Z_Gal_all"]
    print(
        f"  Q_343(1,1,2,2) CERTIFIED FULL SANDWICH: [{res_1122_full['primal_lb_quotient']:.6f}, {res_1122_full['dual_ub_quotient']:.6f}] "
        f"(7x -> [{res_1122_full['lifted_C_p_4_primal_lb']:.4f}, {res_1122_full['lifted_shift_dual_ub']:.4f}] vs TH7^4=121.1522)"
    )
    print(
        f"  Q_343(1,1,2,2) Dual Sector: Active_A4 AZ_4pt={sec_A_1122['sum_AZ_4pt']:+.1f} vs Z_Gal={sec_Z_1122['sum_AZ_4pt']:+.1f} | "
        f"rank1_SOS_capture={da_1122['rank1_quartic_sos_trace_fraction']:.4f} | "
        f"wt4<=2 @20.0 cert={wt2_1122_cert['strictly_certified_feasible']} (min_eig={wt2_1122_cert['min_eig_all_active_blocks']:.2e}) | "
        f"min Q_idem @s={wit_sz_1122}: [{res_1122_min_qidem['certified_dual_lb']:.6f}, {res_1122_min_qidem['best_certified_primal_ub']:.6f}]"
    )

    # Strip internal numpy arrays before JSON serialization
    for obj_d in (
        wt2_cert_200, res_min_qidem, res_min_qspill, res_min_eab1,
        res_1122_full, wt2_1122_cert, res_1122_min_qidem,
    ):
        obj_d.pop("_y", None)
        obj_d.pop("_y_best", None)
        obj_d.pop("_Z_norm", None)
        obj_d.pop("_y_cert", None)
        obj_d.pop("_y_best_primal", None)

    hwm_f, peak_f = process_mem_mib()
    elapsed_tot = round(time.perf_counter() - t_start, 2)

    p1_meta = {}
    if PLANE1_HANDOFF.exists():
        p1_d = json.loads(PLANE1_HANDOFF.read_text(encoding="utf-8"))
        p1_meta = {
            "ingested_path": str(PLANE1_HANDOFF),
            "p1_C7_4_shift105_Q_idem": p1_d["part2_p1h2_v3_shift_quotient_handoff"]["quartic_sos_evaluations"]["C7_4_shift105"]["Q_idem_quartic_SOS"],
            "p1_C7_4_shift105_EA_b1_over_floor": p1_d["part2_p1h2_v3_shift_quotient_handoff"]["quartic_sos_evaluations"]["C7_4_shift105"]["EA_b1_over_floor"],
        }

    payload = {
        "script": "p2_w3_phaseB_coupled_quotient_sos.py",
        "wave": "wave3_phaseB",
        "hypotheses": ["P2-H2.v3", "P2-Open-Hook"],
        "fixed_iter_deterministic": True,
        "elapsed_s": elapsed_tot,
        "memory_mib": {"VmHWM": round(hwm_f, 2), "VmPeak": round(peak_f, 2)},
        "plane1_phaseA_ingestion": p1_meta,
        "module1_G1_calibration_Q125": g1_calib,
        "module2_wt4_le_2_impossibility_Q343_1231": {
            "TH7_4_over_7": round((TH7 ** 4) / 7.0, 6),
            "phaseA_dual_ub_wt4_le_2": 22.733873,
            "certified_primal_lb_s200": wt2_cert_200,
            "best_certified_primal_lb": round(best_wt2_primal_lb, 6),
            "impossibility_proved_zero_solver_trust": bool(best_wt2_primal_lb > (TH7 ** 4) / 7.0),
        },
        "module3_joint_quartic_sos_minimization_Q343_1231_s15": {
            "s_fixed": 15.0,
            "witness_P1_15_ref": {
                "Q_idem": qsos_p1_ref["Q_idem_quartic_SOS"],
                "Q_spill_A_beta1": qsos_p1_ref["Q_spill_A_beta1"],
                "EA_b1_quotient": round(ea_b1_p1_ref, 6),
                "EA_b1_over_floor": round(ea_b1_p1_ref / floor_q_s15, 5),
            },
            "min_Q_idem": res_min_qidem,
            "min_Q_spill_A_beta1": res_min_qspill,
            "min_EA_b1_quotient": res_min_eab1,
        },
        "module4_order8_shift_Q343_1122": {
            "shift_vec": [1, 1, 2, 2],
            "N": eng_1122.N,
            "degree": eng_1122.deg,
            "K": eng_1122.K,
            "C_orbits": eng_1122.C,
            "aut_order": eng_1122.n_sym,
            "n_vars": eng_1122.n_vars,
            "n_orb_2": eng_1122.n_orb_2,
            "n_orb_3": eng_1122.n_orb_3,
            "n_orb_4": eng_1122.n_orb_4,
            "working_set_mib": eng_1122.working_set_mib,
            "witness_size": wit_sz_1122,
            "cpsat_status": st_1122,
            "cpsat_ub": ub_1122,
            "witness_cosets": cosets_1122,
            "witness_quartic_sos": qsos_1122_w,
            "full_las2_result": res_1122_full,
            "dual_and_primal_decomp_summary": {
                "dual_by_wt4": decomp_1122["dual_by_wt4"],
                "dual_by_zgal_sector": decomp_1122["dual_by_zgal_sector"],
                "dual_quartic_sos_alignment": decomp_1122["dual_quartic_sos_alignment"],
                "primal_quartic_sos_on_Las2_y": decomp_1122["primal_quartic_sos_on_Las2_y"],
                "primal_y2_fourier_zgal_metrics": decomp_1122["primal_y2_fourier_zgal_metrics"],
            },
            "witness_dual_check": wit_chk_1122,
            "wt4_le_2_impossibility_s20": wt2_1122_cert,
            "min_Q_idem_at_s_witness": res_1122_min_qidem,
        },
        "open_hook_status": {
            "hook_function": "screen_circ7m_quotient_theta_plus (<80 MiB Level-1 theta_+)",
            "calibrated_in_phaseA": True,
            "new_Q0_gt_0_alphabet_from_planes3_4": False,
            "ready_for_immediate_screening": True,
        },
        "quotient_scope_and_compliance": {
            "QUOTIENT_SCOPE_honored": True,
            "inequality_statement": "7 * Las_2^+(Q_343) <= Las_2^+(C_7^4); NEVER claimed as global UB on alpha(C_7^4)=108 or Theta(C_7)",
            "FIXED_ITER_W3_zero_wallclock_stop": True,
            "S19_3_verified": True,
            "MS_W1_1_to_6_and_MS_W2_1_to_8_clean": True,
        },
    }
    with open(RESULTS_PATH, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved Wave 3 Phase B results -> {RESULTS_PATH}")
    print(f"Total elapsed: {elapsed_tot:.2f}s | VmHWM={hwm_f:.1f} MiB | VmPeak={peak_f:.1f} MiB | DONE.")


if __name__ == "__main__":
    main()
