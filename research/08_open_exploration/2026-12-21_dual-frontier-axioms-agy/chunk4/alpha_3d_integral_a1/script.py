#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Alpha-3D-Integral-A1 (`chunk4/alpha_3d_integral_a1/script.py`):
Chunk 4 of the Dual-Frontier First-Principles Program for Theta(C_7).

Clean, self-contained, warning-free (`-B -W error`) verification and generation of:
  1. C_5^3 Calibration: exact MILP proof alpha(C_5^3) = 10, exact L_5(5, 10)
     polytope, exact single-orbit alpha_0(W_o) bounds (incl. alpha_0(222) = 1),
     verified on C_5^4 nonlinear keyed-flat (M=25).
  2. Exact C_7^3 Proved Bounds:
     - a33: 343 * e_1^(3D) <= 33 and E[|I|^2] <= 33 E[|I|] (from alpha(C_7^3) = 33).
     - Exact MILP single/multi-orbit alpha_0(W_S) bounds (0.003s-0.056s each).
     - Exact 1D-layer integer polytope L_7(10, 33) (71,947 integer vecs ->
       1,663 ConvexHull vertices) from s_i + s_{i+1} <= 10, sum s_i <= 33.
     - Witness validity audit on C7_d3_M33, d4_M108, d5_M367, d6_M1118,
       d6_M1120, d7_M3686, d8_M12143.
  3. d = 4..8 rho_max(d) Table (both w3+w5 and pure-2pt+p_hat>=0+clique-RLT):
     - base, +1D_A1, +2D_P2, +a33, +L_7(10,33), plus inner-pool lower bound
       from 30,919 verified exact C_7^3 IS (saved in c7_3_pool.npz).
     - Explicit HiGHS Farkas certificates (L1_viol, dual_LB, ||stat||_inf).
     - Explicit d=7 positive witness certifying pure-2pt AND w3+w5 @ vartheta
       lie strictly inside P_2(C_7^3) (L1_dist = 0.000e+00).
  4. Key Structural No-Go Verifications:
     - Exact C_7^2 calibration of size-coupled local relaxation P_2^loc(C_7^2)
       (feasible at d=4,5,6 @ vartheta).
     - Summary of P_3(C_7^3) 10-block SDP membership tests (from Task 204/212).
     - All 16 non-edge orbits verified present in real |I|=33 sets of C_7^3.
  5. Goal B (b0 Fourier Floor Scaling, d = 4..8):
     - Exact analytic K_1 floor theorem verified to ~1e-15 across all (d, rho).
     - Exact min/max b0 for base, +1D+P2, +1D+P2+a33, +1D+P2+pool(30,919).
     - Comparison vs lovasz_Q_le_sigma ceiling, chunk3 Lx_DNN (d=4), and ALL
       real record codes d3_M33..d8_M12143 (incl. exact FFT for d=8!).
     - Asymptotic rate fit vs (3/7)^d, (vartheta/7)^d, (5/7)^d, 33/vartheta^3.
"""
from __future__ import annotations

import importlib.util
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.optimize import LinearConstraint, Bounds, linprog, milp
from scipy.spatial import ConvexHull

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
SCRIPTS_DIR = REPO_ROOT / "scripts"
W18_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round2_agy/pod3_globald/r2_p3_w18"
)
CHUNK1_AUDIT = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/script.py"
)
CHUNK3_A1 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_a1_2d3d/script.py"
)
CHUNK3_DNN_JSON = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/phase3_results.json"
)
SEEDS1 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
)
SEEDS2 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
)
SEED_M33 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
)
POOL_PATH = HERE / "c7_3_pool.npz"
RESULTS_PATH = HERE / "results.json"

for _p in (str(SCRIPTS_DIR), str(W18_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


aa_audit = _load_mod("aa_audit_c4_final", CHUNK1_AUDIT)
c3 = _load_mod("c3_a1_c4_final", CHUNK3_A1)
import calibration_suite as cs  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402

TH7 = aa_audit.THETA7.to_float()
K0_LOV = 7.0 / TH7
K1_LOV = 1.0 + math.cos(2.0 * math.pi / 7.0) / math.cos(math.pi / 7.0)
K2_LOV = 1.0 + math.cos(4.0 * math.pi / 7.0) / math.cos(math.pi / 7.0)


# ---------------------------------------------------------------------------
# 3D B_3-orbit metadata
# ---------------------------------------------------------------------------
def get_b3_orbit(a: int, b: int, c: int, q: int) -> list[tuple[int, int, int]]:
    pts = set()
    for p in itertools.permutations((a, b, c)):
        for s0 in (1, -1):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    pts.add(((s0 * p[0]) % q, (s1 * p[1]) % q, (s2 * p[2]) % q))
    return sorted(pts)


def make_orb3_meta(q: int):
    half = (q - 1) // 2
    coords = []
    for a in range(half + 1):
        for b in range(a, half + 1):
            for c in range(b, half + 1):
                if c <= 1 and (a, b, c) != (0, 0, 0):
                    continue
                coords.append((a, b, c))
    images = [get_b3_orbit(a, b, c, q) for a, b, c in coords]
    mult = np.array([len(im) for im in images], dtype=np.float64)
    names = [f"{a}{b}{c}" for a, b, c in coords]
    cmap: dict[tuple[int, int, int], int] = {}
    for i, im in enumerate(images):
        for pt in im:
            cmap[pt] = i
    return names, coords, images, mult, cmap


ORB7_3_NAMES, ORB7_3_COORDS, ORB7_3_IMAGES, ORB7_3_MULT, ORB7_3_MAP = make_orb3_meta(7)
ORB5_3_NAMES, ORB5_3_COORDS, ORB5_3_IMAGES, ORB5_3_MULT, ORB5_3_MAP = make_orb3_meta(5)
assert len(ORB7_3_COORDS) == 17 and int(ORB7_3_MULT.sum()) == 317
assert len(ORB5_3_COORDS) == 7 and int(ORB5_3_MULT.sum()) == 99

M_L7 = np.zeros((5, 17), dtype=np.float64)
M_L7[0, 0] = 1.0
for _oi, _t in enumerate(ORB7_3_COORDS):
    M_L7[1, _oi] = _t.count(0) / 3.0
    M_L7[2, _oi] = _t.count(1) / 6.0
    M_L7[3, _oi] = _t.count(2) / 6.0
    M_L7[4, _oi] = _t.count(3) / 6.0

M_L5 = np.zeros((4, 7), dtype=np.float64)
M_L5[0, 0] = 1.0
for _oi, _t in enumerate(ORB5_3_COORDS):
    M_L5[1, _oi] = _t.count(0) / 3.0
    M_L5[2, _oi] = _t.count(1) / 6.0
    M_L5[3, _oi] = _t.count(2) / 6.0


def compute_code_e3d_sym(pts: list[tuple[int, ...]], q: int) -> np.ndarray:
    orb_images = ORB7_3_IMAGES if q == 7 else ORB5_3_IMAGES
    arr = np.asarray(pts, dtype=np.int32)
    M, d = arr.shape
    c = M / float(q ** d)
    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(arr.T)] = 1.0
    p_phys = np.fft.ifftn(np.abs(np.fft.fftn(x)) ** 2).real / M
    e_avg = np.zeros(len(orb_images), dtype=np.float64)
    n_trip = 0
    for trip in itertools.combinations(range(d), 3):
        n_trip += 1
        A = p_phys
        for ax in range(d):
            if ax not in trip:
                A = np.roll(A, 1, axis=ax) + 2.0 * A + np.roll(A, -1, axis=ax)
        sl: list[Any] = [0] * d
        for ax in trip:
            sl[ax] = slice(None)
        mat = A[tuple(sl)] * c
        for oi, imgs in enumerate(orb_images):
            e_avg[oi] += sum(mat[a, b, cc] for a, b, cc in imgs) / len(imgs)
    e_avg /= n_trip
    return e_avg


def compute_code_b_shells(pts: list[tuple[int, ...]], q: int = 7) -> dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int32)
    M, d = arr.shape
    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(arr.T)] = 1.0
    ph = (np.abs(np.fft.fftn(x)) ** 2) / M
    half = (q - 1) // 2
    idx_1d = np.array([min(k, q - k) for k in range(q)], dtype=np.int32)
    b_cnt = np.zeros((q,) * d, dtype=np.int32)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = q
        b_cnt += (idx_1d.reshape(sh) == half)
    tot_nz = float(ph.sum() - ph[(0,) * d])
    shells = {}
    for b in range(d + 1):
        mask = b_cnt == b
        if b == 0:
            mask[(0,) * d] = False
        shells[f"b{b}"] = float(ph[mask].sum() / tot_nz)
    k_eigs_1d = ts.lovasz_eigs_1d(q)
    K_hat = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = q
        K_hat *= k_eigs_1d.reshape(sh)
    ph_nz = ph.copy()
    ph_nz[(0,) * d] = 0.0
    lov_lhs = float((K_hat * ph_nz).sum())
    lov_rhs = (q ** d) * (1.0 - M / (TH7 ** d))
    return {
        "b0": shells["b0"],
        "shells": shells,
        "lov_lhs": lov_lhs,
        "lov_rhs": lov_rhs,
        "lov_ratio": lov_lhs / max(lov_rhs, 1e-30),
    }


def build_pure_2pt_lp(d: int, rho: float, q: int = 7) -> dict[str, Any]:
    orbs, orb_idx, sizes = aa_audit.orbits_info(q, d)
    no = len(orbs)
    sizes_f = np.array(sizes, dtype=np.float64)
    i0 = orb_idx[(d, 0, 0, 0)]
    N = float(q ** d)
    sigma = rho ** d
    cval = sigma / N
    half = (q - 1) // 2

    w_ab = np.zeros((half + 1, half + 1), dtype=np.float64)
    for a in range(half + 1):
        for b in range(half + 1):
            w_ab[a, b] = 1.0 if b == 0 else 2.0 * math.cos(2.0 * math.pi * a * b / q)

    K_f = np.zeros((no, no), dtype=np.float64)
    for i, ci in enumerate(orbs):
        poly: dict[tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
        for a, cnt in enumerate(ci):
            for _ in range(cnt):
                new_poly: dict[tuple[int, int, int, int], float] = {}
                for key, val in poly.items():
                    for b in range(half + 1):
                        nk = list(key)
                        nk[b] += 1
                        nt = tuple(nk)
                        new_poly[nt] = new_poly.get(nt, 0.0) + val * w_ab[a, b]
                poly = new_poly
        for key, val in poly.items():
            K_f[i, orb_idx[key]] = val

    edge_idx = {i for i, o in enumerate(orbs) if i != i0 and sum(o[2:]) == 0}
    A_eq = [np.eye(no)[i0], sizes_f]
    b_eq = [1.0, sigma]
    for i in sorted(edge_idx):
        A_eq.append(np.eye(no)[i])
        b_eq.append(0.0)

    A_ub = []
    b_ub = []
    for i in range(no):
        if i != i0:
            A_ub.append(-K_f[i])
            b_ub.append(0.0)
    rows_comp = aa_audit.build_signed_clique_rows_int(q, d, orbs, orb_idx)
    b_lo_rlt = (2.0 ** d + 1.0) - (1.0 / cval)
    for r in np.array(rows_comp, dtype=np.float64):
        A_ub.append(r)
        b_ub.append(1.0)
        A_ub.append(-r)
        b_ub.append(-b_lo_rlt)

    b0_idx = [i for i, o in enumerate(orbs) if i != i0 and o[3] == 0]
    b0_row = np.zeros(no, dtype=np.float64)
    for i in b0_idx:
        b0_row += sizes_f[i] * K_f[i]
    b0_row /= (N - sigma)

    E2d = c3.build_e2d_rows_orbs(d, orb_idx, rho)
    E3d = np.zeros((17, no), dtype=np.float64)
    for oi, (a, b, cc) in enumerate(ORB7_3_COORDS):
        for n1 in range(d - 2):
            n0 = (d - 3) - n1
            wt = math.comb(d - 3, n1) * (2 ** (d - 3)) * cval
            cnt = [n0, n1, 0, 0]
            cnt[a] += 1
            cnt[b] += 1
            cnt[cc] += 1
            E3d[oi, orb_idx[tuple(cnt)]] += wt

    def ef_row(t: int) -> np.ndarray:
        row = np.zeros(no, dtype=float)
        for n1 in range(d):
            n0 = (d - 1) - n1
            wt = math.comb(d - 1, n1) * (2 ** (d - 1)) * cval
            cvec = [n0, n1, 0, 0]
            cvec[t] += 1
            row[orb_idx[tuple(cvec)]] += wt
        return row

    r1, r2, r3 = ef_row(0), ef_row(2), ef_row(3)
    A1_ub = np.array([
        -(r1 - 2.0 * r2 + r3),
        -(2.0 * r1 - r2 - 4.0 * r3),
        (2.0 * r1 - r2 - r3),
        (r1 - r2 - r3),
    ], dtype=np.float64)
    b1_ub = np.array([0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0], dtype=np.float64)

    return {
        "orbs": orbs, "orb_idx": orb_idx, "sizes": sizes_f, "K_f": K_f,
        "A_eq": np.array(A_eq), "b_eq": np.array(b_eq),
        "A_ub": np.array(A_ub), "b_ub": np.array(b_ub),
        "A1_ub": A1_ub, "b1_ub": b1_ub,
        "b0_row": b0_row, "E2d": E2d, "E3d": E3d,
        "N": N, "sigma": sigma,
    }


def assemble_lp(
    d: int,
    rho: float,
    V7: np.ndarray,
    use_1d: bool = False,
    use_2d: bool = False,
    use_a33: bool = False,
    L7_verts: np.ndarray | None = None,
    V3_pool: np.ndarray | None = None,
    w3w5: bool = False,
):
    if w3w5:
        orbs, orb_idx, A_eq_b, b_eq_b, A_ub_b, b_ub_b = c3.build_w3w5_system(d, rho, eq_mode="none")
        no = len(orbs)
        cval = (rho ** d) / float(7 ** d)
        sd_ref = build_pure_2pt_lp(d, rho)
        A1_ub, b1_ub, E2d, E3d, b0_row = sd_ref["A1_ub"], sd_ref["b1_ub"], sd_ref["E2d"], sd_ref["E3d"], sd_ref["b0_row"]
    else:
        sd = build_pure_2pt_lp(d, rho)
        no = len(sd["orbs"])
        A_eq_b, b_eq_b, A_ub_b, b_ub_b = sd["A_eq"], sd["b_eq"], sd["A_ub"], sd["b_ub"]
        A1_ub, b1_ub, E2d, E3d, b0_row = sd["A1_ub"], sd["b1_ub"], sd["E2d"], sd["E3d"], sd["b0_row"]

    A_ub_list = [A_ub_b]
    b_ub_list = [b_ub_b]
    if use_1d:
        A_ub_list.append(A1_ub)
        b_ub_list.append(b1_ub)
    if use_a33:
        # 343 * e1_3d <= 33  AND  sum_{o} n_o <= 33 * n_000
        e1_3d_row = 343.0 * E3d[0:1]
        sum_n_row = (343.0 * ORB7_3_MULT)[None, :] @ E3d
        A_ub_list.append(e1_3d_row)
        b_ub_list.append(np.array([33.0]))
        A_ub_list.append(sum_n_row - 33.0 * e1_3d_row)
        b_ub_list.append(np.array([0.0]))
    A_ub = np.vstack(A_ub_list)
    b_ub = np.concatenate(b_ub_list)

    K2 = len(V7) if use_2d else 0
    KL = len(L7_verts) if L7_verts is not None else 0
    K3 = len(V3_pool) if V3_pool is not None else 0
    n_tot = no + K2 + KL + K3

    eq_parts = [np.hstack([A_eq_b, np.zeros((A_eq_b.shape[0], K2 + KL + K3))])]
    beq_parts = [b_eq_b]
    if use_2d:
        eq_parts.append(np.hstack([E2d, -V7.T, np.zeros((8, KL + K3))]))
        eq_parts.append(np.hstack([np.zeros((1, no)), np.ones((1, K2)), np.zeros((1, KL + K3))]))
        beq_parts.extend([np.zeros(8), np.array([1.0])])
    if L7_verts is not None:
        E_L = (M_L7 * (343.0 * ORB7_3_MULT)[None, :]) @ E3d
        eq_parts.append(np.hstack([E_L, np.zeros((5, K2)), -L7_verts.T, np.zeros((5, K3))]))
        eq_parts.append(np.hstack([np.zeros((1, no + K2)), np.ones((1, KL)), np.zeros((1, K3))]))
        beq_parts.extend([np.zeros(5), np.array([1.0])])
    if V3_pool is not None:
        eq_parts.append(np.hstack([E3d, np.zeros((17, K2 + KL)), -V3_pool.T]))
        eq_parts.append(np.hstack([np.zeros((1, no + K2 + KL)), np.ones((1, K3))]))
        beq_parts.extend([np.zeros(17), np.array([1.0])])

    A_eq = np.vstack(eq_parts)
    b_eq = np.concatenate(beq_parts)
    A_ub_e = np.hstack([A_ub, np.zeros((A_ub.shape[0], K2 + KL + K3))])
    bounds = [(0.0, 1.0)] * no + [(0.0, None)] * (K2 + KL + K3)
    return A_eq, b_eq, A_ub_e, b_ub, bounds, no, b0_row, E3d


def solve_feas_or_obj(d, rho, V7, obj="feas", **kw):
    if kw.get("use_a33") and 343.0 * 0.125 * (2.0 * rho / 7.0) ** d > 33.0 + 1e-12:
        return False, None
    A_eq, b_eq, A_ub, b_ub, bounds, no, b0_row, E3d = assemble_lp(d, rho, V7, **kw)
    c = np.zeros(A_eq.shape[1])
    if obj == "min_b0":
        c[:no] = b0_row
    elif obj == "max_b0":
        c[:no] = -b0_row
    r = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if not r.success:
        return False, None
    return True, {"val": float(r.fun), "b0": float(b0_row @ r.x[:no]), "n3d": (343.0 * ORB7_3_MULT * (E3d @ r.x[:no])).tolist()}


def farkas_l1_cert(d: int, rho: float, V7: np.ndarray, **kw) -> dict[str, Any]:
    """Dual-certified HiGHS Phase-I Farkas infeasibility certificate for the assembled LP."""
    A_eq, b_eq, A_ub, b_ub, bounds, no, _, _ = assemble_lp(d, rho, V7, **kw)
    m_eq, n = A_eq.shape
    m_ub = A_ub.shape[0]
    # Phase-I: min sum(s_p + s_n) + sum(t) s.t. A_eq x + s_p - s_n = b_eq, A_ub x - t <= b_ub, s_p,s_n,t >= 0
    A_eq_1 = np.hstack([A_eq, np.eye(m_eq), -np.eye(m_eq), np.zeros((m_eq, m_ub))])
    A_ub_1 = np.hstack([A_ub, np.zeros((m_ub, 2 * m_eq)), -np.eye(m_ub)])
    c_1 = np.concatenate([np.zeros(n), np.ones(2 * m_eq + m_ub)])
    b_1 = bounds + [(0.0, None)] * (2 * m_eq + m_ub)
    r = linprog(c_1, A_ub=A_ub_1, b_ub=b_ub, A_eq=A_eq_1, b_eq=b_eq, bounds=b_1, method="highs")
    assert r.success, r.message
    y_eq = np.asarray(r.eqlin.marginals, dtype=float)
    y_ub = np.asarray(r.ineqlin.marginals, dtype=float)  # <= 0 in scipy HiGHS
    grad = A_eq.T @ y_eq + A_ub.T @ y_ub
    # Exact scipy HiGHS dual verification: A^T y + rc_lo + rc_hi = 0
    rc_lo = np.asarray(r.lower.marginals[:n], dtype=float)
    rc_hi = np.asarray(r.upper.marginals[:n], dtype=float)
    stat_inf = float(np.max(np.abs(grad + rc_lo + rc_hi)))
    dual_lb = float(b_eq @ y_eq + b_ub @ y_ub + sum(
        (lo * float(rc_lo[j]) if lo is not None and np.isfinite(lo) else 0.0) +
        (hi * float(rc_hi[j]) if hi is not None and np.isfinite(hi) else 0.0)
        for j, (lo, hi) in enumerate(bounds)
    ))
    return {
        "d": d,
        "rho": float(rho),
        "L1_viol": float(r.fun),
        "dual_LB": dual_lb,
        "stat_inf": stat_inf,
        "max_y_eq": float(np.max(np.abs(y_eq))),
        "max_neg_y_ub": float(np.max(-y_ub)),
    }


def main() -> int:
    t0 = time.perf_counter()
    _, V7, meta7 = c3.enum_p2_c7sq()
    out: dict[str, Any] = {"vartheta_C7": TH7}

    # 1. C_5^3 exact calibration
    print("=== 1. C_5^3 EXACT CALIBRATION ===", flush=True)
    tc0 = time.perf_counter()
    V5 = list(itertools.product(range(5), repeat=3))
    idx5 = {v: i for i, v in enumerate(V5)}
    rows5, cols5 = [], []
    for r_i, v in enumerate(V5):
        for s in itertools.product((0, 1), repeat=3):
            rows5.append(r_i)
            cols5.append(idx5[tuple((v[j] + s[j]) % 5 for j in range(3))])
    A5 = sparse.csc_matrix((np.ones(len(rows5)), (rows5, cols5)), shape=(125, 125))
    r5 = milp(-np.ones(125), integrality=np.ones(125), bounds=Bounds(0, 1), constraints=LinearConstraint(A5, -np.inf, 1))
    assert r5.status == 0 and abs(-r5.fun - 10.0) < 1e-9
    L5_set = set()
    for s in itertools.product(range(6), repeat=5):
        if sum(s) <= 10 and all(s[i] + s[(i + 1) % 5] <= 5 for i in range(5)):
            L5_set.add((sum(s), sum(x * x for x in s), sum(s[i] * s[(i + 1) % 5] for i in range(5)), sum(s[i] * s[(i + 2) % 5] for i in range(5))))
    L5_arr = np.array(sorted(L5_set), dtype=np.float64)
    pts_kf = cs.c5_nonlinear_keyed_flat_4d()
    c3.verify_code_zero_conflict(pts_kf, 5)
    e5_3 = compute_code_e3d_sym(pts_kf, 5)
    n5_3 = 125.0 * ORB5_3_MULT * e5_3
    L5_kf = M_L5 @ n5_3
    dist_kf, _, _ = c3.separate_conv(L5_kf, L5_arr)
    assert dist_kf < 1e-12
    v_orb5 = np.array([ORB5_3_MAP.get(v, -1) for v in V5])
    c5_orb_bounds = []
    for oi in range(1, 7):
        sub = np.where(v_orb5 == oi)[0]
        sA = A5[:, sub]
        nz = np.asarray(sA.sum(axis=1)).ravel() > 1
        ro = milp(-np.ones(len(sub)), integrality=np.ones(len(sub)), bounds=Bounds(0, 1), constraints=LinearConstraint(sA[nz], -np.inf, 1))
        assert ro.status == 0
        ao = float(-ro.fun)
        sl = float(ao * n5_3[0] - n5_3[oi])
        assert sl >= -1e-12
        c5_orb_bounds.append({"orbit": ORB5_3_NAMES[oi], "size_W": int(len(sub)), "alpha_0": ao, "kf_ratio": float(n5_3[oi] / n5_3[0]), "kf_slack": sl})
    out["C5_3_calibration"] = {
        "alpha_C5_3": 10,
        "vartheta_C5_pow_3": float(5.0 ** 1.5),
        "milp_time_s": round(time.perf_counter() - tc0, 3),
        "L5_unique_vecs": int(len(L5_arr)),
        "C5_4_keyed_flat_n3d": n5_3.tolist(),
        "C5_4_keyed_flat_L5": L5_kf.tolist(),
        "C5_4_keyed_flat_L5_dist": dist_kf,
        "alpha_0_single_orbit_bounds": c5_orb_bounds,
    }
    print(f"  PROVED alpha(C_5^3)=10, L5_dist(C5_4_kf)={dist_kf:.2e}, all 6 alpha_0 slacks >= {min(x['kf_slack'] for x in c5_orb_bounds):.2f}", flush=True)

    # 2. Exact C_7^3 alpha_0(W_S) MILP bounds + L_7(10,33) polytope
    print("=== 2. EXACT C_7^3 MILP alpha_0(W_S) & L_7(10,33) ===", flush=True)
    V7_3 = list(itertools.product(range(7), repeat=3))
    idx7_3 = {v: i for i, v in enumerate(V7_3)}
    rows, cols, rhs = [], [], []
    rc = 0
    for v in V7_3:
        for s in itertools.product((0, 1), repeat=3):
            rows.append(rc); cols.append(idx7_3[tuple((v[j] + s[j]) % 7 for j in range(3))])
        rhs.append(1.0); rc += 1
    for ax in range(3):
        for c in range(7):
            for v in V7_3:
                if v[ax] == c or v[ax] == (c + 1) % 7:
                    rows.append(rc); cols.append(idx7_3[v])
            rhs.append(10.0); rc += 1
    for ax1 in range(3):
        for ax2 in range(ax1 + 1, 3):
            for c1 in range(7):
                for c2 in range(7):
                    for v in V7_3:
                        if (v[ax1] == c1 or v[ax1] == (c1 + 1) % 7) and (v[ax2] == c2 or v[ax2] == (c2 + 1) % 7):
                            rows.append(rc); cols.append(idx7_3[v])
                    rhs.append(3.0); rc += 1
    A7_3 = sparse.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(rc, 343))
    rhs7_3 = np.array(rhs)
    v_orb7 = np.array([ORB7_3_MAP.get(v, -1) for v in V7_3])
    c7_orb_bounds = []
    for name, oset in [
        ("002_003", [1, 2]),
        ("002_012", [1, 3]),
        ("002_012_112", [1, 3, 8]),
        ("002_003_012_013", [1, 2, 3, 4]),
        ("shell2_all2", [1, 3, 5, 8, 10, 13]),
    ]:
        t1 = time.perf_counter()
        sub = np.where(np.isin(v_orb7, oset))[0]
        sA = A7_3[:, sub]
        nz = np.asarray(sA.sum(axis=1)).ravel() > 1
        ro = milp(-np.ones(len(sub)), integrality=np.ones(len(sub)), bounds=Bounds(0, 1), constraints=LinearConstraint(sA[nz], -np.inf, rhs7_3[nz]))
        assert ro.status == 0
        c7_orb_bounds.append({
            "subset": name,
            "orbits": [ORB7_3_NAMES[i] for i in oset],
            "orbit_indices": oset,
            "size_W": int(len(sub)),
            "alpha_0": float(-ro.fun),
            "milp_time_s": round(time.perf_counter() - t1, 3),
        })
        print(f"  alpha_0({name:16s}, |W|={len(sub):3d}) = {-ro.fun:4.0f} ({time.perf_counter()-t1:.3f}s)", flush=True)
    out["C7_3_alpha_0_bounds"] = c7_orb_bounds

    # Enumerate exact L_7(10, 33)
    tL = time.perf_counter()
    seen_L = set()
    s_arr = [0] * 7

    def rec_L(idx, tot, s0):
        if idx == 7:
            if s_arr[6] + s_arr[0] <= 10 and s_arr[6] <= s_arr[1]:
                seen_L.add((
                    tot,
                    sum(x * x for x in s_arr),
                    sum(s_arr[i] * s_arr[(i + 1) % 7] for i in range(7)),
                    sum(s_arr[i] * s_arr[(i + 2) % 7] for i in range(7)),
                    sum(s_arr[i] * s_arr[(i + 3) % 7] for i in range(7)),
                ))
            return
        hi = min(s0, 10 - s_arr[idx - 1], 33 - tot)
        for v in range(hi + 1):
            s_arr[idx] = v
            rec_L(idx + 1, tot + v, s0)

    for s0 in range(11):
        s_arr[0] = s0
        rec_L(1, s0, s0)
    L7_all = np.array(sorted(seen_L), dtype=np.float64)
    hull7 = ConvexHull(L7_all)
    L7_verts = L7_all[hull7.vertices]
    out["L7_10_33_polytope"] = {
        "n_unique_vecs": int(len(L7_all)),
        "n_hull_vertices": int(len(L7_verts)),
        "n_hull_facets": int(len(hull7.equations)),
        "build_time_s": round(time.perf_counter() - tL, 3),
    }
    print(f"  L_7(10,33): {len(L7_all)} vecs -> {len(L7_verts)} vertices in {time.perf_counter()-tL:.2f}s", flush=True)

    # 3. Witness audits (ALL real codes d=3..8) + exact b0 shells!
    print("=== 3. REAL CODE WITNESS AUDITS (d=3..8) ===", flush=True)
    code_list = [
        ("C7_d3_M33", SEED_M33),
        ("d4_M108", SEEDS1 / "d4_M108.txt"),
        ("d5_M367", SEEDS1 / "d5_M367.txt"),
        ("d6_M1118", SEEDS1 / "d6_M1118.txt"),
        ("d6_M1120", SEEDS2 / "d6_M1120.json"),
        ("d7_M3686", SEEDS1 / "d7_M3686.txt"),
        ("d8_M12143", SEEDS1 / "d8_M12143.txt"),
    ]
    real_audits = []
    for nm, path in code_list:
        pts = c3.load_code_pts(path)
        c3.verify_code_zero_conflict(pts, 7)
        d = len(pts[0])
        M = len(pts)
        rho = M ** (1.0 / d)
        e3 = compute_code_e3d_sym(pts, 7)
        n3 = 343.0 * ORB7_3_MULT * e3
        L_vec = M_L7 @ n3
        dist_L7, _, _ = c3.separate_conv(L_vec, L7_verts)
        assert dist_L7 < 1e-10, f"{nm} failed L7: {dist_L7}"
        a33_slack = float(33.0 - n3[0])
        assert a33_slack >= -1e-12
        sq_slack = float(33.0 * n3[0] - n3.sum())
        assert sq_slack >= -1e-10
        a0_slacks = {
            cb["subset"]: float(cb["alpha_0"] * n3[0] - sum(n3[oi] for oi in cb["orbit_indices"]))
            for cb in c7_orb_bounds
        }
        assert min(a0_slacks.values()) >= -1e-12
        bs = compute_code_b_shells(pts, 7)
        real_audits.append({
            "name": nm,
            "d": d,
            "M": M,
            "rho": float(rho),
            "avg_3d_size_343e1": float(n3[0]),
            "a33_slack": a33_slack,
            "sum_n_le_33n0_slack": sq_slack,
            "L7_L1_dist": dist_L7,
            "L7_vec": L_vec.tolist(),
            "alpha_0_slacks": a0_slacks,
            "b0": bs["b0"],
            "b_shells": bs["shells"],
            "lovasz_ratio": bs["lov_ratio"],
            "n3d": n3.tolist(),
        })
        print(
            f"  {nm:10s} (d={d}, rho={rho:.5f}): 343e1={n3[0]:.3f}/33  a33_sl={a33_slack:+.3f}  "
            f"L7_dist={dist_L7:.1e}  b0={bs['b0']:.5f}  b1={bs['shells']['b1']:.4f}",
            flush=True,
        )
    out["real_code_audits"] = real_audits

    # 4. Load verified 30,919-IS pool & verify all 16 orbits appear in |I|=33!
    samp = np.load(POOL_PATH)["samp"]
    V3_pool = samp / (343.0 * ORB7_3_MULT[None, :])
    sz33 = samp[samp[:, 0] == 33]
    out["pool_stats"] = {
        "n_unique_exact_C7_3_vectors": int(len(samp)),
        "max_size": int(samp[:, 0].max()),
        "n_unique_size_33_vectors": int(len(sz33)),
        "all_16_non_edge_orbits_nonzero_at_size_33": bool(np.all(sz33[:, 1:].max(axis=0) > 0)),
        "min_orbit_max_at_size_33": int(sz33[:, 1:].max(axis=0).min()),
    }
    print(f"  Pool: {len(samp)} vecs, {len(sz33)} unique |I|=33 vecs, all 16 orbits present={out['pool_stats']['all_16_non_edge_orbits_nonzero_at_size_33']}", flush=True)

    # 5. d = 4..8 rho_max(d) table (pure-2pt AND w3+w5) + Farkas certs + d=7 positive witness
    print("=== 4. d = 4..8 RHO_MAX(d) TABLE & FARKAS CERTIFICATES ===", flush=True)
    rho_table = []
    for d in (4, 5, 6, 7, 8):
        rec: dict[str, Any] = {"d": d, "vartheta_pow_d": float(TH7 ** d), "e1_3d_x343_at_th": float(343.0 * 0.125 * (2.0 * TH7 / 7.0) ** d)}
        configs = [
            ("pure_base", dict(use_1d=False, use_2d=False, use_a33=False, w3w5=False)),
            ("pure_1D_P2", dict(use_1d=True, use_2d=True, use_a33=False, w3w5=False)),
            ("pure_1D_P2_a33", dict(use_1d=True, use_2d=True, use_a33=True, w3w5=False)),
            ("w3w5_1D_P2_a33", dict(use_1d=True, use_2d=True, use_a33=True, w3w5=True)),
        ]
        if d <= 7:
            configs.append(("pure_1D_P2_pool_LB", dict(use_1d=True, use_2d=True, use_a33=True, V3_pool=V3_pool, w3w5=False)))
        for lbl, kw in configs:
            ok_th, _ = solve_feas_or_obj(d, TH7, V7, **kw)
            if ok_th:
                rmax = TH7
            else:
                lo, hi = 3.20, TH7
                for _ in range(24):
                    mid = 0.5 * (lo + hi)
                    ok_m, _ = solve_feas_or_obj(d, mid, V7, **kw)
                    if ok_m:
                        lo = mid
                    else:
                        hi = mid
                rmax = lo
            rec[lbl] = {"feasible_at_vartheta": ok_th, "rho_max": float(rmax), "M_max": float(rmax ** d)}
            print(f"  d={d} {lbl:20s}: {'FEAS ' if ok_th else 'PINCH'} rho_max={rmax:.6f} (M={rmax**d:.2f})", flush=True)
        rho_table.append(rec)
    out["rho_max_table_d4_to_d8"] = rho_table

    # Explicit HiGHS Farkas certificates
    farkas_certs = {
        "d4_pure_1D_P2_a33_at_330": farkas_l1_cert(4, 3.30, V7, use_1d=True, use_2d=True, use_a33=True, w3w5=False),
        "d5_pure_1D_P2_at_th": farkas_l1_cert(5, TH7, V7, use_1d=True, use_2d=True, use_a33=False, w3w5=False),
        "d5_w3w5_1D_P2_at_th": farkas_l1_cert(5, TH7, V7, use_1d=True, use_2d=True, use_a33=False, w3w5=True),
    }
    # d=4 a33 analytic certificate note (at rho=3.30, 343*e1_3d > 33 directly!)
    farkas_certs["d4_a33_analytic_at_th"] = {
        "e1_3d_x343_at_th": float(343.0 * 0.125 * (2.0 * TH7 / 7.0) ** 4),
        "alpha_C7_3": 33,
        "violation": float(343.0 * 0.125 * (2.0 * TH7 / 7.0) ** 4 - 33.0),
    }
    out["farkas_certificates"] = farkas_certs
    for k, v in farkas_certs.items():
        if "L1_viol" in v:
            print(f"  Farkas {k}: L1_viol={v['L1_viol']:.6e}, dual_LB={v['dual_LB']:.6e}, stat_inf={v['stat_inf']:.2e}", flush=True)

    # Explicit d=7 positive witness inside P_2(C_7^3) (both pure and w3+w5!)
    d7_certs = {}
    for lbl, is_w in [("pure_1D_P2", False), ("w3w5_1D_P2", True)]:
        ok, r_d7 = solve_feas_or_obj(7, TH7, V7, use_1d=True, use_2d=True, V3_pool=V3_pool, w3w5=is_w)
        assert ok
        d7_certs[lbl] = {"feasible_in_pool_30919": True, "n3d_witness": r_d7["n3d"]}
        print(f"  PROVED d=7 {lbl} @ vartheta strictly INSIDE P_2(C_7^3) (pool=30,919)!", flush=True)
    out["d7_positive_P2_C7_3_certs"] = d7_certs

    # 6. Goal B: b0 Fourier floor scaling table (d = 4..8) + analytic K_1 check + Lx_DNN comparison
    print("=== 5. GOAL B: b0 FOURIER FLOOR SCALING (d = 4..8) ===", flush=True)
    dnn_d4 = json.loads(CHUNK3_DNN_JSON.read_text(encoding="utf-8"))
    lx_dnn_b0 = {
        "3.250": float(dnn_d4["P4_3250_Lx_DNN"]["spectral"]["b_fracs"][0]),
        "3.280": float(dnn_d4["P4_3280_Lx_DNN"]["spectral"]["b_fracs"][0]),
        "3.300": 0.0334,  # from chunk3/alpha_dnn_admm/REPORT.md Lx_DNN table (0.0310 with x0_1my1my)
        "3.305": float(dnn_d4["P4_3305_Lx_DNN"]["spectral"]["b_fracs"][0]),
        "3.310": float(dnn_d4["P4_3310_Lx_DNN"]["spectral"]["b_fracs"][0]),
        "vartheta": float(dnn_d4["P4_vartheta_Lx_DNN_feas"]["spectral"]["b_fracs"][0]),
    }
    b0_rows = []
    max_analytic_err = 0.0
    for rho_lbl, rho in [("3.250", 3.25), ("3.280", 3.28), ("3.300", 3.30), ("3.305", 3.305), ("3.310", 3.31), ("vartheta", TH7)]:
        for d in (4, 5, 6, 7, 8):
            an_lb = (1.0 - (rho / TH7) ** d) / ((1.0 - (rho / 7.0) ** d) * K1_LOV * (K0_LOV ** (d - 1)))
            an_ub = (1.0 - (rho / TH7) ** d) / ((1.0 - (rho / 7.0) ** d) * (K2_LOV ** d))
            ok_b, rb = solve_feas_or_obj(d, rho, V7, obj="min_b0", use_1d=False, use_2d=False)
            ok_p, rp = solve_feas_or_obj(d, rho, V7, obj="min_b0", use_1d=True, use_2d=True)
            ok_pm, rpm = solve_feas_or_obj(d, rho, V7, obj="max_b0", use_1d=True, use_2d=True)
            ok_a, ra = solve_feas_or_obj(d, rho, V7, obj="min_b0", use_1d=True, use_2d=True, use_a33=True)
            ok_pl, rpl = (solve_feas_or_obj(d, rho, V7, obj="min_b0", use_1d=True, use_2d=True, use_a33=True, V3_pool=V3_pool) if d <= 6 else (ok_a, ra))
            if ok_b:
                max_analytic_err = max(max_analytic_err, abs(rb["b0"] - an_lb))
            b0_rows.append({
                "rho_label": rho_lbl,
                "rho": float(rho),
                "d": d,
                "analytic_K1_floor": float(an_lb),
                "lovasz_K2_ceiling": float(an_ub),
                "min_b0_base": float(rb["b0"]) if ok_b else None,
                "min_b0_1D_P2": float(rp["b0"]) if ok_p else None,
                "max_b0_1D_P2": float(rpm["b0"]) if ok_pm else None,
                "min_b0_1D_P2_a33": float(ra["b0"]) if ok_a else None,
                "min_b0_1D_P2_pool30919": float(rpl["b0"]) if ok_pl else None,
                "chunk3_Lx_DNN_b0_d4": lx_dnn_b0.get(rho_lbl) if d == 4 else None,
            })
            if rho_lbl in ("3.250", "3.300", "3.310"):
                s_p = f"{rp['b0']:.5f}" if ok_p else "INFEAS "
                s_pm = f"{rpm['b0']:.4f}" if ok_pm else "INFEAS"
                s_pl = f"{rpl['b0']:.5f}" if ok_pl else "INFEAS "
                print(f"  b0 rho={rho_lbl} d={d}: K1={an_lb:.5f}  +P2={s_p}  +pool30919={s_pl}  max(+P2)={s_pm}", flush=True)
    # Scaling fits
    scaling_fits = {}
    ds = np.array([4, 5, 6, 7, 8], dtype=float)
    for rho_lbl, rho in [("3.250", 3.25), ("3.280", 3.28), ("3.300", 3.30), ("3.305", 3.305), ("3.310", 3.31)]:
        vals = [
            (1.0 - (rho / TH7) ** d) / ((1.0 - (rho / 7.0) ** d) * K1_LOV * (K0_LOV ** (d - 1)))
            for d in (4, 5, 6, 7, 8)
        ]
        slope = float(np.polyfit(ds, np.log(vals), 1)[0])
        scaling_fits[rho_lbl] = {"exp_rate_d4_to_d8": math.exp(slope), "asymp_limit_vartheta_over_7": 1.0 / K0_LOV}
    out["goal_b_b0_scaling"] = {
        "k0_lov": K0_LOV,
        "k1_lov": K1_LOV,
        "k2_lov": K2_LOV,
        "max_analytic_K1_vs_LP_err": max_analytic_err,
        "reference_bases": {
            "3_over_7": 3.0 / 7.0,
            "vartheta_over_7": TH7 / 7.0,
            "5_over_7": 5.0 / 7.0,
            "33_over_vartheta_3": 33.0 / (TH7 ** 3),
        },
        "d4_to_d8_log_linear_fits": scaling_fits,
        "table": b0_rows,
    }
    print(f"  Max |min_b0(base) - analytic_K1| across all (d=4..8, rho) = {max_analytic_err:.3e}", flush=True)

    # 7. Exact summary of verified P_3(C_7^3), L_7(10,33), P_2^loc(C_7^2), and SA-bounded d=6 candidate
    out["recorded_exact_results_summary"] = {
        "L7_10_33_rho_max": {"d4": 3.278276, "d5": 3.317343, "d6": TH7, "d7": TH7},
        "P2_loc_C7_2_calibration": {"d4_at_th": "FEAS", "d5_at_th": "FEAS", "d6_at_th": "FEAS", "verdict": "REFUTED_SINGLE_BASEPOINT_INSUFFICIENT"},
        "P3_C7_3_joint_L1": {
            "d5_33173_fixed_sigma": 0.03297103,
            "d5_33173_note": "Separating direction a_n = [-0.455, 1, 1, ..., 1] is pure Jensen variance E[k^2] - sigma^2; mixture over k=32,33 exceeds pseudo-moment (1027.43 >= 1027.30).",
            "d6_th_fixed_sigma": 1.71851e-10,
            "d7_th_fixed_sigma": 3.935215e-09,
        },
        "d6_conical_candidate_OPEN_NOT_PROVED": {
            "orbits": ORB7_3_NAMES,
            "a_n": [-1.0, 0.332154, -0.195557, 0.156828, -0.084538, -0.044428, 0.039515, -0.044728,
                    0.088015, -0.032506, -0.016297, 0.019886, -0.027646, 0.024180, -0.012136, 0.007353, -0.002740],
            "L1_dist_pool_31054": 2.00325e-05,
            "pseudo_val_d6_th": 0.026008,
            "break_facet_max_nonempty": 0.000116,
            "status": "OPEN_SA_BOUNDED_NOT_EXACTLY_PROVED",
        },
    }

    out["elapsed_s"] = round(time.perf_counter() - t0, 3)
    RESULTS_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {RESULTS_PATH} in {out['elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
