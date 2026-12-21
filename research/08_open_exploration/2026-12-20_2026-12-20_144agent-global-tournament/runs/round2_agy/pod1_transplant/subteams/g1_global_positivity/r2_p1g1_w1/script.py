#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p1g1_w1: 3-point hypergraph entropy & Han-style global-in-d coupling on P_d(rho).

Tests three exact, proved relations coupling x >= 0 and y = 1_{0,1}^d * x <= 1
across C_7 (d=1..7: Model I exact B_0=0, Model II real records M=108,367,1118,3670,3686)
and C_5@sqrt(5) calibration nulls (exact tight d=2,4,6 + fractional d=1,3,5,7).

Explicitly avoids:
  - T4-SHEARER-TC-1118 (cube-injection k-body Shearer on U = X - V mod 7)
  - Single-vertex P_3^d local Lovasz-field Phi_I(x)
  - Bucket 21 pure g-Parseval water-filling (drops x >= 0)
  - Bucket 25 degree-2 RLT-2 + Shor/PSD LP
  - Bucket 35 constant-r autocorrelation collapse
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[9]
OUT_DIR = Path(__file__).resolve().parent

RECORD_FILES = {
    (4, 108): ("json", REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    (5, 367): ("json", REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    (6, 1118): ("txt", REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt"),
    (7, 3670): ("txt", REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    (7, 3686): ("txt", REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
}


def theta_cycle(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def e_lov_cycle(n: int) -> float:
    return 1.0 / (2.0 * math.cos(math.pi / n))


def load_record_vertices(kind: str, path: Path) -> list[list[int]]:
    if kind == "json":
        return json.loads(path.read_text(encoding="utf-8"))["vertices"]
    pts: list[list[int]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append([int(tok) for tok in s.split()])
    return pts


def lovasz_lam1(n: int) -> np.ndarray:
    e_lov = e_lov_cycle(n)
    lam1 = np.array([1.0 + 2.0 * e_lov * math.cos(2.0 * math.pi * k / n) for k in range(n)])
    lam1[np.abs(lam1) < 1e-12] = 0.0
    return lam1


def separable_product(vec1: np.ndarray, d: int) -> np.ndarray:
    out = vec1
    for _ in range(d - 1):
        out = np.multiply.outer(out, vec1)
    return out


def separable_conv_cube(arr: np.ndarray) -> np.ndarray:
    """Compute y = 1_{0,1}^d * arr in O(d * N) without allocating dense G."""
    y = arr
    for ax in range(arr.ndim):
        y = y + np.roll(y, 1, axis=ax)
    return y


def separable_conv_lovasz(arr: np.ndarray, n: int) -> np.ndarray:
    """Compute M_n^{tensor d} arr in O(d * N) using cyclic shifts."""
    e_lov = e_lov_cycle(n)
    out = arr
    for ax in range(arr.ndim):
        out = out + e_lov * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def h_nb(arr: np.ndarray, norm: float) -> float:
    """Normalized non-Booleanity entropy -(1/norm) sum arr * log2(arr)."""
    pos = arr[arr > 1e-13]
    if pos.size == 0:
        return 0.0
    return float(-(pos * np.log2(pos)).sum() / norm)


def evaluate_vector(name: str, x: np.ndarray, n: int, d: int, rho: float, check_full_A_S: bool = False) -> dict:
    """Compute exact Theorem 1, Theorem 2, 3-point, and w>2^d diagnostics on x."""
    N = n ** d
    M = rho ** d
    sum_x = float(x.sum())
    min_x = float(x.min())
    x_pos = np.maximum(x, 0.0)

    # Exact separable cube convolution y = 1_{0,1}^d * x
    y = separable_conv_cube(x_pos)
    max_y = float(y.max())

    # Exact separable Lovasz operator M_n^{tensor d} x
    Mx = separable_conv_lovasz(x_pos, n)
    theta_n = theta_cycle(n)
    c_d = (rho / theta_n) ** d
    lov_pointwise_err = float(np.max(np.abs(Mx - c_d)))

    # Moments & Lovasz energies (including 3-point k=2)
    phi2 = float((x_pos ** 2).sum() / M)
    phi3 = float((x_pos ** 3).sum() / M)
    psi2 = float((y ** 2).sum() / ((2 ** d) * M))
    psi3 = float((y ** 3).sum() / ((2 ** d) * M))
    e_edge2 = psi2 - phi2
    e_edge3 = psi3 - phi3

    A_all = float((x_pos * Mx).sum() / M)
    e_lov2 = A_all - phi2
    e_lov3 = float(((x_pos ** 2) * Mx).sum() / M) - phi3
    mom2_id_err = abs(phi2 + e_lov2 - A_all)
    mom3_id_err = abs(phi3 + e_lov3 - float(((x_pos ** 2) * Mx).sum() / M))

    # Cube-hypergraph Han/Shearer entropy hierarchy h_0, h_1, h_2, h_{d-1}, h_d
    h0 = h_nb(x_pos, M)
    hd = h_nb(y, (2 ** d) * M)
    hxy = h0 - hd

    # Level-1 h_1
    h1_sum = 0.0
    for ax in range(d):
        yj = x_pos + np.roll(x_pos, 1, axis=ax)
        h1_sum += h_nb(yj, 2.0 * M)
    h1 = h1_sum / d

    # Level-2 h_2 (when d >= 2)
    h2 = None
    cmi_3pt = None
    if d >= 2:
        h2_sum = 0.0
        n_pairs = 0
        for i in range(d):
            for j in range(i + 1, d):
                yij = x_pos + np.roll(x_pos, 1, axis=i)
                yij = yij + np.roll(yij, 1, axis=j)
                h2_sum += h_nb(yij, 4.0 * M)
                n_pairs += 1
        h2 = h2_sum / n_pairs
        cmi_3pt = -h0 + 2.0 * h1 - h2

    # Level-(d-1) h_{d-1}
    hd_m1 = 0.0
    for skip in range(d):
        ys = x_pos
        for ax in range(d):
            if ax != skip:
                ys = ys + np.roll(ys, 1, axis=ax)
        hd_m1 += h_nb(ys, (2 ** (d - 1)) * M)
    hd_m1 /= d

    # 3-point physical coupling quantities D_2, D_3, K_3
    sum_x2_c = separable_conv_cube(x_pos ** 2)
    sum_x3_c = separable_conv_cube(x_pos ** 3)
    D2 = np.maximum(y ** 2 - sum_x2_c, 0.0)
    D3 = np.maximum(y ** 3 - sum_x3_c, 0.0)
    k3_raw = y ** 3 - 3.0 * y * sum_x2_c + 2.0 * sum_x3_c
    K3 = float(k3_raw.sum() / ((2 ** d) * M))

    mask_y = y > 1e-10
    p_self = float((sum_x2_c[mask_y] / y[mask_y]).sum() / ((2 ** d) * M))
    inv_y_3pt_lb = float((((1.0 - y) * D2).sum() / ((2 ** d) * M) + e_edge2) / math.log(2.0))
    pinsker3_terms = np.zeros_like(y)
    pinsker3_terms[mask_y] = (
        2.0 * D2[mask_y] / y[mask_y] - 0.5 * D3[mask_y] / (y[mask_y] ** 2)
    )
    pinsker3_lb = float(pinsker3_terms.sum() / ((2 ** d) * M * math.log(2.0)))

    # Sign-flip-free Cube-Lovasz inequality: E_edge^(2) >= cos(pi/n)^d * E_Lov^(2)
    p_cos = math.cos(math.pi / n)
    signflip_free_rhs = (p_cos ** d) * e_lov2
    signflip_free_slack = e_edge2 - signflip_free_rhs

    cube_lovasz_err = None
    if check_full_A_S and d <= 4:
        e_lov = e_lov_cycle(n)
        psi_recon = 0.0
        for mask in range(1 << d):
            k = mask.bit_count()
            v = x_pos
            for ax in range(d):
                if (mask >> ax) & 1:
                    v = v + e_lov * (np.roll(v, 1, axis=ax) + np.roll(v, -1, axis=ax))
            A_S = float((x_pos * v).sum() / M)
            psi_recon += (p_cos ** k) * ((1.0 - p_cos) ** (d - k)) * A_S
        cube_lovasz_err = abs(psi_recon - psi2)

    # Exact Fourier diagnostics: B_0 energy and w(chi) > 2^d sign-flip mass/excess
    lam1 = lovasz_lam1(n)
    w1 = np.array([4.0 * math.cos(math.pi * k / n) ** 2 for k in range(n)])
    xh = np.fft.fftn(x_pos)
    px = np.abs(xh) ** 2
    lam = separable_product(lam1, d)
    w = separable_product(w1, d)
    b0 = lam > 0.0
    b0[(0,) * d] = False
    b1 = lam == 0.0
    e_b0 = float((lam[b0] * px[b0]).sum() / (N * M))
    e_b0_pred = 1.0 - M / (theta_n ** d)
    wgt = b1 & (w > 2.0 ** d)
    b1_power = float(px[b1].sum())
    w_gt_share = float(px[wgt].sum() / b1_power) if b1_power > 1e-15 else 0.0
    gt_excess = float(((w[wgt] - 2.0 ** d) * px[wgt]).sum() / ((2.0 ** d) * N * M))
    wle = b1 & (w <= 2.0 ** d)
    lt_deficit = float(((2.0 ** d - w[wle]) * px[wle]).sum() / ((2.0 ** d) * N * M))
    dc_excess = float((4.0 ** d - 2.0 ** d) * (M ** 2) / ((2.0 ** d) * N * M))

    # Threshold set I_{1/2} (always an independent set when y <= 1)
    i_half_size = int((x_pos > 0.5).sum())
    thr_gap = 0.5 * max(0.0, 1.0 - i_half_size / M)

    # Verify Han/Shearer sandwich residuals
    han_lower_slack = hxy - d * (h0 - h1)
    han_upper_slack = d * (hd_m1 - hd) - hxy

    return {
        "name": name,
        "n": n,
        "d": d,
        "M": M,
        "rho": rho,
        "sum_x_err": abs(sum_x - M),
        "min_x": min_x,
        "max_y": max_y,
        "lov_pointwise_err": lov_pointwise_err,
        "e_B0": e_b0,
        "e_B0_pred_indep": e_b0_pred,
        "Phi2": phi2,
        "Phi3": phi3,
        "Psi2": psi2,
        "Psi3": psi3,
        "E_edge2": e_edge2,
        "E_edge3": e_edge3,
        "E_Lov2": e_lov2,
        "E_Lov3": e_lov3,
        "mom2_id_err": mom2_id_err,
        "mom3_id_err": mom3_id_err,
        "h0": h0,
        "h1": h1,
        "h2": h2,
        "hd_m1": hd_m1,
        "hd": hd,
        "H_X_given_Y": hxy,
        "han_lower_slack": han_lower_slack,
        "han_upper_slack": han_upper_slack,
        "cmi_3pt_neg_d2h": cmi_3pt,
        "K3": K3,
        "p_self": p_self,
        "inv_y_3pt_lb": inv_y_3pt_lb,
        "inv_y_3pt_slack": hxy - inv_y_3pt_lb,
        "pinsker3_lb": pinsker3_lb,
        "pinsker3_slack": hxy - pinsker3_lb,
        "signflip_free_rhs": signflip_free_rhs,
        "signflip_free_slack": signflip_free_slack,
        "cube_lovasz_err": cube_lovasz_err,
        "w_gt_2d_share_in_B1": w_gt_share,
        "w_gt_2d_excess": gt_excess,
        "w_le_2d_deficit": lt_deficit,
        "dc_excess": dc_excess,
        "I_half_size": i_half_size,
        "thr_phi2_gap_lb": thr_gap,
        "h0_minus_thr": h0 - max(0.0, 1.0 - i_half_size / M),
    }


def solve_exact_pd_lp(n: int, d: int, rho: float, obj: str = "max_x0") -> tuple[np.ndarray, dict]:
    """Solve exact LP on P_d(rho) using CLARABEL with non-redundant B_0 constraints."""
    N = n ** d
    M = rho ** d
    x = cp.Variable(N, nonneg=True)
    G1 = np.eye(n)
    for i in range(n):
        G1[i, (i - 1) % n] = 1.0
    G = G1
    for _ in range(d - 1):
        G = np.kron(G, G1)
    y = G @ x

    lam1 = lovasz_lam1(n)
    grid = np.arange(n)
    coords = np.array(np.meshgrid(*([grid] * d), indexing="ij")).reshape(d, -1).T
    rows = []
    seen: set[tuple[int, ...]] = set()
    for idx in np.ndindex((n,) * d):
        if idx == (0,) * d or any(lam1[c] == 0.0 for c in idx):
            continue
        neg = tuple((-c) % n for c in idx)
        if idx in seen or neg in seen:
            continue
        seen.add(idx)
        seen.add(neg)
        phase = 2.0 * math.pi * (coords @ np.array(idx)) / n
        rows.append(np.cos(phase))
        rows.append(np.sin(phase))
    B = np.array(rows)
    cons = [cp.sum(x) == M, y <= 1.0, B @ x == 0.0]
    if obj == "max_x0":
        prob = cp.Problem(cp.Maximize(x[0]), cons)
    elif obj == "max_y0":
        prob = cp.Problem(cp.Maximize(y[0]), cons)
    else:
        raise ValueError(obj)
    prob.solve(solver=cp.CLARABEL)
    if prob.status != "optimal":
        raise RuntimeError(f"CLARABEL failed: {prob.status}")
    return x.value.reshape((n,) * d), {"solver": "CLARABEL", "status": prob.status, "value": float(prob.value)}


def build_c5_tight_code(d: int) -> np.ndarray:
    """Exact tight C_5^d independent set for even d; I_{k} x (sqrt(5)/5 * 1_5) for odd d."""
    c5_2 = [(t, (2 * t) % 5) for t in range(5)]
    k = d // 2
    if d % 2 == 0:
        x = np.zeros((5,) * d, dtype=np.float64)
        for tup in itertools.product(c5_2, repeat=k):
            idx = tuple(c for pair in tup for c in pair)
            x[idx] = 1.0
        return x
    # Odd d: exact feasible point of P_d(sqrt(5)) with B_0 = 0, x >= 0, y <= 1
    x_even = np.zeros((5,) * (2 * k), dtype=np.float64)
    for tup in itertools.product(c5_2, repeat=k):
        idx = tuple(c for pair in tup for c in pair)
        x_even[idx] = 1.0
    x1 = np.full((5,), math.sqrt(5.0) / 5.0, dtype=np.float64)
    return np.multiply.outer(x_even, x1)


def build_b0_zero_wave(n: int, d: int, rho: float, mode: str) -> np.ndarray:
    """Construct exact B_0=0, x>=0, y<=1 feasible point exploiting chi_j in {3,4} (w>2^d at d>=5)."""
    N = n ** d
    M = rho ** d
    v = np.arange(n)
    k = 3 if n == 7 else 2
    f = np.cos(2.0 * math.pi * k * v / n)
    amp_x = 1.0 / (-float(f.min()))
    mean_y = (2.0 * rho / n) ** d
    if mode == "single_mode":
        g1 = f + np.roll(f, 1)
        amp_y = (1.0 / mean_y - 1.0) / (float(g1.max()) / 2.0)
        amp = min(amp_x, amp_y)
        base = 1.0 + amp * f
        return (M / N) * np.broadcast_to(base.reshape((n,) + (1,) * (d - 1)), (n,) * d).copy()
    if mode == "product_wave":
        f_pos = 1.0 + amp_x * f
        g1 = f_pos + np.roll(f_pos, 1)
        prod = separable_product(f_pos, d)
        max_gd = float(g1.max()) ** d
        t = min(1.0, (1.0 / mean_y - 1.0) / (max_gd / (2.0 ** d) - 1.0))
        return (M / N) * ((1.0 - t) + t * prod)
    if mode == "uniform":
        return np.full((n,) * d, M / N, dtype=np.float64)
    raise ValueError(mode)


def verify_k3_fourier_identity(n: int, d: int) -> float:
    """Cross-check physical K_3(x) against its exact Fourier 3-point kernel on random x."""
    rng = np.random.default_rng(12345)
    x = rng.exponential(1.0, size=(n,) * d)
    g = np.zeros((n,) * d)
    for idx in np.ndindex((2,) * d):
        g[idx] = 1.0
    y = separable_conv_cube(x)
    s2 = separable_conv_cube(x ** 2)
    s3 = separable_conv_cube(x ** 3)
    lhs = float((y ** 3 - 3.0 * y * s2 + 2.0 * s3).sum())

    xh = np.fft.fftn(x)
    gh = np.fft.fftn(g)
    w = np.abs(gh) ** 2
    N = n ** d
    rhs = 0.0
    coords = list(np.ndindex((n,) * d))
    for c1 in coords:
        for c2 in coords:
            c3 = tuple((-c1[j] - c2[j]) % n for j in range(d))
            K3 = gh[c1] * gh[c2] * gh[c3] - (w[c1] + w[c2] + w[c3]) + 2.0 * (2.0 ** d)
            rhs += (K3 * xh[c1] * xh[c2] * xh[c3]).real
    rhs /= N ** 2
    return abs(lhs - rhs) / max(1.0, abs(lhs))


def main() -> int:
    theta7 = theta_cycle(7)
    theta5 = math.sqrt(5.0)
    results: dict = {
        "role": "r2_p1g1_w1",
        "topic": "3-point hypergraph entropy and Han-style global-in-d coupling on P_d(rho)",
        "theta_C7": theta7,
        "theta_C5": theta5,
        "cos_pi_over_7": math.cos(math.pi / 7.0),
        "cos_pi_over_5": math.cos(math.pi / 5.0),
        "exact_lp_P_d": [],
        "c7_b0_zero_d4_d7": [],
        "c7_real_records_model2": [],
        "c5_null_controls": [],
        "identities": {},
    }

    # 1. Cross-check 3-point K_3 Fourier identity
    k3_err_c7_d1 = verify_k3_fourier_identity(7, 1)
    k3_err_c7_d2 = verify_k3_fourier_identity(7, 2)
    results["identities"]["k3_fourier_rel_err_c7_d1"] = k3_err_c7_d1
    results["identities"]["k3_fourier_rel_err_c7_d2"] = k3_err_c7_d2

    # 2. Exact CLARABEL LPs on P_d(rho) (Model I: B_0 = 0)
    for label, n, d, rho, obj in [
        ("C5_d1_max_x0", 5, 1, theta5, "max_x0"),
        ("C5_d2_max_x0", 5, 2, theta5, "max_x0"),
        ("C7_d1_max_x0", 7, 1, theta7, "max_x0"),
        ("C7_d2_max_x0", 7, 2, theta7, "max_x0"),
        ("C7_d3_max_x0", 7, 3, theta7, "max_x0"),
        ("C7_d1_rho330_max_x0", 7, 1, 3.30, "max_x0"),
        ("C7_d2_rho330_max_x0", 7, 2, 3.30, "max_x0"),
    ]:
        x, meta = solve_exact_pd_lp(n, d, rho, obj=obj)
        row = evaluate_vector(label, x, n, d, rho, check_full_A_S=(d <= 3))
        row["lp_meta"] = meta
        results["exact_lp_P_d"].append(row)

    # 3. C_7 Model I (exact B_0=0) feasible points at d=4..7 (including w>2^d modes at d>=5)
    for d in (4, 5, 6, 7):
        for mode in ("uniform", "single_mode", "product_wave"):
            x = build_b0_zero_wave(7, d, theta7, mode)
            row = evaluate_vector(f"C7_d{d}_{mode}", x, 7, d, theta7, check_full_A_S=(d == 4))
            results["c7_b0_zero_d4_d7"].append(row)
        # Also rho=3.30 Model I check showing trivial (rho/theta)^d decay under exact B_0=0
        x330 = build_b0_zero_wave(7, d, 3.30, "single_mode")
        row330 = evaluate_vector(f"C7_d{d}_rho330_single_mode", x330, 7, d, 3.30, check_full_A_S=False)
        results["c7_b0_zero_d4_d7"].append(row330)

    # 4. C_7 real record codes (Model II: e_B0 = 1 - M/vartheta^d > 0)
    for (d, M_rec), (kind, path) in sorted(RECORD_FILES.items()):
        verts = load_record_vertices(kind, path)
        assert len(verts) == M_rec, f"expected {M_rec}, got {len(verts)}"
        arr = np.zeros((7,) * d, dtype=np.float64)
        for v in verts:
            arr[tuple(v)] = 1.0
        rho_rec = M_rec ** (1.0 / d)
        row = evaluate_vector(f"C7_record_d{d}_M{M_rec}", arr, 7, d, rho_rec, check_full_A_S=(d == 4))
        results["c7_real_records_model2"].append(row)

    # 5. C_5@sqrt(5) calibration null controls (d=2,4,6 exact tight; d=5,7 fractional B_0=0)
    for d in (2, 4, 5, 6, 7):
        x5 = build_c5_tight_code(d)
        kind_tag = "tight_01" if d % 2 == 0 else "frac_B0_0"
        row = evaluate_vector(f"C5_d{d}_{kind_tag}", x5, 5, d, theta5, check_full_A_S=(d <= 4))
        results["c5_null_controls"].append(row)

    # Global max-violation assertions across ALL tested vectors
    all_rows = (
        results["exact_lp_P_d"]
        + results["c7_b0_zero_d4_d7"]
        + results["c7_real_records_model2"]
        + results["c5_null_controls"]
    )
    max_han_lo_viol = max(-r["han_lower_slack"] for r in all_rows)
    max_han_hi_viol = max(-r["han_upper_slack"] for r in all_rows)
    max_cmi_viol = max(-r["cmi_3pt_neg_d2h"] for r in all_rows if r["cmi_3pt_neg_d2h"] is not None)
    max_k3_viol = max(-r["K3"] for r in all_rows)
    max_invy_viol = max(-r["inv_y_3pt_slack"] for r in all_rows)
    max_p3_viol = max(-r["pinsker3_slack"] for r in all_rows)
    max_sf_viol = max(-r["signflip_free_slack"] for r in all_rows)
    max_mom2_err = max(r["mom2_id_err"] for r in all_rows)
    max_mom3_err = max(r["mom3_id_err"] for r in all_rows)
    max_cube_lov_err = max(r["cube_lovasz_err"] for r in all_rows if r["cube_lovasz_err"] is not None)
    max_b0_pw_err = max(
        r["lov_pointwise_err"] for r in (results["exact_lp_P_d"] + results["c7_b0_zero_d4_d7"] + results["c5_null_controls"])
    )
    max_indep_eb0_err = max(
        abs(r["e_B0"] - r["e_B0_pred_indep"]) for r in results["c7_real_records_model2"]
    )

    results["identities"].update(
        {
            "max_lovasz_pointwise_err_model1": max_b0_pw_err,
            "max_mom2_id_err": max_mom2_err,
            "max_mom3_id_err": max_mom3_err,
            "max_cube_lovasz_decomp_err": max_cube_lov_err,
            "max_han_lower_violation": max_han_lo_viol,
            "max_han_upper_violation": max_han_hi_viol,
            "max_3pt_cmi_violation": max_cmi_viol,
            "max_K3_negativity_violation": max_k3_viol,
            "max_inv_y_3pt_bound_violation": max_invy_viol,
            "max_pinsker3_bound_violation": max_p3_viol,
            "max_signflip_free_ineq_violation": max_sf_viol,
            "max_real_record_e_B0_vs_pred_err": max_indep_eb0_err,
        }
    )

    # Exact w>2^d sign-flip summary highlighting C5^6 refutation
    c5_6 = next(r for r in results["c5_null_controls"] if r["d"] == 6)
    c7_5_1m = next(r for r in results["c7_b0_zero_d4_d7"] if r["name"] == "C7_d5_single_mode")
    c7_7_rec = next(r for r in results["c7_real_records_model2"] if r["name"] == "C7_record_d7_M3686")
    results["sign_flip_audit"] = {
        "c5_d6_tight_w_gt_2d_excess": c5_6["w_gt_2d_excess"],
        "c5_d6_tight_w_gt_2d_share": c5_6["w_gt_2d_share_in_B1"],
        "c5_d6_tight_E_edge2": c5_6["E_edge2"],
        "c5_d6_tight_H_X_given_Y": c5_6["H_X_given_Y"],
        "c7_d5_single_mode_w_gt_2d_excess": c7_5_1m["w_gt_2d_excess"],
        "c7_d5_single_mode_H_X_given_Y": c7_5_1m["H_X_given_Y"],
        "c7_d5_single_mode_signflip_free_lb": c7_5_1m["signflip_free_rhs"],
        "c7_d7_M3686_w_gt_2d_excess": c7_7_rec["w_gt_2d_excess"],
        "c7_d7_M3686_e_B0": c7_7_rec["e_B0"],
    }

    # Exact check of Model I trivial bound at rho=3.30 vs (3/7)^d (NOT valid for Model II!)
    results["model1_vs_model2_comparison"] = {
        f"d{d}": {
            "baseline_(3/7)^d": (3.0 / 7.0) ** d,
            "model1_exact_B0_0_margin_1_minus_(3.30/theta)^d": 1.0 - (3.30 / theta7) ** d,
            "model1_exact_B0_0_h0_lb_bits": d * math.log2(theta7 / 3.30),
            "model2_record_max_e_B0": max(
                r["e_B0"] for r in results["c7_real_records_model2"] if r["d"] == d
            ),
            "model2_H_X_given_Y_on_real_code": 0.0,
            "model2_K3_on_real_code": 0.0,
        }
        for d in (4, 5, 6, 7)
    }

    # Sanity assertions (machine precision)
    tol = 1e-8
    assert k3_err_c7_d1 < 1e-12 and k3_err_c7_d2 < 1e-12
    assert max_b0_pw_err < tol
    assert max_mom2_err < tol and max_mom3_err < tol
    assert max_cube_lov_err < tol
    assert max_han_lo_viol < tol and max_han_hi_viol < tol
    assert max_cmi_viol < tol
    assert max_k3_viol < tol
    assert max_invy_viol < tol
    assert max_p3_viol < tol
    assert max_sf_viol < tol
    assert max_indep_eb0_err < 1e-10

    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print("ALL IDENTITY CHECKS PASSED:")
    for k, v in results["identities"].items():
        print(f"  {k}: {v:.3e}")
    print("\nSIGN-FLIP AUDIT:")
    for k, v in results["sign_flip_audit"].items():
        print(f"  {k}: {v:.6f}")
    print("\nC5 NULL (d=2,4,5,6,7):")
    for r in results["c5_null_controls"]:
        print(
            f"  {r['name']:18s} Phi2={r['Phi2']:.4f} E2={r['E_edge2']:.4f} "
            f"H(X|Y)={r['H_X_given_Y']:.4f} K3={r['K3']:.4f} gtEx={r['w_gt_2d_excess']:.4f} "
            f"sfLB={r['signflip_free_rhs']:.4f}"
        )
    print("\nC7 REAL RECORDS (MODEL II):")
    for r in results["c7_real_records_model2"]:
        print(
            f"  {r['name']:20s} eB0={r['e_B0']:.5f} w>2^d={r['w_gt_2d_share_in_B1']:.4f} "
            f"gtEx={r['w_gt_2d_excess']:.4f} E2={r['E_edge2']:.2e} H(X|Y)={r['H_X_given_Y']:.2e} K3={r['K3']:.2e}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
