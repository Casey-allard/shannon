#!/usr/bin/env python3
"""Chunk 23 Alpha: Kernel-Projection Boolean Idempotence (1_I^2 = 1_I) & B_0-Cancellation Through d=6.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-22/).

Decomposes 1_I = p_I + u_I (where p_I is the orthogonal projection onto B_0 \\ {0} = 0 and u_I
is the exact B_0 leakage) across 5 C_5 codes (linear + nonlinear keyed-flat C_5^4) and
5 C_7 codes (d = 2..6, max grid 7^6 = 117,649 complex128 < 2 MB), measuring:
  - Physical negativity of p_I (min_p, neg_L1, neg_L2, frac_neg)
  - Exact 2^d-clique sums y_p, overshoot, and E_edge(p_I) = Psi_p - Phi_p past d=5 sign flip
  - Exact nonlinear B_0-cancellation identity: Proj_{B0\\{0}}(p_I^2 + 2 p_I u_I + u_I^2) = u_I
  - Normalized additive energy E_add / M^3 and L4_non_dc
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import pathlib
import time
from typing import Any

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[4]
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

SEED_FILES = {
    "C_7^3_M33": REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
    "C_7^4_M108": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt",
    "C_7^5_M367": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt",
    "C_7^6_M1118": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d6_M1118.txt",
}

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        toks = (
            line.replace("(", " ").replace(")", " ")
            .replace("[", " ").replace("]", " ")
            .replace(",", " ").split()
        )
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(ch) for ch in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def load_c5_quad_kf() -> list[tuple[int, ...]]:
    cal_path = REPO / "scripts/calibration_suite.py"
    spec = importlib.util.spec_from_file_location("cal_suite_c23_ro", cal_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return [tuple(int(x) for x in p) for p in mod.c5_nonlinear_keyed_flat_4d()]


def analyze_code(name: str, q: int, pts: list[tuple[int, ...]]) -> dict[str, Any]:
    m = len(pts)
    d = len(pts[0])
    n_tot = q ** d
    mf = float(m)
    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    vt_d = vt_q ** d

    # Build indicator grid and FFT
    ind = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        ind[p] = 1.0
    assert abs(float(np.sum(ind)) - mf) < 1e-12
    F = np.fft.fftn(ind)
    assert abs(float(F[(0,) * d].real) - mf) < 1e-11
    parseval_err = abs(float(np.sum(np.abs(F) ** 2)) / float(n_tot) - mf)
    assert parseval_err < 1e-10 * mf

    # Exact B_0 mask: all coordinates in {0, 1, ..., r-1, q-(r-1), ..., q-1}
    r = (q - 1) // 2
    b0_1d = np.array([min(k, q - k) <= r - 1 for k in range(q)], dtype=bool)
    b0_mask = b0_1d.copy()
    for _ in range(d - 1):
        b0_mask = np.logical_and.outer(b0_mask, b0_1d)
    b0_nz = b0_mask.copy()
    b0_nz[(0,) * d] = False
    b_ge1 = ~b0_mask
    n_b0_nz = int(np.sum(b0_nz))
    n_b_ge1 = int(np.sum(b_ge1))
    assert 1 + n_b0_nz + n_b_ge1 == n_tot

    # Real-space decomposition 1_I = p_I + u_I
    p_I = np.fft.ifftn(F * (~b0_nz)).real
    u_I = np.fft.ifftn(F * b0_nz).real
    decomp_err = float(np.max(np.abs(p_I + u_I - ind)))
    orth_err = abs(float(np.sum(p_I * u_I)))
    assert decomp_err < 1e-12, f"{name}: decomp_err={decomp_err}"
    assert orth_err < 1e-10 * mf, f"{name}: orth_err={orth_err}"
    assert abs(float(np.sum(p_I)) - mf) < 1e-10 * mf
    assert abs(float(np.sum(u_I))) < 1e-10 * mf

    # Physical-space negativity of p_I
    neg_mask = p_I < 0.0
    neg_mask_strict = p_I < -1e-12
    min_p = float(np.min(p_I))
    max_p = float(np.max(p_I))
    neg_l1 = float(np.sum(np.abs(p_I[neg_mask])) / mf)
    neg_l2 = float(np.sum(p_I[neg_mask] ** 2) / mf)
    frac_neg = float(np.mean(neg_mask_strict))

    # Exact 2^d-clique convolution: y[v] = sum_{s in {0,1}^d} x[v + s]
    h_1 = np.zeros(q, dtype=np.float64)
    h_1[0] = 1.0
    h_1[1] = 1.0
    h_fft_1d = np.conj(np.fft.fft(h_1))
    H_fft = h_fft_1d.copy()
    for _ in range(d - 1):
        H_fft = np.multiply.outer(H_fft, h_fft_1d)

    y_ind = np.fft.ifftn(F * H_fft).real
    y_ind_round_err = float(np.max(np.abs(y_ind - np.round(y_ind))))
    y_ind_max = float(np.max(y_ind))
    assert y_ind_round_err < 1e-10, f"{name}: non-Boolean y_ind err={y_ind_round_err}"
    assert abs(y_ind_max - 1.0) < 1e-10, f"{name}: not independent set, max y_ind={y_ind_max}"

    y_p = np.fft.ifftn(F * (~b0_nz) * H_fft).real
    clique_max_p = float(np.max(y_p))
    clique_min_p = float(np.min(y_p))
    clique_overshoot_p = float(clique_max_p - 1.0)
    clique_overshoot_scaled = float((vt_d / mf) * clique_max_p - 1.0)

    two_d = float(1 << d)
    psi_ind = float(np.sum(y_ind ** 2) / (two_d * mf))
    phi_ind = float(np.sum(ind ** 2) / mf)
    e_edge_ind = float(psi_ind - phi_ind)
    assert abs(e_edge_ind) < 1e-10, f"{name}: e_edge_ind={e_edge_ind}"

    psi_p = float(np.sum(y_p ** 2) / (two_d * mf))
    phi_p = float(np.sum(p_I ** 2) / mf)
    e_edge_p = float(psi_p - phi_p)

    # Exact nonlinear B_0-cancellation identity: Proj_{B0\{0}}(p_I^2 + 2 p_I u_I + u_I^2) = u_I
    P2_B0 = np.fft.fftn(p_I ** 2) * b0_nz
    TwoPU_B0 = np.fft.fftn(2.0 * p_I * u_I) * b0_nz
    U2_B0 = np.fft.fftn(u_I ** 2) * b0_nz
    U_B0 = F * b0_nz
    id_resid = float(np.max(np.abs(P2_B0 + TwoPU_B0 + U2_B0 - U_B0)) / mf)
    assert id_resid < 1e-11, f"{name}: B0 identity resid={id_resid}"

    scale = math.sqrt(float(n_tot) * mf)
    norm_u = float(np.linalg.norm(U_B0) / scale)
    norm_p2_b0 = float(np.linalg.norm(P2_B0) / scale)
    norm_2pu_b0 = float(np.linalg.norm(TwoPU_B0) / scale)
    norm_u2_b0 = float(np.linalg.norm(U2_B0) / scale)

    r_b0 = float(norm_p2_b0 / norm_u) if norm_u > 1e-12 else 0.0
    delta_theta = float(1.0 - mf / vt_d)
    p2_b0_sq_over_delta = float((norm_p2_b0 ** 2) / delta_theta) if delta_theta > 1e-12 else 0.0
    p2_b0_over_3_7_d = float(norm_p2_b0 / ((3.0 / 7.0) ** d)) if q == 7 else None

    # Exact additive energy E_add / M^3 and L4_non_dc
    f_abs = np.abs(F)
    e_add_norm = float(np.sum(f_abs ** 4) / (float(n_tot) * (mf ** 3)))
    f_ratio_4 = (f_abs / mf) ** 4
    l4_non_dc = float(np.sum(f_ratio_4) - 1.0)

    return {
        "name": name,
        "q": q,
        "d": d,
        "M": m,
        "vt_d": vt_d,
        "Delta_theta": delta_theta,
        "n_B0_nz": n_b0_nz,
        "n_B_ge1": n_b_ge1,
        "decomp_err": decomp_err,
        "id_resid": id_resid,
        "min_p": min_p,
        "max_p": max_p,
        "neg_L1": neg_l1,
        "neg_L2": neg_l2,
        "frac_neg": frac_neg,
        "clique_max_p": clique_max_p,
        "clique_min_p": clique_min_p,
        "clique_overshoot_p": clique_overshoot_p,
        "clique_overshoot_scaled": clique_overshoot_scaled,
        "Phi_p": phi_p,
        "Psi_p": psi_p,
        "E_edge_p": e_edge_p,
        "norm_u": norm_u,
        "norm_p2_B0": norm_p2_b0,
        "norm_2pu_B0": norm_2pu_b0,
        "norm_u2_B0": norm_u2_b0,
        "R_B0": r_b0,
        "norm_p2_B0_over_3_7_d": p2_b0_over_3_7_d,
        "norm_p2_B0_sq_over_Delta": p2_b0_sq_over_delta,
        "E_add_over_M3": e_add_norm,
        "L4_non_dc": l4_non_dc,
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    c5_codes = [
        ("C_5^2_lin", 5, [(t, (2 * t) % 5) for t in range(5)]),
        ("C_5^4_lin", 5, [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]),
        ("C_5^4_quad_kf", 5, load_c5_quad_kf()),
        ("C_5^4_cubic_kf", 5, [(u, (2 * u) % 5, (v + u * u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]),
        ("C_5^4_asym_kf", 5, [(u, (2 * u) % 5, v, (2 * v) % 5 if u == 0 else (3 * v) % 5) for u in range(5) for v in range(5)]),
    ]
    c7_opt_10 = [
        (0, 0), (0, 2), (1, 4), (2, 0), (2, 2),
        (3, 4), (4, 1), (4, 6), (5, 3), (6, 5),
    ]
    c7_codes: list[tuple[str, int, list[tuple[int, ...]]]] = [("C_7^2_opt_10", 7, c7_opt_10)]
    for name, spath in SEED_FILES.items():
        assert spath.exists(), f"Missing seed: {spath}"
        c7_codes.append((name, 7, load_seed(spath)))

    rows = [analyze_code(n, q, pts) for n, q, pts in c5_codes + c7_codes]

    # Verify C_5 null separation across all 5 codes (linear + nonlinear keyed-flat!)
    c5_rows = [r for r in rows if r["q"] == 5]
    max_c5_err = max(
        max(r["norm_u"], r["norm_p2_B0"], r["neg_L1"], abs(r["clique_overshoot_p"]), abs(r["E_edge_p"]))
        for r in c5_rows
    )
    assert max_c5_err < 1e-11, f"C_5 null-separation violated: {max_c5_err}"

    c7_rows = [r for r in rows if r["q"] == 7]
    d5_d6_e_edge = {r["name"]: r["E_edge_p"] for r in c7_rows if r["d"] >= 5}
    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Alpha-Kernel-Projection-Idempotence",
            "chunk": 23,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "n_codes": len(rows),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "codes": rows,
        "summary": {
            "C5_max_null_defect": float(max_c5_err),
            "C5_all_zero_to_1e11": bool(max_c5_err < 1e-11),
            "C7_norm_u_by_d": {str(r["d"]): round(r["norm_u"], 6) for r in c7_rows},
            "C7_norm_p2_B0_by_d": {str(r["d"]): round(r["norm_p2_B0"], 6) for r in c7_rows},
            "C7_p2_B0_over_3_7_d": {str(r["d"]): round(r["norm_p2_B0_over_3_7_d"], 4) for r in c7_rows},
            "C7_R_B0_by_d": {str(r["d"]): round(r["R_B0"], 6) for r in c7_rows},
            "C7_neg_L1_by_d": {str(r["d"]): round(r["neg_L1"], 6) for r in c7_rows},
            "C7_E_edge_p_by_d": {str(r["d"]): round(r["E_edge_p"], 6) for r in c7_rows},
            "C7_d5_d6_E_edge_positive": bool(all(v > 0.0 for v in d5_d6_e_edge.values())),
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    s = res["summary"]
    lines = [
        "# Chunk 23 — `Alpha-Kernel-Projection-Idempotence` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Exact `1_I = p_I + u_I` Boolean-Idempotence & `B_0`-Cancellation Table (`10` Codes)",
        "",
        "| Code | `d` | `M` | `norm_u` | `norm_p2_B0` | `R_B0` | `p2_B0/(3/7)^d` | `min_p` | `neg_L1` | `clique_max_p` | `E_edge_p` | `E_add/M^3` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in res["codes"]:
        rat = f"{r['norm_p2_B0_over_3_7_d']:.4f}" if r["norm_p2_B0_over_3_7_d"] is not None else "n/a"
        lines.append(
            f"| `{r['name']}` | {r['d']} | {r['M']} | {r['norm_u']:.6f} | {r['norm_p2_B0']:.6f} | "
            f"{r['R_B0']:.4f} | {rat} | {r['min_p']:.5f} | {r['neg_L1']:.5f} | {r['clique_max_p']:.5f} | "
            f"{r['E_edge_p']:.6f} | {r['E_add_over_M3']:.5f} |"
        )
    lines.extend(
        [
            "",
            "## 2. Summary",
            "",
            f"- `C_5` max null defect across all 5 linear + keyed-flat codes: `{s['C5_max_null_defect']:.3e}` (`< 1e-11`: `{s['C5_all_zero_to_1e11']}`)",
            f"- `C_7` `norm_p2_B0 / (3/7)^d`: `{s['C7_p2_B0_over_3_7_d']}`",
            f"- `C_7` `R_B0 = ||Proj_B0(p_I^2)|| / ||u_I||`: `{s['C7_R_B0_by_d']}`",
            f"- `C_7` `E_edge_p` positive at `d = 5, 6` (past `exp121` sign flip): `{s['C7_d5_d6_E_edge_positive']}` (`{s['C7_E_edge_p_by_d']}`)",
        ]
    )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
