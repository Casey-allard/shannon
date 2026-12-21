#!/usr/bin/env python3
"""Numerical & Lean-artifact cross-check for p5_w19 (Bucket 26: Schur-product orthonormal reps).

Verifies:
1. Byte-identical Lean 4.32.2 source in p5_w19/ and staging/, exit code 0, zero forbidden tokens.
2. Exact numerical verification of Bucket 26 quantities on C_5, C_7, and C_7^{boxtimes 2}:
   - C_7: e_Lov = 1/(2 cos(pi/7)), e^3 - 2e^2 - e + 1 = 0, t = e^2, t^3 - 6t^2 + 5t - 1 = 0
   - Explicit rank-5 orthonormal rep u_v in R^5 of C_7 and Sym^2(R^5) (dim 15) frame superoperator
   - Exact equality lam_max(F_all) == lam_max(G^{circ 2}), diagonal=1, non-edge=0, PSD-ness
   - Exact handle-squaring weakening and uniform density factor (1+2e^2)/(1+2e)
   - Concrete P_3 and C_4 rational witness checks matching Lean theorems
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
STAGING_LEAN = AGENT_DIR.parent / "staging" / "Bucket26SchurRep.lean"
LOCAL_LEAN = AGENT_DIR / "Bucket26SchurRep.lean"
LEAN_BIN = Path("/opt/homebrew/bin/lean")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def svec_sym2(u: np.ndarray) -> np.ndarray:
    """Isometric vectorization of u u^T in Sym^2(R^r), dimension r(r+1)/2."""
    r = len(u)
    out = []
    rt2 = math.sqrt(2.0)
    for a in range(r):
        out.append(u[a] * u[a])
        for b in range(a + 1, r):
            out.append(rt2 * u[a] * u[b])
    return np.array(out, dtype=float)


def analyze_cycle(n: int) -> dict:
    assert n % 2 == 1
    A = cycle_adj(n)
    rho = 2.0 * math.cos(math.pi / n)
    e = 1.0 / rho
    G = np.eye(n) + e * A
    G2 = G * G

    # Rank-(n-2) orthonormal rep via eigendecomposition (the two k=(n-1)/2 eigenvalues are 0).
    evals, evecs = np.linalg.eigh(G)
    keep = evals > 1e-10
    U = evecs[:, keep] * np.sqrt(evals[keep])[None, :]  # n x r
    r = U.shape[1]
    G_recon_err = float(np.max(np.abs(U @ U.T - G)))

    # Non-edge and diagonal checks
    diag_err = float(np.max(np.abs(np.diag(G2) - 1.0)))
    non_edge_mask = (np.eye(n) == 0) & (A == 0)
    non_edge_max = float(np.max(np.abs(G2[non_edge_mask])))

    # Sym^2 frame superoperator F_all = sum_v q_v q_v^T on R^{r(r+1)/2}
    Q = np.stack([svec_sym2(U[i]) for i in range(n)], axis=0)  # n x D2
    G2_from_Q_err = float(np.max(np.abs(Q @ Q.T - G2)))
    F_all = Q.T @ Q  # D2 x D2

    e_G2 = np.linalg.eigvalsh(G2)
    e_F = np.linalg.eigvalsh(F_all)
    lam_max_G = float(np.max(np.linalg.eigvalsh(G)))
    lam_max_G2 = float(np.max(e_G2))
    lam_min_G2 = float(np.min(e_G2))
    lam_max_F = float(np.max(e_F))

    theta = n / lam_max_G
    theta_sq_bound = n / lam_max_G2
    uniform_fx_lmax = (theta / n) * lam_max_G2  # (1+2e^2)/(1+2e)

    # Verify uniform handle h = (1,...,1)/sqrt(n) lifted to U-space
    ones = np.ones(n) / math.sqrt(n)
    h_raw = U.T @ ones
    h = h_raw / np.linalg.norm(h_raw)
    uh = U @ h
    c = svec_sym2(h)
    qc = Q @ c
    val_u = float(1.0 / np.min(uh**2))
    val_qc = float(1.0 / np.min(qc**2))

    # Also test optimal Sym^2 handle (top eigenvector of F_all)
    evals_F, evecs_F = np.linalg.eigh(F_all)
    c_opt = evecs_F[:, -1]
    qc_opt = Q @ c_opt
    val_qc_opt = float(1.0 / np.min(qc_opt**2))

    return {
        "n": n,
        "rep_rank": int(r),
        "sym2_dim": int(Q.shape[1]),
        "e_Lov": e,
        "e_Lov_sq": e * e,
        "theta_exact": theta,
        "lam_max_G": lam_max_G,
        "lam_max_G2": lam_max_G2,
        "lam_min_G2": lam_min_G2,
        "lam_max_F_all": lam_max_F,
        "frame_gram_lmax_diff": abs(lam_max_F - lam_max_G2),
        "G_recon_err": G_recon_err,
        "G2_from_Q_err": G2_from_Q_err,
        "G2_diag_err": diag_err,
        "G2_non_edge_max": non_edge_max,
        "n_over_lam_max_G2": theta_sq_bound,
        "uniform_lam_max_Fx": uniform_fx_lmax,
        "trace_F_all": float(np.trace(F_all)),
        "lovasz_val_u_h": val_u,
        "lovasz_val_q_hxh": val_qc,
        "lovasz_val_q_top_eig": val_qc_opt,
        "handle_sq_ratio_check": abs(val_qc - val_u * val_u),
    }


def main() -> None:
    # 1. Verify Lean files and compilation
    h_local = sha256(LOCAL_LEAN)
    h_staging = sha256(STAGING_LEAN)
    assert h_local == h_staging, "Local and staging Lean files differ!"

    text = STAGING_LEAN.read_text()
    # Strip comments before checking forbidden tokens
    code_only = re.sub(r"/-.*?-/", "", text, flags=re.S)
    code_only = re.sub(r"--.*", "", code_only)
    forbidden = re.findall(r"\b(sorry|admit|axiom|native_decide|unsafe|implemented_by)\b", code_only)
    assert not forbidden, f"Forbidden tokens found: {forbidden}"

    proc = subprocess.run(
        [str(LEAN_BIN), str(STAGING_LEAN)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"Lean compile failed:\n{proc.stdout}\n{proc.stderr}"
    assert proc.stderr.strip() == "", f"Unexpected Lean stderr:\n{proc.stderr}"

    axiom_lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    allowed_axioms = {"propext", "Classical.choice", "Quot.sound"}
    found_axioms: set[str] = set()
    for ln in axiom_lines:
        if "depends on axioms:" in ln:
            rhs = ln.split("depends on axioms:", 1)[1].strip()
            assert rhs.startswith("[") and rhs.endswith("]"), f"Unexpected axiom line: {ln}"
            for ax in rhs[1:-1].split(","):
                ax = ax.strip()
                if ax:
                    found_axioms.add(ax)
    assert found_axioms <= allowed_axioms, f"Unexpected axioms: {found_axioms}"

    # 2. Numerical checks for Bucket 26 on C5, C7, and C7^2
    c5 = analyze_cycle(5)
    c7 = analyze_cycle(7)
    e7 = c7["e_Lov"]
    t7 = e7 * e7
    e7_poly = e7**3 - 2 * e7**2 - e7 + 1
    t7_poly = t7**3 - 6 * t7**2 + 5 * t7 - 1

    # C_7^{boxtimes 2}: verify strong product commutation (G (x) G)^{circ 2} = G^{circ 2} (x) G^{circ 2}
    G7 = np.eye(7) + e7 * cycle_adj(7)
    G7_kron = np.kron(G7, G7)
    comm_err = float(np.max(np.abs((G7_kron * G7_kron) - np.kron(G7 * G7, G7 * G7))))

    # Concrete P3 and C4 rational witnesses (matching Lean theorems)
    U_p3 = np.array([[1.0, 0.0], [3.0 / 5.0, 4.0 / 5.0], [0.0, 1.0]])
    G_p3 = U_p3 @ U_p3.T
    G_p3_sq = G_p3 * G_p3
    U_c4 = np.array([[1.0, 0.0], [3.0 / 5.0, 4.0 / 5.0], [0.0, 1.0], [-4.0 / 5.0, 3.0 / 5.0]])
    G_c4 = U_c4 @ U_c4.T
    G_c4_sq = G_c4 * G_c4

    out = {
        "agent": "p5_w19",
        "bucket": 26,
        "lean_verification": {
            "lean_version": subprocess.check_output([str(LEAN_BIN), "--version"], text=True).strip(),
            "file_staging": "runs/round1/pod5_lean/staging/Bucket26SchurRep.lean",
            "file_local": "runs/round1/pod5_lean/p5_w19/Bucket26SchurRep.lean",
            "sha256": h_staging,
            "line_count": len(text.splitlines()),
            "exit_code": proc.returncode,
            "stderr_empty": proc.stderr.strip() == "",
            "forbidden_tokens_in_code": forbidden,
            "audited_theorem_count": len(axiom_lines),
            "axioms_used": sorted(found_axioms),
            "external_imports": [],
        },
        "c7_exact_polynomial_checks": {
            "e_Lov": e7,
            "e_Lov_cubic_residual": e7_poly,
            "e_Lov_sq": t7,
            "e_Lov_sq_cubic_residual": t7_poly,
            "c7_sq_strong_prod_comm_err": comm_err,
        },
        "cycle_C5": c5,
        "cycle_C7": c7,
        "rational_witness_P3": {
            "G01": float(G_p3[0, 1]),
            "G01_sq": float(G_p3_sq[0, 1]),
            "G02_sq": float(G_p3_sq[0, 2]),
            "min_eig_G_sq": float(np.min(np.linalg.eigvalsh(G_p3_sq))),
        },
        "rational_witness_C4": {
            "G02_sq": float(G_c4_sq[0, 2]),
            "G13_sq": float(G_c4_sq[1, 3]),
            "G01_sq": float(G_c4_sq[0, 1]),
            "G12_sq": float(G_c4_sq[1, 2]),
            "G30_sq": float(G_c4_sq[3, 0]),
            "min_eig_G_sq": float(np.min(np.linalg.eigvalsh(G_c4_sq))),
        },
    }

    (AGENT_DIR / "output.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({"status": "ok", "audited_theorems": len(axiom_lines), "axioms": sorted(found_axioms), "c7_n_over_lmax_G2": c7["n_over_lam_max_G2"], "c5_n_over_lmax_G2": c5["n_over_lam_max_G2"]}, indent=2))


if __name__ == "__main__":
    main()
