#!/usr/bin/env python3
"""Standalone residual checker for the unrestricted EA zero-error ensemble
on C7 strong-square (49 vertices) at m messages.

Implemented directly from the exact definition, NOT importing optimizer code
or common/c7sq.py:

  finite r >= 1; rho (r x r) PSD trace 1; beta_i^u (r x r) PSD, i=0..m-1,
  u in V (49 vertices of C7 x C7, strong product = closed-neighborhood
  confusability):
      sum_{u in V} beta_i^u = rho                 for every message i
      beta_i^u beta_j^v = 0                       for every i != j
                                                  and every confusable pair u ~ v
  where u ~ v iff circular distance <= 1 in BOTH coordinates (u == v allowed).

Residual metric (identical convention to the campaign's prior audits):
  residual_metric = max(sum_residual_max_abs, cross_product_fro_max)
with sum_residual_max_abs = max_i max_{a,b} |(sum_u beta_i^u - rho)[a,b]|
and cross_product_fro_max = max_{i<j, u~v} || beta_i^u beta_j^v ||_F.

Every residual is a float64 diagnostic only.  Nothing here is an exact
certificate.  A numerical survivor needs residual_metric < 1e-12 AND a
separate exact algebraic/cyclotomic lift.

Run with:
  CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      independent_residual.py --npz candidate.npz [--out report.json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys

import numpy as np

N = 7
NV = N * N
VERT = [(x, y) for x in range(N) for y in range(N)]
TOL = 1e-12


def _circ_dist(a: int, b: int) -> int:
    d = abs(int(a) - int(b)) % N
    return min(d, N - d)


def confusable(u: int, v: int) -> bool:
    """Closed-neighbourhood confusability on C7 strong-square."""
    x1, y1 = VERT[u]
    x2, y2 = VERT[v]
    return _circ_dist(x1, x2) <= 1 and _circ_dist(y1, y2) <= 1


def build_confusability():
    M = np.zeros((NV, NV), dtype=bool)
    for u in range(NV):
        for v in range(NV):
            M[u, v] = confusable(u, v)
    return M


M_FULL = build_confusability()
NEIGH = np.array([[v for v in range(NV) if M_FULL[u, v]] for u in range(NV)], dtype=np.int64)
assert M_FULL.shape == (NV, NV)
assert (M_FULL == M_FULL.T).all()
assert int(M_FULL.sum()) == NV * 9 == 441
assert NEIGH.shape == (NV, 9)
UNORDERED_EDGES = int((NV * 9 - NV) // 2)
assert UNORDERED_EDGES == 196


def _hermitian_error(a: np.ndarray) -> float:
    if a.size == 0:
        return 0.0
    return float(np.max(np.abs(a - a.conj().swapaxes(-1, -2))))


def _min_eig_hermitian(a: np.ndarray) -> np.ndarray:
    """eigvalsh on the Hermitian symmetrization (never on raw non-Hermitian)."""
    h = 0.5 * (a + a.conj().swapaxes(-1, -2))
    return np.linalg.eigvalsh(h)


def verify_ensemble(rho, betas, tol: float = TOL) -> dict:
    """Independent numeric audit of one ensemble.

    rho: (r,r); betas: (m,NV,r,r) indexed [message, vertex, row, col].
    Returns a JSON-serialisable dict.
    """
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    if betas.ndim != 4:
        raise ValueError(f"betas must be 4-D (m,49,r,r); got shape {betas.shape}")
    m, nv, r, r2 = betas.shape
    if nv != NV:
        raise ValueError(f"betas axis 1 must be 49 vertices; got {nv}")
    if r != r2:
        raise ValueError(f"betas not square in last two axes: {betas.shape}")
    if rho.shape != (r, r):
        raise ValueError(f"rho shape {rho.shape} incompatible with betas rank {r}")

    finite = bool(np.isfinite(rho).all() and np.isfinite(betas).all())
    out: dict = {
        "m": int(m),
        "r": int(r),
        "vertices": int(NV),
        "ordered_confusable_pairs_per_message_pair": int(M_FULL.sum()),
        "unordered_confusable_edges": int(UNORDERED_EDGES),
        "finite": finite,
        "tolerance": float(tol),
    }
    if not finite:
        out["error"] = "non-finite entries"
        return out

    # --- Hermiticity -----------------------------------------------------
    herr_rho = _hermitian_error(rho)
    herr_beta = _hermitian_error(betas) if betas.size else 0.0

    # --- eigenvalues of Hermitian symmetrizations ------------------------
    eig_rho_all = _min_eig_hermitian(rho)
    min_eig_rho = float(eig_rho_all[0])
    eig_beta_all = _min_eig_hermitian(betas)  # (m, 49, r) ascending
    min_eig_beta = float(np.min(eig_beta_all)) if eig_beta_all.size else 0.0
    worst_beta_flat = int(np.argmin(eig_beta_all.reshape(-1))) if eig_beta_all.size else 0
    worst_beta_i, worst_beta_u, _ = np.unravel_index(worst_beta_flat, eig_beta_all.shape)

    # --- trace -----------------------------------------------------------
    trace_rho = complex(np.trace(rho))
    trace_rho_abs_err = float(abs(trace_rho - 1.0))
    beta_traces = np.trace(betas, axis1=-2, axis2=-1).real  # (m, 49)
    msg_trace_sums = beta_traces.sum(axis=1)  # (m,)
    trace_msg_sum_abs_err = float(np.max(np.abs(msg_trace_sums - 1.0)))
    sum_trace_abs_err = float(np.max(np.abs(betas.sum(axis=1).trace(axis1=-2, axis2=-1) - trace_rho)))

    # --- completeness: sum_u beta_i^u = rho for every message i ----------
    sums = betas.sum(axis=1)  # (m, r, r)
    sum_diff = sums - rho[None, :, :]
    sum_residual_max_abs = float(np.max(np.abs(sum_diff))) if sum_diff.size else 0.0
    sum_residual_fro_max = float(np.max(np.linalg.norm(sum_diff.reshape(m, -1), axis=1))) if m else 0.0
    rho_fro = float(np.linalg.norm(rho))

    # --- cross-message products on confusable ordered pairs -------------
    cross_fro = 0.0
    cross_max_abs = 0.0
    trace_prod_max_nontrivial = 0.0
    worst_cross = None
    pair_count = 0
    for i in range(m):
        bi = betas[i]  # (49,r,r)
        for j in range(i + 1, m):
            bconf = betas[j][NEIGH]  # (49,9,r,r)
            # (49,1,r,r) @ (49,9,r,r) -> (49,9,r,r), block u,v = Bi[u] Bj[v]
            prod = np.matmul(bi[:, None, :, :], bconf)
            fro = np.sqrt(np.sum(np.abs(prod) ** 2, axis=(-2, -1)))  # (49,9)
            pair_count += int(fro.size)
            idx = int(np.argmax(fro))
            val = float(fro.reshape(-1)[idx])
            if val > cross_fro:
                cross_fro = val
                u_i, v_i = np.unravel_index(idx, fro.shape)
                worst_cross = {"i": int(i), "j": int(j), "u": int(u_i),
                               "v": int(NEIGH[u_i, v_i]), "fro": val}
            ma = float(np.max(np.abs(prod)))
            if ma > cross_max_abs:
                cross_max_abs = ma
            tr = np.abs(np.trace(prod, axis1=-2, axis2=-1))
            nz = fro > 1e-14
            if np.any(nz):
                tval = float(np.max(tr[nz]))
                if tval > trace_prod_max_nontrivial:
                    trace_prod_max_nontrivial = tval

    denom = max(rho_fro, 1e-300)
    sum_residual_rel = float(sum_residual_max_abs / denom)
    cross_product_fro_rel = float(cross_fro / max(rho_fro ** 2, 1e-300))
    residual_metric = float(max(sum_residual_max_abs, cross_fro))
    relative_residual = float(max(sum_residual_rel, cross_product_fro_rel))

    # --- uniform-ensemble artifact diagnostic ---------------------------
    # beta_i^u = rho/49 for all i,u is ALWAYS a near-feasible ensemble: sum
    # residual 0, cross product = rho^2/2401 on every confusable pair.  The
    # resulting residual floor ||rho^2||_F/2401 is generally far above 1e-12
    # and is not a code.  Flag candidates of this trivial family.
    uniform = rho[None, None, :, :] / float(NV)
    udiff = betas - uniform
    ufro = np.sqrt(np.sum(np.abs(udiff) ** 2, axis=(-2, -1)))  # (m,49)
    uniform_dev_fro_max = float(np.max(ufro))
    uniform_dev_fro_total = float(np.sqrt(np.sum(np.abs(udiff) ** 2)))
    uniform_max_abs_dev = float(np.max(np.abs(udiff)))
    uniform_dev_rel = float(uniform_dev_fro_max / max(rho_fro, 1e-300))
    rho2_fro = float(np.linalg.norm(rho @ rho, "fro"))
    uniform_floor_cross_pred = float(rho2_fro / float(NV * NV))  # 2401 = 49^2
    uniform_floor_cross_ratio = float(cross_fro / max(uniform_floor_cross_pred, 1e-300))
    uniform_artifact = bool(uniform_dev_rel <= 1e-10)
    if uniform_artifact:
        uniform_class = "uniform_artifact"
    elif uniform_dev_rel <= 1e-5:
        uniform_class = "near_uniform"
    else:
        uniform_class = "nonuniform"
    matches_uniform_floor = bool(abs(uniform_floor_cross_ratio - 1.0) <= 1e-6)
    uniform_branch = bool((uniform_class != "nonuniform") or matches_uniform_floor)

    # numeric rank of rho exactly as the campaign verifier counts it
    numeric_rank_rho = int(np.sum(eig_rho_all > 1e-9))
    rho_eig_min = float(eig_rho_all[0])
    rho_eig_max = float(eig_rho_all[-1])

    psd_within_1e9 = bool(min_eig_rho >= -1e-9 and min_eig_beta >= -1e-9)
    psd_within_1e12 = bool(min_eig_rho >= -1e-12 and min_eig_beta >= -1e-12)
    below_tol = bool(
        herr_rho <= tol
        and herr_beta <= tol
        and min_eig_rho >= -tol
        and min_eig_beta >= -tol
        and sum_residual_max_abs <= tol
        and cross_fro <= tol
        and trace_rho_abs_err <= tol
        and residual_metric <= tol
    )

    out.update({
        "rho_fro": rho_fro,
        "hermiticity_rho": herr_rho,
        "hermiticity_beta_max": herr_beta,
        "min_eig_rho": min_eig_rho,
        "min_eig_beta": min_eig_beta,
        "worst_beta_entry": {"message": int(worst_beta_i), "vertex": int(worst_beta_u)},
        "trace_rho_real": float(trace_rho.real),
        "trace_rho_imag": float(trace_rho.imag),
        "trace_rho_abs_err": trace_rho_abs_err,
        "trace_msg_sum_max_abs_err": trace_msg_sum_abs_err,
        "trace_sum_vs_rho_max_abs_err": sum_trace_abs_err,
        "sum_residual_max_abs": sum_residual_max_abs,
        "sum_residual_fro_max": sum_residual_fro_max,
        "sum_residual": sum_residual_max_abs,  # campaign convention
        "sum_residual_rel": sum_residual_rel,
        "cross_product_fro_max": cross_fro,
        "cross_product_max_abs": cross_max_abs,
        "cross_product_fro_rel": cross_product_fro_rel,
        "trace_product_abs_max_nontrivial": trace_prod_max_nontrivial,
        "worst_cross": worst_cross,
        "cross_pairs_tested": int(pair_count),
        "residual_metric": residual_metric,
        "relative_residual": relative_residual,
        "uniform_dev_fro_max": uniform_dev_fro_max,
        "uniform_dev_fro_total": uniform_dev_fro_total,
        "uniform_max_dev": uniform_dev_fro_max,
        "uniform_fro_dev": uniform_dev_fro_total,
        "uniform_max_abs_dev": uniform_max_abs_dev,
        "uniform_dev_rel": uniform_dev_rel,
        "uniform_floor_cross_pred": uniform_floor_cross_pred,
        "uniform_floor_cross_ratio": uniform_floor_cross_ratio,
        "uniform_artifact": uniform_artifact,
        "uniform_class": uniform_class,
        "matches_uniform_floor": matches_uniform_floor,
        "on_uniform_floor": matches_uniform_floor,
        "uniform_branch": uniform_branch,
        "rho_eig_min": rho_eig_min,
        "rho_eig_max": rho_eig_max,
        "rho_eigen_spread": float(rho_eig_max - rho_eig_min),
        "numeric_rank_rho": numeric_rank_rho,
        "psd_within_1e-9": psd_within_1e9,
        "psd_within_1e-12": psd_within_1e12,
        "feasible_numeric_1e-12": below_tol,
        "note": ("numeric residuals only; not an exact certificate" if below_tol
                 else "NOT a numerical witness: residual_metric >= 1e-12 or PSD/hermiticity/trace failed"),
    })
    return out


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_npz_ensemble(path: str, rho_key: str = "rho", effects_key: str = "betas"):
    with np.load(path, allow_pickle=False) as z:
        keys = list(z.files)
        if rho_key not in keys or effects_key not in keys:
            raise KeyError(f"{path}: missing keys {rho_key}/{effects_key}; have {keys}")
        rho = np.array(z[rho_key], dtype=np.complex128)
        betas = np.array(z[effects_key], dtype=np.complex128)
    return rho, betas


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="standalone EA zero-error ensemble residual checker")
    ap.add_argument("--npz", required=True)
    ap.add_argument("--rho-key", default="rho")
    ap.add_argument("--effects-key", default="betas")
    ap.add_argument("--tol", type=float, default=TOL)
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)
    rho, betas = load_npz_ensemble(args.npz, args.rho_key, args.effects_key)
    rep = verify_ensemble(rho, betas, tol=args.tol)
    rep["npz"] = os.path.abspath(args.npz)
    rep["npz_sha256"] = sha256_file(args.npz)
    rep["rho_key"] = args.rho_key
    rep["effects_key"] = args.effects_key
    text = json.dumps(rep, indent=2, sort_keys=True)
    if args.out:
        with open(args.out, "w") as fh:
            fh.write(text + "\n")
    print(text)
    return 0 if rep.get("finite", False) else 2


if __name__ == "__main__":
    sys.exit(main())
