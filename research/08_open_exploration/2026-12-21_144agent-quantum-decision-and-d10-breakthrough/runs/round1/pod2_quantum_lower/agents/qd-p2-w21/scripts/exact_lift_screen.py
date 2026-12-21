#!/usr/bin/env python3
"""Exact-lift readiness screen for numerical EA zero-error ensembles.

For every entry of rho and beta_i^u (real and imaginary parts separately) the
screen measures distance to a finite dictionary of *simple algebraic values*:

  * small rationals p/q (q <= 28, |p/q| <= 8),
  * quadratic surds +-sqrt(k)/q for squarefree k <= 42, q <= 28,
  * low-height Q(zeta7) elements (1/m) * sum_{j=0}^5 c_j zeta7^j,
    c_j in {-1,0,1} (m <= 28) or c_j in {-2..2} (m <= 14).

It also runs continued-fraction rational reconstruction (max denominator
10^4) on a deterministic subsample of up to 4096 unique entry values.

NOTE: this is a heuristic screen, not an exactness proof.  An exact lift still
requires algebraic reconstruction + exact arithmetic (Q(zeta7)/Fraction)
verification of Hermiticity, PSD, completeness and orthogonality.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from fractions import Fraction

import numpy as np

_DICT_CACHE = None


def _zeta7_powers():
    return np.array([np.exp(2j * np.pi * k / 7.0) for k in range(6)], dtype=np.complex128)


def build_simple_dictionary() -> np.ndarray:
    """Sorted float64 array of real values that are 'simple algebraic'."""
    global _DICT_CACHE
    if _DICT_CACHE is not None:
        return _DICT_CACHE
    values = []

    # (1) small rationals p/q, q <= 28, |p/q| <= 8
    rats = set()
    for q in range(1, 29):
        for p in range(-8 * q, 8 * q + 1):
            rats.add(Fraction(p, q))
    values.extend(float(f) for f in rats)

    # (2) quadratic surds +-sqrt(k)/q
    squarefree = [1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 21, 22, 26, 30, 35, 42]
    surds = []
    for k in squarefree:
        r = np.sqrt(float(k))
        for q in range(1, 29):
            surds.append(r / q)
            surds.append(-r / q)
    values.extend(surds)

    # (3) low-height Q(zeta7) real/imag parts
    z = _zeta7_powers()
    # c in {-1,0,1}^6, denominators 1..28
    c1 = np.array(np.meshgrid(*([[-1, 0, 1]] * 6), indexing="ij")).reshape(6, -1).T.astype(np.float64)
    elems1 = c1 @ z  # (729,)
    for m in range(1, 29):
        values.extend((elems1.real / m).tolist())
        values.extend((elems1.imag / m).tolist())
    # c in {-2..2}^6, denominators 1..14
    c2 = np.array(np.meshgrid(*([[-2, -1, 0, 1, 2]] * 6), indexing="ij")).reshape(6, -1).T.astype(np.float64)
    elems2 = c2 @ z  # (15625,)
    for m in range(1, 15):
        values.extend((elems2.real / m).tolist())
        values.extend((elems2.imag / m).tolist())

    arr = np.unique(np.asarray(values, dtype=np.float64))
    _DICT_CACHE = arr
    return arr


def _nearest_distance(sorted_vals: np.ndarray, u: np.ndarray) -> np.ndarray:
    idx = np.searchsorted(sorted_vals, u)
    idx0 = np.clip(idx - 1, 0, len(sorted_vals) - 1)
    idx1 = np.clip(idx, 0, len(sorted_vals) - 1)
    return np.minimum(np.abs(u - sorted_vals[idx0]), np.abs(u - sorted_vals[idx1]))


def _quantile_or_none(a, q):
    return float(np.quantile(a, q)) if a.size else None


def screen_arrays(rho, betas, max_frac_sample: int = 4096, max_denominator: int = 10000) -> dict:
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    vals = np.concatenate([rho.real.ravel(), rho.imag.ravel(),
                           betas.real.ravel(), betas.imag.ravel()])
    finite = bool(np.isfinite(vals).all())
    out: dict = {"finite": finite, "n_entry_components": int(vals.size)}
    if not finite:
        return out
    u = np.unique(vals)
    dict_vals = build_simple_dictionary()
    dist = _nearest_distance(dict_vals, u)
    out.update({
        "n_unique_entry_values": int(u.size),
        "dictionary_size": int(dict_vals.size),
        "exact_zero_fraction": float(np.mean(u == 0.0)),
        "nearest_simple_max_dist": float(dist.max()),
        "nearest_simple_median_dist": float(np.median(dist)),
        "nearest_simple_p99_dist": _quantile_or_none(dist, 0.99),
        "frac_within_1e-12_of_simple": float(np.mean(dist <= 1e-12)),
        "frac_within_1e-10_of_simple": float(np.mean(dist <= 1e-10)),
        "frac_within_1e-8_of_simple": float(np.mean(dist <= 1e-8)),
        "frac_within_1e-6_of_simple": float(np.mean(dist <= 1e-6)),
    })
    # rational reconstruction on a deterministic subsample of unique values
    if u.size > max_frac_sample:
        idx = np.unique(np.linspace(0, u.size - 1, max_frac_sample).round().astype(np.int64))
        sample = u[idx]
    else:
        sample = u
    errs = np.empty(sample.size, dtype=np.float64)
    dens = np.empty(sample.size, dtype=np.int64)
    for k, x in enumerate(sample):
        f = Fraction(float(x)).limit_denominator(max_denominator)
        errs[k] = abs(float(f) - float(x))
        dens[k] = f.denominator
    out.update({
        "rat_recon_sample_size": int(sample.size),
        "rat_recon_max_denominator": int(max_denominator),
        "rat_recon_max_err": float(errs.max()) if errs.size else None,
        "rat_recon_median_err": float(np.median(errs)) if errs.size else None,
        "rat_recon_frac_err_le_1e-12": float(np.mean(errs <= 1e-12)) if errs.size else None,
        "rat_recon_frac_err_le_1e-10": float(np.mean(errs <= 1e-10)) if errs.size else None,
        "rat_recon_frac_err_le_1e-8": float(np.mean(errs <= 1e-8)) if errs.size else None,
        "rat_recon_frac_err_le_1e-6": float(np.mean(errs <= 1e-6)) if errs.size else None,
        "rat_recon_frac_small_den_le_100": float(np.mean(dens <= 100)) if dens.size else None,
    })
    return out


def load_npz_ensemble(path: str, rho_key: str = "rho", effects_key: str = "betas"):
    with np.load(path, allow_pickle=False) as z:
        keys = list(z.files)
        if rho_key not in keys or effects_key not in keys:
            raise KeyError(f"{path}: missing {rho_key}/{effects_key}; keys={keys}")
        rho = np.array(z[rho_key], dtype=np.complex128)
        betas = np.array(z[effects_key], dtype=np.complex128)
    return rho, betas


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True)
    ap.add_argument("--rho-key", default="rho")
    ap.add_argument("--effects-key", default="betas")
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)
    rho, betas = load_npz_ensemble(args.npz, args.rho_key, args.effects_key)
    rep = screen_arrays(rho, betas)
    rep["npz"] = os.path.abspath(args.npz)
    text = json.dumps(rep, indent=2, sort_keys=True)
    if args.out:
        with open(args.out, "w") as fh:
            fh.write(text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
