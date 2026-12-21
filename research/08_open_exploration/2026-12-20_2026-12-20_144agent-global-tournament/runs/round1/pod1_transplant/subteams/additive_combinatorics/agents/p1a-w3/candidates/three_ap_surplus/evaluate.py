#!/usr/bin/env python3
"""Species-1 diagnostic evaluator: full-group 3-AP structure surplus rho_3AP
of the staged record independent sets at d=4,5,6,7.

rho_3AP(I) = T_ordered(I) / E_random, where
  T_ordered = #{(x,y,z) in I^3 : x+z=2y, x!=z}  (ordered, nontrivial 3-AP triples)
  E_random  = M(M-1)(M-2)/(N-2), N=7^d, M=|I| (exact hypergeometric expectation).

Exact integer quantities are computed from the full 7^d-group convolution
r = 1_I * 1_I via FFT with integer rounding and validation; no approximation
is used in the final counts.

This is a DIAGNOSTIC candidate for adversarial verification, not a proof and
not an upper bound on alpha(C7^box d).
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
DIMS = (4, 5, 6, 7)
EXPECTED_M = {4: 108, 5: 367, 6: 1109, 7: 3686}


def load_seed(d: int) -> np.ndarray:
    pts = []
    for line in (DATA / f"seed_d{d}.txt").read_text(encoding="utf-8").splitlines():
        vals = line.split()
        if len(vals) == d:
            pts.append([int(x) for x in vals])
    a = np.array(pts, dtype=np.int64)
    assert a.shape == (len(pts), d)
    assert len(np.unique(a, axis=0)) == len(a)
    assert len(a) == EXPECTED_M[d]
    return a


def independent_verified(a: np.ndarray, d: int) -> bool:
    """Exact check: no pair difference lies in {-1,0,1}^d \\ {0} mod 7."""
    import itertools

    N = 7 ** d
    powers = 7 ** np.arange(d, dtype=np.int64)
    offsets = np.array([b for b in itertools.product((-1, 0, 1), repeat=d) if any(b)],
                       dtype=np.int64)
    K = len(offsets)
    contrib = np.empty((d, 7, K), dtype=np.int64)
    for j in range(d):
        for v in range(7):
            contrib[j, v] = ((v + offsets[:, j]) % 7) * powers[j]
    codes = (a * powers).sum(axis=1)
    present = np.zeros(N, dtype=bool)
    present[codes] = True
    for start in range(0, len(a), 256):
        block = a[start:start + 256]
        nb = np.zeros((len(block), K), dtype=np.int64)
        for j in range(d):
            nb += contrib[j, block[:, j]]
        if bool(present[nb].any()):
            return False
    return True


def rho3_for_dim(d: int) -> dict:
    a = load_seed(d)
    assert independent_verified(a, d)
    N = 7 ** d
    M = len(a)
    f = np.zeros((7,) * d, dtype=np.float64)
    f[tuple(a.T)] = 1.0
    fh = np.fft.fftn(f)
    p2 = np.abs(fh) ** 2
    assert abs(float(p2.sum()) - N * M) < 1e-3 * N * M  # Parseval
    # ordered sum representation r(z) = #{(x,x') in I^2: x+x'=z}
    r_raw = np.fft.ifftn(fh ** 2).real
    r = np.rint(r_raw).astype(np.int64)
    assert float(np.max(np.abs(r_raw - r))) < 1e-3
    assert int(r.min()) >= 0 and int(r.sum()) == M * M
    y = tuple(a.T)
    two_y = tuple(((2 * a) % 7).T)
    T_ordered = int(r[two_y].sum()) - M  # subtract x=z=y trivial triples
    assert T_ordered >= 0 and T_ordered % 2 == 0
    E_random = M * (M - 1) * (M - 2) / (N - 2)
    rho = T_ordered / E_random
    return {
        "d": d, "M": M, "N": N,
        "T3AP_ordered_nontrivial": T_ordered,
        "T3AP_unordered": T_ordered // 2,
        "E_random_ordered_3AP": E_random,
        "rho_3AP_structure_surplus": rho,
        "independent_verified": True,
        "max_abs_fft_rounding_error": float(np.max(np.abs(r_raw - r))),
    }


def main() -> int:
    details = [rho3_for_dim(d) for d in DIMS]
    values = {f"d{x['d']}": x["rho_3AP_structure_surplus"] for x in details}
    baselines = {f"d{d}": (3.0 / 7.0) ** d for d in DIMS}
    out = {
        "species": "species1",
        "candidate_id": "P1A-W3-SPECIES1-THREE-AP-SURPLUS",
        "metric_name": "rho_3AP_structure_surplus",
        "direction": "higher_is_better",
        "units": "dimensionless ratio to the exact random-subset expectation",
        "values": values,
        "baseline_3_over_7_pow": baselines,
        "details": details,
        "caveat": "Diagnostic structure-surplus candidate only: not a proof and not an upper bound on alpha(C7^box d). It refutes the hypothesis that extremal record codes are 3-AP-free/Behrend-like; it does not yield a Theta(C7) bound. Pod 6 must audit the definition before any use.",
    }
    print(json.dumps(out, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
