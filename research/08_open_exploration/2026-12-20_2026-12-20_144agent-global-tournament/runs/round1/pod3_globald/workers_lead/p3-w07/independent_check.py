#!/usr/bin/env python3
"""Independent cross-check of the p3-w07 entropy values (no FFT, no numpy FFT).

For d=4 (M=108) and d=5 (M=367) rebuild xhat directly from the definition
    xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7)
with explicit character grids and compare H and D_d against script.py.
Also recompute d=7 M=3686 with math.fsum on the FFT intensities as a
precision cross-check of the entropy summation.
Writes one JSON object on stdout. Finite-level numerical check only.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np


def find_root(start: Path) -> Path:
    cur = start.resolve()
    for _ in range(12):
        if (cur / "lakefile.toml").is_file():
            return cur
        if cur.parent == cur:
            break
        cur = cur.parent
    raise SystemExit("repository root not found")


def txt_points(root: Path, rel: str, d: int):
    pts = []
    with (root / rel).open("r", encoding="utf-8") as fh:
        for line in fh:
            toks = line.split()
            if toks:
                pts.append(tuple(int(t) % 7 for t in toks))
    return np.array(pts, dtype=np.int64)


def direct_entropy(pts: np.ndarray, d: int) -> dict:
    n = 7 ** d
    idx = np.indices((7,) * d).reshape(d, n).T  # (n, d) character grid
    # phase matrix exp(-2pi i * (chi . v)/7): (n_chars, M)
    dots = (idx @ pts.T) % 7
    ph = np.exp(-2j * np.pi * dots / 7.0)
    xh = ph.sum(axis=1)
    a2 = xh.real ** 2 + xh.imag ** 2
    a2[0] = 0.0  # chi = (0,...,0) is the first row of the grid
    tot = float(a2.sum())
    p = a2 / tot
    vals = [float(pm) for pm in p if pm > 0.0]
    H = -math.fsum(pm * math.log(pm) for pm in vals)
    return {
        "d": d,
        "M": int(pts.shape[0]),
        "H_nats": H,
        "log_nonprincipal_modes": math.log(n - 1),
        "deficit_per_coord": (math.log(n - 1) - H) / d,
        "sum_p": math.fsum(vals),
        "max_p": max(vals),
        "nonzero_p_count": len(vals),
    }


def fsum_entropy_fft(pts: np.ndarray, d: int) -> dict:
    x = np.zeros((7,) * d, dtype=np.float64)
    for q in pts:
        x[tuple(int(t) for t in q)] = 1.0
    xh = np.fft.fftn(x)
    a2 = (xh.real * xh.real + xh.imag * xh.imag).ravel()
    a2[0] = 0.0
    tot = math.fsum(float(v) for v in a2)
    vals = [float(v) / tot for v in a2 if v > 0.0]
    H = -math.fsum(pm * math.log(pm) for pm in vals)
    n = 7 ** d
    return {
        "d": d,
        "M": int(pts.shape[0]),
        "H_nats": H,
        "deficit_per_coord": (math.log(n - 1) - H) / d,
        "sum_p": math.fsum(vals),
        "nonzero_p_count": len(vals),
    }


def main() -> int:
    root = find_root(Path(__file__).resolve().parent)
    d4 = direct_entropy(
        txt_points(root, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", 4), 4
    )
    d5 = direct_entropy(
        txt_points(root, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", 5), 5
    )
    d7 = fsum_entropy_fft(
        txt_points(root, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt", 7), 7
    )
    print(json.dumps({"independent_direct_dft": [d4, d5], "fsum_fft_d7_3686": d7}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
