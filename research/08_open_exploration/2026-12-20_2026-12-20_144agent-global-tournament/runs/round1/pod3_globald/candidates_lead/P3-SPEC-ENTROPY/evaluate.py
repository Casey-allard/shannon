#!/usr/bin/env python3
"""Species-1 evaluator: P3-SPEC-ENTROPY (spectral entropy flatness deficit).

Staged margin at dimension d: MINIMUM over the staged record codes at d of the
per-coordinate non-principal spectral entropy deficit

    D_d(I) = ( log(7^d - 1) - H(p) ) / d ,
    p(chi) = |xhat(chi)|^2 / sum_{chi' != 0} |xhat(chi')|^2

where x is the indicator of the record code I on Z_7^d, xhat its unnormalised
DFT, the sum runs over all 7^d - 1 non-principal characters, and H is Shannon
entropy in natural logs.  D_d(I) = 0 iff the full non-principal spectrum is
flat; larger = flatter (higher is better).

Staged record codes:
  d=4: M108; d=5: M367; d=6: M1109; d=7: min(M3670, M3686).

Standalone: walks up from this file to the repository root (lakefile.toml),
loads the five seed files itself, prints ONLY one JSON object on stdout.
Finite-level numerical values only; not a Theta(C7) bound.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

RECORDS = [
    (4, "M108_d4", "txt", "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", 108),
    (5, "M367_d5", "txt", "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", 367),
    (6, "M1109_d6", "txt", "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt", 1109),
    (7, "M3670_d7", "json", "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json", 3670),
    (7, "M3686_d7", "txt", "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt", 3686),
]


def find_root(start: Path) -> Path:
    cur = start.resolve()
    for _ in range(12):
        if (cur / "lakefile.toml").is_file():
            return cur
        if cur.parent == cur:
            break
        cur = cur.parent
    raise SystemExit("repository root (lakefile.toml) not found above " + str(start))


def load_points(d: int, kind: str, path: Path, expected: int) -> list[tuple[int, ...]]:
    if kind == "txt":
        pts: list[tuple[int, ...]] = []
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
    else:
        obj = json.loads(path.read_text(encoding="utf-8"))
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError(f"seed header mismatch in {path}")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    if len(pts) != expected or len(set(pts)) != len(pts):
        raise ValueError(f"{path}: expected {expected} distinct points, got {len(pts)}")
    return pts


def deficit_per_coord(pts: list[tuple[int, ...]], d: int) -> float:
    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = xh.real * xh.real + xh.imag * xh.imag
    tot2 = float(a2.sum())
    a2[(0,) * d] = 0.0  # drop the principal character
    nonprincipal2 = float(a2.sum())
    if not (nonprincipal2 > 0.0) or not math.isfinite(nonprincipal2):
        raise ValueError("invalid non-principal mass")
    p = a2 / nonprincipal2
    pnz = p[p > 0.0]
    H = float(-(pnz * np.log(pnz)).sum())
    # tot2 is unused beyond the non-principal normalisation; Parseval check is
    # implicit: sum_{chi != 0} |xhat|^2 = n*M - M^2 > 0.
    if not (tot2 > 0.0):
        raise ValueError("invalid total spectral mass")
    return float((math.log(n - 1) - H) / d)


def compute_margins() -> dict[str, float]:
    root = find_root(Path(__file__).resolve().parent)
    per_d: dict[int, list[float]] = {4: [], 5: [], 6: [], 7: []}
    for d, _name, kind, rel, expected in RECORDS:
        pts = load_points(d, kind, root / rel, expected)
        per_d[d].append(deficit_per_coord(pts, d))
    return {f"d{d}": float(min(per_d[d])) for d in (4, 5, 6, 7)}


def main() -> int:
    values = compute_margins()
    print(
        json.dumps(
            {
                "species": "species1",
                "candidate_id": "P3-SPEC-ENTROPY",
                "metric_name": "spectral_entropy_flatness_deficit_per_coord",
                "direction": "higher_is_better",
                "values": values,
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
