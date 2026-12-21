#!/usr/bin/env python3
"""p3-w07: full-grid non-principal spectral entropy deficit per coordinate.

For each staged record code I_d (an independent set of C7^{\\boxtimes d}) let
x be its indicator on Z_7^d and xhat its unnormalised DFT.  With
    p(chi) = |xhat(chi)|^2 / sum_{chi' != 0} |xhat(chi')|^2
over all 7^d - 1 non-principal characters and H(p) the Shannon entropy in
natural logarithms, the per-coordinate deficit is
    D_d(I) = ( log(7^d - 1) - H(p) ) / d .
D_d(I) is 0 iff the non-principal spectral intensity is flat; larger is more
flat.  The staged certified margin at dimension d is the MINIMUM of D_d over
the staged record codes at that d (d7: M3670 and M3686).

Writes one JSON object on stdout.  Self-contained: locates the repository
root by walking up to lakefile.toml; does not import pod3 lib or any other
worker code.  Finite-level numerical result only; not a Theta(C7) bound.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

# --- record manifest (paths relative to the repository root) -----------------
RECORDS = [
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1109_d6",
        "d": 6,
        "M": 1109,
        "kind": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json",
        "path": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
]


def find_root(start: Path) -> Path:
    """Walk up from start until a directory containing lakefile.toml is found."""
    cur = start.resolve()
    for _ in range(12):
        if (cur / "lakefile.toml").is_file():
            return cur
        if cur.parent == cur:
            break
        cur = cur.parent
    raise SystemExit("repository root (lakefile.toml) not found above " + str(start))


def load_points(record: dict, root: Path) -> list[tuple[int, ...]]:
    d = int(record["d"])
    path = root / record["path"]
    if record["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
    elif record["kind"] == "json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError(f"seed header mismatch in {path}")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        raise ValueError(f"unknown record kind {record['kind']!r}")
    if len(pts) != int(record["M"]):
        raise ValueError(f"{record['name']}: expected M={record['M']}, got {len(pts)}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"{record['name']}: duplicate points")
    return pts


def spectral_entropy(pts: list[tuple[int, ...]], d: int) -> dict:
    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = (xh.real * xh.real + xh.imag * xh.imag)  # |xhat|^2, no sqrt needed
    tot2 = float(a2.sum())
    principal2 = float(a2[(0,) * d])
    nonprincipal2 = tot2 - principal2
    if not (nonprincipal2 > 0.0):
        raise ValueError("non-principal mass is zero")
    # Parseval sanity: sum |xhat|^2 = n * M to floating-point accuracy
    parseval_rel_err = abs(tot2 / (n * len(pts)) - 1.0)
    a2[(0,) * d] = 0.0
    p = a2 / nonprincipal2
    mask = p > 0.0
    pnz = p[mask]
    H = float(-(pnz * np.log(pnz)).sum())
    log_support = math.log(n - 1)
    deficit = (log_support - H) / d
    return {
        "name": None,
        "d": d,
        "M": len(pts),
        "n": n,
        "nonprincipal_modes": n - 1,
        "H_nats": H,
        "log_nonprincipal_modes": log_support,
        "deficit_per_coord": float(deficit),
        "flatness_ratio_H_over_log": float(H / log_support),
        "max_p": float(p.max()),
        "nonzero_p_count": int(pnz.size),
        "principal_mass_fraction": float(principal2 / tot2),
        "parseval_rel_error": float(parseval_rel_err),
    }


def main() -> int:
    root = find_root(Path(__file__).resolve().parent)
    per_code = []
    for rec in RECORDS:
        pts = load_points(rec, root)
        stats = spectral_entropy(pts, int(rec["d"]))
        stats["name"] = rec["name"]
        stats["source_path"] = rec["path"]
        per_code.append(stats)
    # Minimum over staged record codes at each dimension.
    values: dict[str, float] = {}
    d7_codes = [s for s in per_code if s["d"] == 7]
    for d in (4, 5, 6, 7):
        cands = [s for s in per_code if s["d"] == d]
        if not cands:
            raise ValueError(f"no staged record code at d={d}")
        values[f"d{d}"] = float(min(s["deficit_per_coord"] for s in cands))
    baselines = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    out = {
        "agent": "p3-w07",
        "pod": "pod3_globald",
        "metric_name": "spectral_entropy_flatness_deficit_per_coord",
        "direction": "higher_is_better",
        "definition": "D_d(I) = (log(7^d - 1) - H(p))/d with p(chi)=|xhat(chi)|^2 / sum_{chi'!=0}|xhat(chi')|^2 over all 7^d - 1 non-principal characters, H in nats; margin at d is the minimum of D_d over staged record codes at d.",
        "values": values,
        "local_decay_baseline": baselines,
        "excess_over_local_decay": {k: values[k] - baselines[k] for k in values},
        "per_code": per_code,
        "d7_min_source": min(d7_codes, key=lambda s: s["deficit_per_coord"])["name"],
        "status": "numerical",
        "note": "Finite-level numerical values only. Not a proof of any Theta(C7) bound; passing the Species-1 gate only makes this eligible for adversarial verification.",
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
