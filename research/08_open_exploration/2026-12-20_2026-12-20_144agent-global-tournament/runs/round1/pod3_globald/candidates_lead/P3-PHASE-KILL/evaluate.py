#!/usr/bin/env python3
"""P3-PHASE-KILL Species-1 evaluator (standalone; finite-level numerical).

Metric: phase_coherence_eff(d) = min over the staged record codes at
dimension d of eff = S3 / S3_abs, where for the 0/1 indicator x of the code
and unnormalised DFT xhat = fftn(x):

    S3     = sum_{a+b+c = 0 mod 7} xhat(a) xhat(b) xhat(c)  = 7^{2d} M  (exact)
    S3_abs = sum_{a+b+c = 0 mod 7} |xhat(a)| |xhat(b)| |xhat(c)|
           = sum_a f(a) conv(-a),  f = |xhat|,  conv(a) = sum_b f(b) f(a-b)
             computed with numpy fft/ifft (cyclic convolution).

Higher-is-better direction is requested by the Species-1 gate contract.
NOTE: this candidate is KILLED as a duplicate of closed Bucket 22.  S3 is a
trivial identity for every 0/1 indicator and S3_abs outgrows it exponentially;
the numeric values pass the weak gate inequality eff > (3/7)^d vacuously.
This evaluator exists to record the finite-level numbers and the kill.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np


def _find_root() -> Path:
    here = Path(__file__).resolve()
    for p in here.parents:
        if (p / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt").is_file():
            return p
    raise FileNotFoundError("cannot locate repository root")


ROOT = _find_root()
TXT = {
    4: ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    6: ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    7: ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
JSON3670 = ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
RECORDS = [
    ("M108_d4", 4, 108, "txt"),
    ("M367_d5", 5, 367, "txt"),
    ("M1109_d6", 6, 1109, "txt"),
    ("M3670_d7", 7, 3670, "json3670"),
    ("M3686_d7", 7, 3686, "txt"),
]


def load(name: str, d: int, M: int, kind: str):
    if kind == "txt":
        pts = []
        with open(TXT[d], "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"{name}: bad coordinate line")
                    pts.append(tuple(int(t) % 7 for t in toks))
    else:
        obj = json.loads(JSON3670.read_text(encoding="utf-8"))
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 seed header mismatch")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    if len(pts) != M or len(set(pts)) != M:
        raise ValueError(f"{name}: size mismatch/uniqueness ({len(pts)} vs {M})")
    return pts


def neg_gather(arr: np.ndarray) -> np.ndarray:
    idx = np.ix_(*[((7 - np.arange(7)) % 7) for _ in range(arr.ndim)])
    return arr[idx]


def evaluate_record(name: str, d: int, M: int, kind: str) -> dict:
    pts = load(name, d, M, kind)
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    f = np.abs(xh)
    conv = np.fft.ifftn(np.fft.fftn(f) ** 2).real
    s3_abs = float(np.sum(f * neg_gather(conv)))
    s3_exact = (7 ** (2 * d)) * M
    # signed S3 from the same cyclic-convolution primitive (sanity residual)
    conv_x = np.fft.ifftn(np.fft.fftn(xh) ** 2)
    s3_spec = complex(np.sum(xh * neg_gather(conv_x)))
    s3_rel = abs(s3_spec - s3_exact) / s3_exact
    # independence audit via rounded autocorrelation over {0,+-1}^d
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    bad = 0
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        val = float(r[tuple(e)])
        if abs(val - round(val)) > 1e-6:
            raise ValueError(f"{name}: non-integer autocorrelation {val}")
        bad += int(round(val))
    bad -= M
    if bad < 0 or bad % 2:
        raise ValueError(f"{name}: invalid conflict count")
    eff = float(s3_spec.real) / s3_abs
    return {
        "name": name,
        "d": d,
        "M": M,
        "unique_points": len(set(pts)),
        "adjacent_pairs": bad // 2,
        "independent": bad == 0,
        "S3_exact_7_2d_M": int(s3_exact),
        "S3_spectral_real": float(s3_spec.real),
        "S3_rel_residual": float(s3_rel),
        "S3_abs": float(s3_abs),
        "S3_abs_over_S3": float(s3_abs / s3_exact),
        "eff": eff,
    }


def main() -> int:
    per_code = {}
    for name, d, M, kind in RECORDS:
        r = evaluate_record(name, d, M, kind)
        per_code[name] = r
        if not r["independent"]:
            raise ValueError(f"{name}: staged record is not an independent set")
        if not r["S3_rel_residual"] < 1e-6:
            raise ValueError(f"{name}: S3 identity residual too large: {r['S3_rel_residual']}")
        if not (0.0 <= r["eff"] <= 1.0):
            raise ValueError(f"{name}: eff outside [0,1]: {r['eff']}")
    values = {
        "d4": per_code["M108_d4"]["eff"],
        "d5": per_code["M367_d5"]["eff"],
        "d6": per_code["M1109_d6"]["eff"],
        "d7": min(per_code["M3670_d7"]["eff"], per_code["M3686_d7"]["eff"]),
    }
    out = {
        "species": "species1",
        "candidate_id": "P3-PHASE-KILL",
        "metric_name": "phase_coherence_eff",
        "direction": "higher_is_better",
        "values": values,
        "status": "killed",
        "killed_duplicate_of_bucket": 22,
        "finite_level_only": True,
        "note": (
            "KILLED duplicate of closed Bucket 22, not a survivor. The numeric values pass the weak "
            "Species-1 inequality eff > (3/7)^d vacuously: S3=7^{2d}M is a trivial identity for every "
            "0/1 indicator and S3_abs outgrows it exponentially (10.56x surplus at d=7, M=3686)."
        ),
        "per_code": per_code,
    }
    print(json.dumps(out, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
