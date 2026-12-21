#!/usr/bin/env python3
"""p3-w04 worker script: per-code table for the P3-BOHR-LINF margin.

Recomputes, independently of candidates_lead/P3-BOHR-LINF/evaluate.py:
  * input provenance (paths + sha256) for the five staged record codes;
  * exact independence audit (0 adjacent pairs in C_7^{\\boxtimes d}) via
    FFT autocorrelation over e in {0,+1,-1}^d;
  * Parseval check sum_chi |xhat|^2 = 7^d M;
  * per-code global Fourier L-infinity bias
        B_d(I) = max_{chi != 0} |xhat(chi)| / M
    with the argmax non-principal frequency;
  * the dimension-wise minimum m_d over codes at each d=4,5,6,7;
  * comparison with the local-conditioning decay (3/7)^d.

The single JSON object printed to stdout is captured to output.json.
Finite/numerical only: these are measured values on five fixed record codes,
not a proof and not a Theta(C7) upper bound.
"""
from __future__ import annotations

import hashlib
import json
import math
import os

import numpy as np

RECORDS = (
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "relpath": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "relpath": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1109_d6",
        "d": 6,
        "M": 1109,
        "kind": "txt",
        "relpath": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json3670",
        "relpath": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "relpath": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
)


def find_repo_root() -> str:
    starts = [os.path.dirname(os.path.abspath(__file__)), os.getcwd()]
    for start in starts:
        cur = os.path.abspath(start)
        while True:
            if os.path.isfile(os.path.join(cur, "lakefile.toml")):
                return cur
            parent = os.path.dirname(cur)
            if parent == cur:
                break
            cur = parent
    raise RuntimeError("lakefile.toml not found walking up from script or cwd")


def load_points(root: str, rec: dict) -> list[tuple[int, ...]]:
    d = int(rec["d"])
    path = os.path.join(root, rec["relpath"])
    if rec["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if not toks:
                    continue
                if len(toks) != d:
                    raise ValueError(f"bad coordinate line in {path}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
    elif rec["kind"] == "json3670":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d:
            raise ValueError(f"JSON seed header d mismatch in {path}")
        verts = obj["vertices"]
        if len(verts) != int(obj["size"]):
            raise ValueError(f"JSON seed header size mismatch in {path}")
        pts = [tuple(int(q) % 7 for q in v) for v in verts]
    else:
        raise ValueError(f"unknown record kind {rec['kind']!r}")
    if len(pts) != int(rec["M"]):
        raise ValueError(f"{rec['name']}: expected M={rec['M']}, got {len(pts)}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"{rec['name']}: duplicate points")
    return pts


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def measure(pts: list[tuple[int, ...]], d: int, name: str) -> dict:
    M = len(pts)
    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    absxh = np.abs(xh)
    zero = (0,) * d
    dc = float(absxh[zero].real)
    if abs(dc - float(M)) > 1e-6:
        raise ValueError(f"{name}: DC coefficient is not M")

    tot2 = float((absxh * absxh).sum())
    parseval_rel = abs(tot2 - n * M) / (n * M)
    if parseval_rel > 1e-6:
        raise ValueError(f"{name}: Parseval residual too large")

    r = np.fft.ifftn(absxh * absxh).real
    total = 0
    max_int_resid = 0.0
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        val = float(r[tuple(e)])
        rval = round(val)
        resid = abs(val - rval)
        if resid > 1e-6:
            raise ValueError(f"{name}: non-integer autocorrelation {val} at {tuple(e)}")
        if resid > max_int_resid:
            max_int_resid = resid
        total += int(rval)
    bad = total - M
    if bad < 0 or bad % 2:
        raise ValueError(f"{name}: invalid adjacent-pair count")
    adjacent_pairs = bad // 2
    if adjacent_pairs != 0:
        raise ValueError(f"{name}: code has {adjacent_pairs} adjacent pairs (not independent)")

    arr = absxh.copy()
    arr[zero] = -1.0
    flat = int(np.argmax(arr))
    freq = tuple(int(q) for q in np.unravel_index(flat, arr.shape))
    bias = float(absxh.ravel()[flat] / float(M))

    return {
        "name": name,
        "d": d,
        "M": M,
        "n_vertices": n,
        "independent": True,
        "adjacent_pairs": adjacent_pairs,
        "max_autocorrelation_integer_residual": max_int_resid,
        "parseval_relative_residual": parseval_rel,
        "dc_coefficient": dc,
        "max_nonprincipal_abs_xhat": float(absxh.ravel()[flat]),
        "max_nonprincipal_abs_xhat_over_M": bias,
        "argmax_nonprincipal_freq": [int(q) for q in freq],
    }


def main() -> None:
    root = find_repo_root()
    per_code: list[dict] = []
    per_d: dict[int, list[float]] = {4: [], 5: [], 6: [], 7: []}
    for rec in RECORDS:
        path = os.path.join(root, rec["relpath"])
        pts = load_points(root, rec)
        row = measure(pts, int(rec["d"]), rec["name"])
        row["source_path"] = rec["relpath"]
        row["source_sha256"] = sha256_file(path)
        per_code.append(row)
        per_d[int(rec["d"])].append(row["max_nonprincipal_abs_xhat_over_M"])

    values = {f"d{d}": float(min(per_d[d])) for d in (4, 5, 6, 7)}
    baseline = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    comparison = {
        f"d{d}": {
            "margin": values[f"d{d}"],
            "local_decay_baseline": baseline[f"d{d}"],
            "strictly_above": bool(values[f"d{d}"] > baseline[f"d{d}"]),
            "excess": values[f"d{d}"] - baseline[f"d{d}"],
            "ratio_margin_over_baseline": values[f"d{d}"] / baseline[f"d{d}"],
        }
        for d in (4, 5, 6, 7)
    }
    out = {
        "species": "species1",
        "metric_name": "bohr_linf_bias_margin",
        "direction": "higher_is_better",
        "values": values,
        "per_code": per_code,
        "min_over_codes_by_dimension": values,
        "local_conditioning_baseline": baseline,
        "comparison": comparison,
        "definition": (
            "B_d(I) = max_{chi != 0} |xhat(chi)| / M, where x=1_I is the 0/1 indicator "
            "of the code I on all 7^d vertices of Z_7^d and xhat is its unnormalised DFT "
            "over all 7^d characters; m_d = min over the staged record codes at dimension d."
        ),
        "finite_level_only": True,
        "note": (
            "Finite/numerical structural diagnostic on five fixed record codes only; "
            "not an all-d theorem, not a proof, and not a Theta(C7) upper bound. "
            "Passing the Species-1 gate means eligible for adversarial verification, "
            "not that a Theta(C7) bound or corridor movement has been established."
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=False))


if __name__ == "__main__":
    main()
