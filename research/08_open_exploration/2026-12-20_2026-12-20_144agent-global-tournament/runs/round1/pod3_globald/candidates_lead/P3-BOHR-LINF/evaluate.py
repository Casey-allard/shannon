#!/usr/bin/env python3
"""P3-BOHR-LINF standalone Species-1 evaluator (finite/numerical only).

Metric: bohr_linf_bias_margin, higher_is_better.
For each staged record code I in Z_7^d (0/1 indicator on all 7^d vertices,
size M), compute the unnormalised DFT xhat and
    B_d(I) = max_{chi != 0} |xhat(chi)| / M.
The reported margin at dimension d is the minimum of B_d(I) over the staged
codes at that dimension:
    d=4: M=108
    d=5: M=367
    d=6: M=1109
    d=7: M=3670 and M=3686
Each code is checked to have 0 adjacent pairs in C_7^{\\boxtimes d} via the
FFT autocorrelation r(e) = (1/7^d) sum_chi |xhat(chi)|^2 exp(2*pi*i chi.e/7)
over all e in {0,+1,-1}^d (rounded, with a <1e-6 integer residual guard).

Prints ONLY one JSON object:
{"species":"species1","metric_name":"bohr_linf_bias_margin",
 "direction":"higher_is_better",
 "values":{"d4":...,"d5":...,"d6":...,"d7":...}}

Finite-level diagnostic only; not a Theta(C7) upper bound.
"""
from __future__ import annotations

import json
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
    """Walk up from this file (then cwd) to the directory holding lakefile.toml."""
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
    raise RuntimeError("lakefile.toml not found walking up from evaluator or cwd")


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


def measure(pts: list[tuple[int, ...]], d: int, name: str) -> float:
    """Return B_d(I)=max_{chi != 0} |xhat(chi)|/M after an exact independence audit."""
    M = len(pts)
    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    if float(x.sum()) != float(M):
        raise ValueError(f"{name}: indicator sum mismatch")
    xh = np.fft.fftn(x)
    absxh = np.abs(xh)
    zero = (0,) * d
    if abs(float(absxh[zero]) - float(M)) > 1e-6:
        raise ValueError(f"{name}: DC coefficient is not M")

    # Parseval: sum_chi |xhat(chi)|^2 = 7^d * M
    tot2 = float((absxh * absxh).sum())
    if abs(tot2 - n * M) > 1e-6 * n * M:
        raise ValueError(f"{name}: Parseval residual too large")

    # Exact independence audit through the FFT autocorrelation:
    # r(e) = #{(a,b) in I^2 : b-a=e} = (1/7^d) sum_chi |xhat(chi)|^2 exp(2*pi*i chi.e/7).
    r = np.fft.ifftn(absxh * absxh).real
    total = 0
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        val = float(r[tuple(e)])
        rval = round(val)
        if abs(val - rval) > 1e-6:
            raise ValueError(f"{name}: non-integer autocorrelation {val} at {tuple(e)}")
        total += int(rval)
    bad = total - M  # remove the e=0 diagonal
    if bad < 0 or bad % 2:
        raise ValueError(f"{name}: invalid adjacent-pair count")
    if bad != 0:
        raise ValueError(f"{name}: code has {bad // 2} adjacent pairs (not independent)")

    # Global non-principal L-infinity bias over all 7^d - 1 characters.
    arr = absxh.copy()
    arr[zero] = -1.0
    flat = int(np.argmax(arr))
    bias = float(absxh.ravel()[flat] / float(M))
    if not (0.0 <= bias <= 1.0 + 1e-12):
        raise ValueError(f"{name}: bias out of range: {bias!r}")
    return bias


def main() -> None:
    root = find_repo_root()
    per_d: dict[int, list[float]] = {4: [], 5: [], 6: [], 7: []}
    for rec in RECORDS:
        d = int(rec["d"])
        pts = load_points(root, rec)
        bias = measure(pts, d, rec["name"])
        per_d[d].append(bias)
    values = {f"d{d}": float(min(per_d[d])) for d in (4, 5, 6, 7)}
    out = {
        "species": "species1",
        "metric_name": "bohr_linf_bias_margin",
        "direction": "higher_is_better",
        "values": values,
    }
    print(json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
