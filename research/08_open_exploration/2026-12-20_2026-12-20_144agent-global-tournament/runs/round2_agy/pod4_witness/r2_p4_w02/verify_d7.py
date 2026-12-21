#!/usr/bin/env python3
"""Independent dual-method exact verifier & diagnostic for d=7 C_7^{boxtimes 7} witnesses."""
import json
import sys
from collections import Counter
from pathlib import Path
import numpy as np

Q = 7
D = 7


def load_pts(path: Path) -> list[tuple[int, ...]]:
    pts = []
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = tuple(int(x) for x in s.replace(",", " ").split())
            if len(vals) != D or any(v < 0 or v >= Q for v in vals):
                raise ValueError(f"Bad vertex {vals} in {path}")
            pts.append(vals)
    return pts


def verify_bigint_bitmask(pts: list[tuple[int, ...]]) -> dict:
    """Method A: exact Python arbitrary-precision coordinate bitmasks."""
    n = len(pts)
    uniq = len(set(pts))
    if uniq != n:
        return {"ok": False, "method": "bigint_bitmask", "error": f"duplicates: {n - uniq}"}
    B = [[0] * Q for _ in range(D)]
    for idx, u in enumerate(pts):
        bit = 1 << idx
        for j in range(D):
            B[j][u[j]] |= bit
    conflicts = 0
    for idx, u in enumerate(pts):
        mask = (1 << n) - 1
        for j in range(D):
            a = u[j]
            mask &= B[j][(a - 1) % Q] | B[j][a] | B[j][(a + 1) % Q]
        if mask != (1 << idx):
            conflicts += mask.bit_count() - 1
    return {"ok": conflicts == 0, "method": "bigint_bitmask", "ordered_conflicts": conflicts, "size": n}


def verify_numpy_lee(pts: list[tuple[int, ...]]) -> dict:
    """Method B: independent chunked vectorized NumPy all-pairs Lee distance."""
    arr = np.array(pts, dtype=np.int16)
    n = len(arr)
    # base-7 exact encoding for uniqueness
    pows = np.array([Q ** (D - 1 - j) for j in range(D)], dtype=np.int64)
    codes = arr.astype(np.int64) @ pows
    if len(np.unique(codes)) != n:
        return {"ok": False, "method": "numpy_lee", "error": "duplicate codes"}
    conflicts = 0
    step = 256
    for i in range(0, n, step):
        block = arr[i : i + step]
        d = np.abs(block[:, None, :] - arr[None, :, :])
        d = np.minimum(d, Q - d)
        adj = np.all(d <= 1, axis=2)
        for r in range(adj.shape[0]):
            adj[r, i + r] = False
        conflicts += int(adj.sum())
    return {"ok": conflicts == 0, "method": "numpy_lee", "ordered_conflicts": conflicts, "size": n}


def check_maximality_d7(pts: list[tuple[int, ...]]) -> int:
    """Exact boolean coverage count over all 7^7 = 823,543 vertices of Z_7^7."""
    N = Q ** D
    cov = np.zeros((Q,) * D, dtype=bool)
    # Apply 1D dilation along each axis? NO: strong product dilation is a 3^7 box per vertex!
    # Fast exact mark: mark points on grid, then OR with shifts {-1, 0, +1} axis-by-axis (7 steps, exact for box!).
    for u in pts:
        cov[u] = True
    for axis in range(D):
        cov = cov | np.roll(cov, 1, axis=axis) | np.roll(cov, -1, axis=axis)
    return int(N - cov.sum())


def stats(pts: list[tuple[int, ...]], ref_3670: set[tuple[int, ...]] | None = None, ref_3686: set[tuple[int, ...]] | None = None) -> dict:
    arr = np.array(pts, dtype=np.int8)
    n = len(pts)
    grid = np.zeros((Q,) * D, dtype=np.float64)
    for u in pts:
        grid[u] = 1.0
    fh = np.abs(np.fft.fftn(grid)) / n
    fh[(0,) * D] = 0.0
    max_mode = float(fh.max())
    l4 = float((fh ** 4).sum())
    # b=1 Hamming shell share of non-principal Parseval mass
    tot_p = float((fh ** 2).sum())
    idx_grid = np.indices((Q,) * D)
    ham = (idx_grid != 0).sum(axis=0)
    s1 = float((fh[ham == 1] ** 2).sum()) / tot_p if tot_p > 0 else 0.0
    b13 = float((fh[(ham >= 1) & (ham <= 3)] ** 2).sum()) / tot_p if tot_p > 0 else 0.0

    # Check function-graph coords
    func_coords = []
    for c in range(D):
        others = [j for j in range(D) if j != c]
        if len({tuple(p[j] for j in others) for p in pts}) == n:
            func_coords.append(c)

    # 1D slice ranges
    slices = []
    for c in range(D):
        cnt = [int((arr[:, c] == v).sum()) for v in range(Q)]
        slices.append(cnt)

    out = {
        "M": n,
        "rate": n ** (1.0 / D),
        "max_abs_xhat_over_M": max_mode,
        "L4": l4,
        "b1_share": s1,
        "b1_to_3_share": b13,
        "func_coords": func_coords,
        "slice_min": min(min(s) for s in slices),
        "slice_max": max(max(s) for s in slices),
        "slices": slices,
    }
    pset = set(pts)
    if ref_3670 is not None:
        out["inter_3670"] = len(pset & ref_3670)
    if ref_3686 is not None:
        out["inter_3686"] = len(pset & ref_3686)
    return out


if __name__ == "__main__":
    p = Path(sys.argv[1])
    pts = load_pts(p)
    ma = verify_bigint_bitmask(pts)
    mb = verify_numpy_lee(pts)
    uncov = check_maximality_d7(pts)
    r3670 = Path("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")
    r3686 = Path("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")
    st = stats(pts, set(load_pts(r3670)) if r3670.exists() else None, set(load_pts(r3686)) if r3686.exists() else None)
    st["uncovered_in_Z7_7"] = uncov
    res = {"path": str(p), "method_a": ma, "method_b": mb, "stats": st}
    print(json.dumps(res, indent=2))
    if not (ma["ok"] and mb["ok"]):
        sys.exit(1)
