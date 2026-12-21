#!/usr/bin/env python3
"""Scan the exported K-lift for structural zeros, block zero-patterns, and rank."""
import json
from pathlib import Path
import numpy as np
import scipy.sparse as sp


def find_root(start: Path) -> Path:
    p = start.resolve()
    for cand in [p] + list(p.parents):
        if (cand / "research").is_dir() and (cand / "scripts").is_dir():
            return cand
    raise RuntimeError("root not found")


HERE = Path(__file__).resolve().parent
ROOT = find_root(HERE)
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2"
EXP = PRIOR / "agents/lq-p4u-w06/outputs/sdp_export/m11"


def main():
    with open(EXP / "block_metadata.json") as fh:
        meta = json.load(fh)
    A = sp.load_npz(EXP / "A.npz").tocsc()
    A.sum_duplicates()
    A.eliminate_zeros()
    b = np.load(EXP / "b.npy")
    psd_end = meta["psd_end_row"]
    row_has = np.asarray((A != 0).sum(axis=1)).ravel() + (b != 0)
    print("PSD rows total", psd_end, "zero rows total", int(np.sum(row_has[:psd_end] == 0)))
    print("linear eq rows zero:", int(np.sum(row_has[psd_end:psd_end + 53] == 0)))
    print("linear ineq rows zero:", int(np.sum(row_has[psd_end + 53:psd_end + 53 + 44] == 0)))

    for pm in meta["psd_meta"]:
        rs, cnt, n = pm["row_start"], pm["row_count"], pm["nreal"]
        active = row_has[rs:rs + cnt] != 0
        # map svec row index -> (i,j), i<=j
        tri = np.triu_indices(n)
        diag_active = []
        off_active = 0
        diag_zero = []
        for r in range(cnt):
            i, j = tri[0][r], tri[1][r]
            if not active[r]:
                if i == j:
                    diag_zero.append(i)
            else:
                if i == j:
                    diag_active.append(i)
                else:
                    off_active += 1
        # which indices appear in any active entry
        used = set()
        idxs = np.nonzero(active)[0]
        for r in idxs:
            used.add(int(tri[0][r])); used.add(int(tri[1][r]))
        unused_vertices = n - len(used)
        print(f"{pm['label']:24s} n={n:3d} active {int(active.sum()):5d}/{cnt:5d} diag_active {len(diag_active):3d} diag_zero {len(diag_zero):3d} unused_idx {unused_vertices:3d} kind={pm['kind']}")
        if unused_vertices:
            print("    unused idx sample", sorted(set(range(n)) - used)[:30])


if __name__ == "__main__":
    main()
