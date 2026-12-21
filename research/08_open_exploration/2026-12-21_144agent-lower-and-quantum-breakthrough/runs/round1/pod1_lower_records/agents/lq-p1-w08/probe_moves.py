"""Probe local-move slack of the d=6 seed at fixed M=1118."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED = CAMP / "seeds" / "d6_M1118.txt"
D = 6
N = 7 ** D


def main():
    pts = []
    with open(SEED, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(x) for x in s.split()])
    a = np.array(sorted(pts), dtype=np.int64)
    flat = a @ (7 ** np.arange(D, dtype=np.int64))
    nbr = np.load(HERE / "tmp" / "nbr_d6.npy", mmap_mode="r")
    occ = np.zeros(N, dtype=bool)
    occ[flat] = True
    F6 = occ.astype(np.int16).reshape((7,) * D)
    for ax in range(D):
        F6 = np.roll(F6, 1, axis=ax) + F6 + np.roll(F6, -1, axis=ax)
    F = F6.reshape(-1)

    minfs = []
    counts1 = []
    counts2 = []
    nfree = []
    noccbox = []
    for p in flat.tolist():
        nb = np.asarray(nbr[p])
        fps = F[nb]
        occ_in = occ[nb]
        noccbox.append(int(occ_in.sum()))
        fv = fps[~occ_in]
        nfree.append(len(fv))
        minfs.append(int(fv.min()) if len(fv) else 99)
        counts1.append(int((fv == 1).sum()))
        counts2.append(int((fv <= 2).sum()))
    def hist(vals):
        v, c = np.unique(vals, return_counts=True)
        return {str(int(x)): int(y) for x, y in zip(v, c)}
    res = {
        "M": len(flat),
        "occupied_per_box_hist": hist(noccbox),
        "free_in_box_hist": hist(nfree),
        "min_F_free_neighbor_hist": hist(minfs),
        "num_F1_free_neighbors_total": int(sum(counts1)),
        "points_with_F1_neighbor": int(sum(1 for x in counts1 if x > 0)),
        "points_with_F2_neighbor": int(sum(1 for x in counts2 if x > 0)),
        "F1_neighbor_count_hist": hist(counts1),
        "F_le2_neighbor_count_hist": hist(counts2),
    }
    print(json.dumps(res, indent=2))
    (HERE / "logs" / "probe_moves.json").write_text(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
