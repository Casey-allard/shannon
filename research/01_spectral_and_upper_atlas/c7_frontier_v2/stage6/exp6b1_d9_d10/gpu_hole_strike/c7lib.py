"""Minimal shared helpers for the hole-product (J x J + H x H) 10D strike.  Zero /tmp."""
from __future__ import annotations
import itertools
from pathlib import Path
import numpy as np

STAGE5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5")
N5 = 7 ** 5
W5 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)

CRYSTALS = {
    "ref367": STAGE5 / "track1a_q2/base_X.txt",
    "C367_B": STAGE5 / "track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt",
    "WIT_CAL5": STAGE5 / "track1d_gpu_e8/WIT_CAL5_d5_sz367.txt",
    "I0": STAGE5 / "track1a_q2/base_I0.txt",
    "I1": STAGE5 / "track1a_q2/base_I1.txt",
}

ALL5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int16)  # index order == base-7 id
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)  # 243 closed-nbhd offsets


def load_ids(name_or_path) -> np.ndarray:
    p = CRYSTALS.get(name_or_path, name_or_path)
    return np.array(sorted(int(s) for s in Path(p).read_text().split()), dtype=np.int64)


def dec(ids) -> np.ndarray:
    return ALL5[np.asarray(ids, dtype=np.int64)]


def enc(pts) -> np.ndarray:
    return (np.asarray(pts, dtype=np.int64) % 7) @ W5


def closed_nbhd_ids(ids) -> np.ndarray:
    """(len(ids), 243) closed-neighbourhood ids."""
    pts = dec(ids)
    return enc(pts[:, None, :] + OFFS[None, :, :])


def is_indep(ids) -> bool:
    ids = np.asarray(ids, dtype=np.int64)
    mark = np.zeros(N5, dtype=np.int32)
    np.add.at(mark, closed_nbhd_ids(ids).ravel(), 1)
    return bool(np.all(mark[ids] == 1))


def hole_region(J_ids) -> np.ndarray:
    """All v in Z_7^5 with N[v] cap J = empty."""
    dom = np.zeros(N5, dtype=bool)
    if len(J_ids):
        dom[closed_nbhd_ids(J_ids).ravel()] = True
    return np.where(~dom)[0].astype(np.int64)


def adj_matrix(H_ids) -> np.ndarray:
    """Closed-adjacency boolean matrix (diag True) of C_7^5 induced on H."""
    pts = dec(H_ids).astype(np.int16)
    d = np.abs(pts[:, None, :] - pts[None, :, :])
    d = np.minimum(d, 7 - d)
    return np.all(d <= 1, axis=2)
