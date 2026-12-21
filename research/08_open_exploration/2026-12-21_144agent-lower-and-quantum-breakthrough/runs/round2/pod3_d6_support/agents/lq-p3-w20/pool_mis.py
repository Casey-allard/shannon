#!/usr/bin/env python3
"""Exact induced-pool maximum independent set on Z7^6 candidate lists."""
from __future__ import annotations

import numpy as np

import d6lib as L
from mis_bitset import max_clique, mask_to_vertices


def pool_alpha(cand, max_nodes: int | None = None):
    """Exact MIS of the conflict graph induced by cand (outside candidates).

    Returns dict: alpha, chosen_global_ids, exact, nodes, n.
    If max_nodes is hit, alpha is a valid lower bound only (exact=False).
    """
    cand = np.asarray(cand, dtype=np.int64)
    n = int(len(cand))
    if n == 0:
        return {"alpha": 0, "chosen_global_ids": [], "exact": True, "nodes": 0, "n": 0}
    if n == 1:
        return {"alpha": 1, "chosen_global_ids": [int(cand[0])], "exact": True, "nodes": 1, "n": 1}
    c = L.COORDS[cand].astype(np.int16)
    diff = np.abs(c[:, None, :] - c[None, :, :])
    diff = np.minimum(diff, L.N - diff)
    conflict = (diff <= 1).all(axis=2)  # includes diagonal
    # Complement adjacency: nonconflicting distinct vertices.
    comp = [0] * n
    nbytes = (n + 7) // 8
    for i in range(n):
        row = ~conflict[i]
        row[i] = False
        comp[i] = int.from_bytes(np.packbits(row, bitorder="little").tobytes(), "little")
    omega, mask, exact, nodes = max_clique(comp, n, max_nodes=max_nodes)
    chosen_local = mask_to_vertices(mask)
    chosen = [int(cand[j]) for j in chosen_local]
    # Verify the returned set is independent and has size omega.
    assert len(chosen) == omega
    if omega > 1:
        sub = cand[chosen_local]
        cc = L.COORDS[sub].astype(np.int16)
        dd = np.abs(cc[:, None, :] - cc[None, :, :])
        dd = np.minimum(dd, L.N - dd)
        assert not (dd <= 1).all(axis=2)[~np.eye(omega, dtype=bool)].any()
    return {"alpha": int(omega), "chosen_global_ids": chosen, "exact": bool(exact), "nodes": int(nodes), "n": n}


def candidate_after_removal(counts: np.ndarray, R_ids) -> tuple[np.ndarray, np.ndarray]:
    """Remove R from centers; return (counts_after, cand_ids_at_count_zero)."""
    ca = counts.copy()
    if len(R_ids):
        R = np.asarray(R_ids, dtype=np.int64)
        nb = L.neigh_idx_many(R).ravel()
        dec = np.bincount(nb, minlength=L.NV).astype(np.int32)
        ca -= dec
    cand = np.flatnonzero(ca == 0)
    return ca, cand
