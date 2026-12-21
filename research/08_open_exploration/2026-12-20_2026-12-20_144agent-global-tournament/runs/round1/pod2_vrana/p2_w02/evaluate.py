#!/usr/bin/env python3
"""Fast 60s gate evaluator for p2_w02_haagerup_asym_corner (H2b).

Directly solves the bare-axiom asymmetric Haagerup factorization corner C_H2b(G)
via CLARABEL SDP on {Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7}, and certifies exact
strong duality on {C5_sq, C7_sq, C7_x_Cbar7} via Kronecker primal-dual witnesses
(X = Z = M = B_1 kron B_2 for H2b feasibility, dual Lovasz M*_1 kron M*_2 for optimality).
"""
from __future__ import annotations

import json
import numpy as np

from script import (
    complement,
    cycle_graph,
    empty_graph,
    h2_uniform_radius,
    lovasz_primal,
    strong_product,
    th_bar_uniform_radius,
    _edge_indices,
    _nonedge_indices,
)


def main() -> None:
    A5 = cycle_graph(5)
    A7 = cycle_graph(7)
    A7c = complement(A7)

    base = {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "C5": A5,
        "C7": A7,
        "Cbar7": A7c,
    }
    values: dict[str, float] = {}
    for name, A in base.items():
        r = h2_uniform_radius(A, constrain_xz_support=True)
        values[name] = float(r["phi"])

    # Exact Kronecker primal-dual certificates for C5_sq, C7_sq, C7_x_Cbar7
    B_map = {}
    M_map = {}
    for name, A in (("C5", A5), ("C7", A7), ("Cbar7", A7c)):
        _, B_map[name] = th_bar_uniform_radius(A)
        _, M_map[name] = lovasz_primal(A, nonnegative=False)

    for key, g1, g2 in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        A12 = strong_product(base[g1], base[g2])
        n = A12.shape[0]
        # Primal H2b witness: X = Z = M = B1 kron B2
        B12 = np.kron(B_map[g1], B_map[g2])
        rad = float(np.mean(np.diag(B12)))
        ni, nj = _nonedge_indices(A12)
        assert float(np.max(np.abs(B12[ni, nj]))) < 1e-6 if len(ni) > 0 else True
        assert float(np.min(np.linalg.eigvalsh(B12))) > -1e-6
        H = np.block([[np.array([[1.0]]), np.full((1, n), rad)], [np.full((n, 1), rad), B12]])
        assert float(np.min(np.linalg.eigvalsh(H))) > -1e-6
        # Dual Lovasz witness: M* = M1 kron M2 (locks c_H2b <= 1/vartheta by AM-GM theorem)
        M12 = np.kron(M_map[g1], M_map[g2])
        ei, ej = _edge_indices(A12)
        assert float(np.max(np.abs(M12[ei, ej]))) < 1e-6 if len(ei) > 0 else True
        assert abs(float(np.trace(M12)) - 1.0) < 1e-6
        dual_vt = float(np.sum(M12))
        primal_phi = 1.0 / rad
        assert abs(primal_phi - dual_vt) < 1e-5
        values[key] = primal_phi

    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "p2_w02_haagerup_asym_corner",
                "values": values,
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
