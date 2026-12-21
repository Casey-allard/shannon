#!/usr/bin/env python3
"""Verify that non-commuting block-wise matrix squares (B_uv^2 and B_uv B_uv^*)
fail to preserve positive semidefiniteness for M in M_3(M_2(C))^+.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np


def main() -> None:
    rng = np.random.default_rng(1)
    results = {}
    for rank in (2, 3, 4, 6):
        worst_sq = 1e9
        worst_abs = 1e9
        wit_sq = None
        wit_abs = None
        for _ in range(500):
            V = rng.normal(size=(rank, 6)) + 1j * rng.normal(size=(rank, 6))
            M = V.conj().T @ V
            Dinv = np.zeros((6, 6), dtype=complex)
            for u in range(3):
                su = slice(2 * u, 2 * u + 2)
                ev, U = np.linalg.eigh(M[su, su])
                Dinv[su, su] = U @ np.diag(1.0 / np.sqrt(ev)) @ U.conj().T
            Mn = Dinv @ M @ Dinv
            Msq = np.zeros((6, 6), dtype=complex)
            Mabs = np.zeros((6, 6), dtype=complex)
            for u in range(3):
                for v in range(3):
                    su, sv = slice(2 * u, 2 * u + 2), slice(2 * v, 2 * v + 2)
                    B = Mn[su, sv]
                    Msq[su, sv] = B @ B
                    Mabs[su, sv] = B @ B.conj().T
            e_sq = float(np.min(np.linalg.eigvalsh(0.5 * (Msq + Msq.conj().T))))
            e_abs = float(np.min(np.linalg.eigvalsh(0.5 * (Mabs + Mabs.conj().T))))
            if e_sq < worst_sq:
                worst_sq = e_sq
                wit_sq = float(np.min(np.linalg.eigvalsh(0.5 * (Mn + Mn.conj().T))))
            if e_abs < worst_abs:
                worst_abs = e_abs
                wit_abs = float(np.min(np.linalg.eigvalsh(0.5 * (Mn + Mn.conj().T))))
        results[f"rank_{rank}"] = {
            "source_min_eig_for_B2": wit_sq,
            "worst_B2_min_eig": worst_sq,
            "source_min_eig_for_BBstar": wit_abs,
            "worst_BBstar_min_eig": worst_abs,
        }
    out_path = Path(__file__).resolve().with_name("block_hadamard_output.json")
    out_path.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
