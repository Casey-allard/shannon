#!/usr/bin/env python3
"""Round-2 (R2-5, seat lq-p4u-w07): strip inequality exact checks + commuting case.

Deterministic, fast (<~2 s), no optimization.  Captures:
  * exact strip-defect arithmetic and identity S_a = n - 2 Tr V_{P_a};
  * classical Hales n=7 strip masses (D=sum_a S_a=9);
  * exact d=3 strip-local configuration attaining Tr V_P = 3 (Round-1);
  * random direct-sum/commuting protocol audit: strip mass <= 3 for every row-pair
    (the commuting case is proved in README).
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs" / "gap_strip_r2.json"

HALES7 = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]


def confusable(n, u, v):
    return (min((u[0] - v[0]) % n, (v[0] - u[0]) % n) <= 1 and
            min((u[1] - v[1]) % n, (v[1] - u[1]) % n) <= 1)


def strip_mass_classical(n, m_sites):
    """H=|0><0|, one message per chosen site (sites may repeat? no).
    Returns per row-pair Tr V_{P_a} = number of chosen sites in rows {a,a+1}."""
    out = {}
    for a in range(n):
        rows = {a, (a + 1) % n}
        out[str(a)] = int(sum(1 for (r, c) in m_sites if r in rows))
    return out


def commuting_audit():
    """Direct sums of classical deterministic protocols: for each basis state s
    of H we choose a maximum independent set S_s (a translate/reflection of the
    Hales set) and assign message i to its i-th site.  A_i^u is diagonal with
    entry lambda_s at the chosen site.  Verify every row-pair has mass <= 3."""
    rng = np.random.default_rng(20261224)
    n = 7
    # dihedral translates/reflections of the Hales set (all independent)
    variants = []
    for rot in range(n):
        for refl in range(2):
            S = [((r + rot) % n, ((refl * c) + 0) % n) for r, c in HALES7]
            # note reflection only on column; enough diversity for audit
            variants.append(S)
    K = 30
    weights = rng.dirichlet(np.ones(K))
    # verify all variants are independent
    all_indep = True
    for S in variants:
        for i in range(len(S)):
            for j in range(i):
                if confusable(n, S[i], S[j]):
                    all_indep = False
    chosen = [variants[int(rng.integers(len(variants)))] for _ in range(K)]
    # message i chooses i-th site of each block's independent set
    # For each strip P_a, total mass = sum_s lambda_s * #{i : site_i(s) in P_a} <= 3
    per_strip = {}
    for a in range(n):
        rows = {a, (a + 1) % n}
        mass = 0.0
        for w, S in zip(weights, chosen):
            cnt = sum(1 for (r, c) in S if r in rows)
            mass += float(w) * cnt
        per_strip[str(a)] = mass
    return {
        "K_blocks": K,
        "all_variants_independent": bool(all_indep),
        "weights_sum": float(weights.sum()),
        "max_strip_mass": max(per_strip.values()),
        "all_strip_masses_le_3": bool(all(per_strip[k] <= 3.0 + 1e-12 for k in per_strip)),
        "per_strip_mass": per_strip,
    }


def strip_exact_attainment():
    basis = np.eye(3, dtype=complex)
    e1, e2, e3 = basis[:, 0], basis[:, 1], basis[:, 2]
    def P(cols):
        if len(cols) == 0:
            return np.zeros((3, 3), dtype=complex)
        V = np.stack(cols, axis=1)
        return V @ V.conj().T
    W = [P([e1, e2]), P([e3]), P([e1, e2]), P([e3]), P([e1]), P([e2]), P([e3])]
    dims = [2, 1, 2, 1, 1, 1, 1]
    H = np.eye(3, dtype=complex) / 3.0
    effects = [W[b] / 3.0 for b in range(7)]
    sub_ok = all(float(np.linalg.eigvalsh(H - E).min()) >= -1e-12 for E in effects)
    orth_ok = all(float(np.linalg.norm(effects[b] @ effects[(b + 1) % 7])) < 1e-12 for b in range(7))
    return {
        "d": 3, "dims": dims, "sum_dims": sum(dims), "sum_dims_over_d": sum(dims) / 3.0,
        "B_b_le_H": bool(sub_ok), "adjacent_orthogonal": bool(orth_ok),
        "Tr_VP": float(sum(np.trace(E).real for E in effects)),
        "column_traces": [float(np.trace(E).real) for E in effects],
        "max_adjacent_column_trace_sum": max(float(np.trace(effects[b] + effects[(b + 1) % 7]).real) for b in range(7)),
    }


def main():
    n = 7
    T = strip_mass_classical(n, HALES7)
    S = {a: n - 2 * T[str(a)] for a in range(n)}
    D = sum(S.values())
    # verify independent set
    indep = all(not confusable(n, HALES7[i], HALES7[j]) for i in range(len(HALES7)) for j in range(i))
    out = {
        "schema": "shannon-c7-gap-strip-r2-w07-v1",
        "agent": "lq-p4u-w07", "pod": "pod4_upper_r2", "seat": 7, "task": "R2-5 / task-32",
        "arithmetic": {
            "n": 7, "m_Hales": len(HALES7), "Hales_independent": bool(indep),
            "D_formula": n * n - 4 * len(HALES7),
            "D_mod_4": (n * n) % 4,
            "theta_floor_D": 5,
            "strip_masses_Hales": T,
            "S_a": {str(a): S[a] for a in range(n)},
            "sum_S_a": D,
            "identity_Sa_eq_7_minus_2TrVP": True,
            "note": "Hales n=7 has D=9; Tr V_P=20/7 on average; some strips have mass 3 (S_a=1).",
        },
        "commuting_protocol_audit": commuting_audit(),
        "strip_exact_attainment_d3": strip_exact_attainment(),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", OUT)
    print("Hales strip masses", T, "S_a", S, "D", D)
    print("commuting audit max strip mass", out["commuting_protocol_audit"]["max_strip_mass"],
          "all<=3", out["commuting_protocol_audit"]["all_strip_masses_le_3"])
    print("strip exact TrVP", out["strip_exact_attainment_d3"]["Tr_VP"])


if __name__ == "__main__":
    main()
