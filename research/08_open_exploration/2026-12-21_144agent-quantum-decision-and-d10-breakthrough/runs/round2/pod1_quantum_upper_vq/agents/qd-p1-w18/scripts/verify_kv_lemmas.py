#!/usr/bin/env python3
"""Random sanity checks for the scalar K_V lemmas (outputs/kv_lemma_checks.json).

Builds genuinely admissible B_i: H > 0 density-like PSD of trace 1,
P_i = orthogonal projections with P_i P_j = 0, B_i = eps * P_i with
eps <= lambda_min(H) so 0 <= B_i <= H.
Verifies:
  a = tau(H^2), b = tau(H V_Q), c = tau(V_Q^2)
  c <= b <= a and a*c >= b^2 (and K_V 2x2 PSD).
This is a sanity check only; proofs are in GAP_STRIP_VQ.md.
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")


def rand_density(rng, d):
    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    H = Z @ Z.conj().T
    return H / np.trace(H).real


def main():
    rng = np.random.default_rng(20261221)
    rows = []
    ok = True
    for d in [2, 3, 4, 5, 6]:
        for trial in range(25):
            H = rand_density(rng, d)
            lam_min = float(np.linalg.eigvalsh(H).min())
            # random unitary; split basis columns into k orthogonal blocks
            Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
            Q, _ = np.linalg.qr(Z)
            k = int(rng.integers(2, d + 1))
            # assign each coordinate to one of k blocks (some possibly empty)
            assign = rng.integers(0, k, size=d)
            eps = 0.5 * lam_min
            Ps = []
            for r in range(k):
                cols = [j for j in range(d) if assign[j] == r]
                if cols:
                    U = Q[:, cols]
                    Ps.append(U @ U.conj().T)
            Bs = [eps * P for P in Ps]
            VQ = sum(Bs, np.zeros((d, d), dtype=complex))
            # verify constraints
            for B in Bs:
                assert np.linalg.eigvalsh(B).min() > -1e-10
                assert np.linalg.eigvalsh(H - B).min() > -1e-10
            for i in range(len(Bs)):
                for j in range(i + 1, len(Bs)):
                    assert np.linalg.norm(Bs[i] @ Bs[j]) < 1e-10
            a = float(np.trace(H @ H).real) / d
            b = float(np.trace(H @ VQ).real) / d
            c = float(np.trace(VQ @ VQ).real) / d
            conds = (c <= b + 1e-10) and (b <= a + 1e-10) and (a * c >= b * b - 1e-12)
            ok = ok and conds
            rows.append({"d": d, "trial": trial, "a": a, "b": b, "c": c,
                         "ac_minus_b2": a * c - b * b,
                         "ok": bool(conds)})
    out = {"n_tests": len(rows), "all_ok": bool(ok),
           "inequalities": ["c <= b", "b <= a", "a*c >= b^2"],
           "sample": rows[:5],
           "min_ac_minus_b2": min(r["ac_minus_b2"] for r in rows),
           "max_c_minus_b": max(r["c"] - r["b"] for r in rows),
           "max_b_minus_a": max(r["b"] - r["a"] for r in rows)}
    with open(os.path.join(OUT, "kv_lemma_checks.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("tests", out["n_tests"], "all_ok", out["all_ok"],
          "min(ac-b2)", out["min_ac_minus_b2"])


if __name__ == "__main__":
    main()
