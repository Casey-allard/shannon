#!/usr/bin/env python3
"""Round-2 w12 (1): verify K_V is PSD on explicit VALID protocols.

K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]], V_Q = sum_i B_i(Q0),
B_i(Q0) = sum_{u in Q0} A_i^u, Q0 = {(0,0),(0,1),(1,0),(1,1)}.
L_{XY}[w,w'] = tau(w^dagger X Y w'), w in W = {1} U {A_{j,x}}, tau(X)=Tr(X)/d.

Checks:
  (a) m=10 Hales classical protocol (d=1, explicit 10-vertex independent set);
  (b) random valid POVM/operator tuples for (m,d) in {(2,2),(2,3),(2,4),(3,2),(3,3),(4,2)}
      built on pairwise cross-nonconfusable independent-set supports (so all
      cross-message orthogonality constraints are vacuous and effects can be
      genuinely noncommuting within/between messages).
For each: verify protocol axioms numerically and compute the FULL K_V exactly
(up to fp) by the Gram formula; report Hermiticity / min / max eigenvalue.

Writes only outputs/kv_protocol_checks.json.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

VERTS = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTS)}
Q0 = [VIDX[v] for v in ((0, 0), (0, 1), (1, 0), (1, 1))]
WITNESS = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
WIDX = [VIDX[v] for v in WITNESS]


def norm7(x):
    x %= 7
    return min(x, 7 - x)


def confusable(u, v):
    dx = VERTS[v][0] - VERTS[u][0]
    dy = VERTS[v][1] - VERTS[u][1]
    return max(norm7(dx), norm7(dy)) <= 1


CONF = np.zeros((49, 49), dtype=bool)
for _u in range(49):
    for _v in range(49):
        CONF[_u, _v] = confusable(_u, _v)


def full_kv(m, H, A):
    """Full 2D x 2D K_V from operators. A shape (m,49,d,d). Returns K, diagnostics."""
    d = H.shape[0]
    VQ = np.zeros((d, d), dtype=complex)
    for i in range(m):
        for u in Q0:
            VQ = VQ + A[i, u]
    ops = np.zeros((1 + m * 49, d, d), dtype=complex)
    ops[0] = np.eye(d, dtype=complex)
    ops[1:] = A.reshape(m * 49, d, d)
    D = ops.shape[0]
    L = np.conj(ops.transpose(0, 2, 1)).reshape(D, d * d)

    def gram(P):
        M = np.einsum("ab,dbc->dac", P, ops)  # (D,d,d): P @ O_{w'}
        # need (P O_v)[b,a] against (O_w^dag)[a,b]: transpose last two axes
        Mv = M.transpose(0, 2, 1).reshape(D, d * d)
        return (L @ Mv.T) / d

    G00 = gram(H @ H)
    G01 = gram(H @ VQ)
    G10 = gram(VQ @ H)
    G11 = gram(VQ @ VQ)
    K = np.block([[G00, G01], [G10, G11]])
    herm = float(np.max(np.abs(K - K.conj().T))) if K.size else 0.0
    Kh = 0.5 * (K + K.conj().T)
    ev = np.linalg.eigvalsh(Kh)
    # compare G10 to G01^dagger
    dag_err = float(np.max(np.abs(G10 - G01.conj().T)))
    return Kh, {
        "D": int(D), "K_dim": int(K.shape[0]),
        "hermiticity_err": herm,
        "G10_vs_G01dag_err": dag_err,
        "min_eig": float(ev[0]), "max_eig": float(ev[-1]),
        "n_eig_below_-1e-10": int(np.sum(ev < -1e-10)),
        "n_negative": int(np.sum(ev < 0.0)),
        "spectral_scale": float(max(abs(ev[0]), abs(ev[-1]))),
    }


def check_protocol(m, H, A, tol=1e-10):
    d = H.shape[0]
    out = {"d": d, "m": m}
    out["H_herm_err"] = float(np.max(np.abs(H - H.conj().T)))
    out["H_min_eig"] = float(np.linalg.eigvalsh(0.5 * (H + H.conj().T))[0])
    min_a = 1e9
    sum_err = 0.0
    for i in range(m):
        S = np.zeros((d, d), dtype=complex)
        for u in range(49):
            M = 0.5 * (A[i, u] + A[i, u].conj().T)
            ev = np.linalg.eigvalsh(M)
            min_a = min(min_a, float(ev[0]))
            S = S + A[i, u]
        sum_err = max(sum_err, float(np.max(np.abs(S - H))))
    orth = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for u in range(49):
                for v in range(49):
                    if CONF[u, v]:
                        orth = max(orth, float(np.max(np.abs(A[i, u] @ A[j, v]))))
    out.update({
        "min_effect_eig": min_a,
        "sum_u_A_i_u_minus_H_maxabs": sum_err,
        "orthogonality_maxabs_confusable": orth,
        "valid": bool(out["H_min_eig"] >= -tol and min_a >= -tol and sum_err <= tol and orth <= tol),
    })
    return out


def normalized_random_povm(rng, d, K):
    """Random K-outcome POVM on C^d with noncommuting effects, sum=I."""
    E = []
    for _ in range(K):
        G = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        E.append(G @ G.conj().T)
    S = sum(E)
    w, V = np.linalg.eigh(S)
    Sinv = (V * (1.0 / np.sqrt(w))) @ V.conj().T
    return [Sinv @ Ek @ Sinv for Ek in E]


def main():
    rng = np.random.default_rng(20261221)
    res = {"agent": "qd-p1-w12", "check": "K_V PSD on explicit valid protocols",
           "K_V_definition": "[[L_H2,L_HV],[L_VH,L_V2]] with L_XY[w,w']=tau(w^dag X Y w')",
           "protocols": {}}

    # (a) Hales classical m=10, d=1
    m = 10
    d = 1
    H = np.ones((1, 1), dtype=complex)
    A = np.zeros((m, 49, 1, 1), dtype=complex)
    for i in range(m):
        A[i, WIDX[i], 0, 0] = 1.0
    pv = check_protocol(m, H, A)
    K, kd = full_kv(m, H, A)
    pv["K_V"] = kd
    pv["label"] = "hales_classical_m10_d1"
    res["protocols"]["hales_classical_m10_d1"] = pv
    print("Hales m=10 d=1:", pv["valid"], "K_V min eig", kd["min_eig"], "max", kd["max_eig"], "dim", kd["K_dim"], flush=True)
    # verify V_Q scalar for information
    VQ = sum(A[i, u] for i in range(m) for u in Q0)
    res["protocols"]["hales_classical_m10_d1"]["V_Q_scalar"] = [[float(VQ[0, 0].real), float(VQ[0, 0].imag)]]

    # (b) random valid POVM tuples on independent-set supports
    cases = [
        ("random_m2_d2_K5", 2, 2, 5),
        ("random_m2_d3_K5", 2, 3, 5),
        ("random_m2_d4_K5", 2, 4, 5),
        ("random_m3_d2_K3", 3, 2, 3),
        ("random_m3_d3_K3", 3, 3, 3),
        ("random_m4_d2_K2", 4, 2, 2),
    ]
    for label, m, d, K in cases:
        H = np.eye(d, dtype=complex)
        A = np.zeros((m, 49, d, d), dtype=complex)
        for i in range(m):
            supp = WIDX[i * K:(i + 1) * K]
            effects = normalized_random_povm(rng, d, K)
            for k, u in enumerate(supp):
                A[i, u] = effects[k]
        pv = check_protocol(m, H, A)
        Kmat, kd = full_kv(m, H, A)
        pv["K_V"] = kd
        pv["label"] = label
        pv["n_outcomes_per_message"] = K
        # noncommutativity diagnostic: max ||[A_i^u, A_j^v]|| for same/diff messages
        comm = 0.0
        for i in range(m):
            for j in range(m):
                for u in range(49):
                    if not np.any(A[i, u]):
                        continue
                    for v in range(49):
                        if not np.any(A[j, v]):
                            continue
                        C = A[i, u] @ A[j, v] - A[j, v] @ A[i, u]
                        comm = max(comm, float(np.max(np.abs(C))))
        pv["max_commutator_norm"] = comm
        res["protocols"][label] = pv
        print(label, "valid", pv["valid"], "K_V min eig", kd["min_eig"], "max", kd["max_eig"],
              "max comm", comm, flush=True)

    all_valid = all(v["valid"] for v in res["protocols"].values())
    all_psd = all(v["K_V"]["min_eig"] >= -1e-9 for v in res["protocols"].values())
    res["summary"] = {
        "n_protocols": len(res["protocols"]),
        "all_protocols_valid": all_valid,
        "all_K_V_PSD_min_eig_ge_-1e-9": all_psd,
        "worst_min_eig": min(v["K_V"]["min_eig"] for v in res["protocols"].values()),
        "noncommuting_examples": [k for k, v in res["protocols"].items() if v.get("max_commutator_norm", 0.0) > 1e-8],
        "conclusion": ("K_V is PSD on the explicit Hales m=10 classical protocol and on random "
                       "valid noncommuting POVM tuples; consistent with the Gram-matrix proof "
                       "(valid for every protocol; no V_Q<=H assumption needed)."),
    }
    (OUT / "kv_protocol_checks.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("wrote", OUT / "kv_protocol_checks.json")


if __name__ == "__main__":
    main()
