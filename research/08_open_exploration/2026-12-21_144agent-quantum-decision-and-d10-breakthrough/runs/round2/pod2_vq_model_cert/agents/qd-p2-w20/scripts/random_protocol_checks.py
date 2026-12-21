#!/usr/bin/env python3
"""Numerical consistency checks of K_V on random true protocols.

Constructs actual finite-dimensional CLMW protocols satisfying H>=0, Tr H=1,
A_i^u>=0, sum_u A_i^u=H, A_i^u A_j^v=0 for confusable i!=j pairs:
  * m=2 rich noncommuting/non-uniform protocols with multiple B_i(Q0) nonzero
    and R_Q=H-V_Q not PSD (randomized m=2 counterexample blocks);
  * m=3,5 noncommuting random protocols with two sites per message;
  * m=10 block-diagonal random protocols on maximum independent 10-sets.
For each protocol verifies protocol constraints, builds the direct Gram matrix
of {H w, V_Q w : w in W} (the definition of K_V), compares it with the block
moment assembly, checks PSD and implied localizers, trace bounds and B_iB_j=0.
Also checks the explicit scaled m=2 counterexample from DEFINITIONS.md.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

N = 7
NV = 49
VERT = [(x, y) for x in range(N) for y in range(N)]
Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
QIDX = [x * 7 + y for x, y in Q0]
# known maximum independent 10-set (distinct vertices pairwise non-confusable)
S10 = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
       (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]


def confusable(a, b):
    dx = abs(a[0] - b[0]); dy = abs(a[1] - b[1])
    return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1


def idx(x, y):
    return x * 7 + y


def random_unitary(rng, d):
    z = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    q, r = np.linalg.qr(z)
    ph = np.diag(r) / np.abs(np.diag(r))
    return q * ph[None, :]


def random_psd_trace1(rng, d):
    g = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    h = g @ g.conj().T
    return h / np.trace(h).real


def make_m2_rich(rng, nblocks=5):
    """Direct sum of randomized counterexample blocks; m=2, both B_i nonzero."""
    m = 2
    blocks = []
    for _ in range(nblocks):
        U = random_unitary(rng, 2)
        c = float(rng.uniform(0.3, 0.6))
        delta = float(rng.uniform(0.05, 0.2))
        a = 1.0 - c * c - delta
        b = 1.0 - c * c - 0.5 * delta
        Hw = np.array([[1.0, c], [c, 1.0]], dtype=np.complex128)
        Hk = U @ Hw @ U.conj().T
        Ak = U @ np.diag([a, 0.0]) @ U.conj().T
        Bk = U @ np.diag([0.0, b]) @ U.conj().T
        blocks.append((Hk, Ak, Bk))
    d = 2 * nblocks
    H = np.zeros((d, d), dtype=np.complex128)
    A = np.zeros((m, NV, d, d), dtype=np.complex128)
    for k, (Hk, Ak, Bk) in enumerate(blocks):
        s = slice(2 * k, 2 * k + 2)
        H[s, s] = Hk
        # msg0: (0,0) in Q0, (3,3) far; msg1: (0,1) in Q0, (3,5) far
        A[0, idx(0, 0)][s, s] = Ak
        A[0, idx(3, 3)][s, s] = Hk - Ak
        A[1, idx(0, 1)][s, s] = Bk
        A[1, idx(3, 5)][s, s] = Hk - Bk
    tr = float(np.trace(H).real)
    return H / tr, A / tr


def make_m3_rich(rng, nblocks=3):
    """m=3: messages 0,1 rich counterexample blocks; message 2 arbitrary
    two-site partition at sites far from all other message sites."""
    H, A2 = make_m2_rich(rng, nblocks=nblocks)
    d = H.shape[0]
    A = np.zeros((3, NV, d, d), dtype=np.complex128)
    A[:2] = A2
    blocks = []
    for k in range(nblocks):
        s = slice(2 * k, 2 * k + 2)
        Hk = H[s, s]
        W = random_unitary(rng, 2)
        eigs = rng.uniform(0.05, 0.95, size=2)
        Q = W @ np.diag(eigs) @ W.conj().T
        # H^{1/2} Q H^{1/2}
        wh, Vh = np.linalg.eigh(Hk)
        Hh = Vh @ np.diag(np.sqrt(wh)) @ Vh.conj().T
        P = Hh @ Q @ Hh
        P = 0.5 * (P + P.conj().T)
        blocks.append((s, P, Hk - P))
    for s, P, C in blocks:
        A[2, idx(3, 0)][s, s] = P
        A[2, idx(5, 5)][s, s] = C
    tr = float(np.trace(H).real)
    return H / tr, A / tr


def make_m5_independent_two_site(rng, d=8):
    """m=5 noncommuting protocol: 2 sites per message from an independent 10-set."""
    m = 5
    H = random_psd_trace1(rng, d)
    wh, Vh = np.linalg.eigh(H)
    Hh = Vh @ np.diag(np.sqrt(np.maximum(wh, 0.0))) @ Vh.conj().T
    A = np.zeros((m, NV, d, d), dtype=np.complex128)
    for i in range(m):
        U = random_unitary(rng, d)
        eigs = rng.uniform(0.02, 0.98, size=d)
        Q = U @ np.diag(eigs) @ U.conj().T
        P = Hh @ Q @ Hh
        P = 0.5 * (P + P.conj().T)
        C = H - P
        C = 0.5 * (C + C.conj().T)
        u1 = idx(*S10[2 * i]); u2 = idx(*S10[2 * i + 1])
        A[i, u1] = P
        A[i, u2] = C
    return H, A


def make_m10_block(rng, nblocks=12, dblk=2):
    """m=10 true protocol: block k assigns each message to a distinct vertex of
    an independent 10-set (S10 shifted by offset k, with S10 or its translate).
    Each block carries a random PSD H_k."""
    m = 10
    d = nblocks * dblk
    H = np.zeros((d, d), dtype=np.complex128)
    A = np.zeros((m, NV, d, d), dtype=np.complex128)
    S_alt = [(x, (y + 3) % 7) for x, y in S10]
    assert len(S_alt) == 10 and len(set(S_alt)) == 10
    assert all(not confusable(a, b) for i, a in enumerate(S_alt)
               for b in S_alt[i + 1:])
    for k in range(nblocks):
        s = slice(dblk * k, dblk * (k + 1))
        Hk = random_psd_trace1(rng, dblk)
        H[s, s] = Hk
        S = S10 if (k % 3 != 2) else S_alt
        # rotate message assignment so different messages occupy S[0]=(0,0)
        off = k % 10
        for i in range(m):
            u = S[(i + off) % 10]
            A[i, idx(*u)][s, s] = Hk
    tr = float(np.trace(H).real)
    return H / tr, A / tr


def analyze_protocol(label, H, A):
    m, nv, d, d2 = A.shape
    assert nv == NV and d == d2
    H = np.asarray(H, dtype=np.complex128)
    A = np.asarray(A, dtype=np.complex128)
    # protocol violation metrics
    hermH = float(np.max(np.abs(H - H.conj().T)))
    minH = float(np.min(np.linalg.eigvalsh((H + H.conj().T) / 2)))
    trHerr = abs(complex(np.trace(H)) - 1.0)
    hermA = float(np.max(np.abs(A - A.conj().transpose(0, 1, 3, 2))))
    minA = float(min(float(np.min(np.linalg.eigvalsh((A[i, u] + A[i, u].conj().T) / 2)))
                     for i in range(m) for u in range(NV)))
    sumerr = max(float(np.max(np.abs(A[i].sum(axis=0) - H))) for i in range(m))
    cross_err = 0.0
    nconf = 0
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(NV):
                for v in range(NV):
                    if confusable(VERT[u], VERT[v]):
                        nconf += 1
                        if np.any(A[i, u]) and np.any(A[j, v]):
                            e = float(np.max(np.abs(A[i, u] @ A[j, v])))
                            if e > cross_err:
                                cross_err = e
    # B_i = A_i(Q0), V_Q, R_Q
    B = np.stack([A[i, QIDX].sum(axis=0) for i in range(m)], axis=0)
    V = B.sum(axis=0)
    R = H - V
    V2 = V @ V
    B2sum = sum(B[i] @ B[i] for i in range(m))
    v2_err = float(np.max(np.abs(V2 - B2sum)))
    BiBj = 0.0
    for i in range(m):
        for j in range(m):
            if i != j:
                BiBj = max(BiBj, float(np.max(np.abs(B[i] @ B[j]))))
    # word space D = 1 + m*49
    D = 1 + m * NV
    W = np.zeros((D, d, d), dtype=np.complex128)
    W[0] = np.eye(d, dtype=np.complex128)
    for i in range(m):
        for u in range(NV):
            W[1 + i * NV + u] = A[i, u]
    sqrt_d = np.sqrt(float(d))
    HW = np.einsum("ab,ibc->iac", H, W)
    VW = np.einsum("ab,ibc->iac", V, W)
    flatH = HW.reshape(D, d * d) / sqrt_d
    flatV = VW.reshape(D, d * d) / sqrt_d
    # Block moments directly from operator definitions
    HH = flatH @ flatH.conj().T
    HA = flatH @ flatV.conj().T
    AA = flatV @ flatV.conj().T
    K_block = np.block([[HH, HA], [HA.conj().T, AA]])
    Z = np.concatenate([flatH, flatV], axis=0)
    K_gram = Z @ Z.conj().T
    gram_block_diff = float(np.max(np.abs(K_gram - K_block)))
    hermK = float(np.max(np.abs(K_gram - K_gram.conj().T)))
    eigK = np.linalg.eigvalsh((K_gram + K_gram.conj().T) / 2)
    min_eig_K = float(eigK[0])
    # implied localizers
    RW = np.einsum("ab,ibc->iac", R, W)
    flatR = RW.reshape(D, d * d) / sqrt_d
    L_R2 = flatR @ flatR.conj().T
    min_eig_R2 = float(np.min(np.linalg.eigvalsh((L_R2 + L_R2.conj().T) / 2)))
    # [I,-I] K [I;-I]^T should equal L_R2
    L_R2_from_K = HH - HA - HA.conj().T + AA
    R2_identity_diff = float(np.max(np.abs(L_R2 - L_R2_from_K)))
    # scalar family P=cH+dV at a sample point; equals [cI,dI] K [cI;dI]^T
    c, dd = 0.73, -0.41
    P = c * H + dd * V
    PW = np.einsum("ab,ibc->iac", P, W)
    flatP = PW.reshape(D, d * d) / sqrt_d
    L_scalar = flatP @ flatP.conj().T
    scal_from_K = c * c * HH + c * dd * (HA + HA.conj().T) + dd * dd * AA
    scalar_identity_diff = float(np.max(np.abs(L_scalar - scal_from_K)))
    min_eig_scalar = float(np.min(np.linalg.eigvalsh((L_scalar + L_scalar.conj().T) / 2)))
    # V_Q>=0 and L_{V_Q} PSD (using V^{1/2} since V PSD)
    eV, UV = np.linalg.eigh((V + V.conj().T) / 2)
    Vhalf = UV @ np.diag(np.sqrt(np.maximum(eV, 0.0))) @ UV.conj().T
    VhW = np.einsum("ab,ibc->iac", Vhalf, W)
    flatVh = VhW.reshape(D, d * d) / sqrt_d
    L_V = flatVh @ flatVh.conj().T
    min_eig_LV = float(np.min(np.linalg.eigvalsh((L_V + L_V.conj().T) / 2)))
    eigR = np.linalg.eigvalsh((R + R.conj().T) / 2)
    trH = float(np.trace(H).real)
    trV = float(np.trace(V).real)
    return {
        "label": label, "m": int(m), "d": int(d), "dim_W": int(D),
        "protocol_violations": {
            "hermiticity_H": hermH, "min_eig_H": minH, "trace_H_error": float(trHerr),
            "hermiticity_A_max": hermA, "min_eig_A": float(minA),
            "sum_rule_max_abs": float(sumerr), "cross_zero_max_abs": float(cross_err),
            "n_confusable_message_pairs_sites": int(nconf),
        },
        "operator_identities": {
            "V2_minus_sum_Bi2_max_abs": v2_err,
            "BiBj_max_abs_i_neq_j": BiBj,
        },
        "K_V": {
            "gram_vs_block_max_abs_diff": gram_block_diff,
            "hermiticity_error": hermK,
            "min_eigenvalue": min_eig_K,
            "max_eigenvalue": float(eigK[-1]),
            "psd_within_tol": bool(min_eig_K >= -1e-11),
        },
        "implied_localizers": {
            "L_(H-V)^2_min_eig": min_eig_R2,
            "L_(H-V)^2_identity_diff": R2_identity_diff,
            "scalar_cH_plus_dV_min_eig": min_eig_scalar,
            "scalar_identity_diff": scalar_identity_diff,
            "L_V_min_eig": min_eig_LV,
        },
        "R_Q": {
            "min_eig_R_Q": float(eigR[0]), "max_eig_R_Q": float(eigR[-1]),
            "R_Q_is_PSD": bool(eigR[0] >= -1e-12),
            "trace_V_minus_trace_H": float(trV - trH),
            "trace_bound_TrV_le_TrH_holds": bool(trV <= trH + 1e-12),
        },
    }


def scaled_counterexample():
    H0 = np.array([[1.0, 0.5], [0.5, 1.0]], dtype=np.complex128) / 2.0
    A0 = np.diag([0.75, 0.0]).astype(np.complex128) / 2.0
    A1 = np.diag([0.0, 0.75]).astype(np.complex128) / 2.0
    m = 2; d = 2
    A = np.zeros((m, NV, d, d), dtype=np.complex128)
    A[0, idx(0, 0)] = A0
    A[0, idx(3, 3)] = H0 - A0
    A[1, idx(0, 1)] = A1
    A[1, idx(3, 5)] = H0 - A1
    return H0, A


def main() -> int:
    rng = np.random.default_rng(20261221)
    protocols = [
        ("explicit_scaled_counterexample_m2", *scaled_counterexample()),
        ("random_rich_m2_blocks5", *make_m2_rich(rng, 5)),
        ("random_rich_m3_blocks3", *make_m3_rich(rng, 3)),
        ("random_two_site_m5_d8", *make_m5_independent_two_site(rng, 8)),
        ("random_block_m10_12blocks_d2", *make_m10_block(rng, 12, 2)),
        ("random_block_m10_6blocks_d3", *make_m10_block(rng, 6, 3)),
    ]
    rows = []
    for label, H, A in protocols:
        r = analyze_protocol(label, H, A)
        rows.append(r)
        print(label, "m", r["m"], "d", r["d"],
              "min_eig_K", r["K_V"]["min_eigenvalue"],
              "R_Q_min", r["R_Q"]["min_eig_R_Q"],
              "cross", r["protocol_violations"]["cross_zero_max_abs"])

    summary = {
        "n_protocols": len(rows),
        "all_protocols_valid": all(
            r["protocol_violations"]["hermiticity_H"] <= 1e-12
            and r["protocol_violations"]["min_eig_H"] >= -1e-12
            and r["protocol_violations"]["trace_H_error"] <= 1e-12
            and r["protocol_violations"]["hermiticity_A_max"] <= 1e-12
            and r["protocol_violations"]["min_eig_A"] >= -1e-12
            and r["protocol_violations"]["sum_rule_max_abs"] <= 1e-12
            and r["protocol_violations"]["cross_zero_max_abs"] <= 1e-12
            for r in rows),
        "min_eig_K_V_over_all": min(r["K_V"]["min_eigenvalue"] for r in rows),
        "max_eig_K_V_over_all": max(r["K_V"]["max_eigenvalue"] for r in rows),
        "all_K_V_psd_within_1e-11": all(r["K_V"]["psd_within_tol"] for r in rows),
        "max_gram_block_diff": max(r["K_V"]["gram_vs_block_max_abs_diff"] for r in rows),
        "max_V2_sum_Bi2_diff": max(r["operator_identities"]["V2_minus_sum_Bi2_max_abs"] for r in rows),
        "max_BiBj_diff": max(r["operator_identities"]["BiBj_max_abs_i_neq_j"] for r in rows),
        "all_L_H_minus_V_sq_psd": all(r["implied_localizers"]["L_(H-V)^2_min_eig"] >= -1e-11 for r in rows),
        "all_scalar_localizers_psd": all(r["implied_localizers"]["scalar_cH_plus_dV_min_eig"] >= -1e-11 for r in rows),
        "all_L_V_psd": all(r["implied_localizers"]["L_V_min_eig"] >= -1e-11 for r in rows),
        "all_trace_bounds_hold": all(r["R_Q"]["trace_bound_TrV_le_TrH_holds"] for r in rows),
        "n_protocols_with_R_Q_not_PSD": sum(1 for r in rows if not r["R_Q"]["R_Q_is_PSD"]),
        "min_eig_R_Q_over_all": min(r["R_Q"]["min_eig_R_Q"] for r in rows),
    }
    report = {
        "purpose": "numerical validation of K_V validity on random true protocols",
        "note": ("No m=11 true protocol is known/claimed; random true protocols use m=2,3,5,10. "
                 "The operator proof of K_V validity is m-independent."),
        "summary": summary,
        "protocols": rows,
    }
    with open(OUT / "random_protocol_checks.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
