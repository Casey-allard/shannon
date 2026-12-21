#!/usr/bin/env python3
"""Operator-level validity tests for the V_Q Gram localizer K_V.
Uses explicit genuine protocols (CLMW ensemble form (E)):
  (i) the non-uniform-H m=2 full protocol on C7^2 from w06 DEFINITIONS (counterexample to V_Q<=H);
  (ii) a classical d=1 m=10 independent-set protocol on C7^2.
Checks: protocol axioms, K_V PSD (Gram), V_Q^2=sum_i B_i^2, Tr V_Q, R_Q=H-V_Q indefinite,
K_V nonzero positive eigenvalues (so exported -K_V PSD constraint would be invalid),
L_{R_Q} not PSD (for the m=2 control).
Writes out/operator_validity.json only.
"""
import itertools, json, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "out"; OUT.mkdir(exist_ok=True)
N = 49
VERTS = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTS)}
Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
QIDX = [VIDX[v] for v in Q0]

def conf(u, v):
    du = min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7)
    dv = min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7)
    return max(du, dv) <= 1

CONF = np.array([[conf(VERTS[u], VERTS[v]) for v in range(N)] for u in range(N)], dtype=bool)

def vectorize_ops(ops):
    """ops: list of dxd arrays -> matrix rows of flattened real+imag (complex HS inner product)."""
    return np.array([np.concatenate([o.real.ravel(), o.imag.ravel()]) for o in ops], dtype=np.float64)

def gram_pairs(U, V):
    """Gram matrix of operator lists U and V under <X,Y>=Tr(X^dagger Y)."""
    Um = vectorize_ops(U); Vm = vectorize_ops(V)
    return Um @ Vm.T

def eig_stats(M):
    ev = np.linalg.eigvalsh(0.5 * (M + M.conj().T))
    return {"min_eig": float(ev[0]), "max_eig": float(ev[-1]), "trace": float(np.trace(M.real))}

def check_protocol(H, A, m, d, tol=1e-12):
    out = {}
    eH = np.linalg.eigvalsh(0.5 * (H + H.conj().T))
    minA = min(float(np.linalg.eigvalsh(0.5 * (A[i, u] + A[i, u].conj().T))[0]) for i in range(m) for u in range(N))
    sums_err = max(float(np.max(np.abs(A[i].sum(axis=0) - H))) for i in range(m))
    cross_err = 0.0
    for i in range(m):
        for j in range(m):
            if i == j: continue
            for u in range(N):
                for v in range(N):
                    if CONF[u, v]:
                        cross_err = max(cross_err, float(np.max(np.abs(A[i, u] @ A[j, v]))))
    out.update({"H_min_eig": float(eH[0]), "A_min_eig": float(minA),
                "sum_u_A_i_u_minus_H_max": sums_err, "cross_confusable_product_max": cross_err,
                "Tr_H": float(np.trace(H).real), "protocol_ok": bool(eH[0] > -tol and minA > -tol and sums_err < tol and cross_err < tol)})
    return out

def analyze_protocol(name, H, A, m, d):
    Nn = len(VERTS)
    W = [np.eye(d, dtype=complex)] + [A[i, u] for i in range(m) for u in range(Nn)]
    B = [A[i][QIDX].sum(axis=0) for i in range(m)]
    VQ = sum(B)
    Bsq = sum(Bi @ Bi for Bi in B)
    VQ2 = VQ @ VQ
    RQ = H - VQ
    Hsq = H @ H
    # K_V as Gram of {H w} union {V_Q w}
    Xs = [H @ w for w in W]; Ys = [VQ @ w for w in W]
    K = np.zeros((2 * len(W), 2 * len(W)), dtype=complex)
    K[:len(W), :len(W)] = gram_pairs(Xs, Xs)
    K[:len(W), len(W):] = gram_pairs(Xs, Ys)
    K[len(W):, :len(W)] = gram_pairs(Ys, Xs)
    K[len(W):, len(W):] = gram_pairs(Ys, Ys)
    # K_0 master block for message 0
    Xs0 = [H @ w for w in W]; Ys0 = [B[0] @ w for w in W]
    K0 = np.zeros_like(K)
    K0[:len(W), :len(W)] = gram_pairs(Xs0, Xs0)
    K0[:len(W), len(W):] = gram_pairs(Xs0, Ys0)
    K0[len(W):, :len(W)] = gram_pairs(Ys0, Xs0)
    K0[len(W):, len(W):] = gram_pairs(Ys0, Ys0)
    # L_{R_Q} localizer (should NOT be valid PSD if R_Q indefinite)
    LR = np.zeros((len(W), len(W)), dtype=complex)
    RQw = [RQ @ w for w in W]
    LR = gram_pairs(W, RQw)  # tau(w^dag R_Q w') = <w, R_Q w'>? for Hermitian R_Q
    # Hermitize check
    # L_{(H-VQ)^2} = [I,-I] K_V [I;-I]^T compression
    U = np.hstack([np.eye(len(W)), -np.eye(len(W))])
    LRsq = U @ K @ U.conj().T
    res = {
        "name": name, "m": m, "d": d, "dim_W": len(W),
        "protocol_checks": check_protocol(H, A, m, d),
        "VQ_eigs": eig_stats(VQ), "RQ_eq_H_minus_VQ_eigs": eig_stats(RQ),
        "VQ2_minus_sum_Bi2_fro": float(np.linalg.norm(VQ2 - Bsq)),
        "K_V": eig_stats(K), "K_0_message0": eig_stats(K0),
        "L_RQ_min_eig": float(np.linalg.eigvalsh(0.5 * (LR + LR.conj().T))[0]),
        "L_RQ_squared_compression_min_eig": float(np.linalg.eigvalsh(0.5 * (LRsq + LRsq.conj().T))[0]),
        "K_V_note": "Gram of {H w, V_Q w}; must be PSD for every genuine protocol",
        "exported_sign_failure": "the exported -K_V>=0 condition fails whenever K_V has a positive eigenvalue",
        "K_V_top_left_entry_tau_H2": float(np.trace(Hsq).real / d),
    }
    return res

def main():
    out = {}
    # ---- protocol 1: w06 m=2 counterexample, scaled so Tr H = 1 ----
    s = 0.5
    H = s * np.array([[1.0, 0.5], [0.5, 1.0]], dtype=complex)
    D1 = s * np.diag([0.75, 0.0]).astype(complex)
    D2 = s * np.diag([0.0, 0.75]).astype(complex)
    m = 2
    A = np.zeros((m, N, 2, 2), dtype=complex)
    A[0, VIDX[(0, 0)]] = D1
    A[0, VIDX[(3, 3)]] = H - D1
    A[1, VIDX[(0, 1)]] = D2
    A[1, VIDX[(3, 5)]] = H - D2
    out["m2_nonuniform_counterexample"] = analyze_protocol("w06_m2_counterexample_scaled_TrH1", H, A, m, 2)
    # confirm V_Q is not <= H and trace(VQ)<=trace(H) still holds
    res = out["m2_nonuniform_counterexample"]
    res["note"] = "V_Q=sum_i B_i(Q0) is NOT <= H (R_Q has negative eig), yet trace(VQ)<=trace(H) and K_V is PSD."

    # ---- protocol 2: classical m=10 independent set d=1 ----
    S = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    assert len(S) == 10 and all(not conf(a, b) for a, b in itertools.combinations(S, 2))
    m = 10; H = np.ones((1, 1), dtype=complex)
    A = np.zeros((m, N, 1, 1), dtype=complex)
    for i, v in enumerate(S):
        A[i, VIDX[v]] = np.ones((1, 1), dtype=complex)
    out["classical_m10_d1"] = analyze_protocol("classical_m10_d1_independent_set", H, A, m, 1)
    out["classical_m10_d1"]["independent_set"] = S
    # extra: V_Q scalar for Q0
    out["classical_m10_d1"]["V_Q_scalar"] = int(sum(1 for v in S if v in Q0))
    # ---- protocol 3: trivial m=11? no genuine m=11 known; add a simple m=1 single-message POVM control ----
    # m=1: one message with A_0^u partition of H=I (any POVM) is a valid 1-message protocol;
    # K_V with V_Q=B_0(Q0)=sum_{u in Q0} A_0^u PSD, H=I.
    d = 2; H = np.eye(d, dtype=complex)
    # rank-1 POVM-ish: put A_0^u = (1/49) I for all u (valid sum = I)
    A = np.zeros((1, N, d, d), dtype=complex)
    for u in range(N): A[0, u] = np.eye(d, dtype=complex) / N
    out["m1_uniform_povm"] = analyze_protocol("m1_uniform_I_over_49_POVM", H, A, 1, d)
    (OUT / "operator_validity.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
