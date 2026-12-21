#!/usr/bin/env python3
"""SDP relaxations and SDP-guided rounding for the general block-frame problem.

R1 -- twirled Shor / row-Gram relaxation (general K):
    Shor lift X = vec(W) vec(W)^* of the quadratic equations
      W_i^* W_i = rho (i=1..m),  MK o (W_i W_j^*) = 0 (i != j)
    is averaged over the right U(r) action; the invariant part is
    X = I_r (x) Z  (after rescaling), where Z is an (m*49K) x (m*49K) PSD
    block matrix [A B ...; B A ...] with M o B-confusable = 0.
    Averaging further over S_m, Aut(C7^2) and S_K (row permutations inside a
    vertex block) leaves 34 real variables:
      A = X_A (x) I_K + Y_A (x) J_K,  B = U_B (x) I_K + V_B (x) J_K,
      X_A = sum_o (alphaA_o-betaA_o) O_o,  Y_A = sum_o betaA_o O_o ...
    PSD constraints are 49x49: X_A, X_A + K Y_A, X_A-U_B,
    (X_A-U_B)+K(Y_A-V_B), X_A+(m-1)U_B, (X_A+(m-1)U_B)+K(Y_A+(m-1)V_B).
    Trace normalization Tr(Z)=1.  Feasibility is trivial (B=0), so we use
    linear objectives to generate structured feasible Z for rounding.

R2 -- Hilbert-Schmidt (noncommutative) Gram relaxation:
    G_{(i,u),(j,v)} = Tr(beta_i^u beta_j^v) for general PSD beta.
    After S_m x Aut averaging: diagonal block P (49x49), off-diagonal Q.
    Constraints: G >= 0 entrywise, Q zero on confusable pairs,
    P-Q >= 0, P+(m-1)Q >= 0, (P-Q) 1 = 0, and Tr(P)=1 normalization.
    In 10 orbit variables this is 20 variables / two 49x49 PSD blocks.
    It is feasible at m=11 (near boundary) and infeasible at m=12, matching
    the Lovasz-theta floor 11 (so it cannot exclude m=11 either).

All solves use cvxpy + CLARABEL only.  SCS is never used for any claim.
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import block_frame as bf  # noqa: E402

NV = 49
N7 = 7
VERT = bf.VERT
M = bf.M

# ---- Aut(C7^2) orbits on ordered vertex pairs -------------------------------
ORBITS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
CONF_ORBITS = {(0, 0), (0, 1), (1, 1)}
NONCONF_ORBITS = [o for o in ORBITS if o not in CONF_ORBITS]


def cdist(a, b):
    d = abs((a - b) % 7)
    return min(d, 7 - d)


def orb_of(u, v):
    a = cdist(VERT[u][0], VERT[v][0])
    b = cdist(VERT[u][1], VERT[v][1])
    return tuple(sorted((a, b)))


PAIR_ORB = np.zeros((NV, NV), dtype=int)
for u in range(NV):
    for v in range(NV):
        PAIR_ORB[u, v] = ORBITS.index(orb_of(u, v))

# Orbit indicator matrices O_o (49x49, 0/1, symmetric)
O_MATS = [np.array([[1.0 if PAIR_ORB[u, v] == k else 0.0 for v in range(NV)]
                    for u in range(NV)]) for k in range(len(ORBITS))]
ORB_COUNTS = [float(O.sum()) for O in O_MATS]
assert all(np.array_equal(O, O.T) for O in O_MATS)
assert all(abs(ORB_COUNTS[k] - float((PAIR_ORB == k).sum())) < 1e-12 for k in range(10))


def _linear_combo(vals):
    out = np.zeros((NV, NV))
    for k, c in enumerate(vals):
        if c != 0.0:
            out = out + c * O_MATS[k]
    return out


# =============================================================================
# R1: reduced twirled Shor SDP
# =============================================================================

def solve_twirled_shor(m, K, objective="max_overlap", verbose=False):
    """Solve the S_m x Aut x S_K reduced twirled-Shor SDP at (m, K).

    objective in {"feas", "max_overlap", "min_overlap", "max_kdiag_B"}.
    Returns dict with orbits, status, objective value, PSD residual checks.
    """
    import cvxpy as cp
    aA = cp.Variable(10, name="alphaA")
    bA = cp.Variable(10, name="betaA")
    aB = cp.Variable(10, name="alphaB")
    bB = cp.Variable(10, name="betaB")
    # X_A = sum (aA-bA) O, Y_A = sum bA O
    XA = sum((aA[k] - bA[k]) * cp.Constant(O_MATS[k]) for k in range(10))
    YA = sum(bA[k] * cp.Constant(O_MATS[k]) for k in range(10))
    UB = sum((aB[k] - bB[k]) * cp.Constant(O_MATS[k]) for k in range(10))
    VB = sum(bB[k] * cp.Constant(O_MATS[k]) for k in range(10))
    cons = [
        XA >> 0,
        XA + K * YA >> 0,
        (XA - UB) >> 0,
        (XA - UB) + K * (YA - VB) >> 0,
        (XA + (m - 1) * UB) >> 0,
        (XA + (m - 1) * UB) + K * (YA + (m - 1) * VB) >> 0,
    ]
    for k, o in enumerate(ORBITS):
        if o in CONF_ORBITS:
            cons.append(aB[k] == 0)
            cons.append(bB[k] == 0)
    # trace normalization: Tr(XA)+Tr(YA) = 1  (=> Tr(A)=K)
    tr = sum((aA[k]) * ORB_COUNTS[k] for k in range(10))
    cons.append(tr == 1.0)
    if objective == "feas":
        obj = cp.Minimize(0)
    elif objective == "max_overlap":
        # sum over all entries of B: orbit o contributes n_o * [K aB + K(K-1) bB]
        obj = cp.Maximize(sum(ORB_COUNTS[k] * (K * aB[k] + K * (K - 1) * bB[k])
                              for k in range(10)))
    elif objective == "min_overlap":
        obj = cp.Minimize(sum(ORB_COUNTS[k] * (K * aB[k] + K * (K - 1) * bB[k])
                              for k in range(10)))
    elif objective == "max_kdiag_B":
        obj = cp.Maximize(sum(ORB_COUNTS[k] * K * aB[k] for k in range(10)))
    elif objective == "min_kdiag_B":
        obj = cp.Minimize(sum(ORB_COUNTS[k] * K * aB[k] for k in range(10)))
    elif objective == "max_aA":
        obj = cp.Maximize(sum(aA))
    elif objective == "min_aA":
        obj = cp.Minimize(sum(aA))
    else:
        raise ValueError(objective)
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    try:
        val = prob.solve(solver=cp.CLARABEL, verbose=verbose)
        status = str(prob.status)
    except Exception as exc:  # solver failure recorded honestly
        return {"kind": "twirled_shor_reduced", "m": m, "K": K, "objective": objective,
                "status": "EXCEPTION:" + type(exc).__name__ + ":" + str(exc)[:200],
                "time_sec": time.time() - t0}
    out = {"kind": "twirled_shor_reduced", "m": m, "K": K, "objective": objective,
           "status": status, "value": None if val is None else float(val),
           "time_sec": time.time() - t0}
    if aA.value is not None and bA.value is not None and aB.value is not None and bB.value is not None:
        vals = dict(alphaA=np.asarray(aA.value).ravel().tolist(),
                    betaA=np.asarray(bA.value).ravel().tolist(),
                    alphaB=np.asarray(aB.value).ravel().tolist(),
                    betaB=np.asarray(bB.value).ravel().tolist())
        out.update(vals)
        rec = reconstruct_from_orbits(out, m, K)
        out["psd_check"] = rec["psd_check"]
        out["min_eig_full_Z"] = rec["min_eig_full_Z"]
        out["trace_Z"] = rec["trace_Z"]
    return out


def reconstruct_from_orbits(sol, m, K):
    """Build full X_A,Y_A,U_B,V_B, A,B (N x N) and Z (Nm x Nm) from orbit sol."""
    aA = np.asarray(sol["alphaA"]); bA = np.asarray(sol["betaA"])
    aB = np.asarray(sol["alphaB"]); bB = np.asarray(sol["betaB"])
    XA = _linear_combo(aA - bA); YA = _linear_combo(bA)
    UB = _linear_combo(aB - bB); VB = _linear_combo(bB)
    N = NV * K
    IK = np.eye(K); JK = np.ones((K, K))
    A = np.kron(XA, IK) + np.kron(YA, JK)
    B = np.kron(UB, IK) + np.kron(VB, JK)
    Z = np.zeros((m * N, m * N))
    for i in range(m):
        for j in range(m):
            Z[i * N:(i + 1) * N, j * N:(j + 1) * N] = A if i == j else B
    eZ = np.linalg.eigvalsh(0.5 * (Z + Z.T))
    blocks = {
        "XA": XA, "XA_KYA": XA + K * YA, "XA_UB": XA - UB,
        "XA_UB_KYAVB": (XA - UB) + K * (YA - VB),
        "XA_m1UB": XA + (m - 1) * UB,
        "XA_m1UB_K": (XA + (m - 1) * UB) + K * (YA + (m - 1) * VB),
        "A": A, "B": B,
    }
    psd = {k: float(np.linalg.eigvalsh(0.5 * (v + v.T))[0]) for k, v in blocks.items()}
    return {"X_A": XA, "Y_A": YA, "U_B": UB, "V_B": VB, "A": A, "B": B, "Z": Z,
            "eig_Z": eZ, "psd_check": psd,
            "min_eig_full_Z": float(eZ[0]), "trace_Z": float(np.trace(Z))}


def factor_blocks_from_solution(sol, m, K):
    """Return M1 = A+(m-1)B, M2 = A-B (N x N symmetric) and A,B."""
    rec = reconstruct_from_orbits(sol, m, K)
    A, B = rec["A"], rec["B"]
    M1 = A + (m - 1) * B
    M2 = A - B
    return {"A": A, "B": B, "M1": M1, "M2": M2, "rec": rec}


def _psd_sqrt(M):
    w, V = np.linalg.eigh(0.5 * (M + M.T))
    w = np.clip(w, 0.0, None)
    return V @ np.diag(np.sqrt(w)) @ V.T


def gaussian_round_from_solution(sol, m, K, r, seed, mode="gauss"):
    """Randomized rounding of the twirled-Shor solution to a frame init (Q,lam).

    Draws G in C^{m x N x r} iid CN(0,1);  W = Z^{1/2} G  (Z = row Gram of the
    SDP; Z = I_m (x) (A-B) + J_m (x) B); then projects each W_i to the
    frame-exact manifold to get (Q,lam).  Modes:
      "gauss": iid complex Gaussian G;
      "haar":  iid Gaussian columns orthogonalised per message;
      "top":   deterministic leading eigenmodes of M1, M2 mixed randomly.
    """
    m1 = factor_blocks_from_solution(sol, m, K)
    M1, M2 = m1["M1"], m1["M2"]
    N = NV * K
    rng = np.random.default_rng(seed)
    if mode == "top":
        w1, V1 = np.linalg.eigh(0.5 * (M1 + M1.T))
        w2, V2 = np.linalg.eigh(0.5 * (M2 + M2.T))
        o1 = np.argsort(w1)[::-1]
        o2 = np.argsort(w2)[::-1]
        L = min(max(r, 1), N)
        G1 = V1[:, o1[:L]] * np.sqrt(np.clip(w1[o1[:L]], 0.0, None))[None, :]
        G2 = V2[:, o2[:L]] * np.sqrt(np.clip(w2[o2[:L]], 0.0, None))[None, :]
        W = np.zeros((m, N, r), dtype=complex)
        for i in range(m):
            U = rng.normal(size=(L, r)) + 1j * rng.normal(size=(L, r))
            W[i] = G1 @ U / np.sqrt(L) + 0.5 * G2 @ U / np.sqrt(L)
    else:
        G = rng.normal(size=(m, N, r)) + 1j * rng.normal(size=(m, N, r))
        if mode == "haar":
            for i in range(m):
                U, sv, Vh = np.linalg.svd(G[i], full_matrices=False)
                G[i] = U @ Vh
        meanG = G.mean(axis=0)                    # (N, r)
        S1 = _psd_sqrt(M1)
        S2 = _psd_sqrt(M2)
        common = S1 @ meanG                        # (N, r)
        W = np.empty((m, N, r), dtype=complex)
        for i in range(m):
            W[i] = common + S2 @ (G[i] - meanG)
    return frame_project(W)


def frame_project(W):
    """Project arbitrary W (m,N,r) to the frame-exact manifold (Q, lam).

    Q_i = polar(W_i) (nearest Stiefel point); lam from the averaged frame
    operator Hbar = (1/m) sum_i Vh_i^H diag(s_i) Vh_i in the common eigenbasis.
    """
    m, N, r = W.shape
    Qs = np.zeros_like(W)
    Hbar = np.zeros((r, r), dtype=complex)
    for i in range(m):
        U, sv, Vh = np.linalg.svd(W[i], full_matrices=False)
        Qs[i] = U @ Vh
        Hbar += Vh.conj().T @ np.diag(sv) @ Vh
    Hbar /= m
    Hbar = 0.5 * (Hbar + Hbar.conj().T)
    w, R = np.linalg.eigh(Hbar)
    w = np.clip(w, 0.0, None)
    lam = np.sqrt(w)
    if lam.sum() <= 0:
        lam = np.ones(r) / np.sqrt(r)
    lam = lam / np.linalg.norm(lam)
    Qs = Qs @ R                                    # align columns to common R
    return Qs.reshape(m, NV, -1, r), lam


# =============================================================================
# R2: Hilbert-Schmidt Gram relaxation (normalized)
# =============================================================================

def solve_hs_gram(m, objective="feas"):
    """Aut x S_m reduced HS-Gram SDP with Tr(P)=1.  Returns dict."""
    import cvxpy as cp
    P = cp.Variable(10, name="P")
    Q = cp.Variable(10, name="Q")
    Pm = sum(P[k] * cp.Constant(O_MATS[k]) for k in range(10))
    Qm = sum(Q[k] * cp.Constant(O_MATS[k]) for k in range(10))
    cons = [Pm - Qm >> 0, Pm + (m - 1) * Qm >> 0]
    for k, o in enumerate(ORBITS):
        if o in CONF_ORBITS:
            cons.append(Q[k] == 0)
    cons += [P >= 0, Q >= 0]
    cons.append(((Pm - Qm) @ np.ones(NV)) == 0)
    trP = sum(P[k] * ORB_COUNTS[k] for k in range(10))
    cons.append(trP == 1.0)
    if objective == "feas":
        obj = cp.Minimize(0)
    elif objective == "minQsum":
        obj = cp.Minimize(cp.sum(Qm))
    elif objective == "maxQsum":
        obj = cp.Maximize(cp.sum(Qm))
    else:
        raise ValueError(objective)
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    try:
        val = prob.solve(solver=cp.CLARABEL)
        status = str(prob.status)
    except Exception as exc:
        return {"kind": "hs_gram", "m": m, "objective": objective,
                "status": "EXCEPTION:" + type(exc).__name__ + ":" + str(exc)[:200],
                "time_sec": time.time() - t0}
    out = {"kind": "hs_gram", "m": m, "objective": objective, "status": status,
           "value": None if val is None else float(val), "time_sec": time.time() - t0}
    if P.value is not None and Q.value is not None:
        out["P_orbits"] = [float(x) for x in np.asarray(P.value).ravel()]
        out["Q_orbits"] = [float(x) for x in np.asarray(Q.value).ravel()]
        Pmv = _linear_combo(out["P_orbits"]); Qmv = _linear_combo(out["Q_orbits"])
        out["min_eig_P_minus_Q"] = float(np.linalg.eigvalsh(Pmv - Qmv)[0])
        out["min_eig_P_plus_m1_Q"] = float(np.linalg.eigvalsh(Pmv + (m - 1) * Qmv)[0])
        out["min_eig_P"] = float(np.linalg.eigvalsh(Pmv)[0])
        out["min_entry_P"] = float(Pmv.min()); out["min_entry_Q"] = float(Qmv.min())
    return out


if __name__ == "__main__":
    # Non-solver sanity check of the orbit decomposition (always exits 0).
    print("orbits", ORBITS)
    print("confusable", sorted(CONF_ORBITS))
    print("orbit counts", ORB_COUNTS)
    print("O_0 is identity:", bool(np.array_equal(O_MATS[0], np.eye(NV))))
    print("sum O_o = all-ones:", bool(np.allclose(sum(O_MATS), np.ones((NV, NV)))))
    print("All SDP solves use cvxpy+CLARABEL; see solve_twirled_shor / solve_hs_gram.")
