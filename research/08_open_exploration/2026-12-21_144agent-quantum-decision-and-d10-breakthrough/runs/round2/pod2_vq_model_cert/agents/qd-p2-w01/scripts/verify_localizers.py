#!/usr/bin/env python3
"""Exact-protocol numerical validation of the V_Q Gram localizer K_V and the
companion strengthened localizers K_0, L_{(H-V_Q)^2}, L_{B_i^2}, L_{H^2},
L_{V_Q^2} on C7 (strong) C7.

Protocols (all explicit exact rational matrices, real symmetric):
  1. m=2, r=2, prior non-uniform counterexample protocol (V_Q scalar):
     H=[[1/2,1/4],[1/4,1/2]], B_0=diag(3/8,0), B_1=diag(0,3/8), complements
     at non-confusable sites (3,3),(3,5). R_Q = H-V_Q is indefinite.
  2. m=2, r=2, non-commuting H and V_Q:
     H=[[1/2,1/5],[1/5,1/2]], B_0=diag(2/5,0), B_1=diag(0,7/20) both at
     clique site (0,0); complements at (3,3),(3,5). R_Q indefinite.
  3. m=3, r=3, all three B_i nonzero, H and V_Q non-commuting:
     H diag 1/3, offdiag 1/50; B_i=diag(s_i) at (0,0), s=(1/4,1/5,1/6);
     complements at (3,3),(3,5),(5,3).
  4. m=10, r=1 classical control: 10 mutually non-confusable vertices,
     H=[1], A_i at its vertex = [1].

For each protocol:
  * exact Fraction checks of all protocol axioms and operator identities
    H PSD, A_i^u PSD, sum_u A_i^u=H, confusable cross products zero,
    B_i B_j=0, V_Q^2=sum_i B_i^2, Hermitian, exact PSD of R_Q or not;
  * numerical construction of localizer matrices
    L_P[w,w'] = tau(w^dag P w') = Tr(w^dag P w')/r, words w in {1} U {A_{j,x}},
    for P in {H^2, B_i^2, H B_i, B_i H, H V_Q, V_Q H, V_Q^2, (H-V_Q)^2,
    R_Q (invalid, diagnostic only)};
  * eigenvalues of K_0, all K_i, K_V, L_{(H-V_Q)^2}, L_{B_i^2}, L_{H^2};
  * explicit Gram-matrix comparison K_V == G^*G with rows vec(H w), vec(V_Q w)
    / sqrt(r), and similarly K_i, L_{B_i^2}, L_{R_Q^2};
  * L_{V_Q^2} == sum_i L_{B_i^2} check.

Writes outputs/localizer_protocol_checks.json.
"""
from __future__ import annotations

import itertools
import json
import os
from fractions import Fraction as F
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

N = 7
NV = 49
VERT = [(a, b) for a in range(N) for b in range(N)]
VIDX = {v: i for i, v in enumerate(VERT)}
Q0_IDX = [VIDX[(0, 0)], VIDX[(0, 1)], VIDX[(1, 0)], VIDX[(1, 1)]]
assert Q0_IDX == [0, 1, 7, 8]


def confusable(u: int, v: int) -> bool:
    a, b = VERT[u]
    c, d = VERT[v]
    return min((a - c) % 7, (c - a) % 7) <= 1 and min((b - d) % 7, (d - b) % 7) <= 1


CONF = np.array([[confusable(u, v) for v in range(NV)] for u in range(NV)], dtype=bool)
assert int(CONF.sum()) == 441


# ------------------------- exact Fraction helpers -------------------------
Z = F(0)
O = F(1)


def fzero(r):
    return [[Z for _ in range(r)] for _ in range(r)]


def fadd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A))] for i in range(len(A))]


def fsub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A))] for i in range(len(A))]


def fmul(A, B):
    n = len(A)
    return [[sum((A[i][k] * B[k][j] for k in range(n)), Z) for j in range(n)] for i in range(n)]


def feq(A, B):
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A)))


def fiszero(A):
    return all(A[i][j] == 0 for i in range(len(A)) for j in range(len(A)))


def fherm(A):
    n = len(A)
    return all(A[i][j] == A[j][i] for i in range(n) for j in range(n))


def fdet(A):
    n = len(A)
    if n == 0:
        return O
    if n == 1:
        return A[0][0]
    if n == 2:
        return A[0][0] * A[1][1] - A[0][1] * A[1][0]
    if n == 3:
        a, b, c = A
        return (a[0] * (b[1] * c[2] - b[2] * c[1])
                - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
    raise ValueError("fdet only implemented up to 3x3")


def fpsd(A):
    """Exact PSD test for a real symmetric Fraction matrix (n<=3): all
    principal minors >= 0."""
    if not fherm(A):
        return False
    n = len(A)
    for k in range(1, n + 1):
        for sub in itertools.combinations(range(n), k):
            M = [[A[i][j] for j in sub] for i in sub]
            if fdet(M) < 0:
                return False
    return True


def to_np(A):
    return np.array([[float(A[i][j]) for j in range(len(A))] for i in range(len(A))], dtype=np.complex128)


def diag(vals):
    r = len(vals)
    M = fzero(r)
    for i, v in enumerate(vals):
        M[i][i] = v
    return M


# ------------------------------ protocols --------------------------------
def build_protocols():
    protos = []

    # A: prior non-uniform counterexample scaled to Tr H = 1
    r = 2
    H = [[F(1, 2), F(1, 4)], [F(1, 4), F(1, 2)]]
    B0 = [[F(3, 8), Z], [Z, Z]]
    B1 = [[Z, Z], [Z, F(3, 8)]]
    assign = {
        (0, VIDX[(0, 0)]): B0,
        (0, VIDX[(3, 3)]): fsub(H, B0),
        (1, VIDX[(0, 1)]): B1,
        (1, VIDX[(3, 5)]): fsub(H, B1),
    }
    protos.append(("A_m2_r2_prior_counterexample", 2, r, H, assign))

    # B: m=2, r=2, non-commuting H and V_Q
    H = [[F(1, 2), F(1, 5)], [F(1, 5), F(1, 2)]]
    B0 = [[F(2, 5), Z], [Z, Z]]
    B1 = [[Z, Z], [Z, F(7, 20)]]
    assign = {
        (0, VIDX[(0, 0)]): B0,
        (0, VIDX[(3, 3)]): fsub(H, B0),
        (1, VIDX[(0, 0)]): B1,
        (1, VIDX[(3, 5)]): fsub(H, B1),
    }
    protos.append(("B_m2_r2_noncommuting", 2, r, H, assign))

    # C: m=3, r=3, all B_i nonzero, non-commuting H and V_Q
    r = 3
    c = F(1, 50)
    H = [[F(1, 3) if i == j else c for j in range(3)] for i in range(3)]
    s = [F(1, 4), F(1, 5), F(1, 6)]
    assign = {}
    p_sites = [(3, 3), (3, 5), (5, 3)]
    for i in range(3):
        Bi = fzero(3)
        Bi[i][i] = s[i]
        assign[(i, VIDX[(0, 0)])] = Bi
        assign[(i, VIDX[p_sites[i]])] = fsub(H, Bi)
    protos.append(("C_m3_r3_noncommuting_all_Bi", 3, r, H, assign))

    # D: m=10, r=1 classical control, 10 mutually non-confusable sites
    sites = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
    assert all(not confusable(VIDX[a], VIDX[b])
               for i, a in enumerate(sites) for b in sites[i + 1:])
    H = [[O]]
    assign = {(i, VIDX[site]): [[O]] for i, site in enumerate(sites)}
    protos.append(("D_m10_r1_classical_control", 10, 1, H, assign))
    return protos


def dense_A(m, r, assign):
    A = [[fzero(r) for _ in range(NV)] for _ in range(m)]
    for (i, u), M in assign.items():
        A[i][u] = M
    return A


def exact_protocol_checks(m, r, H, A):
    out = {}
    out["H_hermitian"] = bool(fherm(H))
    out["H_psd"] = bool(fpsd(H))
    out["H_trace_eq_1"] = bool(sum((H[i][i] for i in range(r)), Z) == O)
    allA_h = True
    allA_psd = True
    for i in range(m):
        for u in range(NV):
            allA_h = allA_h and fherm(A[i][u])
            allA_psd = allA_psd and fpsd(A[i][u])
    out["all_A_hermitian"] = bool(allA_h)
    out["all_A_psd"] = bool(allA_psd)
    sum_ok = True
    for i in range(m):
        s = fzero(r)
        for u in range(NV):
            s = fadd(s, A[i][u])
        sum_ok = sum_ok and feq(s, H)
    out["sum_u_A_eq_H"] = bool(sum_ok)
    cross_ok = True
    n_cross_checked = 0
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(NV):
                for v in range(NV):
                    if CONF[u, v]:
                        n_cross_checked += 1
                        if not fiszero(fmul(A[i][u], A[j][v])):
                            cross_ok = False
    out["cross_products_zero"] = bool(cross_ok)
    out["n_cross_pairs_checked"] = int(n_cross_checked)
    # clique operators B_i = sum_{u in Q0} A_i^u, V_Q = sum_i B_i
    B = []
    for i in range(m):
        Bi = fzero(r)
        for u in Q0_IDX:
            Bi = fadd(Bi, A[i][u])
        B.append(Bi)
    out["B_i_hermitian_psd"] = bool(all(fherm(Bi) and fpsd(Bi) for Bi in B))
    bij_zero = True
    for i in range(m):
        for j in range(i + 1, m):
            if not fiszero(fmul(B[i], B[j])):
                bij_zero = False
    out["BiBj_zero_i_neq_j"] = bool(bij_zero)
    VQ = fzero(r)
    for Bi in B:
        VQ = fadd(VQ, Bi)
    out["VQ_hermitian_psd"] = bool(fherm(VQ) and fpsd(VQ))
    VQ2 = fmul(VQ, VQ)
    sumB2 = fzero(r)
    for Bi in B:
        sumB2 = fadd(sumB2, fmul(Bi, Bi))
    out["VQ2_eq_sum_Bi2"] = bool(feq(VQ2, sumB2))
    RQ = fsub(H, VQ)
    out["R_Q_hermitian"] = bool(fherm(RQ))
    out["R_Q_psd"] = bool(fpsd(RQ))
    # H V_Q - V_Q H
    comm = fsub(fmul(H, VQ), fmul(VQ, H))
    out["H_VQ_commutator_nonzero"] = bool(not fiszero(comm))
    out["H_VQ_commutator_max_abs"] = float(max(abs(float(comm[i][j])) for i in range(r) for j in range(r)))
    return out, B, VQ, RQ


def loc_matrix(W, P, r):
    """L_P[a,b] = Tr(W_a P W_b)/r for Hermitian words W_a (all our words are
    Hermitian: I and PSD effects)."""
    if r == 1:
        w = W[:, 0, 0]
        return np.outer(w, w) * P[0, 0]
    return np.einsum("aij,jk,bki->ab", W, P, W, optimize=True) / r


def gram_matrix(ops, Wlist, r):
    rows = []
    for op in ops:
        for w in Wlist:
            rows.append((op @ w).reshape(-1) / np.sqrt(r))
    G = np.array(rows, dtype=np.complex128)
    return G @ G.conj().T


def eig_min(M):
    H = 0.5 * (M + M.conj().T)
    return float(np.min(np.linalg.eigvalsh(H)))


def herm_err(M):
    return float(np.max(np.abs(M - M.conj().T)))


def block2(L11, L12, L21, L22):
    return np.block([[L11, L12], [L21, L22]])


def numeric_protocol(name, m, r, H_f, A_f):
    H = to_np(H_f)
    A = np.array([[to_np(A_f[i][u]) for u in range(NV)] for i in range(m)], dtype=np.complex128)
    I = np.eye(r, dtype=np.complex128)
    Wlist = [I] + [A[j][u] for j in range(m) for u in range(NV)]
    W = np.array(Wlist, dtype=np.complex128)
    # reconstruct B_i, V_Q, R_Q numerically
    B = [A[i][Q0_IDX].sum(axis=0) for i in range(m)]
    VQ = sum(B)
    RQ = H - VQ
    H2 = H @ H
    VQ2 = VQ @ VQ
    RQ2 = RQ @ RQ
    L = {}

    def getL(P, key):
        L[key] = loc_matrix(W, P, r)
        return L[key]

    L_H2 = getL(H2, "H2")
    L_VQ2 = getL(VQ2, "VQ2")
    L_RQ2 = getL(RQ2, "RQ2")
    L_RQ = getL(RQ, "RQ_invalid")
    L_HVQ = getL(H @ VQ, "HVQ")
    L_VQH = getL(VQ @ H, "VQH")
    L_Bi2 = []
    L_Bi2_gram_diff = []
    K_all = []
    gram0 = None
    K0_lhbi = None
    K0_lbih = None
    for i in range(m):
        Bi = B[i]
        Bi2 = Bi @ Bi
        li = getL(Bi2, f"Bi2_{i}")
        lhbi = getL(H @ Bi, f"HBi_{i}")
        lbih = getL(Bi @ H, f"BiH_{i}")
        L_Bi2.append(li)
        Ki = block2(L_H2, lhbi, lbih, li)
        gram = gram_matrix([H, Bi], Wlist, r)
        if i == 0:
            K0_lhbi, K0_lbih = lhbi, lbih
            gram0 = gram
        L_Bi2_gram_diff.append(float(np.max(np.abs(li - gram_matrix([B[i]], Wlist, r)))))
        K_all.append({
            "i": i,
            "min_eig": eig_min(Ki),
            "hermiticity_err": herm_err(Ki),
            "psd": bool(eig_min(Ki) >= -1e-9),
            "gram_max_abs_diff": float(np.max(np.abs(Ki - gram))),
            "gram_min_eig": eig_min(gram),
        })
    K_V = block2(L_H2, L_HVQ, L_VQH, L_VQ2)
    gram_V = gram_matrix([H, VQ], Wlist, r)
    K0 = block2(L_H2, K0_lhbi, K0_lbih, L_Bi2[0])

    # L_{B_i^2} Gram checks: Gram of {B_i w}
    gram_RQ2 = gram_matrix([RQ], Wlist, r)

    out = {
        "name": name,
        "m": m,
        "r": r,
        "word_dim": int(W.shape[0]),
        "H_min_eig": eig_min(H),
        "H_hermiticity_err": herm_err(H),
        "V_Q_min_eig": eig_min(VQ),
        "V_Q_hermiticity_err": herm_err(VQ),
        "R_Q_min_eig": eig_min(RQ),
        "R_Q_psd_numeric": bool(eig_min(RQ) >= -1e-9),
        "H_VQ_commutator_fro": float(np.linalg.norm(H @ VQ - VQ @ H)),
        "V_Q_squared_identity_numeric_max_abs": float(np.max(np.abs(VQ2 - sum(B[i] @ B[i] for i in range(m))))),
        "L_H2": {"min_eig": eig_min(L_H2), "hermiticity_err": herm_err(L_H2), "psd": bool(eig_min(L_H2) >= -1e-9)},
        "L_RQ2": {
            "min_eig": eig_min(L_RQ2),
            "hermiticity_err": herm_err(L_RQ2),
            "psd": bool(eig_min(L_RQ2) >= -1e-9),
            "gram_max_abs_diff": float(np.max(np.abs(L_RQ2 - gram_RQ2))),
            "gram_min_eig": eig_min(gram_RQ2),
        },
        "L_RQ_invalid_diagnostic_not_used": {
            "min_eig": eig_min(L_RQ),
            "hermiticity_err": herm_err(L_RQ),
            "psd": bool(eig_min(L_RQ) >= -1e-9),
        },
        "K_0": {
            "min_eig": eig_min(K0),
            "hermiticity_err": herm_err(K0),
            "psd": bool(eig_min(K0) >= -1e-9),
            "gram_max_abs_diff": float(np.max(np.abs(K0 - gram0))),
            "gram_min_eig": eig_min(gram0),
        },
        "K_all": K_all,
        "K_V": {
            "min_eig": eig_min(K_V),
            "hermiticity_err": herm_err(K_V),
            "psd": bool(eig_min(K_V) >= -1e-9),
            "gram_max_abs_diff": float(np.max(np.abs(K_V - gram_V))),
            "gram_min_eig": eig_min(gram_V),
            "blocks": {
                "L_HVQ_minus_L_VQH_adjoint_max_abs": float(np.max(np.abs(L_HVQ - L_VQH.conj().T))),
                "L_VQ2_minus_sum_LBi2_max_abs": float(np.max(np.abs(L_VQ2 - sum(L_Bi2)))),
            },
        },
        "L_Bi2": [
            {
                "i": i,
                "min_eig": eig_min(L_Bi2[i]),
                "hermiticity_err": herm_err(L_Bi2[i]),
                "psd": bool(eig_min(L_Bi2[i]) >= -1e-9),
                "gram_max_abs_diff": L_Bi2_gram_diff[i],
            }
            for i in range(m)
        ],
        "L_VQ2_minus_sum_LBi2_max_abs": float(np.max(np.abs(L_VQ2 - sum(L_Bi2)))),
        "L_HVQ_minus_L_VQH_adjoint_max_abs": float(np.max(np.abs(L_HVQ - L_VQH.conj().T))),
    }
    req = [out["L_H2"]["psd"], out["L_RQ2"]["psd"], out["K_0"]["psd"], out["K_V"]["psd"]]
    req += [x["psd"] for x in K_all] + [x["psd"] for x in out["L_Bi2"]]
    req += [out["L_H2"]["hermiticity_err"] < 1e-12, out["K_V"]["hermiticity_err"] < 1e-12,
            out["K_0"]["hermiticity_err"] < 1e-12, out["L_RQ2"]["hermiticity_err"] < 1e-12]
    out["all_required_localizers_psd"] = bool(all(req))
    return out


def main():
    report = {
        "agent": "qd-p2-w01",
        "pod": "pod2_vq_model_cert",
        "assignment": "First-principles validity proof + exact-protocol numerical validation of V_Q Gram localizer K_V",
        "note": (
            "Exact rational protocols verified with Fraction arithmetic for all protocol axioms/identities; "
            "localizer matrices computed with float64 and PSD checked by eigvalsh (tol -1e-9) and by explicit "
            "Gram factorization G^*G. L_{R_Q} is computed only as a diagnostic and is NOT imposed."
        ),
        "tolerance_psd": 1e-9,
        "protocols": {},
        "all_protocols_valid": True,
    }
    for name, m, r, H_f, assign in build_protocols():
        A_f = dense_A(m, r, assign)
        exact, B, VQ, RQ = exact_protocol_checks(m, r, H_f, A_f)
        num = numeric_protocol(name, m, r, H_f, A_f)
        rec = {"m": m, "r": r, "exact_checks": exact, "numeric": num}
        report["protocols"][name] = rec
        ok_exact = all(v for k, v in exact.items() if isinstance(v, bool) and k != "R_Q_psd")
        # exact axioms must hold; R_Q_psd is reported (false in non-uniform controls) and intentionally not required
        axiomatic = ["H_hermitian", "H_psd", "H_trace_eq_1", "all_A_hermitian", "all_A_psd",
                     "sum_u_A_eq_H", "cross_products_zero", "B_i_hermitian_psd",
                     "BiBj_zero_i_neq_j", "VQ_hermitian_psd", "VQ2_eq_sum_Bi2", "R_Q_hermitian"]
        ok_axioms = all(exact[k] for k in axiomatic)
        report["all_protocols_valid"] = report["all_protocols_valid"] and ok_axioms and num["all_required_localizers_psd"]
        print("%s m=%d r=%d axioms=%s R_Q_psd=%s R_Q_mineig=%.3e commutator=%.3e K_V_mineig=%.3e K_V_gramdiff=%.2e K0_mineig=%.3e L_RQ2_mineig=%.3e L_RQ_invalid_mineig=%.3e allPSD=%s"
              % (name, m, r, ok_axioms, exact["R_Q_psd"], num["R_Q_min_eig"],
                 num["H_VQ_commutator_fro"], num["K_V"]["min_eig"], num["K_V"]["gram_max_abs_diff"],
                 num["K_0"]["min_eig"], num["L_RQ2"]["min_eig"],
                 num["L_RQ_invalid_diagnostic_not_used"]["min_eig"], num["all_required_localizers_psd"]),
              flush=True)
    out = OUT / "localizer_protocol_checks.json"
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, allow_nan=False)
    print("all_protocols_valid =", report["all_protocols_valid"], flush=True)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main()
