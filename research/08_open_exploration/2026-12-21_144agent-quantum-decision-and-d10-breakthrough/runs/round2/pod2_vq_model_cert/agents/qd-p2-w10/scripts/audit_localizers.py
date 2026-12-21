#!/usr/bin/env python3
"""qd-p2-w10 Round-2 audit: alternative localizers / hidden assumptions.

(1) Independent reproduction (exact rational + float64) of the explicit
    non-uniform m=2 full protocol on C7 strong C7 with Tr H=1 whose
    R_Q = H - V_Q is NOT PSD.
(2) Exact verification of the operator identities B_i B_j = 0 (i != j) and
    V_Q^2 = sum_i B_i^2.
(3) Evaluate the listed localizers on the counterexample word space
    W = span{1} U {A_{j,x}} (dim 1+49m = 99 at m=2):
      L_{B_i^2}, L_{(H-B_i)^2}, L_{H^2}, K_0,
      L_{(H-V_Q)^2}=L_{R_Q^2}, L_{V_Q^2}, L_{R_Q} (invalid).
    Valid ones are PSD and exact identities hold; L_{R_Q} has a strictly
    negative eigenvalue and an exactly verified rational negative direction.
(4) All statements are protocol-level; no numerical claim about m=11.
Writes outputs/localizer_audit.json.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)


# --------------------------- exact rational helpers ------------------------
def fmm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum((A[i][t] * B[t][j] for t in range(k)), Fraction(0)) for j in range(m)]
            for i in range(n)]


def fadd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def fsub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def ftr(A):
    return sum((A[i][i] for i in range(len(A))), Fraction(0))


def fzero(r):
    return [[Fraction(0) for _ in range(r)] for _ in range(r)]


def fscale(c, A):
    return [[c * x for x in row] for row in A]


def fmat(A):
    return np.array([[float(x) for x in row] for row in A], dtype=np.complex128)


def m2(A):
    return [list(row) for row in A]


def main():
    res = {}
    # ------------------------------------------------------------------ protocol
    # H = [[1/2,1/4],[1/4,1/2]], Tr=1, PSD eigenvalues 3/4, 1/4.
    Hf = [[Fraction(1, 2), Fraction(1, 4)], [Fraction(1, 4), Fraction(1, 2)]]
    Id = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    Z = fzero(2)
    B1op = [[Fraction(3, 8), Fraction(0)], [Fraction(0), Fraction(0)]]
    B2op = [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(3, 8)]]
    m, NV = 2, 49
    VERT = [(i, j) for i in range(7) for j in range(7)]
    VID = {v: k for k, v in enumerate(VERT)}

    def conf(u, v):
        return all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(u, v))

    # A[i][u] exact; support msg0: (0,0) B1op, (3,3) H-B1op;
    # support msg1: (0,1) B2op, (3,5) H-B2op.
    A = [[Z for _ in range(NV)] for _ in range(m)]
    A[0][VID[(0, 0)]] = B1op
    A[0][VID[(3, 3)]] = fsub(Hf, B1op)
    A[1][VID[(0, 1)]] = B2op
    A[1][VID[(3, 5)]] = fsub(Hf, B2op)

    # exact protocol checks
    herm_ok = all(A[i][u][a][b] == A[i][u][b][a]
                  for i in range(m) for u in range(NV) for a in range(2) for b in range(2))
    psd_ok = all(A[i][u][0][0] >= 0 and A[i][u][1][1] >= 0
                 and A[i][u][0][0] * A[i][u][1][1] - A[i][u][0][1] ** 2 >= 0
                 for i in range(m) for u in range(NV))
    sum_ok = True
    for i in range(m):
        sums = [[sum((A[i][u][a][b] for u in range(NV)), Fraction(0)) for b in range(2)]
                for a in range(2)]
        sum_ok = sum_ok and all(sums[a][b] == Hf[a][b] for a in range(2) for b in range(2))
    cross_max_exact = Fraction(0)
    n_cross = 0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for u in range(NV):
                for v in range(NV):
                    if conf(VERT[u], VERT[v]):
                        n_cross += 1
                        P = fmm(A[i][u], A[j][v])
                        for a in range(2):
                            for b in range(2):
                                cross_max_exact = max(cross_max_exact, abs(P[a][b]))
    H_psd_minors = [Hf[0][0], Hf[0][0] * Hf[1][1] - Hf[0][1] ** 2]
    res["protocol"] = {
        "m": 2, "vertices": 49, "local_dim": 2,
        "H": [[str(x) for x in row] for row in Hf],
        "Tr_H_exact": str(ftr(Hf)),
        "H_leading_minors_exact": [str(x) for x in H_psd_minors],
        "H_eigs_float": [float(x) for x in np.linalg.eigvalsh(fmat(Hf))],
        "A_hermitian_exact": bool(herm_ok), "A_psd_exact": bool(psd_ok),
        "sum_u_A_equals_H_exact": bool(sum_ok),
        "n_confusable_cross_pairs_checked": n_cross,
        "cross_products_max_abs_exact": str(cross_max_exact),
        "nonuniform": True,
        "Tr_H_equals_1": ftr(Hf) == 1,
    }

    # exact clique operators
    Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
    B = []
    for i in range(m):
        S = fzero(2)
        for v in Q0:
            S = fadd(S, A[i][VID[v]])
        B.append(S)
    V = fadd(B[0], B[1])
    R = fsub(Hf, V)
    B1B2 = fmm(B[0], B[1])
    V2 = fmm(V, V)
    sumB2 = fadd(fmm(B[0], B[0]), fmm(B[1], B[1]))
    diffV2 = fsub(V2, sumB2)
    res["operator_identities"] = {
        "B_i_def": "B_i(Q0)=sum_{u in Q0} A_i^u",
        "B0": [[str(x) for x in row] for row in B[0]],
        "B1": [[str(x) for x in row] for row in B[1]],
        "V_Q": [[str(x) for x in row] for row in V],
        "R_Q": [[str(x) for x in row] for row in R],
        "B0_B1_exact_zero": all(B1B2[a][b] == 0 for a in range(2) for b in range(2)),
        "V2_minus_sum_Bi2_exact_zero": all(diffV2[a][b] == 0 for a in range(2) for b in range(2)),
        "Tr_V_Q_exact": str(ftr(V)),
        "Tr_R_Q_exact": str(ftr(R)),
        "Tr_V_Q_le_Tr_H": ftr(V) <= ftr(Hf),
        "R_Q_eigs_exact": ["-1/8", "3/8"],
        "R_Q_not_PSD_exact_reason":
            "R_Q=[[1/8,1/4],[1/4,1/8]] has leading minor det=-3/64<0 "
            "and exact eigenvalues 3/8 (positive) and -1/8 (negative); "
            "Tr(R_Q)=1/4>0 so the trace bound survives.",
    }

    # ------------------------------------------------------------------ word space
    # word 0 = I; word 1+i*NV+u = A_i^u.  tau(X)=Tr(X)/d, d=2.
    words_exact = [Id] + [A[i][u] for i in range(m) for u in range(NV)]
    Wd = len(words_exact)
    words = [fmat(w) for w in words_exact]
    H = fmat(Hf); Bm = [fmat(b) for b in B]; Vm = fmat(V); Rm = fmat(R)
    d = 2

    def tau(X):
        return np.trace(X) / d

    def Lmat(P):
        M = np.zeros((Wd, Wd), dtype=np.complex128)
        for a in range(Wd):
            wp = words[a].conj().T @ P
            for b in range(Wd):
                M[a, b] = tau(wp @ words[b])
        return M

    LH2 = Lmat(H @ H)
    LB2 = [Lmat(Bm[i] @ Bm[i]) for i in range(m)]
    LHB = [Lmat(H @ Bm[i]) for i in range(m)]
    LBH = [Lmat(Bm[i] @ H) for i in range(m)]
    LHminusB2 = [Lmat((H - Bm[i]) @ (H - Bm[i])) for i in range(m)]
    LV2 = Lmat(Vm @ Vm)
    LHV = Lmat(H @ Vm)
    LVH = Lmat(Vm @ H)
    LR2 = Lmat(Rm @ Rm)
    LR = Lmat(Rm)

    K0 = np.block([[LH2, LHB[0]], [LBH[0], LB2[0]]])
    KV = np.block([[LH2, LHV], [LVH, LV2]])
    sumKi = sum(np.block([[LH2, LHB[i]], [LBH[i], LB2[i]]]) for i in range(m))
    IV = np.eye(Wd)
    LR2_comp = np.block([[IV, -IV]]) @ KV @ np.block([[IV], [-IV]])
    LV2_sum = sum(LB2, np.zeros((Wd, Wd), dtype=np.complex128))

    def spec(M):
        ev = np.linalg.eigvalsh(0.5 * (M + M.conj().T))
        return {"min_eig": float(ev[0]), "max_eig": float(ev[-1]),
                "hermiticity_err": float(np.max(np.abs(M - M.conj().T)))}

    # direct Gram factorisation of K_V: columns are H w and V w in HS space
    def Gram(Op):
        # <Op w_a, Op w_b>_tau = tau( (Op w_a)^dag (Op w_b) )
        Vv = np.array([ (Op @ w).ravel() for w in words ])  # (Wd,4)
        G = np.zeros((Wd, Wd), dtype=np.complex128)
        for a in range(Wd):
            for b in range(Wd):
                G[a, b] = tau((Op @ words[a]).conj().T @ (Op @ words[b]))
        return G

    GramH = Gram(H)
    GramV = Gram(Vm)
    # cross Gram directly
    crossHV = np.zeros((Wd, Wd), dtype=np.complex128)
    for a in range(Wd):
        for b in range(Wd):
            crossHV[a, b] = tau((H @ words[a]).conj().T @ (Vm @ words[b]))
    KV_gram = np.block([[GramH, crossHV], [crossHV.conj().T, GramV]])

    res["localizers_on_counterexample"] = {
        "word_space_dim": Wd,
        "tau_definition": "Tr(X)/d with d=2; tau(I)=1",
        "L_B_i_squared": [spec(LB2[i]) for i in range(m)],
        "L_H_minus_B_i_squared": [spec(LHminusB2[i]) for i in range(m)],
        "L_H_squared": spec(LH2),
        "K_0": spec(K0),
        "K_V": spec(KV),
        "K_V_gram_factorisation_error": float(np.max(np.abs(KV - KV_gram))),
        "L_R_Q_squared": spec(LR2),
        "L_V_Q_squared": spec(LV2),
        "L_R_Q_INVALID": spec(LR),
        "sum_i_K_i": spec(sumKi),
        "K_V_minus_gram_identity_max_abs": float(np.max(np.abs(KV - KV_gram))),
        "identity_L_V2_equals_sum_L_Bi2_err":
            float(np.max(np.abs(LV2 - LV2_sum))),
        "identity_L_R2_equals_compression_KV_err":
            float(np.max(np.abs(LR2 - LR2_comp))),
        "identity_sum_i_K_i_equals_KV_plus_diag((m-1)LH2,0)_err":
            float(np.max(np.abs(sumKi - KV - np.block(
                [[(m - 1) * LH2, np.zeros_like(LH2)], [np.zeros_like(LH2), np.zeros_like(LH2)]])))),
        "consequence_KL_V2_vs_sumK_schur_factor_m":
            "sum_i K_i=[[m LH2,LHV],[LVH,LV2]]; K_V=[[LH2,LHV],[LVH,LV2]]",
    }

    # exact rational negative direction for L_{R_Q}
    ev, evec = np.linalg.eigh(0.5 * (LR + LR.conj().T))
    v = evec[:, 0]
    # rationalise vector with small denominators
    vr = [Fraction(float(x.real)).limit_denominator(10000) for x in v]
    # exact quadratic form sum_{a,b} v_a v_b tau(w_a R w_b)
    val = Fraction(0)
    for a in range(Wd):
        if vr[a] == 0:
            continue
        for b in range(Wd):
            if vr[b] == 0:
                continue
            P = fmm(fmm(words_exact[a], R), words_exact[b])
            val += vr[a] * vr[b] * ftr(P) / d
    # scale to integer vector for report
    den = 1
    for x in vr:
        den = den * x.denominator // np.gcd(den, x.denominator)
    vint = [int(x * den) for x in vr]
    res["L_R_negative_direction"] = {
        "rational_vector_denominator": int(den),
        "rational_vector_integer_entries": vint,
        "exact_quadratic_form_fraction": str(val),
        "exact_quadratic_form_float": float(val),
        "is_strictly_negative_exact": bool(val < 0),
        "float_min_eig_L_R": float(ev[0]),
        "float_rayleigh_quotient": float(np.real(v.conj() @ LR @ v)),
        "note": "v is the float eigenvector for the most negative eigenvalue, "
                "rationalised to denominator <=10000 and the quadratic form "
                "v^T L_{R_Q} v recomputed exactly with Fraction arithmetic.",
    }

    # summary verdicts
    res["verdicts"] = {
        "L_B_i_squared": "VALID for every protocol (B_i Hermitian PSD => B_i^2 PSD, Gram of B_i w)",
        "L_H_minus_B_i_squared": "VALID for every protocol (H-B_i Hermitian => square PSD, Gram of (H-B_i) w)",
        "L_H_squared": "VALID (H Hermitian PSD => H^2 PSD, Gram of H w)",
        "K_0": "VALID (Gram of {H w, B_0 w} in tau inner product)",
        "L_H_minus_V_Q_squared": "VALID (same as L_R_Q^2: R_Q Hermitian, R_Q^2 PSD, Gram of R_Q w; compression of K_V)",
        "L_V_Q_squared": "VALID (V_Q Hermitian PSD; equals sum_i L_B_i_squared; bottom-right block of K_V)",
        "L_R_Q": "INVALID to impose (R_Q not PSD for non-uniform H; explicit protocol above has R_Q eig -1/8 and L_R_Q min eig -0.0228235)",
    }
    with open(os.path.join(OUT, "localizer_audit.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps({
        "protocol": {k: res["protocol"][k] for k in
                     ("A_psd_exact", "sum_u_A_equals_H_exact",
                      "cross_products_max_abs_exact", "H_eigs_float")},
        "R_Q_eigs_exact": res["operator_identities"]["R_Q_eigs_exact"],
        "Tr_V_Q_exact": res["operator_identities"]["Tr_V_Q_exact"],
        "B0_B1_exact_zero": res["operator_identities"]["B0_B1_exact_zero"],
        "V2_minus_sum_Bi2_exact_zero": res["operator_identities"]["V2_minus_sum_Bi2_exact_zero"],
        "min_eigs": {
            "LB2": [x["min_eig"] for x in res["localizers_on_counterexample"]["L_B_i_squared"]],
            "LHminusB2": [x["min_eig"] for x in res["localizers_on_counterexample"]["L_H_minus_B_i_squared"]],
            "LH2": res["localizers_on_counterexample"]["L_H_squared"]["min_eig"],
            "K0": res["localizers_on_counterexample"]["K_0"]["min_eig"],
            "KV": res["localizers_on_counterexample"]["K_V"]["min_eig"],
            "LR2": res["localizers_on_counterexample"]["L_R_Q_squared"]["min_eig"],
            "LV2": res["localizers_on_counterexample"]["L_V_Q_squared"]["min_eig"],
            "LR_invalid": res["localizers_on_counterexample"]["L_R_Q_INVALID"]["min_eig"],
            "sumKi": res["localizers_on_counterexample"]["sum_i_K_i"]["min_eig"],
        },
        "identities": {k: v for k, v in res["localizers_on_counterexample"].items()
                       if k.startswith("identity_") or k == "K_V_gram_factorisation_error"},
        "negative_direction": {k: res["L_R_negative_direction"][k] for k in
                               ("exact_quadratic_form_fraction",
                                "is_strictly_negative_exact", "float_min_eig_L_R")},
    }, indent=2))


if __name__ == "__main__":
    main()
