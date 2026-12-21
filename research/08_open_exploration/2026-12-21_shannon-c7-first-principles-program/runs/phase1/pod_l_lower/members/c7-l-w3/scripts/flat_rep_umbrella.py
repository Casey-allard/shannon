#!/usr/bin/env python3
"""
flat_rep_umbrella.py -- explicit flat orthonormal representation of C7^m
from the exact theta dual, the weighted-theta ceiling, and the weighted
theta umbrella identity.

Objects:
  theta = theta(C7), y=(7-theta)/2,
  G1 = I + (y/theta) A(C7) = (M* + J)/theta   (flat Gram matrix, rank 5).
  Eigen-decompose G1 = U U^T with U (7 x 5), rows u_x unit.
  There is a unit handle c with c.u_x = 1/sqrt(theta) for all x (computed as
  the minimum-norm solution of U c = theta^{-1/2} 1; norm <= 1, extend to 1).
  For C7^{boxtimes m}: U_x = u_{x_1} tensor ... tensor u_{x_m} (unit),
  C = c^{tensor m} (unit), C.U_x = theta^{-m/2}; U_x orthogonal to U_y
  whenever x,y are not related.

Weighted theta ceiling: for every block system A of width m and actual
weights w_a=|A_a|, the vectors v_a = (1/sqrt(w_a)) sum_{x in A_a} U_x form an
orthonormal representation of the simple conflict graph G_A with
(can't use c here) C.v_a = sqrt(w_a / theta^m); hence
    theta_w(G_A) <= theta^m  for every block system A.

Umbrella identity: for every independent set S in C7^{boxtimes n}, the vectors
{U_x : x in S} are orthonormal and
    1 - |S|/theta^n = || C^{tensor n} - proj_{span U_x, x in S} C^{tensor n} ||^2.
For a block system / row code C_W(A): with V_w = v_{w_1} tensor ... tensor v_{w_N}
and C_A = c^{tensor N} (in the version-vector tensor space) the same identity
holds with C_W(A) in place of S (weighted version).  This is the exact
quantitative umbrella/equality condition behind R_m(A)=theta.

Outputs: outputs/flat_rep_umbrella.json
"""
import itertools
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
Y = (7 - TH) / 2


def build_flat_rep():
    A = np.zeros((7, 7))
    for i in range(7):
        A[i, (i + 1) % 7] = 1
        A[i, (i - 1) % 7] = 1
    G1 = np.eye(7) + (Y / TH) * A
    vals, vecs = np.linalg.eigh(G1)
    pos = vals > 1e-8
    U = vecs[:, pos] * np.sqrt(vals[pos])[None, :]  # 7 x rank
    # z = theta^{-1/2} 1 ; solve U c = z
    z = np.ones(7) / np.sqrt(TH)
    c, *_ = np.linalg.lstsq(U, z, rcond=None)
    nrm = np.linalg.norm(c)
    if nrm < 1.0:
        # extend by an orthogonal unit direction (if the column space of U is
        # proper); here rank(U)=5<7 so an orthogonal direction exists.
        Q, _ = np.linalg.qr(U)
        # pick a unit vector orthogonal to columns of U
        # use SVD null space of U^T
        N = np.linalg.svd(U.T)[2][U.shape[1]:]  # rows spanning null(U^T)
        if N.shape[0] > 0:
            c = np.concatenate([c, np.zeros(N.shape[0])])
            scale = math.sqrt(max(0.0, 1.0 - nrm ** 2))
            # c in full R^7 coordinates: embed; simplest: work in R^7
            # We instead reconstruct c as vector in R^7 coordinates:
            Ufull = np.linalg.svd(U, full_matrices=True)[0]  # orthogonal 7x7
            # not used; handled below
    # Simpler robust construction in R^7: take columns of U (7 x r); let
    # c = U (U^T U)^{-1} U^T z / ?  We want U^T c_full = z. Minimum norm
    # solution c_full = U (U^T U)^{-1} v where U^T c_full = v? Wait U^T U c = U^T z.
    # In our factor U (7 x r), rows are u_x; U^T c = z requires c in R^r.
    # lstsq above already gives c in R^r with norm <=1; extend in R^r only if
    # there is an orthogonal direction in the rank space (usually none).
    # Instead add an extra dimension to c: use R^{r+1} with U padded by zero,
    # but inner products U^T c unchanged.  c_full = (c, sqrt(1-||c||^2)).
    nrm2 = float(np.dot(c, c))
    ext = math.sqrt(max(0.0, 1.0 - nrm2))
    cfull = np.concatenate([c, [ext]])
    Ufull = np.hstack([U, np.zeros((7, 1))])
    return {
        "G1": G1.tolist(),
        "G1_eigenvalues": vals.tolist(),
        "G1_rank": int(pos.sum()),
        "U": U, "Ufull": Ufull, "c": cfull,
        "c_norm": float(np.linalg.norm(cfull)),
        "c_dot_U_min": float((Ufull @ cfull).min()),
        "c_dot_U_max": float((Ufull @ cfull).max()),
        "expected_c_dot": 1 / math.sqrt(TH),
        "G1_diag_max_err": float(np.max(np.abs(np.diag(G1) - 1))),
        "G1_nonedge_max": float(max(abs(G1[i, j]) for i in range(7) for j in range(7)
                                    if i != j and ((i - j) % 7) not in (1, 6))),
    }


def related(x, y, p=7):
    return all(((x[k] - y[k]) % p) in (0, 1, p - 1) for k in range(len(x)))


def main():
    fr = build_flat_rep()
    Ufull, c = fr["Ufull"], fr["c"]
    res = {"theta": TH, "flat_rep": {k: v for k, v in fr.items()
                                      if k not in ("U", "Ufull", "c", "G1")}}
    res["flat_rep"]["G1_eigenvalues"] = [round(v, 12) for v in fr["G1_eigenvalues"]]
    # check G1=(M*+J)/theta formula: M*=theta I - J + y A -> (M*+J)/theta=I+(y/theta)A
    res["G1_formula"] = "G1 = I + (y/theta) A(C7) = (M* + J)/theta, rank 5"

    # tensor representation for m=2 and checks on singleton block system
    u1 = [Ufull[i] for i in range(7)]
    words = list(itertools.product(range(7), repeat=2))
    U2 = {w: np.kron(u1[w[0]], u1[w[1]]) for w in words}
    C2 = np.kron(c, c)
    res["m2_checks"] = {
        "dim": len(C2),
        "C2_norm": float(np.linalg.norm(C2)),
        "C2_dot_Ux_min": float(min(C2 @ U2[w] for w in words)),
        "C2_dot_Ux_max": float(max(C2 @ U2[w] for w in words)),
        "expected": 1.0 / TH,
        "max_abs_gram_nonerelated": float(max(
            abs(U2[w] @ U2[z]) for w in words for z in words
            if w != z and not related(w, z))),
        "diag_gram_min": float(min(U2[w] @ U2[w] for w in words)),
    }

    # canonical block vectors for a non-singleton block system in C7^2:
    # versions A0={0,2,4}x{0,2,4} (size9), A1={3,5}x{3,5} (size4), A2={6}x{6} (size1)?
    # Check A1, A2 disjoint from A0? {3,5}x{3,5} disjoint yes; {6}x{6} disjoint.
    versions = [
        [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)],
        [(a, b) for a in (3, 5) for b in (3, 5)],
        [(6, 6)],
    ]
    vs, ws = [], []
    for A in versions:
        w = len(A)
        v = sum((U2[x] for x in A), start=np.zeros(len(C2))) / math.sqrt(w)
        vs.append(v)
        ws.append(w)
    res["block_system_m2"] = {
        "versions": [[list(x) for x in A] for A in versions],
        "weights": ws,
        "norms": [float(np.linalg.norm(v)) for v in vs],
        "c_dot_v": [float(C2 @ v) for v in vs],
        "expected_c_dot_v": [math.sqrt(w / TH ** 2) for w in ws],
        "ratios_w_over_cdotv2": [float(w / (C2 @ v) ** 2) for w, v in zip(ws, vs)],
        "expected_ratio": TH ** 2,
        "pair_gram_abs": [[float(abs(vs[i] @ vs[j])) for j in range(3)] for i in range(3)],
        "pair_separated": [[all(not related(x, y) for x in versions[i] for y in versions[j])
                            for j in range(3)] for i in range(3)],
    }

    # umbrella identity for the exact maximum independent sets S1 (size 3) and
    # S2 (size 10) in C7 and C7^2 (from phase-0 calibration).
    S1 = [(0,), (3,), (5,)]
    S2 = [(0, 3), (1, 1), (2, 4), (2, 6), (3, 2), (4, 0), (4, 5), (5, 2), (6, 0), (6, 5)]
    umb = {}
    # n=1: vectors u_x for x in S1, C=c
    V1 = [u1[x[0]] for x in S1]
    capture1 = sum((c @ v) ** 2 for v in V1)
    umb["n1"] = {"size": len(S1), "capture_sum_cdotv2": float(capture1),
                 "predicted_size_over_theta_n": len(S1) / TH,
                 "delta": 1 - len(S1) / TH,
                 "handle_distance_sq": float(1 - capture1),
                 "identity_err": abs((1 - len(S1) / TH) - (1 - capture1)),
                 "vector_orthonormality_max_err": float(max(
                     abs(V1[i] @ V1[j] - (1.0 if i == j else 0.0))
                     for i in range(len(V1)) for j in range(len(V1))))}
    V2 = [U2[x] for x in S2]
    # Gram matrix of V2 (should be I)
    gr = np.array([[V2[i] @ V2[j] for j in range(len(V2))] for i in range(len(V2))])
    capture2 = sum((C2 @ v) ** 2 for v in V2)
    umb["n2"] = {"size": len(S2), "capture_sum_cdotv2": float(capture2),
                 "predicted_size_over_theta2": len(S2) / TH ** 2,
                 "delta": 1 - len(S2) / TH ** 2,
                 "handle_distance_sq": float(1 - capture2),
                 "identity_err": abs((1 - len(S2) / TH ** 2) - (1 - capture2)),
                 "vector_orthonormality_max_err": float(np.max(np.abs(gr - np.eye(len(S2)))))}
    res["umbrella_identity"] = umb

    with open(os.path.join(OUT, "flat_rep_umbrella.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps({k: v for k, v in res.items() if k != "G1"}, indent=2))


if __name__ == "__main__":
    main()
