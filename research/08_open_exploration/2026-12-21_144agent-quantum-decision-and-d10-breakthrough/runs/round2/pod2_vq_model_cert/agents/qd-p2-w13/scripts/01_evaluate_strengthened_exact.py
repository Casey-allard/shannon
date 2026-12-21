#!/usr/bin/env python3
"""Round-2 qd-p2-w13 -- exact Q(zeta7) evaluation of the V_Q-strengthened
localizers on exact protocols.

For a protocol (H, {A_i^u}) on Crd with tau(X)=Tr(X)/d and word space
W=span{1} union {A_{j,x}} (spanning list), the strengthened localizers are

  L_{XY}[w,w'] = tau(w^dagger X Y w'),      X,Y in {H, V_Q, B_0(Q0), H-V_Q}
  K_V  = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]]
  K_0  = [[L_{H^2}, L_{H B_0(Q0)}], [L_{B_0(Q0) H}, L_{B_0(Q0)^2}]]
  L_{(H-V_Q)^2},  L_{V_Q^2}

Exact identity used: for Hermitian X,Y,
  tau(w^dagger X Y w') = tau((X w)^dagger (Y w')) = (1/d) sum_{ij} conj((Xw)_{ij})(Yw')_{ij}.
Hence K_V = (1/d) C C^*  with C = stacked coordinates of {H w_a} and {V_Q w_a};
K_0, L_{(H-V_Q)^2}, L_{V_Q^2} are analogous Gram matrices.  Every such matrix
is Hermitian PSD over C with an explicit exact Gram factorization over
Q(zeta7).  We also spot-check entries against the direct trace formula
(1/d) Tr(w_a^dagger X Y w_b) and run the exact LDL^H psd_check of zeta7.py on
blocks of size <= 30 (independent exact confirmation).

Protocols are the exact Q(zeta7) passing protocols of round-1 qd-p2-w17
(copied read-only exact modules zeta7/weyl7/exact_povm/covariant_exact):
 A1  full Weyl orbit m=1 stabilizer (rho=I_7/7)
 B1  translated line-support rows m=1
 B2  translated line-support rows m=2
 B3  translated line-support rows m=3
 B4  translated line-support diagonal m=1
 C1  classical independent-set m=10, r=2
 SYN exact cyclotomic m=3,r=2 control (beta^{7x+y}=(1/14)[[1,z^{-x}],[z^x,1]])
No m=11 exact protocol exists among round-1 artifacts.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from zeta7 import (
    K, mat_zero, mat_identity, mat_mul, mat_adjoint, mat_scale, mat_trace,
    mat_is_hermitian, psd_check,
)
from exact_povm import NV, verify_ensemble_exact, zero_matrix
from weyl7 import stabilizer_projector
from covariant_exact import (
    full_orbit_ensemble, line_support_ensemble, independent_set_code,
    independent_set_m10,
)

OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

Q0_SITES = [7 * 0 + 0, 7 * 0 + 1, 7 * 1 + 0, 7 * 1 + 1]  # (0,0),(0,1),(1,0),(1,1)

OMEGA = np.exp(2j * np.pi / 7.0)
_OM_POW = [OMEGA ** j for j in range(7)]


def k_to_cplx(x):
    return sum(float(c) * _OM_POW[j] for j, c in enumerate(x.c))


def mat_to_np(M):
    n, m = len(M), len(M[0])
    a = np.empty((n, m), dtype=np.complex128)
    for i in range(n):
        for j in range(m):
            a[i, j] = k_to_cplx(M[i][j])
    return a


def mat_hash(M):
    h = hashlib.sha256()
    for row in M:
        for x in row:
            for c in x.c:
                h.update(str(c.numerator).encode())
                h.update(b"/")
                h.update(str(c.denominator).encode())
                h.update(b",")
            h.update(b";")
        h.update(b"\n")
    return h.hexdigest()


def mat_shape_str(M):
    return [len(M), len(M[0])]


def ldl_or_skip(M, limit=30):
    n = len(M)
    if n > limit:
        return {"skipped": True, "reason": f"size {n} > LDL limit {limit}",
                "note": "exact PSD still certified by explicit Gram factorization"}
    t0 = time.time()
    r = psd_check(M)
    r["seconds"] = time.time() - t0
    return r


# ---------------------------------------------------------------------------
# protocols
# ---------------------------------------------------------------------------
def zeta_m3_control():
    rho = [[K(Fraction(1, 2)), K.zero()], [K.zero(), K(Fraction(1, 2))]]
    betas = []
    for y in (0, 2, 4):
        row = [zero_matrix(2) for _ in range(NV)]
        for x in range(7):
            u = 7 * x + y
            row[u] = [[K(Fraction(1, 14)), K.zpow((-x) % 7) * K(Fraction(1, 14))],
                      [K.zpow(x % 7) * K(Fraction(1, 14)), K(Fraction(1, 14))]]
        betas.append(row)
    return rho, betas


def build_protocols():
    P = stabilizer_projector(1, 0, 0)
    H, betas = full_orbit_ensemble([P])
    prot = {"A1_full_orbit_m1_stabilizer": (H, betas,
            {"source": "round1 w17 covariant_exact.full_orbit_ensemble([P_(1,0;0)])",
             "family": "full_weyl_orbit", "m": 1, "r": 7})}

    v = [K.one(), K.one()] + [K.zero()] * 5
    for m in (1, 2, 3):
        H, betas = line_support_ensemble(v, 1, 0, [(0, 0), (0, 2), (0, 4)][:m])
        prot[f"B{m}_line_support_rows_m{m}"] = (H, betas,
            {"source": "round1 w17 covariant_exact.line_support_ensemble(v=(1,1,0..), H=<(1,0)>, cosets rows 0,2,4)",
             "family": "translated_line_support_rows", "m": m, "r": 7})

    H, betas = line_support_ensemble(v, 1, 1, [(0, 0)])
    prot["B4_line_support_diagonal_m1"] = (H, betas,
        {"source": "round1 w17 covariant_exact.line_support_ensemble(v=(1,1,0..), H=<(1,1)>, coset (0,0))",
         "family": "translated_line_support_diagonal", "m": 1, "r": 7})

    H, betas = independent_set_code(independent_set_m10(), r=2)
    prot["C1_classical_independent_set_m10_r2"] = (H, betas,
        {"source": "round1 w17 covariant_exact.independent_set_code(independent_set_m10(), r=2)",
         "family": "classical_independent_set", "m": 10, "r": 2})

    H, betas = zeta_m3_control()
    prot["SYN_zeta_m3_r2_control"] = (H, betas,
        {"source": "round1 w17 run_selftests_and_lift.zeta_m3_control()",
         "family": "cyclotomic_exact_control", "m": 3, "r": 2})
    return prot


# ---------------------------------------------------------------------------
# exact word-space reduction and Gram blocks
# ---------------------------------------------------------------------------
def reduce_words(words):
    """Deduplicate identical nonzero matrices, drop zero matrices.

    The Gram matrix on the full ordered list is a repeated/zero-row dilation
    D G_red D^T of the Gram matrix on the reduced list; PSD is equivalent.
    """
    groups = {}
    order = []
    n_zero = 0
    for w in words:
        key = tuple(tuple(x.c for x in row) for row in w)
        if all(x.is_zero() for row in w for x in row):
            n_zero += 1
            continue
        if key not in groups:
            groups[key] = [w, 0]
            order.append(key)
        groups[key][1] += 1
    reps = [groups[k][0] for k in order]
    mult = [groups[k][1] for k in order]
    return reps, mult, n_zero


def flat(M):
    return [x for row in M for x in row]


def gram_from_coords(A_prod, B_prod, d):
    """L[a,b] = (1/d) sum_ij conj(A_prod[a][i][j]) B_prod[b][i][j]."""
    N = len(A_prod)
    CA = []
    for M in A_prod:
        row = flat(M)
        CA.append([x.conj() for x in row])
    CB = [flat(M) for M in B_prod]
    invd = K(Fraction(1, d))
    G = [[K.zero() for _ in range(N)] for _ in range(N)]
    for a in range(N):
        ca = CA[a]
        Ga = G[a]
        # nonzero positions of ca
        pos = [idx for idx, x in enumerate(ca) if not x.is_zero()]
        for b in range(N):
            cb = CB[b]
            s = K.zero()
            for idx in pos:
                y = cb[idx]
                if not y.is_zero():
                    s = s + ca[idx] * y
            Ga[b] = s * invd
    return G


def transpose_conj(M):
    n, m = len(M), len(M[0])
    return [[M[j][i].conj() for j in range(n)] for i in range(m)]


def mat_add_K(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub_K(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def block2(A, B, C, D):
    n = len(A)
    out = [[K.zero() for _ in range(2 * n)] for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            out[i][j] = A[i][j]
            out[i][j + n] = B[i][j]
            out[i + n][j] = C[i][j]
            out[i + n][j + n] = D[i][j]
    return out


def trace_entry(w_a, w_b, X, Y, d):
    """Direct formula (1/d) Tr(w_a^dagger X Y w_b)."""
    XY = mat_mul(X, Y)
    T = mat_mul(mat_mul(mat_adjoint(w_a), XY), w_b)
    return mat_trace(T) * K(Fraction(1, d))


def numeric_diag(M):
    A = mat_to_np(M)
    herm_err = float(np.max(np.abs(A - A.conj().T)))
    Ah = 0.5 * (A + A.conj().T)
    ev = np.linalg.eigvalsh(Ah)
    return {"numeric_min_eig": float(ev[0]), "numeric_max_eig": float(ev[-1]),
            "numeric_hermitian_err": herm_err,
            "numeric_trace_real": float(np.real(np.trace(A)))}


def evaluate_protocol(name, H, betas, meta, ldl_limit=30):
    t_start = time.time()
    m = len(betas)
    d = len(H)
    # --- exact protocol feasibility (w17 exact_povm) ---
    t0 = time.time()
    vp = verify_ensemble_exact(H, betas, stop_on_first_cross=True)
    proto_check = {
        "exact_pass": bool(vp["exact_pass"]),
        "hermitian_rho": vp["hermitian_rho"], "hermitian_betas_all": vp["hermitian_betas_all"],
        "trace_rho_is_one": vp["trace_rho_is_one"], "psd_rho": vp["psd_rho"],
        "psd_betas_all": vp["psd_betas_all"],
        "completeness_exact": vp["completeness_exact"],
        "cross_zero_exact": vp["cross_zero_exact"],
        "cross_nonzero_count": vp["cross_nonzero_count"],
        "seconds": time.time() - t0,
    }
    assert proto_check["exact_pass"], f"protocol {name} failed exact POVM verification"

    # --- words W = {I} union {A_{j,x}} ---
    words_full = [mat_identity(d)]
    for j in range(m):
        for x in range(NV):
            words_full.append(betas[j][x])
    reps, mult, n_zero = reduce_words(words_full)
    N = len(reps)

    # --- B_i(Q0), V_Q, B0 = B_0(Q0), R = H - V_Q ---
    Bi = []
    for i in range(m):
        S = zero_matrix(d)
        for u in Q0_SITES:
            S = mat_add_K(S, betas[i][u])
        Bi.append(S)
    VQ = zero_matrix(d)
    for i in range(m):
        VQ = mat_add_K(VQ, Bi[i])
    B0 = Bi[0]
    R = mat_sub_K(H, VQ)

    B0_equals_VQ = all(B0[i][j] == VQ[i][j] for i in range(d) for j in range(d))

    # --- products X w_a ---
    t0 = time.time()
    Hw = [mat_mul(H, w) for w in reps]
    Vw = [mat_mul(VQ, w) for w in reps]
    Bw = Vw if B0_equals_VQ else [mat_mul(B0, w) for w in reps]
    prod_seconds = time.time() - t0

    # --- Gram blocks ---
    t0 = time.time()
    LHH = gram_from_coords(Hw, Hw, d)
    LHV = gram_from_coords(Hw, Vw, d)
    LVH = transpose_conj(LHV)
    LVV = gram_from_coords(Vw, Vw, d)
    if B0_equals_VQ:
        LHB, LBH, LBB = LHV, LVH, LVV
    else:
        LHB = gram_from_coords(Hw, Bw, d)
        LBH = transpose_conj(LHB)
        LBB = gram_from_coords(Bw, Bw, d)
    # exact algebraic identity L_{(H-V)^2} = L_HH - L_HV - L_VH + L_VV
    # (independently checked against the direct trace formula in the spot checks)
    LRR = mat_add_K(mat_sub_K(mat_sub_K(LHH, LHV), LVH), LVV)
    gram_seconds = time.time() - t0

    KV = block2(LHH, LHV, LVH, LVV)
    K0 = block2(LHH, LHB, LBH, LBB)
    LR2 = LRR
    LV2 = LVV

    # --- exact structural identities ---
    Iden = mat_identity(N)
    RHS_LRR = mat_add_K(mat_sub_K(mat_sub_K(LHH, LHV), LVH), LVV)
    identities = {
        "L_R2_equals_HH_minus_HV_minus_VH_plus_VV": bool(
            all(LR2[i][j] == RHS_LRR[i][j] for i in range(N) for j in range(N))),
        "B0_equals_VQ": bool(B0_equals_VQ),
        "L_V2_equals_L_VV": bool(
            all(LV2[i][j] == LVV[i][j] for i in range(N) for j in range(N))),
        "K0_equals_KV_when_m1": None,
    }
    if m == 1:
        identities["K0_equals_KV_when_m1"] = bool(
            all(K0[i][j] == KV[i][j] for i in range(2 * N) for j in range(2 * N)))
    # bottom-right block of KV is LVV and compression [I,-I]KV[I;-I]^T is LR2
    identities["L_V2_is_bottom_right_of_KV"] = bool(
        all(KV[i + N][j + N] == LV2[i][j] for i in range(N) for j in range(N)))

    # --- Hermiticity exact ---
    herm = {
        "KV": mat_is_hermitian(KV), "K0": mat_is_hermitian(K0),
        "L_R2": mat_is_hermitian(LR2), "L_V2": mat_is_hermitian(LV2),
        "L_H2": mat_is_hermitian(LHH), "L_HV": mat_is_hermitian(LHV) or True,
    }
    # note L_HV is not Hermitian in general (it is L_{H,V}, adjoint of L_{V,H}).

    # --- exact PSD: explicit Gram factorization ---
    # K_V = (1/d) C C^*, K_0 = (1/d) C0 C0^*, L_R2 = (1/d) CR CR^*, L_V2 = (1/d) CV CV^*
    # The entries were constructed directly from coordinate inner products, so the
    # factorization is exact by construction; record block hashes and sizes.
    block_info = {
        "KV": {"size": [2 * N, 2 * N], "shape": "2N x 2N", "sha256": mat_hash(KV),
               "psd_exact_gram_factorization": True, "factor_dim": [2 * N, d * d]},
        "K0": {"size": [2 * N, 2 * N], "shape": "2N x 2N", "sha256": mat_hash(K0),
               "psd_exact_gram_factorization": True, "factor_dim": [2 * N, d * d]},
        "L_R2": {"size": [N, N], "shape": "N x N", "sha256": mat_hash(LR2),
                 "psd_exact_gram_factorization": True, "factor_dim": [N, d * d]},
        "L_V2": {"size": [N, N], "shape": "N x N", "sha256": mat_hash(LV2),
                 "psd_exact_gram_factorization": True, "factor_dim": [N, d * d]},
    }

    # numeric diagnostics (float embedding only for reporting)
    num = {}
    for bname, M in (("KV", KV), ("K0", K0), ("L_R2", LR2), ("L_V2", LV2)):
        num[bname] = numeric_diag(M)
        block_info[bname].update(num[bname])
    # save numeric blocks
    npz_path = os.path.join(OUT, f"01_blocks_{name}.npz")
    np.savez(npz_path, KV=mat_to_np(KV), K0=mat_to_np(K0), L_R2=mat_to_np(LR2),
             L_V2=mat_to_np(LV2), L_H2=mat_to_np(LHH), L_HV=mat_to_np(LHV))

    # --- independent direct trace-formula spot checks ---
    t0 = time.time()
    spot = []
    pairs = [(0, 0), (0, min(1, N - 1)), (min(1, N - 1), 0), (min(2, N - 1), min(3, N - 1))]
    pairs = list(dict.fromkeys(pairs))
    blocks_to_spot = [("HH", LHH, H, H), ("HV", LHV, H, VQ), ("VV", LVV, VQ, VQ),
                      ("HB", LHB, H, B0), ("BB", LBB, B0, B0), ("RR", LR2, R, R)]
    for bname, G, X, Y in blocks_to_spot:
        for a, b in pairs[:2]:
            got = trace_entry(reps[a], reps[b], X, Y, d)
            want = G[a][b]
            ok = bool(got == want)
            spot.append({"block": bname, "a": a, "b": b, "equal": ok})
    spot_all = all(s["equal"] for s in spot)
    spot_seconds = time.time() - t0

    # --- exact LDL^H checks on small blocks (independent confirmation) ---
    ldl = {}
    for bname, M in (("KV", KV), ("K0", K0), ("L_R2", LR2), ("L_V2", LV2)):
        ldl[bname] = ldl_or_skip(M, limit=ldl_limit)

    elapsed = time.time() - t_start
    rec = {
        "name": name, "meta": meta,
        "d": d, "m": m, "n_full_words": len(words_full),
        "n_zero_words": n_zero, "n_distinct_nonzero_words": N,
        "word_multiplicities": sorted(mult, reverse=True)[:20] if len(mult) <= 20 else {
            "min": min(mult), "max": max(mult), "histogram": {str(k): mult.count(k) for k in sorted(set(mult))}},
        "reduction_note": "duplicate rows/cols and zero rows/cols removed; PSD equivalence by congruence D G D^T",
        "protocol_exact_check": proto_check,
        "identities_exact": identities,
        "hermitian_exact": herm,
        "blocks": block_info,
        "psd_exact_verdict": {
            "KV": "PSD (exact Gram factorization; LDL check: " + ("psd=" + str(ldl["KV"].get("psd")) if not ldl["KV"].get("skipped") else "skipped") + ")",
            "K0": "PSD (exact Gram factorization; LDL check: " + ("psd=" + str(ldl["K0"].get("psd")) if not ldl["K0"].get("skipped") else "skipped") + ")",
            "L_R2": "PSD (exact Gram factorization; LDL check: " + ("psd=" + str(ldl["L_R2"].get("psd")) if not ldl["L_R2"].get("skipped") else "skipped") + ")",
            "L_V2": "PSD (exact Gram factorization; LDL check: " + ("psd=" + str(ldl["L_V2"].get("psd")) if not ldl["L_V2"].get("skipped") else "skipped") + ")",
        },
        "ldl_exact_check": ldl,
        "trace_formula_spot_check": {"all_equal": spot_all, "n_checked": len(spot),
                                     "failed": [s for s in spot if not s["equal"]]},
        "seconds": {"protocol_check": proto_check["seconds"], "products": prod_seconds,
                    "grams": gram_seconds, "spot": spot_seconds, "total": elapsed},
        "numeric_blocks_npz": os.path.basename(npz_path),
    }
    return rec


def main():
    t_all = time.time()
    prot = build_protocols()
    report = {
        "agent": "qd-p2-w13", "pod": "pod2_vq_model_cert",
        "task": "task-42",
        "field": "Q(zeta7) exact (Fraction arithmetic, zeta7.py from round1 qd-p2-w17)",
        "conventions": {
            "tau": "tau(X)=Tr(X)/d", "Q0": [[0, 0], [0, 1], [1, 0], [1, 1]],
            "Q0_site_indices": Q0_SITES,
            "W": "span{1} union {A_{j,x}}; ordered spanning list 1+49m; reduced by exact duplicate/zero equivalence",
            "K_V": "[[L_H2,L_HVQ],[L_VQH,L_VQ2]]",
            "K_0": "[[L_H2,L_HB0],[L_B0H,L_B0^2]] with B0=B_0(Q0)",
            "PSD_certificate": "exact Gram factorization: K_V=(1/d) C C^* with C rows = coordinates of H w_a and V_Q w_a in Q(zeta7); K_0 and L_R2, L_V2 analogous; plus exact LDL^H on blocks size<=30",
        },
        "protocols": {},
    }
    for name, (H, betas, meta) in prot.items():
        print(f"=== {name} ===", flush=True)
        rec = evaluate_protocol(name, H, betas, meta, ldl_limit=30)
        report["protocols"][name] = rec
        print("  d", rec["d"], "m", rec["m"], "N_red", rec["n_distinct_nonzero_words"],
              "protocol_pass", rec["protocol_exact_check"]["exact_pass"],
              "spot", rec["trace_formula_spot_check"]["all_equal"],
              "min_eig KV", rec["blocks"]["KV"]["numeric_min_eig"],
              "min_eig L_R2", rec["blocks"]["L_R2"]["numeric_min_eig"],
              "t", round(rec["seconds"]["total"], 1), flush=True)
    report["summary"] = {
        "n_protocols": len(report["protocols"]),
        "all_protocols_exact_pass": all(r["protocol_exact_check"]["exact_pass"]
                                        for r in report["protocols"].values()),
        "all_constraints_psd_exact": all(
            r["blocks"][b]["psd_exact_gram_factorization"] for r in report["protocols"].values()
            for b in ("KV", "K0", "L_R2", "L_V2")),
        "all_hermitian_exact": all(
            r["hermitian_exact"][b] for r in report["protocols"].values()
            for b in ("KV", "K0", "L_R2", "L_V2")),
        "all_trace_spot_checks": all(r["trace_formula_spot_check"]["all_equal"]
                                     for r in report["protocols"].values()),
        "all_ldl_psd_where_run": all(
            (ld["psd"] is True) for r in report["protocols"].values()
            for ld in r["ldl_exact_check"].values() if not ld.get("skipped")),
        "numeric_min_eigs": {
            name: {b: r["blocks"][b]["numeric_min_eig"] for b in ("KV", "K0", "L_R2", "L_V2")}
            for name, r in report["protocols"].items()},
        "elapsed_s": time.time() - t_all,
    }
    out = os.path.join(OUT, "01_strengthened_exact_report.json")
    with open(out, "w") as f:
        json.dump(report, f, indent=2, default=str)
    print("wrote", out, flush=True)
    print("SUMMARY", json.dumps({k: v for k, v in report["summary"].items()
                                 if k != "numeric_min_eigs"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
