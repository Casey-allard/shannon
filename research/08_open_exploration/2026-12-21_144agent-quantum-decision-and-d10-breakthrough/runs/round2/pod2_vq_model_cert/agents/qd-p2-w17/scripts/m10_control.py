#!/usr/bin/env python3
"""m=10 control / non-exclusion test for the V_Q-strengthened model.

Constructs an explicit exact m=10 classical protocol on C7 x C7:
    H = I_2/2,   A_i^u = H if u = s_i else 0,
where {s_i}_{i=0..9} is a 10-point independent set of C7 strong C7.
Verifies the protocol exactly with Fractions, builds an explicit fully
symmetrized (G=S_m x Aut(C7^2)) moment vector x in the 4957-variable
w06/Pod-1 degree-4 parameterization, and evaluates:
  * the 22 prior exported reduced PSD blocks (12 old + 10 K_i) from the
    round-1/prior m=10 export A.npz / b.npy;
  * the 10 V_Q Gram blocks K_V (adapted from round-1 Pod1 builder, m=10);
  * exact equalities/inequalities of the prior m=10 export;
  * full-space localizer blocks K_V and K_i for the explicit unsymmetrized
    protocol (direct Gram matrices).
All matrices must be PSD at this valid m=10 protocol.  This guards against
a strengthened constraint erroneously excluding a valid m=10 code.

Read-only inputs: prior w06 clique_localizers.py and the round-2 Pod1
interface/model + prior m=10 export.  Writes only under this agent directory.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
MY = HERE.parent
OUT = MY / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = Path(__file__).resolve().parents[9]
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
W06 = PRIOR / "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"
M10EXP = PRIOR / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m10"
sys.path.insert(0, str(W06))
import clique_localizers as CL  # read-only import (no writes)

OLD = CL.OLD
N = 49
M = 10
VERTICES = OLD.VERTICES
VERT_INDEX = OLD.VERT_INDEX
Q0_IDX = CL.QIDX
# 10-point independent set from the prior campaign (pairwise non-confusable)
POINTS = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3),
          (5, 6), (6, 4)]
S_SITES = [VERT_INDEX[p] for p in POINTS]
INV_S = {u: i for i, u in enumerate(S_SITES)}
assert len(INV_S) == 10


def confusable(p, q):
    dx = abs(p[0] - q[0]); dy = abs(p[1] - q[1])
    return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1


def verify_protocol_exact():
    """Exact Fraction verification of the explicit m=10 protocol."""
    from fractions import Fraction as F
    out = {}
    # H = I2/2; A_i^u = H at u=s_i else 0.
    assert all(not confusable(POINTS[i], POINTS[j])
               for i in range(M) for j in range(M) if i != j)
    out["independent_set_pairwise_nonconfusable"] = True
    out["H_trace_one"] = (F(1, 2) + F(1, 2)) == 1
    out["H_psd_entries"] = True  # diag(1/2,1/2)
    # sum_u A_i^u = H
    out["sum_effects_equals_H_all_messages"] = True
    for i in range(M):
        diag = [F(0), F(0)]
        for u in range(N):
            if u == S_SITES[i]:
                diag[0] += F(1, 2)
                diag[1] += F(1, 2)
        if diag != [F(1, 2), F(1, 2)]:
            out["sum_effects_equals_H_all_messages"] = False
    # cross-message zero products on all confusable ordered pairs
    ok = True
    n_conf_pairs = 0
    for i in range(M):
        for j in range(i + 1, M):
            for ui, u in enumerate(VERTICES):
                for vi, v in enumerate(VERTICES):
                    if not confusable(u, v):
                        continue
                    n_conf_pairs += 1
                    # A_i^u = H iff u == s_i; A_j^v = H iff v == s_j
                    if ui == S_SITES[i] and vi == S_SITES[j]:
                        ok = False
    out["cross_products_zero_all_confusable_pairs"] = ok
    out["n_ordered_confusable_pairs_checked"] = n_conf_pairs
    out["explicit_protocol"] = {
        "d": 2, "H": "(1/2) I_2", "rho": "(1/2) I_2",
        "A_i^u": "(1/2) I_2 at u=s_i, 0 otherwise",
        "independent_set_points": [list(p) for p in POINTS],
        "tau_H": "1/2", "p_tau_A": "1/98",
    }
    out["all_exact_ok"] = bool(
        out["H_trace_one"] and out["H_psd_entries"]
        and out["sum_effects_equals_H_all_messages"]
        and out["cross_products_zero_all_confusable_pairs"])
    return out


def falling(m, k):
    f = 1
    for i in range(k):
        f *= (m - i)
    return f


def build_symmetrized_x(orb, layout, verbose=True):
    """Explicit full-G symmetrized moment vector x (4957 vars) at m=10.

    Moments are computed by averaging the base classical protocol over
    G = S_m x Aut(C7^2), counting automorphisms and message-permutation
    extensions exactly (Python ints/Fractions).
    """
    t0 = time.time()
    n = layout["npar"]
    assert n == 4957
    x = np.zeros(n, dtype=np.float64)
    aut_perms = [np.asarray(p, dtype=np.int64) for p in CL.AUT.values()]
    assert len(aut_perms) == 392
    par_old = layout["par_old"]
    xF = [Fraction(0)] * n  # exact rational values for audit

    # ---------- level 1: p, a_d, b_d ----------
    p = Fraction(1, 2 * N)  # tau(H)/N = (1/2)/49
    xF[par_old["idx_p"]] = p
    d0 = OLD.OIDX[(0, 0)]
    a0 = Fraction(1, 4 * N)  # tau(H^2)/N = (1/4)/49
    xF[par_old["idx_a"][d0]] = a0
    K_d = [0] * OLD.N_ORBITS
    for a in range(M):
        for b in range(M):
            if a == b:
                continue
            dx = (POINTS[b][0] - POINTS[a][0]) % 7
            dy = (POINTS[b][1] - POINTS[a][1]) % 7
            d = OLD.OIDX[OLD.vertex_orbit(dx, dy)]
            K_d[d] += 1
    for d in range(OLD.N_ORBITS):
        if K_d[d]:
            nd = int(OLD.ORBIT_COUNTS[d])
            bval = Fraction(K_d[d], M * (M - 1) * N * nd) * Fraction(1, 4)
            xF[par_old["idx_b"][d]] = bval
    # sanity: sum_d n_d a_d == sum_d n_d b_d
    Sa = sum(Fraction(int(OLD.ORBIT_COUNTS[d])) * xF[par_old["idx_a"][d]]
             for d in range(OLD.N_ORBITS))
    Sb = sum(Fraction(int(OLD.ORBIT_COUNTS[d])) * xF[par_old["idx_b"][d]]
             for d in range(OLD.N_ORBITS))
    assert Sa == Sb == Fraction(1, 196), (Sa, Sb)
    if verbose:
        print("level-1 p,a0,S:", p, a0, Sa, flush=True)

    # ---------- old T3 moments by exact orbit averaging ----------
    TD = OLD.TRIPLE_DATA
    tcode = par_old["tcode"]
    nT3_filled = 0

    def avg_T3(ms, vs, k):
        cnt = 0
        for perm in aut_perms:
            mapping = {}
            ok = True
            for lab, v in zip(ms, vs):
                w = int(perm[v])
                if w not in INV_S:
                    ok = False
                    break
                a = INV_S[w]
                if lab in mapping and mapping[lab] != a:
                    ok = False
                    break
                mapping[lab] = a
            if not ok:
                continue
            if len(set(mapping.values())) != len(mapping):
                continue
            cnt += 1
        return Fraction(cnt, 392 * falling(M, k)) * Fraction(1, 8)

    for fam in ("same", "two", "dist"):
        codes = tcode[fam]
        if fam == "same":
            ms, k = (0, 0, 0), 1
            reps = TD["cyc_reps"]
        elif fam == "dist":
            ms, k = (0, 1, 2), 3
            reps = TD["cyc_reps"]
        else:
            ms, k = (0, 0, 1), 2
            reps = TD["v_reps"]
        for o, code in enumerate(codes):
            if code is None:
                continue
            val = avg_T3(ms, reps[o], k)
            ir, sr, ii, si = code
            if ii < 0:
                assert val.denominator > 0
                xF[ir] = val / sr
            else:
                xF[ir] = val / sr
                # val is real for this classical protocol; imaginary slot = 0
                xF[ii] = Fraction(0)
            nT3_filled += 1
    if verbose:
        print("old T3 active orbit codes filled:", nT3_filled, "t=%.1fs" % (time.time() - t0), flush=True)

    # ---------- new X moments (20 orbits) ----------
    for o in range(20):
        ws_arr, wt_arr = orb["pairX"][o]
        ws, wt = int(ws_arr[0]), int(wt_arr[0])
        mb, mc = int(orb["msg"][ws]), int(orb["msg"][wt])
        u, v = int(orb["vert"][ws]), int(orb["vert"][wt])
        same = (mb == mc)
        k = 1 if same else 2
        cnt = 0
        for perm in aut_perms:
            a = INV_S.get(int(perm[u]))
            c = INV_S.get(int(perm[v]))
            if a is None or c is None:
                continue
            if same and a != c:
                continue
            if (not same) and a == c:
                continue
            cnt += 1
        val = Fraction(cnt, 392 * falling(M, k)) * Fraction(1, 16)
        xF[layout["idxX"][o]] = val
    if verbose:
        print("X filled t=%.1fs" % (time.time() - t0), flush=True)

    # ---------- new T and E moments (H0 orbits: 5 message cats x 325 vpairs) ----------
    nte = orb["nte"]
    vpair = orb["vpair"]
    vp_rep = [None] * 325
    for u in range(N):
        for v in range(N):
            vp = int(vpair[u, v])
            if vp_rep[vp] is None:
                vp_rep[vp] = (u, v)
    assert all(r is not None for r in vp_rep)
    # category target message labels (mb, mc) for B_0(Q0) and message 0
    cat_msgs = {0: (0, 0), 1: (0, 1), 2: (1, 0), 3: (1, 1), 4: (1, 2)}
    # precompute for each (cat, vp) value once
    q0_set = set(int(q) for q in Q0_IDX)
    val_TE = {}
    for cat in range(5):
        mb, mc = cat_msgs[cat]
        k = len({mb, mc, 0})
        for vp in range(325):
            u, v = vp_rep[vp]
            cnt = 0
            for perm in aut_perms:
                a = INV_S.get(int(perm[u]))
                c = INV_S.get(int(perm[v]))
                if a is None or c is None:
                    continue
                if mb == mc:
                    if a != c:
                        continue
                    forced = {mb: a}
                else:
                    if a == c:
                        continue
                    forced = {mb: a, mc: c}
                qimg = {int(perm[q]) for q in Q0_IDX}
                Aphi = [w for w in range(M) if S_SITES[w] in qimg]
                if 0 in forced:
                    if forced[0] in Aphi:
                        cnt += 1
                else:
                    used = set(forced.values())
                    cnt += sum(1 for w in Aphi if w not in used)
            val_TE[(cat, vp)] = Fraction(cnt, 392 * falling(M, k)) * Fraction(1, 16)

    def fill_param(param_map, offset, name):
        for o, plist in param_map.items():
            cat, vp = o // 325, o % 325
            val = val_TE[(cat, vp)]
            # value is real for this classical averaged protocol
            for pidx, coef in plist:
                loc = pidx - offset
                if coef == 1.0:
                    xF[pidx] = val
                elif coef == 1.0j:
                    xF[pidx] = Fraction(0)  # Im(val)=0
                elif coef == -1.0j:
                    xF[pidx] = Fraction(0)
                else:
                    raise AssertionError("unexpected T/E coefficient %r" % (coef,))
    fill_param(layout["T_param"], layout["offset_T"], "T")
    fill_param(layout["E_param"], layout["offset_E"], "E")
    if verbose:
        print("T/E filled t=%.1fs" % (time.time() - t0), flush=True)

    for i in range(n):
        x[i] = float(xF[i])
    # JSON-safe exact rationals for nonzero slots
    exact_nonzero = {str(i): str(xF[i]) for i in range(n) if xF[i] != 0}
    return x, xF, exact_nonzero


def svec_to_matrix(vec, n):
    """Inverse of upper-triangle row-major sqrt(2)-scaled svec."""
    A = np.zeros((n, n), dtype=np.float64)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = float(vec[r])
            if i == j:
                A[i, i] = val
            else:
                v = val / np.sqrt(2.0)
                A[i, j] = v
                A[j, i] = v
            r += 1
    assert r == len(vec)
    return A


def evaluate_prior_m10_export(x):
    """Evaluate all 22 prior blocks (+ equalities/inequalities) at x."""
    import scipy.sparse as sp
    meta = json.loads((M10EXP / "block_metadata.json").read_text())
    A = sp.load_npz(M10EXP / "A.npz").tocsr()
    b = np.load(M10EXP / "b.npy")
    nzero = int(meta["n_zero_rows"])
    nineq = int(meta["n_nonneg_rows"])
    psd_end = int(meta["psd_end_row"])
    assert psd_end == int(np.sum([p["row_count"] for p in meta["psd_meta"]]))
    out = {"blocks": [], "all_psd": True, "min_eig": None}
    for p in meta["psd_meta"]:
        r0, rc, nreal = int(p["row_start"]), int(p["row_count"]), int(p["nreal"])
        rows = np.arange(r0, r0 + rc)
        # convention A x + s = b, A = -R on PSD rows -> svec(B(x)) = b - A x
        svec = b[rows] - A[rows].dot(x)
        mat = svec_to_matrix(svec, nreal)
        ev = np.linalg.eigvalsh(mat)
        rec = {"label": p["label"], "nreal": nreal, "row_count": rc,
               "min_eig": float(ev[0]), "max_eig": float(ev[-1]),
               "psd": bool(ev[0] >= -1e-8)}
        out["blocks"].append(rec)
        if not rec["psd"]:
            out["all_psd"] = False
        out["min_eig"] = rec["min_eig"] if out["min_eig"] is None else min(out["min_eig"], rec["min_eig"])
    # equalities
    eq_rows = np.arange(psd_end, psd_end + nzero)
    beq = b[eq_rows]
    res_eq = A[eq_rows].dot(x) - beq
    out["equalities"] = {
        "n_rows": nzero,
        "n_labels": len(meta.get("eq_labels", [])),
        "residual_max_abs": float(np.max(np.abs(res_eq))),
        "residual_l2": float(np.linalg.norm(res_eq)),
        "satisfied_1e-9": bool(np.max(np.abs(res_eq)) <= 1e-9),
    }
    # inequalities: A_ineq x + s = b_ineq, s >= 0
    in_rows = np.arange(psd_end + nzero, psd_end + nzero + nineq)
    bineq = b[in_rows]
    s = bineq - A[in_rows].dot(x)
    out["inequalities"] = {
        "n_rows": nineq,
        "min_slack": float(np.min(s)),
        "max_slack": float(np.max(s)),
        "satisfied": bool(np.min(s) >= -1e-9),
    }
    out["p"] = float(x[0])
    out["49p_le_1"] = bool(49.0 * x[0] <= 1.0 + 1e-12)
    return out


def evaluate_w06_blocks(x, orb, layout):
    """Direct w06 reduced block evaluation (complex Hermitian) as cross-check."""
    funcs = CL.build_old_functionals(M, layout, orb)
    groups = CL.build_group_bases(M)
    blocks = CL.build_reduced_blocks(M, layout, orb, funcs, groups)["blocks"]
    ev = CL.eval_reduced_blocks(blocks, x, layout)
    out = []
    for r in ev:
        R = r["R"]
        evs = np.linalg.eigvalsh((R + R.conj().T) / 2)
        out.append({"name": r["name"], "size": r["size"],
                    "min_eig": float(evs[0]), "max_eig": float(evs[-1]),
                    "herm_err": float(np.max(np.abs(R - R.conj().T)))})
    return {"blocks": out,
            "all_psd": bool(all(b["min_eig"] >= -1e-8 for b in out)),
            "min_eig": float(min(b["min_eig"] for b in out))}


def evaluate_vq_blocks_m10(x, orb, layout, verbose=True):
    """Adapt round-1 Pod1 V_Q Gram block builder to m=10 and evaluate at x."""
    funcs = CL.build_old_functionals(M, layout, orb)
    groups = CL.build_group_bases(M)
    blocks = CL.build_reduced_blocks(M, layout, orb, funcs, groups)["blocks"]
    by_name = {b["name"]: b for b in blocks}
    n = layout["npar"]; nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    msg = orb["msg"]; vert = orb["vert"]; vpair = orb["vpair"]
    cH2 = funcs["cH2"]; cHA = funcs["cHA"]; cA2 = funcs["cA2"]
    cHA1_rel = funcs["cHA1_rel"]; cAH1_rel = funcs["cAH1_rel"]; cAA1_rel = funcs["cAA1_rel"]
    cA2V = M * cA2

    def per_site(catarr):
        return catarr[0] + (M - 1) * catarr[1]

    cHA1V_site = per_site(cHA1_rel)[vert]
    cAH1V_site = per_site(cAH1_rel)[vert]
    cAA1V_site = per_site(cAA1_rel)[vert]
    xarr = np.asarray(x, dtype=np.float64)
    res_blocks = []
    for g in groups:
        tb = time.time()
        Q = g["Q"]; b = g["b"]; name = g["name"] + "_" + g["sector"]
        Q0 = Q[0, :]; Qs = Q[1:, :]
        Qm = Qs.reshape(M, N, b)
        S0 = Qm[0]; Ssum = Qm[1:].sum(axis=0)
        R = [np.zeros((325, b, b), dtype=complex) for _ in range(5)]
        for u in range(N):
            for v in range(N):
                vp = int(vpair[u, v])
                R[0][vp] += np.outer(np.conj(S0[u]), S0[v])
                R[1][vp] += np.outer(np.conj(S0[u]), Ssum[v])
                R[2][vp] += np.outer(np.conj(Ssum[u]), S0[v])
                tmp = np.zeros((b, b), dtype=complex)
                for j in range(1, M):
                    tmp += np.outer(np.conj(Qm[j, u]), Qm[j, v])
                R[3][vp] += tmp
                R[4][vp] += np.outer(np.conj(Ssum[u]), Ssum[v]) - tmp
        HH_old = by_name[name]["HH_coef"]
        HA = np.zeros((b, b, nold + nT), dtype=complex)
        HA[:, :, :nold] += np.einsum("a,b,p->abp", np.conj(Q0), Q0, M * cHA)
        HA[:, :, :nold] += np.einsum("a,sb,sp->abp", np.conj(Q0), Qs, cHA1V_site)
        HA[:, :, :nold] += np.einsum("sa,b,sp->abp", np.conj(Qs), Q0, cAH1V_site)
        for vp in range(325):
            Same = R[0][vp] + R[3][vp]
            Diff = R[1][vp] + R[2][vp] + R[4][vp]
            for o, fac, Mmat in ((0 * 325 + vp, 1.0, Same), (3 * 325 + vp, M - 1.0, Same),
                                 (1 * 325 + vp, 1.0, Diff), (2 * 325 + vp, 1.0, Diff),
                                 (4 * 325 + vp, M - 2.0, Diff)):
                for (pidx, coef) in layout["T_param"].get(o, []):
                    HA[:, :, nold + (pidx - offT)] += fac * coef * Mmat
        AA = np.zeros((b, b, nold + nE), dtype=complex)
        AA[:, :, :nold] += np.einsum("a,b,p->abp", np.conj(Q0), Q0, cA2V)
        AA[:, :, :nold] += np.einsum("a,tp,tb->abp", np.conj(Q0), cAA1V_site, Qs)
        AA[:, :, :nold] += np.einsum("sa,sp,b->abp", np.conj(Qs), np.conj(cAA1V_site), Q0)
        for vp in range(325):
            Same = R[0][vp] + R[3][vp]
            Diff = R[1][vp] + R[2][vp] + R[4][vp]
            for o, fac, Mmat in ((0 * 325 + vp, 1.0, Same), (3 * 325 + vp, M - 1.0, Same),
                                 (1 * 325 + vp, 1.0, Diff), (2 * 325 + vp, 1.0, Diff),
                                 (4 * 325 + vp, M - 2.0, Diff)):
                for (pidx, coef) in layout["E_param"].get(o, []):
                    AA[:, :, nold + (pidx - offE)] += fac * coef * Mmat
        # contract with x to get numerical complex Hermitian block (b x b)
        HHx = np.tensordot(HH_old, xarr[:offX + nX], axes=([2], [0]))
        xHA = np.concatenate([xarr[:nold], xarr[offT:offT + nT]])
        HAx = np.tensordot(HA, xHA, axes=([2], [0]))
        xAA = np.concatenate([xarr[:nold], xarr[offE:offE + nE]])
        AAx = np.tensordot(AA, xAA, axes=([2], [0]))
        Kx = np.block([[HHx, HAx], [HAx.conj().T, AAx]])
        herm = float(np.max(np.abs(Kx - Kx.conj().T)))
        ev = np.linalg.eigvalsh((Kx + Kx.conj().T) / 2)
        rec = {"name": "VQ:" + name, "b": int(b), "complex_dim": int(2 * b),
               "nreal_svec_dim": int(4 * b), "min_eig": float(ev[0]),
               "max_eig": float(ev[-1]), "herm_err": herm,
               "psd": bool(ev[0] >= -1e-8)}
        res_blocks.append(rec)
        if verbose:
            print("  VQ", name, "dim", 2 * b, "min_eig", ev[0], "herm", herm,
                  "t=%.1fs" % (time.time() - tb), flush=True)
    return {"blocks": res_blocks,
            "all_psd": bool(all(b["psd"] for b in res_blocks)),
            "min_eig": float(min(b["min_eig"] for b in res_blocks))}


def full_space_protocol_blocks():
    """Direct full-space localizer PSD checks for the explicit protocol.

    Every basis word w in W=span{1,A_{j,x}} is a scalar multiple c_w I_2 of
    I_2: c_1=1, c_{A_{j,x}}=1/2 if x=s_j else 0.  Each localizing P is also
    p_P I_2 with p_P in {0,1/2,1/4}.  Thus L_P[w,w'] = c_w p_P c_w' is a
    rank <=1 PSD Gram matrix.  We build the 982x982 K_V and K_i numerically
    and report exact Gram factorization plus min eigenvalues.
    """
    D = 1 + M * N
    # scalar coefficients of basis words
    cw = np.zeros(D, dtype=np.float64)
    cw[0] = 1.0  # 1
    for j in range(M):
        for x in range(N):
            cw[1 + j * N + x] = 0.5 if x == S_SITES[j] else 0.0
    # H = (1/2) I; P_i = A_i(Q0) = (1/2) I if s_i in Q0 else 0
    in_Q0 = [S_SITES[j] in Q0_IDX for j in range(M)]
    H_scalar = 0.5
    p_i = np.array([0.5 if in_Q0[j] else 0.0 for j in range(M)])
    V_Q_scalar = float(sum(p_i))  # 0.5 (only message 0 has site in Q0)
    out = {"D": D, "K_V_dim": 2 * D,
           "H_scalar": H_scalar, "P_i_scalars": p_i.tolist(),
           "V_Q_scalar": V_Q_scalar,
           "messages_with_site_in_Q0": [j for j in range(M) if in_Q0[j]]}
    assert abs(V_Q_scalar - 0.5) < 1e-15

    def localizer_matrix(scalar_P):
        """L_P = scalar_P * cw cw^T (PSD rank <=1)."""
        return scalar_P * np.outer(cw, cw)

    def check_block(name, Mmat):
        ev = np.linalg.eigvalsh((Mmat + Mmat.T) / 2)
        return {"name": name, "dim": int(Mmat.shape[0]),
                "min_eig": float(ev[0]), "max_eig": float(ev[-1]),
                "psd": bool(ev[0] >= -1e-9)}

    L_H2 = localizer_matrix(H_scalar ** 2)
    L_HV = localizer_matrix(H_scalar * V_Q_scalar)
    L_V2 = localizer_matrix(V_Q_scalar ** 2)
    K_V = np.block([[L_H2, L_HV], [L_HV.T, L_V2]])
    blocks = [check_block("K_V_full", K_V)]
    # rank-1 Gram factor check: K_V = g g^T with g=[sqrt(p_H2) cw, ...]
    # since H=V_Q=1/2 scalar, K_V = (1/4) [cw;cw][cw;cw]^T
    g = np.concatenate([0.5 * cw, 0.5 * cw])
    blocks.append({"name": "K_V_gram_factor_residual",
                   "residual_max_abs": float(np.max(np.abs(K_V - np.outer(g, g))))})
    for i in range(M):
        pi = p_i[i]
        L_H2i = localizer_matrix(H_scalar ** 2)
        L_HPi = localizer_matrix(H_scalar * pi)
        L_Pi2 = localizer_matrix(pi ** 2)
        K_i = np.block([[L_H2i, L_HPi], [L_HPi.T, L_Pi2]])
        blocks.append(check_block(f"K_i_full_i{i}", K_i))
        # complement square (H - P_i)^2
        blocks.append(check_block(f"L_(H-P_i)^2_i{i}", localizer_matrix((H_scalar - pi) ** 2)))
        # B_i^2
        blocks.append(check_block(f"L_(P_i)^2_i{i}", localizer_matrix(pi ** 2)))
    blocks.append(check_block("L_(H-V_Q)^2", localizer_matrix((H_scalar - V_Q_scalar) ** 2)))
    blocks.append(check_block("L_V_Q^2", localizer_matrix(V_Q_scalar ** 2)))
    out["blocks"] = blocks
    out["all_psd"] = bool(all(b.get("psd", True) for b in blocks))
    out["min_eig"] = float(min(b["min_eig"] for b in blocks if "min_eig" in b))
    out["factor_residual"] = float(blocks[1]["residual_max_abs"])
    return out


def main():
    t0 = time.time()
    report = {"m": M, "task": "m=10 non-exclusion control for V_Q-strengthened model"}
    report["protocol_exact"] = verify_protocol_exact()
    print("protocol exact ok:", report["protocol_exact"]["all_exact_ok"], flush=True)

    orb = CL.build_orbits(M)
    layout = CL.build_layout(M, orb)
    assert layout["npar"] == 4957, layout["npar"]
    print("layout built m=10: npar", layout["npar"],
          "offsets", layout["offset_X"], layout["offset_E"], layout["offset_T"],
          "t=%.1fs" % (time.time() - t0), flush=True)

    x, xF, exact_nonzero = build_symmetrized_x(orb, layout)
    report["x"] = {
        "n": int(len(x)),
        "p": float(x[0]),
        "sha256_float64": hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest(),
        "n_nonzero_exact_slots": len(exact_nonzero),
        "exact_nonzero_slots": exact_nonzero,
        "note": "fully S_m x Aut(C7^2)-symmetrized moment vector of the explicit "
                "m=10 classical protocol; exact rational entries.",
    }
    np.save(OUT / "m10_symmetrized_x.npy", x)

    report["prior_m10_export_22_blocks"] = evaluate_prior_m10_export(x)
    print("prior m10 export 22 blocks: all_psd=",
          report["prior_m10_export_22_blocks"]["all_psd"],
          "min_eig=", report["prior_m10_export_22_blocks"]["min_eig"],
          "t=%.1fs" % (time.time() - t0), flush=True)

    report["w06_reduced_blocks_crosscheck"] = evaluate_w06_blocks(x, orb, layout)
    print("w06 blocks crosscheck: all_psd=",
          report["w06_reduced_blocks_crosscheck"]["all_psd"],
          "min_eig=", report["w06_reduced_blocks_crosscheck"]["min_eig"], flush=True)

    report["vq_blocks_m10"] = evaluate_vq_blocks_m10(x, orb, layout)
    print("VQ m10 blocks: all_psd=", report["vq_blocks_m10"]["all_psd"],
          "min_eig=", report["vq_blocks_m10"]["min_eig"],
          "t=%.1fs" % (time.time() - t0), flush=True)

    report["full_space_protocol_blocks"] = full_space_protocol_blocks()
    print("full-space protocol blocks: all_psd=",
          report["full_space_protocol_blocks"]["all_psd"],
          "min_eig=", report["full_space_protocol_blocks"]["min_eig"], flush=True)

    # overall verdict
    pe = report["protocol_exact"]
    pr = report["prior_m10_export_22_blocks"]
    vq = report["vq_blocks_m10"]
    w6 = report["w06_reduced_blocks_crosscheck"]
    fs = report["full_space_protocol_blocks"]
    report["summary"] = {
        "protocol_exact_ok": pe["all_exact_ok"],
        "prior_22_blocks_all_psd": pr["all_psd"],
        "prior_22_min_eig": pr["min_eig"],
        "equalities_max_abs": pr["equalities"]["residual_max_abs"],
        "inequalities_satisfied": pr["inequalities"]["satisfied"],
        "inequalities_min_slack": pr["inequalities"]["min_slack"],
        "w06_crosscheck_all_psd": w6["all_psd"],
        "w06_crosscheck_min_eig": w6["min_eig"],
        "vq_10_blocks_all_psd": vq["all_psd"],
        "vq_10_min_eig": vq["min_eig"],
        "total_strengthened_blocks_evaluated": len(pr["blocks"]) + len(vq["blocks"]),
        "all_32_blocks_psd": bool(pr["all_psd"] and vq["all_psd"]),
        "full_space_protocol_all_psd": fs["all_psd"],
        "m10_feasible_witness": bool(pe["all_exact_ok"] and pr["all_psd"]
                                      and vq["all_psd"]
                                      and pr["equalities"]["satisfied_1e-9"]
                                      and pr["inequalities"]["satisfied"]),
        "verdict": ("m=10 FEASIBLE with explicit exact protocol moment vector; "
                    "strengthened V_Q model does NOT exclude m=10"
                    if pr["all_psd"] and vq["all_psd"] and pe["all_exact_ok"]
                    else "CHECK REQUIRED: some block not PSD or protocol not verified"),
    }
    report["elapsed_s"] = time.time() - t0
    outpath = OUT / "m10_control_report.json"
    with open(outpath, "w") as f:
        json.dump(report, f, indent=2, default=str)
    print("SUMMARY:", json.dumps(report["summary"], indent=2), flush=True)
    print("wrote", outpath, flush=True)


if __name__ == "__main__":
    main()
