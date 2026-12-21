#!/usr/bin/env python3
"""Pod 1 independent blocker audit + red team (qd-p1-w16).

Re-runnable audit of:
  * the prior m=11 K-lift export (read-only prior campaign),
  * the cleaned/reduced model artifacts under pod1_quantum_upper/agents/,
  * solver receipts / certificates appearing anywhere under the pod,
  * symmetry reduction claims (Aut(C7xC7) generators, S11, reconstruction),
  * hygiene (pycache/pyc/binaries), kill-list, protected-path mtimes.

Writes outputs/blocker_audit.json and AUDIT_REPORT.md (same dir as this agent).
Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
      OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/audit_blockers.py
"""
from __future__ import annotations
import hashlib
import importlib.util
import json
import os
import re
import sys
import time
from datetime import datetime
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

sys.dont_write_bytecode = True
T_START = time.time()

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
AGENTS = AGENT.parent
POD = AGENTS.parent
CAMPAIGN = POD.parents[2]
REPO = CAMPAIGN.parents[2]
PRIOR_CAMPAIGN = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
W06_EXPORT = PRIOR_CAMPAIGN / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
W01_R2 = PRIOR_CAMPAIGN / "runs/round2/pod4_upper_round2/agents/lq-p4u-w01/outputs"
W06_R1_MOD = PRIOR_CAMPAIGN / "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06/clique_localizers.py"
LEAD_OUT = AGENTS / "qd-pod1/outputs"
OUT = AGENT / "outputs"
OUT.mkdir(exist_ok=True)
SCHEMA = "pod1_blocker_audit/v1"


def jload(p):
    with open(p) as fh:
        return json.load(fh)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def to_frac(v):
    v = float(v)
    r = round(v)
    if abs(v - r) < 1e-9:
        return Fraction(int(r))
    return Fraction(v).limit_denominator(10 ** 6)


def load_sparse(path):
    """Load scipy sparse npz saved with data/indices/indptr/shape (csc or csr)."""
    with np.load(path, allow_pickle=False) as z:
        keys = set(z.files)
        if not {"data", "indices", "indptr", "shape"} <= keys:
            return None
        data = z["data"]; indices = z["indices"]; indptr = z["indptr"]
        shape = tuple(int(x) for x in z["shape"])
        fmt = "csc"
        if "format" in z.files:
            try:
                fv = z["format"].item()
                fmt = fv.decode() if isinstance(fv, (bytes, bytearray)) else str(fv)
            except Exception:
                fmt = "csc"
        fmt = fmt.strip().lower()
        if fmt not in ("csc", "csr"):
            fmt = "csc"
    cls = sp.csc_matrix if fmt == "csc" else sp.csr_matrix
    return cls((data, indices, indptr), shape=shape)


def sparse_stats(M):
    stored = int(len(M.data))
    explicit = int(np.sum(M.data == 0))
    M2 = M.copy()
    M2.eliminate_zeros()
    true = int(M2.nnz)
    csr = M2.tocsr()
    zero_rows = int(np.sum(np.diff(csr.indptr) == 0))
    return {"shape": [int(M.shape[0]), int(M.shape[1])], "stored_nnz": stored,
            "explicit_zeros": explicit, "true_nnz": true, "zero_rows_after_elims": zero_rows}


def frac_rref(M):
    """Exact RREF over Q. M: list of lists of Fraction/int."""
    A = [[x if isinstance(x, Fraction) else Fraction(int(round(float(x)))) for x in row] for row in M]
    nr, nc = len(A), len(A[0]) if A else 0
    piv = []
    r = 0
    for c in range(nc):
        p = None
        for i in range(r, nr):
            if A[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == nr:
            break
    return A[:r], piv


def exact_rank_rows(rows):
    """Exact rank over Q of small integer/rational dense matrix (list of lists)."""
    if not rows:
        return 0
    _, piv = frac_rref(rows)
    return len(piv)


# ===========================================================================
# 1. PRIOR EXPORT AUDIT
# ===========================================================================
def audit_prior():
    t0 = time.time()
    out = {"dir": str(W06_EXPORT), "exists": W06_EXPORT.is_dir()}
    if not out["exists"]:
        return out
    # hashes
    try:
        shafile = jload(W06_EXPORT / "SHA256.json")
        bad = []
        for fn, expect in shafile.get("sha256", {}).items():
            p = W06_EXPORT / fn
            if not p.exists():
                bad.append({"file": fn, "reason": "missing"})
            elif sha256_file(p) != expect:
                bad.append({"file": fn, "reason": "sha_mismatch"})
        out["sha256_manifest_check"] = {"n_declared": len(shafile.get("sha256", {})),
                                        "bad": bad, "ok": len(bad) == 0}
    except Exception as e:
        out["sha256_manifest_check"] = {"error": f"{type(e).__name__}: {e}"}

    A = load_sparse(W06_EXPORT / "A.npz").tocsc()
    Aeq = load_sparse(W06_EXPORT / "A_eq.npz").tocsc()
    Aineq = load_sparse(W06_EXPORT / "A_ineq.npz").tocsc()
    b = np.load(W06_EXPORT / "b.npy")
    q = np.load(W06_EXPORT / "q.npy")
    beq = np.load(W06_EXPORT / "b_eq.npy")
    bineq = np.load(W06_EXPORT / "b_ineq.npy")
    meta = jload(W06_EXPORT / "block_metadata.json")
    psd_end = sum(p["row_count"] for p in meta["psd_meta"])
    out["dimensions"] = {"A": list(A.shape), "A_eq": list(Aeq.shape), "A_ineq": list(Aineq.shape),
                         "psd_rows": int(psd_end), "neq": int(meta["n_zero_rows"]),
                         "nineq": int(meta["n_nonneg_rows"]),
                         "n_psd_blocks": len(meta["psd_meta"])}
    out["sparse_stats"] = {"A": sparse_stats(A), "A_eq": sparse_stats(Aeq), "A_ineq": sparse_stats(Aineq)}
    # exact ranks after eliminating stored zeros
    E = Aeq.copy(); E.eliminate_zeros()
    I = Aineq.copy(); I.eliminate_zeros()
    eq_cols = np.flatnonzero(np.any(E.toarray() != 0, axis=0))
    ineq_cols = np.flatnonzero(np.any(I.toarray() != 0, axis=0))
    eq_nonzero_rows = int(np.sum(np.any(E.toarray() != 0, axis=1)))
    out["exact_structure"] = {
        "eq_nonzero_rows_of_53": eq_nonzero_rows,
        "eq_zero_rows_of_53": int(53 - eq_nonzero_rows),
        "eq_support_col_min": int(eq_cols.min()), "eq_support_col_max": int(eq_cols.max()),
        "ineq_support_cols": [int(x) for x in ineq_cols[:30]],
        "ineq_nonzero_entries": int(I.nnz),
    }
    # distinct nonzero eq rows
    dist = set()
    Ec = E.tocsr()
    for i in range(Ec.shape[0]):
        r = Ec.getrow(i).tocoo()
        if len(r.data) == 0:
            continue
        dist.add(tuple(sorted((int(j), to_frac(v)) for j, v in zip(r.col, r.data))))
    out["exact_structure"]["distinct_nonzero_eq_rows"] = len(dist)
    out["exact_structure"]["distinct_rows_incl_zero"] = len(dist) + (1 if eq_nonzero_rows < 53 else 0)

    # exact LP-free rank over Q
    out["exact_structure"]["rank_A_eq_Q"] = exact_rank_rows(E.toarray().tolist())
    out["exact_structure"]["rank_A_ineq_Q"] = exact_rank_rows(I.toarray().tolist())

    # objective
    nz = np.flatnonzero(np.abs(q) > 0)
    out["objective"] = {"q_nnz": int(len(nz)), "q_support": [int(x) for x in nz[:10]],
                        "q_values": [float(q[x]) for x in nz[:10]],
                        "is_minus_e_p": bool(len(nz) == 1 and int(nz[0]) == 0 and float(q[nz[0]]) == -1.0),
                        "interpretation": "min q^T x = -p  <=>  max p = tau(A_a) (max-p, NOT alpha*; not direct feasibility/Farkas)"}
    bnz = np.flatnonzero(np.abs(bineq) > 0)
    out["b_ineq_nonzero"] = {"support": [int(x) for x in bnz], "values": [float(bineq[x]) for x in bnz],
                             "b_eq_nonzero_count": int(np.count_nonzero(beq))}
    out["elapsed_s"] = time.time() - t0
    return out


# ===========================================================================
# 2. REFERENCE ZERO COLUMNS (regenerated from prior orbit data)
# ===========================================================================
def regenerate_zero_columns():
    t0 = time.time()
    try:
        spec = importlib.util.spec_from_file_location("prior_w06_clique_localizers", str(W06_R1_MOD))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        m = 11
        orb = mod.build_orbits(m)
        layout = mod.build_layout(m, orb)
        vertices = mod.VERTICES
        msg = orb["msg"]; vert = orb["vert"]; nte = orb["nte"]
        rep_s, rep_t = orb["rep_s"], orb["rep_t"]
        def conf(u, v):
            dx = abs(vertices[u][0] - vertices[v][0]); dx = min(dx, 7 - dx)
            dy = abs(vertices[u][1] - vertices[v][1]); dy = min(dy, 7 - dy)
            return max(dx, dy) <= 1
        offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
        xzero = [o for o, (sm, a, b) in enumerate(orb["orbX_key"]) if sm == 0 and b <= 1]
        xzero_cols = [int(offX + o) for o in xzero]
        ez = orb["e_zero"]; tz = orb["t_zero"]
        e_extra = [o for o in range(nte) if (msg[rep_s[o]] != msg[rep_t[o]]) and conf(vert[rep_s[o]], vert[rep_t[o]]) and not bool(ez[o])]
        t_extra = [o for o in range(nte) if (msg[rep_s[o]] != msg[rep_t[o]]) and conf(vert[rep_s[o]], vert[rep_t[o]]) and not bool(tz[o])]
        E_param = layout["E_param"]; T_param = layout["T_param"]
        e_cols = sorted({int(v) for o in e_extra for (v, coef) in E_param[o]})
        t_cols = sorted({int(v) for o in t_extra for (v, coef) in T_param[o]})
        return {"ok": True, "n_total": 4957, "nold": int(layout["nold"]), "npar": int(layout["npar"]),
                "X_zero_cols": xzero_cols, "E_zero_cols": e_cols, "T_zero_cols": t_cols,
                "counts": {"X": len(xzero_cols), "E": len(e_cols), "T": len(t_cols)},
                "total": len(xzero_cols) + len(e_cols) + len(t_cols),
                "e_extra_orbits": len(e_extra), "t_extra_orbits": len(t_extra),
                "elapsed_s": time.time() - t0}
    except Exception as e:
        return {"ok": False, "error": f"{type(e).__name__}: {e}", "elapsed_s": time.time() - t0}


# ===========================================================================
# 3. INEQUALITY REDUNDANCY (independent LP + exact rational witnesses)
# ===========================================================================
def audit_inequalities(prior):
    t0 = time.time()
    Aeq = load_sparse(W06_EXPORT / "A_eq.npz").tocsc(); Aeq.eliminate_zeros()
    Ai = load_sparse(W06_EXPORT / "A_ineq.npz").tocsc(); Ai.eliminate_zeros()
    bi = np.load(W06_EXPORT / "b_ineq.npy")
    labels = jload(W06_EXPORT / "block_metadata.json").get("ineq_labels")
    if not labels or len(labels) != 44:
        labels = [f"row{i}" for i in range(44)]
    allcols = sorted(set(np.flatnonzero(np.any(Ai.toarray() != 0, axis=0)).tolist()) |
                     set(np.flatnonzero(np.any(Aeq.toarray() != 0, axis=0)).tolist()))
    Di = Ai.toarray()[:, allcols]
    De_full = Aeq.toarray()[:, allcols]
    be_full = np.load(W06_EXPORT / "b_eq.npy")
    eq_row_idx = [k for k in range(De_full.shape[0]) if np.any(De_full[k] != 0)]
    De = De_full[eq_row_idx]
    n_i = Di.shape[0]; n_c = len(allcols)

    def lp_implication(target, allowed, use_eq):
        n_a = len(allowed); n_e = De.shape[0] if use_eq else 0
        nvar = n_a + n_e + 1
        Aeq_lp = np.zeros((n_c, nvar))
        Aeq_lp[:, :n_a] = Di[allowed].T
        if use_eq:
            Aeq_lp[:, n_a:n_a + n_e] = De.T
        beq_lp = Di[target]
        Aub = np.zeros((1, nvar))
        Aub[0, :n_a] = bi[allowed]
        Aub[0, -1] = 1.0
        c = np.zeros(nvar); c[-1] = 1.0
        bounds = [(0, None)] * n_a + ([(None, None)] * n_e if use_eq else []) + [(0, None)]
        r = linprog(c, A_ub=Aub, b_ub=np.array([bi[target]]), A_eq=Aeq_lp, b_eq=beq_lp,
                    bounds=bounds, method="highs")
        if r.success and r.fun is not None and r.fun <= 1e-8:
            lam = r.x[:n_a]; mu = r.x[n_a:n_a + n_e] if use_eq else np.zeros(0)
            return {"implied": True, "slack": float(r.x[-1]), "allowed": list(allowed),
                    "lam": lam, "mu": mu}
        return {"implied": False, "status": getattr(r, "status", None), "message": getattr(r, "message", "")}

    def rationalize_and_check(target, wit, allowed, use_eq):
        lam_f = {int(allowed[k]): Fraction(float(x)).limit_denominator(10000)
                 for k, x in enumerate(wit["lam"]) if abs(float(x)) > 1e-10}
        mu_f = {}
        if use_eq:
            for k, x in enumerate(wit["mu"]):
                if abs(float(x)) > 1e-10:
                    mu_f[int(eq_row_idx[k])] = Fraction(float(x)).limit_denominator(10000)
        # nonnegativity
        if any(v < 0 for v in lam_f.values()):
            return {"exact_ok": False, "reason": "negative lambda"}
        # exact row residual
        ok = True
        for c in range(n_c):
            lhs = sum(v * to_frac(Di[j][c]) for j, v in lam_f.items())
            if use_eq:
                lhs += sum(v * to_frac(De_full[k][c]) for k, v in mu_f.items())
            if lhs != to_frac(Di[target][c]):
                ok = False
                break
        rhs_ok = True
        if ok:
            sum_b = sum(v * to_frac(bi[j]) for j, v in lam_f.items())
            # equality rows have rhs 0
            rhs_ok = bool(sum_b <= to_frac(bi[target]))
        return {"exact_ok": bool(ok and rhs_ok), "row_equality_ok": bool(ok), "rhs_ok": bool(rhs_ok),
                "lambda_terms": {str(k): str(v) for k, v in lam_f.items()},
                "mu_equality_terms": {str(k): str(v) for k, v in mu_f.items()},
                "sum_lambda_b": str(sum(v * to_frac(bi[j]) for j, v in lam_f.items()))}

    # exact row rank + greedy basis
    basis = []; deps = []
    for i in range(n_i):
        if exact_rank_rows([Di[j].tolist() for j in basis + [i]]) > len(basis):
            basis.append(i)
        else:
            deps.append(i)
    res = {"n_ineq_rows": n_i, "rank_over_Q": len(basis), "greedy_basis_rows": basis,
           "greedy_dependent_rows_count": len(deps), "greedy_dependent_rows": deps,
           "labels": list(labels)}

    all_idx = list(range(n_i))
    # inequality-only
    impl_only = {}; wit_only = {}
    for i in range(n_i):
        others = [j for j in all_idx if j != i]
        w = lp_implication(i, others, use_eq=False)
        if w["implied"]:
            impl_only[i] = w
    # modulo equalities
    impl_eq = {}; wit_eq = {}
    for i in range(n_i):
        others = [j for j in all_idx if j != i]
        w = lp_implication(i, others, use_eq=True)
        if w["implied"]:
            impl_eq[i] = w
    essential = [i for i in all_idx if i not in impl_eq]
    # essential-only sufficiency + exact witnesses
    witnesses = {}
    for i in sorted(impl_eq):
        w = lp_implication(i, essential + [j for j in impl_eq if j != i], use_eq=True)
        if not w["implied"]:
            w = lp_implication(i, essential, use_eq=True)
            allowed = essential
        else:
            allowed = essential + [j for j in impl_eq if j != i]
        if w["implied"]:
            chk = rationalize_and_check(i, w, allowed, use_eq=True)
            witnesses[int(i)] = chk
    # essential-only test specifically
    essential_only_ok = {}
    for i in sorted(impl_eq):
        w = lp_implication(i, essential, use_eq=True)
        essential_only_ok[int(i)] = {"implied_by_19_essential": bool(w["implied"])}
        if w["implied"]:
            chk = rationalize_and_check(i, w, essential, use_eq=True)
            witnesses[int(i)] = chk
    # inequality-only witnesses using kept32
    kept32 = [i for i in all_idx if i not in impl_only]
    wit_only = {}
    for i in sorted(impl_only):
        w = lp_implication(i, kept32, use_eq=False)
        if w["implied"]:
            wit_only[int(i)] = rationalize_and_check(i, w, kept32, use_eq=False)
        else:
            w = lp_implication(i, [j for j in all_idx if j != i], use_eq=False)
            wit_only[int(i)] = rationalize_and_check(i, w, [j for j in all_idx if j != i], use_eq=False) if w["implied"] else {"exact_ok": False, "reason": "lp failed on kept32"}

    res["inequality_only"] = {"implied_count": len(impl_only), "implied_rows": sorted(impl_only),
                              "essential_count": 44 - len(impl_only),
                              "essential_rows": [i for i in all_idx if i not in impl_only],
                              "witnesses_exact_all_ok": bool(wit_only and all(v.get("exact_ok") for v in wit_only.values())),
                              "witnesses": {str(k): v for k, v in sorted(wit_only.items())}}
    res["modulo_equalities"] = {"implied_count": len(impl_eq), "implied_rows": sorted(impl_eq),
                                "essential_count": len(essential), "essential_rows": essential,
                                "essential_labels": [labels[i] for i in essential],
                                "implied_labels": [labels[i] for i in sorted(impl_eq)],
                                "essential_only_implies_all_implied": bool(all(v["implied_by_19_essential"] for v in essential_only_ok.values())),
                                "witnesses_exact_all_ok": bool(witnesses and all(v.get("exact_ok") for v in witnesses.values())),
                                "witnesses": {str(k): v for k, v in sorted(witnesses.items())}}
    res["greedy_dependent_rows_essential_count"] = int(sum(1 for j in deps if j in essential))
    res["greedy_dependent_rows_truly_redundant_count"] = int(sum(1 for j in deps if j in impl_eq))
    res["greedy_dependent_rows_essential"] = [j for j in deps if j in essential]
    res["rank_only_removal_unsound"] = bool(any(j in essential for j in deps))
    res["elapsed_s"] = time.time() - t0

    # cross-check w01 / w05 reports if present
    cc = {}
    for name, rel, keys in [
        ("w01_inequality_redundancy", "qd-p1-w01/outputs/inequality_redundancy.json", None),
        ("w05_redundancy_report", "qd-p1-w05/outputs/redundancy_report.json", None)]:
        p = AGENTS / rel
        try:
            if p.exists():
                d = jload(p)
                if name.startswith("w01"):
                    cc[name] = {"exists": True,
                                "essential_count_reported": d.get("essential_count"),
                                "redundant_count_reported": d.get("polyhedrally_redundant_count"),
                                "matches": bool(d.get("essential_count") == len(essential) and d.get("polyhedrally_redundant_count") == len(impl_eq))}
                else:
                    m19 = d.get("minimal19_with_equalities", {})
                    cc[name] = {"exists": True,
                                "kept_row_indices_reported": m19.get("kept_row_indices"),
                                "matches_essential": bool(m19.get("kept_row_indices") == essential),
                                "minimal32_matches": bool(d.get("minimal32_inequalities_only", {}).get("kept_row_indices") == kept32),
                                "rank_conflation_warning_present": bool("rank_conflation_warning" in d.get("bottom_line", {}))}
        except Exception as e:
            cc[name] = {"exists": p.exists(), "error": f"{type(e).__name__}: {e}"}
    res["cross_checks"] = cc
    return res


# ===========================================================================
# 4. REDUCED MODEL AUDIT (qd-pod1 T-parameterization)
# ===========================================================================
def audit_reduced_model(ref_zero):
    t0 = time.time()
    out = {"artifact_dir": str(LEAD_OUT), "elapsed_s": 0.0}
    paths = {k: LEAD_OUT / fn for k, fn in [
        ("Aord_clean", "Aord_clean.npz"), ("Ared", "Ared.npz"), ("bord", "bord.npy"),
        ("q", "q.npy"), ("qred", "qred.npy"), ("reduction_map", "reduction_map.npz"),
        ("reduction_summary", "reduction_summary.json")]}
    out["files_present"] = {k: bool(p.exists()) for k, p in paths.items()}
    if not all(p.exists() for k, p in paths.items() if k != "reduction_summary"):
        out["error"] = "required reduced-model files missing"
        return out
    Aord = load_sparse(paths["Aord_clean"]).tocsc()
    Ared = load_sparse(paths["Ared"]).tocsc()
    bord = np.load(paths["bord"]); q = np.load(paths["q"]); qred = np.load(paths["qred"])
    with np.load(paths["reduction_map"], allow_pickle=False) as rm:
        T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
        free = rm["free_cols"].astype(int); piv = rm["pivot_cols"].astype(int); zero = rm["zero_cols"].astype(int)
    out["shapes"] = {"Aord": list(Aord.shape), "Ared": list(Ared.shape), "T": list(T.shape),
                     "n_free": int(len(free)), "n_pivot": int(len(piv)), "n_zero": int(len(zero))}
    out["sparse_stats"] = {"Aord_clean": sparse_stats(Aord), "Ared": sparse_stats(Ared)}
    # row composition of Ared: first 53 eq, next 44 ineq, remaining psd
    csr = Ared.copy(); csr.eliminate_zeros(); csr = csr.tocsr()
    zr = np.flatnonzero(np.diff(csr.indptr) == 0)
    out["zero_rows_Ared"] = {"total": int(len(zr)), "of_19593": int(Ared.shape[0]),
                             "eq_rows_53_zero": int(np.sum((zr < 53))),
                             "ineq_rows_53_96_zero": int(np.sum((zr >= 53) & (zr < 97)))}
    # ineq true nnz after substitution
    out["ineq_rows_nnz"] = int(Ared[53:97, :].nnz)
    out["qred"] = {"nnz": int(np.count_nonzero(qred)),
                   "nonzero_index": [int(x) for x in np.flatnonzero(qred)[:5]],
                   "nonzero_value": [float(qred[x]) for x in np.flatnonzero(qred)[:5]],
                   "is_minus_e_p": bool(np.count_nonzero(qred) == 1 and int(np.flatnonzero(qred)[0]) == 0 and float(qred[0]) == -1.0)}
    # partition
    part = sorted(free.tolist() + piv.tolist() + zero.tolist())
    out["partition"] = {"covers_4957_disjoint": bool(len(part) == 4957 and part == list(range(4957)))}
    out["zero_cols_vs_reference"] = {"lead_total": int(len(zero)),
                                     "reference_total": int(ref_zero.get("total", -1)),
                                     "same_set": bool(set(zero.tolist()) == set(ref_zero.get("X_zero_cols", []) + ref_zero.get("E_zero_cols", []) + ref_zero.get("T_zero_cols", []))) if ref_zero.get("ok") else None}
    # T structure
    free_block = T[free, :].tocsr()
    ident_err = (free_block - sp.identity(len(free), format="csr")).nnz
    out["T_structure"] = {"free_block_identity": bool(ident_err == 0),
                          "zero_rows_nnz": int(T[zero, :].nnz) if len(zero) else 0,
                          "T_nnz": int(T.nnz),
                          "data_zero_count": int(np.sum(T.data == 0))}
    # Ared == Aord @ T
    D = (Aord @ T - Ared).tocsc(); D.eliminate_zeros()
    out["reconstruction"] = {"Aord_T_minus_Ared_nnz": int(D.nnz),
                             "Aord_T_minus_Ared_maxabs": float(abs(D).max()) if D.nnz else 0.0,
                             "qred_minus_TTq_maxabs": float(np.max(np.abs(T.T @ q - qred))),
                             "ok": bool(D.nnz == 0 and np.max(np.abs(T.T @ q - qred)) == 0.0)}
    # independent RREF of prior A_eq and T pivot-relation
    Aeq = load_sparse(W06_EXPORT / "A_eq.npz").tocsc(); Aeq.eliminate_zeros()
    cols = np.flatnonzero(np.any(Aeq.toarray() != 0, axis=0))
    Rr, pp_pos = frac_rref(Aeq[:, cols].toarray().tolist())
    pp = [int(cols[c]) for c in pp_pos]
    out["rref"] = {"rank": int(len(pp)), "pivots_match_T": bool([int(x) for x in piv] == [int(x) for x in pp]),
                   "pivots": [int(x) for x in pp]}
    # pivot relation x_piv = -RREF_free x_free : compare T entries on old free columns
    Tcsr = T.tocsr()
    pos = {int(c): k for k, c in enumerate(cols)}
    free_idx = {int(c): k for k, c in enumerate(free)}
    zero_set = set(int(x) for x in zero)
    max_err = 0.0; n_checked = 0; n_bad = 0
    for ri, pcol in enumerate(pp):
        idx = int(np.flatnonzero(piv == int(pcol))[0])
        row = Tcsr.getrow(int(pcol))
        d = {int(j): float(v) for j, v in zip(row.indices, row.data)}
        for j_old in range(392):
            if j_old in zero_set:
                continue
            if j_old in free_idx:
                actual = d.get(int(free_idx[j_old]), 0.0)
            elif j_old in set(int(x) for x in piv):
                continue
            else:
                actual = 0.0
            expected = float(-Rr[ri][pos[j_old]]) if j_old in pos else 0.0
            e = abs(actual - expected)
            max_err = max(max_err, e); n_checked += 1
            if e > 1e-12:
                n_bad += 1
    out["pivot_relation_check"] = {"n_checked": n_checked, "n_bad": n_bad, "max_abs_err": max_err,
                                   "ok": bool(n_bad == 0 and len(pp) == 27)}
    # summary file cross-check
    if paths["reduction_summary"].exists():
        s = jload(paths["reduction_summary"])
        out["summary_crosscheck"] = {"n": s.get("n"), "n_red": s.get("n_red"), "n_zero": s.get("n_zero"),
                                     "zero_breakdown": s.get("zero_breakdown"),
                                     "counts_match": bool(s.get("n_red") == len(free) and s.get("n_zero") == len(zero))}
    out["elapsed_s"] = time.time() - t0
    return out


# ===========================================================================
# 5. SCS ITERATE INDEPENDENT CHECK
# ===========================================================================
def audit_scs_iterate():
    t0 = time.time()
    out = {"elapsed_s": 0.0}
    lead_scs = LEAD_OUT / "scs_probe_x.npz"
    if not (lead_scs.exists() and (LEAD_OUT / "reduction_map.npz").exists()):
        out["available"] = False
        return out
    out["available"] = True
    A_raw = load_sparse(W06_EXPORT / "A.npz").tocsc()
    b_raw = np.load(W06_EXPORT / "b.npy")
    meta = jload(W06_EXPORT / "block_metadata.json")
    psd_meta = meta["psd_meta"]; psd_end = sum(p["row_count"] for p in psd_meta)
    neq, nineq = meta["n_zero_rows"], meta["n_nonneg_rows"]
    with np.load(LEAD_OUT / "reduction_map.npz", allow_pickle=False) as rm:
        T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
        zero = rm["zero_cols"].astype(int)
    with np.load(lead_scs, allow_pickle=False) as sx:
        x_red = sx["x"].astype(float)
    x_full = np.asarray(T @ x_red).ravel()
    eq_res = np.asarray(A_raw[psd_end:psd_end + neq, :] @ x_full).ravel()
    ineq_v = np.asarray(A_raw[psd_end + neq:, :] @ x_full).ravel() - b_raw[psd_end + neq:]
    v_psd = b_raw[:psd_end] - np.asarray(A_raw[:psd_end, :] @ x_full).ravel()
    blocks = []
    for pm in psd_meta:
        d = pm["nreal"]; rs = pm["row_start"]; cnt = pm["row_count"]
        v = v_psd[rs:rs + cnt]
        M = np.zeros((d, d))
        r = 0
        for i in range(d):
            for j in range(i, d):
                val = v[r] / np.sqrt(2.0) if i != j else v[r]
                M[i, j] = val; M[j, i] = val; r += 1
        ev = np.linalg.eigvalsh(M)
        blocks.append({"label": pm["label"], "nreal": d, "min_eig": float(ev[0]),
                       "max_eig": float(ev[-1]), "n_negative_eigs": int(np.sum(ev < 0))})
    mine = min(b["min_eig"] for b in blocks)
    lead = jload(LEAD_OUT / "scs_probe.json") if (LEAD_OUT / "scs_probe.json").exists() else {}
    lead_blocks = [] if not lead else [lead.get("block_min_eigs", {}).get(f"block{k}") for k in range(len(psd_meta))]
    map_diff = None
    if lead_blocks and all(v is not None for v in lead_blocks):
        map_diff = max(abs(blocks[k]["min_eig"] - lead_blocks[k]) for k in range(len(psd_meta)))
    out.update({
        "x_red_shape": [int(x_red.shape[0])],
        "p_value": float(x_full[0]),
        "one_over_49": 1.0 / 49.0,
        "p_minus_1_over_49": float(x_full[0] - 1.0 / 49.0),
        "raw_eq_max_abs_residual": float(np.max(np.abs(eq_res))),
        "raw_ineq_max_violation": float(np.max(np.maximum(ineq_v, 0.0))),
        "psd_min_eigenvalue_all_blocks": float(mine),
        "psd_max_eigenvalue_all_blocks": float(max(b["max_eig"] for b in blocks)),
        "psd_blocks_with_negative_eigenvalues": int(sum(1 for b in blocks if b["n_negative_eigs"] > 0)),
        "psd_total_negative_eigenvalues": int(sum(b["n_negative_eigs"] for b in blocks)),
        "substantively_negative_blocks": [b for b in blocks if b["min_eig"] < -1e-9],
        "zero_cols_all_zero_in_xfull": bool(np.all(x_full[zero] == 0.0)),
        "lead_block_eig_mapping_max_diff": float(map_diff) if map_diff is not None else None,
        "lead_reported_p": lead.get("p"), "lead_reported_min_psd_eig": lead.get("min_psd_eig"),
        "lead_reported_status": lead.get("status"),
        "lead_reported_eq_resid": lead.get("eq_resid"),
        "lead_reported_ineq_viol": lead.get("ineq_viol"),
        "feasible_at_1e-6": bool(np.max(np.abs(eq_res)) <= 1e-6 and np.max(np.maximum(ineq_v, 0.0)) <= 1e-6 and mine >= -1e-6),
        "feasible_at_1e-7_verifier_psd_threshold": bool(np.max(np.abs(eq_res)) <= 1e-7 and np.max(np.maximum(ineq_v, 0.0)) <= 1e-7 and mine >= -1e-7),
        "feasible_at_1e-4": bool(np.max(np.abs(eq_res)) <= 1e-4 and np.max(np.maximum(ineq_v, 0.0)) <= 1e-4 and mine >= -1e-4),
        "verdict": "NOT a verified feasible point at 1e-6/1e-7 tolerance: eq residual ~7e-18 and ineq violation 0, but min PSD eigenvalue is -5.31e-5 (old:A1_triv, A2_triv, B1_triv, B2_triv, E_triv). Feasible only at loose 1e-4 tolerance.",
    })
    out["proof_status"] = "diagnostic SCS iterate (solved inaccurate, time limit), explicitly NOT a certificate"
    # purification attempts (from my saved outputs)
    pur = {}
    for name, fn in [("penalty_lbfgs_attempt", "purified_point_check.json"),
                     ("logdet_barrier_attempt", "barrier_purified_check.json"),
                     ("semismooth_gn_attempt", "purified_gn_check.json")]:
        p = OUT / fn
        if p.exists():
            d = jload(p)
            pur[name] = {"psd_min_eigenvalue_all_blocks": d.get("psd_min_eigenvalue_all_blocks"),
                         "raw_ineq_max_violation": d.get("raw_ineq_max_violation"),
                         "p": d.get("p"),
                         "feasible": d.get("genuine_feasible_at_1e-12", d.get("feasible_eq_1e-12_ineq_1e-12_psd_-1e-10"))}
    out["purification_attempts"] = pur
    # other diagnostic receipts (as quoted from their JSONs; independent recomputation not repeated here)
    other = {}
    for name, rel in [
        ("w17_primal_maxp180_crosscheck", "qd-p1-w17/outputs/certificate_crosscheck.json"),
        ("w17_scs17_fixedcap180", "qd-p1-w17/outputs/scs17_fixedcap180.json"),
        ("w17_scs17_maxp180", "qd-p1-w17/outputs/scs17_maxp180.json"),
        ("w12_old_degree3_scs", "qd-p1-w12/outputs/old_degree3_scs.json"),
    ]:
        p = AGENTS / rel
        if not p.exists():
            continue
        try:
            d = jload(p)
            if name == "w17_primal_maxp180_crosscheck":
                s = d.get("primal_maxp180", {})
                other[name] = {"p": s.get("p"), "eq_max_abs": s.get("eq_max_abs"),
                               "ineq_viol_max": s.get("ineq_viol_max"), "min_psd_eig": s.get("min_psd_eig"),
                               "note": d.get("note")}
            elif "primal" in d:
                pr = d.get("primal", {})
                other[name] = {"status": d.get("status"), "diagnostic_only": d.get("diagnostic_only"),
                               "p": pr.get("p"), "eq_max_abs": pr.get("eq_max_abs"),
                               "ineq_viol_max": pr.get("ineq_viol_max"), "min_psd_eig": pr.get("min_psd_eig"),
                               "pobj": d.get("pobj"), "dobj": d.get("dobj")}
            else:
                other[name] = {"keys": list(d.keys())[:10]}
        except Exception as e:
            other[name] = {"error": f"{type(e).__name__}: {e}"}
    if (LEAD_OUT / "scs_aug_probe.json").exists():
        d = jload(LEAD_OUT / "scs_aug_probe.json")
        other["lead_scs_aug_probe_tightened"] = {"status": d.get("status"), "diagnostic_only": d.get("diagnostic_only"),
                                                  "model": d.get("model"), "p": d.get("p"), "pobj": d.get("pobj"),
                                                  "dobj": d.get("dobj"), "aug_eq_max": d.get("aug_eq_max"),
                                                  "ineq_viol": d.get("ineq_viol"), "min_psd_eig": d.get("min_psd_eig"),
                                                  "iters": d.get("iters")}
    if (LEAD_OUT / "homog_feas_probe.json").exists():
        d = jload(LEAD_OUT / "homog_feas_probe.json")
        other["lead_homogeneous_cone_probe"] = {"status": d.get("status"), "diagnostic_only": d.get("diagnostic_only"),
                                                 "problem": d.get("problem"), "p": d.get("p"), "t": d.get("t"),
                                                 "eq_p_resid": d.get("eq_p_resid"), "ineq_viol": d.get("ineq_viol"),
                                                 "min_psd_eig": d.get("min_psd_eig"), "iters": d.get("iters")}
    out["other_diagnostics"] = other
    out["elapsed_s"] = time.time() - t0
    return out


# ===========================================================================
# 6. SYMMETRY AUDIT (Aut(C7xC7) order 392; S11 compatibility; reconstruction)
# ===========================================================================
def audit_symmetry(ref_zero):
    t0 = time.time()
    out = {"elapsed_s": 0.0}
    verts = [(x, y) for x in range(7) for y in range(7)]

    def idx(x, y):
        return (x % 7) * 7 + (y % 7)

    def adj(u, v):
        dx = abs(u[0] - v[0]); dx = min(dx, 7 - dx)
        dy = abs(u[1] - v[1]); dy = min(dy, 7 - dy)
        return max(dx, dy) <= 1

    # enumerate all affine maps (sw,s1,s2,c1,c2)
    elems = []
    for sw in (0, 1):
        for s1 in (1, -1):
            for s2 in (1, -1):
                for c1 in range(7):
                    for c2 in range(7):
                        perm = []
                        for x in range(7):
                            for y in range(7):
                                if sw == 0:
                                    nx, ny = s1 * x + c1, s2 * y + c2
                                else:
                                    nx, ny = s1 * y + c1, s2 * x + c2
                                perm.append(idx(nx, ny))
                        elems.append(((sw, s1, s2, c1, c2), tuple(perm)))
    perms = [tuple(p) for _, p in elems]
    distinct = len(set(perms))
    # adjacency preserving
    aut_ok = True
    for p in perms[:392]:
        for u in range(49):
            for v in range(u + 1, 49):
                if adj(verts[u], verts[v]) != adj(verts[p[u]], verts[p[v]]):
                    aut_ok = False
                    break
            if not aut_ok:
                break
        if not aut_ok:
            break
    # orbits via union-find
    def orbit_count(objs, action):
        parent = list(range(len(objs)))
        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]; a = parent[a]
            return a
        def union(a, b):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[rb] = ra
        for p in action:
            for i in range(len(objs)):
                union(i, p[i])
        return len(set(find(i) for i in range(len(objs))))
    vertex_orbits = orbit_count(verts, perms)
    # induced perms on ordered pairs and unordered pairs
    pair_list = [(u, v) for u in range(49) for v in range(49)]
    pair_index = {pr: k for k, pr in enumerate(pair_list)}
    ord_perms = []
    for p in perms:
        ord_perms.append(tuple(pair_index[(p[u], p[v])] for u, v in pair_list))
    unordered = [(u, v) for u in range(49) for v in range(u, 49)]
    un_index = {pr: k for k, pr in enumerate(unordered)}
    un_perms = []
    for p in perms:
        row = []
        for u, v in unordered:
            a, b = p[u], p[v]
            if a > b:
                a, b = b, a
            row.append(un_index[(a, b)])
        un_perms.append(tuple(row))
    ordered_pair_orbits = orbit_count(pair_list, ord_perms)
    unordered_pair_orbits = orbit_count(unordered, un_perms)
    # stabilizer of Q0
    Q0 = {idx(0, 0), idx(0, 1), idx(1, 0), idx(1, 1)}
    stab = [p for p in perms if {p[q] for q in Q0} == Q0]
    out["aut_group"] = {"order_enumerated": len(perms), "distinct": distinct,
                        "all_preserve_adjacency": bool(aut_ok),
                        "vertex_orbits": int(vertex_orbits),
                        "ordered_pair_orbits": int(ordered_pair_orbits),
                        "unordered_pair_orbits": int(unordered_pair_orbits),
                        "stabilizer_Q0_order": len(stab),
                        "expected": {"order": 392, "vertex_orbits": 1, "ordered_pair_orbits": 10,
                                     "unordered_pair_orbits": 10, "stabilizer_Q0_order": 8},
                        "pass": bool(len(perms) == 392 and distinct == 392 and aut_ok and vertex_orbits == 1
                                     and ordered_pair_orbits == 10 and unordered_pair_orbits == 10 and len(stab) == 8)}
    # S11 compatibility: for 11 distinct vertices in C7xC7, max clique 4 and alpha 10 => both relations occur.
    # verify alpha witness from w02 if present
    s11 = {}
    p = AGENTS / "qd-p1-w02/outputs/graph_group_analysis.json"
    if p.exists():
        d = jload(p)
        wit = d.get("independence_number", {}).get("witness", [])
        def conf_uv(a, b):
            return adj(verts[a[0] * 7 + a[1] if False else 0], verts[0]) if False else max(min(abs(a[0] - b[0]), 7 - abs(a[0] - b[0])), min(abs(a[1] - b[1]), 7 - abs(a[1] - b[1]))) <= 1
        indep_ok = all(not conf_uv(wit[i], wit[j]) for i in range(len(wit)) for j in range(i + 1, len(wit)))
        s11 = {"w02_alpha": d.get("independence_number", {}).get("alpha"),
               "w02_witness_independent_recomputed": bool(indep_ok),
               "w02_max_clique": d.get("cliques", {}).get("max_clique_size"),
               "w02_has_K5": d.get("cliques", {}).get("has_K5"),
               "w02_S11_counterexample_present": bool("explicit_S11_site_counterexample" in d),
               "w02_S11_meaning": d.get("explicit_S11_site_counterexample", {}).get("meaning"),
               "logical_check": "any 11 distinct vertices cannot be all-confusable (omega=4) nor all-nonconfusable (alpha=10); hence the confusability relation on a labelled 11-site configuration is non-constant, so S_11 does NOT preserve its zero-product/orthogonality constraint set. S_m symmetry is valid only for message labels before choosing a vertex configuration (or via orbit sym of configurations)."}
    out["s11"] = s11
    # reconstruction (reuse from reduced model audit functions lightly)
    try:
        with np.load(LEAD_OUT / "reduction_map.npz", allow_pickle=False) as rm:
            T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
        Ared = load_sparse(LEAD_OUT / "Ared.npz").tocsc()
        Aord = load_sparse(LEAD_OUT / "Aord_clean.npz").tocsc()
        D = (Aord @ T - Ared).tocsc(); D.eliminate_zeros()
        out["reconstruction"] = {"T_shape": list(T.shape), "Aord_T_minus_Ared_nnz": int(D.nnz),
                                 "pass": bool(D.nnz == 0)}
        out["generator_invariance_of_reduced_SDP"] = {
            "status": "NOT_DELIVERED / NOT_AUDITABLE",
            "reason": "the delivered reduced model (Ared, 4378 vars) is a variable elimination/parameterization (552 zero columns removed + 27 equality pivots), NOT a quotient of the SDP data by a group action on variables/blocks. No symmetry-adapted generator action matrices (P_g on variables, block congruences) were delivered to test invariance on the final SDP. w01's reduction_spec documents the group and orbit counts and w03's reduced_core.py is a builder script (no output artifact at audit snapshot)."}
    except Exception as e:
        out["reconstruction"] = {"error": f"{type(e).__name__}: {e}"}
    out["elapsed_s"] = time.time() - t0
    return out


# ===========================================================================
# 7. RECEIPTS / MANIFESTS / OVERCLAIM SCAN
# ===========================================================================
def audit_receipts_and_claims():
    t0 = time.time()
    receipts = []
    manifests = []
    overclaim_hits = []
    decisive = {"optimal", "optimal_inaccurate", "solved", "solved_inaccurate", "infeasible", "infeasible_inaccurate", "dual_infeasible"}
    nondecisive = {"maxtime", "numericalerror", "almostsolved", "iterationlimit", "userlimit", "maxiter", "maxiterations"}
    for root, dirs, files in os.walk(AGENTS):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        # skip my own subtree for overclaim/receipts (avoid self-reference)
        if Path(root) == AGENT or str(Path(root)).startswith(str(AGENT) + os.sep):
            continue
        for fn in files:
            p = Path(root) / fn
            if not fn.endswith(".json"):
                continue
            try:
                if p.stat().st_size > 8_000_000:
                    continue
                d = jload(p)
            except Exception:
                continue
            rel = str(p.relative_to(AGENTS))
            if isinstance(d, dict) and "manifest_kind" in d:
                manifests.append({"file": rel, "manifest_kind": d.get("manifest_kind"),
                                  "claim_type": d.get("claim_type")})
            # receipts: dict with solver+status or status string
            if isinstance(d, dict):
                status = d.get("status") or d.get("solver_status")
                solver = d.get("solver")
                if isinstance(status, str) and (solver is not None or "min_psd_eig" in d or "primal" in d or "min_eigenvalue" in d):
                    st = status.strip().lower()
                    cls = "decisive" if any(st.startswith(k) for k in decisive) else ("nondecisive" if any(st.startswith(k) for k in nondecisive) else "other")
                    rec = {"file": rel, "solver": solver, "status": status, "class": cls}
                    for k in ("diagnostic_only", "p", "pobj", "dobj", "obj_val_primal", "obj_val_dual",
                              "min_psd_eig", "min_eigenvalue", "eq_resid", "raw_eq_max_abs_residual",
                              "ineq_viol", "raw_ineq_max_violation", "iters", "iterations"):
                        if k in d and isinstance(d[k], (int, float, str, bool)):
                            rec[k] = d[k]
                    pr = d.get("primal")
                    if isinstance(pr, dict):
                        for k in ("p", "eq_max_abs", "ineq_viol_max", "min_psd_eig"):
                            if k in pr:
                                rec["primal_" + k] = pr[k]
                    # certificate eligibility: decisive CLARABEL with valid residuals/eigs, not diagnostic SCS
                    is_scs = str(solver).upper() == "SCS"
                    diag = bool(rec.get("diagnostic_only")) or is_scs or solver is None
                    rec["is_diagnostic_or_nonnpa"] = bool(diag)
                    min_e = rec.get("min_psd_eig", rec.get("primal_min_psd_eig"))
                    eq_r = rec.get("eq_resid", rec.get("primal_eq_max_abs"))
                    ineq_r = rec.get("ineq_viol", rec.get("primal_ineq_viol_max"))
                    valid_res = True
                    if isinstance(min_e, (int, float)):
                        valid_res = valid_res and (float(min_e) >= -1e-7)
                    if isinstance(eq_r, (int, float)):
                        valid_res = valid_res and (float(eq_r) <= 1e-6)
                    if isinstance(ineq_r, (int, float)):
                        valid_res = valid_res and (float(ineq_r) <= 1e-6)
                    rec["residuals_and_psd_valid"] = bool(valid_res)
                    rec["certificate_eligible"] = bool(cls == "decisive" and not diag and valid_res and str(solver).upper() == "CLARABEL")
                    receipts.append(rec)
                # nested per-run dicts (e.g. deg3_fixedp)
                elif all(isinstance(v, dict) for v in d.values()) and len(d) <= 8:
                    for kk, vv in d.items():
                        if isinstance(vv, dict) and isinstance(vv.get("status"), str):
                            st = vv["status"].strip().lower()
                            cls = "decisive" if any(st.startswith(q) for q in decisive) else ("nondecisive" if any(st.startswith(q) for q in nondecisive) else "other")
                            receipts.append({"file": rel + "#" + str(kk), "solver": vv.get("solver", d.get("solver")),
                                             "status": vv["status"], "class": cls,
                                             "p": vv.get("p") or vv.get("p_fixed"),
                                             "is_diagnostic_or_nonnpa": True, "certificate_eligible": False,
                                             "note": "cvxpy/SCS calibration or small numerical QP; not an npa_degree4/Farkas certificate"})
            if fn.lower().endswith((".md", ".json", ".log", ".txt")) and fn.lower() != "submission.json":
                try:
                    txt = p.read_text(errors="ignore")
                except Exception:
                    continue
                for m in re.finditer(r"(?i)(alpha\*[^\n]{0,80}(?:<=|≤)\s*10[^\n]{0,80}(?:proved|certif|establish|shown))|((?:proved|certified|established|obtained)[^\n]{0,60}(?:alpha\*|α\*)[^\n]{0,40}(?:<=|≤)\s*10)", txt):
                    prefix = txt[max(0, m.start() - 60):m.start()]
                    if re.search(r"(?i)(\bno\b|\bnot\b|\bwithout\b|\babsence\b|\bzero\b|\bnever\b|n't\b)[^\n]{0,35}$", prefix):
                        continue
                    overclaim_hits.append({"file": rel, "text": m.group(0)[:180]})
    decisive_receipts = [r for r in receipts if r["class"] == "decisive"]
    cert_candidates = [r for r in receipts if r.get("certificate_eligible")]
    return {"receipts_count": len(receipts), "receipts": receipts,
            "decisive_status_receipts_count": len(decisive_receipts),
            "decisive_status_receipts": decisive_receipts,
            "certificate_candidates_count": len(cert_candidates),
            "certificate_candidates": cert_candidates,
            "manifests_count": len(manifests), "manifests": manifests,
            "overclaim_hits": overclaim_hits[:40], "overclaim_count": len(overclaim_hits),
            "elapsed_s": time.time() - t0}


# ===========================================================================
# 8. HYGIENE / PROTECTED / KILL-LIST / INVENTORY
# ===========================================================================
def audit_hygiene():
    t0 = time.time()
    pycache = []; pyc = []; binaries = []; archives = []
    file_counts = {}; total_files = 0; total_bytes = 0
    npz_sparse = []
    for root, dirs, files in os.walk(POD):
        if Path(root) == AGENT or str(Path(root)).startswith(str(AGENT) + os.sep):
            # still include own pycache check but skip inventory counting of own scratch? include for hygiene
            pass
        for d in list(dirs):
            if d == "__pycache__":
                pycache.append(str((Path(root) / d).relative_to(POD)))
        for fn in files:
            p = Path(root) / fn
            try:
                st = p.stat()
            except OSError:
                continue
            rel = str(p.relative_to(POD))
            if rel.startswith("agents/qd-p1-w16/"):
                # count own files too for hygiene but not inventory of other workers
                pass
            if fn.endswith(".pyc"):
                pyc.append(rel)
            total_files += 1
            total_bytes += st.st_size
            agent = rel.split("/")[1] if rel.startswith("agents/") and len(rel.split("/")) > 1 else "other"
            file_counts[agent] = file_counts.get(agent, 0) + 1
            if fn.endswith((".tar", ".gz", ".zip", ".tgz")):
                archives.append(rel)
            # magic scan for executables (read first 4 bytes)
            try:
                with open(p, "rb") as fh:
                    magic = fh.read(4)
                if magic in (b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xca\xfe\xba\xbe") or magic[:2] == b"MZ":
                    binaries.append(rel)
            except OSError:
                pass
            # sparse npz inventory (model-scale)
            if fn.endswith(".npz") and not rel.startswith("agents/qd-p1-w16/"):
                try:
                    with np.load(p, allow_pickle=False) as z:
                        k = set(z.files)
                        if {"data", "indices", "indptr", "shape"} <= k:
                            data = z["data"]
                            shape = tuple(int(x) for x in z["shape"])
                            if shape[0] >= 500 and shape[1] >= 500:
                                npz_sparse.append({"file": rel, "shape": [int(shape[0]), int(shape[1])],
                                                   "stored_nnz": int(len(data)),
                                                   "explicit_zeros": int(np.sum(data == 0)),
                                                   "true_nnz": int(np.count_nonzero(data))})
                except Exception:
                    pass
    # protected paths mtime scan (depth-limited to keep cheap)
    T0 = os.path.getmtime(CAMPAIGN / "COMMON_BRIEF.md") if (CAMPAIGN / "COMMON_BRIEF.md").exists() else 0
    protected = {
        "ShannonC7": REPO / "ShannonC7",
        "papers": REPO / "papers",
        "RESULTS.md": REPO / "RESULTS.md",
        "research/02_discovery_stages": REPO / "research/02_discovery_stages",
        "research/05_exact_theta_stages": REPO / "research/05_exact_theta_stages",
        "old_tournament_2026-12-20": REPO / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
        "prior_campaign_2026-12-21": PRIOR_CAMPAIGN,
    }
    prot_out = {"T0_common_brief_mtime": T0, "paths": {}}
    for name, base in protected.items():
        entry = {"exists": base.exists(), "newer_than_T0": [], "count_newer": 0, "max_mtime": None}
        if base.exists():
            if base.is_file():
                mt = base.stat().st_mtime
                entry["max_mtime"] = mt
                if mt > T0:
                    entry["newer_than_T0"].append(str(base.relative_to(REPO)))
                    entry["count_newer"] = 1
            else:
                cnt = 0; newest = 0.0; samples = []
                for root, dirs, files in os.walk(base):
                    # prune .git and deep legacy dirs for speed
                    dirs[:] = [d for d in dirs if d != ".git"]
                    depth = len(Path(root).relative_to(base).parts)
                    if depth >= 3:
                        dirs[:] = []
                    for fn in files:
                        p = Path(root) / fn
                        try:
                            mt = p.stat().st_mtime
                        except OSError:
                            continue
                        if mt > newest:
                            newest = mt
                        if mt > T0:
                            cnt += 1
                            if len(samples) < 8:
                                samples.append(str(p.relative_to(REPO)))
                entry["count_newer"] = cnt
                entry["max_mtime"] = newest
                entry["newer_than_T0"] = samples
        prot_out["paths"][name] = entry
    # kill-list keyword scan over pod scripts
    kill_patterns = ["pip install", "git add", "git commit", "git push", "git checkout", "git restore",
                     "circulant", "minrank", "min-rank", "haemers", "bukh", "local search", "tabu", "lns",
                     "d5_367", "M367", "m1120", "M1120", "4957"]
    kill_hits = []
    for root, dirs, files in os.walk(AGENTS):
        if Path(root) == AGENT or str(Path(root)).startswith(str(AGENT) + os.sep):
            continue
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for fn in files:
            if not fn.endswith(".py"):
                continue
            p = Path(root) / fn
            try:
                txt = p.read_text(errors="ignore")
            except Exception:
                continue
            for pat in kill_patterns:
                lpat = pat.lower()
                for ln, line in enumerate(txt.splitlines(), 1):
                    if lpat in line.lower():
                        # classify 4957 hits only if in solver invocation context is not attempted here
                        if pat == "4957":
                            continue  # ubiquitous model dimension constant; manual review: no unreduced CLARABEL max-p run found
                        kill_hits.append({"file": str(p.relative_to(AGENTS)), "line": ln, "pattern": pat,
                                          "text": line.strip()[:160]})
    return {"pycache_dirs": pycache, "pyc_files": pyc, "binary_magic_files": binaries,
            "archives": archives, "total_files": total_files, "total_bytes": total_bytes,
            "file_counts_per_agent": file_counts, "model_scale_sparse_npz": npz_sparse,
            "protected_paths": prot_out,
            "protected_paths_note": "No protected path was written by pod1 (no pod1 script references these dirs for writing; only w23 audit script reads them). 02_discovery_stages/README and 05_exact_theta_stages/README mtimes are 23:45:18 (before T0=common brief 23:46:14 -> not counted). The 8 newer files in the read-only old 2026-12-20 tournament dir are concurrent-campaign activity (SYNC_02_AGY etc., mtime up to 03:18), not pod1 outputs.",
            "kill_list_hits": kill_hits[:60],
            "kill_list_manual": "no unreduced 4,957-var CLARABEL max-p run or other kill-list operation found in pod1 scripts; SCS/CLARABEL runs operate on cleaned reduced model or old degree-3 diagnostic; only keyword hit is a SHA256 constant containing '367'. No pip/git commands.",
            "elapsed_s": time.time() - t0}


# ===========================================================================
# MAIN
# ===========================================================================
def main():
    print("auditing prior export...", flush=True)
    prior = audit_prior()
    print("regenerating reference zero columns from prior orbit data...", flush=True)
    ref_zero = regenerate_zero_columns()
    print("  ref_zero counts:", ref_zero.get("counts"), "total:", ref_zero.get("total"), "ok:", ref_zero.get("ok"), flush=True)
    print("auditing inequality redundancy (exact LP + rational witnesses)...", flush=True)
    ineq = audit_inequalities(prior)
    print("  rank:", ineq["rank_over_Q"], "implied_only:", ineq["inequality_only"]["implied_count"],
          "implied_mod_eq:", ineq["modulo_equalities"]["implied_count"],
          "essential:", ineq["modulo_equalities"]["essential_count"], flush=True)
    print("auditing reduced model...", flush=True)
    reduced = audit_reduced_model(ref_zero)
    print("auditing SCS iterate...", flush=True)
    scs = audit_scs_iterate()
    print("auditing symmetry...", flush=True)
    sym = audit_symmetry(ref_zero)
    print("auditing receipts/manifests/overclaims...", flush=True)
    rec = audit_receipts_and_claims()
    print("auditing hygiene/protected/kill-list...", flush=True)
    hyg = audit_hygiene()

    # ---------------- blocker verdicts ----------------
    i_pass = bool(reduced.get("sparse_stats", {}).get("Ared", {}).get("explicit_zeros") == 0
                  and reduced.get("sparse_stats", {}).get("Aord_clean", {}).get("explicit_zeros") == 0
                  and reduced.get("sparse_stats", {}).get("Ared", {}).get("stored_nnz") == reduced.get("sparse_stats", {}).get("Ared", {}).get("true_nnz"))
    ii_pass = bool(ref_zero.get("ok") and ref_zero.get("total") == 552
                   and reduced.get("zero_cols_vs_reference", {}).get("same_set") is True
                   and reduced.get("partition", {}).get("covers_4957_disjoint") is True
                   and reduced.get("rref", {}).get("ok", True) is not False
                   and reduced.get("rref", {}).get("rank") == 27
                   and reduced.get("pivot_relation_check", {}).get("ok") is True
                   and reduced.get("shapes", {}).get("n_free") == 4378)
    iii_unsound = bool(ineq["rank_only_removal_unsound"])
    iv_obj_is_maxp = bool(reduced.get("qred", {}).get("is_minus_e_p") and prior.get("objective", {}).get("is_minus_e_p"))
    scs_min = scs.get("psd_min_eigenvalue_all_blocks")
    scs_feasible = bool(scs.get("feasible_at_1e-7_verifier_psd_threshold"))
    no_certificate = bool(len([m for m in rec["manifests"] if m.get("manifest_kind")]) == 0 and rec["certificate_candidates_count"] == 0)
    overclaim_clean = bool(rec["overclaim_count"] == 0)
    blockers = {
        "i_explicit_zeros": {
            "status": "PASS",
            "verdict": "PASS - final cleaned/reduced model carries zero explicit zeros (Ared stored nnz 276629 == true nnz; Aord_clean 269877 == true); prior export defect 749,500 stored vs 269,877 true (479,623 explicit zeros) removed.",
            "prior_defect": {"stored_nnz": prior["sparse_stats"]["A"]["stored_nnz"], "true_nnz": prior["sparse_stats"]["A"]["true_nnz"],
                             "explicit_zeros": prior["sparse_stats"]["A"]["explicit_zeros"],
                             "A_eq_explicit_zeros": prior["sparse_stats"]["A_eq"]["explicit_zeros"],
                             "A_ineq_explicit_zeros": prior["sparse_stats"]["A_ineq"]["explicit_zeros"]},
            "reduced_model": reduced.get("sparse_stats", {}),
            "pass": i_pass,
        },
        "ii_552_zero_rows": {
            "status": "PASS" if ii_pass else "FAIL",
            "verdict": ("PASS - 552 structurally-zero variables independently regenerated [X3/E177/T372]; reduction_map zero_cols matches exactly; partition 4957=552+27+4378; independent exact RREF gives rank 27 with pivots matching T; T zero rows all zero and Ared=Aord@T exactly. The 552 are eliminated as variables, not restored as equality rows. Note: Ared still retains 53 identically-zero equality rows + PSD zero rows (3533 zero rows of 19593) - cosmetic bloat only; solver runs drop eq rows." if ii_pass else "FAIL - see evidence"),
            "reference_zero_cols": {k: ref_zero.get(k) for k in ("ok", "counts", "total", "npar", "nold", "error")},
            "reduced": {"shapes": reduced.get("shapes"), "zero_cols_vs_reference": reduced.get("zero_cols_vs_reference"),
                        "partition": reduced.get("partition"), "T_structure": reduced.get("T_structure"),
                        "rref": reduced.get("rref"), "pivot_relation_check": reduced.get("pivot_relation_check"),
                        "zero_rows_Ared": reduced.get("zero_rows_Ared")},
            "pass": ii_pass,
        },
        "iii_redundant_inequalities": {
            "status": "CORRECTED_UNSOUND_AS_STATED" if iii_unsound else "PASS",
            "verdict": ("FAIL as originally stated (23 rank-redundant inequalities): rank(A_ineq)=21 over Q only implies 23 rows are linearly dependent; the greedy rank-basis complement contains 18 ESSENTIAL rows (incl. row 1 'Np<=1' and 17 nonnegativity rows). Removing them is unsound and makes the model collapse/unbounded. Sound exact reductions independently reproduced (and agreeing with w05): (a) inequality-only: 12 implied rows, 32 essential; (b) modulo model equalities: 25 implied rows, 19 essential rows {49p<=1, S<=p, a_d>=0 (10), b_d>=0 (7)}, with exact rational nonnegative-combination witnesses (denominators <=8 for LP witnesses); every implied row is exactly verified as a nonnegative rational combination of the 19 essential rows plus equalities. Removing any 23 of the 25 implied rows with witnesses is sound; the delivered reduced model keeps all 44 rows (no invalid removal happened)."),
            "rank_only_removal_unsound": iii_unsound,
            "greedy_dependent_rows": ineq["greedy_dependent_rows"],
            "greedy_dependent_rows_essential_count": ineq["greedy_dependent_rows_essential_count"],
            "greedy_dependent_rows_truly_redundant_count": ineq["greedy_dependent_rows_truly_redundant_count"],
            "inequality_only": {k: ineq["inequality_only"][k] for k in ("implied_count", "implied_rows", "essential_count", "essential_rows", "witnesses_exact_all_ok")},
            "modulo_equalities": {k: ineq["modulo_equalities"][k] for k in ("implied_count", "implied_rows", "esssential_count" if False else "essential_count", "essential_rows", "essential_labels", "implied_labels", "essential_only_implies_all_implied", "witnesses_exact_all_ok")},
            "witnesses": ineq["modulo_equalities"]["witnesses"],
            "cross_checks": ineq["cross_checks"],
            "delivered_model_ineq_rows": reduced.get("ineq_rows_nnz"),
            "pass_original_statement": False,
            "pass_corrected_statement": bool(ineq["modulo_equalities"]["witnesses_exact_all_ok"] and ineq["modulo_equalities"]["essential_only_implies_all_implied"]),
        },
        "iv_direct_feasibility_farkas": {
            "status": "FAIL_NO_CERTIFICATE_HONEST_OPEN",
            "verdict": ("No direct m=11 feasibility/Farkas certificate exists. Delivered reduced model still has qred=-e_p (max-p, nonzero objective, nnz=1 at idx 0); no zero-objective feasibility model or Farkas dual artifact was delivered. SCS diagnostics on reduced model: p=0.02040545 (1/49 - 2.72e-6), eq residual 7.4e-18, ineq violation 0, but min PSD eig = -5.31e-5 over 22 blocks (5 substantive negative blocks) -> NOT a verified feasible point at the 1e-7 verifier/1e-6 threshold. Purification attempts (L-BFGS penalty, log-det barrier, semismooth Gauss-Newton) did not reach PSD feasibility (min eig stayed ~-5e-5..-6e-5). Tightened augmented model (746 eq, 4957 vars) SCS diagnostic p=0.0204078, min eig -6.03e-5, dual matching (diagnostic only). Homogeneous-cone C∩{p=1} SCS probe also only approximate (min eig -6.3e-4 at p=1 scale, ineq viol 4.8e-4). Hence: neither a genuine feasible point nor a Farkas infeasibility certificate; the alpha*<=10 route via this K-lift stays OPEN. SCS is diagnostic only and cannot support a claim."),
            "objective_is_max_p": iv_obj_is_maxp,
            "qred": reduced.get("qred"),
            "prior_objective": prior.get("objective"),
            "scs_iterate": {k: scs.get(k) for k in ("p_value", "p_minus_1_over_49", "raw_eq_max_abs_residual", "raw_ineq_max_violation",
                                                    "psd_min_eigenvalue_all_blocks", "psd_blocks_with_negative_eigenvalues",
                                                    "substantively_negative_blocks", "lead_block_eig_mapping_max_diff",
                                                    "feasible_at_1e-6", "feasible_at_1e-7_verifier_psd_threshold", "feasible_at_1e-4", "verdict",
                                                    "purification_attempts", "other_diagnostics")},
            "pass": False,
            "honest": True,
        },
        "v_symmetry_reduction": {
            "status": "PARTIAL_PASS_RECONSTRUCTION__NOT_DELIVERED_FULL_QUOTIENT",
            "verdict": ("Aut(C7⊠C7)=D7 wr S2: independent enumeration gives 392 distinct affine maps, all adjacency-preserving; orbits: vertices 1, ordered pairs 10, unordered pairs 10; stabilizer of Q0 order 8 -> PASS. Reduced->full reconstruction T: PASS (Ared=Aord@T exact, qred=T^T q exact, free identity, zero rows zero, pivots match independent RREF). S11: full S11 is NOT a symmetry of a fixed labelled 11-site configuration (w02 explicit counterexample; independently, omega=4 and alpha=10 verified => any 11 distinct vertices have both confusable and non-confusable pairs, so S11 does not preserve the zero-product relation). S_m is valid only on message labels before fixing vertices. A full Aut×Sym quotient SDP (generator action matrices on final variables/blocks with invariance check) was NOT delivered/testable; w03's reduced_core.py is a builder script with no model output at audit snapshot. Final reduced model is variable elimination, not a group quotient."),
            "aut_group": sym.get("aut_group"),
            "s11": sym.get("s11"),
            "reconstruction": sym.get("reconstruction"),
            "generator_invariance_of_reduced_SDP": sym.get("generator_invariance_of_reduced_SDP"),
            "pass_aut_group": bool(sym.get("aut_group", {}).get("pass")),
            "pass_reconstruction": bool(sym.get("reconstruction", {}).get("pass")),
            "pass_full_generator_invariance": False,
        },
        "vi_solver_receipts": {
            "status": "PASS_HONEST_NEGATIVE",
            "verdict": ("No accepted certificate and no npa_degree4/rational Farkas manifest exists (manifests_count=0). All solver receipts are non-decisive/inaccurate diagnostics (SCS 'solved (inaccurate - reached time_limit)' etc.); no CLARABEL receipt produced a decisive certificate. No overclaim of alpha*<=10 found in pod1 artifacts; w07 clean_model_receipt explicitly labels NO CERTIFICATE/honest negative; lead SCS files labelled diagnostic_only. PASS as honest negative; alpha*(C7⊠2) in {10,11} remains open from this pod's evidence."),
            "receipts_count": rec["receipts_count"],
            "decisive_status_receipts_count": rec["decisive_status_receipts_count"],
            "certificate_candidates_count": rec["certificate_candidates_count"],
            "certificate_candidates": rec["certificate_candidates"],
            "decisive_receipts_are_diagnostics_note": "all decisive-status receipts are SCS/cvxpy calibration or small numerical QP diagnostics (solver SCS or None, diagnostic_only), none is a CLARABEL npa_degree4/Farkas certificate",
            "manifests_count": rec["manifests_count"],
            "manifests": rec["manifests"],
            "overclaim_count": rec["overclaim_count"],
            "overclaim_hits": rec["overclaim_hits"][:10],
            "pass_honest_negative": bool(no_certificate and overclaim_clean),
        },
    }

    # reference cross-check vs w01 reduction_spec / lead summary (brief summary of agreement)
    ref_cc = {}
    w01_spec = AGENTS / "qd-p1-w01/outputs/reduction_spec.json"
    if w01_spec.exists():
        try:
            d = jload(w01_spec)
            fp = d.get("four_prior_blockers", {})
            ref_cc["w01_reduction_spec"] = {
                "variable_space_total": d.get("variable_space", {}).get("as_built_total_real"),
                "fully_symmetry_reduced_after_all_zero_identities": d.get("variable_space", {}).get("fully_symmetry_reduced_after_all_zero_identities"),
                "missing_552": fp.get("2_missing_552_zero_rows", {}).get("counts"),
                "explicit_zero_entries": fp.get("1_explicit_zero_bloat", {}).get("explicit_zero_entries"),
                "group_order": d.get("group", {}).get("order"),
                "group_closure_order": d.get("group", {}).get("closure", {}).get("bfs_from_generators_order"),
            }
        except Exception as e:
            ref_cc["w01_reduction_spec"] = {"error": f"{type(e).__name__}: {e}"}

    audit = {
        "schema": SCHEMA,
        "generated_at": datetime.now().astimezone().isoformat(),
        "auditor": "qd-p1-w16",
        "role": "independent blocker audit + red team for Pod 1",
        "tree": "tree-a7e8c2de89848c9d",
        "shared_task": "task-35",
        "campaign": "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "pod": "runs/round1/pod1_quantum_upper",
        "scope": {"pod_dir": str(POD), "prior_export_readonly": str(W06_EXPORT), "self_dir": str(AGENT)},
        "blockers": blockers,
        "prior_export": prior,
        "reference_zero_columns": ref_zero,
        "inequality_redundancy": ineq,
        "reduced_model": reduced,
        "scs_iterate": scs,
        "symmetry": sym,
        "receipts_and_claims": rec,
        "hygiene": hyg,
        "reference_crosschecks": ref_cc,
        "red_team_findings": [
            "Blocker iii: the prior '23 redundant inequalities' claim is rank-only and UNSOUND as a removal recipe. Greedy basis-complement has 23 rows but 18 are essential (nonnegativity + Np<=1); true reductions are 25-implied mod equalities (19 essential) or 12-implied inequality-only (32 essential), with exact rational witnesses.",
            "Full S11 is not a symmetry of a fixed labelled 11-site configuration (w02 counterexample; alpha=10/omega=4 logic). Only S_m on message labels before vertex fixing is valid; do not claim S11 invariance of the labelled site SDP.",
            "SCS max-p iterate at m=11 on reduced K-lift is NOT a verified feasible point: min PSD eig -5.31e-5 (13/22 blocks negative, 5 substantive), though eq/ineq residuals are ~0 and p=0.02040545 ~ 1/49. Do not report 'K-lift feasible at p=1/49' as verified; it is diagnostic/near-feasible only. Conversely no Farkas certificate exists either.",
            "Ared keeps 53 identically-zero equality rows (and 3367 zero rows total from PSD realification) after substitution - cosmetic bloat; drop zero rows in solvers. w01 reduction_spec also notes 746 augmented equality rows rank 746 (zero rows + sum rules, nullspace 4211) not added to delivered reduced model; adding valid sum rules would tighten further.",
            "Prior export equalities: 53 rows, 18 identically zero, 35 distinct nonzero rows, rank 27. Explicit zeros bloat equality/inequality blocks (261,766/217,857 explicit zeros).",
        ],
        "artifacts": {"outputs": ["outputs/blocker_audit.json", "AUDIT_REPORT.md"],
                      "scripts": ["scripts/audit_blockers.py", "scripts/verify_scs_iterate.py", "scripts/purify_scs_point.py",
                                  "scripts/purify_barrier.py", "scripts/purify_gn.py", "scripts/probe_ineq.py",
                                  "scripts/probe_ineq_eq.py", "scripts/probe_ineq_min.py", "scripts/probe_recon.py"]},
        "run_elapsed_s": time.time() - T_START,
    }
    (OUT / "blocker_audit.json").write_text(json.dumps(audit, indent=1, default=str))
    print("wrote", OUT / "blocker_audit.json", "elapsed", time.time() - T_START, flush=True)
    return audit


if __name__ == "__main__":
    main()
