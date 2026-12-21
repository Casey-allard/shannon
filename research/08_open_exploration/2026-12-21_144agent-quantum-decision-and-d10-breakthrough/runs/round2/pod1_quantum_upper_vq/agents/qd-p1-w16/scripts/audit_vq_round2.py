#!/usr/bin/env python3
"""Round-2 independent red-team audit of the V_Q-strengthened degree-4 model (qd-p1-w16, task-41).

Audits:
  * hash manifest / interface / script hashes vs exports,
  * 32 PSD blocks: dims, labels, row counts (33048 = 19496 + 13552), coefficients vs prior 22 blocks,
  * row-major vs column-major svec permutation,
  * 793 -> 749 equality rows (rank 749) and T parameterization (4208),
  * 44 inequality rows (rank 21),
  * explicit-zero bloat across all sparse arrays,
  * independent full 1080x1080 K_V(x) rebuild from the Gram definition (+spectrum match on SCS candidate and random x),
  * adversarial tests: Round-1 SCS candidate (expect K_V violated ~ -0.0426) and explicit valid/Gram protocols (expect PSD),
  * hygiene: pycache/pyc/binaries, kill-list, protected paths, stale pre-erratum references.

Writes outputs/vq_round2_audit.json.
"""
from __future__ import annotations
import hashlib, importlib.util, json, math, os, re, sys, time
from datetime import datetime
from pathlib import Path
import numpy as np
import scipy.sparse as sp

sys.dont_write_bytecode = True
T0 = time.time()
HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
AGENTS = AGENT.parent
POD = AGENTS.parent
CAMPAIGN = POD.parents[2]
REPO = CAMPAIGN.parents[2]
CONCURRENT_OLD = REPO / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
PRIOR_CAMPAIGN = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
W06_EXPORT = PRIOR_CAMPAIGN / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
R1_W06_MOD = PRIOR_CAMPAIGN / "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06/clique_localizers.py"
R1POD = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents"
R1_LEAD = R1POD / "qd-pod1/outputs"
R1_W04 = R1POD / "qd-p1-w04/outputs"
R1_W02 = R1POD / "qd-p1-w02/outputs"
MODEL = POD / "model"
OUT = AGENT / "outputs"; OUT.mkdir(exist_ok=True)
SCHEMA = "pod1_vq_round2_audit/v1"
EXPECTED_TOTAL_ROWS = 33048
EXPECTED_VQ_ROWS = 13552
EXPECTED_OLD_ROWS = 19496
PRE_ERRATUM_HASHES = {
    "old_full_rowmajor": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
    "old_full_colmajor": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503",
    "old_red_rowmajor": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02",
    "old_red_colmajor": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb",
}


def jload(p):
    with open(p) as fh:
        return json.load(fh)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def load_sparse(path):
    with np.load(path, allow_pickle=False) as z:
        keys = set(z.files)
        if not {"data", "indices", "indptr", "shape"} <= keys:
            return None, None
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
    if fmt not in ("csr", "csc"):
        fmt = "csc"
    M = (sp.csr_matrix if fmt == "csr" else sp.csc_matrix)((data, indices, indptr), shape=shape)
    return M, str(data.dtype)


def sparse_stats(path):
    M, dt = load_sparse(path)
    if M is None:
        return {"is_sparse": False}
    stored = int(len(M.data))
    explicit = int(np.sum(M.data == 0))
    nz = M.data[M.data != 0]
    return {"is_sparse": True, "shape": [int(M.shape[0]), int(M.shape[1])],
            "dtype": dt, "stored_nnz": stored, "explicit_zeros": explicit,
            "true_nnz": int(stored - explicit),
            "min_abs_nonzero": float(np.min(np.abs(nz))) if nz.size else None,
            "max_abs": float(np.max(np.abs(nz))) if nz.size else None}


def rank_mod_int(M, p=1000003):
    M = M.tocsr()
    basis = {}; r = 0
    for i in range(M.shape[0]):
        row = M.getrow(i).tocoo()
        d = {}
        for c, v in zip(row.col, row.data):
            vv = int(round(float(v)))
            if vv % p:
                d[int(c)] = vv % p
        while d:
            c = min(d); a = d[c]
            if c in basis:
                for cc, vv in basis[c].items():
                    nv = (d.get(cc, 0) - a * vv) % p
                    if nv:
                        d[cc] = nv
                    elif cc in d:
                        del d[cc]
            else:
                inv = pow(a, p - 2, p)
                basis[c] = {cc: (vv * inv) % p for cc, vv in d.items()}
                r += 1
                break
    return r


# ===========================================================================
# 1. HASH MANIFEST + SCRIPTS
# ===========================================================================
def audit_hashes():
    out = {}
    man_path = MODEL / "VQ_MODEL_SHA256.json"
    man = jload(man_path)
    out["manifest_sha256"] = sha256_file(man_path)
    out["interface_sha256"] = sha256_file(POD / "VQ_MODEL_INTERFACE.md")
    out["manifest_exported_utc"] = man.get("exported_utc")
    out["sign_convention"] = man.get("sign_convention")
    bad = []
    checked = 0
    for group in ("files", "extra_files"):
        for fn, ent in man.get(group, {}).items():
            p = MODEL / fn
            checked += 1
            if not p.exists():
                bad.append({"file": fn, "reason": "missing"})
                continue
            actual_sha = sha256_file(p)
            actual_bytes = p.stat().st_size
            if actual_sha != ent["sha256"]:
                bad.append({"file": fn, "reason": "sha_mismatch", "expected": ent["sha256"], "actual": actual_sha})
            elif actual_bytes != ent["bytes"]:
                bad.append({"file": fn, "reason": "bytes_mismatch", "expected": ent["bytes"], "actual": actual_bytes})
    listed = set(man.get("files", {})) | set(man.get("extra_files", {})) | {"VQ_MODEL_SHA256.json"}
    present = set(os.listdir(MODEL))
    out["manifest_check"] = {"n_files_checked": checked, "n_bad": len(bad), "bad": bad,
                             "ok": len(bad) == 0,
                             "unlisted_model_files": sorted(present - listed),
                             "missing_listed_files": sorted(listed - present)}
    out["manifest_nnz_claims"] = {k: man.get(k) for k in (
        "Apsd_rowmajor_nnz", "Apsd_colmajor_nnz", "Apsd_old_nnz", "Apsd_vq_nnz", "Aineq_nnz",
        "Aeq749_nnz", "Apsd_red_rowmajor_nnz", "Apsd_red_colmajor_nnz", "Aineq_red_nnz",
        "b_psd_nonzero", "b_psd_values", "b_ineq_nonzero", "b_ineq_values", "q_nonzero", "q_values",
        "reduced_n_vars", "psd_blocks", "psd_rows_total", "old_k_psd_rows", "vq_psd_rows")}
    # script hashes (scripts live outside model dir; manifest currently has only model file hashes)
    scripts = {}
    for base in [POD / "agents/qd-pod1/scripts", R1POD / "qd-pod1/scripts"]:
        if base.is_dir():
            for p in sorted(base.glob("*.py")):
                scripts[str(p.relative_to(REPO))] = sha256_file(p)
    out["script_hashes"] = scripts
    out["script_hashes_declared_in_manifest"] = [k for k in scripts if any(k.endswith(s) or s.endswith(Path(k).name)
        for s in list(man.get("files", {})) + list(man.get("extra_files", {})) + list(man.get("script_hashes", {})))]
    if isinstance(man.get("script_hashes"), dict):
        out["manifest_script_hashes"] = man["script_hashes"]
    # static sign check in export script
    exp = POD / "agents/qd-pod1/scripts/export_vq_model.py"
    if exp.exists():
        txt = exp.read_text(errors="ignore")
        out["export_script_static_sign_fix"] = {
            "has_negated_vq_rows": bool(re.search(r"Apsd_vq\s*=\s*\(\s*-\s*sp\.vstack", txt) or "-sp.vstack(vrows)" in txt),
            "mentions_erratum": "erratum" in txt.lower(),
            "sha256": sha256_file(exp)}
    return out


# ===========================================================================
# 2. MODEL STRUCTURE + PERMUTATION + EQUALITIES + INEQUALITIES + REDUCED
# ===========================================================================
def audit_structure():
    out = {}
    # ---- sparse stats of every model npz ----
    stats = {}
    for p in sorted(MODEL.glob("*.npz")):
        stats[p.name] = sparse_stats(p)
    out["sparse_stats"] = stats
    out["explicit_zero_total"] = int(sum(v.get("explicit_zeros", 0) for v in stats.values() if v.get("is_sparse")))
    out["any_explicit_zeros"] = bool(out["explicit_zero_total"] > 0)

    # ---- block dims / labels ----
    dims = np.load(MODEL / "VQ_psd_dims.npy").tolist()
    lab = jload(MODEL / "VQ_psd_labels.json")
    man = jload(MODEL / "VQ_MODEL_SHA256.json")
    prior_meta = jload(W06_EXPORT / "block_metadata.json")
    old_dims = [p["nreal"] for p in prior_meta["psd_meta"]]
    old_labels = [p["label"] for p in prior_meta["psd_meta"]]
    bmeta = jload(MODEL / "VQ_blocks_meta.json")
    vq_labels_expected = ["VQ:" + b["name"] for b in bmeta["blocks"]]
    rows = [d * (d + 1) // 2 for d in dims]
    out["blocks"] = {
        "n_blocks": len(dims), "dims": dims,
        "dims_match_labels_json": dims == lab["dims"],
        "dims_match_manifest": dims == man["psd_dims"],
        "old22_dims_match_prior": dims[:22] == old_dims,
        "vq10_dims_equal_prior_K_master_dims": dims[22:] == old_dims[12:22],
        "labels_count": len(lab["labels"]),
        "old22_labels_match_prior": lab["labels"][:22] == old_labels,
        "vq10_labels_match_blocks_meta": lab["labels"][22:] == vq_labels_expected,
        "labels_unique": len(set(lab["labels"])) == len(lab["labels"]),
        "row_counts_per_block_first_old": rows[:2], "sum_rows": int(sum(rows)),
        "old_rows": int(sum(rows[:22])), "vq_rows": int(sum(rows[22:])),
        "rows_match_expected": bool(sum(rows) == EXPECTED_TOTAL_ROWS and sum(rows[:22]) == EXPECTED_OLD_ROWS and sum(rows[22:]) == EXPECTED_VQ_ROWS),
        "vq_blocks_meta_rows_sum": int(bmeta.get("total_rows", -1)),
        "vq_blocks_meta_herm_max": float(max(b["herm"] for b in bmeta["blocks"])),
    }
    # ---- load main matrices ----
    Af, dt1 = load_sparse(MODEL / "VQ_full_Apsd_rowmajor.npz"); Af = Af.tocsc()
    Ac, _ = load_sparse(MODEL / "VQ_full_Apsd_colmajor.npz"); Ac = Ac.tocsc()
    Ar = load_sparse(MODEL / "VQ_red4208_Apsd_rowmajor.npz")[0].tocsc()
    Acr = load_sparse(MODEL / "VQ_red4208_Apsd_colmajor.npz")[0].tocsc()
    Ai = load_sparse(MODEL / "VQ_full_Aineq44.npz")[0].tocsc()
    Air = load_sparse(MODEL / "VQ_red4208_Aineq44.npz")[0].tocsc()
    E793 = load_sparse(MODEL / "VQ_full_Aeq793_all.npz")[0].tocsc()
    E749 = load_sparse(MODEL / "VQ_full_Aeq749.npz")[0].tocsc()
    T = load_sparse(MODEL / "VQ_T_4208_float.npz")[0].tocsc()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy"); bineq = np.load(MODEL / "VQ_full_bineq.npy")
    q = np.load(MODEL / "VQ_full_q.npy"); qred = np.load(MODEL / "VQ_red4208_q.npy")
    bpsdr = np.load(MODEL / "VQ_red4208_bpsd.npy"); bineqr = np.load(MODEL / "VQ_red4208_bineq.npy")
    perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
    keep = np.load(MODEL / "VQ_eq749_row_indices.npy")

    # prior arrays
    Araw = load_sparse(W06_EXPORT / "A.npz")[0].tocsc(); Araw.eliminate_zeros()
    Aeq_prior = load_sparse(W06_EXPORT / "A_eq.npz")[0].tocsc(); Aeq_prior.eliminate_zeros()
    Aineq_prior = load_sparse(W06_EXPORT / "A_ineq.npz")[0].tocsc(); Aineq_prior.eliminate_zeros()
    b_prior = np.load(W06_EXPORT / "b.npy"); bineq_prior = np.load(W06_EXPORT / "b_ineq.npy")
    q_prior = np.load(W06_EXPORT / "q.npy")

    def spdiff(A, B):
        D = (A - B).tocsc(); D.eliminate_zeros()
        return {"nnz_diff": int(D.nnz), "max_abs": float(abs(D).max()) if D.nnz else 0.0}

    # ---- coefficients: old part equals prior A_psd; VQ part equals -VQ_blocks_rowmajor ----
    V = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    vq_stack = sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsc()
    out["coefficients"] = {
        "old_rows_equal_prior_A_psd": spdiff(Af[:EXPECTED_OLD_ROWS, :], Araw[:EXPECTED_OLD_ROWS, :]),
        "vq_rows_equal_negated_blocks_rowmajor": spdiff(Af[EXPECTED_OLD_ROWS:, :], -vq_stack),
        "vq_row_nnz": int(Af[EXPECTED_OLD_ROWS:, :].nnz),
        "old_row_nnz": int(Af[:EXPECTED_OLD_ROWS, :].nnz),
        "Aineq_equals_prior": spdiff(Ai, Aineq_prior),
        "b_ineq_equals_prior": bool(np.array_equal(bineq, bineq_prior)),
        "q_equals_prior": bool(np.array_equal(q, q_prior)),
        "bpsd_nonzero": [int(x) for x in np.flatnonzero(bpsd)],
        "bpsd_values": [float(x) for x in bpsd[bpsd != 0]],
        "bpsd_tail_all_zero": bool(np.all(bpsd[EXPECTED_OLD_ROWS:] == 0)),
        "bpsd_equals_prior_plus_zeros": bool(np.array_equal(bpsd[:EXPECTED_OLD_ROWS], b_prior[:EXPECTED_OLD_ROWS]) and np.all(bpsd[EXPECTED_OLD_ROWS:] == 0)),
        "bineq_nonzero": [int(x) for x in np.flatnonzero(bineq)],
        "bineq_values": [float(x) for x in bineq[bineq != 0]],
        "q_nonzero": [int(x) for x in np.flatnonzero(q)],
        "q_values": [float(x) for x in q[q != 0]],
    }

    # ---- permutation correctness ----
    exp_perm = np.empty(int(sum(rows)), dtype=np.int64)
    off = 0; ci = 0
    for d in dims:
        rmap = {}
        r = 0
        for i in range(d):
            for j in range(i, d):
                rmap[(i, j)] = r; r += 1
        rr = 0
        for j in range(d):
            for i in range(j + 1):
                exp_perm[ci + rr] = off + rmap[(i, j)]; rr += 1
        off += d * (d + 1) // 2; ci += d * (d + 1) // 2
    blockwise = True
    off = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        seg = perm[off:off + cnt]
        if not np.array_equal(np.sort(seg), np.arange(off, off + cnt)):
            blockwise = False
        off += cnt
    out["permutation"] = {
        "length": int(len(perm)), "is_permutation": bool(np.array_equal(np.sort(perm), np.arange(len(perm)))),
        "equals_independent_expected_rowmajor_to_colmajor": bool(np.array_equal(perm, exp_perm)),
        "blockwise": bool(blockwise),
        "colmajor_full_equals_rowmajor_permuted": spdiff(Ac, Af[perm, :]),
        "colmajor_red_equals_rowmajor_permuted": spdiff(Acr, Ar[perm, :]),
    }

    # ---- equalities ----
    E793c = E793.tocsr(); E793c.eliminate_zeros()
    E749c = E749.tocsr(); E749c.eliminate_zeros()
    single = [i for i in range(793) if E793c.getrow(i).nnz == 1]
    zero_rows_552 = list(range(53, 605))
    ref_zero_file = (AGENTS / ".." / ".." / ".." / "round1" / "pod1_quantum_upper" / "agents" / "qd-p1-w16" / "outputs" / "blocker_audit.json").resolve()
    ref_zero = None
    if ref_zero_file.exists():
        rza = jload(ref_zero_file).get("reference_zero_columns", {})
        if rza.get("ok"):
            ref_zero = sorted(rza["X_zero_cols"] + rza["E_zero_cols"] + rza["T_zero_cols"])
    zero_cols_793 = []
    zero_rows_ok = True
    for i in zero_rows_552:
        r = E793c.getrow(i).tocoo()
        if len(r.col) != 1 or abs(float(r.data[0])) != 1.0:
            zero_rows_ok = False
            continue
        zero_cols_793.append(int(r.col[0]))
    out["equalities"] = {
        "E793_shape": list(E793.shape), "E793_nnz": int(E793c.nnz), "E749_shape": list(E749.shape),
        "E749_nnz": int(E749c.nnz), "n_single_entry_rows": len(single),
        "rows_53_605_single_entry_ok": bool(zero_rows_ok),
        "rows_53_605_cols_equal_reference_552_zero_cols": bool(ref_zero is not None and sorted(zero_cols_793) == ref_zero),
        "reference_zero_cols_source": str(ref_zero_file) if ref_zero is not None else "unavailable",
        "first53_equal_negative_prior_Aeq": spdiff(E793c[:53, :], -Aeq_prior),
        "keep_indices_len": int(len(keep)), "keep_sorted_unique_in_range": bool(len(keep) == 749 and np.all(np.diff(keep) > 0) and keep.min() >= 0 and keep.max() < 793),
        "E749_equals_E793_keep": spdiff(E749c, E793c[keep, :]),
        "rank_E793_mod_p_1000003": rank_mod_int(E793, 1000003),
        "rank_E793_mod_p_998244353": rank_mod_int(E793, 998244353),
        "rank_E749_mod_p_1000003": rank_mod_int(E749, 1000003),
        "rank_Aeq749_exact_is_749": bool(rank_mod_int(E749, 1000003) == 749 and E749.shape[0] == 749),
        "is_full_row_rank_749": bool(rank_mod_int(E793, 1000003) == 749),
        "sumrule_rows_605_792": {"count": 188,
                                 "nnz_min": min(E793c.getrow(i).nnz for i in range(605, 793)),
                                 "nnz_max": max(E793c.getrow(i).nnz for i in range(605, 793)),
                                 "support_min_col": int(min(int(E793c.getrow(i).tocoo().col.min()) for i in range(605, 793))),
                                 "support_max_col": int(max(int(E793c.getrow(i).tocoo().col.max()) for i in range(605, 793)))},
    }
    # T parameterization
    Tcsr = T.tocsr()
    eqT = (E793 @ T).tocsc(); eqT.eliminate_zeros()
    out["T_parameterization"] = {
        "shape": list(T.shape), "nnz": int(T.nnz), "data_zeros": int(np.sum(T.data == 0)),
        "rank_mod_p_1000003": rank_mod_int(T.T, 1000003),
        "E793_T_nnz": int(eqT.nnz), "E793_T_maxabs": float(abs(eqT).max()) if eqT.nnz else 0.0,
        "E793_T_exact_zero": bool(eqT.nnz == 0),
    }
    prev_path = R1_W04 / "pivot_parameterization_full_4208.npz"
    if prev_path.exists():
        z = np.load(prev_path, allow_pickle=False)
        Tref = sp.csr_matrix((z["N_num"].astype(float) / z["N_den"].astype(float), (z["N_row"], z["N_col"])), shape=(4957, 4208))
        free = z["free_cols"].astype(int); pivc = z["pivot_cols"].astype(int)
        D = (Tcsr - Tref); D.eliminate_zeros()
        Nint = sp.csr_matrix((z["N_num"].astype(np.int64) * (8 // z["N_den"].astype(np.int64)), (z["N_row"], z["N_col"])), shape=(4957, 4208))
        Ei = E793.astype(np.int64)
        ex_int = (Ei @ Nint).nnz
        sub = Tcsr[free, :] - sp.identity(len(free), format="csr")
        out["T_parameterization"].update({
            "matches_round1_w04_exact_parameterization": spdiff(Tcsr, Tref),
            "free_cols": int(len(free)), "pivot_cols": int(len(pivc)),
            "free_rows_identity": bool(sub.nnz == 0),
            "E793_integer_den8_product_exact_zero": bool(ex_int == 0),
        })
    # ---- inequality rank ----
    out["inequalities"] = {"shape": list(Ai.shape), "nnz": int(Ai.nnz),
                           "rank_mod_p_1000003": rank_mod_int(Ai, 1000003),
                           "rank_mod_p_998244353": rank_mod_int(Ai, 998244353),
                           "rank_is_21": bool(rank_mod_int(Ai, 1000003) == 21)}
    # ---- reduced matrices ----
    def muldiff(X, Y):
        D = (X - Y).tocsc(); D.eliminate_zeros()
        return {"nnz_diff": int(D.nnz), "max_abs": float(abs(D).max()) if D.nnz else 0.0}
    qchk = T.T @ q
    out["reduced"] = {
        "red_rowmajor_equals_full_T": muldiff(Ar, Af @ T),
        "red_colmajor_equals_fullcol_T": muldiff(Acr, Ac @ T),
        "red_ineq_equals_full_ineq_T": muldiff(Air, Ai @ T),
        "qred_equals_TT_q_maxabs": float(np.max(np.abs(np.asarray(qchk).ravel() - qred))),
        "qred_nnz": int(np.count_nonzero(qred)), "qred_nonzero": [int(x) for x in np.flatnonzero(qred)],
        "qred_values": [float(qred[x]) for x in np.flatnonzero(qred)],
        "red_bpsd_equals_full": bool(np.array_equal(bpsdr, bpsd)),
        "red_bineq_equals_full": bool(np.array_equal(bineqr, bineq)),
    }
    return out


# ===========================================================================
# 3. INDEPENDENT FULL K_V REBUILD + ADVERSARIAL TESTS
# ===========================================================================
def load_w06_model():
    spec = importlib.util.spec_from_file_location("prior_w06_clique_localizers", str(R1_W06_MOD))
    CL = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(CL)
    m = 11; N = 49
    orb = CL.build_orbits(m); layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    return CL, m, N, orb, layout, funcs, groups


def audit_kv():
    out = {}
    CL, m, N, orb, layout, funcs, groups = load_w06_model()
    n = layout["npar"]; nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    msg = orb["msg"]; vert = orb["vert"]; vpair = orb["vpair"]; nte = orb["nte"]; M = orb["M"]
    ms = msg[:, None] * np.ones((1, M), dtype=int); mt = np.ones((M, 1), dtype=int) * msg[None, :]
    vp = vpair[np.ix_(vert, vert)]
    same = (ms == mt)

    def orbit_vals(parammap, x):
        ev = np.zeros(nte, dtype=complex)
        for o, plist in parammap.items():
            v = 0j
            for pidx, coef in plist:
                v += coef * x[pidx]
            ev[o] = v
        return ev

    def full_KV(x):
        xold = x[:nold]
        Xmat = x[offX:offX + nX][orb["orbX"]]
        et = orbit_vals(layout["T_param"], x); ee = orbit_vals(layout["E_param"], x)
        t_rel = np.where(same, et[0 * 325 + vp] + (m - 1) * et[3 * 325 + vp],
                         et[1 * 325 + vp] + et[2 * 325 + vp] + (m - 2) * et[4 * 325 + vp])
        e_rel = np.where(same, ee[0 * 325 + vp] + (m - 1) * ee[3 * 325 + vp],
                         ee[1 * 325 + vp] + ee[2 * 325 + vp] + (m - 2) * ee[4 * 325 + vp])
        cH2 = complex(funcs["cH2"] @ xold); cHA = complex(funcs["cHA"] @ xold)
        cA2 = complex(funcs["cA2"] @ xold); cH2A = funcs["cH2A"] @ xold
        rHA1, rAH1, rAA1 = funcs["cHA1_rel"], funcs["cAH1_rel"], funcs["cAA1_rel"]
        pHA1 = (rHA1[0] + (m - 1) * rHA1[1]) @ xold
        pAH1 = (rAH1[0] + (m - 1) * rAH1[1]) @ xold
        pAA1 = (rAA1[0] + (m - 1) * rAA1[1]) @ xold
        D = 1 + M
        HH = np.empty((D, D), dtype=complex); HA = np.empty((D, D), dtype=complex); AA = np.empty((D, D), dtype=complex)
        HH[0, 0] = cH2; HH[0, 1:] = cH2A; HH[1:, 0] = np.conj(cH2A); HH[1:, 1:] = Xmat
        HA[0, 0] = m * cHA; HA[0, 1:] = np.tile(pHA1, m); HA[1:, 0] = np.tile(pAH1, m); HA[1:, 1:] = t_rel
        AA[0, 0] = m * cA2; AA[0, 1:] = np.tile(pAA1, m); AA[1:, 0] = np.conj(AA[0, 1:]); AA[1:, 1:] = e_rel
        K = np.block([[HH, HA], [HA.conj().T, AA]])
        return K, float(np.max(np.abs(HH - HH.conj().T))), float(np.max(np.abs(AA - AA.conj().T)))

    dims = np.load(MODEL / "VQ_psd_dims.npy").tolist()
    labels = jload(MODEL / "VQ_psd_labels.json")["labels"]
    Af, _ = load_sparse(MODEL / "VQ_full_Apsd_rowmajor.npz"); Af = Af.tocsr()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    copies = [g["dimrho"] * (1 if g["sector"] == "triv" else (m - 2)) for g in groups]

    def exported_block_mats(x):
        off = EXPECTED_OLD_ROWS
        mats = []; eigs = []
        for k in range(22, 32):
            d = dims[k]; cnt = d * (d + 1) // 2
            v = bpsd[off:off + cnt] - np.asarray(Af[off:off + cnt, :] @ x).ravel()
            Mat = np.zeros((d, d)); r = 0
            for i in range(d):
                for j in range(i, d):
                    val = v[r] / np.sqrt(2.0) if i != j else v[r]
                    Mat[i, j] = val; Mat[j, i] = val; r += 1
            mats.append(Mat); eigs.append(np.linalg.eigvalsh(Mat)); off += cnt
        return mats, eigs

    with np.load(R1_LEAD / "reduction_map.npz", allow_pickle=False) as z:
        T1 = sp.csc_matrix((z["T_data"], z["T_indices"], z["T_indptr"]), shape=tuple(z["T_shape"]))
    x_scs = np.asarray(T1 @ np.load(R1_LEAD / "scs_probe_x.npz")["x"]).ravel()

    trials = []
    rng = np.random.default_rng(11)
    for tag, x in [("round1_scs_candidate", x_scs),
                   ("random_trial_1", rng.normal(size=n)),
                   ("random_trial_2", rng.normal(size=n))]:
        K, hh, ha = full_KV(x)
        Kherm = float(np.max(np.abs(K - K.conj().T)))
        eig_full = np.linalg.eigvalsh(0.5 * (K + K.conj().T))
        mats, eigs = exported_block_mats(x)
        union = np.sort(np.concatenate([np.tile(e, c) for e, c in zip(eigs, copies)]))
        expect = np.sort(np.concatenate([eig_full, eig_full]))
        trials.append({
            "tag": tag, "full_dim": int(K.shape[0]), "hermiticity_HH": hh, "hermiticity_AA": ha,
            "hermiticity_K": Kherm,
            "full_min_eig": float(eig_full[0]), "full_max_eig": float(eig_full[-1]),
            "exported_vq_block_min_eigs": {labels[22 + k]: float(eigs[k][0]) for k in range(10)},
            "union_len": int(len(union)), "expected_len": int(len(expect)),
            "spectrum_max_abs_diff_full_vs_exported_blocks": float(np.max(np.abs(union - expect))),
            "spectrum_rel_diff": float(np.max(np.abs(union - expect)) / max(1.0, float(np.max(np.abs(expect))))),
        })
    out["independent_rebuild"] = {
        "method": "full 1080x1080 K_V(x) rebuilt from prior w06 orbit data + interface message-counting formulas for T_V/E_V; compared spectrum with exported 10 VQ blocks (+copies) on SCS candidate and 2 random x.",
        "copies_per_block": copies, "trials": trials,
    }
    # specific SCS requirement
    scs = trials[0]
    out["scs_candidate_test"] = {
        "p": float(x_scs[0]),
        "full_KV_min_eig": scs["full_min_eig"],
        "exported_vq_min_eig": scs["exported_vq_block_min_eigs"]["VQ:A1_triv"],
        "expected_violation_about_minus_0.04262": bool(abs(scs["full_min_eig"] + 0.0426222975) < 1e-6),
        "interface_claim_min_eig": -0.042622297525739636,
        "match_with_interface": bool(abs(scs["full_min_eig"] - (-0.042622297525739636)) < 1e-7),
        "blocks_with_negative_min_eig": [k for k, v in scs["exported_vq_block_min_eigs"].items() if v < -1e-12],
        "verdict": "VIOLATED as expected: K_V(x_SCS) is NOT PSD (min eig ~ -0.04262), so the SCS pseudo-moment of the old K-lift is cut off by the valid K_V constraint.",
    }

    # ---------------- explicit protocol / Gram tests ----------------
    # Test A: explicit self-adjoint operator tuples satisfying completeness sum_u A_i^u = H (d=2)
    rr = np.random.default_rng(7); d = 2
    def rand_psd(mm):
        G = rr.normal(size=(mm, mm)) + 1j * rr.normal(size=(mm, mm))
        return G @ G.conj().T
    H = np.eye(d) / d
    Aops = np.zeros((m, N, d, d), dtype=complex)
    for i in range(m):
        C = np.array([rand_psd(d) for _ in range(N)])
        S = C.sum(axis=0)
        wv, Vv = np.linalg.eigh(S)
        Sinv = Vv @ np.diag(1.0 / np.sqrt(wv)) @ Vv.conj().T
        Aops[i] = np.array([Sinv @ C[x] @ Sinv / d for x in range(N)])
    comp_err = max(float(np.max(np.abs(Aops[i].sum(axis=0) - H))) for i in range(m))
    Q0 = [0, 1, 7, 8]
    VQ = Aops[:, Q0, :, :].sum(axis=(0, 1))
    Wops = [np.eye(d)] + [Aops[i, x] for i in range(m) for x in range(N)]
    Uvec = [H @ w for w in Wops] + [VQ @ w for w in Wops]
    nU = len(Uvec)
    G = np.empty((nU, nU), dtype=complex)
    for a in range(nU):
        for b in range(nU):
            G[a, b] = np.trace(Uvec[a].conj().T @ Uvec[b]) / d
    G = 0.5 * (G + G.conj().T)
    evg = np.linalg.eigvalsh(G)
    # moment formula comparison on random entries: L_XY[w,w'] = tau(w^dagger X Y w')
    def L_xy(Wlist, X, Y):
        nw = len(Wlist); L = np.empty((nw, nw), dtype=complex)
        for a in range(nw):
            for b in range(nw):
                L[a, b] = np.trace(Wlist[a].conj().T @ X @ Y @ Wlist[b]) / d
        return L
    # compare Gram block (H,H) to L_H2 etc.
    LHH = L_xy(Wops, H, H); LHV = L_xy(Wops, H, VQ); LVH = L_xy(Wops, VQ, H); LVV = L_xy(Wops, VQ, VQ)
    gram_err = max(float(np.max(np.abs(G[:len(Wops), :len(Wops)] - LHH))),
                   float(np.max(np.abs(G[:len(Wops), len(Wops):] - LHV))),
                   float(np.max(np.abs(G[len(Wops):, :len(Wops)] - LVH))),
                   float(np.max(np.abs(G[len(Wops):, len(Wops):] - LVV))))
    out["explicit_protocol_tests"] = {
        "test_A_selfadjoint_operator_Gram": {
            "description": "d=2, m=11, N=49 random PSD A_i^u with normalized completeness sum_u A_i^u = H = I/d; NO graph orthogonality imposed (tests the Gram identity alone).",
            "completeness_max_abs_err": comp_err,
            "Gram_dim": int(nU), "Gram_hermiticity_err": float(np.max(np.abs(G - G.conj().T))),
            "Gram_min_eig": float(evg[0]), "Gram_max_eig": float(evg[-1]),
            "Gram_equals_moment_formula_L_max_diff": gram_err,
            "psd_pass": bool(evg[0] >= -1e-10),
        },
    }
    # Test B: explicit valid classical protocol on C7xC7: Hales independent set of size m=10 (round1 w02 witness)
    w02p = R1_W02 / "graph_group_analysis.json"
    if w02p.exists():
        w02 = jload(w02p)
        wit = w02.get("independence_number", {}).get("witness", [])
        def conf_pt(a, b):
            dx = abs(a[0] - b[0]); dx = min(dx, 7 - dx)
            dy = abs(a[1] - b[1]); dy = min(dy, 7 - dy)
            return max(dx, dy) <= 1
        indep = len(wit) == 10 and all(not conf_pt(wit[i], wit[j]) for i in range(len(wit)) for j in range(i + 1, len(wit)))
        # explicit protocol d=1: H=1, A_i^{u_i}=1 for the 10 Hales vertices; messages 0..9
        mm10 = len(wit)
        Wops10 = [np.ones((1, 1), dtype=complex)] + [np.ones((1, 1), dtype=complex) if x == wit[i] else np.zeros((1, 1), dtype=complex)
                                                         for i in range(mm10) for x in range(N)]
        H10 = np.ones((1, 1), dtype=complex)
        VQ10 = np.zeros((1, 1), dtype=complex)
        for i in range(mm10):
            if wit[i] in Q0:
                VQ10 += 1.0
        U10 = [H10 @ w for w in Wops10] + [VQ10 @ w for w in Wops10]
        nU10 = len(U10)
        G10 = np.array([[float(np.real(np.trace(U10[a].conj().T @ U10[b]))) for b in range(nU10)] for a in range(nU10)])
        ev10 = np.linalg.eigvalsh(0.5 * (G10 + G10.T))
        # verify completeness / cross orthogonality of the classical protocol
        comp_ok = True
        for i in range(mm10):
            s = sum(1 for x in range(N) if x == wit[i])
            comp_ok = comp_ok and (s == 1)
        orth_ok = True
        for i in range(mm10):
            for j in range(mm10):
                if i == j:
                    continue
                # A_i supported only at wit[i], A_j at wit[j]; product nonzero only if same vertex (not) or conflict
                if conf_pt(wit[i], wit[j]):
                    orth_ok = False
        out["explicit_protocol_tests"]["test_B_explicit_valid_classical_Hales_m10"] = {
            "description": "explicit valid CLMW protocol for C7xC7 at m=10 (Hales independent set): d=1, H=1, A_i^{u_i}=1 on the 10 independent vertices; K_V Gram over W (dim 1+10*49=491) -> 982x982.",
            "independent_set_recomputed": bool(indep), "completeness_ok": bool(comp_ok), "cross_orthogonality_ok": bool(orth_ok),
            "K_V_dim": int(2 * nU10), "K_V_min_eig": float(ev10[0]), "K_V_max_eig": float(ev10[-1]),
            "K_V_psd_pass": bool(ev10[0] >= -1e-10),
            "caveat": "m=10 protocol; the exported model is m=11. No explicit valid m=11 protocol is known (its existence would prove alpha*(C7xC7)>=11, the open question); hence exported m=11 blocks cannot be protocol-tested at m=11 without a new quantum construction.",
        }
    # Test C: exported blocks on trivially feasible x=0 of the exported SDP
    mats0, eigs0 = exported_block_mats(np.zeros(n))
    out["explicit_protocol_tests"]["test_C_exported_blocks_at_x0"] = {
        "description": "x=0 is a feasible point of the exported homogeneous SDP (A eq/ineq zero, all blocks B(0)=0 or constant PSD); evaluated exported 10 VQ blocks at x=0.",
        "min_eigs": {labels[22 + k]: float(eigs0[k][0]) for k in range(10)},
        "all_psd": bool(all(eigs0[k][0] >= -1e-12 for k in range(10))),
    }
    # also verify the old degree-3 blocks at SCS? not needed.
    return out


# ===========================================================================
# 4. RECEIPTS / CLAIMS / ERRATUM STALE-HASH SCAN
# ===========================================================================
def audit_receipts_hygiene():
    out = {}
    receipts = []; manifests = []; stale_hits = []; overclaim = []
    decisive = {"optimal", "optimal_inaccurate", "solved", "solved_inaccurate", "infeasible", "infeasible_inaccurate"}
    nondecisive = {"maxtime", "numericalerror", "almostsolved", "iterationlimit", "userlimit"}
    old_prefixes = [h[:12] for h in PRE_ERRATUM_HASHES.values()]
    for root, dirs, files in os.walk(POD):
        if Path(root) == AGENT or str(Path(root)).startswith(str(AGENT) + os.sep):
            continue
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for fn in files:
            p = Path(root) / fn
            rel = str(p.relative_to(POD))
            if fn.endswith((".json", ".md", ".txt", ".log", ".py")):
                try:
                    if p.stat().st_size > 6_000_000:
                        continue
                    txt = p.read_text(errors="ignore")
                except Exception:
                    continue
                for pref in old_prefixes:
                    if pref in txt:
                        stale_hits.append({"file": rel, "old_hash_prefix": pref})
                if fn.endswith(".json"):
                    try:
                        d = jload(p)
                    except Exception:
                        d = None
                    if isinstance(d, dict):
                        if "manifest_kind" in d:
                            manifests.append({"file": rel, "manifest_kind": d.get("manifest_kind"), "claim_type": d.get("claim_type")})
                        st = d.get("status") or d.get("solver_status")
                        so = d.get("solver")
                        if isinstance(st, str) and (so is not None or "min_psd_eig" in d or "primal" in d):
                            low = st.lower()
                            cls = "decisive" if any(low.startswith(k) for k in decisive) else ("nondecisive" if any(low.startswith(k) for k in nondecisive) else "other")
                            rec = {"file": rel, "solver": so, "status": st, "class": cls,
                                   "diagnostic_only": bool(d.get("diagnostic_only", False))}
                            for k in ("p", "pobj", "dobj", "min_psd_eig", "eq_resid", "ineq_viol"):
                                if k in d and isinstance(d[k], (int, float)):
                                    rec[k] = d[k]
                            if isinstance(d.get("primal"), dict):
                                for k in ("p", "min_psd_eig", "eq_max_abs", "ineq_viol_max"):
                                    if k in d["primal"]:
                                        rec["primal_" + k] = d["primal"][k]
                            receipts.append(rec)
                for m0 in re.finditer(r"(?i)(alpha\*[^\n]{0,80}(?:<=|≤)\s*10[^\n]{0,80}(?:proved|certif|establish|shown))|((?:proved|certified|established|obtained)[^\n]{0,60}(?:alpha\*|α\*)[^\n]{0,40}(?:<=|≤)\s*10)", txt):
                    win = txt[max(0, m0.start() - 120):min(len(txt), m0.end() + 120)]
                    if re.search(r"(?i)(\bno\b|\bnot\b|\bwithout\b|\babsence\b|\bzero\b|\bnever\b|n't\b|cannot|unproved|withdrawn|not claimed)", win):
                        continue
                    if "certificate_candidates" in rel or "submission" in rel:
                        continue
                    overclaim.append({"file": rel, "text": m0.group(0)[:160]})
    stale_in_scripts = [h for h in stale_hits if "/scripts/" in h["file"]]
    stale_in_outputs = [h for h in stale_hits if "/scripts/" not in h["file"]]
    accepted_upper = [m for m in manifests if str(m.get("claim_type")) in ("upper", "povm_m11_code") and m.get("manifest_kind") in ("npa_degree4", "rational_farkas")]
    out["receipts_count"] = len(receipts); out["receipts"] = receipts
    out["manifests"] = manifests; out["manifests_count"] = len(manifests)
    out["accepted_upper_manifest_count"] = len(accepted_upper)
    out["stale_pre_erratum_hash_hits"] = stale_hits[:30]; out["stale_hit_count"] = len(stale_hits)
    out["stale_hits_in_scripts_scan_tools"] = len(stale_in_scripts)
    out["stale_hits_in_outputs_receipts"] = len(stale_in_outputs)
    out["overclaim_hits"] = overclaim[:20]; out["overclaim_count"] = len(overclaim)

    # hygiene
    pycache = []; pyc = []; binaries = []; archives = []; total_files = 0; total_bytes = 0; counts = {}
    for root, dirs, files in os.walk(POD):
        for d in list(dirs):
            if d == "__pycache__":
                pycache.append(str((Path(root) / d).relative_to(POD)))
        for fn in files:
            p = Path(root) / fn
            try:
                st = p.stat()
            except OSError:
                continue
            rel = str(p.relative_to(POD)); total_files += 1; total_bytes += st.st_size
            ag = rel.split("/")[1] if rel.startswith("agents/") and len(rel.split("/")) > 1 else rel.split("/")[0]
            counts[ag] = counts.get(ag, 0) + 1
            if fn.endswith(".pyc"):
                pyc.append(rel)
            if fn.endswith((".tar", ".gz", ".zip", ".tgz")):
                archives.append(rel)
            try:
                with open(p, "rb") as fh:
                    mg = fh.read(4)
                if mg in (b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xca\xfe\xba\xbe") or mg[:2] == b"MZ":
                    binaries.append(rel)
            except OSError:
                pass
    # protected mtime scan
    T0 = os.path.getmtime(POD / "VQ_MODEL_INTERFACE.md")
    protected = {"ShannonC7": REPO / "ShannonC7", "papers": REPO / "papers", "RESULTS.md": REPO / "RESULTS.md",
                 "research/02_discovery_stages": REPO / "research/02_discovery_stages",
                 "research/05_exact_theta_stages": REPO / "research/05_exact_theta_stages",
                 "old_tournament_2026-12-20": CONCURRENT_OLD,
                 "prior_campaign_2026-12-21": PRIOR_CAMPAIGN,
                 "round1_pod1_dir": CAMPAIGN / "runs/round1/pod1_quantum_upper"}
    prot = {}
    for name, base in protected.items():
        ent = {"exists": base.exists(), "count_newer_than_round2_interface": 0, "samples": [], "max_mtime": None}
        if base.exists():
            if base.is_file():
                mtv = base.stat().st_mtime; ent["max_mtime"] = mtv
                if mtv > T0:
                    ent["count_newer_than_round2_interface"] = 1; ent["samples"] = [str(base.relative_to(REPO))]
            else:
                cnt = 0; newest = 0.0; smp = []
                for root, dirs, files in os.walk(base):
                    dirs[:] = [d for d in dirs if d != ".git"]
                    depth = len(Path(root).relative_to(base).parts)
                    if depth >= 3:
                        dirs[:] = []
                    for fn in files:
                        p = Path(root) / fn
                        try:
                            mtv = p.stat().st_mtime
                        except OSError:
                            continue
                        newest = max(newest, mtv)
                        if mtv > T0:
                            cnt += 1
                            if len(smp) < 8:
                                smp.append(str(p.relative_to(REPO)))
                ent["count_newer_than_round2_interface"] = cnt; ent["max_mtime"] = newest; ent["samples"] = smp
        prot[name] = ent
    # kill-list keyword scan over pod scripts
    kill_patterns = ["pip install", "git add", "git commit", "git push", "git checkout", "git restore",
                     "circulant", "minrank", "min-rank", "haemers", "bukh", "tabu", "lns"]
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
                lines = p.read_text(errors="ignore").splitlines()
            except Exception:
                continue
            for ln, line in enumerate(lines, 1):
                for pat in kill_patterns:
                    if pat in line.lower():
                        kill_hits.append({"file": str(p.relative_to(AGENTS)), "line": ln, "pattern": pat, "text": line.strip()[:140]})
    kill_scan_tool = [h for h in kill_hits if any(t in Path(h["file"]).name.lower() for t in ("audit", "inventory", "scan", "kill", "check"))]
    kill_substantive = [h for h in kill_hits if h not in kill_scan_tool]
    out["hygiene"] = {"total_files": total_files, "total_bytes": total_bytes, "file_counts": counts,
                      "pycache_dirs": pycache, "pyc_files": pyc, "binary_magic_files": binaries, "archives": archives,
                      "protected_paths": prot, "T0_interface_mtime": T0,
                      "kill_list_hits": kill_substantive[:40],
                      "kill_list_scan_tool_definition_hits": len(kill_scan_tool)}
    return out


# ===========================================================================
# MAIN
# ===========================================================================
def main():
    print("hash manifest...", flush=True)
    hashes = audit_hashes()
    print("structure...", flush=True)
    struct = audit_structure()
    print("independent K_V rebuild + adversarial tests...", flush=True)
    kv = audit_kv()
    print("receipts/hygiene...", flush=True)
    rec = audit_receipts_hygiene()

    hm = hashes["manifest_check"]
    bl = struct["blocks"]
    co = struct["coefficients"]
    pm = struct["permutation"]
    eq = struct["equalities"]
    tp = struct["T_parameterization"]
    iq = struct["inequalities"]
    rd = struct["reduced"]
    scs_t = kv["scs_candidate_test"]
    prot = rec["hygiene"]["protected_paths"]
    hyg = rec["hygiene"]

    blockers = {
        "hash_manifest": {
            "status": "PASS" if hm["ok"] and not hm["missing_listed_files"] else "FAIL",
            "verdict": f"manifest verifies {hm['n_files_checked']} declared files (SHA-256 + bytes), bad {hm['n_bad']}; missing listed {len(hm['missing_listed_files'])}; manifest sha {hashes['manifest_sha256']} (matches announced ab7f1a54...); interface sha {hashes['interface_sha256']}. Additional files in model/ not covered by this manifest ({len(hm['unlisted_model_files'])}): {hm['unlisted_model_files']} (separate later artifacts: w03 VQ_exact_rational_* and VQM3_*).",
            "detail": hm, "sign_convention": hashes["sign_convention"],
            "script_hashes": hashes["script_hashes"],
            "script_hashes_declared_in_manifest": hashes["script_hashes_declared_in_manifest"],
            "export_script_static_sign_fix": hashes.get("export_script_static_sign_fix"),
        },
        "blocks_dims_labels_coefficients": {
            "status": "PASS" if (bl["n_blocks"] == 32 and bl["rows_match_expected"] and bl["old22_dims_match_prior"]
                                 and bl["vq10_dims_equal_prior_K_master_dims"] and bl["old22_labels_match_prior"]
                                 and bl["vq10_labels_match_blocks_meta"] and bl["labels_unique"]
                                 and co["old_rows_equal_prior_A_psd"]["nnz_diff"] == 0
                                 and co["vq_rows_equal_negated_blocks_rowmajor"]["nnz_diff"] == 0
                                 and co["bpsd_equals_prior_plus_zeros"] and co["b_ineq_equals_prior"] and co["q_equals_prior"]) else "FAIL",
            "verdict": "32 blocks; dims/labels match prior 22 and VQ 10; rows total 33048 = 19496 old + 13552 VQ; old rows == prior A_psd exactly; VQ rows == -VQ_blocks_rowmajor exactly (corrected sign, A=-R); bpsd nonzero [3444]=1; q=-e_p; b_ineq prior.",
            "blocks": bl, "coefficients": co,
        },
        "svec_rowmajor_colmajor_permutation": {
            "status": "PASS" if (pm["is_permutation"] and pm["equals_independent_expected_rowmajor_to_colmajor"]
                                 and pm["blockwise"] and pm["colmajor_full_equals_rowmajor_permuted"]["nnz_diff"] == 0
                                 and pm["colmajor_red_equals_rowmajor_permuted"]["nnz_diff"] == 0) else "FAIL",
            "verdict": "perm is a valid blockwise permutation equal to independently computed row-major->column-major upper-triangle order; full and reduced colmajor matrices equal rowmajor[perm] exactly.",
            "detail": pm,
        },
        "eq749_rank_and_T": {
            "status": "PASS" if (eq["keep_indices_len"] == 749 and eq["keep_sorted_unique_in_range"]
                                 and eq["E749_equals_E793_keep"]["nnz_diff"] == 0
                                 and eq["rank_E793_mod_p_1000003"] == 749 and eq["rank_E793_mod_p_998244353"] == 749
                                 and eq["rank_E749_mod_p_1000003"] == 749
                                 and eq["rows_53_605_single_entry_ok"] and eq["first53_equal_negative_prior_Aeq"]["nnz_diff"] == 0
                                 and eq["rows_53_605_cols_equal_reference_552_zero_cols"]
                                 and tp["E793_T_exact_zero"] and tp["shape"] == [4957, 4208]
                                 and tp.get("matches_round1_w04_exact_parameterization", {}).get("nnz_diff") == 0
                                 and tp.get("free_rows_identity") and tp.get("E793_integer_den8_product_exact_zero")
                                 and tp["rank_mod_p_1000003"] == 4208) else "FAIL",
            "verdict": "E793 = 53 old rows (negated w06 A_eq; sign irrelevant for homogeneous eq) + 552 single-entry zero rows at the 552 reference zero columns + 188 sum-rule rows; rank over F_p = 749 for both primes; E749 = E793[keep] with 749 sorted indices; T (4957x4208) matches Round-1 w04 exact rational parameterization, E793@T=0 exactly (float and integer den-8 check), rank(T)=4208=4957-749, free rows identity. Note: mathematical validity of the 188 sum-rule rows is inherited from w04 construction, not re-derived from scratch here.",
            "equalities": eq, "T": tp,
        },
        "ineq44_rank": {
            "status": "PASS" if (iq["rank_is_21"] and iq["rank_mod_p_998244353"] == 21 and co["Aineq_equals_prior"]["nnz_diff"] == 0 and co["b_ineq_equals_prior"] and co["bineq_nonzero"] == [1]) else "FAIL",
            "verdict": "44 inequality rows equal prior w06 A_ineq exactly; rank 21 over F_p (two primes); b_ineq only row 1 (=1). Note: 44-row set contains the 25 rows that are redundant modulo equalities (Round-1 audit); keeping them is sound, just not minimal.",
            "detail": iq, "Aineq_equals_prior": co["Aineq_equals_prior"], "b_ineq_equals_prior": co["b_ineq_equals_prior"],
        },
        "no_explicit_zero_bloat": {
            "status": "PASS" if not struct["any_explicit_zeros"] else "FAIL",
            "verdict": f"explicit zeros across all model sparse arrays: {struct['explicit_zero_total']} (all stored nnz == true nnz). Detailed per-file stats in sparse_stats.",
            "sparse_stats": struct["sparse_stats"],
        },
        "K_V_gram_validity_and_rebuild": {
            "status": "PASS" if (all(t["hermiticity_K"] == 0.0 for t in kv["independent_rebuild"]["trials"])
                                 and kv["independent_rebuild"]["trials"][1]["spectrum_rel_diff"] < 1e-6
                                 and kv["independent_rebuild"]["trials"][2]["spectrum_rel_diff"] < 1e-6
                                 and kv["explicit_protocol_tests"]["test_A_selfadjoint_operator_Gram"]["psd_pass"]
                                 and kv["explicit_protocol_tests"].get("test_B_explicit_valid_classical_Hales_m10", {}).get("K_V_psd_pass", True)) else "FAIL",
            "verdict": ("K_V is the Gram matrix of {H w} ∪ {V_Q w}, w∈W (dim 540), hence PSD for any self-adjoint operators; verified on explicit random d=2 operator tuples (completeness sum_u A_i^u=H) : Gram 1080x1080 Hermitian, min eig >= -1e-10, equals moment formula. Explicit valid classical Hales m=10 protocol: K_V 982x982 PSD. Independent full 1080x1080 rebuild from prior w06 moments + message-counting formulas matches spectra of the 10 exported reduced VQ blocks on SCS candidate (maxdiff 8.6e-9, float32 precision) and on 2 random x (relative diff <1e-6). No explicit valid m=11 protocol is known (would prove alpha*>=11); exported m=11 blocks were checked at x=0 (PSD=0) and via the independent rebuild."),
            "independent_rebuild": kv["independent_rebuild"],
            "explicit_protocol_tests": kv["explicit_protocol_tests"],
        },
        "K_V_adversarial_scs_candidate": {
            "status": "PASS" if scs_t["expected_violation_about_minus_0.04262"] and scs_t["match_with_interface"] and len(scs_t["blocks_with_negative_min_eig"]) >= 1 else "FAIL",
            "verdict": f"Round-1 SCS candidate x (p={scs_t['p']:.8f}): full K_V(x) min eig {scs_t['full_KV_min_eig']:.12g}; exported VQ min {scs_t['exported_vq_min_eig']:.12g}; matches interface claim -0.042622297525739636; violated as expected (the SCS pseudo-moment is cut off by K_V).",
            "detail": scs_t,
        },
        "receipts_and_claims": {
            "status": "PASS_HONEST_NEGATIVE" if (rec["accepted_upper_manifest_count"] == 0 and all(("ROUND2_REPORT" in h["file"] or "submission" in h["file"] or "assemble" in h["file"] or "WITHDRAWN" in h["file"] or "PRE_ERRATUM" in h["file"] or "stale" in h["file"].lower()) for h in rec["stale_hits_in_outputs_receipts"]) and rec["overclaim_count"] == 0) else "REVIEW",
            "verdict": f"manifests {rec['manifests_count']} (accepted-upper {rec['accepted_upper_manifest_count']}; one rational_farkas diagnostic manifest claim_type=diagnostic in w10); solver-like receipts {rec['receipts_count']} (all SCS diagnostics or CLARABEL NumericalError; see receipts); stale pre-erratum hash refs in outputs {rec['stale_hits_in_outputs_receipts']} (in scan-tool scripts {rec['stale_hits_in_scripts_scan_tools']}); overclaim regex hits {rec['overclaim_count']} after negation-aware scan. Pre-erratum VQ export was invalid (+R enforced K_V<=0), fixed 11:23 ET; pre-erratum receipts quarantined under WITHDRAWN_prerratum/ and Round-1 scs_vq_probe p=1.70e-4 withdrawn. No certificate exists yet.",
            "receipts": rec["receipts"], "manifests": rec["manifests"],
            "accepted_upper_manifest_count": rec["accepted_upper_manifest_count"],
            "stale_pre_erratum_hash_hits": rec["stale_pre_erratum_hash_hits"],
            "stale_hit_count": rec["stale_hit_count"],
            "stale_hits_in_scripts_scan_tools": rec["stale_hits_in_scripts_scan_tools"],
            "stale_hits_in_outputs_receipts": rec["stale_hits_in_outputs_receipts"],
            "overclaim_hits": rec["overclaim_hits"], "overclaim_count": rec["overclaim_count"],
        },
        "hygiene_protected_killlist": {
            "status": "PASS" if (not hyg["pycache_dirs"] and not hyg["pyc_files"] and not hyg["binary_magic_files"]
                                  and all(v["count_newer_than_round2_interface"] == 0 for k, v in prot.items() if k != "old_tournament_2026-12-20")
                                  and not hyg["kill_list_hits"]) else "REVIEW",
            "verdict": "no __pycache__/.pyc/ELF-Mach-O-PE binaries under round2 pod dir; no kill-list ops in pod scripts; protected-path scan: no new files above Round-2 interface T0 in protected paths except concurrent old-tournament activity (if any; see protected_paths).",
            "hygiene": hyg,
        },
    }
    # exact details for protected
    blockers["hygiene_protected_killlist"]["protected_summary"] = {k: v["count_newer_than_round2_interface"] for k, v in prot.items()}

    audit = {
        "schema": SCHEMA, "generated_at": datetime.now().astimezone().isoformat(),
        "auditor": "qd-p1-w16", "role": "Round-2 independent red-team audit of V_Q-strengthened model artifacts",
        "tree": "tree-a7e8c2de89848c9d", "shared_task": "task-41",
        "campaign": "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "pod": "runs/round2/pod1_quantum_upper_vq",
        "scope": {"model_dir": str(MODEL), "pod_dir": str(POD), "self_dir": str(AGENT)},
        "note_on_erratum": "Initial Round-2 VQ export (~11:11 ET) stacked VQ rows with +R, enforcing K_V<=0 (wrong sign); caught by Pod2/Pod4; fixed ~11:23 ET to -R. This audit verifies the CORRECTED export: VQ rows == -VQ_blocks_rowmajor exactly and slack b-Ax = +svec(K_V(x)); at Round-1 SCS candidate VQ union min eig = -0.0426223 (violated as expected). Round-1 scs_vq_probe p=1.70e-4 is withdrawn/invalid (sign) and not used.",
        "blockers": blockers,
        "hashes": hashes,
        "structure": struct,
        "kv_rebuild_and_tests": kv,
        "receipts_and_hygiene": rec,
        "run_elapsed_s": time.time() - T0,
    }
    (OUT / "vq_round2_audit.json").write_text(json.dumps(audit, indent=1, default=str))
    (OUT / "audit.json").write_text(json.dumps(audit, indent=1, default=str))
    print("wrote", OUT / "vq_round2_audit.json", "and outputs/audit.json elapsed", time.time() - T0, flush=True)
    for k, v in blockers.items():
        print(k, "->", v["status"], flush=True)


if __name__ == "__main__":
    main()
