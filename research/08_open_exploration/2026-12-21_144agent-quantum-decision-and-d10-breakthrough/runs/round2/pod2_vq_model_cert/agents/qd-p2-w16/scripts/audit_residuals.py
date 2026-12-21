#!/usr/bin/env python3
"""Independent residual audit of Pod-1 Round-1 SCS points and the Round-2
canonical V_Q-strengthened model.  Uses only numpy/scipy and raw sparse
matrices; does NOT import Pod-1 construction/verification code.

Conventions checked independently:
  * raw w06 export A.npz rows: PSD first (19496), then 53 old eq, then 44 ineq
  * PSD slack s = b - A x (row-major sqrt2 realified svec; offdiag = v/sqrt2)
  * homogeneous point z = [x_red(4378), tau]; normalized original point x/tau
  * round-2 model: 32 blocks = 22 prior + 10 VQ, 749 augmented equalities
"""
import os, sys, json, hashlib, time, math
import numpy as np
import scipy.sparse as sp

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
PRIOR = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough")
EXP = os.path.join(PRIOR, "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")
R1 = os.path.join(CAMP, "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs")
W04 = os.path.join(CAMP, "runs/round1/pod1_quantum_upper/agents/qd-p1-w04/outputs")
R2 = os.path.join(CAMP, "runs/round2/pod1_quantum_upper_vq")
R2M = os.path.join(R2, "model")
MYD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(MYD, "outputs")
os.makedirs(OUT, exist_ok=True)
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def jload(path):
    with open(path, "r") as f:
        return json.load(f)

def npy_load(path):
    with open(path, "rb") as f:
        return np.load(f)

def npz_load(path):
    with np.load(path, allow_pickle=True) as z:
        return {k: z[k] for k in z.files}

def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def sparse_diff(A, B, label):
    D = (A - B).tocsr()
    D.eliminate_zeros()
    mx = float(np.max(np.abs(D.data))) if D.nnz else 0.0
    P("  sparse diff %s: nnz=%d max_abs=%.3e" % (label, D.nnz, mx))
    return {"nnz": int(D.nnz), "max_abs": mx}

# ---------------- load model metadata / raw export ----------------
meta = jload(os.path.join(EXP, "block_metadata.json"))
psd_meta = meta["psd_meta"]
old_dims = [int(p["nreal"]) for p in psd_meta]
old_labels = [p["label"] for p in psd_meta]
psd_end = sum(int(p["row_count"]) for p in psd_meta)
neq_raw = int(meta["n_zero_rows"]); nineq = int(meta["n_nonneg_rows"])
ineq_labels = list(meta["ineq_labels"]); eq_labels_raw = list(meta["eq_labels"])
assert psd_end == 19496 and neq_raw == 53 and nineq == 44
Araw = sp.load_npz(os.path.join(EXP, "A.npz")).tocsr()
braw = npy_load(os.path.join(EXP, "b.npy")); qraw = npy_load(os.path.join(EXP, "q.npy"))
Araw_psd = Araw[:psd_end]; Araw_eq = Araw[psd_end:psd_end + neq_raw]; Araw_ineq = Araw[psd_end + neq_raw:psd_end + neq_raw + nineq]
braw_psd = braw[:psd_end]; braw_eq = braw[psd_end:psd_end + neq_raw]; braw_ineq = braw[psd_end + neq_raw:psd_end + neq_raw + nineq]
P("raw export: A=%s b nz=%s q nz=%s" % (Araw.shape, np.flatnonzero(braw).tolist(), np.flatnonzero(qraw).tolist()))

# reduction map round 1
rm = npz_load(os.path.join(R1, "reduction_map.npz"))
T4378 = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(int(x) for x in rm["T_shape"]))
P("round1 reduction_map T=%s free=%d pivot=%d zero=%d" % (T4378.shape, len(rm["free_cols"]), len(rm["pivot_cols"]), len(rm["zero_cols"])))

# round1/round2 equality systems
A746 = sp.load_npz(os.path.join(R1, "A_aug_rows.npz")).tocsr()
lab746 = jload(os.path.join(R1, "A_aug_labels.json"))["labels"]
labels793 = jload(os.path.join(W04, "augmented_labels_full.json"))["labels"]
E793 = sp.load_npz(os.path.join(W04, "E_aug_full_793.npz")).tocsr()
A749 = sp.load_npz(os.path.join(R2M, "VQ_full_Aeq749.npz")).tocsr()
A793 = sp.load_npz(os.path.join(R2M, "VQ_full_Aeq793_all.npz")).tocsr()
idx749 = npy_load(os.path.join(R2M, "VQ_eq749_row_indices.npy"))
labels749 = [labels793[int(j)] for j in idx749]
Apsd2 = sp.load_npz(os.path.join(R2M, "VQ_full_Apsd_rowmajor.npz")).tocsr()
Apsd2_col = sp.load_npz(os.path.join(R2M, "VQ_full_Apsd_colmajor.npz")).tocsr()
Aineq2 = sp.load_npz(os.path.join(R2M, "VQ_full_Aineq44.npz")).tocsr()
b_psd2 = npy_load(os.path.join(R2M, "VQ_full_bpsd.npy")); b_ineq2 = npy_load(os.path.join(R2M, "VQ_full_bineq.npy"))
q2 = npy_load(os.path.join(R2M, "VQ_full_q.npy")); dims2 = npy_load(os.path.join(R2M, "VQ_psd_dims.npy"))
perm = npy_load(os.path.join(R2M, "VQ_svec_col_row_perm.npy"))
T4208_path = os.path.join(R2M, "VQ_T_4208_float.npz")
T4208 = sp.load_npz(T4208_path).tocsr()
psd_labels2 = jload(os.path.join(R2M, "VQ_psd_labels.json"))["labels"]
P("round2 model: Apsd=%s Aineq=%s A749=%s dims=%s labels=%d" % (Apsd2.shape, Aineq2.shape, A749.shape, dims2.tolist(), len(psd_labels2)))

# ---------------- model consistency / hashes ----------------
cons = {"hashes": {}, "arrays": {}, "equalities": {}}
man = jload(os.path.join(R2M, "VQ_MODEL_SHA256.json"))
for fname, rec in man["files"].items():
    h = sha_file(os.path.join(R2M, fname))
    cons["hashes"][fname] = {"expected": rec["sha256"], "actual": h, "match": h == rec["sha256"], "bytes": os.path.getsize(os.path.join(R2M, fname))}
for fname, rec in man.get("extra_files", {}).items():
    h = sha_file(os.path.join(R2M, fname))
    cons["hashes"][fname] = {"expected": rec["sha256"], "actual": h, "match": h == rec["sha256"], "bytes": os.path.getsize(os.path.join(R2M, fname))}
P("model hashes: %d checked, all_match=%s" % (len(cons["hashes"]), all(v["match"] for v in cons["hashes"].values())))
cons["arrays"]["Apsd_old_vs_raw"] = sparse_diff(Apsd2[:psd_end], Araw_psd, "Apsd[:19496] vs raw")
cons["arrays"]["Aineq_vs_raw"] = sparse_diff(Aineq2, Araw_ineq, "Aineq vs raw")
# sign check of VQ tail against exported R block rows (VQ_blocks_rowmajor.npz)
cons["arrays"]["vq_tail_sign"] = {}
with np.load(os.path.join(R2M, "VQ_blocks_rowmajor.npz")) as vz:
    off = psd_end
    for k in range(10):
        Rk = vz[f"R{k}"].astype(np.float64)
        Ak = Apsd2[off:off + Rk.shape[0]]
        Rk_sp = sp.csr_matrix(Rk)
        Dm = (Ak + Rk_sp).tocsr(); Dm.eliminate_zeros()
        Dp = (Ak - Rk_sp).tocsr(); Dp.eliminate_zeros()
        cons["arrays"]["vq_tail_sign"][f"R{k}"] = {
            "rows": int(Rk.shape[0]),
            "max_abs_A_minus_plusR": float(np.max(np.abs(Dp.data))) if Dp.nnz else 0.0,
            "max_abs_A_minus_minusR": float(np.max(np.abs(Dm.data))) if Dm.nnz else 0.0,
        }
        off += Rk.shape[0]
cons["sign_convention"] = man.get("sign_convention")
cons["vq_tail_is_minus_R"] = bool(all(v["max_abs_A_minus_minusR"] < 1e-12 for v in cons["arrays"]["vq_tail_sign"].values()))
P("VQ tail A=-R check: %s (R0 A+R max=%s, A-R max=%s)" % (cons["vq_tail_is_minus_R"],
    cons["arrays"]["vq_tail_sign"]["R0"]["max_abs_A_minus_plusR"], cons["arrays"]["vq_tail_sign"]["R0"]["max_abs_A_minus_minusR"]))

cons["arrays"]["b_psd_max_abs"] = float(np.max(np.abs(b_psd2[:psd_end] - braw_psd)))
cons["arrays"]["b_psd_tail_max_abs"] = float(np.max(np.abs(b_psd2[psd_end:])))
cons["arrays"]["b_ineq_max_abs"] = float(np.max(np.abs(b_ineq2 - braw_ineq)))
cons["arrays"]["q_max_abs"] = float(np.max(np.abs(q2 - qraw)))
cons["arrays"]["dims_match"] = bool(np.array_equal(dims2, np.array(old_dims + [84,40,24,12,48,24,48,24,96,48])))
cons["arrays"]["labels_tail"] = psd_labels2[:22] == old_labels
cons["arrays"]["col_is_row_permuted"] = bool((Apsd2_col - Apsd2[perm]).nnz == 0)
# A749 = A793[idx]
D = (A793[idx749] - A749).tocsr(); D.eliminate_zeros(); cons["equalities"]["A749_select_diff_nnz"] = int(D.nnz)
cons["equalities"]["A793_rank_reported"] = 749
cons["equalities"]["T4208_shape"] = list(T4208.shape)
cons["equalities"]["A793_T_nnz"] = int((E793 @ T4208).nnz)
cons["equalities"]["A749_T_nnz"] = int((A749 @ T4208).nnz)
# which rows of A749 are not literally present in A746?
sigs746 = set()
for i in range(A746.shape[0]):
    r = A746.getrow(i)
    sigs746.add((tuple(r.indices.tolist()), tuple(r.data.tolist())))
missing_idx = []
for i in range(A749.shape[0]):
    r = A749.getrow(i)
    sig = (tuple(r.indices.tolist()), tuple(r.data.tolist()))
    if sig not in sigs746:
        missing_idx.append(i)
cons["equalities"]["n_A746_rows"] = int(A746.shape[0])
cons["equalities"]["n_A749_rows"] = int(A749.shape[0])
cons["equalities"]["A749_rows_not_literally_in_A746"] = [int(i) for i in missing_idx]
cons["equalities"]["labels_of_those_rows"] = [labels749[i] for i in missing_idx]
P("A749 rows not literally in A746: %d -> %s" % (len(missing_idx), [(int(i), labels749[i]) for i in missing_idx]))
# family labels for 749
def fam(lbl):
    if lbl.startswith("b_closed") or lbl.startswith("sum_row"): return "old"
    if lbl.startswith("zero_X"): return "zero_X"
    if lbl.startswith("zero_E"): return "zero_E"
    if lbl.startswith("zero_T"): return "zero_T"
    if lbl.startswith("SX"): return "SX"
    if lbl.startswith("SE"): return "SE"
    if lbl.startswith("ST2"): return "ST2"
    if lbl.startswith("ST"): return "ST"
    return lbl.split("_")[0]
cons["equalities"]["family_counts_749"] = {k: sum(1 for l in labels749 if fam(l) == k) for k in sorted(set(fam(l) for l in labels749))}
cons["equalities"]["family_counts_746"] = {k: sum(1 for l in lab746 if fam(l) == k) for k in sorted(set(fam(l) for l in lab746))}
cons["hashes_all_match"] = bool(all(v["match"] for v in cons["hashes"].values()))

# list round-2 Pod1 candidate files present (any new points?)
r2files = []
for dp, dn, fn in os.walk(R2):
    for f in fn:
        if any(t in f.lower() for t in ("scs", "x_", "probe", "primal", "candidate")) or f.endswith(".npz"):
            if "/model/" not in dp.replace("\\", "/") or "candidate" in f.lower():
                r2files.append(os.path.relpath(os.path.join(dp, f), R2))
cons["round2_pod1_files"] = sorted(r2files)
P("round2 Pod1 files matching point/probe patterns:", cons["round2_pod1_files"])

# ---------------- point evaluation ----------------
def svec_to_matrix(v, d):
    """Inverse row-major sqrt2 svec of symmetric d x d."""
    M = np.zeros((d, d), dtype=float)
    k = 0
    for i in range(d):
        for j in range(i, d):
            val = v[k] / math.sqrt(2.0) if i != j else v[k]
            M[i, j] = val; M[j, i] = val
            k += 1
    assert k == len(v)
    return M

def eval_psd_blocks(svec, dims, labels):
    mins = {}; maxs = {}; all_min = 1e300; worst = None
    off = 0
    for d, lab in zip(dims, labels):
        cnt = d * (d + 1) // 2
        M = svec_to_matrix(svec[off:off + cnt], d)
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        mins[lab] = float(ev[0]); maxs[lab] = float(ev[-1])
        # also compute min with numpy eigh on symmetric M; Hermiticity exact by construction
        if ev[0] < all_min:
            all_min = float(ev[0]); worst = lab
        off += cnt
    assert off == len(svec)
    return mins, maxs, all_min, worst

def top_violations(resid, labels, k=8, thresh=1e-10):
    idx = np.argsort(-np.abs(resid))
    rows = []
    for j in idx:
        if abs(resid[j]) <= thresh and len(rows) >= 1:
            continue
        rows.append({"row": int(j), "label": str(labels[j]), "residual": float(resid[j])})
        if len(rows) >= k: break
    return rows

def family_max(resid, labels):
    out = {}
    for j, l in enumerate(labels):
        f = fam(l)
        out[f] = max(out.get(f, 0.0), abs(float(resid[j])))
    return out

points = {}
# scs_probe_x (reduced 4378)
zzx = npz_load(os.path.join(R1, "scs_probe_x.npz")); xr = np.asarray(zzx["x"], dtype=float).ravel()
xfull = np.asarray(T4378 @ xr, dtype=float).ravel()
points["scs_probe_x"] = {"x_full": xfull, "tau": 1.0, "p_raw": float(xfull[0]),
                          "reconstruction": "T4378 @ scs_probe_x['x']", "stored_var_dim": int(xr.size),
                          "zero_cols_max_abs": float(np.max(np.abs(xfull[rm["zero_cols"].astype(int)])))}
# scs_aug_x (full)
zzx = npz_load(os.path.join(R1, "scs_aug_x.npz")); xf = np.asarray(zzx["x"], dtype=float).ravel()
points["scs_aug_x"] = {"x_full": xf, "tau": 1.0, "p_raw": float(xf[0]), "reconstruction": "direct full x (4957)",
                       "zero_cols_max_abs": float(np.max(np.abs(xf[rm["zero_cols"].astype(int)])))}
# scs_vq_x (full)
zzx = npz_load(os.path.join(R1, "scs_vq_x.npz")); xf = np.asarray(zzx["x"], dtype=float).ravel()
points["scs_vq_x"] = {"x_full": xf, "tau": 1.0, "p_raw": float(xf[0]), "reconstruction": "direct full x (4957)",
                      "zero_cols_max_abs": float(np.max(np.abs(xf[rm["zero_cols"].astype(int)])))}
# homog_feas_z
zzx = npz_load(os.path.join(R1, "homog_feas_z.npz")); zz = np.asarray(zzx["z"], dtype=float).ravel()
xr = zz[:-1]; tau = float(zz[-1]); xfull = np.asarray(T4378 @ xr, dtype=float).ravel()
points["homog_feas_z"] = {"x_full": xfull, "tau": tau, "p_raw": float(xfull[0]),
                          "reconstruction": "T4378 @ homog_feas_z['z'][:-1], tau=z[-1]",
                          "zero_cols_max_abs": float(np.max(np.abs(xfull[rm["zero_cols"].astype(int)])))}

# Pod1 reported JSONs
rep = {
    "scs_probe_x": jload(os.path.join(R1, "scs_probe.json")),
    "scs_aug_x": jload(os.path.join(R1, "scs_aug_probe.json")),
    "scs_vq_x": jload(os.path.join(R1, "scs_vq_probe.json")),
    "homog_feas_z": jload(os.path.join(R1, "homog_feas_probe.json")),
}
rawcheck = jload(os.path.join(R1, "scs_candidate_raw_check.json"))
vqprobe = jload(os.path.join(R1, "vq_block_probe.json"))
vqatscs = jload(os.path.join(R1, "vq_blocks_at_scs.json"))

# index helpers
clique_idx = list(range(12, 22))
vq_idx = list(range(22, 32))
old_idx = list(range(12))

def evaluate_point(name, rec):
    xfull = rec["x_full"]; tau = rec["tau"]
    xn = xfull / tau  # normalized original t=1 point
    p_raw = float(xfull[0]); p_norm = float(xn[0])
    out = {"tau": tau, "p_raw": p_raw, "p_normalized": p_norm,
           "p_over_tau": p_norm, "d_eff_from_p": float(1.0 / (49.0 * p_norm)) if p_norm != 0 else None,
           "p_raw_minus_1_over_49": float(p_raw - 1.0 / 49.0),
           "x_full_l2": float(np.linalg.norm(xfull)), "zero_cols_max_abs": rec["zero_cols_max_abs"]}
    # --- original raw 22 PSD blocks on normalized point ---
    svec_norm_old = braw_psd - (Araw_psd @ xn)
    mins_old, maxs_old, min_old, worst_old = eval_psd_blocks(svec_norm_old, old_dims, old_labels)
    out["old22_min_eigs"] = mins_old; out["old22_max_eigs"] = maxs_old
    out["old22_min_eig"] = min_old; out["old22_worst_block"] = worst_old
    out["clique_K_min_eig"] = min(mins_old[l] for l in old_labels[12:22])
    out["clique_K_worst_block"] = min(old_labels[12:22], key=lambda l: mins_old[l])
    out["old12_min_eig"] = min(mins_old[l] for l in old_labels[:12])
    # number of blocks below thresholds
    for tol in (0.0, 1e-15, 1e-12, 1e-9, 1e-6, 1e-5):
        out["old22_count_below_%g" % tol] = int(sum(1 for l in old_labels if mins_old[l] < -tol))
    # --- VQ 10 blocks on normalized point (round2 model) ---
    svec_norm_vq = b_psd2[psd_end:] - (Apsd2[psd_end:] @ xn)
    vq_labels = psd_labels2[22:]
    mins_vq, maxs_vq, min_vq, worst_vq = eval_psd_blocks(svec_norm_vq, [int(d) for d in dims2[22:]], vq_labels)
    out["vq10_min_eigs"] = mins_vq; out["vq10_max_eigs"] = maxs_vq
    out["vq10_min_eig"] = min_vq; out["vq10_worst_block"] = worst_vq
    for tol in (0.0, 1e-15, 1e-12, 1e-9, 1e-6, 1e-5):
        out["vq10_count_below_%g" % tol] = int(sum(1 for l in vq_labels if mins_vq[l] < -tol))
    out["all32_min_eig"] = min(min_old, min_vq)
    # unnormalized homogeneous slack eigenvalues (compare Pod1 homog reported)
    if tau != 1.0:
        out["old22_min_eigs_unnormalized_homog_slack"] = {l: tau * v for l, v in mins_old.items()}
        out["old22_min_eig_unnormalized_homog_slack"] = tau * min_old
        out["vq10_min_eig_unnormalized_homog_slack"] = tau * min_vq
    # --- equalities ---
    r53 = np.asarray(Araw_eq @ xn).ravel() - braw_eq / tau
    # note: norm: Aeq x_n - b_eq; b_eq=0; for homog tau scaling same
    out["raw53_eq_max_abs"] = float(np.max(np.abs(r53))) if r53.size else 0.0
    out["raw53_eq_top"] = top_violations(r53, eq_labels_raw, k=5, thresh=1e-9)
    r746 = np.asarray(A746 @ xn).ravel()
    out["A746_eq_max_abs"] = float(np.max(np.abs(r746)))
    out["A746_eq_count_abs_gt_1e-8"] = int(np.sum(np.abs(r746) > 1e-8))
    out["A746_eq_top"] = top_violations(r746, lab746, k=8, thresh=1e-9)
    out["A746_eq_family_max_abs"] = family_max(r746, lab746)
    r749 = np.asarray(A749 @ xn).ravel()
    out["A749_eq_max_abs"] = float(np.max(np.abs(r749)))
    out["A749_eq_count_abs_gt_1e-8"] = int(np.sum(np.abs(r749) > 1e-8))
    out["A749_eq_top"] = top_violations(r749, labels749, k=10, thresh=1e-9)
    out["A749_eq_family_max_abs"] = family_max(r749, labels749)
    out["A749_rows_not_in_746_residuals"] = [{"row749": int(i), "label": labels749[i], "residual": float(r749[i])} for i in missing_idx]
    # --- inequalities ---
    slack = b_ineq2 - (Aineq2 @ xn)
    viol = np.maximum(-slack, 0.0)
    out["ineq_max_violation"] = float(viol.max())
    out["ineq_count_violated_gt_0"] = int(np.sum(viol > 0))
    out["ineq_count_violated_gt_1e-9"] = int(np.sum(viol > 1e-9))
    out["ineq_min_slack"] = float(slack.min())
    ii = np.argsort(-viol)
    out["ineq_top_violations"] = [{"row": int(j), "label": ineq_labels[j], "violation": float(viol[j]), "slack": float(slack[j])} for j in ii[:8]]
    # 49 p <= 1 row is row index 1 ('Np<=1')
    out["ineq_49p_le_1_slack"] = float(slack[1]); out["ineq_49p_le_1_violation"] = float(viol[1])
    if tau != 1.0:
        out["ineq_max_violation_unnormalized_homog"] = float(tau * viol.max())
        out["ineq_violation_row1_unnormalized"] = float(tau * viol[1])
    out["reported_p"] = None  # filled below
    return out

P("evaluating points ...")
for name in ["scs_probe_x", "scs_aug_x", "scs_vq_x", "homog_feas_z"]:
    P("=== evaluating", name, "===")
    rec = evaluate_point(name, points[name])
    rec["reconstruction"] = points[name]["reconstruction"]
    rec["stored_var_dim"] = points[name].get("stored_var_dim")
    rpt = rep[name]
    # reported p
    if "p" in rpt: rec["reported_p"] = float(rpt["p"])
    if "t" in rpt: rec["reported_t"] = float(rpt["t"])
    # compare reported block eigs
    diffs = {}
    if name in ("scs_probe_x", "scs_aug_x", "homog_feas_z"):
        bm = rpt["block_min_eigs"]
        # key formats: block0..21 (probe), b0..b21 (aug, homog)
        pre = "block" if name == "scs_probe_x" else "b"
        for k in range(22):
            key = pre + str(k)
            if key in bm:
                ours = rec["old22_min_eigs_unnormalized_homog_slack" if name == "homog_feas_z" else "old22_min_eigs"][old_labels[k]]
                diffs[key] = {"reported": float(bm[key]), "ours": float(ours), "diff": float(ours - bm[key])}
    elif name == "scs_vq_x":
        bm = rpt["block_min_eigs"]
        for k in range(12):
            key = "K0_old:" + old_labels[k].split(":", 1)[1]
            if key in bm:
                ours = rec["old22_min_eigs"][old_labels[k]]
                diffs[key] = {"reported": float(bm[key]), "ours": float(ours), "diff": float(ours - bm[key])}
        for k in range(12, 22):
            key = "K0_clique_K:" + old_labels[k].split(":", 1)[1]
            if key in bm:
                ours = rec["old22_min_eigs"][old_labels[k]]
                diffs[key] = {"reported": float(bm[key]), "ours": float(ours), "diff": float(ours - bm[key])}
        for lab in psd_labels2[22:]:
            key = "VQ_" + lab.split(":", 1)[1]
            if key in bm:
                ours = rec["vq10_min_eigs"][lab]
                diffs[key] = {"reported": float(bm[key]), "ours": float(ours), "diff": float(ours - bm[key])}
    rec["block_min_eig_comparison_to_Pod1"] = diffs
    if diffs:
        md = max(abs(v["diff"]) for v in diffs.values())
        rec["block_min_eig_comparison_max_abs_diff"] = float(md)
        P("  block min eig comparison: n=%d max_abs_diff=%.3e" % (len(diffs), md))
    # reported scalar summary comparisons
    comp = {}
    if name == "scs_probe_x":
        rc = rawcheck
        comp["rawcheck_p"] = {"reported": float(rc["p"]), "ours": rec["p_raw"]}
        comp["rawcheck_eq_max_abs"] = {"reported": float(rc["eq_max_abs"]), "ours": rec["raw53_eq_max_abs"]}
        comp["rawcheck_ineq_viol_max"] = {"reported": float(rc["ineq_viol_max"]), "ours": rec["ineq_max_violation"]}
        comp["rawcheck_psd_min_eig"] = {"reported": float(rc["psd_min_eig"]), "ours": rec["old22_min_eig"]}
        comp["probe_p"] = {"reported": float(rpt["p"]), "ours": rec["p_raw"]}
        comp["probe_ineq_viol"] = {"reported": float(rpt["ineq_viol"]), "ours": rec["ineq_max_violation"]}
        comp["probe_min_psd_eig"] = {"reported": float(rpt["min_psd_eig"]), "ours": rec["old22_min_eig"]}
        comp["vq_block_probe_K0_min_eig"] = {"reported": float(vqprobe["K0_min_eig"]), "ours_reduced_clique_min": rec["clique_K_min_eig"]}
        comp["vq_block_probe_KV_min_eig"] = {"reported": float(vqprobe["KV_min_eig"]), "ours_vq10_min": rec["vq10_min_eig"]}
        comp["vq_blocks_at_scs_union_min_eig"] = {"reported": float(vqatscs["union_min_eig"]), "ours_vq10_min": rec["vq10_min_eig"]}
    else:
        if "p" in rpt: comp["p"] = {"reported": float(rpt["p"]), "ours": rec["p_raw"] if "t" not in rpt else rec["p_raw"]}
        if "aug_eq_max" in rpt: comp["aug_eq_max"] = {"reported": float(rpt["aug_eq_max"]), "ours_A746": rec["A746_eq_max_abs"]}
        if "ineq_viol" in rpt:
            ours = rec["ineq_max_violation"] if name != "homog_feas_z" else rec["ineq_max_violation_unnormalized_homog"]
            comp["ineq_viol"] = {"reported": float(rpt["ineq_viol"]), "ours": float(ours)}
        if "min_psd_eig" in rpt:
            ours = rec["old22_min_eig"] if name != "homog_feas_z" else rec["old22_min_eig_unnormalized_homog_slack"]
            comp["min_psd_eig"] = {"reported": float(rpt["min_psd_eig"]), "ours": float(ours)}
        if name == "homog_feas_z":
            comp["t_reported_vs_ours"] = {"reported": float(rpt["t"]), "ours": rec["tau"]}
            comp["eq_p_resid_reported"] = float(rpt["eq_p_resid"])
    rec["summary_comparison_to_Pod1"] = comp
    for k, v in comp.items():
        if isinstance(v, dict) and "ours" in v:
            P("  compare %-28s reported=%.12g ours=%.12g diff=%.3e" % (k, v["reported"], v["ours"], v["ours"] - v["reported"]))
    points[name].update(rec)

# ---------------- write outputs ----------------
# remove big x_full before JSON
for nm in points:
    points[nm].pop("x_full", None)

with open(os.path.join(OUT, "model_consistency_audit.json"), "w") as f:
    json.dump(cons, f, indent=1)
with open(os.path.join(OUT, "residual_audit_table.json"), "w") as f:
    json.dump({"script": "audit_residuals.py", "agent": "qd-p2-w16",
               "status": "independent_numerical_residual_audit_only",
               "conventions": {
                   "raw_rows": "PSD 0..19495, old eq 19496..19548, ineq 19549..19592",
                   "svec": "row-major upper triangle sqrt2 realified; symmetric matrix M from slope v: diag=v, offdiag=v/sqrt2",
                   "slack": "S=b-A*x; PSD iff min eig S_matrix >=0",
                   "homog": "z=[x_red(4378),tau]; normalized original point is x_full/tau; Pod1 homog-reported eigs are tau times normalized eigs (unnormalized homogeneous slack)",
                   "p_normalized": "x_full[0]/tau; d_eff=1/(49*p_normalized) only as diagnostic for genuine protocol",
               },
               "points": {k: v for k, v in points.items()}}, f, indent=1)
# concise CSV
rows = []
for nm, v in points.items():
    rows.append({
        "point": nm, "tau": v["tau"], "p_raw": v["p_raw"], "p_normalized": v["p_normalized"],
        "p_over_tau": v["p_over_tau"], "d_eff": v["d_eff_from_p"],
        "raw53_eq_max": v["raw53_eq_max_abs"], "A746_eq_max": v["A746_eq_max_abs"],
        "A749_eq_max": v["A749_eq_max_abs"], "ineq_viol_norm": v["ineq_max_violation"],
        "old22_min_eig": v["old22_min_eig"], "old22_worst": v["old22_worst_block"],
        "clique_K_min_eig": v["clique_K_min_eig"], "clique_K_worst": v["clique_K_worst_block"],
        "vq10_min_eig": v["vq10_min_eig"], "vq10_worst": v["vq10_worst_block"],
        "all32_min_eig": v["all32_min_eig"],
    })
keys = list(rows[0].keys())
with open(os.path.join(OUT, "residual_audit_table.csv"), "w") as f:
    f.write(",".join(keys) + "\n")
    for r in rows:
        f.write(",".join(str(r[k]) for k in keys) + "\n")
with open(os.path.join(MYD, "logs", "audit_residuals.log"), "w") as f:
    f.write("\n".join(LOG) + "\n")
P("wrote outputs; done")
