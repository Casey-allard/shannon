#!/usr/bin/env python3
"""Independent residual audit of Round-2 Pod-1 SCS points against the
corrected round-2 canonical model (32 PSD blocks, 749 augmented eq, A_VQ=-R).
Only numpy/scipy; no Pod-1 helper imports."""
import os, json, math, hashlib, time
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
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def jload(p):
    with open(p, "r") as f: return json.load(f)
def npy(p):
    with open(p, "rb") as f: return np.load(f)
def npz(p):
    with np.load(p, allow_pickle=True) as z: return {k: z[k] for k in z.files}
def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""): h.update(c)
    return h.hexdigest()

meta = jload(os.path.join(EXP, "block_metadata.json"))
old_labels = [p["label"] for p in meta["psd_meta"]]; old_dims = [int(p["nreal"]) for p in meta["psd_meta"]]
psd_end = sum(int(p["row_count"]) for p in meta["psd_meta"]); assert psd_end == 19496
Araw = sp.load_npz(os.path.join(EXP, "A.npz")).tocsr()
braw = npy(os.path.join(EXP, "b.npy")); Araw_psd = Araw[:psd_end]; braw_psd = braw[:psd_end]
Araw_eq = Araw[psd_end:psd_end + 53]; braw_eq = braw[psd_end:psd_end + 53]
ineq_labels = list(meta["ineq_labels"]); eq_labels_raw = list(meta["eq_labels"])
A749 = sp.load_npz(os.path.join(R2M, "VQ_full_Aeq749.npz")).tocsr()
A793 = sp.load_npz(os.path.join(R2M, "VQ_full_Aeq793_all.npz")).tocsr()
labels793 = jload(os.path.join(W04, "augmented_labels_full.json"))["labels"]
idx749 = npy(os.path.join(R2M, "VQ_eq749_row_indices.npy")); labels749 = [labels793[int(j)] for j in idx749]
A746 = sp.load_npz(os.path.join(R1, "A_aug_rows.npz")).tocsr()
lab746 = jload(os.path.join(R1, "A_aug_labels.json"))["labels"]
Apsd = sp.load_npz(os.path.join(R2M, "VQ_full_Apsd_rowmajor.npz")).tocsr()
Aineq = sp.load_npz(os.path.join(R2M, "VQ_full_Aineq44.npz")).tocsr()
b_psd = npy(os.path.join(R2M, "VQ_full_bpsd.npy")); b_ineq = npy(os.path.join(R2M, "VQ_full_bineq.npy"))
dims = npy(os.path.join(R2M, "VQ_psd_dims.npy")); psd_labels = jload(os.path.join(R2M, "VQ_psd_labels.json"))["labels"]
T = sp.load_npz(os.path.join(R2M, "VQ_T_4208_float.npz")).tocsr()
man = jload(os.path.join(R2M, "VQ_MODEL_SHA256.json"))
hashes = {f: (sha_file(os.path.join(R2M, f)) == rec["sha256"]) for f, rec in man["files"].items()}
P("corrected model hashes all_match=%s (%d files)" % (all(hashes.values()), len(hashes)))

def svec_to_matrix(v, d):
    M = np.zeros((d, d)); k = 0
    for i in range(d):
        for j in range(i, d):
            val = v[k] / math.sqrt(2.0) if i != j else v[k]
            M[i, j] = val; M[j, i] = val; k += 1
    return M

def eval_blocks(svec, dims_, labels):
    mins = {}; maxs = {}; off = 0; allmin = 1e300; worst = None
    for d, lab in zip(dims_, labels):
        cnt = d * (d + 1) // 2
        M = svec_to_matrix(svec[off:off + cnt], d)
        ev = np.linalg.eigvalsh(M)
        mins[lab] = float(ev[0]); maxs[lab] = float(ev[-1])
        if ev[0] < allmin: allmin = float(ev[0]); worst = lab
        off += cnt
    assert off == len(svec), (off, len(svec))
    return mins, maxs, allmin, worst

def fam(lbl):
    if lbl.startswith("b_closed") or lbl.startswith("sum_row"): return "old"
    if lbl.startswith("zero_X"): return "zero_X"
    if lbl.startswith("zero_E"): return "zero_E"
    if lbl.startswith("zero_T"): return "zero_T"
    if lbl.startswith("cross"): return "cross"
    return lbl.split("_")[0]

def fammax(r, labels):
    o = {}
    for j, l in enumerate(labels):
        f = fam(l); o[f] = max(o.get(f, 0.0), abs(float(r[j])))
    return o

def top(r, labels, k=8):
    idx = np.argsort(-np.abs(r))[:k]
    return [{"row": int(j), "label": str(labels[j]), "residual": float(r[j])} for j in idx]

def evaluate(name, xfull, source, reported_json=None, reported_type=None, extra=None):
    t0 = time.time()
    p = float(xfull[0])
    out = {"name": name, "source": source, "x_dim": int(xfull.size), "p": p, "tau": 1.0,
           "p_normalized": p, "d_eff_from_p": float(1.0 / (49.0 * p)) if p != 0 else None,
           "x_l2": float(np.linalg.norm(xfull)), "x_linf": float(np.max(np.abs(xfull)))}
    if extra: out.update(extra)
    # original old 22 blocks
    s_old = braw_psd - (Araw_psd @ xfull)
    mins_old, maxs_old, min_old, worst_old = eval_blocks(s_old, old_dims, old_labels)
    out["old22_min_eigs"] = mins_old; out["old22_min_eig"] = min_old; out["old22_worst_block"] = worst_old
    out["clique_K_min_eig"] = min(mins_old[l] for l in old_labels[12:22])
    out["clique_K_worst_block"] = min(old_labels[12:22], key=lambda l: mins_old[l])
    out["old12_min_eig"] = min(mins_old[l] for l in old_labels[:12])
    for tol in (0.0, 1e-15, 1e-12, 1e-9, 1e-6, 1e-5, 1e-4):
        out["old22_count_below_%g" % tol] = int(sum(1 for l in old_labels if mins_old[l] < -tol))
    # VQ 10 blocks corrected model
    s_vq = b_psd[psd_end:] - (Apsd[psd_end:] @ xfull)
    mins_vq, maxs_vq, min_vq, worst_vq = eval_blocks(s_vq, [int(d) for d in dims[22:]], psd_labels[22:])
    out["vq10_min_eigs"] = mins_vq; out["vq10_max_eigs"] = maxs_vq; out["vq10_min_eig"] = min_vq; out["vq10_worst_block"] = worst_vq
    for tol in (0.0, 1e-15, 1e-12, 1e-9, 1e-6, 1e-5, 1e-4):
        out["vq10_count_below_%g" % tol] = int(sum(1 for l in psd_labels[22:] if mins_vq[l] < -tol))
    out["all32_min_eig"] = min(min_old, min_vq)
    out["all32_worst_block"] = worst_old if min_old <= min_vq else worst_vq
    # equalities
    r53 = np.asarray(Araw_eq @ xfull).ravel()
    r746 = np.asarray(A746 @ xfull).ravel()
    r749 = np.asarray(A749 @ xfull).ravel()
    out["raw53_eq_max_abs"] = float(np.max(np.abs(r53)))
    out["A746_eq_max_abs"] = float(np.max(np.abs(r746)))
    out["A749_eq_max_abs"] = float(np.max(np.abs(r749)))
    out["A749_eq_count_abs_gt_1e-8"] = int(np.sum(np.abs(r749) > 1e-8))
    out["A749_eq_top"] = top(r749, labels749, 10)
    out["A749_eq_family_max_abs"] = fammax(r749, labels749)
    # inequalities
    slack = b_ineq - (Aineq @ xfull)
    viol = np.maximum(-slack, 0.0)
    out["ineq_max_violation"] = float(viol.max())
    out["ineq_count_violated_gt_0"] = int(np.sum(viol > 0))
    out["ineq_count_violated_gt_1e-9"] = int(np.sum(viol > 1e-9))
    out["ineq_min_slack"] = float(slack.min())
    ii = np.argsort(-viol)[:8]
    out["ineq_top_violations"] = [{"row": int(j), "label": ineq_labels[j], "violation": float(viol[j]), "slack": float(slack[j])} for j in ii]
    out["ineq_49p_le_1_slack"] = float(slack[1])
    # compare with Pod1 reported
    if reported_json and os.path.exists(reported_json):
        rpt = jload(reported_json); comp = {}; diffs = {}
        if reported_type == "long":
            bm = rpt.get("block_min_eigs", {})
            for k, lab in enumerate(old_labels + psd_labels[22:]):
                if lab in bm:
                    ours = mins_old[lab] if k < 22 else mins_vq[lab]
                    diffs[lab] = {"reported": float(bm[lab]), "ours": ours, "diff": ours - float(bm[lab])}
            if "p" in rpt: comp["p"] = {"reported": float(rpt["p"]), "ours": p}
            if "ineq_viol" in rpt: comp["ineq_viol"] = {"reported": float(rpt["ineq_viol"]), "ours": out["ineq_max_violation"]}
            if "eq_max" in rpt: comp["eq_max"] = {"reported": float(rpt["eq_max"]), "ours": out["A749_eq_max_abs"], "ours_old_A746": out["A746_eq_max_abs"]}
            if "min_psd_eig" in rpt: comp["min_psd_eig"] = {"reported": float(rpt["min_psd_eig"]), "ours": out["all32_min_eig"]}
        elif reported_type == "w17":
            bm = rpt.get("primal", {}).get("psd_block_min_eigs", [])
            labs = old_labels + psd_labels[22:]
            for k, (lab, val) in enumerate(zip(labs, bm)):
                ours = mins_old[lab] if k < 22 else mins_vq[lab]
                diffs[lab] = {"reported": float(val), "ours": ours, "diff": ours - float(val)}
            pr = rpt.get("primal", {})
            comp["p"] = {"reported": float(pr.get("p", float("nan"))), "ours": p}
            comp["ineq_viol"] = {"reported": float(pr.get("ineq_viol_max", float("nan"))), "ours": out["ineq_max_violation"]}
            comp["min_psd_eig"] = {"reported": float(pr.get("min_psd_eig", float("nan"))), "ours": out["all32_min_eig"]}
        elif reported_type == "w17_elastic":
            pr = rpt.get("solution", {}).get("orig_x_eval", {})
            bm = pr.get("psd_block_min_eigs", [])
            labs = old_labels + psd_labels[22:]
            for k, (lab, val) in enumerate(zip(labs, bm)):
                ours = mins_old[lab] if k < 22 else mins_vq[lab]
                diffs[lab] = {"reported": float(val), "ours": ours, "diff": ours - float(val)}
            comp["p"] = {"reported": float(pr.get("p", float("nan"))), "ours": p}
            comp["ineq_viol"] = {"reported": float(pr.get("ineq_viol_max", float("nan"))), "ours": out["ineq_max_violation"]}
            comp["min_psd_eig"] = {"reported": float(pr.get("min_psd_eig", float("nan"))), "ours": out["all32_min_eig"]}
            comp["reported_t"] = float(rpt.get("solution", {}).get("t", float("nan")))
        elif reported_type == "w07":
            if "p" in rpt: comp["p"] = {"reported": float(rpt["p"]), "ours": p}
            if "ineq_viol_max" in rpt: comp["ineq_viol_max"] = {"reported": float(rpt["ineq_viol_max"]), "ours": out["ineq_max_violation"]}
            if "eq_max_abs" in rpt: comp["eq_max_abs_reported_reduced"] = float(rpt["eq_max_abs"])
            if "min_psd_eig" in rpt: comp["min_psd_eig"] = {"reported": float(rpt["min_psd_eig"]), "ours": out["all32_min_eig"]}
        out["comparison"] = comp
        out["block_min_eig_comparison"] = diffs
        if diffs:
            out["block_min_eig_comparison_max_abs_diff"] = float(max(abs(v["diff"]) for v in diffs.values()))
            P("  %s block comparison n=%d maxdiff=%.3e" % (name, len(diffs), out["block_min_eig_comparison_max_abs_diff"]))
        for k, v in comp.items():
            if isinstance(v, dict): P("  %s compare %-18s reported=%.12g ours=%.12g diff=%.3e" % (name, k, v["reported"], v["ours"], v["ours"] - v["reported"]))
    out["elapsed_sec"] = round(time.time() - t0, 3)
    return out

points = {}
# Round-2 Pod1 lead points
p_long1 = npz(os.path.join(R2, "agents/qd-pod1/outputs/scs_long1_xy.npz"))
x_long1 = np.asarray(T @ p_long1["x"], dtype=float).ravel()
points["r2_pod1_long1_reduced4208"] = evaluate("r2_pod1_long1_reduced4208", x_long1,
    "qd-pod1/outputs/scs_long1_xy.npz x(4208) -> T4208@x",
    os.path.join(R2, "agents/qd-pod1/outputs/scs_long1.json"), "long",
    {"raw_x_dim": 4208, "p_x0": float(p_long1["x"][0])})
p_longF1 = npz(os.path.join(R2, "agents/qd-pod1/outputs/scs_longF1_xy.npz"))
x_longF1 = np.asarray(p_longF1["x"], dtype=float).ravel()
points["r2_pod1_longF1_full4957"] = evaluate("r2_pod1_longF1_full4957", x_longF1,
    "qd-pod1/outputs/scs_longF1_xy.npz x(4957) direct",
    os.path.join(R2, "agents/qd-pod1/outputs/scs_longF1.json"), "long",
    {"raw_x_dim": 4957})
def add_pre_erratum_check(point_key, json_path):
    rpt = jload(json_path); bm = rpt.get("block_min_eigs", {})
    vq = points[point_key]["vq10_max_eigs"]
    res = {lab: float(bm[lab] + vq[lab]) for lab in psd_labels[22:] if lab in bm}
    maxres = max(abs(x) for x in res.values()) if res else None
    points[point_key]["pre_erratum_plusR_model_check"] = {
        "n_vq_blocks": len(res),
        "max_abs_reported_plus_corrected_max_eig": maxres,
        "matches_minus_max": bool(maxres is not None and maxres < 1e-12),
        "conclusion": ("PRE-ERRATUM +R run (reported VQ block min eig = -max eig of corrected K_V); discard as valid-model evidence"
                       if maxres is not None and maxres < 1e-12 else "not explained by -max(K_V)"),
        "detail": res,
    }
    P("  %s pre-erratum +R check: max|reported + corrected_max|=%.3e -> %s" % (
        point_key, maxres if maxres is not None else -1,
        "PRE-ERRATUM INVALID SIGN MODEL" if maxres is not None and maxres < 1e-12 else "inconclusive"))
add_pre_erratum_check("r2_pod1_long1_reduced4208", os.path.join(R2, "agents/qd-pod1/outputs/scs_long1.json"))
add_pre_erratum_check("r2_pod1_longF1_full4957", os.path.join(R2, "agents/qd-pod1/outputs/scs_longF1.json"))

# w17 p fixed points (reduced 4208)
for tag in ["feas_p_1e-3", "feas_p_cap"]:
    px = npz(os.path.join(R2, "agents/qd-p1-w17/outputs/scs_vq_%s_x.npz" % tag))
    xz = np.asarray(px["x"], dtype=float).ravel()
    xf = np.asarray(T @ xz, dtype=float).ravel()
    points["r2_w17_" + tag] = evaluate("r2_w17_" + tag, xf,
        "qd-p1-w17/outputs/scs_vq_%s_x.npz x(4208) -> T4208@x" % tag,
        os.path.join(R2, "agents/qd-p1-w17/outputs/scs_vq_%s.json" % tag), "w17",
        {"raw_x_dim": int(xz.size), "p_reduced_x0": float(xz[0])})
# w07 smoke point
p_sm = npz(os.path.join(R2, "agents/qd-p1-w07/outputs/smoke_maxp_xy.npz"))
xz = np.asarray(p_sm["x"], dtype=float).ravel(); xf = np.asarray(T @ xz, dtype=float).ravel()
extra = {"raw_x_dim": int(xz.size), "provided_x_full_maxdiff_vs_Tx": float(np.max(np.abs(p_sm["x_full"] - xf))) if "x_full" in p_sm else None}
points["r2_w07_smoke_maxp"] = evaluate("r2_w07_smoke_maxp", xf,
    "qd-p1-w07/outputs/smoke_maxp_xy.npz x(4208) -> T4208@x",
    os.path.join(R2, "agents/qd-p1-w07/outputs/smoke_maxp_receipt.json"), "w07", extra)

# Round-2 corrected full scs_corrF1 (started after 11:24)
p_corr = npz(os.path.join(R2, "agents/qd-pod1/outputs/scs_corrF1_xy.npz"))
x_corr = np.asarray(p_corr["x"], dtype=float).ravel()
points["r2_pod1_corrF1_full4957"] = evaluate("r2_pod1_corrF1_full4957", x_corr,
    "qd-pod1/outputs/scs_corrF1_xy.npz x(4957) direct",
    os.path.join(R2, "agents/qd-pod1/outputs/scs_corrF1.json"), "long", {"raw_x_dim": 4957})
# w17 max-p and elastic points (reduced 4208; elastic npz stores x=z and t separately)
for tag, jtype in [("maxp150", "w17"), ("elastic_cap", "w17_elastic"), ("elastic_1e-3", "w17_elastic")]:
    px = npz(os.path.join(R2, "agents/qd-p1-w17/outputs/scs_vq_%s_x.npz" % tag))
    xz = np.asarray(px["x"], dtype=float).ravel()
    xf = np.asarray(T @ xz, dtype=float).ravel()
    extra = {"raw_x_dim": int(xz.size), "p_reduced_x0": float(xz[0])}
    if "t" in px: extra["reported_t_array"] = float(np.asarray(px["t"]).ravel()[0])
    points["r2_w17_" + tag] = evaluate("r2_w17_" + tag, xf,
        "qd-p1-w17/outputs/scs_vq_%s_x.npz x(4208) -> T4208@x" % tag,
        os.path.join(R2, "agents/qd-p1-w17/outputs/scs_vq_%s.json" % tag), jtype, extra)

with open(os.path.join(OUT, "round2_points_audit.json"), "w") as f:
    json.dump({"script": "audit_round2_points.py", "agent": "qd-p2-w16",
               "status": "numerical_residual_audit_only",
               "model_hashes_all_match": bool(all(hashes.values())),
               "points": points}, f, indent=1)
keys = ["name", "p", "d_eff_from_p", "raw53_eq_max_abs", "A746_eq_max_abs", "A749_eq_max_abs",
        "ineq_max_violation", "old22_min_eig", "old22_worst_block", "clique_K_min_eig",
        "clique_K_worst_block", "vq10_min_eig", "vq10_worst_block", "all32_min_eig", "all32_worst_block"]
with open(os.path.join(OUT, "round2_points_audit.csv"), "w") as f:
    f.write(",".join(keys) + "\n")
    for nm, v in points.items():
        f.write(",".join(str(v[k]) for k in keys) + "\n")
with open(os.path.join(MYD, "logs", "audit_round2_points.log"), "w") as f:
    f.write("\n".join(LOG) + "\n")
P("wrote round2_points_audit.json/csv")
