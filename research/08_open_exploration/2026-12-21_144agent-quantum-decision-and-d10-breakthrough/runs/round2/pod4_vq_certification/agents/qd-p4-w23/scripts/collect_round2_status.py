#!/usr/bin/env python3
"""
qd-p4-w23 Round-2 consolidated certification/handoff status collector.

Scans the Round-2 tree read-only and writes a machine-readable snapshot of:
  * all Round-2 files with sha256/size/mtime (per pod),
  * Pod-1 V_Q model interface / hash manifest and independent structural checks
    (shapes, dims, row-vs-column-major svec permutation, exact parameterization),
  * solver receipts (primal/dual/status/gap/residual/min-eig) found in JSON,
  * manifest candidates and fresh verdicts from the pinned shared verifiers,
  * per-agent submission verdicts (Pod 4 Round 2 + Pod 1/Pod 2 leads).

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/collect_round2_status.py [--out outputs/status_snapshot.json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
POD4 = AGENT.parent.parent
R2 = POD4.parent
CAMPAIGN = R2.parent.parent
REPO = CAMPAIGN.parents[2]
PY = "/opt/homebrew/opt/python@3.15/bin/python3"
VQ_VER = REPO / "checks" / "verify_lower_and_quantum.py"
RF_VER = REPO / "checks" / "verify_rational_farkas.py"

R2_SUBDIRS = {
    "pod1_quantum_upper_vq": R2 / "pod1_quantum_upper_vq",
    "pod2_vq_model_cert": R2 / "pod2_vq_model_cert",
    "pod3_d10_push": R2 / "pod3_d10_push",
    "pod4_vq_certification": R2 / "pod4_vq_certification",
    "pod5_lean_round2": R2 / "pod5_lean_round2",
    "pod6_audit": R2 / "pod6_audit",
}


def sha256_file(p: Path, cap: int = 400 * 1024 * 1024):
    if p.stat().st_size > cap:
        return None
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def walk_files(root: Path):
    out = []
    if not root.exists():
        return out
    for r, dirs, fns in os.walk(root):
        dirs[:] = [d for d in dirs if d not in ("__pycache__", ".git")]
        for fn in fns:
            out.append(Path(r) / fn)
    return sorted(out)


def check_model(model_dir: Path):
    """Independent structural checks on the Pod-1 exported V_Q model files."""
    res = {"model_dir": str(model_dir), "exists": model_dir.exists(), "checks": {}}
    if not model_dir.exists():
        return res
    files = walk_files(model_dir)
    res["files"] = [
        {"name": p.name, "bytes": p.stat().st_size,
         "sha256": sha256_file(p),
         "mtime": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(p.stat().st_mtime))}
        for p in files
    ]
    try:
        import numpy as np
        import scipy.sparse as sp
    except Exception as e:  # pragma: no cover
        res["checks"]["error"] = repr(e)
        return res
    c = res["checks"]
    # 1. verify supplied hash manifest against on-disk bytes
    mf = model_dir / "VQ_MODEL_SHA256.json"
    if mf.exists():
        m = json.loads(mf.read_text())
        bad, missing, ok = [], [], 0
        all_entries = dict(m.get("files", {}))
        all_entries.update(m.get("extra_files", {}))
        for name, rec in all_entries.items():
            pth = model_dir / name
            if not pth.exists():
                missing.append(name)
                continue
            h = sha256_file(pth)
            if h != rec.get("sha256"):
                bad.append({"name": name, "declared": rec.get("sha256"), "actual": h})
            else:
                ok += 1
        c["hash_manifest"] = {"entries": len(all_entries), "ok": ok, "bad": bad, "missing": missing,
                              "all_match": not bad and not missing}
        c["declared_summary"] = {k: m.get(k) for k in
                                 ["n_vars", "psd_blocks", "psd_dims", "psd_rows_total", "old_k_psd_rows",
                                  "vq_psd_rows", "Apsd_rowmajor_nnz", "Apsd_colmajor_nnz", "Apsd_old_nnz",
                                  "Apsd_vq_nnz", "Aineq_nnz", "Aeq749_nnz", "Apsd_red_rowmajor_nnz",
                                  "Apsd_red_colmajor_nnz", "Aineq_red_nnz", "reduced_n_vars",
                                  "b_psd_nonzero", "b_psd_values", "b_ineq_nonzero", "b_ineq_values",
                                  "q_nonzero", "q_values", "T_denominators"] if k in m}
    # 2. load core matrices and verify shapes/dims
    try:
        labels = json.loads((model_dir / "VQ_psd_labels.json").read_text()) if (model_dir / "VQ_psd_labels.json").exists() else None
        dims = np.load(model_dir / "VQ_psd_dims.npy") if (model_dir / "VQ_psd_dims.npy").exists() else None
        if dims is not None:
            c["psd_dims"] = [int(x) for x in dims]
            c["psd_rows_from_dims"] = int(sum(int(d) * (int(d) + 1) // 2 for d in dims))
            c["n_blocks"] = int(len(dims))
            c["old_blocks"] = int(len(dims) - 10)
            c["old_rows"] = int(sum(int(d) * (int(d) + 1) // 2 for d in dims[:-10]))
            c["vq_rows"] = int(sum(int(d) * (int(d) + 1) // 2 for d in dims[-10:]))
            c["vq_rows_equals_13552"] = c["vq_rows"] == 13552
            c["old_rows_equals_19496"] = c["old_rows"] == 19496
            c["total_rows_equals_33048"] = c["psd_rows_from_dims"] == 33048
        if labels is not None:
            c["labels_match_dims_blocks"] = (labels.get("n_blocks") == len(dims) if dims is not None else None)
            c["labels_old_k_blocks"] = labels.get("old_k_blocks")
            c["labels_vq_blocks"] = labels.get("vq_blocks")
            c["labels_rowmajor_convention"] = labels.get("rowmajor_convention")
            c["labels_colmajor_convention"] = labels.get("colmajor_convention")
            c["vq_labels"] = labels.get("labels", [])[-10:]
        Arow = sp.load_npz(model_dir / "VQ_full_Apsd_rowmajor.npz").tocsr() if (model_dir / "VQ_full_Apsd_rowmajor.npz").exists() else None
        Acol = sp.load_npz(model_dir / "VQ_full_Apsd_colmajor.npz").tocsr() if (model_dir / "VQ_full_Apsd_colmajor.npz").exists() else None
        if Arow is not None:
            c["Afull_rowmajor_shape"] = list(Arow.shape)
            c["Afull_rowmajor_nnz"] = int(Arow.nnz)
        if Acol is not None:
            c["Afull_colmajor_shape"] = list(Acol.shape)
            c["Afull_colmajor_nnz"] = int(Acol.nnz)
        permf = model_dir / "VQ_svec_col_row_perm.npy"
        if permf.exists() and Arow is not None and Acol is not None:
            perm = np.load(permf).astype(np.int64)
            c["perm_is_permutation"] = bool(np.array_equal(np.sort(perm), np.arange(len(perm))))
            c["Acol_equals_Arow_perm"] = bool((Acol != Arow[perm, :]).nnz == 0)
            c["Arow_equals_Acol_invperm"] = bool((Arow != Acol[np.argsort(perm), :]).nnz == 0)
        for nm, shape in [("VQ_full_Aeq749.npz", (749, 4957)),
                          ("VQ_full_Aeq793_all.npz", (793, 4957)),
                          ("VQ_full_Aineq44.npz", (44, 4957)),
                          ("VQ_red4208_Apsd_rowmajor.npz", (33048, 4208)),
                          ("VQ_red4208_Apsd_colmajor.npz", (33048, 4208)),
                          ("VQ_red4208_Aineq44.npz", (44, 4208))]:
            pth = model_dir / nm
            if pth.exists():
                M = sp.load_npz(pth)
                c[nm] = {"shape": list(M.shape), "nnz": int(M.nnz), "shape_ok": tuple(M.shape) == shape}
        # 3. exact T relation: E793_full @ Tint == 0 (lcm denominators 8)
        if (model_dir / "VQ_full_Aeq793_all.npz").exists() and (model_dir / "VQ_T_4208_float.npz").exists():
            E = sp.load_npz(model_dir / "VQ_full_Aeq793_all.npz").tocsr()
            T = sp.load_npz(model_dir / "VQ_T_4208_float.npz").tocsr()
            c["E793_shape"] = list(E.shape)
            c["T_shape"] = list(T.shape)
            prod = E @ T
            c["E793_times_T_max_abs"] = float(abs(prod).max()) if prod.nnz else 0.0
            c["E793_times_T_nnz"] = int(prod.nnz)
            c["E793_times_T_zero_within_1e-12"] = bool(c["E793_times_T_max_abs"] < 1e-12)
            # rank check of E793 mod 1000003 and 998244353 (independent)
            def rank_mod_sparse(M, p):
                M = M.tocsr()
                basis = {}
                rk = 0
                for i in range(M.shape[0]):
                    row = M.getrow(i).tocoo()
                    d = {int(cc): int(vv) % p for cc, vv in zip(row.col, row.data) if int(vv) % p}
                    while d:
                        cc = min(d)
                        a = d[cc]
                        if cc in basis:
                            br = basis[cc]
                            for c2, v2 in br.items():
                                nv = (d.get(c2, 0) - a * v2) % p
                                if nv:
                                    d[c2] = nv
                                elif c2 in d:
                                    del d[c2]
                        else:
                            inv = pow(a, p - 2, p)
                            basis[cc] = {c2: (v2 * inv) % p for c2, v2 in d.items()}
                            rk += 1
                            break
                return rk
            c["rank_E793_mod_1000003"] = rank_mod_sparse(E, 1000003)
            c["rank_E793_mod_998244353"] = rank_mod_sparse(E, 998244353)
        # 4. row-major VQ block svec reconstruction vs exported rm matrix
        vb = model_dir / "VQ_blocks_rowmajor.npz"
        if vb.exists() and dims is not None:
            d = np.load(vb)
            keys = sorted(d.files, key=lambda s: int(s[1:]))
            c["vq_blocks_keys"] = keys
            c["vq_block_shapes"] = [list(d[k].shape) for k in keys]
            c["vq_row_sums"] = [int(d[k].shape[0]) for k in keys]
            c["vq_row_sums_total"] = int(sum(int(d[k].shape[0]) for k in keys))
            c["vq_row_sums_match_dims"] = c["vq_row_sums_total"] == c["vq_rows"] if "vq_rows" in c else None
            if Arow is not None and len(dims) == 33:
                off = int(sum(int(x) * (int(x) + 1) // 2 for x in dims[:23]))
                stack = sp.vstack([sp.csr_matrix(d[k].astype(np.float64)) for k in keys]).tocsr()
                vq_part = Arow[off:off + 13552, :]
                diff = (stack - vq_part)
                c["vq_blocks_match_Arow_tail"] = bool(diff.nnz == 0 or abs(diff).max() == 0.0)
                c["vq_blocks_vs_Arow_tail_max_abs"] = float(abs(diff).max()) if diff.nnz else 0.0
        # 5. b / q vectors
        for nm in ["VQ_full_q.npy", "VQ_full_bpsd.npy", "VQ_full_bineq.npy", "VQ_red4208_q.npy"]:
            pth = model_dir / nm
            if pth.exists():
                a = np.load(pth)
                c[nm] = {"shape": list(a.shape), "nnz": int(np.count_nonzero(a)),
                         "nonzero_idx_first10": [int(i) for i in np.flatnonzero(a)[:10]],
                         "nonzero_vals_first10": [float(v) for v in a[np.flatnonzero(a)[:10]]]}
    except Exception as e:
        import traceback
        c["error"] = repr(e)
        c["traceback"] = traceback.format_exc()[-1500:]
    return res


def scan_round2():
    snap = {
        "generated_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "campaign": str(CAMPAIGN.name),
        "pods": {},
        "solver_receipts": [],
        "manifest_candidates": [],
        "submissions": [],
        "model": {},
        "total_files": 0,
    }
    for pod, root in R2_SUBDIRS.items():
        files = walk_files(root)
        rec = {"dir": str(root.relative_to(CAMPAIGN)), "file_count": len(files), "files": []}
        for p in files:
            st = p.stat()
            rec["files"].append({"rel": str(p.relative_to(root)), "bytes": st.st_size,
                                 "sha256": sha256_file(p) if st.st_size <= 20 * 1024 * 1024 else None,
                                 "mtime": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(st.st_mtime))})
            if p.suffix == ".json" and st.st_size <= 5 * 1024 * 1024:
                try:
                    d = json.loads(p.read_text())
                except Exception:
                    continue
                rel = str(p.relative_to(CAMPAIGN))
                if isinstance(d, dict):
                    # submissions
                    if p.name == "submission.json":
                        snap["submissions"].append({
                            "file": rel, "agent": d.get("agent"), "verdict": d.get("verdict") or d.get("honest_verdict") or d.get("status"),
                            "claim": d.get("claim"),
                            "key_numbers": d.get("key_numbers"),
                        })
                    # solver receipts: any dict with these markers (top-level or nested)
                    def walk(o, prefix=""):
                        if isinstance(o, dict):
                            keys = set(o.keys())
                            markers = {"pobj", "dobj", "p_value", "primal_obj", "dual_obj", "min_psd_eig",
                                       "min_eig", "min_eig_psd", "aug_eq_max", "ineq_viol", "pres", "dres",
                                       "mip_gap", "certificate_type", "exact_gap"}
                            if len(keys & markers) >= 2:
                                sel = {k: o[k] for k in list(keys & markers)[:14]}
                                snap["solver_receipts"].append({"file": rel, "pointer": prefix, "fields": sel})
                            for k, v in o.items():
                                if isinstance(v, (dict, list)):
                                    walk(v, prefix + "/" + str(k))
                        elif isinstance(o, list):
                            for i, v in enumerate(o[:30]):
                                if isinstance(v, (dict, list)):
                                    walk(v, prefix + "/" + str(i))
                    walk(d)
                    mk = d.get("manifest_kind") or d.get("kind")
                    if mk in ("rational_farkas", "npa_degree4", "povm_code", "lean_module",
                              "discrete_z7", "continuous_torus"):
                        snap["manifest_candidates"].append({
                            "file": rel, "kind": mk, "claim_type": d.get("claim_type"),
                            "claim_id": d.get("claim_id")})
        snap["total_files"] += len(files)
        snap["pods"][pod] = rec
    snap["model"] = check_model(R2 / "pod1_quantum_upper_vq" / "model")
    # interface files anywhere under round2
    snap["interface_files"] = []
    for p in walk_files(R2):
        nm = p.name.lower()
        if "interface" in nm or "handoff" in nm or "certification_report" in nm:
            snap["interface_files"].append(str(p.relative_to(CAMPAIGN)))
    return snap


def run_verifiers(snap, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    verdicts = []
    for cand in snap["manifest_candidates"]:
        p = CAMPAIGN / cand["file"]
        kind = cand["kind"]
        # Pod-3 d10 witness inputs are outside the Pod-4 V_Q certification scope
        # and expensive to re-verify; skip them here (Pod 6 audits Pod 3).
        if "/pod3_d10_push/" in cand["file"]:
            verdicts.append({"file": cand["file"], "kind": kind, "skipped": "pod3 scope / expensive"})
            continue
        if kind == "rational_farkas":
            cmd = [PY, "-B", "-W", "error", str(RF_VER), "--manifest", str(p)]
        elif kind in ("discrete_z7", "continuous_torus"):
            cmd = [PY, "-B", "-W", "error", str(VQ_VER), "--witness", str(p)]
        else:
            cmd = [PY, "-B", "-W", "error", str(VQ_VER), "--manifest", str(p)]
        tag = hashlib.sha256(cand["file"].encode()).hexdigest()[:12]
        rep = outdir / f"verifier_{kind}_{tag}.json"
        cmd += ["--json-out", str(rep)]
        env = dict(os.environ, CUDA_VISIBLE_DEVICES="")
        try:
            pr = subprocess.run(cmd, capture_output=True, text=True, timeout=900, env=env, cwd=str(REPO))
            r = {"file": cand["file"], "kind": kind, "returncode": pr.returncode,
                 "report_json": str(rep.relative_to(AGENT)) if rep.exists() else None}
            if rep.exists():
                try:
                    rd = json.loads(rep.read_text())
                    r["accepted"] = rd.get("accepted")
                    r["ok"] = rd.get("ok")
                    r["reason_keys"] = {k: rd.get(k) for k in
                                        ["error", "errors", "failure_reasons", "reasons", "summary", "status"] if k in rd}
                except Exception as e:
                    r["parse_error"] = repr(e)
            else:
                r["stdout_tail"] = pr.stdout[-800:]
                r["stderr_tail"] = pr.stderr[-800:]
            verdicts.append(r)
        except subprocess.TimeoutExpired:
            verdicts.append({"file": cand["file"], "kind": kind, "timeout": True})
    snap["verifier_verdicts"] = verdicts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(AGENT / "outputs" / "status_snapshot.json"))
    ap.add_argument("--no-verify", action="store_true")
    args = ap.parse_args()
    snap = scan_round2()
    if not args.no_verify:
        run_verifiers(snap, AGENT / "outputs" / "verifier_reports")
    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text(json.dumps(snap, indent=2, default=str))
    # concise text summary
    lines = []
    lines.append(f"Round-2 status snapshot @ {snap['generated_local']}")
    for pod, rec in snap["pods"].items():
        lines.append(f"  {pod}: {rec['file_count']} files")
    mc = snap["model"].get("checks", {})
    lines.append("  model hash_manifest: " + json.dumps(mc.get("hash_manifest")))
    lines.append("  model psd dims blocks: " + str(mc.get("n_blocks")) + " rows=" + str(mc.get("psd_rows_from_dims")) +
                 " vq_rows=" + str(mc.get("vq_rows")) + " old_rows=" + str(mc.get("old_rows")))
    lines.append("  model Acol==Arow[perm]: " + str(mc.get("Acol_equals_Arow_perm")))
    lines.append("  model E793@T maxabs: " + str(mc.get("E793_times_T_max_abs")))
    lines.append("  solver receipts: " + str(len(snap["solver_receipts"])))
    for r in snap["solver_receipts"][:30]:
        lines.append("    - " + r["file"] + " " + r["pointer"] + " " + json.dumps(r["fields"])[:300])
    lines.append("  manifest candidates: " + str(len(snap["manifest_candidates"])))
    for m in snap["manifest_candidates"]:
        lines.append("    - " + json.dumps(m))
    lines.append("  verifier verdicts: " + str(len(snap.get("verifier_verdicts", []))))
    for v in snap.get("verifier_verdicts", []):
        lines.append("    - " + json.dumps({k: v.get(k) for k in ["file", "kind", "returncode", "accepted", "ok", "timeout"]}))
    lines.append("  submissions: " + str(len(snap["submissions"])))
    for s in snap["submissions"]:
        lines.append(f"    - {s['agent']}: {str(s.get('verdict'))[:240]}")
    lines.append("  interface files: " + json.dumps(snap["interface_files"]))
    (AGENT / "outputs" / "status_snapshot.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
