#!/usr/bin/env python3
"""inspect_environment.py (qd-p4-w19) -- read-only inventory / hash snapshot of
the certification handoff inputs: checks/verify_rational_farkas.py, Pod5
Round-1/Round-2 tools, Pod1 Round-2 VQ interface/model, Pod6 Round-1 format doc.

Writes outputs/environment_inventory.json; prints a concise summary.
"""
from __future__ import annotations
import hashlib, json, os, sys, time
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]


def sha(p: Path):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def rec(p: Path):
    if not p.is_file():
        return None
    return {"path": str(p.relative_to(CAMP)), "bytes": p.stat().st_size,
            "sha256": sha(p), "mtime_ns": p.stat().st_mtime_ns}


def walk_files(root: Path, limit=200):
    if not root.exists():
        return []
    out = []
    for p in sorted(root.rglob("*")):
        if p.is_file():
            out.append(rec(p))
            if len(out) >= limit:
                break
    return out


def main():
    inv = {"generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "agent": "qd-p4-w19", "task": "task-44",
           "campaign_root": str(CAMP),
           "important_note": "read-only snapshot; timestamps and hashes are point-in-time"}
    inv["checks"] = {
        "verify_rational_farkas.py": rec(CAMP / "checks" / "verify_rational_farkas.py"),
        "verify_rational_farkas 2.py (STRAY older duplicate; do not use)": rec(CAMP / "checks" / "verify_rational_farkas 2.py"),
        "verify_lower_and_quantum.py": rec(CAMP / "checks" / "verify_lower_and_quantum.py"),
        "test_verify_lower_and_quantum.py": rec(CAMP / "checks" / "test_verify_lower_and_quantum.py"),
        "README.md": rec(CAMP / "checks" / "README.md"),
    }
    inv["pod6_round1_docs"] = {
        "RATIONAL_FARKAS_FORMAT.md": rec(CAMP / "runs/round1/pod6_audit/RATIONAL_FARKAS_FORMAT.md"),
    }
    w23 = CAMP / "runs/round1/pod5_lean/agents/qd-p5-w23"
    inv["pod5_round1_w23"] = {
        "INTEGRATION_GUIDE.md": rec(w23 / "INTEGRATION_GUIDE.md"),
        "INTEGRATION_GUIDE.json": rec(w23 / "INTEGRATION_GUIDE.json"),
        "export_lean_check.py": rec(w23 / "export_lean_check.py"),
        "rational_verifier_ref.py": rec(w23 / "rational_verifier_ref.py"),
        "example_certificate.json": rec(w23 / "example_certificate.json"),
        "pod1_style_example.json": rec(w23 / "pod1_style_example.json"),
    }
    # Pod1 round-2 VQ interface + model summary verification
    pod1 = CAMP / "runs/round2/pod1_quantum_upper_vq"
    model = pod1 / "model"
    inv["pod1_round2_vq"] = {
        "VQ_MODEL_INTERFACE.md": rec(pod1 / "VQ_MODEL_INTERFACE.md"),
        "model_dir_file_count": len(walk_files(model, limit=500)),
        "model_files_checked": 0,
        "model_hash_mismatches": [],
    }
    ms_path = model / "VQ_MODEL_SHA256.json"
    if ms_path.is_file():
        ms = json.loads(ms_path.read_text())
        inv["pod1_round2_vq"]["VQ_MODEL_SHA256.json"] = rec(ms_path)
        inv["pod1_round2_vq"]["declared_summary"] = {k: ms.get(k) for k in (
            "n_vars", "psd_blocks", "psd_rows_total", "old_k_psd_rows", "vq_psd_rows",
            "Apsd_rowmajor_nnz", "Apsd_colmajor_nnz", "Aeq749_nnz", "Aineq_nnz", "reduced_n_vars")}
        declared = dict(ms.get("files", {}))
        declared.update(ms.get("extra_files", {}))
        for name, d in declared.items():
            p = model / name
            inv["pod1_round2_vq"]["model_files_checked"] += 1
            if not p.is_file():
                inv["pod1_round2_vq"]["model_hash_mismatches"].append({"file": name, "error": "missing"})
            else:
                actual = sha(p)
                if actual != d.get("sha256") or p.stat().st_size != d.get("bytes"):
                    inv["pod1_round2_vq"]["model_hash_mismatches"].append(
                        {"file": name, "declared": d.get("sha256"), "actual": actual})
    # Pod5 Round-2 tools / manifests (read-only)
    pod5 = CAMP / "runs/round2/pod5_lean_round2"
    p5files = walk_files(pod5, limit=300)
    manifests = []
    for item in p5files:
        if item["path"].endswith(".json"):
            p = CAMP / item["path"]
            try:
                o = json.loads(p.read_text())
                if isinstance(o, dict) and o.get("manifest_kind") == "rational_farkas":
                    manifests.append({"path": item["path"], "sha256": item["sha256"],
                                      "claim_id": o.get("claim_id"), "claim_type": o.get("claim_type")})
            except Exception:
                pass
    inv["pod5_round2"] = {
        "root_exists": pod5.exists(),
        "file_count": len(p5files),
        "files": p5files,
        "rational_farkas_manifests_found": manifests,
        "note": "checked at snapshot time; rerun inspect_environment.py after Pod5 publishes tools/manifests",
    }
    # Pod6 round-2 (read-only, for awareness)
    pod6 = CAMP / "runs/round2/pod6_audit"
    inv["pod6_round2"] = {"root_exists": pod6.exists(), "file_count": len(walk_files(pod6, limit=200)),
                          "files_sample": walk_files(pod6, limit=50)}
    (HERE / "outputs").mkdir(exist_ok=True)
    out = HERE / "outputs" / "environment_inventory.json"
    out.write_text(json.dumps(inv, indent=1, sort_keys=True) + "\n")
    print(json.dumps({
        "verify_rational_farkas.py": inv["checks"]["verify_rational_farkas.py"]["sha256"],
        "verify_rational_farkas.py bytes": inv["checks"]["verify_rational_farkas.py"]["bytes"],
        "verify_lower_and_quantum.py": inv["checks"]["verify_lower_and_quantum.py"]["sha256"],
        "stray_old_dup": inv["checks"]["verify_rational_farkas 2.py (STRAY older duplicate; do not use)"]["sha256"],
        "pod1_vq_interface_sha256": inv["pod1_round2_vq"]["VQ_MODEL_INTERFACE.md"]["sha256"] if inv["pod1_round2_vq"]["VQ_MODEL_INTERFACE.md"] else None,
        "pod1_model_files_checked": inv["pod1_round2_vq"]["model_files_checked"],
        "pod1_model_hash_mismatches": inv["pod1_round2_vq"]["model_hash_mismatches"],
        "pod5_round2_file_count": inv["pod5_round2"]["file_count"],
        "pod5_round2_rational_manifests": inv["pod5_round2"]["rational_farkas_manifests_found"],
        "pod5_round2_files": [f["path"] for f in inv["pod5_round2"]["files"]],
        "pod6_round2_file_count": inv["pod6_round2"]["file_count"],
    }, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
