#!/usr/bin/env python3
"""audit_model_binding.py -- model-binding / canonical-hash readiness audit
for the corrected-sign Pod1 V_Q model and `verify_rational_farkas.py`.

Worker qd-p5-w13 (Pod 5, Round 2).  Lightweight only: hashes the on-disk
model files, checks the corrected-sign manifest `ab7f1a54...`, checks that no
pre-fix (+R) hash is bound, and cross-checks an independent canonical JSON
implementation against `checks/verify_rational_farkas.py --hash-system` on a
toy rational_farkas system.  No SDP solve, no certificate.

Usage:
  python3 -B -W error audit_model_binding.py \
      --out outputs/model_binding_audit.json
  python3 -B -W error audit_model_binding.py \
      --system path/to/system.json --manifest path/to/manifest.json \
      --out outputs/model_binding_audit.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
MODEL_DIR = CAMPAIGN_ROOT / "runs" / "round2" / "pod1_quantum_upper_vq" / "model"
INTERFACE = CAMPAIGN_ROOT / "runs" / "round2" / "pod1_quantum_upper_vq" / "VQ_MODEL_INTERFACE.md"
VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_rational_farkas.py"
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"

# Corrected-sign manifest and the four sign-critical Apsd exports (interface §4).
CORRECTED_MANIFEST_SHA = "ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a"
REQUIRED_CORRECTED = {
    "VQ_full_Apsd_rowmajor.npz":
        "51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad",
    "VQ_full_Apsd_colmajor.npz":
        "cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9",
    "VQ_red4208_Apsd_rowmajor.npz":
        "3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457",
    "VQ_red4208_Apsd_colmajor.npz":
        "5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724",
}
# Pre-fix (+R VQ rows) hashes that must NEVER be bound to a corrected-system claim.
FORBIDDEN_PREFIXES = ["d31132f7", "e856cdd3", "ff7e1246", "df0cd59a"]
EXPECTED_VQ_DIMS = [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49,
                    84, 40, 24, 12, 48, 24, 48, 24, 96, 48,
                    84, 40, 24, 12, 48, 24, 48, 24, 96, 48]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def canonical_sha256(obj) -> str:
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def independent_system_hashes(raw: dict) -> dict:
    free_vars = raw.get("free_variables")
    return {
        "system_sha256": canonical_sha256(raw),
        "blocks_sha256": canonical_sha256(raw["psd_blocks"]),
        "equations_sha256": canonical_sha256(
            {"rhs": raw["rhs"], "free_variables": free_vars}),
    }


def verifier_hash_system(path: Path) -> dict:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        [PYTHON, "-B", "-W", "error", str(VERIFIER), "--hash-system", str(path)],
        capture_output=True, text=True, env=env, cwd=str(CAMPAIGN_ROOT))
    report = {"returncode": proc.returncode}
    if proc.returncode != 0:
        report["stderr"] = proc.stderr[-500:]
    try:
        parsed = json.loads(proc.stdout)
    except Exception as exc:  # pragma: no cover
        parsed = None
        report["json_error"] = f"{type(exc).__name__}: {exc}"
        report["stdout_tail"] = proc.stdout[-500:]
    report["report"] = parsed
    return report


def toy_fixture_system() -> dict:
    """Small exact rational_farkas system in verifier format (toy, not VQ)."""
    return {
        "psd_blocks": [
            {"name": "X", "size": 2,
             "constraint_coeffs": [
                 [[1, 0], [0, 0]],   # C_0
                 [[0, 0], [0, 1]],   # C_1
             ]},
        ],
        "rhs": [-1, 0],
        "free_variables": [
            {"name": "z", "coeffs": [0, 1]},
        ],
    }


def audit_model(model_dir: Path, interface: Path) -> dict:
    out = {"model_dir": str(model_dir), "ok": False}
    mpath = model_dir / "VQ_MODEL_SHA256.json"
    if not mpath.is_file():
        out["error"] = "VQ_MODEL_SHA256.json missing"
        return out
    raw_sha = sha256_file(mpath)
    out["manifest_path"] = str(mpath)
    out["manifest_raw_sha256"] = raw_sha
    out["manifest_sha256_matches_corrected"] = raw_sha == CORRECTED_MANIFEST_SHA
    with open(mpath, "r", encoding="utf-8") as f:
        m = json.load(f)
    out["exported_utc"] = m.get("exported_utc")
    out["sign_convention"] = m.get("sign_convention")
    out["counts"] = {
        "n_vars": m.get("n_vars"), "psd_blocks": m.get("psd_blocks"),
        "psd_rows_total": m.get("psd_rows_total"),
        "old_k_psd_rows": m.get("old_k_psd_rows"),
        "vq_psd_rows": m.get("vq_psd_rows"),
        "reduced_n_vars": m.get("reduced_n_vars"),
    }
    out["psd_dims_match_expected"] = m.get("psd_dims") == EXPECTED_VQ_DIMS
    out["counts_expected"] = {
        "n_vars_4957": m.get("n_vars") == 4957,
        "psd_blocks_32": m.get("psd_blocks") == 32,
        "psd_rows_total_33048": m.get("psd_rows_total") == 33048,
        "old_k_rows_19496": m.get("old_k_psd_rows") == 19496,
        "vq_rows_13552": m.get("vq_psd_rows") == 13552,
        "reduced_n_vars_4208": m.get("reduced_n_vars") == 4208,
    }
    # Verify every declared on-disk file hash.
    entries = {}
    entries.update(m.get("files") or {})
    entries.update(m.get("extra_files") or {})
    checked = {}
    mismatches = []
    missing = []
    for name, meta in entries.items():
        p = model_dir / name
        decl = meta.get("sha256") if isinstance(meta, dict) else meta
        if not p.is_file():
            missing.append(name)
            continue
        actual = sha256_file(p)
        checked[name] = {"declared": decl, "actual": actual,
                         "match": actual == decl,
                         "bytes": p.stat().st_size}
        if actual != decl:
            mismatches.append(name)
    out["files_checked"] = len(checked)
    out["files_missing"] = sorted(missing)
    out["files_mismatched"] = sorted(mismatches)
    out["all_declared_files_match"] = (not mismatches) and (not missing)
    # Sign-critical corrected hashes.
    corr = {}
    for name, want in REQUIRED_CORRECTED.items():
        actual = checked.get(name, {}).get("actual")
        corr[name] = {"want": want, "actual": actual, "match": actual == want}
    out["corrected_apsd_hashes"] = corr
    out["corrected_apsd_all_match"] = all(v["match"] for v in corr.values())
    # Forbidden pre-fix hashes anywhere (declared or actual).
    forbidden_hits = []
    for name, rec in checked.items():
        for field in ("declared", "actual"):
            val = rec.get(field)
            if isinstance(val, str) and any(val.startswith(p) for p in FORBIDDEN_PREFIXES):
                forbidden_hits.append({"file": name, "field": field, "value": val})
    # also scan raw manifest text for forbidden hash prefixes
    text = mpath.read_text(encoding="utf-8")
    for pref in FORBIDDEN_PREFIXES:
        if pref in text:
            forbidden_hits.append({"manifest_text_prefix": pref})
    out["forbidden_prefix_hits"] = forbidden_hits
    out["no_forbidden_pre_fix_hash"] = not forbidden_hits
    # Interface file facts.
    if interface.is_file():
        itext = interface.read_text(encoding="utf-8", errors="replace")
        out["interface"] = {
            "path": str(interface),
            "sha256": sha256_file(interface),
            "has_erratum": "ERRATUM" in itext,
            "mentions_corrected": "corrected" in itext.lower(),
            "mentions_superseded": "superseded" in itext.lower(),
        }
    else:
        out["interface"] = {"path": str(interface), "missing": True}
    # Exact rational corrected-sign system status (search, no claim).
    hits = sorted(str(p.relative_to(model_dir))
                  for p in model_dir.rglob("*")
                  if p.is_file() and "exact_rational" in p.name.lower())
    out["exact_rational_system_files"] = hits
    out["exact_rational_system_status"] = (
        "PRESENT" if hits else
        "PENDING (no VQ_exact_rational_* exact rational corrected-sign system on disk; "
        "no rational Farkas certificate can be bound yet)")
    ok = (out["manifest_sha256_matches_corrected"]
          and out["all_declared_files_match"]
          and out["corrected_apsd_all_match"]
          and out["no_forbidden_pre_fix_hash"]
          and out["psd_dims_match_expected"]
          and all(out["counts_expected"].values()))
    out["ok"] = ok
    return out


def audit_system(system_path: Path) -> dict:
    out = {"system_path": str(system_path), "ok": False}
    with open(system_path, "r", encoding="utf-8") as f:
        raw = json.load(f)
    out["raw_file_sha256"] = sha256_file(system_path)
    indep = independent_system_hashes(raw)
    out["independent_hashes"] = indep
    vres = verifier_hash_system(system_path)
    out["verifier_hash_system_returncode"] = vres["returncode"]
    rep = vres.get("report") or {}
    out["verifier_hash_system_hashes"] = rep.get("hashes")
    out["verifier_hash_system_summary"] = rep.get("system_summary")
    out["hashes_agree_with_verifier"] = (
        vres["returncode"] == 0 and rep.get("hashes") == indep)
    out["ok"] = bool(out["hashes_agree_with_verifier"])
    return out


def audit_manifest_binding(manifest_path: Path, system_path: Path | None) -> dict:
    out = {"manifest_path": str(manifest_path), "ok": False}
    raw_text = manifest_path.read_text(encoding="utf-8")
    out["manifest_raw_sha256"] = sha256_file(manifest_path)
    with open(manifest_path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    out["manifest_kind"] = obj.get("manifest_kind")
    out["claim_type"] = obj.get("claim_type")
    rec = obj.get("reconstruction") if isinstance(obj.get("reconstruction"), dict) else {}
    forbidden_hits = [p for p in FORBIDDEN_PREFIXES if p in raw_text]
    out["forbidden_prefix_hits"] = forbidden_hits
    out["no_forbidden_pre_fix_hash"] = not forbidden_hits
    if system_path is not None and system_path.is_file():
        with open(system_path, "r", encoding="utf-8") as f:
            raw = json.load(f)
        hs = independent_system_hashes(raw)
        out["system_hashes"] = hs
        out["reconstruction_hashes_match_system"] = (
            rec.get("system_sha256") == hs["system_sha256"]
            and rec.get("blocks_sha256") == hs["blocks_sha256"]
            and rec.get("equations_sha256") == hs["equations_sha256"])
        out["ok"] = bool(out["no_forbidden_pre_fix_hash"]
                         and out["reconstruction_hashes_match_system"])
    else:
        out["ok"] = bool(out["no_forbidden_pre_fix_hash"])
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir", default=str(MODEL_DIR))
    ap.add_argument("--interface", default=str(INTERFACE))
    ap.add_argument("--system", default=None)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)

    report = {"tool": "audit_model_binding.py", "version": "1.0.0",
              "campaign_root": str(CAMPAIGN_ROOT)}
    report["verifier"] = {
        "path": str(VERIFIER),
        "sha256": sha256_file(VERIFIER) if VERIFIER.is_file() else None,
    }
    report["model_audit"] = audit_model(Path(args.model_dir), Path(args.interface))

    fixture = HERE / "fixtures" / "toy_system.json"
    fixture.parent.mkdir(parents=True, exist_ok=True)
    with open(fixture, "w", encoding="utf-8") as f:
        json.dump(toy_fixture_system(), f, sort_keys=True, indent=2)
        f.write("\n")
    report["toy_fixture_audit"] = audit_system(fixture)

    if args.system:
        report["system_audit"] = audit_system(Path(args.system))
    if args.manifest:
        report["manifest_binding_audit"] = audit_manifest_binding(
            Path(args.manifest), Path(args.system) if args.system else None)
    report["ok"] = bool(report["model_audit"]["ok"]
                        and report["toy_fixture_audit"]["ok"]
                        and report.get("system_audit", {"ok": True})["ok"]
                        and report.get("manifest_binding_audit", {"ok": True})["ok"])
    text = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if args.out:
        outp = Path(args.out)
        outp.parent.mkdir(parents=True, exist_ok=True)
        outp.write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
