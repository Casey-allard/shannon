#!/usr/bin/env python3
"""Write outputs/hashes.json (SHA-256 of code, certificates, outputs, docs).

Excludes submission.json, outputs/hashes.json and outputs/check_hashes.txt to
avoid self-reference.  Run after docs/outputs are final.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

PATTERNS = [
    "README.md","submission.md","README_phase28_baseline.md","submission_phase28_baseline.md",
    "shannon_calib/*.py","scripts/*.py","scripts/*.sh","certificates/*.json","data/*.json",
    "outputs/build_certificates.txt","outputs/selftest.json","outputs/selftest.txt",
    "outputs/selftest_phase29.json","outputs/selftest_phase29.txt",
    "outputs/phase29_claim_audit.json","outputs/phase29_claim_audit.txt",
    "outputs/n12_hitting_phase29_audit.json","outputs/n12_hitting_phase29_audit.txt",
    "outputs/n12_own_E_audit.json","outputs/n12_own_best_audit.json","outputs/n12_bestR2_decimal80.json",
    "outputs/weak_trmi_linear_K_audit.json","outputs/weak_trmi_linear_K_audit.txt",
    "outputs/weak_trmi_conditional_audit.json","outputs/weak_trmi_conditional_audit.txt",
    "outputs/phase28_hashes_baseline.json",
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    files = {}
    for pat in PATTERNS:
        for p in sorted(ROOT.glob(pat)):
            if p.is_file():
                files[str(p.relative_to(ROOT))] = sha256(p)
    # hygiene: no bytecode caches inside deliverable dir
    pycache = [str(p.relative_to(ROOT)) for p in ROOT.rglob("__pycache__")]
    pyc = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.pyc")]
    manifest = {
        "generated_by": "scripts/hash_manifest.py",
        "algorithm": "sha256",
        "count": len(files),
        "files": files,
        "pycache_dirs": pycache,
        "pyc_files": pyc,
        "excluded_self_referential": ["submission.json", "outputs/hashes.json", "outputs/check_hashes.txt"],
    }
    out = ROOT / "outputs" / "hashes.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"hashes_file": "outputs/hashes.json", "count": len(files),
                      "hashes_sha256": sha256(out), "pycache_dirs": pycache,
                      "pyc_files": pyc}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
