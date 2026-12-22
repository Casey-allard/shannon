#!/usr/bin/env python3
"""Build and self-verify the exact Lovasz-theta certificate JSON for Pod V.

Reproducible invocation (pinned interpreter):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_certificates.py
"""
from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from shannon_calib.certificates import (FIELD_Q5, FIELD_Q7, build_all_certificates,
                                        verify_all_certificates,
                                        verify_tensor_product_theta_certificate)
from shannon_calib.fields import QRoot5, QSeven


def main() -> int:
    certs = build_all_certificates()
    verification = verify_all_certificates(certs)
    # exact tensor-product corollaries theta(C5^2)=5, theta(C7^2)=theta(C7)^2
    t = QSeven(-1, 6, -2)
    tensor_c5 = verify_tensor_product_theta_certificate(certs["C5"], Fraction(5))
    tensor_c7 = verify_tensor_product_theta_certificate(certs["C7"], t * t)
    assert tensor_c5["ok"] and tensor_c7["ok"], (tensor_c5, tensor_c7)

    outdir = ROOT / "certificates"
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / "theta_certificates.json"
    blob = json.dumps(certs, indent=2, sort_keys=True) + "\n"
    path.write_text(blob, encoding="utf-8")

    # reload from disk and verify again (guards JSON encoding/decoding)
    reloaded = json.loads(path.read_text(encoding="utf-8"))
    verification_reloaded = verify_all_certificates(reloaded)
    assert all(v["ok"] for v in verification_reloaded.values())

    report = {
        "script": "scripts/build_certificates.py",
        "certificates_file": "certificates/theta_certificates.json",
        "certificates_sha256": hashlib.sha256(blob.encode()).hexdigest(),
        "verification": {k: {
            "ok": v["ok"], "value": v["value"], "value_approx": v["value_approx"],
            "field": v["field"], "checks_all_true": all(v["checks"].values()),
            "psd_primal_rank": v["psd_primal"]["rank"],
            "psd_dual_rank": v["psd_dual"]["rank"],
            "psd_gram_rank": v["psd_gram"]["rank"],
            "verdict": v["verdict"],
        } for k, v in verification.items()},
        "tensor_product_corollaries": {
            "C5^2": {"theta_upper_orthonormal": "5", **tensor_c5},
            "C7^2": {"theta_upper_orthonormal": "theta(C7)^2 = (-1+6y-2y^2)^2", **tensor_c7},
        },
        "status": "CERTIFICATES_BUILT_AND_EXACTLY_VERIFIED",
    }
    (outdir / "build_report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
