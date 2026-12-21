#!/usr/bin/env python3
"""Emit and exactly verify compressed quotient certificates (WITNESS_FORMAT
extension kind="discrete_z7_quotient_certificate").

Two product-subspace witnesses are produced:
  * d=8, k=4, H=ker(A), S={0}: M=7^4=2401  (full verify_discrete path)
  * d=9, k=5, H=ker(A), S={0}: M=7^5=16807 (exact quotient-certificate path,
    plus pod2_exact.verify_discrete on the expanded points)

Neither beats the certified threshold; they are exact verified examples of the
compressed-certificate format and of the toolkit's end-to-end pipeline.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import coset_toolkit as ct  # noqa: E402
import quotient_search as qs  # noqa: E402
from pod2_exact import verify_discrete, check_bound, sha256_file  # noqa: E402

out = {"certificates": []}
for (d, m, name) in [(8, 4, "witness_d8_k4_quotient.json"),
                     (9, 4, "witness_d9_k5_quotient.json")]:
    A, info = qs.find_product(d, m)
    assert A is not None, (d, m)
    H = ct.kernel_basis_f7(A.tolist(), d)
    k = d - m
    cert = ct.emit_quotient_certificate(
        H, d, [[0] * m],
        witness_id=f"pod2-w23-quotient-d{d}-k{k}-M{7**k}-v1",
        source={"pod": "pod2_torus_highd", "agent": "lq-p2-w23",
                "method": "block-diagonal product of cube-injective blocks; S={0}"},
        notes=(f"Product subspace H=ker(A) with blocks {info}; "
               "H cap B = {0} exactly (MITM); coset set S={0}."),
        out_path=HERE / name)
    vc = ct.verify_quotient_certificate(cert, do_independent_check=True)
    pts = ct.expand_cosets(H, d, [0], m)
    vd = verify_discrete([p.tolist() for p in pts], d)
    rec = {"file": name, "sha256_file": sha256_file(HERE / name),
           "d": d, "k": k, "M": cert["M"], "F_size": cert["F_size"],
           "F_sha256": cert["F_sha256"],
           "quotient_certificate_verify": vc,
           "pod2_exact_verify_discrete": vd,
           "bound": check_bound(cert["M"], d),
           "expanded_points": int(len(pts))}
    print(json.dumps({kk: vv for kk, vv in rec.items()
                      if kk not in ("pod2_exact_verify_discrete",)}, indent=1,
                     default=str), flush=True)
    print("verify_discrete ok:", vd.get("ok"), vd.get("methods_passed"),
          vd.get("reason"), flush=True)
    out["certificates"].append(rec)

(HERE / "witness_verification_report.json").write_text(
    json.dumps(out, indent=1, default=str))
print("wrote witness_verification_report.json")
