"""Write deterministic exact Q(zeta_7) POVM control manifests into examples/.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_examples.py

Outputs (all under this agent directory):
  examples/exact_arrays_m2_rational_control.json
  examples/exact_povm_m2_rational_control.json
  examples/exact_arrays_m2_cyclotomic_control.json
  examples/exact_povm_m2_cyclotomic_control.json
and prints a deterministic verification summary to stdout.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import cyclotomic_povm as cp
from cyclotomic_povm import (
    Z7, ZERO, ONE, ZETA, mat_zero, mat_eye, mat_scale, mat_diag,
    mat_to_json, vec_to_json, vec_outer, default_sites, sha256_file,
    verify_exact_manifest,
)

EXAMPLES = HERE / "examples"
SITES = default_sites()
P0, P3 = 0 * 7 + 0, 3 * 7 + 3
Q1, Q2 = 0 * 7 + 3, 3 * 7 + 0


def rational_rank2_control():
    rho = mat_scale(mat_eye(2), Z7("1/2"))
    proj0 = mat_diag([Z7("1/2"), ZERO])
    proj1 = mat_diag([ZERO, Z7("1/2")])
    eff = [[mat_zero(2) for _ in range(49)] for _ in range(2)]
    eff[0][P0] = proj0
    eff[0][P3] = proj1
    eff[1][P0] = proj1
    eff[1][P3] = proj0
    return rho, eff


def cyclotomic_rank2_control():
    rho = mat_scale(mat_eye(2), Z7("1/2"))
    half = Z7("1/2")
    w_plus = [half, ZETA * half]
    w_minus = [half, -ZETA * half]
    zero = [ZERO, ZERO]
    vec = [[zero[:] for _ in range(49)] for _ in range(2)]
    vec[0][P0] = w_plus[:]
    vec[0][P3] = w_minus[:]
    vec[1][Q1] = w_plus[:]
    vec[1][Q2] = w_minus[:]
    eff = [[vec_outer(vec[i][u]) for u in range(49)] for i in range(2)]
    return rho, eff, vec


def manifest_base(cid):
    return {
        "manifest_kind": "povm_code_exact_qzeta7",
        "claim_id": cid,
        "claim_type": "povm_control_exact",
        "graph": "C7⊠²",
        "m": 2,
        "rank": 2,
        "local_dimension": 2,
        "sites": SITES,
        "field": {
            "name": "Q(zeta_7)",
            "degree": 6,
            "minpoly": "x^6+x^5+x^4+x^3+x^2+x+1",
            "basis": "1,zeta,...,zeta^5",
            "embedding": "zeta -> exp(2*pi*i/7)",
            "conjugation": "sigma_-1: zeta -> zeta^{-1}",
        },
        "encoding": {
            "rationals": "canonical 'p' or 'p/q' strings, q>0, gcd(|p|,q)=1; no floats/bools",
            "element": "list of 6 rational strings: c0 + c1*zeta + ... + c5*zeta^5",
            "matrix": "nested row lists of elements",
            "effects": "m x 49 x r x r nested lists of elements",
            "vectors": "m x 49 x r nested lists of elements (optional; E=w w^dagger)",
        },
        "normalization": {
            "convention": "per_message_rho",
            "pinned_verifier_semantics": "for each i: sum_{u=0}^{48} E_{i,u} = rho; Tr(rho)=1",
            "rho_trace_one": True,
            "note": "Sum_i E_i = I holds only when rho = I/m; it is NOT the pinned v1.1.0 condition.",
        },
    }


def write_example(stem, cid, rho, eff, vec=None):
    EXAMPLES.mkdir(parents=True, exist_ok=True)
    arrays = {
        "field": "Q(zeta_7)",
        "basis": "1,zeta,...,zeta^5",
        "rho": mat_to_json(rho),
        "effects": [[mat_to_json(eff[i][u]) for u in range(49)] for i in range(2)],
    }
    if vec is not None:
        arrays["vectors"] = [[vec_to_json(vec[i][u]) for u in range(49)] for i in range(2)]
    arr_name = f"exact_arrays_{stem}.json"
    arr_path = EXAMPLES / arr_name
    arr_path.write_text(json.dumps(arrays, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    man = manifest_base(cid)
    man["data"] = {"path": arr_name, "sha256": sha256_file(arr_path)}
    man["certificate"] = {
        "mode": "explicit_effects_and_vectors" if vec is not None else "explicit_effects",
        "effects_key": "effects",
        "vectors_key": "vectors" if vec is not None else None,
    }
    man_path = EXAMPLES / f"exact_povm_{stem}.json"
    man_path.write_text(json.dumps(man, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    return man_path, arr_path


def main():
    rho_r, eff_r = rational_rank2_control()
    m_r, a_r = write_example("m2_rational_control",
                             "exact-control-rational-rank2-m2", rho_r, eff_r)
    rho_c, eff_c, vec_c = cyclotomic_rank2_control()
    m_c, a_c = write_example("m2_cyclotomic_control",
                             "exact-control-cyclotomic-rank2-m2", rho_c, eff_c, vec_c)

    summary = {}
    for label, mp, ap in (("rational_rank2_control", m_r, a_r),
                          ("cyclotomic_rank2_control", m_c, a_c)):
        rep = verify_exact_manifest(mp)
        summary[label] = {
            "manifest": mp.name,
            "arrays": ap.name,
            "arrays_sha256": sha256_file(ap),
            "ok": rep["ok"],
            "accepted": rep["accepted"],
            "status": rep["status"],
            "failed_checks": [k for k, v in rep["checks"].items() if not v["ok"]],
            "gram_tr_rho3": rep["details"]["povm_exact_report"]["details"]["gram"]["tr_rho3"],
            "orthogonality_nonzero_products":
                rep["details"]["povm_exact_report"]["details"]["orthogonality"]["nonzero_products"],
            "pairs_checked":
                rep["details"]["povm_exact_report"]["details"]["orthogonality"]["pairs_checked"],
        }
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0 if all(v["ok"] for v in summary.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
