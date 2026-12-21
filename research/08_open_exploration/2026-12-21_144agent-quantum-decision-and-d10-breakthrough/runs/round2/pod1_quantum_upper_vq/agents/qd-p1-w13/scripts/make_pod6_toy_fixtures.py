#!/usr/bin/env python3
"""Tiny rational VQ-like fixtures for both Pod-6 rational_farkas encodings.

Toy model (homogeneous in (t,x), p = x):
  PSD block M(t,x) = diag(t+x, t-x) >= 0   (M^0=I, M^1=diag(1,-1))
  inequality x <= 0                        (G=1, h=0, slack = -x >= 0)
  normalization p = x = 1
Infeasible: x=1 violates x<=0.

Form A (homogenized primal feasibility system):
  PSD variables: M_slack(2x2), ineq_slack(1x1); free: t, x
  L=4 equations (M00, M11, inequality slack, normalization x=1)
  Farkas certificate y = [0,0,1,-1]: Y=0 PSD, lambda=1>=0, nu=-1<0,
  stationarity t: -(y0+y1)=0, x: -y0+y1+y2+y3=0, obj=nu*1=-1<0.

Form B (dual feasibility encoded as feasibility_primal):
  PSD variables: Y(2x2), lambda(1x1); no free variables; L=2 equations:
   x-stationarity: <-M^1,Y> + 1*lambda = 1
   t-stationarity: <-M^0,Y> + (-h)*lambda = 0
  certificate: Y=0, lambda=1 (both PSD) satisfies both exactly.
  reconstruction map is Lx0 (R=0), reduced_y=[].

Writes manifests/systems under outputs/pod6_toy_fixture/ and runs the
campaign verifier checks/verify_rational_farkas.py on both, saving results
to outputs/pod6_toy_fixture_results.json.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs" / "pod6_toy_fixture"
REPO = Path(__file__).resolve().parents[9]
VERIFIER = (REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
            / "checks/verify_rational_farkas.py")


def canon(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("utf-8")


def sha(obj) -> str:
    return hashlib.sha256(canon(obj)).hexdigest()


def hashes(system):
    return {
        "system_sha256": sha(system),
        "blocks_sha256": sha(system["psd_blocks"]),
        "equations_sha256": sha({"rhs": system["rhs"], "free_variables": system["free_variables"]}),
    }


def dense2(entries):
    return [[entries[i][j] for j in range(len(entries))] for i in range(len(entries))]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    zero2 = [[0, 0], [0, 0]]
    e00 = [[1, 0], [0, 0]]
    e11 = [[0, 0], [0, 1]]
    m1 = [[1, 0], [0, -1]]                 # M^1
    m0 = [[1, 0], [0, 1]]                  # M^0
    minus_m1 = [[-1, 0], [0, 1]]
    minus_m0 = [[-1, 0], [0, -1]]

    # ---------------- Form A ----------------
    systemA = {
        "psd_blocks": [
            {"name": "M_slack", "size": 2,
             "constraint_coeffs": [e00, e11, zero2, zero2]},
            {"name": "ineq_slack", "size": 1,
             "constraint_coeffs": [[[0]], [[0]], [[1]], [[0]]]},
        ],
        "rhs": [0, 0, 0, 1],
        "free_variables": [
            {"name": "t", "coeffs": [-1, -1, 0, 0]},
            {"name": "x", "coeffs": [-1, 1, 1, 1]},
        ],
    }
    hA = hashes(systemA)
    yA = [0, 0, 1, -1]
    manifestA = {
        "manifest_kind": "rational_farkas",
        "claim_id": "w13-vq-toy-formA-farkas",
        "claim_type": "exclusion_certificate",
        "system": systemA,
        "certificate": {
            "kind": "infeasibility_farkas",
            "claimed_dual_objective": "-1",
            "claimed_margin": "1",
        },
        "reconstruction": {
            "map": [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
            "reduced_y": yA,
            **hA,
        },
    }
    (OUT / "toy_formA_manifest.json").write_text(json.dumps(manifestA, indent=2) + "\n", encoding="utf-8")

    # ---------------- Form B ----------------
    systemB = {
        "psd_blocks": [
            {"name": "Y", "size": 2,
             "constraint_coeffs": [minus_m1, minus_m0]},
            {"name": "lambda", "size": 1,
             "constraint_coeffs": [[[1]], [[0]]]},
        ],
        "rhs": [1, 0],
        "free_variables": [],
    }
    hB = hashes(systemB)
    manifestB = {
        "manifest_kind": "rational_farkas",
        "claim_id": "w13-vq-toy-formB-feasibility",
        "claim_type": "feasibility_certificate",
        "system": systemB,
        "certificate": {
            "kind": "feasibility_primal",
            "blocks": {"Y": [[0, 0], [0, 0]], "lambda": [[1]]},
            "free_values": [],
        },
        "reconstruction": {
            "map": [[], []],
            "reduced_y": [],
            **hB,
        },
    }
    (OUT / "toy_formB_manifest.json").write_text(json.dumps(manifestB, indent=2) + "\n", encoding="utf-8")

    # run verifier on both
    results = {}
    for tag, mf in (("formA", OUT / "toy_formA_manifest.json"), ("formB", OUT / "toy_formB_manifest.json")):
        out_json = OUT / f"{tag}_verifier_report.json"
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(VERIFIER), "--manifest", str(mf), "--json-out", str(out_json)],
            capture_output=True, text=True, env={**__import__("os").environ, "CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"},
        )
        rep = json.loads(out_json.read_text()) if out_json.exists() else None
        first = (rep or {}).get("results", [{}])[0] if (rep or {}).get("results") else {}
        results[tag] = {
            "returncode": proc.returncode,
            "accepted": first.get("accepted"),
            "ok": (rep or {}).get("ok"),
            "failed_checks": first.get("failed_checks"),
            "stdout_tail": proc.stdout[-500:],
            "stderr_tail": proc.stderr[-500:],
        }
        print(tag, "rc", proc.returncode, "accepted", results[tag]["accepted"], "ok", results[tag]["ok"],
              "failed", results[tag]["failed_checks"])
    (OUT.parent / "pod6_toy_fixture_results.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    if not all(r["returncode"] == 0 and r["accepted"] for r in results.values()):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
