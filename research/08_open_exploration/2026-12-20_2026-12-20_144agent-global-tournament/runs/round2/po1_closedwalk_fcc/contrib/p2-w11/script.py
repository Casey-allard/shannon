#!/usr/bin/env python3
"""Consolidated PO-1 p2-w11 evidence runner.

1. verify_counterexample.py : exact integer/Fraction certificate that
   C(G) (x) C(H) subset C(G boxtimes H) fails for G=H=C7.
2. spectral_trace_probe.py  : closed-walk trace/eigenvalue data for C5,C7,Cbar7
   and the sampled-extreme-pair weighted independence scan.
"""
from __future__ import annotations
import json, os, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"

def run(script: str) -> dict:
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(HERE / script)],
        cwd=str(HERE), env=ENV, capture_output=True, text=True, check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"{script} failed: {proc.stderr}")
    return json.loads(proc.stdout)

out = {
    "meta": {
        "agent": "p2-w11",
        "pod": "pod2_vrana",
        "subteam": "magnetic_fourier",
        "workstream": "PO-1",
        "round": 2,
        "target_object": "P2-W04-CLOSEDWALK-FCC",
    },
    "verdict": "REFUTED (exact algebraic counterexample, G=H=C7, b=c=(H,L,L,L,L,L,H))",
    "exact_counterexample": run("verify_counterexample.py"),
    "spectral_trace_probe": run("spectral_trace_probe.py"),
}
print(json.dumps(out, indent=2, sort_keys=True))
