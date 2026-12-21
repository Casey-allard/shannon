#!/usr/bin/env python3
"""w5 Phase-21 audit: scan for Handelman/SOS certificate, Farkas dual, or Q<0 counterexample."""
import glob, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
files = []
for root, dirs, fs in os.walk(POD):
    for f in fs:
        p = os.path.join(root, f)
        if "w5_phase21_audit" in p:
            continue
        files.append(os.path.relpath(p, POD))
files.sort()
out = {
    "worker": "c7-s-w5", "phase": 21, "task": 132, "tree": "tree-6be26c8968d658d3",
    "pass": False, "audit_complete": False,
    "reason": "No Phase21 Pod S w1/w2/w3 certificate, dual/Farkas vector, or counterexample output files were present at audit time; only lead/ directory existed. Cannot certify a 586-orbit Handelman/SOS certificate, infeasibility dual, or Q<0 witness that is not present.",
    "files_present_in_phase21_pod_s_excluding_w5": files,
    "prior_phase20_status": {
        "source": "runs/phase20/pod_s_spectral/w1_sos_handelman/outputs/02_handelman_status.json",
        "summary": "No actual SOS/Handelman certificate or dual gap produced; 586 orbit variables formulated (degree0..3 counts [1,1,20,564]) but equality constraints not assembled and LP/SDP not run; Q_C0* positive at all tested P3 points, H sampled min L=.002224737484; no Q<0 found."
    },
    "checks": {
        "586_orbit_certificate": "NOT PRESENT: no c_o vector or polynomial coefficient identity to verify; no exact/rational coefficient file.",
        "farkas_or_dual": "NOT PRESENT: no y/direction, residual, objective, or solver status file.",
        "counterexample_Q_lt_0": "NOT PRESENT: no candidate p or separating direction file.",
        "structural_verification_possible": "Orbit count 586 from Phase20 w4/w1 is recorded in prior files, but no Phase21 certificate data exists to check c>=0 or Q - sum c_o S_o identity."
    },
    "discrepancies": ["Missing Phase21 w1/w2/w3 outputs; audit incomplete, pass false until certificates/duals/counterexamples are supplied."],
    "no_finite_only_Theta_claim": True
}
with open(os.path.join(OUT_ROOT, "verify_phase21_audit.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print("Phase21 audit: files", files, "pass", out["pass"])
