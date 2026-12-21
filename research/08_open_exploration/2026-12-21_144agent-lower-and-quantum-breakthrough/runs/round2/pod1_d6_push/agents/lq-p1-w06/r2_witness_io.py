#!/usr/bin/env python3
"""Witness finalization helpers for the Round-2 d=6 push (lq-p1-w06).

Writes WITNESS_FORMAT discrete_z7 JSON, a .sha256 sidecar, our own two-method
exact verification JSON, and invokes the shared Pod-6 verifier on the file.
"""
import hashlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SHARED_VERIFIER = os.path.join(CAMPAIGN, "checks", "verify_lower_and_quantum.py")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_witness(points, method, parent_tag="", extra_notes=""):
    pts = sorted([[int(c) for c in p] for p in points])
    M = len(pts)
    name = "witness_d6_M%d%s.json" % (M, parent_tag)
    path = os.path.join(HERE, name)
    w = {
        "witness_id": "lq-p1-w06-d6-M%d%s" % (M, parent_tag.replace("_", "-")),
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": M,
        "points": pts,
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w06",
            "method": method,
        },
        "notes": (
            "Round-2 d=6 push started from START_d6_M1120.json (M=1120). M=%d > 1120 is a new "
            "intermediate integer record. %s"
            % (M, extra_notes)
        ),
        "beats_certified_baseline": bool(M >= 1198),
        "certified_baseline": "3.2588407547461085",
        "minimal_M_to_beat_baseline_at_d6": 1198,
    }
    with open(path, "w") as f:
        json.dump(w, f, indent=1)
    sha = sha256_file(path)
    with open(path + ".sha256", "w") as f:
        f.write("%s  %s\n" % (sha, os.path.basename(path)))
    return path, sha


def finalize_witness(path, label=None):
    """Run our two-method verifier + shared verifier; write captured outputs."""
    import verify_witness
    label = label or os.path.basename(path).replace(".json", "")
    res = verify_witness.verify(path)
    out1 = os.path.join(HERE, "output_verify_%s.json" % label)
    with open(out1, "w") as f:
        json.dump(res, f, indent=2, sort_keys=True)
    ok = bool(res["verified_zero_conflict"])
    out2 = os.path.join(HERE, "output_shared_verifier_%s.json" % label)
    cmd = [sys.executable, "-B", "-W", "error", SHARED_VERIFIER, "--witness", path, "--json-out", out2]
    env = dict(os.environ)
    env.setdefault("CUDA_VISIBLE_DEVICES", "")
    env.setdefault("OMP_NUM_THREADS", "1")
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("MKL_NUM_THREADS", "1")
    env.setdefault("TMPDIR", "/tmp")
    cp = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=CAMPAIGN)
    with open(os.path.join(HERE, "output_shared_verifier_%s.txt" % label), "w") as f:
        f.write(cp.stdout)
    if cp.stderr:
        with open(os.path.join(HERE, "output_shared_verifier_%s.stderr.txt" % label), "w") as f:
            f.write(cp.stderr)
    shared_ok = (cp.returncode == 0)
    summary = {
        "witness": path, "sha256": res["sha256"], "M": res["certified_M"],
        "own_verifier_ok": ok,
        "method1_bitmask_ok": res["method1_bitmask_ok"],
        "method2_coordinate_ok": res["method2_coordinate_ok"],
        "shared_verifier_exit": cp.returncode, "shared_verifier_ok": shared_ok,
        "own_verify_output": out1,
        "shared_verify_output": out2,
    }
    return summary
