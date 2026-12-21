#!/usr/bin/env python3
"""Collect the best exact d=7 witness produced by seat qd-p3-w14, materialize it
as a discrete_z7 JSON witness, and emit hashes / baseline arithmetic.

Best is chosen among:
  * outputs/lns_best_points.npy          (seeded full-space LNS / releases)
  * outputs/domwall_best_points.npy      (twisted domain-wall trials)
  * outputs/bp_best_points.npy           (twisted BP/WP decimation, below seed)
  * the prior d7 M=3686 seed (read-only input)
Every candidate is re-checked with the independent engine conflict test.
"""
from pathlib import Path
import hashlib
import json
import shutil
import numpy as np

import z7engine as E

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
INPUTS = HERE / "inputs"
INPUTS.mkdir(exist_ok=True)
CAMPAIGN = HERE.parents[4]
PRIOR = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SIB = HERE.parent

SEED = PRIOR / "seeds" / "d7_M3686.txt"
B = 32588407547461085
D = 7


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def load_txt(p, d=7):
    pts = []
    with open(p) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            v = [int(x) for x in s.split()]
            assert len(v) == d
            pts.append(v)
    return np.array(pts, dtype=np.int64)


def main():
    # copy read-only inputs for reproducibility (inside own dir only)
    inputs = {
        "d7_M3686_seed.txt": SEED,
        "d4_M108_seed.txt": PRIOR / "seeds" / "d4_M108.txt",
        "d5_M367_seed.txt": PRIOR / "seeds" / "d5_M367.txt",
        "d3_M33_reference.json": SIB / "qd-p3-w19" / "input_d3_M33.json",
        "d2_M10_reference.json": SIB / "qd-p3-w22" / "witness_d2_M10.json",
    }
    hashes = {}
    for name, src in inputs.items():
        dst = INPUTS / name
        shutil.copyfile(src, dst)
        hashes[name] = {"source": str(src), "sha256": sha256_file(dst)}
    with (INPUTS / "input_hashes.json").open("w") as f:
        json.dump(hashes, f, indent=1)

    candidates = []
    seed_pts = load_txt(SEED, 7)
    candidates.append(("prior_seed_d7_M3686", seed_pts, "read-only prior seed (prior d7 record)"))
    for name, desc in [
        ("lns_best_points.npy", "full-space d7 LNS / layer-cell release best"),
        ("domwall_best_points.npy", "twisted domain-wall best"),
        ("bp_best_points.npy", "twisted-phase BP/WP decimation best"),
    ]:
        p = OUT / name
        if p.exists():
            arr = np.load(p).astype(np.int64)
            candidates.append((name.replace(".npy", ""), arr, desc))

    best = None
    report = []
    for name, pts, desc in candidates:
        pk = E.Packing(7).load_points(pts % 7)
        ok, pairs = pk.conflicts()
        rec = {"name": name, "M": int(pk.count), "independent": bool(ok),
               "conflict_pairs": len(pairs), "desc": desc}
        report.append(rec)
        print(f"[candidate] {name}: M={pk.count} ok={ok} pairs={len(pairs)}")
        if ok and (best is None or pk.count > best[1]):
            best = (name, int(pk.count), pts % 7, desc)

    name, M, pts, desc = best
    assert M == len(pts)
    # exact baseline arithmetic
    lhs = M * (10 ** (16 * D))
    rhs = B ** D
    beats = bool(lhs > rhs)
    root = M ** (1.0 / D)
    threshold = 3904
    wit_id = f"qd-p3-w14-d7-M{M}-{name}"
    wit = {
        "witness_id": wit_id,
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": int(M),
        "points": [[int(x) for x in row] for row in pts.tolist()],
        "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w14",
                   "seat": "nonK5",
                   "method": "twisted-phase k0!=0 BP/WP decimation; twisted heterogeneous gluing; d7 LNS wrap-up",
                   "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
                   "candidate": name, "description": desc},
        "notes": ("Best d=7 witness found/held by seat qd-p3-w14 (non-K5 twisted phase "
                  "attack). If this equals 3686 it is the prior record seed, not a new "
                  "record; all this seat's new searches stayed at or below this size. "
                  "Exact integer coordinates in [0,6]^7."),
    }
    wit_path = HERE / f"witness_best_d7_M{M}.json"
    with wit_path.open("w") as f:
        json.dump(wit, f)
    wit_sha = sha256_file(wit_path)
    meta = {
        "agent": "qd-p3-w14",
        "d": D,
        "best_M": int(M),
        "best_candidate": name,
        "witness_path": str(wit_path),
        "witness_sha256": wit_sha,
        "root_float": root,
        "baseline_exact_integer_beats": beats,
        "threshold_M": threshold,
        "below_threshold_by": int(threshold - M),
        "gap_to_prior_record": int(M - 3686),
        "candidate_audit": report,
    }
    with (OUT / "best_witness_meta.json").open("w") as f:
        json.dump(meta, f, indent=1)
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
