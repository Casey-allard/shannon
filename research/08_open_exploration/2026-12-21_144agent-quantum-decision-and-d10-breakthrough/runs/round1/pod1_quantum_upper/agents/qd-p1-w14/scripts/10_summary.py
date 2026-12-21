#!/usr/bin/env python3
"""Assemble outputs/REDUCTION_SUMMARY.json and outputs/SHA256.json."""
import hashlib, json
from pathlib import Path
OUT = Path(__file__).resolve().parent.parent / "outputs"

def load(name):
    with open(OUT / name) as f:
        return json.load(f)

summary = {
    "agent": "qd-p1-w14",
    "pod": "pod1_quantum_upper (round 1)",
    "m": 11,
    "model": "degree-4 clique-localizer K lift (4957 vars, 22 realified PSD blocks, 771 real block dims, 19496 svec rows, 53 eq rows rank 27, 44 ineq rows), exported by prior lq-p4u-w06",
    "augmented_equalities": load("augmented_rank.json"),
    "exact_rref": load("exact_nullspace_report.json"),
    "common_kernels_full_vars": load("common_kernel_full.json"),
    "common_kernels_affine_hull": load("common_kernel_aug.json"),
    "dual_ansatz": load("dual_ansatz.json"),
    "diagonal_dual_lp": load("diagonal_dual_lp.json"),
    "diagonal_dual_rational": load("diagonal_dual_rational.json"),
    "reduced_model": load("reduced_model_info.json"),
}
with open(OUT / "REDUCTION_SUMMARY.json", "w") as f:
    json.dump(summary, f, indent=1)

hashes = {}
for p in sorted(OUT.iterdir()):
    if p.is_file() and p.name != "SHA256.json":
        h = hashlib.sha256()
        with open(p, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        hashes[p.name] = h.hexdigest()
with open(OUT / "SHA256.json", "w") as f:
    json.dump(hashes, f, indent=1)
print("wrote", len(hashes), "hashes")
for k, v in hashes.items():
    print(v[:16], k)
