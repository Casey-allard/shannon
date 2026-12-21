"""Materialize the re-verified baseline d=8 M=12143 seed as a WITNESS_FORMAT.md
witness JSON (NOT a new record; starting seed re-verification), and a SHA-256
sidecar.  No search is performed here.

Run:
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_witness.py
"""
import hashlib
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds', 'd8_M12143.txt'))
OUT = os.path.join(HERE, 'witness_d8_M12143_baseline_reverified.json')
SHA = os.path.join(HERE, 'witness_d8_M12143_baseline_reverified.sha256')

rows = []
with open(SEED) as f:
    for line in f:
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        rows.append([int(v) for v in s.split()])
pts = np.array(rows, dtype=np.int64)
assert pts.shape == (12143, 8)
# canonical sorted order (does not change the set)
idx = (pts * (7 ** np.arange(7, -1, -1))).sum(axis=1)
assert len(set(idx.tolist())) == len(pts)
pts = pts[np.argsort(idx, kind='stable')]

witness = {
    "witness_id": "lq-p1-w17-d8-M12143-baseline-reverified",
    "kind": "discrete_z7",
    "d": 8,
    "claimed_M": int(pts.shape[0]),
    "points": pts.tolist(),
    "source": {
        "pod": "pod1_lower_records",
        "agent": "lq-p1-w17",
        "method": "re-materialized from read-only seed seeds/d8_M12143.txt; exact two-method re-verification only, no search improvement",
    },
    "notes": (
        "BASELINE STARTING SEED re-verified, NOT a new record and NOT a certified lower-bound improvement: "
        "M=12143 equals the campaign seed d8 M=12143 and is strictly below the certified-baseline threshold "
        "M>=12721 at d=8 (12143^(1/8) ~= 3.23997 < 3.2588407547461085). "
        "LNS/tabu was not completed in the interrupted session; exhaustive star-exchange scan found no "
        "improvement > 12143 (see work/star_gain_exact_T5.out)."
    ),
}
payload = json.dumps(witness, separators=(',', ':')).encode('utf-8')
with open(OUT, 'wb') as f:
    f.write(payload)
sha = hashlib.sha256(payload).hexdigest()
with open(SHA, 'w') as f:
    f.write(f"{sha}  {os.path.basename(OUT)}\n")
print("wrote", OUT, "bytes", len(payload))
print("sha256", sha)
with open(SEED, 'rb') as _f:
    seed_sha = hashlib.sha256(_f.read()).hexdigest()
print("source seed sha256:", seed_sha)
