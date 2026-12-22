#!/usr/bin/env python3
"""Build the w3-audited w1-reported n24 F2 candidate for 04_candidate_validator.

K3 = [[1,2,3]] is the n3 record (D=3, R_phi matches the n3 pin to <1e-100).
Formula: [[U,K21],[K3,0]] B-first, y=3 coords first, x=21 last, U[:,0]=-t*.
Run:
  python 05_build_n24_candidate.py
  python 04_candidate_validator.py --candidate ../outputs/candidate_n24_F2B.json --label n24_F2B_w1scan
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import baseline_data_95 as A  # noqa: E402

K3 = np.array([[1, 2, 3]], dtype=np.int64)  # n3 record (verified by w3)
tstar = A.TSTAR
U = np.zeros((7, 3), dtype=np.int64)
U[:, 0] = (-tstar) % 7
Knew = np.vstack([
    np.hstack([U, A.K21_NP]),
    np.hstack([K3, np.zeros((1, 21), dtype=np.int64)]),
]) % 7
out = os.path.normpath(os.path.join(HERE, "..", "outputs",
                                     "candidate_n24_F2B.json"))
with open(out, "w") as fh:
    json.dump({"K": Knew.tolist(),
               "name": "n24_F2B_n21_mix_K3_w1scan",
               "formula": "[[U,K21],[K3,0]] B-first y=3 first, U[:,0]=-t*"},
              fh, indent=1)
print("wrote", out, "shape", Knew.shape)
