#!/usr/bin/env python3
"""W-01 / 05: the uniform-C5 calibration check for the type-refined fractional-Haemers bound.

The W-01 spec demands that the uniform-C5 calibration give 5^{n/2} exactly.
For the fractional-Haemers family this fails already at n=1 and again at n=2:

  n=1: H_f^F(C5) = 5/2 (Lean: ShannonC7.StructuralBounds.fracHaemers_oddCycle, k=2)
       while 5^{1/2} = sqrt(5) = 2.2360679...  -> 5/2 != sqrt(5).
  n=2: H_f^F(C5^{boxtimes 2}) >= 21/4 = 5.25 (record: Cycle-21 orbit LP)
       while 5^{2/2} = 5.
       The LP surrogate used in 03 (fractional clique cover of C5^2) is 25/4 = 6.25
       with an exact dual certificate; it is also not 5.

The ordinary Delsarte C5 type-LP *does* give 5 at n=2 (record: w2_fusion_C5_passband.py),
which is exactly the excluded theta_w-tight class of object.

Run: python3 -B 05_uniform_calibration.py
Output: results/05_uniform_calibration.json
"""
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"

with open(RES / "03_lp_certificates.json") as f:
    certs = json.load(f)
cs = certs["c5_squared_uniform_calibration"]

out = {
    "criterion": "uniform-C5 calibration must give 5^{n/2} exactly",
    "n1": {
        "value": "5/2",
        "value_float": 2.5,
        "target": "sqrt(5)",
        "target_float": math.sqrt(5),
        "equal": False,
        "source": "ShannonC7/StructuralBounds.lean: fracHaemers_oddCycle (k=2)",
    },
    "n2": {
        "alpha_C5sq": cs["alpha"],
        "record_H_f_lower_bound": "21/4",
        "record_H_f_lower_bound_float": 5.25,
        "record_source": "research/01_spectral_and_upper_atlas/c7_new_math/cycle21/sift/cycle21_sift.md:20",
        "lp_surrogate_value": cs["exact"]["primal_value"],
        "lp_surrogate_value_float": cs["primal_value"],
        "target": "5",
        "equal": False,
    },
    "conclusion": "FAIL: the type-refined fractional-Haemers family is not exact at uniform C5; "
                  "the strict uniform-C5 calibration of the W-01 spec is not met. "
                  "Per the W-01 cancel condition this is a logical kill of this relaxation as a calibrated candidate.",
}
with open(RES / "05_uniform_calibration.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))
print("wrote", RES / "05_uniform_calibration.json")
