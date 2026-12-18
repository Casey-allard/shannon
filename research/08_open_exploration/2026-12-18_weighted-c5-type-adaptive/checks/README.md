# W-01 checks

All scripts live next to the campaign README. Run from this directory.

| script | needs | output |
| :--- | :--- | :--- |
| `01_constants.py` | Python stdlib for the exact part; `cvxpy` + CLARABEL on wick for the weighted-theta SDP | `results/01_constants.json` |
| `02_n2_types.py` | stdlib only | `results/02_n2_types.json` |
| `03_lp_certificates.py` | `scipy.optimize.linprog` (HiGHS) on wick | `results/03_lp_certificates.json` |
| `04_verify_certificates.py` | stdlib only; this is the independent exact verifier (Fraction arithmetic, rebuilds the graphs and all cliques, no solver) | prints `ALL EXACT CHECKS PASS`; exit 0 iff pass |
| `05_uniform_calibration.py` | stdlib only | `results/05_uniform_calibration.json` |

```
python3 -B 02_n2_types.py
python3 -B 05_uniform_calibration.py
python3 -B -W error 04_verify_certificates.py

# on wick (/home/callard/shannon/.venv):
/home/callard/shannon/.venv/bin/python -B 01_constants.py
/home/callard/shannon/.venv/bin/python -B 03_lp_certificates.py
```

Notes
- `03_lp_certificates.py` solves both the fractional clique-cover LP and its dual with HiGHS,
  records the primal/dual residuals and rounds the solution to exact rationals; the exact
  verification is in `04_verify_certificates.py`.
- `04_verify_certificates.py` has no SciPy dependency and does not import solver code.
  It re-enumerates all cliques of the type-class graphs and of C5^2 and checks each rounded
  certificate exactly.
- No script writes outside this `checks/` directory. No background jobs.
