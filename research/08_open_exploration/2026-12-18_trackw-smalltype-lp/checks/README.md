# Checks and results

- `trackw_smalltype.py` — computes Marton λ (CLARABEL theta-body SDP), the
  fixed-type Lovász θ via the S_n-invariant theta SDP (SCS), the unweighted
  Delsarte LP calibration (n=1..7), and the naive type-margin Delsarte LP for
  n=6,7. Writes `trackw_smalltype_results.json`.
- Numerical, not exact arithmetic. The theta SDP values are 45.00031 (n=6)
  and 104.99952 (n=7) at SCS eps=1e-5 (times 2.8 s and 174.7 s).
- The `q=5` Krawtchouk matrix is imported from the existing Step-21
  `qpsi_cert/qpsi_lib.py`. The script has no writes outside its results file.

Run from this directory with `python3 -B trackw_smalltype.py`.
