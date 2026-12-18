# checks/matrix — matrix- and operator-valued Delsarte checks

Files:
- verify_matrix_delsarte.py — standalone numerical verification for
  research/08_open_exploration/2026-12-18_founding_lab/seats/matrix-delsarte.md
- results.json — output of the last run (floating point, CLARABEL/HiGHS)

It checks:
1. scalar Delsarte primal/dual LP = vartheta on C5, C7, C7^2, G27;
2. matrix-valued Delsarte dual SDP = vartheta for d=1,2,3;
3. matrix autocorrelation primal SDP = vartheta for d=1,2;
4. block-PSD theta SDP = d*vartheta for d=1,2,3 (escape test).

Dependencies are not vendored.  Reproduce in a throwaway venv:

  python3 -m venv /tmp/mds_venv
  /tmp/mds_venv/bin/pip install numpy scipy cvxpy clarabel
  cd research/08_open_exploration/2026-12-18_founding_lab/checks/matrix
  /tmp/mds_venv/bin/python -B verify_matrix_delsarte.py --json results.json

Expected: exit 0, max abs error <= 2e-5 (observed 1.09e-7), ~11 s CPU.
