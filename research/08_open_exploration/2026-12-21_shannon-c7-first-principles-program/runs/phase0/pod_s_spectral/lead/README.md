# Pod S lead directory — `c7-pod-s`

Track: invent/develop a new all-`n` monotone multiplicative upper-bound mechanism
(graph spectral point / type-adaptive functional / graph-limit or entropy
functional) that could evaluate below `theta(C7)=3.3176672073940954`.

This directory holds the lead's own probes and synthesis inputs:

- `scripts/window_exact.py` -> `outputs/window_exact.json`: high-precision cubic
  root verification of `theta(C7)` and W32.3 window arithmetic.
- `scripts/test_qt.py` -> `outputs/test_qt_outputs.json`: **killed** probe of
  `phi_t(G)=1/min_{x in simplex} x^T(I+tA_G)x` (single-letter values can fall
  below the certified floor; this is the `m_1(s)` member of the Track-33
  `m_n(s)`/`theta_COP(s)` family, not submultiplicative: at `t=0.75`,
  `phi(C5^2)=5 > phi(C5)^2=4.59`; only the Fekete limit `lim m_n(s)^{-1/n}` is
  a valid bound and that architecture belongs to Pod E / C1-SP-G2).
- `submission.md`: lead summary; top-level `OBJECT.md`, `CALIBRATION.md`,
  `BLOCKER.md`, `LEDGER.md`, `POD_REPORT.md/json` are the pod deliverables.

Status: phase 0 complete at top level; see `../POD_REPORT.md`.
