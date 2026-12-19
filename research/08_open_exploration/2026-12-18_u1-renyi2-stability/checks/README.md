# Checks and scripts

All numerical claims in this campaign are exploratory, not certificates.

- `renyi_floor.py` — builds the Fourier constraints for `F_n`, samples LP vertices
  by random linear objectives, and does local linear ascent for `||p||_2^2` at
  n=1,2,3. Writes `renyi_floor_results.json` (includes the n=2 and n=3 witnesses
  as support+values).
- `dnn_lift.py` — computes the max-atom LP and the DNN/Shor lift for n=1,2. Writes
  `dnn_lift_results.json`. Both equal `theta^{-n}` to solver precision.
- `phi_probe.py` — finite-n SLSQP probe of `Phi(eta)` for n=1,2. Writes
  `phi_probe_results.json`. Values are numerical local optima; SLSQP may find
  only a feasible local point, and the n=3 probe was not reliable due constraint
  scaling (not included).

Run from this directory with `python3 -B <script>.py`.
