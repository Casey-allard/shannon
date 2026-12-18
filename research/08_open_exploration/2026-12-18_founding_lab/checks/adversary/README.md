# Adversary checks — task-6

Reruns and independent probes for `seats/adversary.md` (tree tree-e66fae5b61591497).
All files here are copies or new checks; no other seat's artifacts were modified.

## Reruns (all exit 0)

- `audit_entropy_rerun.py` -> `audit_entropy_results.json` == original `../entropy/audit_entropy_results.json`.
- `verify_matrix_delsarte_rerun.py` -> `matrix_results_rerun.json`; all solver values equal the original
  `../matrix/results.json`; `max_abs_err=1.092217214448965e-07`; elapsed 8.85 s.
- `stability_checks_rerun.py` -> `stability_checks.json` == original (but see the lambda2^2 margin correction).
- `theta_sdp_solutions_rerun.py` + `rank8_factor_c7sq.npy` -> `theta_sdp_solutions.json` == original;
  rank-8 witness verified (trace 1.0000000000000018, objective 11.006915699018126,
  rank 8, max |edge entry| 4.09e-14, eig_min -6.5e-17).
- `gadgets_rerun/run_all.sh` -> all exact alpha JSONs and `division_results.json` match `../gadgets/generated/`.
  Exact solver binaries are deleted by the script trap.
- `verify_wildcards_rerun.py` -> `calibration_wildcards.json` == original.

## Independent checks

- `independent_checks.py` -> `independent_checks.json`:
  * theta-corner entropy SDP: exp H_{TH(C7)}(U) = 2.10991627 = 7/theta, not theta;
    exp H_{TH(C7bar)}(U) = 3.31766720 = theta; C5 = 2.236068 (self-complementary coincidence).
  * R0 bracket on 980 codes with correct n=2 lower bound lambda2^2 eps:
    margin 0.04070634 (script used lambda2 eps -> 0.02405324); upper margin 0.14933791.
  * rank-8 witness rebuilt with the seat's explicit kernel basis; B orthonormality error 4.4e-16.
  * cubic polynomial / norm bound verified through n=8.
  * independent LP check exp(max_P H(G,P)) = chi_f(G) for P4 and C5.
- `w1_split_probe.py`: single-vertex split of TH(C5) gives 2.0000000005, of TH(C7) 3.000000001
  (so t_1(1)=alpha numerically).
- `w1_split_probe_n2.py`: single-vertex split of TH(C7^2) returns 11.006915733 vs theta^2=11.006915699
  (CLARABEL; no decrease at solver tolerance; numerical only, only one split family tested).

Allowed-to-write scope: this directory and `seats/adversary.md`.
