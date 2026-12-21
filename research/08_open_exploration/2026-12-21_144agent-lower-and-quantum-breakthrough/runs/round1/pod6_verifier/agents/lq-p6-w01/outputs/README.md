# Outputs — lq-p6-w01

- `test_results.json` — machine-readable results of `test_discrete_z7_verifier.py` (`summary.all_passed: true`, 40/40).
- `selftest_output.txt` — captured stdout of the 40-check test suite; `selftest_stderr.txt` is empty.
- `module_selftest_output.txt` — captured `discrete_z7_verifier.py --selftest` (5/5).
- `seed_agreement.json` — per-seed full-file dual-method results, timings, and 10 seed-derived mutation comparisons; `summary.all_passed: true`.
- `seed_agreement_output.txt` — captured stdout of `measure_seeds.py` (21/21 checks); `seed_agreement_stderr.txt` is empty.
- `shared_verifier_audit.txt` — concise notes on the read-only audit of the shared `checks/verify_lower_and_quantum.py` discrete checks.
