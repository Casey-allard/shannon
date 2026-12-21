# Independent checks

Standalone verifiers for this campaign's claims. A verifier shares no code with the scripts that produced the claim, runs with `python -B -W error`, and uses exact arithmetic or two solvers. Name each one after the claim it checks.

- `verify_lower_and_quantum.py` — exact copy of the v1.1.0 verifier from base
  `a5a45703` (sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`),
  selftest 64/64. Handles `discrete_z7`, `continuous_torus`,
  `npa_degree4`, `povm_code`, and `lean_module` manifests. Reproduce its
  interface with `--schema`.
- `verify_rational_farkas.py` — new Pod-6-owned exact rational PSD/Farkas
  certificate verifier (to be delivered with deterministic self-tests during
  Round 1). It must check the exact rational certificate over Q, not only a
  float SDP residual.
- `test_verify_lower_and_quantum.py` — copied legacy self-test wrapper.

No teammate may edit the verifier while other pods are producing claims. Pod 6
owns both verifier files and any interface changes; findings should be sent to
Pod 6/root.
