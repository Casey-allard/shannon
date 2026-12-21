# Independent checks and exact verifier

The authoritative entry point for this campaign is:

`checks/verify_lower_and_quantum.py`

Pod 6 owns its implementation and self-tests. It must cover, at minimum:

- discrete `Z7^d` witnesses: two independent exact zero-conflict methods
  (big-integer bitmask and direct cyclic-coordinate/Chebyshev check);
- continuous-torus witnesses: exact `fractions.Fraction` cyclic `L∞ >= 1`
  checks modulo `7/2`;
- Pod-4 quantum claims: `CLARABEL` primal/dual residual and dual-eigenvalue
  receipts for degree-4 NPA, plus exact Gram/orthogonality checks for any
  `m=11` POVM witness;
- Pod-5 Lean modules: static scan and Lean-kernel `#print axioms` logs;
- mandatory deterministic self-tests, including intentionally invalid
  witnesses.

All runs use:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --selftest
```

Pod-specific independent scripts may also live here if the root or Pod 6 moves
them there after audit; candidate producers must not edit Pod 6's verifier.
