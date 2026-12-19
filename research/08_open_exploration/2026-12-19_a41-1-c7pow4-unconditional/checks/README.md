# Independent checks

| file | content |
| :--- | :--- |
| `verify_a41_1_unconditional.py` | zero-shared-code standalone verifier: 4D FFT -> 2^52 quantization -> exact integer ternary U^T X U / U^T U -> generalized eigensolve + shifted Cholesky for all 183 blocks (incl. augmented apex); 183/183 pass pos and sgn |
| `a41_1_unconditional_verification.json` | full verifier receipt with per-block lambda_min, Weyl margin, Cholesky flags, exact rational lb certificates and high-precision roots |
| `../baseline_gate_results.json` | Stage-41 ternary projector baseline gate (183/183, 35/35 orbits, max_bit_err 0) |

Run: `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_a41_1_unconditional.py`
