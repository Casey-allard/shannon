# `p6_w11` — Duplicate / Kill Detector for Buckets 1–5 (`pod6_redteam`)

Deterministic 3-channel detector identifying duplicates and disguised renamings
of closed obstruction Buckets 1–5 from
`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`.

## Files
- [script.py](script.py) — runnable detector, CLI (`--input`), live reference verifications, and 23-case control suite.
- [output.json](output.json) — captured deterministic output (reference checks + per-case verdicts and channel evidence).
- [submission.json](submission.json) — contract metadata (`is_candidate: false`, `status: "numerical"`).

## Detection Architecture
Each bucket combines three independent channels:
1. **Keyword channel (capped at 3.0):** canonical terms with a conservative same-clause negation guard (ignores disclaimer clauses such as *"does not construct an orthogonal representation"*).
2. **Mathematical-primitive channel (capped at 4.0):** regexes over structural primitives (`w >= 0` clique LP, `A_ii = I_k` / `A_ij = 0` on non-edges, `X >= 0` PSD / orthonormal labeling / `(M+M^\dagger)/2`, `P^2=P` contractive `l_p` / oblique / `||A||_{p->q}`, `J = diag(+I_p,-I_q)` / `|v^\dagger J v|^\gamma` / isotropic null vector).
3. **Behavioral fingerprint channel (capped at 5.0):** exact/tolerance numeric signatures (`chibar_f`, fractional/integer Haemers, `P_3` `F_{1/3} = 5.5934`, nullcone floor quantization, Lovász `vartheta`, Riesz–Thorin zero slope at `p=2+`, Hadamard `||H_2^{\otimes 2}||_{\infty\to 1} > ||H_2||_{\infty\to 1}^2`, Krein signature packing violations above `(2,2)`).

**Verdict rule:**
- `KILL`: `(confidence_channels >= 2 and score >= 4.0)` or `(strong behavioral hit with behavioral score >= 4.0)`.
- `FLAG`: not `KILL` and `score >= 2.0`.
- `CLEAR`: otherwise.

Overall record verdict is `KILL_DUPLICATE` if any bucket is `KILL`, `FLAG_CLOSE_REVIEW` if any bucket is `FLAG`, else `PASS_BUCKETS_1_TO_5`.

## Usage
```bash
# Run full reference verification + 23-case control suite and regenerate output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

# Classify any candidate JSON record or list of records
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --input candidate.json
```

## Exact / Computer-Assisted vs. Numerical vs. Killed
- **Exact / algebraic checks (run inside `script.py`):**
  - Bucket 2 explicit `k=2` block Haemers realization `U U^T` (`10×10` for `C_5`: `rank=5`, `rank/2 = 2.5`; `14×14` for `C_7`: `rank=7`, `rank/2 = 3.5`; verified `diag_blocks_are_I2 = true`, `non_edge_blocks_zero = true`).
  - Bucket 4 exact exhaustive `{-1,+1}^n` evaluation: `||H_2||_{\infty\to 1} = 2.0`, `||H_2^{\otimes 2}||_{\infty\to 1} = 8.0`, submultiplicativity ratio `2.0 > 1.0` (`submult_violated = true`); `||I_2||_{2\to\infty} = ||I_2||_{1\to 2} = 1.0`.
  - Bucket 5 explicit isotropic null-cone witness at signature `(1,1)`: `v = [1, 1]`, `v^\dagger J v = 0.0`, `(10^6 v)^\dagger J [1,-1] = 2000000.0`.
- **Numerical checks (floating-point solvers):**
  - Bucket 1 `scipy.optimize.linprog` (HiGHS): `C_5 = 2.5`, `C_7 = 3.5`, `\overline{C_7} = 2.3333333333333335` (`max_abs_err = 0.0`).
  - Bucket 3 `cvxpy` + `CLARABEL`: `C_5 = 2.2360679774999737`, `C_7 = 3.3176672073943982`, `\overline{C_7} = 2.1099162641750837`, `C_7 \cdot \overline{C_7} = 7.000000000001771` (`max_abs_err = 3.410605131648481e-13`).
- **Cited obstruction-map values (not re-solved locally):**
  - Bucket 5 `gamma=1` packing violations at `(3,1): 1.038992`, `(3,3): 1.045595`, `(4,2): 1.096490` (`exp82`–`exp83`).
  - Bucket 2 `P_3` product `F_{1/3} = 5.5934` (`exp79`–`exp80`) and nullcone error floors `{0.5, 1.0}` (`C_5`), `{1.0, 2.0}` (`C_7`) (`exp81`).
- **Control suite results (`23/23` exact matches, zero warnings):**
  - Positive controls: `15/15` killed (3 per bucket: direct, disguised terminology, behavioral-only). Note: `pos_b2_direct_haemers_cvz` correctly triggers `[1, 2]` because fractional Haemers shares the exact `(2.5, 3.5, 7/3)` numeric signature of fractional clique cover.
  - Cross-bucket hybrid controls: `2/2` exact matches (`[2, 4]` oblique Haemers, `[1, 3]` QSTAB + Lovász).
  - Negative controls: `6/6` `PASS_BUCKETS_1_TO_5` (`0` false kills, `0` false flags), including out-of-scope Buckets 11/19/20-25/27, a benign division-ring cohomology description containing a negation disclaimer, and a clean Species-1 phase-coupling description.
  - Per-bucket recall: B1 `5/5`, B2 `4/4`, B3 `4/4`, B4 `4/4`, B5 `3/3`.
- **Scope limits / not claimed:**
  - Covers Buckets 1–5 only; Buckets 6–28 are out of scope for `p6_w11` (auto-rejected families flagged only when tied to Buckets 2 or 3).
  - Not a proof-level completeness guarantee against arbitrary adversarial obfuscation without behavioral/numeric values.
  - Not a `\Theta(C_7)` bound candidate (`is_candidate: false`).
