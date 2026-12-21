# qd-p4-w10 — Round 2: rational-dual / interval-certificate extraction attempt (V_Q-strengthened model)

**Agent:** `qd-p4-w10` · **Pod:** Pod 4 `pod4_vq_certification` · **Round 2, task-44**
**Assignment:** rational-dual / interval-certificate extraction attempt from any near-dual or candidate of the V_Q-strengthened model: exact rationalization of dual blocks/coefficients, interval arithmetic margins, test against `checks/verify_rational_farkas.py` schema; report honestly if no valid rational dual exists yet.
**Write scope:** only this directory.

## Bottom line (honest)

**No valid rational dual / interval Farkas certificate exists yet for the corrected-sign
V_Q-strengthened model.** The only near-dual available from Round 2
(`qd-p4-w07/outputs/dual_candidate_legacy_wrong_sign.npz`, stationarity
`9.786e-11`, cone-feasible to `~2.6e-16`, `b^T y = 8.49100e-5 < 1`) was built
for the **superseded pre-fix Pod1 export that stacked the 10 V_Q blocks as `+R`
instead of `-R`**, i.e. it enforced the wrong inequality `K_V(x) ⪯ 0`. On the
corrected-sign model the same candidate has stationarity residual **877.286**
and its alternating-projection repair stalls at `~413.5`; it is **not** a
certificate for the valid V_Q model and is not presented as one.

The corrected-sign full-model SCS run (w07 `scs_corrected.log`, 196 iters,
inaccurate, time limit) gives `p ≈ 0.020403`, dual bound `b^T y ≈ 0.020666`,
dual stationarity residual `0.0673` — still numerically near `1/49`, with no
converged exclusion dual. The exact rational coefficient export
`VQ_exact_rational_*` promised in `VQ_MODEL_INTERFACE.md` §6 was **not present
at finalization**, so exact rational certification of the algebraic model could
not be attempted even if a corrected dual existed.

## 1. Corrected-sign model verification (hash + sign)

`scripts/final_rationalization_audit.py` re-hashes the current
`runs/round2/pod1_quantum_upper_vq/model/` files against `VQ_MODEL_SHA256.json`:
**all checked hashes match** (18 files; `hash_checks` in
`outputs/final_rationalization_audit.json`).

Sign check against `VQ_blocks_rowmajor.npz` (`Rstack` = concatenated `R0..R9`):

* `max |Apsd[19496:33048] + Rstack| = 0.0` (corrected export is `-R`),
* `max |Apsd[19496:33048] - Rstack| = 1400.8226` (not `+R`).

Thus the current export uses conic slack `b - A x = svec(K_V(x)) ⪰ 0`, the
correct direction. Pre-fix hashes/artifacts are superseded; the earlier
Round-1 `scs_vq_probe.py` result (`p≈1.70e-4`) also solved the invalid
`+R` model and is withdrawn by Pod 1.

## 2. Near-dual audit (legacy candidate on both models)

| quantity | pre-fix `+R` model (invalid) | corrected `-R` model |
|---|---:|---:|
| `max |A^T y + q|_∞` | `9.786e-11` | **`877.286`** |
| `y_ineq` min | `0.0` | `0.0` |
| min PSD-block eigenvalue (Hermitian projection) | `-2.59e-16` | `-2.59e-16` |
| `b^T y` | `8.491002575e-5` | `8.491002575e-5` |

The candidate is a genuine near-dual of the **wrong-sign** model only. Its
block PSD margins are boundary values (many blocks have min eig `~1e-16..1e-22`)
and its `b^T y = 8.49e-5 < 1`. A corrected-sign repair started from this
candidate gives stationarity `877.286` and stalls around `~413.5` in w07's
alternating-projection probe; the saved `dual_candidate_y.npz` from w07 was
updated to that stalled candidate and remains invalid for certification.

## 3. Rationalization attempt (methodological only, superseded model)

Rounding the legacy near-dual `y` to dyadic rationals `round(2^B y)/2^B`:

| bits B | float stationarity residual (pre-fix model) | min PSD block eig (float) | blocks < -1e-15 | exact `b^T y` (dyadic) |
|---:|---:|---:|---:|---:|
| 20 | `1.498e-3` | `-1.41e-6` | 15 | `89/1048576 = 8.4877e-5` |
| 40 | `8.195e-10` | `-1.69e-21` | 0 (float) | `93359561/1099511627776 = 8.49100261e-5` |
| 60 | `9.786e-11` | `-2.59e-16` | 0 (float) | `24473648661751/288230376151711744 = 8.49100258e-5` |

* At 40–60 bits the rounded blocks are PSD only to floating tolerance at
  boundary blocks (e.g. `old:M2_triv`, singular kernels); **exact rational PSD
  and exact zero stationarity were not achieved** (the residual is still
  floating `~1e-10`; exact rational coefficients are absent). At 20 bits 15
  blocks are visibly indefinite.
* Even if exact repair had succeeded, this would certify only the superseded
  `+R` model and is **not** a valid V_Q certificate. We therefore stopped
  rationalization of the legacy candidate at this diagnostic stage and did
  not emit an `exclusion_certificate`.

## 4. `verify_rational_farkas.py` schema test

* Ran a schema roundtrip fixture built with the verifier's own module:
  `outputs/schema_roundtrip_diagnostic_manifest.json` is a `rational_farkas`
  diagnostic manifest containing one 50×50 rational PSD block (same dimension
  as `old:M2_triv`), sparse `{"sparse":[[i,i,"1"]]}` coefficients, and a
  `feasibility_primal` certificate `X = I_50` for the single equation
  `Tr(X)=50`.
* `outputs/schema_roundtrip_verify.json`: **`ok: true`, 16/16 checks pass**,
  `accepted: false` (claim_type is intentionally `diagnostic`; this is a
  format/parser test, **not** a V_Q or C7 certificate).
* A full-model manifest is not serialized here: (i) no corrected-sign rational
  dual exists; (ii) exact rational model export `VQ_exact_rational_*` is not
  yet available (exported arrays are float64/float32 images of algebraic
  coefficients with `√2`, `√10`); (iii) the verifier requires dense
  length-`L` free-variable coefficient vectors, which is impractical at
  `L≈33,000–34,000` in JSON. No hash-bound manifest is claimed for the actual
  V_Q system.

## 5. Corrected-model numerical status (context, not a certificate)

* w07 corrected-sign SCS (`scs_corrected.log`, read-only): 196 iters,
  `solved (inaccurate, time limit)`, `p = 0.0204030`, `b^T y = 0.0206657`,
  primal residual `1.10e-3`, dual residual `6.73e-2`.
* w06 corrected-sign CLARABEL on the partial model with only the first VQ
  block (`VQ:A1_triv`) reports `x0 ≈ 0.0204077 ≈ 1/49` (`AlmostSolved`,
  min PSD slack `+2.59e-6`) — this is a **subset model** (1 of 10 VQ blocks),
  not the full V_Q-strengthened system.
* No converged full-model exclusion dual or accepted manifest exists in the
  available Round-2 artifacts at this seat's finalization.

## 6. Files

* `scripts/final_rationalization_audit.py` — hash/sign verification, legacy
  candidate audit on both sign models, dyadic rationalization margins, schema
  fixture generation + verifier run, final JSON.
* `scripts/inspect_round1_vq_dual.py` — earlier inspection of the Round-1 SCS
  V_Q candidate (captured before sign correction; its output
  `outputs/round1_scs_vq_dual_inspection.json` is **superseded** by the final
  audit and refers to the pre-fix export).
* `outputs/final_rationalization_audit.json` — authoritative final evidence.
* `outputs/rationalization_attempt.json` is embedded in the final audit as
  `rationalization_attempt_pre_fix_only` (same numbers).
* `outputs/schema_roundtrip_diagnostic_manifest.json`,
  `outputs/schema_roundtrip_verify.json` — schema-only fixture and verifier
  report (`ok=true`, `accepted=false`, 16 checks).
* `submission.json` — machine-readable status and evidence list.

## 7. Limitations / honest gaps

* No valid rational dual, no interval-certified exclusion, no accepted
  `rational_farkas` manifest, and no corridor/quantum-bound claim.
* The legacy near-dual is invalid for the corrected V_Q model; quoting its
  `b^T y<1` as an exclusion would be a sign-bug error and is explicitly
  rejected here.
* Exact rationalization of the true algebraic model requires Pod 1's
  `VQ_exact_rational_*` export and a corrected-sign near-dual; neither was
  present at finalization.
* Exact PSD of the rounded boundary blocks was not established (only float
  eigenvalue margins). No exact quadratic-form non-PSD witness is emitted in
  the fast finalize output; 20-bit rounding shows clearly indefinite blocks.
