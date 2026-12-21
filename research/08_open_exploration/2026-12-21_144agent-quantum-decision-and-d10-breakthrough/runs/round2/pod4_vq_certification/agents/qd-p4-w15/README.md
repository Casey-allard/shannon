# qd-p4-w15 — Round 2: rational/interval Farkas manifest for the V_Q-strengthened model

**Status: honest negative / blocked-certificate record. No accepted Farkas/exclusion certificate exists.**
No valid candidate dual or infeasibility system was produced for the *corrected-sign* V_Q model; the
only numeric dual leads either belong to the pre-fix wrong-sign export (invalid `K_V<=0` model) or are
non-Farkas (positive dual bound, non-zero stationarity). The one manifest accepted by the shared
verifier is a thin exact slice of the model's own row `49 p + s = 1` (a feasibility certificate for that
row only) — it is **NOT** a V_Q exclusion certificate and is labelled as such.

## 1. Model binding (corrected-sign export)

- Model dir: `runs/round2/pod1_quantum_upper_vq/model/`, re-exported 2026-12-21T16:23:35Z.
- `VQ_MODEL_SHA256.json` sha256 = `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`;
  interface sha256 = `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`.
- All 21 model-file hashes re-verified here (`outputs/candidate_diagnostics.json` → `model_hashes`):
  **0 mismatches**. Sign convention: PSD rows `A = -R` with `R x = svec(B(x))`; VQ rows (rows
  19,496:33,048 of the row-major PSD matrix) are now `-R`, so slack `b - A x = +svec(K_V(x)) >= 0`.
- **Erratum recorded:** the initial 11:11Z export had the 13,552 VQ rows as `+R`, which enforced the
  invalid direction `K_V(x) <= 0`. Every manifest built on that export would certify the wrong
  (invalid) model and is quarantined; the earlier p~1.7e-4 "VQ infeasibility" diagnostic is withdrawn.

## 2. Candidate dual diagnostics (float64, corrected model)

Layout: `y = (y_eq[749] free, y_ineq[44]>=0, y_psd[33048] -> Y_k per 32 PSD blocks)`; for an upper
bound `p <= b·y` one needs `y in K*` (z>=0, Y_k>=0) and `A^T y = e0` (A includes corrected Aeq749,
Aineq44, Apsd32). For a homogeneous Farkas infeasibility witness one needs `A^T y = 0`, `y in K*`,
`b·y < 0`.

| candidate | stationarity `||A^T y - e0||_inf` | y_ineq min | PSD min eig | `b·y` | Farkas? |
|---|---:|---:|---:|---:|---|
| w07 legacy wrong-sign vector evaluated on **wrong-sign** matrix | 9.786e-11 | 0.0 | -2.59e-16 (float0) | **+8.491e-5** | no (`b·y>0`; only weak-duality bound) |
| same vector on **corrected** matrix | **877.286** | 0.0 | -2.59e-16 | +8.491e-5 | no (stationarity fails) |
| w07 corrected-model SCS dual (196 it) | **0.06731** | -8.17e-22 | -4.06e-15 | **+0.0206657** | no (positive, non-stationary) |
| diagonal LP dual `y_ineq[1]=1/49` | 1.11e-16 | 0.0 | 0.0 | **+0.02040816** =1/49 | no (trivial classical cap, exact rational bound `p<=1/49`) |

- The legacy candidate passes stationarity only on the invalid `+R` matrix and has `b·y>0`, so it is
  not a Farkas exclusion even there; on the corrected model it is grossly non-stationary (877.3).
- The corrected-model SCS dual is cone-feasible to float precision but stationarity `0.067` and
  `b·y = +0.02067 > 0`: a weak-duality upper bound near the cap `1/49`, not an exclusion.
- The w14 diagonal LP dual gives the exact rational bound `p <= 1/49` (support only on inequality
  row 1, `Aineq[1,0]=49`, `b_ineq[1]=1`). This matches the corrected-model SCS primal `p=0.0204030
  ~ 1/49` and therefore confirms there is **no numerical signal of m=11 infeasibility** after the sign
  fix: `max p = 1/49` in the corrected V_Q relaxation.

Exact rational check of the rationalized legacy candidate (`exact_stationarity` with all matrix rows
and y rounded to denominator `2^bits`, bits=8/10/12): residual max abs `~850`, nonzero for 242/277/337
variables → **exact stationarity fails** at every tested precision (`outputs/candidate_diagnostics.json`).
No exact rational PSD/stationarity witness survives rationalization.

## 3. What was built / validated with the shared verifier

Shared tool: `checks/verify_rational_farkas.py` v1.0.1.

1. `--selftest`: **passed** (exit 0; `outputs/verifier_selftest_stdout.txt`).
2. **Accepted feasibility manifest bound to an actual corrected-model row**
   `outputs/manifest_row1_49p_feasibility.json` (sha256 path in outputs): system
   `49 p + s = 1`, `s` a 1×1 PSD block (from corrected `VQ_full_Aineq44.npz` row 1: single nonzero
   `49.0` at `p`, `b=1`). Certificate `feasibility_primal` with `s=0`, `p=1/49`.
   Verifier report: **`ok=true`, `accepted=true`** (16/16 checks pass; `outputs/verifier_row1_manifest_report.json`).
   **This certifies only feasibility of the scalar normalisation row 49p<=1, NOT any V_Q/exclusion
   statement and not the full model.**
3. **Full V_Q Farkas manifest not emitted as a certificate.** A verifier-format
   dual-feasibility system builder is provided (`scripts/round2_w15_tools.py::build_dual_feas_system`):
   32 PSD multiplier blocks (same dims as model, sum of svec rows 33,048) + 44 1×1 inequality blocks
   + 749 free equality multipliers; `L = n+1 = 4958` equations for n=4957 variables; rationalized to
   `2^-bits`. It was not emitted/verified at full size because the shared verifier dense-parses every
   `constraint_coeffs[k]` matrix: cost `L * sum_b n_b^2` ~ `4.96e3 * 7.7e4 ~ 3.8e8` Fraction cells.
   Empirical control: the shared verifier did not finish the earlier 11 MB, 22-block, L=4379
   diagnostic manifest within a 600 s timeout (exit 124; `timeout` killed it). Therefore no full-scale
   verifier `accepted` verdict can be claimed here.

## 4. Honest verdict / gaps

- **No Farkas / infeasibility certificate for the corrected V_Q model exists in the analyzed
  candidates; there is positive numerical evidence the model is feasible near `p=1/49`** (SCS primal
  `p=0.0204030`, exact LP bound `p<=1/49`), so an exclusion certificate likely cannot exist.
- **No valid rational Farkas manifest with `accepted=true` for the model.**
  The only accepted manifest is the scalar row-1 feasibility slice (explicitly labelled).
- **Interval route is also dead for the candidates:** the legacy wrong-sign candidate's stationarity
  residual on the corrected model is 877 (huge), and the corrected-model SCS dual has residual 0.067
  and positive `b·y`; no interval bound can repair an invalid direction.
- Any full-scale exact rational dual would additionally need Pod1's `VQ_exact_rational_*` model
  (interface §6, not present at the time of this run) because the exported coefficient arrays are
  float64 images of algebraic numbers with sqrt2/sqrt10 factors; a `2^-bits` rationalization is only
  an approximation, not the exact C7⊠2 model.
- Round-2 alpha*(C7⊠2) corridor unchanged; no new claim.

## 5. Files

- `scripts/round2_w15_tools.py` — model hash audit, float dual diagnostics, exact rational
  stationarity/PSD checks, verifier-format dual-feasibility system builder, canonical hashes.
- `outputs/candidate_diagnostics.json` — model hashes (0 mismatches), candidate diagnostics table,
  exact stationarity residuals at bits 8/10/12.
- `outputs/manifest_row1_49p_feasibility.json` + `outputs/verifier_row1_manifest_report.json` —
  accepted scalar-row feasibility manifest (NOT a V_Q certificate) and verifier receipt.
- `outputs/verifier_selftest_stdout.txt` — shared verifier selftest pass.
- `submission.json` — structured round-2 record.
