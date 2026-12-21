# qd-p4-w06 — Round-2 independent CLARABEL attempt on Pod1's V_Q-strengthened m=11 SDP

**Agent:** `qd-p4-w06` · **Pod:** `pod4_vq_certification` · **Task:** task-44
**Date:** 2026-12-21
**Assignment:** independent direct m=11 feasibility / primal CLARABEL attempt
on Pod1's V_Q-strengthened degree-4 clique-localizer SDP system, using
COLUMN-major svec for the PSD cones; report solver status, objective,
residuals, PSD min-eigs, time; do not overclaim. If the full system is too
big, solve the smallest exact subsystem and state what is missing.

## 0. Bottom line (honest status)

**No certificate, no bound, no exclusion claimed.** After the sign erratum
was corrected and the float32 underflow noise was removed at threshold
`1e-12`:

- The **full** 32-block, 4,957-variable system in the direct homogeneous
  m=11 feasibility form (`z=(x,tau)`, 4,958 variables, 750 zero rows,
  44 nonnegative rows, 33,048 PSD rows) was assembled and handed to
  CLARABEL 0.11.1 (faer, 8 threads, COLUMN-major PSD rows). CLARABEL's
  chordal decomposition expanded 32 blocks to 88 PSD cones
  (10,131 variables, 35,239 constraints, 791,217 nnz after decomposition) and
  **produced no iteration row and no status/objective/residuals** before the
  run was stopped at ~4.6 min by the lead's stop-new-runs order. Honest status:
  `NoIterationReachedBeforeManualStop` — not evidence of feasibility or
  infeasibility.
- The **smallest exact solved subsystem** is the single PSD block
  `VQ:A1_triv` (84x84, 3,570 svec rows) together with all 749 equality rows,
  all 44 inequality rows, and the max-p objective. With the corrected sign
  and `1e-12` noise cleanup CLARABEL reached **AlmostSolved** in **6
  iterations / 27.86 s** (total 27.95 s incl. 1.2 s setup):
  `p = x[0] = 0.020407717656`, `obj_val = -0.020407717656`,
  `dual obj = -0.020408323531` (i.e. at the 49p<=1 cap `1/49=0.0204081633`),
  equality residual `6.91e-10`, inequality violation `0`, nonneg slack min
  `5.17e-8`, PSD slack min eig `+2.588e-6` (from `sol.s`) / `-2.692e-7`
  (from `b - A x`, near-solved tolerance).
  **This subsystem omits 31 of 32 PSD blocks (29,478 of 33,048 svec rows: all
  12 old blocks, 10 K blocks, and 9 VQ blocks)**, so its feasibility at the
  `1/49` cap says nothing decisive about the full VQ-strengthened model.
- **No CLARABEL primal/dual certificate for `alpha*(C7⊠2)<=10` was obtained.**

## 1. Corrected-sign model (critical) and independent validation

Pod1's first export (~11:11 ET) stacked the 13,552 VQ rows as `+R` while the
conic convention is `A x + s = b, s in K`, so solving it enforced
`-K_V(x) >= 0` (i.e. `K_V(x) <= 0`) instead of the valid `K_V(x) >= 0`. The
erratum is recorded in `VQ_MODEL_INTERFACE.md` ("ERRATUM (Round 2,
2026-12-21)") and the prior SCS value `p≈1.70e-4` was withdrawn. Pod1
re-exported the corrected model at **2026-12-21T16:23:35Z** (manifest
`VQ_MODEL_SHA256.json`):

| file | sha256 prefix |
|---|---|
| `VQ_full_Apsd_rowmajor.npz` | `51caee1a03049087` |
| `VQ_full_Apsd_colmajor.npz` | `cd68fa434fcf1784` |
| `VQ_red4208_Apsd_rowmajor.npz` | `3d1a3a2d6ae8e74f` |
| `VQ_red4208_Apsd_colmajor.npz` | `5fcc30dcbfdb02d1` |

`verify_model_conventions.py` (outputs in `outputs/model_convention_verification.json`,
log `outputs_model_convention_verification.log`) independently confirms:
all 18 manifest hashes match; `A_col == A_row[perm]`; and the corrected VQ
tail (rows `19496:33048`) equals `-R_round1` with **max abs diff 0.0**
(round-1 `vq_blocks.npz` `R` rows), i.e. slack `b - A x = +svec(K_V(x))`.
At the round-1 SCS VQ candidate the corrected slack's global min eig is
`-1.2768e-5` (old `M2_triv` block); the VQ `A1_triv` slack min eig is
`-5.773e-6`, consistent with `K_V` not being PSD at that candidate.

**Numerical hygiene finding (important for Pod1's next export).** The VQ
blocks were still written from float32 arithmetic and contain **2,695,369
entries with `|a| < 1e-12`** out of 3,194,867 VQ nonzeros (many ~1e-32
underflow values; VQ min |a| = 1.4e-45, max = 700.41). Old+K blocks have
268,671 nnz with min |a| = 1.41e-13. CLARABEL on the uncleaned system fails
immediately (`NumericalError` at iteration 1) due to this dynamic range;
our runs therefore drop `|a| < 1e-12` before assembly (PSD nnz
3,463,538 -> 767,753; assembled full A nnz 780,871) and record this as a
numerical cleanup, not an exact identity. Pod1 should clean the underflow
entries and/or rebuild in the exact rational basis before a rational Farkas
certificate attempt.

## 2. What was assembled / attempted

`clarabel_vq_attempt.py` is self-contained and reads the corrected model
read-only. Modes: `feas` (direct homogeneous `C_VQ ∩ {p=1}`, variables
`z=(x,tau)`, `q=0`) and `maxp` (primal max-p, `q=-e_p`); optional
`--blocks` selects a subset of PSD blocks as an exact relaxation subsystem;
`--reduced` uses the 4,208-variable exact equality-eliminated matrix.

**Full attempt (corrected export, cleaned at 1e-12, `feas` mode).**
Assembled `A` = 33,842 x 4,958, nnz 780,871; cones: zero 750 (749
`Aeq749 x=0` + normalization `p=x[0]=1`), nonnegative 44
(`[Aineq44, -bineq]`, b=0), PSD 32 blocks (33,048 rows, column-major).
CLARABEL chordal decomposition: 32 initial -> 27 decomposable -> 101 after
decomposition -> 88 after merges; problem 10,131 variables, 35,239
constraints, 791,217 nnz. **No iteration completed before manual stop at
~278 s** (log `outputs_feas_full_corrected_clean.log`; record
`outputs/feas_full_corrected_clean_attempt.json`). `time_limit=300 s`,
`max_iter=200`, `tol_* = 1e-8`. No objective, no residuals, no PSD min-eigs,
no certificate.

**Smallest exact solved subsystem (`maxp`, corrected sign, `--blocks 22`,
`VQ:A1_triv` only, cleaned at 1e-12).** A = 4,363 x 4,957, nnz 132,565;
zero 749, nonneg 44, one PSD cone of size 84. CLARABEL: **AlmostSolved**,
6 iterations, solve 27.86 s (setup 1.2 s, total 27.95 s), `p=0.020407717656`
vs `1/49=0.0204081633`; equality residual 6.91e-10; inequality violation 0;
nonneg slack min 5.17e-8; PSD min eig +2.588e-6 from `sol.s` and
-2.692e-7 from `b-Ax` (slack consistency 2.86e-6), reflecting the
almost-solved tolerance. Evidence: `outputs/maxp_block22_VQ_A1triv_signfix_clean.json`
and `..._solution.npz`, log `outputs_maxp_block22_signfix_clean.log`. This
run used the pre-re-export file with an explicit negation of the VQ rows;
because the corrected re-export stores exactly `-R` (maxdiff 0.0 vs round-1
`R`), the mathematical VQ rows are identical to the corrected export, up to
the same noise threshold. **Missing: 31 PSD blocks / 29,478 svec rows**
(the 12 old blocks, 10 K blocks, 9 VQ blocks); the subsystem is only a
relaxation and says nothing decisive about the full model.

Small development calibrations of the column-major assembly on an old block
(`old:M2_triv` only, unaffected by the VQ sign): max-p solved to
`p=1/49` in 13 iterations, and direct feasibility gave `p=1, tau≈52.16` —
validating the cone ordering/permutation and normalization row.

## 3. Verdict / what is missing

- **No certificate or bound**: full corrected-sign CLARABEL attempt did not
  reach iteration 0 within the wall window (chordal setup dominated), and the
  solved one-block subsystem is feasible at the `1/49` cap (not an exclusion).
- **Missing for a full solve**: a completed CLARABEL factorization/iteration
  on the 88-cone chordal system (or a sparse/warm-started/dual approach),
  plus exactly the 31 omitted PSD blocks for any subsystem claim. Pod1's
  rational/integer-basis VQ export is also still pending per the interface,
  which is needed for an exact Farkas certificate.
- The sign erratum means earlier SCS `p≈1.70e-4` and any conclusion drawn
  from the pre-fix export are **withdrawn**; no valid-sign high-precision
  result exists yet at the time of writing.

## 4. Files

| file | contents |
|---|---|
| `clarabel_vq_attempt.py` | independent column-major assembly + CLARABEL driver (`feas`/`maxp`, block subsets, sign/cleanup flags) |
| `verify_model_conventions.py` | hash, column-major permutation, sign (`VQ tail=-R`), hygiene, SCS-candidate eigen check |
| `outputs_feas_full_corrected_clean.log` | full corrected-sign feasibility attempt log (stopped in setup; no iterations) |
| `outputs/feas_full_corrected_clean_attempt.json` | structured record of the full attempt |
| `outputs/maxp_block22_VQ_A1triv_signfix_clean.json` + `_solution.npz` | solved single-block exact subsystem (AlmostSolved, p=0.0204077) |
| `outputs_maxp_block22_signfix_clean.log` | log of that subsystem |
| `outputs/model_convention_verification.json` | corrected export hash/sign/hygiene validation |
| `outputs_model_convention_verification.log` | its stdout |
| `outputs/maxp_block22_VQ_A1triv.json`, `outputs_maxp_block22.log` | pre-fix diagnostic (NumericalError at iter 1 uncleaned; retained only to document conditioning) |
| `submission.json` | structured summary |

No new runs were launched after the lead's stop order; no protected paths were
modified; CUDA_VISIBLE_DEVICES="", pinned Python `-B -W error`, no
`__pycache__`, no installs, no git.
