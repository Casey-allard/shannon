# qd-p4-w08 — Round 2: independent V_Q model sign audit and scaled conic solve attempt

**Agent:** `qd-p4-w08` · **Task:** task-44 (Round-2 reallocation) · **Scope:** independent high-precision / scaled conic solve attempt for the V_Q-strengthened SDP (CLARABEL settings, equilibration/scaling, alternative formulation if needed); report convergence/residuals/PSD eigs and whether a certified value or diagnostic is obtained.

**DIRECT VERDICT: no certified value and no converged diagnostic was obtained from this seat.** CLARABEL completed setup + chordal decomposition of the sign-corrected 4208-variable model but did not finish even iteration 0 within 150 s wall (externally killed). No `p` value, no residuals, no PSD eigenvalues of a corrected-sign solution exist from this seat. Separately, an important **sign error in the pre-fix exported V_Q model was independently found and verified**; Pod 1 re-exported the corrected-sign model at 11:23 UTC and our check confirms the fix.

## 1. Sign audit finding (verified numerically; fixed by Pod 1)

The pre-fix `runs/round2/pod1_quantum_upper_vq/model/VQ_full_Apsd_rowmajor.npz` had, for the 10 new V_Q blocks (rows 19496:33048), `A_VQ = +R_k = +svec(K_V(x))` (max diff 0 vs Round-1 `vq_blocks.npz R0`; diff from `-R0` = 1400.82). The 22 old blocks use the conic convention `A=-R` (`b-Ax = +R x`). In conic form `A x + s = b`, `s∈PSD`, the V_Q rows therefore implied `s = -R x = -K_V(x) ⪰ 0`, i.e. the **reversed cone** `K_V(x) ⪯ 0`.

Numeric certificate of the discrepancy, evaluated at the Round-1 old (no-V_Q) SCS candidate `x` (reduced 4378 → full via `reduction_map`):
- old 22 blocks: `b - A_export x` min eigenvalue ≈ `-5.3e-5` (consistent with PSD, feasible);
- VQ blocks (exported sign): `b - A_export x = -R x` min eigenvalue **-2.67374339009893** (it is `-max eig(R x)`);
- the intended `K_V(x) = R x` has min eigenvalue **-0.042622297525739775** (matches Round-1 `vq_build3.log` -0.042622297525739636 and the direct 1080×1080 matrix).

This explains why the Round-1 `scs_vq_probe.py` (which also stacked `+R` with `b=0`) reported p dropping to 0.00017: it was solving the reversed cone, not the valid strengthening. Round-1 SCS numbers are diagnostics of the wrong-sign cone and must not be read as evidence that the valid V_Q model excludes m=11.

**Pod 1 re-export (11:23 UTC) verified:** with the current model, VQ block 0 equals `-R0` to max diff **0.0** (`outputs/audit_sign_after_refix.log`); SHA-256 prefixes `full_rowmajor 51caee1a03049087`, `full_colmajor cd68fa434fcf1784`, `red_colmajor 5fcc30dcbfdb02d1`, matching the lead's message. Our corrected-sign solve script (negating VQ rows on the pre-fix export) is algebraically equivalent to the re-exported corrected model.

Evidence: `outputs/sign_audit.json`, `outputs/vq_model_meta.json`, `outputs/build_vq_model.log`, `outputs/audit_sign_after_refix.log`.

## 2. Corrected-sign CLARABEL attempt

Command (pinned Python, CPU only):
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/solve_clarabel.py \
 --sign correct --prescale none --equil 1 --time-limit 30 --max-iter 5 --tag probe_correct_30s
```
Model: reduced 4208 variables (`VQ_red4208_*`), 44 nonneg rows + 32 PSDTriangle cones (dims `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]`), `A = [Aineq44; Apsd]` column-major with VQ rows negated, `b=[bineq; bpsd]`, `q=q_red=-e_0`, objective = maximize p (`49p≤1` inequality).

Observed from the captured log `outputs/clarabel_probe_correct_30s.log`:
- Clarabel version 0.11.1, linear algebra direct/faer, precision 64-bit, 8 threads; settings: equilibrate **on** (min_scale 1e-4, max_scale 1e4, max_iter 10), chordal decomposition **on**, presolve on, tol_feas/gap 1e-8, max_iter 5, time_limit 30 s.
- Chordal decomposition: PSD cones initial 32, decomposable 27 → after decomposition 105 → after merges **88**; Clarabel reported variables **9381**, constraints **34489**, `nnz(A)=6,821,868`, cones: Nonnegative 1 (44), PSDTriangle 88.
- It printed the iteration table header but **no iteration row** before the external 150 s `timeout` killed the process (`EXIT=124`). Setup + chordal decomposition alone consumed the budget; zero IPM iterations completed. Consequently: status not returned, p/objective/duals/residuals/PSD eigenvalues unavailable.

What this does and does not establish:
- **Does establish:** raw, unscaled CLARABEL on the corrected-sign 4208-variable V_Q model is not practically convergent on this machine within a 150 s attempt; no certificate.
- **Does not establish:** anything about feasibility/infeasibility of the corrected V_Q model, nor any bound on p. No conclusion about m=11.

## 3. What was attempted / not reached

- Built an independent reduced model (`scripts/build_vq_model.py`, `outputs/vq_model.npz`): T from Round-1 `reduction_map` (4378 vars) with A_aug multiplied; found `A_aug@T` is not zero (max 8) because that T eliminated only the raw export equalities, so this path was superseded by Pod 1's 4208-var T (which eliminates all 793 equalities exactly). Also computed an independent exact-rational nullspace of the 746-row `A_aug_rows` (746 pivots, 4211 free vars, `outputs/Aaug_nullspace_S.npz`, nnz 16,962, `A_aug S = 0` exactly) as a fallback; not used for the timed solve.
- `scripts/solve_clarabel.py` supports `--prescale {none,blockcol,ruiz2}`, `--equil`, `--equil-max-iter/-scale`, `--chordal`, `--presolve`, `--sign {correct,exported}`, `--tol`, `--time-limit`, `--max-iter`. Only the single corrected-sign default-equilibration probe above was executed before the finalize order; prescaled / Ruiz / no-chordal / dualized / block-subset alternatives were **not** run. No warm start from SCS was possible in the Clarabel Python API used.
- No SCS rerun on the corrected sign was performed in this seat (out of scope/time); no rational Farkas attempt.

## 4. Files / evidence

| file | content |
|---|---|
| `scripts/build_vq_model.py` | rebuilds reduced model, sign check at old SCS x, writes `outputs/vq_model.npz` |
| `scripts/solve_clarabel.py` | corrected/exported sign, prescaling, equilibration, chordal settings; writes JSON per run |
| `scripts/audit_sign.py` | post-fix export check (block0 vs ±R0) and SHA-256 prefixes |
| `outputs/sign_audit.json` | consolidated sign-audit + solve-status record |
| `outputs/vq_model_meta.json`, `outputs/build_vq_model.log` | pre-fix sign check numbers |
| `outputs/audit_sign_after_refix.log` | post-fix verification (minus_diff 0.0) |
| `outputs/clarabel_probe_correct_30s.log` | captured Clarabel probe (setup + chordal decomposition only, killed EXIT=124) |
| `outputs/Aaug_nullspace_S.npz` | independent exact nullspace of the 746-row A_aug (4211 vars) |
| `outputs/vq_model.npz` | our pre-fix-export corrected-sign reconstruction (4378-var T; superseded by 4208-var T) |

## 5. Honest limitations

- No certified value: no rational dual/Farkas certificate, no converged CLARABEL solution, no corrected-sign p estimate.
- The only CLARABEL run was a single unscaled default-equilibration probe killed after 150 s with zero iterations; the 30 s Clarabel time limit did not trigger because the solver had not completed setup/iteration 0.
- The sign finding applies to the pre-fix export/round-1 SCS probe; the corrected model is now available and was verified by us at the block level only (block0 comparison + hashes), not re-solved.
- Any statement about m=11 remains open: the valid V_Q strengthening is still unassessed numerically in this seat.
