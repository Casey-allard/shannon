# qd-p4-w12 — Semantics / validity audit of the V_Q Gram localizer (Round 2, task-44)

**Agent:** `qd-pod4/qd-p4-w12`
**Write scope:** `runs/round2/pod4_vq_certification/agents/qd-p4-w12/` only.
**Status:** `complete (audit)` — one **critical pre-fix invalidity** found (sign of the VQ PSD rows), reported immediately, independently confirmed by lead/w08 and fixed by Pod 1 at 16:23:35Z. The intended `K_V` constraint is mathematically valid. Corrected-sign SCS diagnostic does **not** show the reported 120x drop.

---

## 1. Bottom line

1. **The intended V_Q Gram localizer is valid.** For `H >= 0`, `A_i^u >= 0`,
   `sum_u A_i^u = H`, and `B_i(Q0) = sum_{u in Q0} A_i^u`, `V_Q = sum_i B_i(Q0)`:
   the block `K_V = [[L_{H^2}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q^2}]]` is the Gram matrix of
   `{H w} U {V_Q w}`, `w in W = span{1} U {A_{j,x}}`, under `<X,Y> = tau(X^dag Y)`; it is PSD
   for **every** genuine protocol. It needs only `H`, `V_Q` self-adjoint/tracial; it does
   **not** need `V_Q <= H` (false for non-uniform H), `H = I/d`, projectivity or commutativity.
   `L_{(H-V_Q)^2}` is a congruence compression of `K_V`; `L_{R_Q}` (`R_Q = H - V_Q`) is **not**
   valid because `R_Q` is not PSD. `V_Q^2 = sum_i B_i(Q0)^2` (cross-message clique products
   vanish). `K_V` is not implied by the ten `K_i` blocks (sum_i K_i gives `m L_{H^2}` top-left;
   at the old SCS candidate `K_0` is PSD but `K_V` has min eig -0.042622).
2. **CRITICAL pre-fix export bug (first export, before 16:23:35Z).** All 10 V_Q PSD blocks
   (13,552 rows) were stored as `A_vq = +R`, where `R x = +svec(K_V(x))`, whereas the
   convention of the old 22 blocks is `A = -R` for `A x + s = b, s in K`. With `b=0` this
   enforced the **invalid** constraint `s = -R x = -svec(K_V(x)) >= 0`, i.e.
   **`K_V(x) <= 0`**. Every genuine protocol has `K_V(x) >= 0` with `tau(H^2) > 0`, so its
   `-K_V` has a negative eigenvalue: the pre-fix model excluded every genuine protocol and any
   bound from it would be unsound. Round-1 `scs_vq_probe.py` had the same sign error, so its
   `p = 1.697e-4` was NOT evidence for the valid strengthened model. Evidence:
   `out/audit_export_sign.json` (pre-fix VQ rows equal `+R` with Frobenius diff 0.0; difference
   to `-R` is 49,149.6; `A1_triv` `K_V` at old SCS candidate: min eig -0.042622, max +2.673743,
   trace +15.4766; exported slack `-K_V` min eig -2.673743).
3. **Fix (exact, minimal) applied by Pod 1 at 16:23:35Z.** Negate the 13,552 VQ rows. Verified
   in `out/model_sign_snapshots.json`: current VQ rows equal `-Rstack` exactly (Frobenius diff
   0.0 to `-R`, 49,149.6 to `+R`); reduced rows equal `-Rstack @ T`; hashes match the new
   manifest `ab7f1a54...`. Old 19,496 rows, `b_psd`, `b_ineq`, `q`, `Aeq749`, `Aineq44`, `T`
   are unchanged (`out/model_integrity.json`: all diffs 0; `E793 @ T` = 0; `T` entries are
   multiples of 1/8; `E749` rows all found in `E793`). Recipe: `SIGN_FIX_RECIPE.md`.
4. **Corrected-sign SCS diagnostic (`out/scs_corrected_sign.json`).** On the corrected matrix
   (identical to post-fix on-disk model), 4957 vars / 749 eq / 44 ineq / 32 PSD blocks
   (33,048 svec rows), SCS 3.4.0 `eps_abs=eps_rel=1e-5`, max 3500 iters / 150 s time limit:
   returned `status = solved (inaccurate - reached time_limit_secs)`, **401 iters, 215.8 s**:
   `p = 0.020410126` (49p = 1.000096, ~1/49), dual bound `+0.020414469`,
   eq residual 3.7e-8, ineq violation 9.6e-5, PSD slack min eig -9.67e-5 (old blocks);
   **V_Q blocks are PSD within -2.68e-10, max +2.48**. There is **no 120x drop**; the valid
   `K_V >= 0` model remains near the classical p=1/49 scale at this accuracy. Diagnostic only,
   not a certificate, not proof of feasibility/exclusion. Post-check: `out/scs_corrected_sign_post.json`.
5. **Explicit genuine-protocol tests (`out/operator_validity.json`).**
   - w06 **m=2 non-uniform-H counterexample** (d=2, Tr H=1 after scaling; protocol axioms all
     pass): `V_Q` eig 0.375, `R_Q = H - V_Q` min eig **-0.125** (so `V_Q <= H` false);
     `V_Q^2 - sum_i B_i^2` Frobenius 0.0; **`K_V` min eig -1.77e-16, max +1.324, trace 1.544**
     (PSD); `K_0` PSD; `L_{R_Q}` min eig **-0.04565** (not PSD, confirms invalid); `L_{R_Q^2}`
     compression min eig -2.8e-17 (PSD).
   - **classical m=10, d=1** independent set protocol (10 vertices listed in JSON; all axioms
     pass): `K_V` min eig -1.16e-14, max +22.0, trace 22.0 (PSD).
   - m=1 uniform POVM control also passes; all in `out/operator_validity.json`.
6. **Bracket.** `alpha*(C7 boxtimes 2) in {10,11}` is unchanged. No exact/rational Farkas
   dual or infeasibility certificate for the (corrected) V_Q-strengthened model exists in this
   audit. A correctly-signed infeasibility proof would give `alpha* <= 10`; feasibility proves
   nothing about alpha*. Our corrected-sign SCS run did not certify either direction.

---

## 2. Evidence files (all relative to this agent directory)

| file | content |
|---|---|
| `SIGN_FIX_RECIPE.md` | exact minimal sign-fix recipe, pre/post hashes, verification snippet |
| `scripts/audit_export_sign.py` → `out/audit_export_sign.json`, `.log` | **pre-fix** snapshot: VQ rows = +R, slack = -K_V, old-candidate spectra |
| `scripts/audit_postfix_model.py` → `out/model_sign_snapshots.json`, `.log` | pre/post hashes, current rows = -R, manifest match |
| `scripts/audit_model_integrity.py` → `out/model_integrity.json`, `.log` | old rows = prior w06 export exactly; T/equalities/reduction integrity |
| `scripts/audit_operator_validity.py` → `out/operator_validity.json`, `.log` | genuine protocol tests (m=2 non-uniform H, classical m=10 d=1, m=1 POVM) |
| `scripts/run_scs_corrected_sign.py` → `out/scs_corrected_sign.json`, `.log`, `out/scs_corrected_sign_x.npz` | corrected-sign SCS diagnostic (401 iters / 215.8 s, time-limited) |
| `out/scs_corrected_sign_post.json` | post-check on the re-exported on-disk model (per-block spectra, ineq/eq residuals) |

Hashes (pre-fix → post-fix):
`VQ_full_Apsd_rowmajor.npz d31132f7... → 51caee1a...`;
`VQ_full_Apsd_colmajor.npz e856cdd3... → cd68fa43...`;
`VQ_red4208_Apsd_rowmajor.npz df0cd59a... → 3d1a3a2d...`;
`VQ_red4208_Apsd_colmajor.npz ff7e1246... → 5fcc30dc...`;
manifest `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`.
Full 64-char values: `out/model_sign_snapshots.json`.

## 3. Reproduction

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w12
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/audit_postfix_model.py
$PY -B -W error scripts/audit_model_integrity.py
$PY -B -W error scripts/audit_operator_validity.py
# corrected-sign SCS rereun (~216 s, diagnostic only):
$PY -B -W error scripts/run_scs_corrected_sign.py
```
(`audit_export_sign.py` was run on the pre-fix export; rerunning it now reports the post-fix state.)

## 4. Limitations

- SCS run is time-limited/inaccurate (PSD min eig -9.67e-5, ineq violation 9.6e-5), 401 iters;
  it is a diagnostic, NOT a proof that the corrected model is feasible or infeasible.
- No genuine m=11 protocol is known, so the validity tests are explicit only at m=2 (d=2,
  non-uniform H) and m=10 (d=1 classical); the general validity statement for m=11 is the
  operator-algebra proof (Gram of `{H w, V_Q w}`), not a numerical point.
- No re-verification of the coefficient-level full-vs-reduced equivalence beyond prior
  lead/audit records; this audit verifies signs, model integrity, operator identities, and
  explicit protocols.
- `VQ_blocks_rowmajor.npz` stores coefficients in float32; fine for diagnostics, not accepted
  for exact rational certificates (Pod 1/5 rational export path is separate).
- No files outside this seat were written; no git; no `__pycache__`; no C5 calibration
  (not meaningful for this validity question).
