# qd-p5-w13 — Round 2: rational-Farkas system algebra + V_Q model-binding readiness

**Agent:** `qd-p5-w13` (Pod 5, Round 2, task-45; same roster, no new agents).
**Write scope:** only `runs/round2/pod5_lean_round2/agents/qd-p5-w13/`.
**Status:** proved (Lean) algebra core + model-binding audit readiness; **no rational dual candidate exists and no certificate is claimed.**

| Field | Value |
| :--- | :--- |
| Primary module | `qd-p5-w13.lean` (standalone, `import Init` + `import Init.Omega`) |
| Namespace | `Pod5` |
| Lean | 4.32.2 (`/opt/homebrew/bin/lean`) |
| Compile | exit 0, no warnings/errors, 161 `#print axioms` lines (128 Round-1 core + 33 Round-2 lemmas) |
| Axiom union | `{propext, Classical.choice, Quot.sound}` (subset of allowed) |
| Static scan | 0 forbidden tokens, 0 `#eval`, 0 `native_decide`, 0 `sorry`/`admit`/custom `axiom`; Init-only imports |
| Strict verifier v1.1.0 | `ok: true`, `status: verified`, `accepted: true`, 671 checks, 0 failures (`--rerun-lean`) |
| Source sha256 | `ca39d31c49903e499279e364bd4ad07e8196614f9a3eb1c4c8716d1f3f3269bb` |
| Compile log sha256 | `e878dccb372f2a2def263f3b615ae91ec7e5c382acc7ceb07564c89942d77dbc` |
| Manifest sha256 | `22c26e979d2b336672c285a18f60a00c48e5b0a2a1b7dcc7717b52181b50f328` |
| Model-binding audit | `outputs/model_binding_audit.json`: `ok: true` (model audit ok, toy hash cross-check ok) |

## 1. Round-2 Lean extension (33 new lemmas, all `#print axioms` audited)

`qd-p5-w13.lean` = the complete Round-1 exact rational matrix core (128 theorems,
unchanged proofs) plus a new `namespace Pod5` section for `rational_farkas`:

### Pairing `<C, X> = sum_{i,j} C_ij X_ij` (full Frobenius sum)

```lean
def p5Pairing {m n : Nat} (C X : p5Mat m n) : Rat :=
  p5Rsum m (fun i => p5Rsum n (fun j => C i j * X i j))

theorem p5Pairing_zero_left  {m n} (X : p5Mat m n) : p5Pairing (p5MZero m n) X = 0
theorem p5Pairing_zero_right {m n} (C : p5Mat m n) : p5Pairing C (p5MZero m n) = 0
theorem p5Pairing_add_left   {m n} (C C' X : p5Mat m n) :
    p5Pairing (p5MAdd C C') X = p5Pairing C X + p5Pairing C' X
theorem p5Pairing_add_right  {m n} (C X X' : p5Mat m n) :
    p5Pairing C (p5MAdd X X') = p5Pairing C X + p5Pairing C X'
theorem p5Pairing_smul_left  {m n} (c : Rat) (C X : p5Mat m n) :
    p5Pairing (p5MSmul c C) X = c * p5Pairing C X
theorem p5Pairing_smul_right {m n} (c : Rat) (C X : p5Mat m n) :
    p5Pairing C (p5MSmul c X) = c * p5Pairing C X
theorem p5Pairing_neg_left   {m n} (C X : p5Mat m n) :
    p5Pairing (p5MNeg C) X = - p5Pairing C X
theorem p5Pairing_comm       {m n} (C X : p5Mat m n) : p5Pairing C X = p5Pairing X C
theorem p5Pairing_eq_sumEntries {m n} (C X : p5Mat m n) :
    p5Pairing C X = p5SumEntries (fun i j => C i j * X i j)      -- rfl
theorem p5Pairing_eq_trace_mul {m n} (C X : p5Mat m n) :
    p5Pairing C X = p5Trace (p5MMul C (p5Transpose X))           -- rfl
theorem p5Pairing_transpose {m n} (C X : p5Mat m n) :
    p5Pairing (p5Transpose C) (p5Transpose X) = p5Pairing C X
```

### Slacks, dual objective, stationarity, reconstruction map

```lean
def p5Slack {L m n : Nat} (C : Fin L → p5Mat m n) (y : Fin L → Rat) : p5Mat m n :=
  fun i j => p5Rsum L (fun k => y k * C k i j)        -- S_b = sum_k y_k C_{b,k}

def p5DualObjective {L : Nat} (rhs y : Fin L → Rat) : Rat :=
  p5Rsum L (fun k => y k * rhs k)                     -- y . rhs

def p5FreeStationary {L V : Nat} (F : Fin V → Fin L → Rat) (y : Fin L → Rat) : Prop :=
  ∀ v : Fin V, p5Rsum L (fun k => y k * F v k) = 0

def p5Map {L R : Nat} (M : Fin L → Fin R → Rat) (u : Fin R → Rat) : Fin L → Rat :=
  fun k => p5Rsum R (fun r => M k r * u r)            -- y_full = map @ reduced_y

theorem p5Pairing_slack_left {L m n} (C : Fin L → p5Mat m n) (X : p5Mat m n) (y : Fin L → Rat) :
    p5Pairing (p5Slack C y) X = p5Rsum L (fun k => y k * p5Pairing (C k) X)
theorem p5Map_add  {L R} (M : Fin L → Fin R → Rat) (u v : Fin R → Rat) :
    p5Map M (fun r => u r + v r) = fun k => p5Map M u k + p5Map M v k
theorem p5Map_smul {L R} (M) (c : Rat) (u : Fin R → Rat) :
    p5Map M (fun r => c * u r) = fun k => c * p5Map M u k
theorem p5Map_zero {L R} (M : Fin L → Fin R → Rat) :
    p5Map M (fun _ => 0) = fun _ => 0
theorem p5Map_id {L} (u : Fin L → Rat) :
    p5Map (fun k r : Fin L => if k = r then 1 else 0) u = u
theorem p5Map_comp {L M R} (A : Fin L → Fin M → Rat) (B : Fin M → Fin R → Rat) (u : Fin R → Rat) :
    p5Map A (p5Map B u) = p5Map (fun k r => p5Rsum M (fun s => A k s * B s r)) u
```

### Symbolic Farkas identity

```lean
theorem p5Farkas_slack_sum {L B : Nat} (size : Fin B → Nat)
    (C : (b : Fin B) → Fin L → p5Mat (size b) (size b))
    (X : (b : Fin B) → p5Mat (size b) (size b)) (y : Fin L → Rat) :
    p5Rsum B (fun b => p5Pairing (p5Slack (C b) y) (X b))
      = p5Rsum L (fun k => y k * p5Rsum B (fun b => p5Pairing (C b k) (X b)))

theorem p5Farkas_identity {L B V : Nat} (size : Fin B → Nat)
    (C : (b : Fin B) → Fin L → p5Mat (size b) (size b))
    (X : (b : Fin B) → p5Mat (size b) (size b))
    (rhs : Fin L → Rat) (F : Fin V → Fin L → Rat) (z : Fin V → Rat) (y : Fin L → Rat)
    (hEq : ∀ k, p5Rsum B (fun b => p5Pairing (C b k) (X b))
        + p5Rsum V (fun v => F v k * z v) = rhs k)
    (hStat : p5FreeStationary F y) :
    p5Rsum B (fun b => p5Pairing (p5Slack (C b) y) (X b)) = p5DualObjective rhs y
```

Interpretation: for any heterogeneous block system (block `b` has size `size b`),
if `X_b` satisfy the verifier primal equations with free values `z` and `y` is
stationary in the free variables, then multiplying each equation by `y_k`,
summing and reassociating gives `sum_b <S_b, X_b> = y . rhs` where
`S_b = sum_k y_k C_{b,k}`. This is the exact algebraic core of the
`verify_rational_farkas.py` infeasibility semantics; PSD/nonnegativity of the
pairings is the remaining inequality step (see Round-1 `p5QuadForm_gram_nonneg`,
`p5QuadForm_ldl_nonneg`).

### Compile-ready interface data for the corrected VQ model

```lean
def p5VQOldDims : List Nat :=
  [42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]   -- 22 prior blocks
def p5VQVQDims : List Nat := [84,40,24,12,48,24,48,24,96,48]            -- 10 V_Q blocks
def p5VQBlockDims : List Nat := p5VQOldDims ++ p5VQVQDims               -- 32 blocks, max 96
def p5VQBlockSvec (n : Nat) : Nat := n * (n + 1) / 2
def p5SvecTotal (L : List Nat) : Nat := (L.map p5VQBlockSvec).sum
def p5VQIneqCount : Nat := 44        -- 44 1x1 lambda blocks
def p5VQEqCount : Nat := 749         -- 749 equality/free multipliers y_r

theorem p5VQOldDims_length : p5VQOldDims.length = 22 := by decide
theorem p5VQVQDims_length : p5VQVQDims.length = 10 := by decide
theorem p5VQBlockDims_length : p5VQBlockDims.length = 32 := by decide
theorem p5VQBlockDims_max_le_96 : p5VQBlockDims.all (fun n => decide (n ≤ 96)) = true := by decide
theorem p5VQOldDims_svec : p5SvecTotal p5VQOldDims = 19496 := by decide
theorem p5VQVQDims_svec : p5SvecTotal p5VQVQDims = 13552 := by decide
theorem p5VQBlockDims_svec : p5SvecTotal p5VQBlockDims = 33048 := by decide
theorem p5VQSystemBlockCount : p5VQBlockDims.length + p5VQIneqCount = 76 := by decide
theorem p5VQCountsTriple : p5VQBlockDims.length = 32 ∧ p5VQIneqCount = 44 ∧ p5VQEqCount = 749 := by decide
```

All counts are kernel-decided from the dimension list; they agree exactly with
`VQ_MODEL_INTERFACE.md` (§3, §4) and `VQ_MODEL_SHA256.json` (`psd_dims`,
`psd_rows_total=33048`, `old_k_psd_rows=19496`, `vq_psd_rows=13552`). The Lean
interface accepts arbitrary `L, B, V, size`; the planned Pod1 w10 certificate
shape (32 dual slack blocks with sizes above, 44 1×1 λ blocks, 749 free
multipliers `y_r`, reduced multiplier map) fits `p5Farkas_identity` with
`B=76` blocks (`size` = 32 dims ++ 44 copies of `1`), `L` = number of verifier
equations, `V` = 749 free variables.

### Concrete toy `rational_farkas` arithmetic fixture (not model data)

`p5Fx_objective` (`p5DualObjective p5FxRhs p5FxY = -1`),
`p5Fx_stationary` (`p5FreeStationary p5FxF p5FxY`),
`p5Fx_slack_00 : p5Slack p5FxC p5FxY 0 0 = 1`,
`p5Fx_slack_11 : p5Slack p5FxC p5FxY 1 1 = 0`,
`p5Fx_pairing_add` are all proved by kernel `decide` after unfolding
`Rat.mul_def'`/`Rat.add_def'` (no `#eval`, no `native_decide`). They merely
exercise the arithmetic of pairing/slack/objective/stationarity on numerals.

## 2. Model-binding / canonical-hash audit (`audit_model_binding.py`)

Run: `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_model_binding.py --out outputs/model_binding_audit.json`
(exit 0, `ok: true`; captured stdout in `outputs/model_binding_audit.log`).

Verified on disk (read-only):
- `VQ_MODEL_SHA256.json` raw sha256 = **`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`** — matches the corrected-sign manifest hash.
- **21 declared model files** (`files` + `extra_files`) all present and raw-sha256 matching declared hashes; 0 mismatches, 0 missing.
- Sign-critical corrected Apsd hashes all match interface §4:
  - `VQ_full_Apsd_rowmajor.npz` `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`
  - `VQ_full_Apsd_colmajor.npz` `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9`
  - `VQ_red4208_Apsd_rowmajor.npz` `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`
  - `VQ_red4208_Apsd_colmajor.npz` `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724`
- Manifest counts: `n_vars=4957`, `psd_blocks=32`, `psd_dims` equals `p5VQBlockDims`,
  `psd_rows_total=33048`, `old_k_psd_rows=19496`, `vq_psd_rows=13552`, `reduced_n_vars=4208`.
- Sign-bug guard: **no pre-fix hash** (`d31132f7…`, `e856cdd3…`, `ff7e1246…`, `df0cd59a…`) appears in declared/actual hashes or in the manifest text. Corrected model only; do not certify pre-fix (+R) exports.
- Interface `VQ_MODEL_INTERFACE.md` sha256 = `e0b93d1a11eddb64cc75061fee05ba72f2a25497b7e90614e1d940940e4bd434`; errata/superseded language present.
- Canonical-hash cross-check: independent Python canonical JSON hashing agrees with `checks/verify_rational_farkas.py --hash-system` on the toy fixture `fixtures/toy_system.json`:
  - raw file sha256 `…` (see audit JSON)
  - `system_sha256 = 6e7b488776bba86ae359ac70b185d538d7d29090b8d33aade0633aaa306fcbf6`
  - `blocks_sha256 = 85d207c3f043e5981cdbd3d9a67e1f5c7660c8aacb281a7e7f3708d815b4b4f3`
  - `equations_sha256 = 82023b12a1b186b9327182bac5a1d4d4b8161ee0df36c6e212487e9a7c1a9698`
- The audit supports optional `--system FILE` (canonical hash cross-check) and `--manifest FILE --system FILE` (checks `reconstruction.system_sha256/blocks_sha256/equations_sha256`, rejects forbidden pre-fix prefixes). Not run on the full VQ system here (dense parsing would be heavy; out of scope per wrap-up).
- **Exact rational corrected-sign files now present on disk** under `runs/round2/pod1_quantum_upper_vq/model/` (detected by audit, not parsed/validated here): `VQ_exact_rational_blocks_full4957.npz`, `VQ_exact_rational_blocks_reduced4208.npz`, `VQ_exact_rational_E749.npz`, `VQ_exact_rational_E793.npz`, `VQ_exact_rational_Aineq44.npz`, `VQ_exact_rational_Aineq44_reduced4208_num.npz`, `VQ_exact_rational_T.npz`, `VQ_exact_rational_constants.npz`, `VQ_exact_rational_congruence_maps.npz`, `VQ_exact_rational_ineq_rhs_obj.npz`, `VQ_exact_rational_row_indices749.npy`, `VQ_exact_rational_meta.json`, `VQ_exact_rational_SHA256.json`. No exact rational system JSON/manifest or rational dual candidate was supplied to this agent; **no certificate claimed**.

## 3. Binding rules for a future rational dual (w10 / Pod1 → Pod5)

1. Build the `verify_rational_farkas.py` system (corrected-sign exact rational VQ system; 32 PSD blocks + 44 1×1 λ blocks; 749 free variables `y_r`; reduced reconstruction map `M`, `reduced_y`).
2. Freeze hashes with `--hash-system SYSTEM.json`; record raw file sha (if referenced) plus canonical `system_sha256`, `blocks_sha256`, `equations_sha256`. Put them in `reconstruction.*` of the manifest; bind `source`/`target` metadata to corrected manifest `ab7f1a54…`, never to pre-fix hashes.
3. For the Farkas semantics, the certificate supplies `y = map @ reduced_y`, slacks `S_b = sum_k y_k C_{b,k}` (must be exact PSD; kernel-ready via `p5Pairing`/`p5Slack` and Round-1 Gram/LDLᵀ PSD theorems), free stationarity `p5FreeStationary`, and strict objective `p5DualObjective rhs y < 0`; `p5Farkas_identity` gives the algebraic contradiction identity. No candidate rational dual exists yet.

## 4. Files and verification

- `qd-p5-w13.lean`, `compile.log`, `axioms.log`, `exit_code.txt` (=0), `lean_manifest.json`, `verifier_result.json`, `verifier_stdout.txt`, `build_manifest.py`.
- `audit_model_binding.py`, `fixtures/toy_system.json`, `outputs/model_binding_audit.json`, `outputs/model_binding_audit.log`.
- `new_section.lean` is the Round-2 source fragment (non-manifest working copy); ignore for verification.
- Strict verifier command (from campaign root):
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/qd-p5-w13/lean_manifest.json --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/qd-p5-w13/verifier_result.json`
  → rc 0, `ok: true`, `accepted: true`, 671 checks, 0 failed. (Manifest `files` has two entries referencing the same source/sha with declaration slices 90 + 71 = 161, because the verifier's Init-baseline check hits Lean's 100-diagnostic cap; both slices pass.)

**Blockers:** none. **Honest scope:** algebra/readiness only; no rational dual, no exact rational system validation by this agent, no V_Q certificate, no claim about alpha*(C7⊠²).
