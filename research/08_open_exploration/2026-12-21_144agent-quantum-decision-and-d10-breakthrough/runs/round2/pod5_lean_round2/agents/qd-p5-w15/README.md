# qd-p5-w15 — Round 2: rational_farkas `psd_factors` PSD certificates + Farkas bridge

**Agent:** `qd-p5-w15` (Pod 5, Round 2). **Status:** COMPLETE, kernel-checked.
**Primary module:** `qd-p5-w15.lean` — standalone Lean 4.32.2, `import Init` only
(113 declarations; 95 fully declared/axiom-mapped in `lean_manifest.json`;
all 113 `#print axioms` lines captured in `compile.log`).

## What this delivers (Priority A: rational PSD/Gram readiness)

Extends the Round-1 Gram/sum-of-squares PSD theorem to both exact
`verify_rational_farkas.py` v1.0.1 `psd_factors` shapes, plus the exact
Frobenius pairing and rational Farkas contradiction bridge:

1. **Weights/vectors form** `S_b = Σ_j w_j v_j v_jᵀ` (`w_j ≥ 0`):
   - `weightedRankOneSum w V` (self-contained `Fin`-indexed rational matrix);
   - `weightedRankOneSum_qform : xᵀ(Σ_j w_j v_jv_jᵀ)x = Σ_j w_j (v_jᵀx)²`;
   - `weightedRankOneSum_psd : (∀j, 0 ≤ w_j) → IsPSD (weightedRankOneSum w V)`;
   - `weightedFactor_psd` (manifest factor implication), `weightedRankOneSum_symm`.
2. **L diag(D) Lᵀ form** (`D_k ≥ 0`):
   - `ldlMatrix L D` = `Σ_k L_{a k} D_k L_{b k}`;
   - `ldlMatrix_eq_weighted`, `ldlMatrix_qform : xᵀ(L D Lᵀ)x = Σ_k D_k (col_k(L)ᵀx)²`;
   - `ldlMatrix_psd`, `ldlFactor_psd`, `ldlMatrix_symm`, `ldlFactor_symm`.
3. **Exact pairing / Farkas bridge** (matches verifier `<C,X> = Σ_{i,j} C_{ij} X_{ij}`):
   - `mpair`, `mpair_weighted_fsum_left`;
   - `mpair_gram : <S, GᵀG> = Σ_k qform S (row_k G)`;
   - `mpair_nonneg_of_gram : IsPSD S → 0 ≤ <S, GᵀG>`;
   - `farkasSlack`, `farkasObjective`;
   - `farkas_bridge :` uniform/heterogeneous-size blocks `nsize b`, if a rational
     Farkas dual `y` has PSD slacks `S_b = Σ_k y_k C_{b,k}` (dischargeable via
     `weightedFactor_psd`/`ldlFactor_psd`), free-variable stationarity
     `Σ_k y_k F_{v,k}=0`, and negative objective `y·rhs<0`, then no rational
     feasible point with Gram-factorized primal blocks `X_b=G_bᵀG_b` exists.
4. **Pod 6 selftest rational fixtures, kernel-checked by `decide`**:
   - `fixture_weights_factor_matrix` — `weights=[2]`, `vectors=[[1,-1]]` gives
     `[[2,-2],[-2,2]]` (from `accept_farkas_weights_factor.json`);
   - `fixture_weights_factor_psd` — `IsPSD` of that weighted rank-one sum;
   - `fixture_ldl_matrix` — `L=[[1,0,0],[1/2,1,0],[1/2,1,1]]`, `D=[2,3/2,0]`
     gives `[[2,1,1],[1,2,2],[1,2,2]]` (from `accept_farkas_3x3_psd_with_ldl_factor.json`);
   - `fixture_ldl_psd` — `IsPSD` of that `L diag(D) Lᵀ`.
5. **Emitter** `emit_lean_obligations.py MANIFEST.json [--out OUT.lean]`:
   reads an accepted `rational_farkas` manifest's `certificate.psd_factors` and
   emits a self-contained `.lean` file (library prefix + concrete `Fin` rational
   `W/V` or `L/D` definitions + `Prop` obligations
   `(∀k,0≤w_k) ∧ IsPSD(weightedRankOneSum W V)` or
   `(∀k,0≤D_k) ∧ IsPSD(ldlMatrix L D)` per block). Smoke-tested on both Pod 6
   fixtures (emitted files compile with `/opt/homebrew/bin/lean`, exit 0).
   The full generic theorem then closes each obligation once its concrete
   nonnegativity conditions are proved. No floating point or unverified
   numerical data enters the Lean side.

## Evidence / strict verification

- `/opt/homebrew/bin/lean qd-p5-w15.lean` → exit 0, ~1s; `compile.log` has
  **113 `#print axioms` lines**, 0 errors/warnings; `exit_code.txt`=`EXIT=0`.
- Axiom union over all 113 declarations ⊆ `{propext, Classical.choice, Quot.sound}`;
  no `sorryAx`, no `Lean.ofReduceBool`, no custom axioms.
- Static scan: `imports == ['Init']`, zero forbidden tokens, zero
  `#eval`/`native_decide`/`sorry`/`admit`/`axiom`.
- `verify_lower_and_quantum.py` v1.1.0 `--manifest lean_manifest.json --rerun-lean`:
  `ok: true`, `accepted_as_certificate: 1`, `failed: 0` (`verifier_result.json`).
  Note: manifest lists a 95-declaration key subset (all Round-2 additions and
  key Round-1 theorems) because the verifier's Init-baseline replay assumes
  <100 unknown names; the primary module itself contains and prints all 113.

## Relationship to Pod 1 VQ / Pod 4 / Pod 6

Pod 1's corrected VQ model interface (`runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md`,
hashes after the 11:23 ET sign fix; **pre-fix export excluded and not certified**)
is the intended source of a future exact rational Farkas certificate. No such
accepted manifest exists yet on disk. Once qd-pod4/qd-pod1/qd-pod6 supply one,
its `psd_factors` can be discharged by `weightedFactor_psd` / `ldlFactor_psd`,
and `farkas_bridge` gives the exact kernel contradiction for rational
Gram-factorized feasible blocks. This module does **not** claim any certificate
for the VQ model, any alpha*(C7⊠2) bound, or any corridor move.

## Files

`qd-p5-w15.lean`, `compile.log`, `axioms.log`, `time.log`, `exit_code.txt`,
`lean_manifest.json`, `verifier_result.json`, `verifier.log`,
`emit_lean_obligations.py`, `README.md`, `submission.json`.
