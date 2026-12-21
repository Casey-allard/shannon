# qd-p5-w19 — Exact rational Farkas / SDP infeasibility semantics (Lean 4.32.2, `Init` only)

**Agent:** `qd-p5-w19` (Pod 5, Round 1, rational Farkas verifier track)
**Compiled file:** `qd-p5-w19.lean`
**Compiler:** `/opt/homebrew/bin/lean` (Lean 4.32.2, arm64-apple-darwin, commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`)
**Imports:** `Init` only (no `Init.Omega`, no Mathlib, no `ShannonC7/`)
**Compile command:** `cd <this dir> && /opt/homebrew/bin/lean qd-p5-w19.lean > compile.log 2>&1`
**Compile exit code:** `0`
**Logs:** `compile.log` (all 32 `#print axioms` lines), `axioms.log` (same audit lines), `exit_code.txt`
**Source sha256:** `3db42319b44dfa0b844b82100347328df60eff6f8b5fc61dba7ce6f7e407acc0`
**Strict verifier:** `checks/verify_lower_and_quantum.py --manifest lean_manifest.json --rerun-lean` -> `ok: true`, `accepted: true`, `status: "verified"`, 32 declarations, failed checks: 0 (`verifier_result.json`, `verifier.log`).

## Task

Formalize, in plain Lean 4.32.2 `Init`, the exact SDP infeasibility semantics
of the rational Farkas dual certificate used to certify infeasibility of the
m = 11 degree-4 NPA moment system for `alpha*(C7 x C7)`.  The file is a
parameterized generic theory: the dimensions `n` (matrix size), `m` (number
of free variables) and `k` (number of equality rows) are arbitrary `Nat`s and
no large data is embedded.  It proves:

* `affine_psd_contraction`: for a Gram-PSD dual matrix `Y = B^T B` and a PSD
  affine moment matrix `M(x) = M0 + Σ_t x_t M_t`, the trace pairing
  `tr(Y M(x))` is nonnegative;
* `sdp_infeasible_of_farkas`: a rational Gram-PSD `Y` and rational multipliers
  `λ` with `tr(Y M_t) + (A^T λ)_t = 0` for all `t` and
  `tr(Y M0) - λ^T b < 0` prove `¬ ∃ x, P.Feasible x` for the record
  `SdpPrimal`;
* `linear_farkas_elimination`: a linear combination of the equality rows that
  annihilates every column and yields `λ^T b = -δ < 0` proves `A x = b` has
  no solution;
* an end-to-end 2×2 rational toy SDP (`M(x) = [[1,x],[x,1]]`, `x = 2`) whose
  data are kernel-checked in `Rat` and whose infeasibility follows from
  `sdp_infeasible_of_farkas` (and from the explicit `δ = 2` form).

## Scalar field (rational / real)

All generic statements are proved over an arbitrary linearly ordered field `K`,
using only typeclasses available in `Init`:

```lean
variable {K : Type} [Lean.Grind.Field K] [LE K] [LT K]
  [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [Lean.Grind.OrderedRing K]
```

`Rat` is an instance of all of these (checked in this file by the concrete toy
proofs).  Lean `Init` has no type of real numbers; mathematically the listed
hypotheses are exactly the ordered-field axioms, so the same proof applies to
any linearly ordered field including the reals.  Consequently the rational
certificate rules out rational `x` immediately and real `x` by the identical
field-generic argument.

## Definitions (all in `namespace Pod5`)

| Name | Meaning |
|---|---|
| `fsum {K} [Add K] [Zero K] : (n : Nat) → (Fin n → K) → K` | finite sum over `Fin n`, defined by recursion on `n` (`fsum (n+1) f = f 0 + fsum n (f ∘ Fin.succ)`) |
| `Mat K n := Fin n → Fin n → K` | square matrices |
| `affineMat M0 Mi x` | `M(x)_{ij} = M0_{ij} + Σ_t x_t (Mi t)_{ij}` |
| `qform M v` | quadratic form `vᵀ M v = Σ_i Σ_j v_i M_{ij} v_j` |
| `tracePair Y M` | symmetric pairing `Σ_i Σ_j Y_{ij} M_{ij}`; equals `trace(Y M)` for symmetric `Y` (`tracePair_eq_trace_mul`, `tracePair_eq_trace_mul_of_gram`) |
| `matMul A B`, `matTrace A` | matrix product and trace `Σ_i A_{ii}` |
| `IsPSD M := ∀ v, 0 ≤ qform M v` | semantic PSD predicate for moment matrices |
| `IsGramPSD Y := ∃ r B, ∀ i j, Y_{ij} = Σ_l B_{li} B_{lj}` | explicit Gram (rational PSD factorization) certificate for dual matrices |
| `SdpPrimal K n m k` | structure with `M0 : Mat K n`, `Mi : Fin m → Mat K n`, `A : Fin k → Fin m → K`, `b : Fin k → K` |
| `SdpPrimal.Feasible P x` | `IsPSD (affineMat P.M0 P.Mi x) ∧ ∀ r, Σ_t P.A r t * x t = P.b r` |

The normalization `c · x = 1` is simply one equality row of `A x = b`:
`feasible_normalization` extracts `Σ_t c_t x_t = 1` from `P.Feasible x` when
row `r0` satisfies `P.A r0 = c` and `P.b r0 = 1`.

## Exact theorem statements

```lean
theorem gram_psd_contraction {n r : Nat} (B : Fin r → Fin n → K) (M : Mat K n)
    (hM : IsPSD M) :
    0 ≤ tracePair (fun i j => fsum r (fun l => B l i * B l j)) M

theorem psd_contraction {n : Nat} {Y M : Mat K n}
    (hY : IsGramPSD Y) (hM : IsPSD M) : 0 ≤ tracePair Y M

theorem affine_psd_contraction {n m : Nat}
    (M0 : Mat K n) (Mi : Fin m → Mat K n) (x : Fin m → K)
    (Y : Mat K n) (hY : IsGramPSD Y)
    (hM : IsPSD (affineMat M0 Mi x)) :
    0 ≤ tracePair Y (affineMat M0 Mi x)

theorem tracePair_affine {n m : Nat} (Y : Mat K n)
    (M0 : Mat K n) (Mi : Fin m → Mat K n) (x : Fin m → K) :
    tracePair Y (affineMat M0 Mi x)
      = tracePair Y M0 + fsum m (fun t => x t * tracePair Y (Mi t))

theorem tracePair_eq_trace_mul_of_gram {n : Nat} {Y M : Mat K n}
    (hY : IsGramPSD Y) : tracePair Y M = matTrace (matMul Y M)

theorem sdp_infeasible_of_farkas {n m k : Nat} (P : SdpPrimal K n m k)
    (Y : Mat K n) (hY : IsGramPSD Y) (lam : Fin k → K)
    (hcancel : ∀ t : Fin m,
      tracePair Y (P.Mi t) + fsum k (fun r => P.A r t * lam r) = 0)
    (hneg : tracePair Y P.M0 - fsum k (fun r => lam r * P.b r) < 0) :
    ¬ ∃ x : Fin m → K, P.Feasible x

theorem sdp_infeasible_of_farkas_delta {n m k : Nat} (P : SdpPrimal K n m k)
    (Y : Mat K n) (hY : IsGramPSD Y) (lam : Fin k → K) (δ : K)
    (hδ : 0 < δ)
    (hcancel : ∀ t : Fin m,
      tracePair Y (P.Mi t) + fsum k (fun r => P.A r t * lam r) = 0)
    (hconst : tracePair Y P.M0 - fsum k (fun r => lam r * P.b r) = -δ) :
    ¬ ∃ x : Fin m → K, P.Feasible x

theorem linear_farkas_elimination {m k : Nat}
    (A : Fin k → Fin m → K) (b : Fin k → K) (lam : Fin k → K) (δ : K)
    (hδ : 0 < δ)
    (hcomb : ∀ t : Fin m, fsum k (fun r => lam r * A r t) = 0)
    (hneg : fsum k (fun r => lam r * b r) = -δ) :
    ¬ ∃ x : Fin m → K, ∀ r : Fin k, fsum m (fun t => A r t * x t) = b r
```

Supporting lemmas: `fsum_congr`, `fsum_add`, `fsum_const_zero`, `fsum_neg`,
`fsum_sub`, `fsum_mul_left`, `fsum_mul_right`, `fsum_swap` (Fubini over `Fin`),
`fsum_nonneg`, `IsGramPSD.symm`, `tracePair_eq_trace_mul`,
`neg_lt_zero_of_pos`, `lam_dot_rhs`, `lambda_dot_eq_zero`,
`farkas_scalar_identity`, `feasible_normalization`.

## Proof outline

1. **Gram contraction.** With `Y_{ij} = Σ_l B_{li} B_{lj}`,
   `tracePair Y M = Σ_{i,j} Y_{ij} M_{ij} = Σ_l Σ_i Σ_j (B_{li}B_{lj})M_{ij}`
   `= Σ_l qform M (B_l) ≥ 0`, using `fsum_nonneg` and `IsPSD M`.  This is
   `gram_psd_contraction`; `psd_contraction` unpacks `IsGramPSD`.
   For symmetric `Y`, `tracePair_eq_trace_mul` proves `tracePair Y M = tr(Y M)`;
   `tracePair_eq_trace_mul_of_gram` specializes to Gram-PSD `Y`.
2. **Affine expansion.** `tracePair_affine` proves
   `tr(Y M(x)) = tr(Y M0) + Σ_t x_t tr(Y M_t)` using distributivity,
   `fsum_add`, `fsum_mul_left` and `fsum_swap`.
3. **Linear Farkas identity.** On a solution of `A x = b`,
   `λ^T b = Σ_t x_t (A^T λ)_t` (`lam_dot_rhs`); if `λ` annihilates every
   column of `A` then `λ^T b = 0` (`lambda_dot_eq_zero`).  With
   `λ^T b = -δ`, `δ > 0`, this contradicts `-δ < 0` (`neg_lt_zero_of_pos`),
   giving `linear_farkas_elimination`.
4. **Farkas contraction.** For feasible `x`,
   `0 ≤ tr(Y M(x))` by contraction.  `farkas_scalar_identity` rewrites
   `tr(Y M(x)) = tr(Y M0) - λ^T b` using the cancellation equations
   `tr(Y M_t) + (A^T λ)_t = 0`.  Hence `0 ≤ tr(Y M0) - λ^T b`, contradicting
   `tr(Y M0) - λ^T b < 0`; this is `sdp_infeasible_of_farkas`.  The `δ`-form
   `sdp_infeasible_of_farkas_delta` packages the `0 ≥ -δ > 0` contradiction.

## End-to-end 2×2 rational toy SDP

In `namespace Pod5.Toy`, over `Rat`:

* `toyM0 = I₂`, `toyM1 = [[0,1],[1,0]]`, so `M(x) = [[1,x],[x,1]]`;
  primal constraints `x = 2` (`toyA = [[1]]`, `toyb = [2]`).
* Dual certificate: `toyB` is the Gram row `(1, -1)`; `toyY = B^T B` is
  `[[1,-1],[-1,1]]`, defined *as* its Gram sum so `toyY_gram : IsGramPSD toyY`
  holds by `rfl`; `toylam = [2]`.
* Kernel checks (after unfolding definitions and `fsum` on `Fin 1`, `Fin 2`,
  then `Rat` arithmetic normalization):
  * `toy_cancel : tracePair toyY toyM1 + (A^T λ)_0 = 0`, numerically `-2 + 2 = 0`;
  * `toy_const : tracePair toyY toyM0 - λ^T b = -2`;
  * `toy_neg : tracePair toyY toyM0 - λ^T b < 0`.
* `toy_infeasible : ¬ ∃ x : Fin 1 → Rat, toyPrimal.Feasible x` is obtained by
  applying `sdp_infeasible_of_farkas`; `toy_infeasible_delta` applies
  `sdp_infeasible_of_farkas_delta` with `δ = 2` (`0 < 2` by `decide`).

`Rat.add`, `Rat.mul`, `Rat.sub` are `@[irreducible]` in Lean core, so `decide`
alone cannot evaluate them; the toy checks reduce the finite sums, normalize
`Fin`/`if` conditions with `simp`, and close the resulting rational arithmetic
with the kernel-checked `grind` normalizer (no `native_decide`, no `#eval`).
`toyY_gram` is `rfl` and `0 < (2 : Rat)` is `decide`.

## How Pod 1's rational certificate maps into this schema

Round-1 isolation was respected: no Pod 1 output was read.  This is the
schema-level mapping from Pod 1's planned rational degree-4 NPA/Farkas
certificate (per `COMMON_BRIEF.md`, `TARGETS.md`, `CERTIFICATE_FORMAT.md`) to
the formal system above.

1. **Field.** `K := Rat` (or any linearly ordered field containing the rational
   certificate constants; the abstract theorem covers `ℝ` by the same axioms).
2. **Dimensions.** `n` is the size of one symmetric moment/localizer block of
   the symmetry-reduced degree-4 NPA SDP; `m` is the number of free variables
   after quotienting by `Aut(C7⊠2) = D7 wr S2` and the `S11` measurement
   permutation symmetry (one variable per orbit of reduced monomials); `k` is
   the number of equality rows after removing redundant ones.
3. **Affine moment matrices.** The exported reduced SDP data give the constant
   part `M0` and the coefficient matrices `Mi` (`i : Fin m`) of the affine
   moment matrix: `M(x) = M0 + Σ_i x_i Mi`.  A multi-block SDP is handled
   either by flattening the blocks block-diagonally into one `Mat K n`, or by
   applying the theorem block-by-block and adding the nonnegative contractions.
4. **Equality rows.** `A r t` is the coefficient of reduced variable `t` in
   equality row `r`, and `b r` its right-hand side.  The normalization
   `c · x = 1` is one row of `A x = b` with `b_r = 1` (then
   `feasible_normalization` recovers it); symmetry/consistency sum rules are
   further rows.
5. **Dual PSD matrix `Y`.** The certificate's rational PSD dual matrix is
   `Y : Mat Rat n` together with an exact rational Gram factor
   `B : Fin r → Fin n → Rat` such that `Y i j = Σ_l B l i * B l j` for all
   `i j`; this is the `IsGramPSD Y` hypothesis (no floating-point eigenvalues).
   `tracePair Y M = tr(Y M)` for this `Y` by `tracePair_eq_trace_mul_of_gram`.
6. **Equality multipliers `λ`.** `lam : Fin k → Rat` holds the rational dual
   multipliers for all equality rows (including the normalization multiplier).
7. **Cancellation (`hcancel`).** Pod 1's exact scalar identity with the
   free variables eliminated is, for every `t : Fin m`,
   `tracePair Y (Mi t) + Σ_r A r t * λ r = 0`, i.e.
   `tr(Y M_t) + (A^T λ)_t = 0`.  This is the coefficient condition requiring
   the `x_t` coefficients of the scalar contraction to vanish.
8. **Negative dual constant (`hneg` / `hconst`).** The required inequality is
   `tracePair Y M0 - Σ_r λ r * b r < 0`; if Pod 1 produces an exact value
   `-δ` with `δ > 0`, pass it to `sdp_infeasible_of_farkas_delta`.
   *Sign convention.*  For feasible `x`, `0 ≤ tr(Y M(x))` and
   `λ^T(Ax-b) = 0`, so
   `0 ≤ tr(Y M(x)) + λ^T(Ax-b) = tr(Y M0) - λ^T b + Σ_i x_i(tr(Y M_i) + (A^Tλ)_i)`.
   Thus with the `+ (A^T λ)_i` cancellation convention the constant is
   `tr(Y M0) - λ^T b`.  If a certificate reports `tr(Y M0) + λ^T b < 0`
   instead, negate the multipliers (`λ' = -λ`), which turns the constant into
   `tr(Y M0) - λ'^T b = tr(Y M0) + λ^T b < 0` while preserving the cancellation
   equation; equivalently replace `b` by `-b` in the schema.
9. **Conclusion.** Instantiating `sdp_infeasible_of_farkas` at `Rat` yields
   `¬ ∃ x : Fin m → Rat, P.Feasible x`: no rational degree-4 moment vector
   satisfies the reduced PSD + equality system, hence no feasible primal
   solution exists and the m = 11 NPA relaxation is infeasible.  Since the
   theorem is proved for every linearly ordered field, the same certificate
   also excludes real-valued feasible `x` once the ordered-field instance is
   provided.

## Axiom audit (from `compile.log` / `axioms.log`)

Every exported theorem was audited with `#print axioms`.  Union of all axioms:
`{propext, Classical.choice, Quot.sound}`, a subset of the allowed set.

| Theorem | Axioms |
|---|---|
| `Pod5.IsGramPSD.symm` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.Toy.toyY_gram` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.Toy.toy_cancel` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.Toy.toy_const` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.Toy.toy_infeasible` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.Toy.toy_infeasible_delta` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.Toy.toy_neg` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.affine_psd_contraction` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.farkas_scalar_identity` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.feasible_normalization` | none |
| `Pod5.fsum_add` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.fsum_congr` | none |
| `Pod5.fsum_const_zero` | none |
| `Pod5.fsum_mul_left` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.fsum_mul_right` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.fsum_neg` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.fsum_nonneg` | `propext` |
| `Pod5.fsum_sub` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.fsum_succ` | none |
| `Pod5.fsum_swap` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.fsum_zero` | none |
| `Pod5.gram_psd_contraction` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.lam_dot_rhs` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.lambda_dot_eq_zero` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.linear_farkas_elimination` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.neg_lt_zero_of_pos` | `propext` |
| `Pod5.psd_contraction` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.sdp_infeasible_of_farkas` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.sdp_infeasible_of_farkas_delta` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.tracePair_affine` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.tracePair_eq_trace_mul` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.tracePair_eq_trace_mul_of_gram` | `Classical.choice`, `Quot.sound`, `propext` |

No `sorry`, `admit`, custom `axiom`, `native_decide`, `#eval`, `partial`, `unsafe`
or other forbidden token occurs (static scan in `verifier_result.json`:
`file[0].static_no_forbidden_tokens` ok, `static_imports_init_only` ok).

## Files

* `qd-p5-w19.lean` — primary Lean 4.32.2 `Init`-only formalization (32 audited theorems)
* `compile.log` — exact stdout+stderr of `/opt/homebrew/bin/lean qd-p5-w19.lean`
* `axioms.log` — all `#print axioms` lines
* `exit_code.txt` — compile exit code (`0`)
* `lean_manifest.json` — strict v1.1.0 `lean_module` manifest (`claim_id: pod5r1-qd-p5-w19`)
* `verifier_result.json`, `verifier.log` — strict verifier report with `--rerun-lean`
* `README.md` — this file
* `submission.json` — machine-readable submission

## Status

**Proved (Lean), compiled exit 0, strict verifier verified (accepted, rerun-lean).**
No blockers.
