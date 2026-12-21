# p5_w04 — Vrana Axiom 2: Kronecker Closure Implies Submultiplicativity

Standalone pure Lean 4.32.2 formalization (zero external imports, core/`Init` only,
zero `sorry`, zero `axiom`, zero `native_decide`, zero `partial`, exit code `0`,
zero warnings, standard axioms `[propext, Classical.choice, Quot.sound]` only).

- Primary staging module: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/VranaKronecker.lean` (1,177 lines)
- Identical local copy: `VranaKronecker.lean`
- Compile & `#print axioms` log: `compile_axioms.log`

## What Is Proved (Lean 4.32.2)

1. **Exact nonnegative rationals (`Qnn`)**: unquotiented `num / den` (`den > 0`) with
   cross-multiplication order (`le`, `lt`, `eqv`), decidable instances, `add`, `mul`,
   `inv`, `pow`, `subOfLt`, and ordered-semiring lemmas (`inv_mul_eqv`, `inv_pow_eqv`,
   `expand_add_mul_add_eqv`, `mul_le_mul`, `pow_le_pow`).
2. **Finite graphs (`FinGraph n`), strong product (`strongProd`), and strong powers (`strongPow`)**:
   explicit coordinate bijection (`prodEnc`, `prodFst`, `prodSnd`) on `Fin (m * n)`,
   Fubini summation (`sumFin_prod`), and independent-set product closure
   (`isIndepSet_strongProd`, `cardBool_strongProd`).
3. **Rational / `Nat`-scaled anti-blocking corners (`ScaledVec`, `VranaFamily`)**:
   packages `0 ∈ C(G)`, downward closure, rational convexity over `Qnn`, Axiom 1
   (`valid : C(G) ⊆ STAB(G)°`), and Axiom 2 (`kron_closed : b_G ∈ C(G) → b_H ∈ C(H) →
   (b_G ⊗ b_H) ∈ C(G ⊠ H)`), with exact identity `kron_uniform`.
4. **Submultiplicativity of the uniform-radius functional `φ_C(G) = inf { r⁻¹ : r > 0, r·1 ∈ C(G) }`**:
   - Upper-cut form (handles arbitrary possibly-irrational infima such as `√5`, `ϑ(C₇)`):
     `upperPhi_mul_mem` (`upperPhi C G qG → upperPhi C H qH → upperPhi C (G ⊠ H) (qG * qH)`).
   - Rational-infimum form: `phiInf_submult` (`vGH ≤ vG * vH`).
   - Attained-minimum form: `phiMin_submult` (`vGH ≤ vG * vH`).
5. **Validity, `K̄_m` anchor, and iterated power bound `α(G^{⊠ k}) ≤ φ_C(G)^k`**:
   - `alpha_le_of_upperPhi`, `alpha_le_phiInf`, `alpha_kbar_ge` (`m ≤ q` for `q ∈ upperPhi C (K̄_m)`).
   - `upperPhi_strongPow_succ` (for `k + 1 ≥ 1`) and `phiInf_strongPow_le_pow`.
   - `alpha_strongPow_le_upperPhi_pow`, `alpha_strongPow_le_phiInf_pow`, and
     `alpha_strongPow_le_phiMin_pow` (all `k : Nat`).
   - Root-free `Nat` form `alpha_strongPow_root_free`: `cardBool S * q.den ^ k ≤ q.num ^ k`.
6. **Positive instantiation**: `trivialVranaFamily` (`∀ v, b_v ≤ 1/n`) satisfies every
   `VranaFamily` axiom and attains exact minimum `φ(G) = |V(G)|` (`trivial_isUniformRadiusMin`).

## What Is Only Numerical

None. Every claim in this submission is a kernel-checked Lean 4.32.2 proof.

## What Was Killed (Counterexample in Lean)

- `c5_half_valid` proves `(1/2)·1 ∈ STAB(C₅)°` (since every independent set of `C₅` has size ≤ 2).
- `c5ProdSet5_indep` and `c5ProdSet5_card` verify Shannon's 5-element independent set
  `{(0,0), (1,2), (2,4), (3,1), (4,3)}` in `C₅ ⊠ C₅`.
- `c5_half_kron_invalid` proves `(1/2)·1 ⊗ (1/2)·1 = (1/4)·1 ∉ STAB(C₅ ⊠ C₅)°`
  (weight `5/4 > 1`), certifying that Axiom 1 (`STAB(G)°`) alone does not imply Axiom 2.

## Verification Command

```sh
/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/VranaKronecker.lean
```

## Obstruction-Map Check

This submission is a general formalization of Vrana Axiom 2 ⇒ submultiplicativity ⇒
power bound supporting §5 Target (b); it is **not** a candidate bound beating `ϑ(C₇)`.
Closest buckets: Buckets 3, 13, 16 (not killed as a duplicate; outside all five
auto-rejected families).
