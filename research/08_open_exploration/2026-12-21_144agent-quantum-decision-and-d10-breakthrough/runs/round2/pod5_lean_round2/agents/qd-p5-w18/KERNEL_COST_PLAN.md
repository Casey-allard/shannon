# Kernel cost plan — rational_farkas LDL/Gram bridge, 32 blocks up to size 96

## Measured baseline (this agent)
- Whole primary `qd-p5-w18.lean` (111 `#print axioms`, Round-1 core + Farkas +
  fixture checks): **2.85 s** wall, exit 0, pinned Lean 4.32.2.
- Concrete fixture kernel checks by `decide +kernel`: blocks of sizes 2,2,1
  (`fixture_block0/1/2_check`) plus free-variable zero and objective, all
  inside the 2.85 s total. `bridge.py` exact Fraction LDL on the fixture is
  instantaneous (<0.1 s).
- Round-1 module measured concrete checks at sizes 2, 3 and 4 (e.g. 4x4
  singular rational PSD `ex_general4_check`) in the same ~2.9 s module.

## Cost model
`checkLDL n A L D` evaluates n² entry equalities, each an n-term rational
dot product: O(n³) rational multiplications/additions plus n² index
expansions (`List.finRange n`).  Over core `Rat`, each operation normalises by
gcd (`Rat.add`/`Rat.mul` are irreducible; `decide +kernel` unfolds them with
full kernel transparency).  Thus cost per block scales roughly cubically in
n and linearly in bit-length/gcd cost.  The 32-block VQ model has observed
block sizes [42,20,12,6,24,12,24,12,48,24, 50,49,84,40,24,12,48,24,48,24,96,48]
plus the 10 VQ blocks [84,40,24,12,48,24,48,24,96,48] (max 96).  Naive serial
kernel reduction of all 32 blocks at max size 96 is estimated to be 10^3–10^4x
the per-block fixture work, i.e. potentially hours; the plan below keeps every
certificate kernel-checked while making this tractable.

## Staged plan
1. **Exact production outside kernel (already in `bridge.py`)**: parse the
   accepted manifest, reconstruct y = map·reduced_y, build every
   S_b = Σ y_k C_{b,k} in `Fraction`, compute exact LDL (L_b,D_b) with zero
   pivots handled, verify L_b D_b L_bᵀ = S_b and D_b ≥ 0, free zeros and
   y·rhs<0.  This gives concrete rational matrices for Lean.
2. **Obligation emission (already in `bridge.py --emit-lean`)**: emit one
   `theorem block_i_check : checkLDL n_i S_i L_i D_i = true := by decide +kernel`
   per block, plus concrete y, free-variable and objective checks.  The final
   exclusion theorem is a one-line application of
   `farkas_infeasible_of_ldl` (or `_of_gram` for Gram blocks).
3. **Parallel kernel replay**: each block is an independent Lean obligation;
   replay them in separate pinned `lean` processes (up to 32 parallel) and
   concatenate; cache unchanged blocks by sha256.  No proof depends on a
   float or on the Python factorer: Python is untrusted producer; kernel
   `checkLDL_sound` + `farkas_infeasible_of_ldl` is the certificate.
4. **If 84/96 blocks exceed the replay budget** (cost triage, still no
   unverified claim):
   - exploit sparsity/orbit structure: emit only nonzero entries and prove the
     zero pattern, or split a block into its certified rational summands
     (compression of a certified PSD block remains PSD; `BilinNonneg` is
     preserved under PSD compression) so kernel work is on smaller factors;
   - use the Gram/weighted-Gram mode when a rational factor with rational
     weights is available (`checkGram_bilinNonneg`), avoiding LDL divisions;
   - add an integer-scaled LDL checker (clear denominators: verify
     `q_S * L' D' L'^T = S'` over `Int`) — same mathematics, smaller kernel
     constants; requires a new soundness lemma before use;
   - chunk each block's entrywise identity into independent theorem chunks
     (e.g. rows) to bound per-process elaboration memory.
5. **Acceptance gate**: only after the emitted obligations compile with exit 0
   and `#print axioms` ⊆ {propext, Classical.choice, Quot.sound} may an
   exclusion be claimed for the actual corrected VQ system.  The exact
   corrected rational VQ manifest was not on disk during this round, so no
   such claim is made here; only the deterministic fixture is kernel-certified.

## Scope/status honesty
- Kernel-certified now: the generic Farkas bridge and the multi-block fixture
  `fixture_infeasible`.
- Not claimed: kernel replay of the 32-block VQ system (up to 96).  The bridge
  and emitter are ready to consume the accepted manifest once exported.
