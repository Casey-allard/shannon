# p5_w05 — Vrana Axiom 3: Co-homomorphism Contravariance Monotonicity

Standalone pure Lean 4.32.2 (`Init` only) formalization of Vrana Axiom 3 for
anti-blocking convex corners `C(G) ⊆ STAB(G)°` (Target (b),
`MASTER_OBSTRUCTION_MAP_2026-12-20.md` §5 and §7 `E1_v7`).

- **Canonical staging module:** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/VranaCohom.lean`
- **Local copy:** [VranaCohom.lean](VranaCohom.lean) (SHA-256: `084c6e12d52756cd7ee9d7349b7efef42f07bd47f5c71fbd654d3a1532332c1f`, 1301 lines, 132 declarations)
- **Verification log:** [verify.log](verify.log) (`lean` 4.32.2, exit code `0`, `0` warnings, `0` errors, `0` external imports, `0` `sorry`/`admit`/`native_decide`)
- **Structured summary:** [output.json](output.json)

## What Is Proved (`proved (Lean)`)

1. **Co-homomorphism definition & equivalences (`CoHom G H`):**
   - `f : V → W` preserving distinct non-adjacency (`u ≠ v → ¬ G.adj u v → f u ≠ f v ∧ ¬ H.adj (f u) (f v)`).
   - Exact equivalence with graph homomorphisms of complements `Gᶜ → Hᶜ` (`toComplHom`, `ofComplHom`, round-trip `rfl`).
   - Equivalence with reflection of closed adjacency (`closedAdj_reflect`, `ofClosedAdjReflect`).
   - Category/preorder laws (`id`, `comp`, `id_comp`, `comp_id`, `comp_assoc`) and strong-product functoriality (`strongProdMap`, zero axioms).
2. **Independent-set preservation & injectivity:**
   - `CoHom.nodup_map_of_indep`, `CoHom.map_indep` (constructive, zero `Classical.choice`), `CoHom.map_indep'`, `CoHom.map_indep_length`, `CoHom.exists_indep_of_length`.
3. **Vrana Axiom 3 (contravariance of `STAB(G)°` & `VranaCorner`):**
   - `InStabPolar.pullback`: for any `OrderedBudgetMonoid α`, `f : CoHom G H`, and `b ∈ STAB(H)°`, `b ∘ f ∈ STAB(G)°`.
   - Exact unnormalized nonnegative rationals `NNRat` with `const_in_stabPolar_iff` and `inStabPolar_pullback_nnrat`.
   - `VranaCorner` (Axioms 1–3: `valid`, `kronecker`, `cohom_contravariant`), `VranaCorner.valid_pullback`, `VranaCorner.uniform_le_of_cohom`, `VranaCorner.indep_bound_of_cohom`.
4. **Explicit kernel-verified co-homomorphisms (`allFin` + `decide`):**
   - `C_5 ≤ C_7`: `[0, 1, 2, 3, 4]`
   - `C̄_7 ≤ C_5`: `[0, 2, 4, 2, 4, 1, 3]` (also transported to `(cycleGraph 7).compl` via `cycleCompl_eq_compl`)
   - `C̄_7 ≤ C_7`: composition `cohom_C5_C7 ∘ cohom_Cbar7_C5`
   - `P_6 ≤ C_7`: `[0, 0, 2, 2, 4, 4]`
   - `P_6 ≤ K̄_3`: `[0, 0, 1, 1, 2, 2]` and `K̄_3 ≤ P_6`: `[0, 2, 4]`
   - `P_3 ≤ K̄_2`: `[0, 0, 1]` and `K̄_2 ≤ P_3`: `[0, 2]`
   - `C_4 ≤ K̄_2`: `[0, 0, 1, 1]` and `K̄_2 ≤ C_4`: `[0, 2]`
5. **Exact bounds, pullbacks, and impossibilities:**
   - `alpha_C5_le_2` and `alpha_C7_le_3` (via kernel-decided `checkNoIndep3`/`checkNoIndep4` + insertion sort).
   - `no_cohom_C7_C5`: `CoHom C_7 C_5 → False` (direction sanity check via `indep3_C7 = [0, 2, 4]`).
   - `no_cohom_C5_Kbar2`: `CoHom C_5 K̄_2 → False` (non-edge 5-cycle is not 2-colorable).
   - `(1/3)·1_7 ∈ STAB(C_7)°` pulled back to `C_5`, `P_6`, `C̄_7`; `(1/2)·1_5 ∈ STAB(C_5)°` pulled back to `C̄_7`.
   - `stabPolar_fails_kronecker_C5`: `STAB°` satisfies Axioms 1 & 3 yet fails Axiom 2 on `C_5 ⊠ C_5` (witness `[(0,0),(1,2),(2,4),(3,1),(4,3)]`).
   - In any `VranaCorner`: `chain_Cbar7_C5_C7`, `P6_iff_Kbar3`, `P3_iff_Kbar2`, `C4_iff_Kbar2`, `C7_radius_le_third`, `C5_radius_le_half`, `Cbar7_radius_le_half`.

## Axiom Audit (`#print axioms`, 40 declarations)

- `6`: no axioms
- `10`: `[propext]`
- `16`: `[propext, Quot.sound]`
- `8`: `[propext, Classical.choice, Quot.sound]`
- `0`: `sorryAx`, `Lean.ofReduceBool`, `Lean.trustCompiler`, or any non-standard axiom.

## Numerical / Refuted / Scope Note

- **Only numerical:** None (100% pure-kernel Lean 4.32.2 proofs).
- **Killed / excluded:** Not a new `Θ(C_7)` upper-bound candidate (`is_candidate: false`, `gate_passed: false`). Inside the module, `CoHom C_7 C_5`, `CoHom C_5 K̄_2`, and Kronecker closure of `STAB°` on `C_5 ⊠ C_5` are refuted.
- **Closest obstruction buckets:** Buckets `3`, `16`, `24` (infrastructure for Target (b) Axiom 3; aligns with Round-2 Gate v7 refutations in §7).
