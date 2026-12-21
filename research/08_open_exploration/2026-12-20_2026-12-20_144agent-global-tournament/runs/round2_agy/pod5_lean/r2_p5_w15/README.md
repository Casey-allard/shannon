# `r2_p5_w15` — Bucket 31: Ordered `H <= S_4` Bipartition Rigidity (Lean 4.32.2)

Pure `Init`-only Lean 4.32.2 formalization certifying the complete `S_4` subgroup dichotomy behind **Bucket 31** (ordered `H <= S_4` gauge constraints on `J_4` and `D_2`). This is an **obstruction grounding proof**, not a candidate `Theta(C_7)` upper bound (`is_candidate: false`, `gate_passed: false`).

## Deliverables

- [Bucket31S4Gauge.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/Bucket31S4Gauge.lean) — 2,784 lines, standalone `Init`-only Lean 4.32.2 (`zero sorry`, `zero admit`, `zero native_decide`, standard axioms only).
- [lean_check.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w15/lean_check.log) — verbatim compiler and `#print axioms` log (exit `0`, `0` errors, `13` harmless linter warnings).
- [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w15/output.json) — machine-readable theorem/axiom/count summary.
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w15/submission.json) — tournament submission record.

## Proved (Lean 4.32.2, `Init`-only)

Under the canonical quotient `π : S_4 → S_4 / V_4 ≅ S_3` acting on the three pairings `A = {{0,2},{1,3}}`, `B = {{0,3},{1,2}}`, `C = {{0,1},{2,3}}`, define `isRigid H := (H ⊆ B_2) ∨ (H ⊆ Stab_A)` where `B_2 = Stab(C)` and `Stab_A = Stab(A)`.

1. **Complete `S_4` subgroup catalog (`all_subgroups_complete`, `allS4Subgroups_valid`, `allS4Subgroups_pairwise_distinct`, `allS4Subgroups_counts`):**
   Every subgroup `H <= S_4` appears in the explicit 30-element catalog `allS4Subgroups` (6 images in `S_3` × 5 subgroups each):
   - **15 rigid subgroups** (`10` in `B_2`, `10` in `Stab_A`, `5` in `B_2 ∩ Stab_A = V_4`): lifts of `{e}`, `⟨(B,C)⟩`, and `⟨(A,B)⟩` (including `trivH`, `S2xS2`, `B2`, `crossV4`, `v4List`, `StabA`).
   - **15 non-rigid subgroups** (`Stab_B \ V_4` plus lifts of `A_3` and `S_3`, including `swap23`, `A4`, `S4`).
2. **Pairing characterization (`isRigid_iff_no_AC`):**
   `isRigid H ↔ ¬ (∃ g ∈ H, actPart g .A = .C)` — equivalently, no element of `H` sends pairing `A` to `C` (proved with axioms `[propext, Quot.sound]`).
3. **Rigid forcing in `J_4` (`j4_rigid_forces_c_zero`):**
   Over any ordered commutative domain `d : OrdCommDomain R`, every rigid subgroup `H` forces `c = 0` for every `J4Feas` instance on every non-complete simple graph `G` (proved via a zero-division PSD Cauchy–Schwarz lemma `psd_offdiag_zero_of_diag_zero` and the index-1-or-2 coset bound `b2_count_diag_ge_off`).
4. **Universal non-rigid witness & exact optimum on `Kbar_2` (`kbar2_universal_witness`, `kbar2_c_le_one_eighth`, `j4_rigidity_iff`):**
   For every non-rigid subgroup `H`, the single rank-3 integer PSD matrix
   ```
   8Q = [[ 7, -1, -1, -5],
         [-1,  3, -1, -1],
         [-1, -1,  3, -1],
         [-5, -1, -1,  7]] = 6 w₁ w₁ᵀ + 2 w₂ w₂ᵀ + w₃ w₃ᵀ
   ```
   with `w₁ = (1, 0, 0, -1)`, `w₂ = (0, 1, -1, 0)`, `w₃ = (1, -1, -1, 1)` yields a valid `J4Feas` solution on `Kbar_2` with `c = 1/8` (instantiated over `Q` for `swap23` and `S_4` in `swap23_kbar2_witness_Q` and `S4_kbar2_witness_Q`), and every `J4Feas` solution satisfies `8 * c ≤ 1`. Thus `j4_rigidity_iff` establishes the exact IFF across all 30 subgroups of `S_4`.
5. **`D_2` collapse to Lovász `ϑ` (`d2_collapse_iff_lovasz`):**
   For every rigid subgroup `H` (all 15), `D2Feas` collapses to `LovaszThetaFeas` (with `d2_backward_all` proved for all 30 subgroups).

### Axiom Audit (all 12 `#print axioms` checks)

| Theorem | Axioms |
| --- | --- |
| `isRigid_iff_no_AC` | `[propext, Quot.sound]` |
| `j4_rigid_forces_c_zero` | `[propext, Classical.choice, Quot.sound]` |
| `kbar2_universal_witness` | `[propext, Classical.choice, Quot.sound]` |
| `kbar2_c_le_one_eighth` | `[propext, Classical.choice, Quot.sound]` |
| `j4_rigidity_iff` | `[propext, Classical.choice, Quot.sound]` |
| `allS4Subgroups_valid` | `[propext, Quot.sound]` |
| `allS4Subgroups_pairwise_distinct` | `[propext]` |
| `allS4Subgroups_counts` | `[propext]` |
| `all_subgroups_complete` | `[propext, Classical.choice, Quot.sound]` |
| `d2_collapse_iff_lovasz` | `[propext, Classical.choice, Quot.sound]` |
| `swap23_kbar2_witness_Q` | `[propext, Classical.choice, Quot.sound]` |
| `S4_kbar2_witness_Q` | `[propext, Classical.choice, Quot.sound]` |

## Exact (Exploratory Python 3.15 Check)

Prior to writing the Lean proof, all 30 subgroups of `S_4` were checked on `Kbar_2` with `CVXPY`/`CLARABEL` (Python 3.15):
- 15 subgroups in `B_2 ∪ Stab_A` gave `c_max(Kbar_2) = 0`.
- 15 subgroups outside `B_2 ∪ Stab_A` gave `c_max(Kbar_2) = 1/8 = 0.125000` (`ψ_4(Kbar_2) = 2`), with eigenvalues of `8Q` equal to `{0, 4, 4, 12}`.

*(No standalone Python script is submitted because the complete IFF is certified directly in Lean 4.32.2.)*

## Numerical (Context Only — Not Formalized in Lean)

- Round-1 `p2_w10` observed that non-rigid subgroups such as `swap_23` suffer a Kronecker blow-up on `C_5^2` (`~1.18e6`). That `C_5^2` numerical observation is **not** formalized in `Bucket31S4Gauge.lean`.

## Killed / Obstruction Scope

- **Bucket 31 rigid branch killed (proved in Lean):** All 15 subgroups `H ⊆ B_2 ∪ Stab_A` force `c = 0` in `J_4` on every non-complete graph and collapse `D_2` to Lovász `ϑ(G)`.
- **Not a `Θ(C_7)` candidate:** No upper bound below `ϑ(C_7) = 3.3176672073940954` is claimed or proved.

## Reproduce

```bash
/opt/homebrew/bin/lean \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/Bucket31S4Gauge.lean
```

Expected: exit code `0`, `0` errors, `13` harmless linter warnings, standard axioms only.
