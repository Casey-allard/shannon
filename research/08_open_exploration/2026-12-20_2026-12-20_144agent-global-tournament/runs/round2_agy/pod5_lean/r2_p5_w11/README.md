# `r2_p5_w11` — Pure Lean 4.32.2 Small-Poset Co-Homomorphisms & Exact Independence Numbers

## Scope
Standalone `Init`-only Lean 4.32.2 formalization at
[`../staging/SmallPosetCoHom.lean`](../staging/SmallPosetCoHom.lean)
(zero external imports, zero Mathlib, zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms).

This is **not** a new $\Theta(C_7)$ upper-bound candidate (`is_candidate: false`). It kernel-verifies the exact small-poset co-homomorphisms and independence numbers supporting Gate v7/v8 monotonicity checks.

## Proved (Lean 4.32.2, Kernel-Checked)
Compiled cleanly with `/opt/homebrew/bin/lean` (exit code 0, zero warnings; full log in [`lean_check.log`](lean_check.log)). All 29 audited declarations depend exclusively on standard Lean core axioms (`propext`, `Classical.choice`, `Quot.sound`).

### Exact Co-Homomorphisms (`G ≤g H := GraphHom (compl G) (compl H)`)
| Theorem | Relation | Explicit Map | Axioms |
|---|---|---|---|
| `P3_coHom_Kbar2` | $P_3 \le \overline{K}_2$ | `[0, 0, 1]` | `propext, Quot.sound` |
| `P3_coHom_Kbar2_alt` | $P_3 \le \overline{K}_2$ | `[0, 1, 1]` | `propext, Quot.sound` |
| `Kbar2_coHom_P3` | $\overline{K}_2 \le P_3$ | `[0, 2]` | `propext, Quot.sound` |
| `C4_coHom_Kbar2` | $C_4 \le \overline{K}_2$ | `[0, 0, 1, 1]` | `propext` |
| `C4_coHom_Kbar2_alt` | $C_4 \le \overline{K}_2$ | `[0, 1, 1, 0]` | `propext` |
| `Kbar2_coHom_C4` | $\overline{K}_2 \le C_4$ | `[0, 2]` | `propext` |
| `P6_coHom_C7` | $P_6 \le C_7$ | `[0, 0, 2, 2, 4, 4]` | `propext, Quot.sound` |
| `P6_coHom_C7_alt` | $P_6 \le C_7$ | `[0, 0, 4, 4, 2, 2]` | `propext, Quot.sound` |
| `P6_coHom_Kbar3` | $P_6 \le \overline{K}_3$ | `[0, 0, 1, 1, 2, 2]` | `propext, Quot.sound` |
| `Kbar3_coHom_P6` | $\overline{K}_3 \le P_6$ | `[0, 2, 4]` | `propext, Quot.sound` |
| `Kbar3_coHom_C7` | $\overline{K}_3 \le C_7$ | `[0, 2, 4]` | `propext` |
| `Kbar4_coHom_Pet` | $\overline{K}_4 \le \mathrm{Pet}$ | `[0, 2, 8, 9]` | `propext` |
| `Kbar2_coHom_Petbar` | $\overline{K}_2 \le \overline{\mathrm{Pet}}$ | `[0, 1]` | `propext` |

Additional structural theorems:
- `P6_coHom_C7_factorization`: `P6_coHom_C7.toFun = (Kbar3_coHom_C7.comp P6_coHom_Kbar3).toFun` pointwise.
- `coHom_forces_P3_C4_P6`: any co-homomorphism-monotone functional satisfies $\phi(P_3) = \phi(C_4) = \phi(\overline{K}_2)$ and $\phi(P_6) = \phi(\overline{K}_3)$.
- `petIsoKG52` / `petbarIsoKG52c`: explicit graph isomorphisms $\mathrm{Pet} \simeq KG(5,2)$ and $\overline{\mathrm{Pet}} \simeq KG(5,2)^c$ (vertex conventions match `BaseV8.lean`: outer 5-cycle `0-1-2-3-4-0`, inner pentagram `5-7-9-6-8-5`, spokes `i-(i+5)`).

### Exact Independence Numbers (`ExactAlpha G k`: explicit `Nodup` witness of size `k` + universal upper bound)
| Graph | $\alpha(G)$ | Explicit Witness | Upper-Bound Proof | No-$(\alpha+1)$-Tuple Corollary |
|---|---|---|---|---|
| $P_3$ | 2 | `[0, 2]` | `P3 ≤g Kbar 2` + `alpha_bot_upper 2` | `no_indep_3_P3` |
| $C_4$ | 2 | `[0, 2]` | `C4 ≤g Kbar 2` + `alpha_bot_upper 2` | `no_indep_3_C4` |
| $P_6$ | 3 | `[0, 2, 4]` | `P6 ≤g Kbar 3` + `alpha_bot_upper 3` | `no_indep_4_P6` |
| $C_7$ | 3 | `[0, 2, 4]` | Disjoint shift pairing `v, v+1 (mod 7)` in `Fin 7` | `no_indep_4_C7` |
| $\mathrm{Pet}$ | 4 | `[0, 2, 8, 9]` (star at `0` in `KG(5,2)`) | Elementary EKR on `KG(5,2)` (star $\le 4$, non-star $\subseteq$ triangle $\le 3$) | `no_indep_5_Pet` |
| $\overline{\mathrm{Pet}}$ | 2 | `[0, 1]` | `KG(5,2)` triangle-free ($2+2+2 = 6 > 5$) | `no_indep_3_Petbar` |

## Exact (Python 3.15 Cross-Check)
[`script.py`](script.py) independently verifies all 13 co-homomorphism maps, exhaustively checks all $2^{|V|}$ subsets for `P3, C4, P6, C7, Pet, Petbar`, confirms the `Pet ≃ KG(5,2)` bijection across all 100 vertex pairs (15 edges, 3-regular), audits `SmallPosetCoHom.lean` for forbidden tokens, and validates all 29 `#print axioms` lines in `lean_check.log`. Results are recorded in [`output.json`](output.json).

## Numerical
None.

## Killed / Refuted
None (this task is a formalization assignment, not a candidate proposal).
