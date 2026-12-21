# r2_p5_w09 — Paley(17) SRG(17,8,3,4) Lean 4 Kernel Check

## Verdict
- **Status:** `proved (Lean)` (standalone pure `Init`-only Lean 4.32.2, zero imports, zero `sorry`, zero `native_decide`, zero compiler-trust axioms).
- **Candidate:** `false` (formal graph-fact verification, not a $\Theta(C_7) < \vartheta(C_7)$ upper-bound candidate).
- **Files:**
  - [Paley17SRG.lean](../staging/Paley17SRG.lean)
  - [compile_axiom_log.txt](compile_axiom_log.txt)
  - [script.py](script.py)
  - [output.json](output.json)
  - [submission.json](submission.json)

## Proved (Lean 4.32.2 Kernel, `decide` + exact reductions)
1. **Quadratic residues mod 17:** `isQR_iff_exists_sq` and `adj_iff_exists_sq` prove the fast Boolean predicate agrees identically with `∃ x : Fin 17, x.val ≠ 0 ∧ (x.val * x.val) % 17 = d`. `qr_card_eq_8` (`{1,2,4,8,9,13,15,16}`), `nqr_card_eq_8` (`{3,5,6,7,10,11,12,14}`), `isQR_zero`, `qr_neg_closed`.
2. **Graph symmetry & structure:** `adj_irrefl`, `adj_symm`, translation invariance `adj_shift` (vertex-transitivity), and explicit self-complementarity isomorphism `adj_self_comp` (`u ↦ 3u mod 17`, inverse `v ↦ 6v mod 17`).
3. **SRG(17, 8, 3, 4) parameters:**
   - `deg_all`: every vertex has degree `8` (`sum_degrees_eq_136`, `edge_count_eq_68`).
   - `common_adj_all`: every adjacent pair has exactly `λ = 3` common neighbors.
   - `common_nonadj_all`: every distinct non-adjacent pair has exactly `μ = 4` common neighbors.
   - `paley17_is_SRG_17_8_3_4`: bundled theorem.
   - `srg_matrix_eq`: entrywise integer matrix identity `A^2 + A - 4I = 4J`.
4. **Exact clique & independence bounds (`ω = α = 3`, Ramsey `R(4,4) > 17`):**
   - `exists_clique3` (witness `{0, 1, 2}`) and `exists_indep3` (witness `{0, 3, 6}`).
   - `no_clique4`: no 4-clique exists across all `17^4` tuples (reduced by `adj_shift` to checking the 56 ordered triples inside `QR_17` via kernel `decide`).
   - `no_indep4`: no 4-independent-set exists across all `17^4` tuples (reduced from `no_clique4` via `mul3`).
   - `triangles_at_zero_eq_12`, `triangle_count_eq_68`, `indep3_count_eq_68`.
5. **Axiom audit (`#print axioms`):** 18 printed reports, **zero** `sorryAx`, **zero** `Lean.ofReduceBool`, **zero** `Lean.trustCompiler`, only standard kernel axioms (`propext`, `Quot.sound`, `Classical.choice`). `no_clique4`, `no_indep4`, and `paley17_ramsey_4_4_witness` use only `[propext, Quot.sound]`; `triangle_count_eq_68` depends on no axioms.

## Exact (Independent Python 3.15 Cross-Check)
`script.py` independently verifies all SRG parameters, matrix equation `A^2 + A - 4I = 4J`, self-complementarity `u ↦ 3u mod 17`, exact counts (`edges=68`, `cliques3=68`, `indep3=68`, `cliques4=0`, `indep4=0`, `triangles_at_zero=12`), re-runs Lean, parses `#print axioms`, and scans `Paley17SRG.lean` for forbidden tokens (`sorry`, `admit`, `native_decide`, `axiom`, `partial`, `unsafe`, `import`).

## Numerical / Conjecture / Killed
- **Numerical:** none (all results are exact finite / Lean kernel proofs).
- **Conjecture:** none.
- **Killed:** none directly (supports graph-fact foundation alongside Round-2 Exclusion 1 citing `Paley(17)` against `POD1C-FINITE-POSET-ANSATZ`).
