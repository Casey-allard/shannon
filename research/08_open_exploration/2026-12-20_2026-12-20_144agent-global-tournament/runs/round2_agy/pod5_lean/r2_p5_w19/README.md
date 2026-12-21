# `r2_p5_w19` — Bucket 36: Exact Polar-Paired Reciprocal Law (Pure Lean 4.32.2)

- **Pod:** `pod5_lean`
- **Status:** `proved (Lean)` (35 audited theorems, pure `Init`-only Lean 4.32.2, zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms)
- **Lean module:** [`../staging/Bucket36PolarRecip.lean`](../staging/Bucket36PolarRecip.lean)
- **Scope:** Standalone algebraic and graph-theoretic formalization of the Bucket 36 polar-paired reciprocal law (NOT a candidate upper-bound engine for $\Theta(C_7)$; `is_candidate: false`).

## Proved (Lean 4.32.2, pure `Init`-only)

1. **General algebraic polar-paired reciprocal law** (over any `CommField F`, cleared-denominator form over any `CommRing F`):
   - `polar_paired_cleared_k`: $ab = n \land a_k b_k = n^k \implies a_k b_k = a^k b^k$.
   - `polar_paired_ratio_prod_eq_one_k`: $(f(G^{\boxtimes k})/f(G)^k)\cdot(f(\overline{G^{\boxtimes k}})/f(\overline{G})^k) = 1$ for every $k \in \mathbb{N}$ when $f(G)f(\overline{G})=n$ and $f(G^{\boxtimes k})f(\overline{G^{\boxtimes k}})=n^k$.
   - `polar_paired_reciprocal_sq`, `polar_paired_c7_sq` ($n=7$), `polar_paired_ratio_eq_inv`, `polar_paired_from_base`, `polar_paired_mixed_prod` ($G \boxtimes H$).
2. **Ordered-field dichotomy** (over any `OrderedCommField F`):
   - `strict_submult_iff_violation_k`: $f(\overline{G^{\boxtimes k}}) < f(\overline{G})^k \iff f(G^{\boxtimes k}) > f(G)^k$.
   - `submult_iff_supermult_k`, `dual_submult_forces_multiplicative`, `polar_paired_dichotomy_k`, `complement_squeeze`.
3. **Exact graph-theoretic distinction between $\overline{G^{\boxtimes 2}}$ and $\overline{G}^{\boxtimes 2}$:**
   - `compl_strongProd_iff_disjProd`: $\overline{G \boxtimes H} = \overline{G} * \overline{H}$ (disjunctive/OR product), **not** $\overline{G} \boxtimes \overline{H}$.
   - `strongProd_compl_adj_imp_compl_strongProd` & `id_isCoHom_compl_strongProd`: $E(\overline{G}\boxtimes\overline{H}) \subseteq E(\overline{G\boxtimes H})$, so `id` is a co-homomorphism $\overline{G\boxtimes H} \le \overline{G}\boxtimes\overline{H}$.
   - `strong_compl_ratio_ge_one` & `strong_compl_strict_submult_forces_violation`: for any polar-paired co-homomorphism-monotone functional, $(f(G^{\boxtimes 2})/f(G)^2)(f(\overline{G}^{\boxtimes 2})/f(\overline{G})^2) \ge 1$, so strict submultiplicativity on $\overline{G}^{\boxtimes 2}$ *a fortiori* forces $f(G^{\boxtimes 2}) > f(G)^2$.
   - Concrete witnesses separating the two graphs: `C7_compl_strongPow2_ne_strongPow2_compl` (`(0,0)`–`(1,2)`), `C7_not_coHom_strongPow2_compl_to_compl_strongPow2`, `C5_compl_strongPow2_ne_strongPow2_compl`, `C5_x_C7_compl_strongProd_ne_strongProd_compl`.
   - Exact vertex-0 degrees on $C_7^{\boxtimes 2}$ (`49` vertices): `deg(C7^2)=8`, `deg((C7^2).compl)=40`, `deg(Cbar7^2)=24`, gap `16` per vertex (`392` extra edges total).
   - `c5Ind5_independent_in_C5bar_sq` & `c5Ind5_not_independent_in_compl_C5sq`: `{(0,0),(1,2),(2,4),(3,1),(4,3)}` is independent in $\overline{C_5}^{\boxtimes 2}$ but contains edge `(0,0)`–`(1,2)` in $\overline{C_5^{\boxtimes 2}}$.
4. **Exact pure-`Init` rational checks (`QRaw`):**
   - `F5_polar_KL` saturation point (`κ=0.05`): `f(C7)=3, f(Cbar7)=7/3, f(C7^2)=10, f(C7^2.compl)=49/10`, exact ratio product `(10/9)*(9/10) = 1`, `49/10 < 49/9`, `9 < 10`.
   - `F5_polar_KL` (`κ=0.0005`) rational bracket inequalities matching `p2_w19/output.json`.
   - `F1` pure-`STAB°` `C_5^2` excess `5/4 > 1`.

## Exact Note on Assignment Notation
The exact equality $(f(C_7^{\boxtimes 2})/f(C_7)^2)(f(\overline{C_7^{\boxtimes 2}})/f(\overline{C_7})^2)=1$ holds unconditionally for the **complement of the strong product** $\overline{C_7^{\boxtimes 2}} = \overline{C_7} * \overline{C_7}$ (matching what `p2_w19/script.py` lines 811–813 actually computes via `f_c7bar_sq = 49 * c_72`). For the **strong product of complements** $\overline{C_7}^{\boxtimes 2}$, the exact statement for polar-paired co-homomorphism-monotone functionals is the inequality $\ge 1$, which still forces $f(C_7^{\boxtimes 2}) > f(C_7)^2$ whenever $f(\overline{C_7}^{\boxtimes 2}) < f(\overline{C_7})^2$.

## Files
- `../staging/Bucket36PolarRecip.lean` — standalone pure `Init`-only Lean 4.32.2 proof
- `script.py` — compiles & audits Lean axioms, runs exact `Fraction` and graph cross-checks
- `output.json` — structured verification output
- `lean_check.log` — raw Lean compiler + `#print axioms` output
- `submission.json` — tournament submission record
