# `p5_w07` — Pyramid Cap Reduction on $C_7$ (Pure Lean 4.32.2)

Standalone pure Lean 4.32.2 formalization (core `Init` only, zero external imports, zero `sorry`, zero `admit`, zero `native_decide`, zero compiler warnings) of the exact algebraic pyramid-cap lemma on $C_7$ (`MASTER_OBSTRUCTION_MAP_2026-12-20.md` §5 Target (b)).

Canonical staging module: [../staging/PyramidCapC7.lean](../staging/PyramidCapC7.lean)  
Local copy: [PyramidCapC7.lean](PyramidCapC7.lean)  
Compile & `#print axioms` log: [compile_log.txt](compile_log.txt)

## What Is Proved (`proved (Lean)`)

All 21 exported declarations compile cleanly with Lean 4.32.2 (`exit 0`, zero warnings) and depend strictly on standard axioms (`[propext, Quot.sound]` for the combinatorial lemmas; `[propext, Classical.choice, Quot.sound]` for the rational-order lemmas):

1. **Combinatorics of $C_7$:**
   - `indep_card_le_three`: edge-packing proof that every independent set of $C_7$ has cardinality `<= 3`.
   - `indep_subset_indep3`: every independent set of $C_7$ is contained in at least one of the 7 maximal size-3 sets $I_k = \{k+2, k+4, k+6\} \bmod 7$ (verified over all 128 bitmasks inside the kernel via `decide`, zero `native_decide`).
   - `alphaW_spec`: exactness of $\alpha(C_7, w) = \max_{k \in \operatorname{Fin} 7} w(I_k)$ for all $w \in \mathbb{Q}_{\ge 0}^7$.
2. **Pyramid-Cap Lemma (Exact & Domination Forms):**
   - `weightOf_eq_lincomb`: `weightOf a b = a * 1_7 + sum b_i * (e_i + e_{i+1})`.
   - `indepWeight_pyramid_le` and `alphaW_pyramid_le`: for $a \ge 0, b_i \ge 0$, every independent set satisfies $w(S) \le 3a + \sum b_i$, hence $\alpha(C_7, w) \le 3a + \sum b_i$.
   - `alphaW_pyramid_le_of_dom`: monotone domination form ($w \le \text{weightOf } a\, b$).
   - `alphaW_pyramid_eq` and `alphaW_pyramid_eq_of_min_zero`: exact identity $\alpha(C_7, \text{weightOf } a\, b) = 3a + \sum b_i - \min_i b_i$, attaining equality when $\min_i b_i = 0$.
3. **Canonical Inversion, Uniqueness, and $\operatorname{STAB}(C_7)^\circ$ Converse:**
   - `weightOf_canon_eq`, `canonA_eq`, `min7_canonB_eq_zero`, `pyramid_bound_eq_alphaW`: exact inversion $S_k(w) = \sum w_j - 2 w(I_k)$, $a = \min_k S_k(w) = \sum w_j - 2 \alpha(C_7, w)$, $b_k = (S_k(w) - a)/2 \ge 0$ with $\min_k b_k = 0$ and $3a + \sum b_i = \alpha(C_7, w)$.
   - `pyramid_decomp_unique`: if $w = \text{weightOf } a\, b$, then $\text{canonA } w = a + 2 \min b$ and $b_k = \text{canonB } w\, k + \min b$.
   - `pyramid_cap_exists_of_sum_ge_two`: every $w$ with $\alpha(C_7, w) \le 1$ and $\sum w_j \ge 2$ decomposes as $w = \text{weightOf } a\, b$ with $a \ge 0$, $b_i \ge 0$, $\min b_i = 0$, $3a + \sum b_i \le 1$, and $\sum w_j - 2 \le a$.
   - `pyramid_cap_base_eq_clique`: on $\sum w_j = 2, \alpha(C_7, w) = 1$, $a = 0$, $\sum b_i = 1$, so $w \in \operatorname{CLIQUE}(C_7)$.
4. **Linear Subadditivity & Pyramid Corner Survival:**
   - `phi_pyramid_subadd` and `alpha_le_phi_pyramid`: for any `WeightedC7Functional` ($\phi \ge \alpha$, subadditive, positively subhomogeneous, $\phi(e_i + e_{i+1}) \le 1$), $\alpha(C_7, w) \le \phi(w) \le a \phi(\mathbf{1}_7) + \sum b_i$.
   - `pyramid_corner_valid`: if $r_0 \ge 0$ and $r_0 \phi(\mathbf{1}_7) \le 1$, every $b = \lambda (r_0 \mathbf{1}_7) + \sum \mu_i (e_i + e_{i+1})$ ($\lambda, \mu_i \ge 0, \lambda + \sum \mu_i \le 1$) satisfies $\phi(b) \le 1$ and $\alpha(C_7, b) \le 1$.
   - `pyramid_sum_le`: when $7 r_0 \ge 2$, every such $b$ obeys $\sum b_j \le 7 r_0$.
   - `alphaFunctional`: concrete `WeightedC7Functional` instance for $\alpha(C_7, \cdot)$ with $\phi(\mathbf{1}_7) = 3$.
   - `pyramid_in_antiBlocking` and `pyramid_tensor_survival`: any anti-blocking body containing $r_0 \mathbf{1}_7$ and all 7 edges contains $K(r_0)$, and any $d$-fold Kronecker-closed body family contains all tensor products from $K(r_0)$.

## What Is Only Numerical

[script.py](script.py) / [output.json](output.json) provides a small exact-rational (`fractions.Fraction`) cross-check on 6 representative weight vectors and prints the floating-point reference sums $7 r_0$ at $r_0 = 1/\vartheta(C_7) \approx 0.301417$ ($7 r_0 \approx 2.109916$) and $r_0 = 1/3.258840066218353 \approx 0.306858$ ($7 r_0 \approx 2.148003$).

## What Is Not Claimed / Relation to Closed Buckets

This module formalizes a **supporting structural reduction** for Map §5 Target (b), **not** a new upper bound candidate beating $\vartheta(C_7) = 3.3176672073940954$. Constructing a global $\otimes$-closed anti-blocking corner containing $r_0 \mathbf{1}_7$ with $r_0 > 1/\vartheta(C_7)$ that survives all cross-graph pinches (especially the diagonal $\Delta$ of $C_7 \boxtimes \overline{C_7}$) remains open.
