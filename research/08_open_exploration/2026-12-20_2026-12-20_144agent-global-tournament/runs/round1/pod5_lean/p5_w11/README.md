# p5_w11 — Bucket 27 Exact `(3/7)^d` Local-Conditioning Decay Theorem

## What Is Proved (Standalone Pure Lean 4.32.2)

Canonical module: [`../staging/LocalConditioningDecay.lean`](../staging/LocalConditioningDecay.lean)
Compiler/axiom log: [`compile_and_verify.log`](compile_and_verify.log)

- **Zero external imports** (pure core/`Init` only — no Mathlib, no `.lake/`).
- **Zero `sorry`, zero warnings, zero errors, zero `Classical.choice`.**
- Verified by `/opt/homebrew/bin/lean` (4.32.2); `#print axioms` reports only `[propext]`, `[propext, Quot.sound]`, or no axioms (`rem_k2_d7`, `rem_k3_d7`).

### Key Formalized Theorems

1. **$C_7$ Geometry & $P_4$ Non-Neighborhood:**
   - `c7_closedNbr_card`: $|N[u]| = 3$ for every $u \in \text{Fin } 7$.
   - `c7_nonClosedNbr_card`: $|V(C_7) \setminus N[u]| = 4$.
   - `c7_nonNbrZero_is_P4`: $V(C_7) \setminus N[0] = \{2,3,4,5\}$ induces $P_4$.
   - Cyclic shift vertex-transitivity (`shift7_preserves_c7ClosedAdj`, `shift7_inverse`).
2. **Strong Power $C_7^{\boxtimes d}$ (`Vert7 d`):**
   - `closedAdj_iff_coordwise`: exact equivalence with coordinate-wise closed adjacency on `Fin d → Fin 7`.
   - `shiftVert_preserves_closedAdj`, `shiftVert_inverse`: vertex-transitivity on $C_7^{\boxtimes d}$.
   - `length_allVert7`, `nodup_allVert7`, `mem_allVert7`: complete duplicate-free list of length $7^d$.
   - `length_closedNbrList`, `nodup_closedNbrList`, `mem_closedNbrList_iff`, `closedNbr_filter_length`: $|N[x]| = 3^d$ for every $x \in V(C_7^{\boxtimes d})$.
3. **Deleting $k - 1$ Closed Neighborhoods:**
   - `length_union_closedNbr_le`: $|\bigcup_{x \in S} N[x]| \le |S| \cdot 3^d$.
   - `remaining_after_k_minus_1_nat` & `remaining_after_k_minus_1_int`: $|V_{\mathrm{rem}}(S)| \ge 7^d - (k-1)\cdot 3^d$ whenever $|S| \le k - 1$.
   - `remaining_single_zero_eq`: exact equality $|V_{\mathrm{rem}}(\{0\})| = 7^d - 3^d$ for $k = 2$.
4. **Cleared-Denominator Fraction & Exact Asymptotic Convergence:**
   - `remaining_fraction_sandwich`: $\text{remNumer}(k,d)\cdot B \le |V_{\mathrm{rem}}(S)|\cdot B \le 7^d \cdot B$ for all $B \ge 0$, where $\text{remNumer}(k,d) = 7^d - (k-1)\cdot 3^d$.
   - `remNumer_ratio_strict_mono`: strictly increasing in $d$ for every $k \ge 2$.
   - `fixed_k_decay_lt`: explicit $D = (k-1)q + 1$ such that $(k-1)\cdot 3^d \cdot q < p \cdot 7^d$ for all $d \ge D$ ($p > 0$).
   - `fixed_k_fraction_tendsto_one` & `fixed_k_hierarchy_ratio_tendsto_one`: exact $\varepsilon$-$D$ proof (no `Real` or `log`) that $1 - p/q < r(d)/B(d) \le 1$ for all $d \ge D$ whenever $1 - (k-1)(3/7)^d \le r(d)/B(d) \le 1$.
   - `fixed_k_beats_any_sub_theta_rate`: for every fixed $k$ and every $0 < a < b$, there exists $D$ such that $(b-a)^d \cdot 7^d < (7^d - (k-1)3^d)\cdot b^d$ for all $d \ge D$ — so no fixed-level-$k$ local-conditioning bound can prove $\Theta(C_7) \le \rho$ for any $\rho < \vartheta(C_7)$.
   - `vartheta_sub_bound_from_remaining`: exact algebraic bridge from vertex-transitive induced-subgraph averaging to the cleared-denominator lower bound.
5. **Exact Finite-Dimension Certificates (`d = 1..7`):**
   - `k = 2`: `4/7, 40/49, 316/343, 2320/2401, 16564/16807, 116920/117649, 821356/823543`.
   - `k = 3`: `1/7, 31/49, 289/343, 2239/2401, 16321/16807, 116191/117649, 819169/823543`.
   - `k = 4`: `-2/7, 22/49, 262/343, 2158/2401` (sharp positivity threshold `d ≥ 2` proved in `sharp_pos_k4`).

## Numerical Cross-Check (`script.py` → `output.json`)

- Independently brute-forces $C_7^{\boxtimes d}$ ($d = 1, 2, 3$) confirming $|N[0]| = 3^d$ and pair deletions.
- Confirms Bucket 27 Erratum E1 (`(1 - (3/7)^d) * vartheta(C_7)^d`):
  - `d = 2`: `8.985237`
  - `d = 3`: `33.642745`
  - `d = 4`: `117.065010`

## Scope & Closed-Bucket Accounting

- **Closest bucket:** Bucket 27 (Fixed-Level Terwilliger / Lasserre-$k$ Hierarchy).
- **Status:** `proved (Lean)` — formalizes the exact asymptotic kill / obstruction mechanism; NOT a new upper-bound candidate (`is_candidate: false`, `gate_passed: false`).
- **What is NOT proved in Lean here:** The SDP-specific vertex-transitivity inequality $\vartheta(H) \ge \frac{|V(H)|}{|V(G)|}\vartheta(G)$ itself (which requires SDP/real-number machinery) is taken as the explicit hypothesis `havg` of `vartheta_sub_bound_from_remaining` and `hLB`/`hUB` of `fixed_k_hierarchy_ratio_tendsto_one`; every combinatorial, cardinality, union-bound, cleared-denominator, monotonicity, and $\varepsilon$-$D$ asymptotic step is fully kernel-verified in pure Lean 4.32.2.
