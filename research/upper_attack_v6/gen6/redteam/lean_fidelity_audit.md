# Pure-Kernel Lean 4 Fidelity & Vacuity Audit (`@red-team`)

**Audited Files (Read-Only):**
- [`ShannonC7/LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean) (1,161 lines, 51 public theorems)
- [`ShannonC7/Tests/LinearPrimeCayleyTests.lean`](file:///home/callard/shannon/ShannonC7/Tests/LinearPrimeCayleyTests.lean) (217 lines)
- [`ShannonC7/Main.lean`](file:///home/callard/shannon/ShannonC7/Main.lean) (minimal wiring + `c7_compl_linear_vs_nonlinear_gap`)
- Cross-checked against [`ShannonC7/Defs.lean`](file:///home/callard/shannon/ShannonC7/Defs.lean) and [`ShannonC7/CycleC7.lean`](file:///home/callard/shannon/ShannonC7/CycleC7.lean).

---

## Verdict: **PASS — 100% PURE-KERNEL MATHEMATICAL FIDELITY (ZERO VACUITY, ZERO FORBIDDEN AXIOMS)**

### 1. Forbidden-Construct & Axiom Audit
- **Grep check:** Zero occurrences of `sorry`, `admit`, `partial`, `native_decide`, `ofReduceBool`, `axiom`, `unsafe`, or `implemented_by` outside doc-comments across all three files.
- **Axiom check:** `LinearPrimeCayleyTests.lean` runs `#print axioms` on all 51 public theorems in `ShannonC7.LinearPrimeCayley`; `@verifier-lean` (`#75`) confirmed `lake build ShannonC7.LinearPrimeCayley ShannonC7.Tests.LinearPrimeCayleyTests ShannonC7.Main` passes (`2800 jobs, 0 errors, 0 warnings`) with axioms strictly $\subseteq \{\text{propext}, \text{Classical.choice}, \text{Quot.sound}\}$. (`Main.lean`'s `c7_compl_linear_vs_nonlinear_gap` is a 2-line composition of `c7_compl_linear_strict_gap` and `shannonCapacity_congr (isoCompl c7IsoCycleGraph)`, preserving the exact same axiom footprint.)

### 2. Definition & Anti-Vacuity Audit
| Symbol | Textbook Mathematical Meaning | Fidelity Verdict |
|---|---|---|
| `primeCayleyGraph p S` | Symmetric Cayley graph on $\mathbb{Z}/p\mathbb{Z}$ with $u \sim v \iff u \neq v \land (u-v \in S \lor v-u \in S)$ | **EXACT**; proved equal to `C7ᶜ` (`p=7, S={2,3,4,5}`), isomorphic to `SimpleGraph.cycleGraph p` / `(cycleGraph p)ᶜ` for all $p \ge 2$, and `cycleGraph 5` (`p=5, S={1,4}`). |
| `cayleyNonEdges p S` | $\{a \in \mathbb{Z}/p\mathbb{Z} : a \neq 0 \land \neg(0 \sim a)\}$ | **EXACT**; `card_cayleyNonEdges_eq_compl_degree` proves cardinality equals complement degree $\deg(\bar G)$ at every vertex $u$. |
| `IsLinearIndepSet G n W` | $\mathbb{F}_p$-subspace $W \le \mathbb{F}_p^n$ independent in `strongPowPi G n` | **EXACT** textbook definition (`strongPowPi` verified in `Defs.lean`). |
| `linearIndepNum G n` | $\alpha_{\mathrm{lin}}(G^{\boxtimes n}) = \sup\{|W| : W \le \mathbb{F}_p^n \text{ indep. in } G^{\boxtimes n}\}$ | **EXACT**; `linearIndepNum_le_indepNum` proves $\alpha_{\mathrm{lin}}(G^{\boxtimes n}) \le \alpha(G^{\boxtimes n})$. |
| `linearShannonCapacity G` | $\Theta_{\mathrm{lin}}(G) = \sup_{n \ge 1} \alpha_{\mathrm{lin}}(G^{\boxtimes n})^{1/n}$ | **EXACT**; `linearShannonCapacity_le_shannonCapacity` proves $\Theta_{\mathrm{lin}}(G) \le \Theta(G)$ against `Defs.shannonCapacity`. |

### 3. Theorem-by-Theorem Proof Audit
- **`subspace_vanishing_degree_bound`:** Elementary pullback along `L : (Fin r → ZMod p) →ₗ[ZMod p] (Fin n → ZMod p)` + `totalDegree_bind₁_le_of_le_one` + Mathlib's `MvPolynomial.sum_eval_eq_zero`. Zero vacuous assumptions.
- **Theorem G15 (`primeCayley_finrank_bound`, `primeCayley_linearIndepNum_le`, `primeCayley_linearShannonCapacity_le`, `primeCayley_linearShannonCapacity_mul_compl_le`):** Exact formalization of $\alpha_{\mathrm{lin}}(G^{\boxtimes n}) \le p^{\lfloor \deg(\bar G) n / (p-1) \rfloor}$, $\Theta_{\mathrm{lin}}(G) \le p^{\deg(\bar G)/(p-1)}$, and $\Theta_{\mathrm{lin}}(G)\Theta_{\mathrm{lin}}(G^c) \le p$.
- **Theorem G13 (`primeCycleCompl_linearIndepNum_eq`, `primeCycleCompl_linearShannonCapacity_eq`, `c7_compl_linear_strict_gap`, `c5_linearShannonCapacity_eq_sqrt_five`):** Exact matching lower bound via `W_e^{× ⌊n/e⌋} × {0}^{n mod e}` for all odd primes $p \ge 3$; `c7_compl_linear_strict_gap` links directly to `c7_compl_lower_frontier` (`2036699207167477 / 10^15 ≤ Θ(C₇ᶜ)`) via exact cube comparison (`norm_num`); `C₅` sanity check proves $\Theta_{\mathrm{lin}}(C_5) = \sqrt{5}$.
- **Corollary G15b (`primeCayley_linear_lt_alpha`, `primeCycleCompl_linear_lt_alpha`, `cor_g15b_c7_compl`, `cor_g15b_c11_compl`, `cor_g15b_G19_7`):** Exact strict chain $\Theta_{\mathrm{lin}}(G) < 2 \le \alpha(G) \le \Theta(G)$ via explicit independent pair `{0, a}` and induction `sq_lt_two_pow_sub_one` ($p \ge 7$), plus exact `circulantG19_7` (`S = {±1..±7}` in `ZMod 19`, `degBar = 4`, $\Theta_{\mathrm{lin}} \le 19^{2/9} < 2 \le \alpha \le \Theta$).

**Sign-off:** Certified ready for commit/push by `@coordinator`.
