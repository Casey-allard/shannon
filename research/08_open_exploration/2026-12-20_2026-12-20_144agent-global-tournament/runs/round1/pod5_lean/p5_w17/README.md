# p5_w17 — Bucket 23: Weyl + Haemers Schatten-$p$ Lock $\ge n/2$

Standalone pure Lean 4.32.2 (`Init` only; zero external imports, zero `sorry`, zero `admit`, zero `native_decide`) formalization of the finite-sequence inequalities underlying **Bucket 23** (`MASTER_OBSTRUCTION_MAP_2026-12-20.md`, non-convex Schatten-$p$ quasi-norms on $k$-block Haemers fitting matrices).

- **Lean module:** [`../staging/Bucket23SchattenLock.lean`](../staging/Bucket23SchattenLock.lean)
- **Verification script:** [`script.py`](script.py)
- **Compile & axiom log:** [`compile_axiom.log`](compile_axiom.log)
- **Structured output:** [`output.json`](output.json)

## Status: `proved (Lean)` (Closed Obstruction Bucket — Not a Candidate)

Bucket 23 is **closed** (and depends on Bucket 16 fractional Haemers rank). This module formalizes the exact locking inequalities and is **not** a new upper-bound candidate (`is_candidate: false`, `gate_passed: false`).

## What Is Proved in Pure Lean 4.32.2

For any finite sequence of nonnegative weights (representing singular values $\sigma_1, \dots, \sigma_r$ of a $k$-block fitting matrix $A$) satisfying Weyl's trace bound $\sum w_j \ge n$ (or $nk$) and Haemers' rank bound $\#\{w_j > 0\} \ge \lceil n/2 \rceil$:

1. **$p = 1$ Weyl trace lock (`Nat` & `Q`):** $\sum w_j \ge n \implies 2\sum w_j \ge n$ (and normalized $k$-block $nk \le 2\sum w_j$); plus the discrete triangle inequality $\left|\sum d_j\right| \le \sum |d_j|$ (`natAbs_sumInt_le_sumNatAbs`).
2. **$p = 0$ Haemers rank lock (`Nat` & `Q`):** $\#\{w_j > 0\} \ge \lceil n/2 \rceil \implies 2 \cdot \#\{w_j > 0\} \ge n$ ($C_7$: $4 > 7/2$; $C_5$: $3 > 5/2$).
3. **$p = 1/q$ Schatten quasi-norm lock (all integers $q \ge 1$, incl. $p = 1/2$, `Nat` & `Q`):** using the root-free substitution $w_j = s_j^q$ ($s_j \ge 0$), $\sum s_j^q \le (\sum s_j)^q$, so $\sum s_j^q \ge nk \implies (\sum s_j)^q \ge nk > nk/2$. For $p = 1/2$, $\|A\|_{S_{1/2}} = (\sum \sqrt{\sigma_j})^2 \ge nk$ ($C_7$: $\ge 7 > 7/2$).
4. **Un-squared $p = 1/2$ power-sum locks under extra spectral hypotheses (`Nat`):**
   - **Unit lower bound / integer weights** ($0 < s_j \implies 1 \le s_j$): $\sum s_j \ge \lceil n/2 \rceil \implies 2\sum s_j \ge n$.
   - **Spectral cap** ($s_j^2 \le M$, i.e. $\sigma_j \le M$): $(\sum s_j^2)^2 \le M (\sum s_j)^2$. For $M = 4$ ($\sigma_{\max} \le 4$), $2\sum s_j \ge nk$ ($\sum\sqrt{\sigma_j}/k \ge n/2$). For $M = 2$ (matching `exp124` $k=2$, 7 singular values $\approx 2$), $\sum\sqrt{\sigma_j}/2 \ge 7/\sqrt{2} \approx 4.9497$.
   - **General $p = 1/q$ spectral cap** ($s_j \le B$): $\sum s_j^q \le B^{q-1}\sum s_j$.
   - **Uniform-weight bound** ($r$ equal entries $s$, $rs^2 \ge n$, $2r \ge n$): $2(rs) \ge n$.
5. **Cauchy–Schwarz $p = 2$ Frobenius bound (`Nat`):** $(\sum w_j)^2 \le r \sum w_j^2$.
6. **Strict separation from $\vartheta(C_7)$ (`Q`):** `33176672073940955 / 10^16 < 7/2`, so the locked bound $7/2 = 3.5$ strictly exceeds $\vartheta(C_7) \approx 3.3176672073940954$.
7. **Master bundle (`bucket23_master_lock`):** packages the locks together cleanly.

## Exact Rational Caveat (Proved Refutation of Over-Strong Un-Squared Form)

For the **un-squared** $p = 1/2$ power sum $\sum \sqrt{w_j}$ on an arbitrary positive sequence obeying **only** Weyl ($\sum w_j \ge n$) and rank ($\#\{w_j > 0\} \ge \lceil n/2 \rceil$), the bound $\ge n/2$ is **false**:

- **`C_7` (`c7Counterexample`):** $s = [27/10, 1/10, 1/10, 1/10]$, $w_j = s_j^2$: $r = 4 = \lceil 7/2 \rceil$, $\sum w_j = 732/100 \ge 7$, yet $\sum \sqrt{w_j} = 3 < 7/2$ (while the quasi-norm $(\sum \sqrt{w_j})^2 = 9 \ge 7$).
- **`C_5` (`c5Counterexample`):** $s = [9/4, 1/16, 1/16]$, $w_j = s_j^2$: $r = 3 = \lceil 5/2 \rceil$, $\sum w_j = 1298/256 \ge 5$, yet $\sum \sqrt{w_j} = 19/8 = 2.375 < 5/2$ (while $(\sum \sqrt{w_j})^2 = 361/64 \ge 5$).

Thus Weyl + Haemers unconditionally locks the **quasi-norm** $\|A\|_{S_{1/q}} \ge nk$ (and rank $\ge \lceil nk/2 \rceil$), while locking the un-squared sum $\sum \sigma_j^{1/2}/k \ge n/2$ requires an extra constraint (such as $\sigma_{\max} \le 4$ or $\sigma_j \ge 1$ on the support).

## Only Numerical (Non-Lean) Context

- `output.json` also records `exp124`-style numerical reference points for $C_7$: $k=2$ cap-2 bound $7/\sqrt{2} \approx 4.949747$, and rank-4 block-diagonal $\operatorname{diag}(J_2, J_2, J_2, 1)$ sums $\sum \sigma_j^{0.5} = 3\sqrt{2}+1 \approx 5.242641$ and $\sum \sigma_j^{0.2} = 3\cdot 2^{0.2}+1 \approx 4.446095$.

## What Was Killed

- All **Bucket 23** non-convex Schatten-$p$ quasi-norm bounds on Haemers fitting matrices remain locked $\ge n/2 = 3.5 > \vartheta(C_7)$ (and the un-squared $p=1/2$ claim from Weyl + rank alone is refuted by exact rational witnesses).

## Axioms

All 23 audited theorems compile cleanly under Lean 4.32.2 with exit code `0` and depend only on standard axioms (`propext`, `Quot.sound`, and `Classical.choice` where `omega` invokes it). Zero `sorryAx`.
