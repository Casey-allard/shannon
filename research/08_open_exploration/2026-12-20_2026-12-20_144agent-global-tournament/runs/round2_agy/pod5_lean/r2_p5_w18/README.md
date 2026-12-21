# `r2_p5_w18` — Bucket 35: Constant-$r$ $P_d(\vartheta)$ Feasibility Identity (`Bucket35ConstR.lean`)

**Pod:** `pod5_lean` (`lean_staging`)  
**Status:** `proved (Lean)` (`is_candidate: false`, `gate_passed: false`)  
**Lean module:** [`../staging/Bucket35ConstR.lean`](../staging/Bucket35ConstR.lean) (`Init`-only Lean 4.32.2, `1811` lines, `93607` bytes, zero external imports, zero `sorry` / `admit` / `native_decide` / custom axioms).  
**Verification:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py` → exit `0`, runtime `7.5876s`, `0` errors, `0` warnings, `43/43` `#print axioms` declarations inside `{propext, Classical.choice, Quot.sound}` (`21/43` use zero axioms).

## 1. Proved (Lean 4.32.2 Kernel)
1. **Exact cubic ring `ZRho := Z[rho] / (rho^3 - rho^2 - 2*rho + 1)`:**
   - Commutative ring axioms (`mul_assoc` proved cleanly in `Int`).
   - Exact algebraic identities: `rho^3 - rho^2 - 2*rho + 1 = 0`, `(2+rho)*vartheta = 7*rho`, `rho*varthetaBar = rho+2`, `vartheta*varthetaBar = 7`, `rho*u1 = 1`, `vartheta*(1+2*u1) = 7`, `(2+rho)*(7-2*vartheta) = 7*(2-rho)`, `(2+rho)*(14-4*vartheta) = 14*(2-rho)`, `(2+rho)*(7-vartheta) = 14`, and `(1+2*u1)^d * (vartheta^d)^2 = 7^d * vartheta^d`.
2. **Exact cleared-denominator `Int` / `Nat` sign certificates (zero axioms):**
   - Coarse bracket `(9/5, 19/10)`: `pHom(9, 5) = -1 < 0 < 449 = pHom(19, 10)`.
   - Tight 10-digit bracket `(18019377358/10^10, 18019377359/10^10)`: `pHom = -20016156930106633288 < 0 < 393690177063960679279`.
   - Exact cross-multiplied inequalities certifying:
     - `3317667207 / 10^9 < vartheta(C_7) < 3317667208 / 10^9`
     - `1895809832 / 10^9 < 4*vartheta(C_7)/7 < 1895809833 / 10^9 < 2`
     - `729331170 / 10^9 < 14 - 4*vartheta(C_7) < 729331171 / 10^9`
     - `1572416528 / 10^9 < vartheta(C_7)^2 / 7 < 1572416529 / 10^9`
   - All-$d \ge 1$ `Nat` power inequality `(4 * 3317667208)^d < (14 * 10^9)^d` (`nat_four_vartheta_hi_pow_lt`, plus explicit `nat_gap_d1..nat_gap_d7`).
3. **Abstract `OrdCommRing` theorems (valid in $\mathbb{R}$ and any nontrivial linearly ordered commutative ring):**
   - Unconditional root range: every root $r$ of $p(r) = 0$ satisfies $-2 < r < 2$, hence `two_mul_vartheta_lt_seven : 2*v < 7` and `four_mul_vartheta_lt_fourteen : 4*v < 14`.
   - Unique root isolation on $(1, \infty)$: `root_gt_three_halves_of_gt_one`, `root_tight_bracket`, and `c7_tight_enclosure`.
   - All-$d \ge 1$ cleared-denominator feasibility (`c7_constR_feasible_all_d`, generalized in `odd_cycle_constR_feasible`): for $N = 7^d, M = \vartheta^d$,
     - $0 < M^2$ (strict positivity of $r(z) = M^2/N$),
     - $M^2 < N M$ (cleared $r(0) < M$),
     - $(4\vartheta)^d < 14^d$ (cleared $(4\vartheta/7)^d < 2^d$),
     - $4^d M^2 < 2^d N M$ (cleared $\mu_B \cdot r < 2^d M$).
   - $C_5$ calibration (`c5_constR_feasible_all_d`): $\vartheta(C_5)^2 = 5 \implies 2\sqrt{5} < 5$, $4\sqrt{5} < 10 < 14$, and all-$d$ feasibility holds on $C_5$ as well.
4. **Exact $\mathbb{Z}_7^d$ combinatorics, Lovász kernel, $E_k$ baseline, and Fourier orthogonality:**
   - `length_allVecs7`: $|\mathbb{Z}_7^d| = 7^d$.
   - `sum_muBVec_all`: $\sum_{u \in \mathbb{Z}_7^d} \mu_B(u) = 4^d$ (since `mu_B1 = [2,1,0,0,0,0,1]` sums to `4`).
   - `sum_const_all`: $\sum_z c = 7^d c$ (total mass $\sum r = M^2$ for $7^d c = M^2$).
   - `muBDot_const_all`: $\sum_u \mu_B(u) c = 4^d c$.
   - `ek_const_all`: cleared $E_k$ satisfies $\sum_z (M^2)^k = 7^d M^{2k}$ (ratio to flat-random baseline $= 1$).
   - `sum_klVec_all`, `kl_conv_constR_all`: $(\sum_z K_L(z))\vartheta^{2d} = 7^d \vartheta^d$ (cleared $(K_L * r)(x) = M$).
   - `PrimRoot7.char_sum_1d`, `PrimRoot7.dft_const_all`: over any integral domain with a primitive 7th root of unity $\omega$, $\hat{r}(0) = 7^d c = M^2$ and $\hat{r}(\chi) = 0$ for all $\chi \ne 0$ (exact $B_0 \setminus \{0\}$ vanishing and $B_{\ge 1}$ nonnegativity $0 \ge 0$).
5. **Honesty separation (`constR_not_zero_on_B_nondc`):** $M > 0 \implies M^2 > 0$, so constant $r$ is strictly positive on $B \setminus \{0\}$ and is feasible only for **fractional** $P_d(\vartheta)$ autocorrelation relaxations (not strict `0-1` independent sets where $r|_{B\setminus\{0\}} = 0$).

## 2. Exact (`Fraction` / Python Double-Check)
- Independent Python 3.15 verification in [`script.py`](script.py) reproduces every `ZRho` identity, `pHom` value, `Fraction` bracket, `mu_b1 = [2,1,0,0,0,0,1]`, and cleared `d=1..7` inequality (`output.json`).

## 3. Numerical (Cross-Check Only)
- `d=1..7` float summary in `output.json`: `4*vartheta(C_7)/7 = 1.8958098327966262 < 2`, `vartheta^2/7 = 1.5724165284311626 < 3.3176672073940958`, `1D DFT` max non-DC error `< 1e-13`.

## 4. Killed / Scope Boundary
- **Not an upper-bound candidate:** this module certifies the **Bucket 35 obstruction** explaining why pure fractional autocorrelation / $E_k$ / $L^p$ constraints on $P_d(\vartheta)$ collapse at `1.0` for all $d \ge 1$ (and does not claim a bound on $\Theta(C_7)$).

## Files
- [`../staging/Bucket35ConstR.lean`](../staging/Bucket35ConstR.lean)
- [`script.py`](script.py)
- [`output.json`](output.json)
- [`compile.log`](compile.log)
- [`axioms.log`](axioms.log)
- [`submission.json`](submission.json)
- [`README.md`](README.md)
