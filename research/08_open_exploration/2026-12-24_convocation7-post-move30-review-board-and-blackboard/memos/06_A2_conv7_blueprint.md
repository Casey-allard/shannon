# Chair A2 — Chief Synthesis & Blueprint (`Convocation 7`, Post-Move-30)

- **Chair:** A2 (Chief Synthesis & Blueprint Architect)
- **Date:** 2026-12-24
- **Certified Corridor (unchanged — both `<` and `=` remain open):**
  - Lean 4 pure-kernel LB: `3.258840066218353` (`ShannonC7/Main.lean`, 74 files, 20,010 thms, `0 sorry`)
  - Audited `d = 700` `C23` LB: `3.2588407547461085` (Cycle24A local `3.2588407547489267`)
  - Lovász $\vartheta$ UB: `3.3176672073940954` ($\overline\vartheta_7 = 2.109916264437976\dots$; $F_0 = 1.5724165\dots$; $u_1 = 0.554958132$; log-gap `0.0178903522`)
- **A1 Override Rule (strictly enforced):** **Chair A1's independent zero-shared-code probes ([`checks/a1_conv7_probes.json`](../checks/a1_conv7_probes.json), `112.33 s`, exit `0`, `-B -W error`) override every Round 1 memo claim where they disagree.** Every kill (`T4-2`, Move 30B non-triviality + PSD-order escape, `T1-1` `k = 2` `S_2` cancellation, `T1-2` 1-coord marginal relaxation), typo (`T3-1` `7^{-r/3}` vs `7^{-2r/3}`, `T4-1` Step 3 missing `(vt_7/7)^n`), normalization note (`BT-Parseval` `W_Z(0) = F_0^r`, `H_9` `max(X_0[u], 0)`), algebraic tightening (`T2-1a` `C_2 <= 3/2`), and `C_5^4` nonlinear keyed-flat counterexample (`E_add/M^3 = 0.360000`) is enforced verbatim below.

---

## 1. Executive Synthesis

### 1.1 What Convocation 7 Actually Proved (6 Verified Bonus & Supporting Theorems)

| ID | Result | Exact Statement / Verified Bound | Probe Receipt (`a1_conv7_probes.json`) |
|---|---|---|---|
| **`Prop T1-0 == Thm T4-B`** | **Universal Collapse of Move 30B (`Thm 30B-1`)** | For *every* finite graph $H$, $\vartheta'(H) = \vartheta'_{\mathrm{sand}}(H) = \vartheta'_{\mathrm{hsand}}(H) = \vartheta'_{\mathrm{absdom}}(H)$: entrywise $|X_{ij}| \le Z_{ij}$ forces $Z \ge 0$ real, making $Z$ itself a valid Schrijver primal. Dropping entrywise dominance for PSD order (`-Z ⪯ X ⪯ Z`) collapses straight back to $\vartheta(H)$. | `max_diff <= 5.28e-8` across 10 graphs (incl. complex `hsand`, skipped on 27v `G_27`); PSD-order `H_9 = 3.313539`, `P29_12 = 3.306352`. |
| **`Thm BT-Parseval`** | **Exact `BT` Frame Identity (`Theta_lin`)** | For every edge-free $[2r, r]$ linear code $C_M$, $E_+^* = \mathbb{E}[Y_+^2] \ge (1 + \mathbb{E}[Y_-])^2 \ge 1$ and $\mathbb{E}[Y^2] = 1 + \mathrm{Var}(Y) = (F_0^r - 1)(\tilde\mu^\top \widehat{W}_Z \tilde\mu - 1)$, with normalization **`W_Z(0) = F_0^r`** (not `1.0`). | Verified to `<= 5.94e-13` on `R2_MIN` (`2.22e-15`), `BT4_0` (`1.51e-14`), `BT4_best` (`5.55e-15`), `S41_11_ORIG` (`5.94e-13`). |
| **`Thm T3-1a`** | **$r^*(D)$-Defect Eisenstein Bound ($\mathcal{P}_n$)** | For every $[n, k]$ linear code $S \le \mathbb{F}_7^n$ with $B_0$-defect $D(S) = (S \cap B_0)\setminus\{0\}$, $r^*(D(S)) \ge 3k - n$. Immediately yields $\alpha_{\mathrm{lin}}(\overline{C_7}^{\boxtimes n}) = 7^{\lfloor n/3 \rfloor}$ and kills all `|D| = 2` codes (`1.345445 * 7^{-2/3}`) on $[3m+1, m+1]$. *(Threshold typo fixed: **`7^{-r/3}`**, not `7^{-2r/3}`.)* | `|D|=2`: `0.3676777844` (`b0_err = 1.53e-16`), killed by $r^*(D)=1 < 2$; `D_3` (`r*=2`): `0.2672437683 = 0.977927 * 7^{-2/3}` (`b0_err = 4.09e-16`). |
| **`Thm T1-2b`** | **All-$d$ Exclusion of $X_0^{\otimes d}$ from `core_NPA2`** | Fixed-diagonal $\vartheta(G_1 \boxtimes G_2; r_1 \otimes r_2) = \vartheta(G_1; r_1)\vartheta(G_2; r_2)$, and $\vartheta(C_7; r_7) = 2.9964728681$ excludes $X_0^{\otimes d}$ from `core_NPA2(C_7^d)` for all $d \ge 1$ (`<< 3.258840 < 3.317667`). *(Note: `H_9`'s `2.924042` uses implicit `max(X_0[u], 0)` renormalization.)* | Primal = dual `2.9964728681`; `vt(C_7^2; r_7^{ox 2}) = 8.9788496510` (`mult_err = 1.65e-9`); `d=2: Psi_loc = 8.9892 <= 10.8761`. |
| **`T2-1a`** | **All-$n$ Variance-Defect Coherence Bound** | Unconditionally for all $n$, odd $q \ge 5$, and $p \in \mathcal{P}_n$, $\rho_j(p) \le \sqrt{\frac{1}{2} + \frac{9(1 - E_{\mathrm{cond}, j}(p))}{8\Gamma_j^{\mathrm{amp}}(p)}}$ (tightened by A1 from $C_2 \le 2$ to **`C_2 <= 3/2`** via $r/(1+r) \le 1/2$). Forces $\rho_j \le 1/\sqrt{2} = 0.707107$ as $E_{\mathrm{cond}, j} \to 1$. | `15k` random stress max: `Z_5: 1.447214 <= 1 + vt_5/5`, `Z_7: 1.473952 <= 1 + vt_7/7`. Holds on `C5_2_I5, C7_1_p1, C7_2_p2*, C7_3_H3`. |
| **`T2-2a`** | **Exact $u_1$-Tiling Markov Coupling & Entropy Bridge** | $p \in \mathcal{P}_n \iff f = \vartheta^n p \in [0,1],\, K_{u_1}^{\otimes n} f \equiv 1$. Reversible PSD doubly-stochastic $Q$ satisfies $M(p) = \dim\ker(I - S) \le \alpha(C_q^{\boxtimes n})$, $F_n(u_1^2) \ge \mathbb{E}_p[\|w_x\|_2^2] \ge e^{-n(h_2(\varepsilon)+\varepsilon\ln 2)}$, and $H(p)/n - \ln\vartheta = H_Q(Y|X)/n - \varepsilon\ln(1/u_1) \le h_2(\varepsilon) + \varepsilon\ln(2u_1)$. | All identities verified to `<= 7.99e-15`. **`||p||_2^2 <= 7^{-2n/3}` $\implies$ `mu/n >= 0.01947296` for all $n$** (`H_gap >= 0.09801155`). |

*(Plus the exact 3-way collision-energy identity in `T4-1`: $F_0(p) + \vartheta\,\mathrm{off}_0^{(j)}(p) + \mu_j(p) = \vartheta^n \langle p, L_{u_1}^{\otimes n} p\rangle$, verified to `<= 1.11e-16`, and its $p_\alpha$ anti-trap proof exposing why naive continuous $u_1$-face relaxation fails.)*

### 1.2 What Convocation 7 Killed

1. **`T4-2` (`Y_k^{odd}` parity-eliminated Schrijver dual) — `KILLED`:** Strictly loses to the trivial rank-1 linear baseline $Y_k^{\mathrm{lin}} = \vartheta^{(k-1)/k}\vartheta'^{1/k}$ for *every* $k \ge 2$ on `H_9` (`k=2: 3.311543 > 3.311028`, `k=3: 3.313090 > 3.311864`, `k=4: a=1 → 3.341721 > vt(H_9), best_a = 0.0 vs 3.312283`). The `WL-T4-2` escape fails unconditionally: $\min \|A_0\|_{\mathrm{op}} \in [9.4725, 9.5378]$ (`2.86×–2.88× vt(H_9)`) on `H_9`, and `H_12b` is **infeasible** at all gap fractions `5%..99%`.
2. **Move 30B `Thm 30B-1` non-triviality claim & PSD-order escape — `KILLED` (`Prop T1-0 == Thm T4-B`):** Both entrywise sandwich (`|X| <= Z`) and PSD-order dominance (`-Z ⪯ X ⪯ Z`) collapse identically (`vt'` and `vt`, respectively).
3. **`T1-1` `k = 2` single-`F_1` `S_2` cancellation — `KILLED` sub-claim:** Hits exact `2×2` Cauchy–Schwarz lock `S_2[u,u]/alpha^2 == 1.000000000` on all 4 vertices of `{1,4}^2`; `lam_min_Q2^{1/2} = 3.313347` closes only `3.8%` of `vt - vt'`.
4. **`T1-2` 1-coordinate marginal relaxation — `KILLED` sub-claim:** `M_a`-feasible rows on `C_7^2` allow `r_1 + r_6 = 0.285854` and `vt(C_7; bar_r) = 3.31766697 == vt(C_7)` at `k = 11.0`.
5. **`T4-1` raw `E_add/M^3`-based Case B — `KILLED` formulation:** Keyed-flat `C_5^4` gives **`E_add/M^3 = 0.360000`** (`0.36^k -> 0` on tensor powers!) while remaining strictly in $\mathcal{F}_{4k}(0)$ with `max_{xi!=0}|phat|^2 = 1.0` and $\Theta(C_5) = \vartheta(C_5)$. Also caught Step 3 missing `(vt_7/7)^n = 0.473952^n` (`4.45×–41.8×` error).

### 1.3 What Genuinely Survived

- **Clean `SURVIVES` mechanisms (2):**
  1. **`T1-2` (narrowed to full multi-coordinate $\mathcal{V}_d(C_7)$):** Exact **`V_2(C_7) = 10.614924`** (`rt = 3.258055 < 10.633271 = 1 + vt'(Nbar(0)) < 11.006916 = vt(C_7)^2`), holding even with `r_1 = r_6 > 0`!
  2. **`T2-2` (pure one-way reduction):** Exact reversible Markov coupling and entropy bridge converting any proof of `||p||_2^2 <= 7^{-2n/3}` (or `H_gap >= 0.098012`) into `mu/n >= 0.019473 > 0` for all $n$.
- **Live repaired / wounded levers worth targeted Move 31–33 tests (4 + 1 low-priority):**
  - **`T4-1` (repaired):** Exact `off_0^{(j)} = 0` constraint injected into `RLT-3 C_7^{3,4}` (severs `p_2*`'s `off_0 = 0.110624` and `p_2*^2 ⊗ p_1*`'s `0.427644`) + keying-invariant Case B (`max_{xi!=0}|phat|^2`, Gowers $U^3$, coset density) on `C_7^{6,7,8,10}`.
  - **`T2-1b*`:** Nonlinear / non-flat $\mu_7$-phase envelope (`17/17` `C_7^3` attacks failed to beat `H_3 = 0.286208`), still missing a quantitative link to `E_cond < 0.75`.
  - **`T3-1` (`D_3` law, repaired threshold `7^{-r/3}`):** Exact 4-point chiral `0.977927×` witness (`r*=2`) still unrealized in `[7,3]`/`[10,4]`; `r*=3` (`7^{-1} = 1/7 = 0.142857`) completely unsampled.
  - **`T1-1` (`H_9^4` only):** Direct `B_4`-reduced `vt'(H_9^4)^{1/4}` vs `vt(H_9^4 + odd-F_1)^{1/4}` to resolve Paradox 2 scaling.
  - *Low-priority caveat:* **`T3-2`** (`H_9[w + 1_2]` abstract `3.260331` has NO `C_7^5` embedding; `k = 1` switching stalled at `3.0`).

---

## 2. Paradoxes 1–4 Reconciled (Post-Audit Status)

| Paradox | Post-Convocation-7 Status | What Is Closed | What Would Actually Break It |
|---|---|---|---|
| **1. `u_1`-Face Phase-Coherence Wall (`S1`)** | **Sharpened, still open.** `T2-1a` (`C_2 <= 3/2`) rigorously forces `rho_j <= 1/sqrt(2) = 0.707107` as `E_cond -> 1`, `T2-2a` ties `||p||_2^2 <= 7^{-2n/3}` to `mu/n >= 0.019473`, `T4-1` exposes the exact `p_alpha` anti-trap (`F_0 + vt*off_0 + mu_j = 1`), and `T3-1` hits `0.977927×` (`D_3`). | Move 30A `DNN-2`; `PHASE 9` PZ; `|D|=2` linear codes (`Thm T3-1a`); `T2-1a` alone for `E_cond < 0.75` or `1/sqrt(2) > u_1`. | (a) A quantitative `T2-1b*` bound linking `E_cond` to `rho_j <= u_1 - c`; (b) `RLT-3 + off_0^{(j)} = 0` staying bounded `< 1` with clear scaling on `C_7^{3,4}`; (c) **OR** a single `[7,3]`/`[10,4]`/`r*=3` `T3-1` witness exceeding `7^{-r/3}` (permanently refuting `||p||_2^2 <= 7^{-2n/3}`). |
| **2. `H_9 <= C_7` Schrijver Limit & Non-$\vartheta$ Spectrum** | **Single-copy closed; asymptotic `H_9^k` open.** `Prop T1-0 == Thm T4-B` closes *every* single-copy entrywise/PSD-order sandwich. `Prop T1-1a` closes scalar diagonal `tau_1 = vt`. `T4-2` loses to `Y_k^{lin}` for all $k \ge 2$. `H_9^2` `S_2` hits `1.0000` Cauchy–Schwarz lock. | `Thm 30B-1` non-triviality; PSD-order `-Z ⪯ X ⪯ Z`; `tau_1`; uncompensated `Y_k^{odd}`; `k = 2` `S_2` cancellation. | Direct `B_4` measurement of **`vt'(H_9^4)^{1/4}`** & **`vt(H_9^4 + odd-F_1)^{1/4}`**: does `k(vt(H_9) - vt'(H_9^k)^{1/k})` (`0.0050 -> 0.0098 -> 0.0143`) bend to $O(1)$ (`1/k` collapse to `vt(H_9)`) or climb superlinearly? |
| **3. Route B `BT` Wall & Linear vs Unrestricted Gap** | **Fully diagnosed (`Theta_lin` scope ONLY).** `Thm BT-Parseval` (`W_Z(0) = F_0^r`) proves `E_+* >= (1 + E[Y_-])^2 >= 1` and `E[Y^2] = (F_0^r - 1)(tilde_mu^T W_Z tilde_mu - 1)`: `BT` towers expand `|Z| ~ 5.4^r`, driving `Var(Y) -> 0` and `E_+* -> 1`. | `IDel_1..7^joint` (`Thm 24-1`); fixed-degree `core_type_L2` scaling (Conv 6); confusing `E_+* -> 0` with `E_+* -> 1`. | For `Theta_lin`: Toeplitz/banded towers `T_m(S41, B*)` deciding whether `tilde_mu^T W_Z tilde_mu -> 1 + 1/(F_0^r - 1)`. For **unrestricted** $\Theta(C_7)$: `T4-1`'s `F_n(delta_n)` PFR-to-`BT` bridge (Case A) + keying-invariant Case B. |
| **4. Equality / LB & FLT Contradiction Gap** | **Anti-trap established; constructive LB unchanged at `3.258841`.** `T4-1` pins down the exact flat corner $\mathcal{F}_n(\delta_n)$ required by $\Theta(C_7) = \vartheta(C_7)$ (`(vt_7/7)^n`-corrected spectral bound is exponentially tighter!). `T3-2` `H_9[w + 1_2]` (`3.260331`) lacks any `C_7^5` embedding. | Naive continuous `u_1`-face relaxation (`p_alpha` trap); `E_add/M^3`-only Case B (`C_5^4` keyed-flat = `0.36`); abstract `H_9[w]` without explicit `C_7^5` embedding. | **Upper (FLT):** Keying-invariant Case B (`max |phat|^2`, Gowers $U^3$) ruling out flat sets with tiny `B_0` weight + Case A PFR pushing density into linear `BT`. **Lower:** Explicit `H_9[w] ↪ C_7^{d_0}` embedding beating `3.258910` (or `k >= 2` `M_k(H_9)` JSR `> 3.1685`). |

---

## 3. Cross-Chair Conflict & Synergy Matrix

| Pair | Relationship | Reconciled Post-A1 Outcome |
|---|---|---|
| **`T1` (`Prop T1-0`) + `T4` (`Thm T4-B`)** | **Independent Theorem Convergence** | Both independently derived the exact 2-line universal collapse `vt' = vt'_sand = vt'_hsand = vt'_absdom`. A1 verified to `<= 5.28e-8` across 10 graphs and killed the PSD-order escape (`-Z ⪯ X ⪯ Z → vt`). **Closed permanently.** |
| **`T2-2` + `T3-1` + `T4-1`** | **The `||p||_2^2 <= 7^{-2n/3}` Triangle (`S1`)** | `T2-2a` makes `||p||_2^2 <= 7^{-2n/3}` imply `mu/n >= 0.019473` unconditionally (all $n$). `T3-1` stress-tests the exact inequality from the *counterexample* side (`D_3 = 0.977927×`, corrected `7^{-r/3}` threshold). `T4-1` explains why *even proving* `||p||_2^2 <= 7^{-2n/3}` on $\mathcal{P}_n$ must stay inside Boolean flat $\mathcal{F}_n(\delta_n)$ (via `off_0^{(j)} = 0` and keying-invariant Case B) to avoid the `p_alpha` trap! |
| **`T1-2` (`V_d(C_7)`) + `core_NPA2` (`S2`)** | **Exact Coupled-Localizer Bridge** | `Thm T1-2b` kills $X_0^{\otimes d}$ in `core_NPA2` at `2.996473 << 3.317667`; `V_2(C_7) = 10.614924` (`rt = 3.258055`) retains a `0.3920` gap below `vt(C_7)^2` even with `r_1 = r_6 > 0`, while A1 killed the 1-coord marginal relaxation (`3.317667`). Full multi-coordinate `V_3, V_4` is the clean next test. |
| **`T1-1` + `T4-2`** | **Closed Odd-Parity Wall (Paradox 2)** | Both exploited `H_9`'s unique negative non-edge `F_1 = {[1,4]}`. `Prop T1-1a` (`tau_1 = vt`), A1's `S_2` Cauchy–Schwarz lock (`1.0000`), and `T4-2`'s defeat by `Y_k^{lin}` (`min ||A_0||_op >= 2.86 vt`) **jointly seal single-copy / uncompensated odd-parity duals**. Only direct multi-power `H_9^4` (`vt'` vs `vt(H_9^4 + odd-F_1)`) remains open. |
| **`T2-1` + `T2-2`** | **Complementary $E_{\mathrm{cond}}$ Pinch (`S1`)** | `T2-2` controls low-$E_{\mathrm{cond}}$ laws (`p_1, p_2*`: `eps = 0.194..0.255`); `T2-1a` (`C_2 <= 3/2`) + `T2-1b*` control `E_cond -> 1` (`C_5^2 I_5, C_7^3 H_3`). Still missing: the intermediate window `E_cond in (0.52, 0.99)`. |
| **`T4-1` (`Case A`) + `Thm BT-Parseval`** | **Cross-Scope Bridge (Paradox 4 ↔ 3)** | High additive-energy / keying-invariant `F_n(delta_n)` sets map via PFR into near-linear cosets; closing `BT` towers either supports `Theta_lin < vartheta` (advancing Case A) or refutes `Route B`'s `L2` positivity floor. |
| **`T3-2` + `T1-1` (`H_9`)** | **Two-Way Pinch Link (Paradox 4 ↔ 2)** | Because `H_9 <= C_7`, proving $\Theta(H_9) > \vartheta'(H_9) = 3.308519$ would simultaneously prove $\vartheta'_\infty(H_9) > \vartheta'(H_9)$; conversely `H_9` offers `9.3×` more $\vartheta$-headroom above `C23` than `C_5[P^*]`, *if* an explicit `C_7^{d_0}` embedding is constructed. |

---

## 4. Complete Verdict Ledger (8 Proposals + 6 Bonus/Supporting Theorems)

| ID | Scope Tag | A1 Verdict | Status | Key Verified Number (`a1_conv7_probes.json`) |
|---|---|---|---|---|
| **`Prop T1-0 == Thm T4-B`** | `H_9/H_12 asymptotic` / Audit | **`SURVIVES`** | `proved` | `max_diff <= 5.28e-8` (10 graphs); PSD-order `H_9 = 3.313539`, `P29_12 = 3.306352` |
| **`Thm BT-Parseval`** | `Theta_lin(C_7) < vartheta` | **`SURVIVES`** | `proved` *(norm note: `W_Z(0)=F_0^r`)* | `S41_11_ORIG`: `E_+*=1.060463 >= 1.005977`, `EY^2=1.062452`, `err=5.94e-13` |
| **`Thm T3-1a`** | `Unrestricted Theta(C_7) < vartheta` ($\mathcal{P}_n$) | **`SURVIVES`** | `proved` *(typo fixed: `7^{-r/3}`)* | `|D|=2`: `0.367678 = 1.345445×`, killed by `r*(D) >= 3k-n` |
| **`Thm T1-2b`** | `Unrestricted Theta(C_7) < vartheta` (`S2`) | **`SURVIVES`** | `proved` *(`H_9`: `max(X_0[u],0)`)* | `vt(C_7; r_7) = 2.9964728681`, `vt(C_7^2; r_7^{ox 2}) = 8.9788496510` (`err=1.65e-9`) |
| **`T2-1a`** | `Unrestricted Theta(C_7) < vartheta` (`S1`) | **`SURVIVES`** | `proved` *(tightened: `C_2 <= 3/2`)* | `Z_5: 1.447214`, `Z_7: 1.473952`; `rho_j <= 1/sqrt(2)` as `E_cond -> 1` |
| **`T2-2a`** | `Unrestricted Theta(C_7) < vartheta` (`S1`) | **`SURVIVES`** | `proved` (`reduction`) | All err `<= 7.99e-15`; `||p||_2^2 <= 7^{-2n/3} => mu/n >= 0.01947296` |
| **`T1-1`** | `H_9/H_12 asymptotic` | **`WOUNDED`** | `numerical` *(sub-claim `falsified`)* | `tau_1 = vt` (`<= 4.8e-10`); `S_2[u,u]/alpha^2 == 1.0000` (`rt=3.313347`, `3.8%`) |
| **`T1-2`** | `Unrestricted Theta(C_7) < vartheta` (`S2`) | **`SURVIVES`** *(narrowed)* | `numerical` *(1-coord `falsified`)* | `V_2(C_7) = 10.614924` (`rt=3.258055`); 1-coord `vt(C_7; bar_r) = 3.317667` |
| **`T2-1`** | `Unrestricted Theta(C_7) < vartheta` (`S1`) | **`WOUNDED`** | `numerical` *(gap: `0.7071 > 0.5550`)* | `17/17` non-flat `C_7^3` attacks failed; `T2-1a` vacuous for `E_cond < 0.75` |
| **`T2-2`** | `Unrestricted Theta(C_7) < vartheta` (`S1`) | **`SURVIVES`** *(reduction only)* | `reduction` | `C7_3_H3`: `H_gap=0.09801 <= 0.59406`, `M_p=7`, `min_eig_S=0.51573` |
| **`T3-1`** | `Unrestricted Theta(C_7) < vartheta` (hunt) | **`WOUNDED`** | `numerical` *(typo fixed: `7^{-r/3}`)* | `D_3`: `0.267244 = 0.977927×` (`r*=2`); `43/43` in `F_7^3` `<= 0.977927×`; `[7,3]` `min |D|=4` |
| **`T3-2`** | `Finite-power LB` / `Asymptotic LB > C23` | **`WOUNDED`** | `numerical` *(no embedding)* | Abstract `vtw(H_9[w+1_2])^{1/5} = 3.260331` (unembedded); `k=1` `best_rho = 3.0` |
| **`T4-1`** | `Unrestricted Theta(C_7) < vartheta` (FLT) | **`WOUNDED`** | `reduction` *(`E_add` Case B `falsified`)* | `3-way err <= 1.11e-16`; `C_5^4` keyed-flat `E_add/M^3 = 0.36`; Step 3 `4.45×–41.8×` fix |
| **`T4-2`** | `H_9/H_12 asymptotic` | **`KILLED`** | `falsified` | `H_9^2: 3.311543 > 3.311028`, `H_9^3: 3.313090 > 3.311864`, `min ||A_0||_op >= 9.4725` |

**Tally (8 main proposals):** **`2 SURVIVES`** (`T1-2` narrowed, `T2-2` reduction only) · **`5 WOUNDED`** (`T1-1`, `T2-1`, `T3-1`, `T3-2`, `T4-1`) · **`1 KILLED`** (`T4-2`). **Bonus/Supporting theorems:** **`6/6 SURVIVES` (`proved`)**.

---

## 5. Honest Distance-to-Proof Scorecard

| Target | Current Best Anchor | Honest Distance to Proof | Primary Remaining Bottleneck |
|---|---|---|---|
| **`Unrestricted Theta(C_7) < vartheta`** | `RLT-3 C_7^4 <= 0.9911 < 1`; `T2-2a` bridge (`0.019473`); `T2-1a` (`<= 1/sqrt(2)`); `V_2(C_7) = 10.6149` (`S2`) | **Far (structural bridge missing).** Strong finite-$d$ signals & exact identities, zero all-$n$ inequality yet proving `||p||_2^2 <= 7^{-2n/3}`, `H_gap >= c`, or `V_d(C_7)^{1/d} <= vt - c`. | Bridging `E_cond in (0.52, 0.99)` (Paradox 1), avoiding the `p_alpha` trap via `off_0 = 0` / flat $\mathcal{F}_n(\delta_n)$ (FLT), or proving multi-coordinate `V_d(C_7)^{1/d}` stays bounded `< vt` (Seam `S2`). |
| **`Unrestricted Theta(C_7) = vartheta`** | `C23` `3.258841` (`-0.058826` below `vt`); `D_3` `0.977927×` (in $\mathcal{P}_n$, not an IS!) | **Very far.** No known construction breaks `3.258910` (`H_6[w]` cap); `C_7^5..10` rates remain `<= 3.259`. | Either a genuinely non-periodic / `H_9`-embedded family beating `3.258910`, or proving `Q_H` $\vartheta$-tight (`5.216755`). |
| **`Theta_lin(C_7) < vartheta`** | `BT4..8`: `log(E_+*)/r = 0.055 -> 0.029 -> 0.0145 -> 0.0120`; `Thm BT-Parseval` | **Moderate (sharpest single-domain conjecture).** `E_+*` is hard-floored at `1.0`, yet `BT` towers shrink `Var(Y)` steadily via `|Z| ~ 5.4^r`. | Settling whether $\min_{\tilde\mu} \tilde\mu^\top \widehat{W}_Z \tilde\mu \to 1 + 1/(F_0^r - 1)$ on Toeplitz/banded towers `T_m(S41, B*)`. |
| **`H_9/H_12 asymptotic`** | `vt'(H_9^k)^{1/k} = 3.308519 -> 3.308651 -> 3.308771` (`0.00477` below `vt(H_9)`) | **Moderate (computationally probeable at `k = 4`).** Single-copy sandwiches & uncompensated `Y_k^{odd}` are dead. | Exact `B_4`-reduced `H_9^4` (`6,561v`) testing whether `k(vt - vt'^{1/k})` bends to $O(1)$ or stays superlinear. |
| **`Finite-power LB`** | `C23` `d=700`: `3.2588407547461085` (Lean: `3.258840066218353`) | **Parked** (per `AGENTS.md` Rule 3: no unrequested finite-power trophy chasing). | `H_9[w] ↪ C_7^5` embedding test only if seeking `> 3.258910` (links Paradox 2 & 4). |

---

## 6. Ranked Execution Blueprint: Move 31, Move 32, Move 33

> **Standing `wick` Hardware Mandate (all 3 moves):** `AMD Ryzen 9 9950X`, **all 32 CPU cores**, `CUDA_VISIBLE_DEVICES=""`, `TMPDIR=/home/callard/shannon/scratch`, `.venv/bin/python`, `PYTHONDONTWRITEBYTECODE=1`. Prefer **`uint8` (`Z/256Z`) coordinates + ternary bitshifts + XOR + popcount** and **$O(N\log N)$ pure-FFT / pure-FFT Dykstra PGA** over dense float matmul wherever bitshifts/FFT apply.

### Move 31 — `S1` + Repaired FLT `T4-1` (`RLT-3` `off_0^{(j)} = 0` + Keying-Invariant Case B + `T2-2`/`T2-1b*` Envelopes)

- **Scope tag:** `Unrestricted Theta(C_7) < vartheta` (Paradox 1 + Paradox 4).
- **Mathematical target & broken assumption:**
  1. **Primary (`RLT-3 + off_0^{(j)} = 0` on `C_7^3, C_7^4`):** Inject the exact independent-set constraint $\mathrm{off}_0^{(j)}(p) = 0$ (which kills `p_2*`'s `0.110624` and `p_2*^2 ⊗ p_1*`'s `0.427644` while keeping every true independent set feasible!) into Move 28A's row-normalized `RLT-3` (`b_eq[0] = 1`). Breaks `T4-1`'s `p_alpha` anti-trap by working strictly inside the zero-conflict slice (`off_0 = 0`) beyond `RLT-2`'s collapse (`C_7^2` collapsed per A1).
  2. **Secondary A (`T4-1` repaired Case B on `C_7^{6,7,8,10}`):** Replace raw `E_add/M^3` (killed by `C_5^4` keyed-flat `= 0.36`) with keying-invariant spectral/higher-order metrics: `max_{xi != 0} |phat|^2`, Gowers `U^3` (computed via derivative FFTs), max coset density $\max_{x, H}|I_d \cap (x+H)|/|H|$, and the exact **`(vt_7/7)^n`-corrected** Step-3 $B_0\setminus\{0\}$ residual (`0.002079` at `d=5`).
  3. **Secondary B (`T2-2` + `T2-1b*` on `C_7^{4,5,6}`):** Pure-FFT Dykstra PGA minimizing $H_{\mathrm{gap}}(p) = H(p)/n - \ln\vartheta$ and maximizing $F_n(u_1^2) = \operatorname{tr}(S^2)/\vartheta^n$ (plus sparse Lanczos for $M(p), \lambda_2(S)$), alongside a `C_7^4, C_7^5` non-flat $\mu_7$-phase sweep testing `T2-1b*`.
- **Dual-solver / zero-shared-code verification:**
  - `RLT-3 + off_0^{(j)} = 0`: `highs-ipm` (`kOptimal`) **AND** independent dual-residual certification (exact `A^T y` dual bound via `clarabel` or `scipy` basis/Farkas reconstruction, matching Move 28A's `F0_plain <= 0.991104`).
  - `T4-1` Case B & `T2-2` `S` operator: independent direct-sum check on small `d <= 3` vs FFT/sparse Lanczos (`err <= 1e-12`).
- **`wick` 32c + `uint8 Z/256Z` / FFT compute plan:**
  - Pack `I_d` points in `uint8` (`Z/256Z`) coordinate rows; compute `off_0^{(j)}` index masks and `C_7` adjacency checks via ternary bitshift LUTs + XOR/popcount across 32 worker threads.
  - Compute `max |phat|^2`, Gowers `U^3` (random + structured shifts $h$), and `T2-2` Dykstra PGA purely via **$O(N\log N)$ batched 32-core FFTs** (`N = 7^6 = 117,649` for `C_7^6`; sparse DFT / sampled shift `U^3` for `C_7^{7,8,10}`).
  - Sparse matrix-free Lanczos on `S = vt^n D_p^{1/2} K_{u_1}^{ox n} D_p^{1/2}` using `uint8` `supp(p)` (`p_2*^2 ⊗ p_1*`: `2,205` points; `H_3 ⊗ p_2*`: `1,029` points) and `<= 3^n` bitshift neighbor lookup.
- **Calibration check:**
  - `C_5^2 G1`: `off_0 = 0, F_0 = 1, mu = 0`, `max |phat|^2 = 1.0`, `M(p) = 5`, `H_gap = 0`.
  - **Keyed-flat `C_5^4`:** **Mandatory control** — must show `off_0 = 0, F_0 = 1, E_add/M^3 = 0.360000`, and verify whether Gowers `U^3` / `max |phat|^2 = 1.0` stays bounded away from `0` (validating repaired Case B!).
  - `W32.3` ($\overline{C_7}$): `RLT-3` preserves $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$. `G_27`: `K_{G27} = I + 0.2 A_{G27}`, `M(p)/9^n <= (7/9)^n`.
- **Promotion / falsification criteria:**
  - **Promote** `RLT-3 + off_0=0` if `F_0(C_7^4)` drops strictly below Move 28A's `0.987186` (`rig_dual < 0.991104`) and `min_mu/4` rises above `0.008586` (breaking the `0.826 -> 0.897 -> 0.987` drift!). **De-prioritize** fixed-degree `RLT-3` if `off_0 = 0` produces `0` lift (`<= 1e-4` change).
  - **Promote** repaired Case B if `max |phat|^2` and `U^3` stay $\Omega(1)$ on `C_5^4` keyed-flat AND `C_7^{6,7,8,10}` (`0.44..0.60` trend); **falsify** a candidate Case B functional immediately if `C_5^4` keyed-flat tensor powers decay to `0`.
  - **Promote** `T2-1b*` if zero non-flat `(p_{-j}, f)` on `C_7^{4,5}` beat `0.286208` (or measure the exact envelope $\Gamma_{\max}(E_{\mathrm{cond}})$); **falsify** `T2-1b*` with a single exact witness hitting `> u_1(C_7) - 0.01`.

### Move 32 — Seam `S2` Multi-Coordinate Coupled Localizer `V_3(C_7)^{1/3}`, `V_4(C_7)^{1/4}` & `Q_H^2` (`T1-2` Surviving)

- **Scope tag:** `Unrestricted Theta(C_7) < vartheta` (via asymptotic exact-$\mathbb{Q}$ $\Theta_{qc}(C_7)$, Seam `S2`; `Q_H` is `Q_H one-way` only).
- **Mathematical target & broken assumption:** Compute the exact full multi-coordinate variational coupled-marginal upper bound $\mathcal{V}_d(C_7)$ for **`d = 3`** (`343v`) and **`d = 4`** (`2,401v`), plus `core_NPA2` / $\mathcal{V}_2$ on **`Q_H^2`** (`2,401v`), **`H_9^2`** (ref `10.235154`), **`P29_12^2`**, and **`P37_12^2`**. Breaks Buckets `16 + 38 + 39` by coupling the global Schrijver primal $M_a(k)$ and vertex-conditioned neighborhood localizer $G_1^{(u)}(k)$ via the *full multi-coordinate* row $r^{(d)} \in \Delta(\overline{N}(0))^{B_d}$ (**explicitly dropping** A1-killed 1-coord marginal relaxation).
- **Dual-solver / zero-shared-code verification:** Solve the exact SDP/cutting-plane formulation independently with `CLARABEL` and `SCS` (or `highs` outer-approximation cutting planes on $M_a(k) \succeq 0$ + `CLARABEL` exact `vt'(C_7^d[Nbar(0)]; r^circ)` dual certificate!), requiring primal–dual agreement `<= 1e-6` and explicit dual certificates for every claimed upper bound.
- **`wick` 32c + `uint8 Z/256Z` / FFT compute plan:**
  - Represent `C_7^d` vertices as `uint8` (`Z/256Z`) tuples; generate `B_d` signed-permutation orbits via parallel bitshift/lookup hashing across all 32 cores (`d = 3`: ~`30` orbits; `d = 4`: compact `B_4` orbit count).
  - Evaluate all eigenvalues of circulant $M_a(k)$ **purely via $O(N\log N)$ $d$-dimensional FFT** (zero dense `2401 × 2401` float matrix construction!).
  - For `Q_H^2` (`2,401v`), build `GL(2,7)`-orbit-reduced sparse blocks across 32 CPU cores (`uint8` quotient-index arithmetic).
- **Calibration check:**
  - `C_5^2 G1`: `V_2(C_5) = 5.000000` (`sumW = 16.0` at `k = 5`).
  - `C_7^2`: reproduce A1's exact **`V_2(C_7) = 10.614924`** (`rt = 3.258055`) before launching `d = 3, 4`.
  - `G_27`: `1 + vt'(Nbar(u)) = 7.000000`, `core_NPA2 = 7.000155`, `vt(r_u) = 6.984045`. `W32.3`: `Theta_cpl(C_7) * Theta_cpl(Cbar_7) >= 7`.
- **Promotion / falsification criteria:**
  - **Promote `S2` as primary upper-bound track** if `V_d(C_7)^{1/d}` tracks *strictly* below `vt(C_7)` with a **shrinking-defect ratio worse than $1 - c/d$** (compare `d=2: 3.258055`, gap `0.05961` vs `d=3, 4`, and compare against `core_NPA2(C_7^3)^{1/3} = 3.288105` and `1 + vt'(C_7^d[Nbar(0)])^{1/d}`!).
  - **Deprioritize `S2`** if `V_3(C_7)^{1/3} -> 1 + vt'(C_7^3[Nbar(0)])^{1/3}` and both scale monotonically as $1 - O(1/d)$ toward `vt(C_7)` (mirroring Move 2's `r_{2->3} = 0.4142`). Note `Q_H^2`: if `core_NPA2(Q_H^2) << vt(Q_H)^2`, remember `Q_H` is one-way only ($\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$).

### Move 33 — Dual Resolution Track: `33A` `H_9^4` Asymptotic Limit (`T1-1`) + `33B` `T3-1` Defect Hunt & `BT` Tower Limit (`BT-Parseval`)

- **Scope tags:** `33A`: `H_9/H_12 asymptotic` (Paradox 2) · `33B`: `Unrestricted Theta(C_7) < vartheta` counterexample hunt (Paradox 1) + `Theta_lin(C_7) < vartheta` (Paradox 3).
- **Mathematical target & broken assumption:**
  - **`33A` (`H_9^4`, `6,561v`):** Compute exact `B_4`-reduced **`vt'(H_9^4)^{1/4}`**, **`vt(H_9^4 + odd-F_1)^{1/4}`**, and **`vt(H_9^4 + single-F_1)^{1/4}`** — directly bypassing Move 30B's dead single-copy sandwiches (`Prop T1-0 == Thm T4-B`), `T1-1`'s dead `S_2` cancellation, and killed `T4-2` `Y_k^{odd}` to measure the true 4-power Schrijver trajectory!
  - **`33B` (`T3-1` repaired + `BT` Toeplitz towers):**
    1. Search `[7,3]`, `[10,4]`, `[8,4]`, `[11,5]` linear codes $S \le \mathbb{F}_7^n$ for `D_3` (`|D|=3, r*=2`) AND structured **`r*=3` (`>= 10`-pair)** defects, testing `max ||f||_2^2` against the **A1-corrected threshold `7^{-r/3}`** (`r=2: 0.273276`, `r=3: 0.142857`, `r=4: 0.074680`).
    2. Evaluate `min_{\tilde\mu} tilde_mu^T W_Z tilde_mu` (`W_Z(0) = F_0^r` normalization!) on banded/Toeplitz towers `T_m(S41, B*)` (`r = 6, 8, 10, 12`) to test whether `BT` towers drive `E_+* -> 1.0`.
- **Dual-solver / zero-shared-code verification:**
  - `33A`: `CLARABEL` vs `SCS` on the exact `B_4`-orbit-reduced SDP, checking dual feasibility on the full `6,561`-vertex symmetry expansion via sampled/matrix-free Rayleigh-quotient bounds.
  - `33B`: `highs` Frank–Wolfe vs `CLARABEL` QP on `max ||f||_2^2` (plus exact Fourier residual check `b0_err <= 1e-13`); independent direct `E[Y^2]` vs `Thm BT-Parseval` formula check (`err <= 1e-12`).
- **`wick` 32c + `uint8 Z/256Z` / FFT compute plan:**
  - `33A`: Encode `H_9^4` vertex 4-tuples as `uint8` (`Z/256Z`) bytes with bitwise `F_1`-coordinate popcount masks to classify `single-F_1` vs `odd-F_1` vs even-`F_1` orbits across all 32 CPU cores.
  - `33B`: Pack each projective line's `{1,2,3}` Lee-coverage bitmasks in `uint64` arrays (`171` cols for `k=3`, `1,200` cols for `k=4`, `8,403` cols for `k=5`) for ultra-fast XOR/popcount SA across all 32 cores; evaluate `max ||f||_2^2` and `W_Z` actions via **$O(N\log N)$ batched FFT** (zero dense matmul).
- **Calibration check:**
  - `33A`: Reproduce `H_9^1: 3.308519`, `H_9^2: 3.308651` (`sgl: 3.308691`), `H_9^3: 3.308771`; verify `C_5, C_7, H_8, G_27` have `|F_1| = 0` (`vt' == vt`).
  - `33B`: Reproduce `D_3` (`0.2672437683 = 0.977927×`, `b0_err <= 4.1e-16`), `|D|=2` (`0.367678`), `C_5^2 G1` (`1.0`), `S41_11_ORIG` (`E_+* = 1.060463`, `EY^2 = 1.062452`, `W_Z(0) = F_0^4`).
- **Promotion / falsification criteria:**
  - **`33A`:** Compare `k * (vt(H_9) - vt'(H_9^k)^{1/k})` at `k = 1, 2, 3, 4` (`0.00502 -> 0.00977 -> 0.01430 -> ?`). If `k=4` bends flat (`<= 0.016`), strong numerical evidence that $\vartheta'_\infty(H_9) = \vartheta(H_9)$ (closing Paradox 2 numerically); if it continues climbing linearly (`>= 0.0185`), promote `H_9` to full `B_5` / non-$\vartheta$ Vrana spectrum extraction (`S3`).
  - **`33B` (`T3-1`):** A **single** realized code $S$ with $7^{(3k-n)/3}\|f\|_2^2 > 1$ **permanently refutes** `||p||_2^2 <= 7^{-2n/3}` (tensor powers diverge exponentially!). Otherwise, certify the maximum attained ratio across `r = 2, 3, 4` to motivate an all-$r$ proof.
  - **`33B` (`BT`):** If `E_+*(T_m) -> 1.0` monotonically across `r = 4, 6, 8, 10, 12`, **falsify** `Route B`'s `L2` positivity floor on `BT` towers (redirecting `Theta_lin` proof efforts elsewhere).

---

## 7. Explicit Dead Paths Table (Do NOT Spend Move 31–33 Compute Here)

| Dead Path | Killed By | Exact Proof / Probe Number |
|---|---|---|
| Single-copy Schrijver sandwiches (`vt'_sand`, `vt'_hsand`, `vt'_absdom`) | `Prop T1-0 == Thm T4-B` | `max_diff <= 5.28e-8` on 10/10 graphs; `|X| <= Z` forces `Z` valid Schrijver primal. |
| PSD-order sandwich escape (`-Z ⪯ X ⪯ Z`, no entrywise `|X| <= Z`) | A1 live probe | Collapses to **`vt(H)`** (`H_9: 3.313539`, `P29_12: 3.306352`). |
| Uncompensated parity-eliminated dual `Y_k^{odd}` (`T4-2`) | A1 live probe + `WL-T4-2` | Loses to rank-1 `Y_k^{lin}` for all $k \ge 2$ (`k=2: 3.311543 > 3.311028`, `k=3: 3.313090 > 3.311864`, `k=4: best_a=0`); `min ||A_0||_op >= 9.4725` (`H_12b` infeasible at all gaps). |
| `k = 2` single-`F_1` `S_2` cancellation (`T1-1` sub-claim) | A1 live probe | Exact Cauchy–Schwarz lock `S_2[u,u]/alpha^2 == 1.000000000` on `{1,4}^2`; closes only `3.8%` (`rt = 3.313347`). |
| Scalar diagonal `tau_1(H)` parity cancellation | `Prop T1-1a` | `tau_1(H) == vt(H)` identically (`<= 4.8e-10` on 6/6 graphs). |
| 1-coord marginal relaxation of `T1-2` | A1 live probe | `M_a`-feasible rows on `C_7^2` hit **`vt(C_7; bar_r) = 3.317667`** (`k = 11.0`, `r_1+r_6 = 0.2859`). |
| Raw `E_add/M^3`-based Case B in `T4-1` | `C_5^4` keyed-flat | Gives `E_add/M^3 = 0.360000` (`0.36^k -> 0`!) while `max |phat|^2 = 1.0` and `Theta = vartheta`. |
| Naive continuous `u_1`-face relaxation (dropping flatness / `off_0 = 0`) | `T4-1` $p_\alpha$ anti-trap | `n=20, x=0.05`: `ln F_{u1}/n = 0.06566, ln F_0/n = 0.05000`, `max p_alpha = 1.02e-5 >> 1.04e-10`. |
| `|D| = 2` linear defect codes (`T3-1`) | `Thm T3-1a` | `r*(D) = 1 < 3k-n = 2` on `[3m+1, m+1]`, despite `||f*||_2^2 = 1.345445×`. |
| `T2-1a` alone as an all-$n$ bound on `C_7` | A1 live probe | `1/sqrt(2) = 0.707107 > u_1(C_7) = 0.554958`; vacuous (`> 1.25` even at `C_2 = 3/2`) for `E_cond < 0.75`. |
| `RLT-2+PSD` with `off_0^{(j)} = 0` on `C_7^2` | A1 live probe | Already collapsed (`F_0 = 1.0, vt*off_0 = 0.0, mu = 0.0` plain and forced). |
| Abstract `H_9[w + 1_2]` (`3.260331`) as an LB claim | A1 structural check | Vertex `2` non-adjacent to `{5,6,7,8}` (weight `723`); zero `C_7^5` embedding exists. |
| `IDel_1..7^joint`, `PHASE 9` PZ, `DNN-2` on `C_7^1`, `core_type_L2` | Prior Moves 24–30 + Conv 6 | Sealed; do not re-derive. |

---

## 8. Compact `memory/WORKING_STATE.md` Patch Suggestion (Do NOT Apply Here — 2 Lines, Keeps `< 6 KB`)

Replace the `"Latest result"` bullet in `memory/WORKING_STATE.md` with:

```markdown
- **Latest result (2026-12-24 Convocation 7, post-Move-30, `A1` exit `0`, `112.33 s`):** [`2026-12-24_convocation7-post-move30-review-board-and-blackboard/`](../research/08_open_exploration/2026-12-24_convocation7-post-move30-review-board-and-blackboard/memos/06_A2_conv7_blueprint.md). **6 theorems proved:** `Prop T1-0 == Thm T4-B` (exact universal collapse `vt' = vt'_sand = vt'_hsand = vt'_absdom`, PSD-order `-> vt`); `Thm BT-Parseval` (`E_+* >= (1+E[Y_-])^2 >= 1`, `W_Z(0)=F_0^r`); `Thm T3-1a` (`r*(D)>=3k-n`, threshold `7^{-r/3}`); `Thm T1-2b` (`vt(C_7; r_7)=2.996473` kills `X_0^{ox d}` in `core_NPA2`); `T2-1a` (tightened `C_2<=3/2`, `rho_j<=1/sqrt(2)` as `E_cond->1`); `T2-2a` (`||p||_2^2<=7^{-2n/3} => mu/n>=0.019473`). **Killed:** `T4-2` (`Y_k^{odd} > Y_k^{lin}` for `k>=2`), 1-coord `T1-2` (`3.317667`), `k=2` `S_2` lock (`1.0000`), `E_add` Case B (`C_5^4` keyed-flat `0.36`).
- **Next ranked moves (Move 31–33, `wick` 32c + `uint8 Z/256Z`/FFT):** **M31** `RLT-3 C_7^{3,4}` + `off_0^{(j)}=0` & keying-invariant Case B (`C_7^{6..10}`) + `T2-2`/`T2-1b*`; **M32** `V_3(C_7)^{1/3}, V_4(C_7)^{1/4}` (`V_2=10.614924`, `rt=3.258055`) + `Q_H^2`; **M33** `H_9^4` `B_4` (`vt'` vs `odd-F_1`) + `T3-1` `D_3`/`r*=3` (`7^{-r/3}`) & `BT` `T_m(S41, B*)`.
```
*(Net size delta: ~`+500` bytes; keeps `WORKING_STATE.md` around `~4.8 KB`, comfortably `< 6 KB`.)*
