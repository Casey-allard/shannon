# Convocation 5 — Chair A2 Memo: All-$n$ Proof Architectures Synthesis & Move 12 / Move 13 Blueprint

**Date:** 2026-12-23 · **Chair:** A2 (Synthesis & Blueprint Architect, Chair 4 of 4)  
**Inputs Reconciled:** [`01_T1_conv5_algebraic_proof_arch.md`](01_T1_conv5_algebraic_proof_arch.md) · [`02_T2_conv5_analytic_proof_arch.md`](02_T2_conv5_analytic_proof_arch.md) · [`03_A1_conv5_redteam_audit.md`](03_A1_conv5_redteam_audit.md) · [`checks/a1_conv5_probes.json`](checks/a1_conv5_probes.json) · [`Stage 41 M4_DENSEV_FMAX6_AND_U_DUAL.md`](../../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M4_DENSEV_FMAX6_AND_U_DUAL.md)  
**Corridor (unchanged):** `3.258840066218353` (`proved (Lean)`, `ShannonC7/Main.lean`) `<= 3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`) `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (`proved (Lean)`); log-gap **`0.0178903522`**.  
**Audited Constants (correcting Stage 39 `T4` typo):** $\bar\vartheta = 2.109916264175$, $F_0 = 7/\bar\vartheta^2 = 1.572416528431$, **`rho* = 0.6061939060977815`** (was `0.6063103647`), $c_\vartheta = 2.606193906098$, $c_{\mathrm{C23}} = 2.545208462189$, **`eta_max = 0.08285286280038359`**.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Hygiene:** Only `04_A2_conv5_blueprint.md` and `README.md` were written; `memory/WORKING_STATE.md`, `PLAN.md`, and all protected paths were left untouched.

---

## 1. Honest "How Close Are We?" Distance-to-Proof Scorecard

**Bottom line: Convocation 5 scored `0` clean `SURVIVES` all-$n$ `Theta(C_7)` proof architectures (`1` `WOUNDED`, `3` `KILLED`) — sharply clarifying what is *actually* still alive vs. closed.** Neither `<` nor `=` has an executable all-$n$ proof route for **unrestricted** $\Theta(C_7)$ today. What **did** genuinely sharpen is our map of the exact sub-problems and non-finite-`n` escapes.

| Branch / Target | Status After Conv 5 | Exact Verified Facts & Corrections | Honest Distance to Proof |
|---|---|---|---|
| **Unrestricted Upper (`S1`): $\Theta(C_7) < \vartheta(C_7)$** | **No live proof architecture** | Move 10 crossing bound **verified** (`T2`, `A1`): $\ln(s_{\mathrm{cross}}(n)/u_1) \le \varepsilon_n / \lambda_0$ (`I_367: r <= 1.101..1.111`, obs. `(1.06, 1.0812)`; `I_1120: r <= 1.167..1.183`, obs. `(1.0812, 1.12)`) — fixed `p_2*` cannot defend any `[s_1, s_2]` against $\varepsilon_n \to 0^+$. **Both** new `S1` attempts killed by A1: `T2-C5-1` literal `mean_gamma <= u_1 - c` refuted on all 6 real codes (`0.5648..0.5727 > u_1 = 0.5550`; `n3_base` was a linear crystal, not an IS!); `T2-C5-2` Markov core LB is vacuous unless $\varepsilon_n = O(1/n)$ (`-0.319` on `I_367 tau=0.9`, `-0.666` at `n=100, eps=0.01789`). *(Note: the normalized `A33-1` deficit `u_1 - mean_gamma/(1+B0_def)` tracks `0.40..0.45 × (1 - \|I_n\|/vt^n)` — purely restating the code deficit!)* | **Wide open / zero working hook.** Requires an independent obstruction against $\varepsilon_n = o(1)$ directly at `u_1` or inside a shrinking window `u_1 + O(eps_n)` (without collision loss `R_lin/R_phi` or `O(1/n)` Markov). |
| **Unrestricted Upper (`S3` / tracial escape `F14-C1`)** | **Zero constructible Vrana points; `F14-C1` unsealed** | Buckets 16 + 38 + 39, `S29-A2`, `M2-1..M2-6`, `CS41-All-s-PR`, `F13-C2`, and the Host-Graph Lemma seal every constructible finite-family multiplicative Vrana spectral point. Only **growing-degree tracial SOS `T_{d(n)}^{tr}`** (`F14-C1`: $D_n(\varepsilon) = O(n)$ vs. $\alpha_{\mathrm{tr}}(C_7^{n_0}) \ge \vartheta^{n_0}$) remains unsealed outside Buckets 16 + 38 + 39. | **Conceptual seam only** — unresolvable by fixed-`n` computation without a structural ansatz for $d(n)$. |
| **Sub-problem Upper: $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ + `NL-1` ($\eta < 0.082853$)** | **Genuine live landmark target (`WOUNDED` → re-aimed!)** | T1's `rho* = 0.6061939060977815` / `eta_max = 0.0828528628` erratum fix **verified**. T2 + A1 caught **Stage 41 Move 4 (`M4_DENSEV_FMAX6_AND_U_DUAL.md`)**: dense rank-1 shear `th_219` already pushed the **2-block** cut to `0.978739^6` ($\vartheta'$) and `0.997838^6` ($\vartheta$), and **`Thm M4-3`** collapsed it completely once the **3rd block $B_3$** was included (`0.6214 F_0^6 = 0.9238^6` via `A2-Blade` `k=2`, exact zero-LP `m_3 <= 3` via `Thm S32-1A.1`, and Edmonds re-pairing `0.72823 F_0^6`). | **Closest constructive proof target in the repo — for the *linear* sub-problem only!** Explicitly does **NOT** bound unrestricted nonlinear $\Theta(C_7) < \vartheta(C_7)$. |
| **Equality / Lower (`S4`) & `Q_H` Sub-problem** | **Narrowed; `Q_H` is one-way only** | `Q_H = C_7^3/\langle(1,2,3)\rangle`: `chi_bar(Q_H) <= 7`, `chi_bar_f(Q_H) = 49/8 = 6.125`, non-Galois-silent ($\sigma = 0.2955 > 0$). `Q_H`-linear codes sit strictly inside $\Theta_{\mathrm{lin}}(C_7)$ (`Thm D8-5/6`). `T1 Arch 2` (`W_41` `d=1` Schur bicliques) **killed** (`25,723` bicliques in T1's basis, `51×` over `500` promote bar; `26,878` in `move9` basis; `one_term = 331`, not `322`). Only `minrk_{F_5}(Q_H) <= 5` (`45v`) or `Q_H[Kbar_2]` (`rk <= 10`) can test $\Theta(Q_H) < \vartheta(Q_H)$ — strictly **one-way** (cannot prove $\Theta(C_7) < \vartheta(C_7)$!). | `C23 d=700` stays `3.2588407547461085` (gap `0.058826`). Move 12's 3-block adversarial search doubles as a `S4` linear code test (`m_3 > t`, `n/r > 2.5452` beats `C23`!). |

---

## 2. Reconciled Verdict Ledger (Every Convocation 5 Claim & Proposal)

| Item / Proposal | Origin | Reconciled Verdict | Decisive Basis |
|---|---|---|---|
| **T1 `rho*` / `eta_max` erratum fix** | T1 | **`SURVIVES`** | Verified exact: `rho* = 0.6061939060977815` (corrects Stage 39 `0.6063103647`), `eta_max = 0.08285286280038359`. |
| **T2 Stage 41 Move 4 citation (`th_219`, `Thm M4-3`)** | T2 | **`VERIFIED`** | Direct file check: `M4_DENSEV_FMAX6_AND_U_DUAL.md` already drove 2-block `th_219` to `0.997838^6` ($\vartheta$) & `0.978739^6` ($\vartheta'$), and collapsed it at 3-block `[I_r\|M\|B_3]` (`0.6214 F_0^6`, `m_3 <= 3` zero-LP). |
| **T2 Move 10 crossing bound** (`ln(s_cross/u_1) <= eps_n/lambda_0`) | T2 | **`VERIFIED`** | Exact match to `I_367` (`r <= 1.101..1.111`, obs. `(1.06, 1.0812)`) and `I_1120` (`r <= 1.167..1.183`, obs. `(1.0812, 1.12)`). Kills fixed-`d=2` `p_2*` as a defense against `eps_n -> 0^+`. |
| **`T1 Arch 1`** (2-block `Open Lemma T4-DenseV` `lam`-shift dual) | T1 | **`WOUNDED`** *(re-aim to 3-block!)* | Algebra exact, **but** aimed at the dead 2-block cut already breached by `th_219`. Must re-aim to **3-block `[I_r\|M\|B_3]` / Edmonds re-pairing / `Thm S32-1A.1`**. Scope strictly `Theta_lin` + `NL-1`, NOT full `Theta(C_7)`. |
| **`T1 Arch 2`** (`Q_H` `d=1` Schur `W_41` bicliques) | T1 | **`KILLED`** | Exact maximal compatible bicliques in T1's basis: **`25,723`** (`612×` Cycle 8's `42`, `51×` T1's own `<= 500` bar; `move9` basis: `26,878`; `one_term = 331`, not `322`). Also `Q_H`-only (leaves `H_f` and `Theta(C_7)` untouched). |
| **`T2-C5-1`** (`Lemma A33-1` literal `mean_gamma <= u_1 - c`) | T2 | **`KILLED`** | Refuted on **all 6 real codes** `I_10..I_367` (`mean_gamma = 0.5648..0.5727 > u_1 = 0.554958`); `n3_base` was a linear crystal (not an IS); `max\|y_k - x_{-k}\|` drops to `0.00378` on `I_367`; normalized `u_1 - g_n` just tracks `0.40..0.45 × (1 - \|I_n\|/vt^n)`. |
| **`T2-C5-2`** (Zero-loss `q_stay` / Markov isolated-core `C_n(tau)`) | T2 | **`KILLED`** | Markov LB `1 - (1 - e^{-eps*n})/(1-tau) <= 0` whenever `n*eps >= ln(1/tau)`: vacuous at `I_367 tau=0.9` (`-0.319`), `n=100, eps=0.01789` (`-0.666`), and `eps=1/sqrt(n)` (`-0.987`). Needs `eps_n = O(1/n)`, far stronger than `eps_n = o(1)`. |

---

## 3. Concrete, Ranked Move 12 / Move 13 Execution Blueprint

### Move 12 (PRIMARY, `< 60 s` Local, Single-Threaded) — **3-Block `[I_r | M | B_3]` / Edmonds Re-Pairing Falsifier (Re-Aimed `T1 Arch 1`, Zero Duplication of Stage 41 Move 4)**

- **Honest scope (state explicitly in README):** Targets the **landmark sub-problem** $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ + `NL-1` ($\eta < 0.082853$) — **NOT** unrestricted nonlinear $\Theta(C_7) < \vartheta(C_7)$. Also doubles as an `S4` linear lower-bound scout (any 3-block code with $n/r > 2.545208$ beats `C23 d=700`!).
- **Zero-duplication rule:** Before coding, inspect [`M4_DENSEV_FMAX6_AND_U_DUAL.md`](../../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M4_DENSEV_FMAX6_AND_U_DUAL.md) §4 (`m4_wp43_3block_fusion.py`) and **do NOT** re-run 2-block `th_219` / `S41-11` or re-prove `Thm M4-3` on those 9 codes!
- **Exact new question to test (`r = 6`, `N <= 343` dense / sparse GF(7)):**
  Can an **adversarial 3-block linear code** $H = [I_r \mid M \mid B_3]$ (`r = 6`, `m_3 = 3` or `4`, strictly inside the `11.76%` $\Delta_2$ island) simultaneously **defeat ALL FOUR `Thm M4-3` 3-block cuts**:
  1. **Tool 1 (`A2-Blade` `k = 1, 2` + Zero-LP Sinkhorn + Lifted $\vartheta'$):** Keep lifted $\vartheta' / F_0^r > 0.7282$ (`0.9238^r` ceiling),
  2. **Tool 2 (Zero-LP `Prop R32-6` at `k = 1`):** Evade `<= F_0^r`,
  3. **Tool 3 (Edmonds 3-block basis re-pairing `B_3 <-> M`):** Keep **every** valid edge-free `[I_r | M' | B_3']` split strictly above `0.75 F_0^r`, AND
  4. **Tool 4 (Zero-LP $\mathbb{F}_7$ Quotient Nullstellensatz `Thm S32-1A.1`):** Yield `D_min >= 3` at `k = 1, 2` (or an actual edge-free `m_3 = 4` code at `r = 6`, rate $7^{4/6}$? Wait: `n = 2r + m_3 = 16`, `n/r = 2.6667 > 2.5452` — **beats `C23` directly!**).
- **Exact `< 60 s` local run spec:** Optimize specifically over the **3-block objective** (minimizing `max` over Edmonds-repaired cuts and `D_min` on `r=6`, seeded from `th_219`, `trkB_225`, and perturbed `3x[1,1,2]` / `[1,1,3]` orbits — zero `th_219` re-certification!). Include **zero-shared-code verifier** checking GF(7) rank, edge-freeness on $T_1^r$, and exact `m_3` / `D_min`.
- **Sharp Decision Rule:**
  - **If EVERY adversarial code collapses under `Thm M4-3` (e.g., Edmonds re-pairing or `Thm S32-1A.1` `D_min=2` kills 100% of `m_3=4` and pushes `m_3=3` back to `0.9238^r`):** Pin down the exact **3-block theorem statement** generalizing `Thm M4-3` to all $r$ (proving $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ + `NL-1` $\eta < 0.0829$!).
  - **If ANY code survives all 4 tools (`m_3=4` or all-split $\vartheta'/F_0^r > 0.85$):** Immediately verify for a `C23`-beating linear code (if `m_3=4` at `r=6`, **stop and celebrate a genuine lower-bound record!**) or analyze the surviving obstruction to `Thm M4-3`.

---

### Move 13 (SECONDARY — Strictly Separated by What Each Target Can Actually Prove)

Pick **only** the item matching the actual scientific goal (do **not** conflate sub-problem wins with $\Theta(C_7)$!):

| Move | Location / Budget | What It Can **Actually** Prove | Honest Risk / Caveat |
|---|---|---|---|
| **13a — `F14-C1` Minimal Structure Check** (growing-degree tracial SOS `T_{d(n)}^{tr}`) | Design / symbolic first (local `< 30 s`, escalate to `wick` **only** if a tractable $n$-scaling ansatz emerges) | **Full unrestricted $\Theta(C_7) < \vartheta(C_7)$** (if $D_n(\varepsilon) = O(n)$) **OR** $\Theta_{\mathrm{tr}}(C_7) \ge \vartheta(C_7)$ (if $\alpha_{\mathrm{tr}}(C_7^{n_0}) \ge \vartheta^{n_0}$). **Only candidate outside Buckets 16 + 38 + 39!** | Currently zero closed-form ansatz for $d(n)$; no fixed-`n` SDP settles asymptotics alone. Worth a focused theoretical check *before* any heavy `wick` run. |
| **13b — `Q_H` `45v` `minrk_{F_5}(Q_H) <= 5`** (and `Q_H[Kbar_2]` `rk <= 10`) | **`wick`** (heavy SAT/CP-SAT, `> 60 s` locally — do NOT burn local macOS!) | **`Q_H`-only:** refutes $\Theta(Q_H) = \vartheta(Q_H)$ (**strictly one-way** — cannot bound $\Theta(C_7) < \vartheta(C_7)$!). | `minrk_{F_2, F_3}(Q_H) >= 6` already settled; even `F_5` `UNSAT` leaves `H_f(Q_H) in [4.5826, 6.125]` and `Theta(C_7)` untouched. |
| **13c — `d = 7` (`I_{3686}`) `L_7^*(s)` Crossing Check** | **`wick`** (matrix-free `7^7 = 823,543`, `6.6 MB`/vec) | **Diagnostic only** (extends Move 10 to test whether `s_cross(7)` stays near `0.59` vs. sliding below `I_367`'s `(0.588, 0.600)`). | Cannot prove an all-`n` bound (per T2's exact `ln(s_cross/u_1) <= eps_n / lambda_0` bound!). Low priority unless checking `I_{3686}` bulk behavior. |

---

## 4. Explicit DO NOT RUN List (Zero Compute Wasted)

- **`T1 Arch 2` (`Q_H` `d=1` Schur `W_41` bicliques / $\mathbb{Q}$-Gröbner)** — **`25,723` bicliques** (`51×` over `500` gate), `Q_H`-only scope.
- **2-block `T4-DenseV` (`G(M)`) `lam`-shift dual or re-running `th_219` / `S41-11`** — already breached (`0.9978^6` $\vartheta$, `0.9787^6` $\vartheta'$) and collapsed at 3-block in Stage 41 Move 4 (`Thm M4-3`).
- **`T2-C5-1` literal `mean_gamma <= u_1 - c` cap** — refuted on all 6 real codes `I_10..I_367` (`0.5648..0.5727 > 0.5550`).
- **`T2-C5-2` Markov isolated-core `C_n(tau)` bound** — vacuous unless $\varepsilon_n = O(1/n)$.
- **All Convocation 1–4 closed items:** `R_lin_avg`, `R_phi` (`A_phi/c = 0.0304..0.0594`), naive polymatroidal `TC(q_X)`, finite `C_5^n[T_P]` / `q/|q|` / `H_f(C_5[q])` (`= 371`), linear `I+cA` & `F_2/F_3` rank-5 on `Q_H`, `exp206`/`exp211` lifts (`S2_COLLAPSE`), `CS41-All-s-PR` exact `pr`, `T1-C3-L`, `T1-C3-U`, `deg1=0`, `T2-C3-1` Voronoi `I_V/E_p`, `S_lt1` sweeps, and `(\Sigma_7, \sep)` (`3.25884409` cap).
