# Convocation 2 — Chair A1 Memo: Post-Move-5 Adversarial Red-Team Audit

**Date:** 2026-12-23 · **Chair:** A1 (Adversarial Mathematician — Red-Team Auditor)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Cycle24A local `3.2588407547489267`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`).  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Probe script:** [`checks/a1_conv2_probes.py`](../checks/a1_conv2_probes.py) (`0.24 s`, `-B -W error`, dense `N <= 49`, `< 10 MB` RAM) + exact `W_s^{\otimes 2}` and Marton-dual follow-up checks.

---

## Executive Verdict Summary

| Proposal | Seam | Verdict | Decisive Finding |
|---|---|---|---|
| **`T1-C2-U`** | `S3` (`<`) | **`KILLED`** *(already proved impossible)* | **Both T1 and T2 missed Stage 41's flagship `Thm CS41-Class1-2x`**, which superseded `[S41-6]` and proves $\operatorname{minrk}_{\overline{F}}(G) \le 2\,\operatorname{pr}_{\overline{F}}(T)$ in every characteristic. Tensoring $T^{\otimes m}$ kills `C_5^2 (pr<=5)`, `Cbar_7^2 (pr<=5)`, and **`C_7^2 (pr<=11,12)`** outright. Border $\underline{\operatorname{pr}}_{\mathbb{C}}$ escapes only via unproved soundness. |
| **`T1-C2-L`** | `S4` (`=`) | **`WOUNDED`** *(LP double-broken; engines alive)* | Test A's polytope LP fails the `B=C_5` control (`M=0.5 J_5` gives `2.5 > sqrt(5)`), **and even after T2's `sum(M)<=11` fix**, the valid LP pair `M_1 = 2e_{0,0}+2e_{0,1}, M_2 = M_1^T` passes all cliques, row/col sums, `diag<=10`, and `sum=4<=11`, yet yields **`rho(M_1 M_2)^{1/2} = sqrt(8) = 2.8284 >> sqrt(5)`**. Switching engines (`G_{C5}`, `C_5;Q_H`) survive using valid-matrix `lyap_ub` only. |
| **`T2-C2-1`** | `S1` (`<`) | **`SURVIVES`** *(with exact non-KKT counterexample)* | Verified under exact Kronecker $W_s^{\otimes 2}$: `m_2(s)` global min (`supp = 14 = I_10 + 4` deg-1 shadow vertices) yields `rho/crit = 4.122 (s=0.70) -> 13.444 (s=0.90)` and `R_lin = +0.0903 -> +0.0652`. Pure `a=n` twin pair kills `R_lin` (`rho = 2/(n(1+s^n)) < crit`, e.g. `n=50, s=0.90: 0.0398 < 0.0760`), but is exponentially non-KKT. Still lacks a uniform lower bound on $\Lambda_n(s) > 0$. |
| **`T2-C2-2`** | `S6×S1` (`<`) | **`WOUNDED`** *(formula bug + finite-size trap)* | T2's `W^*_{ii} = x_i^{-1}` is **FALSE** for non-uniform `P` (`P_7`: `sum P ln(1/x) = 0.7898` vs `lam = 0.7600`; `P*`: `0.6043` vs `0.1418` — masked on `P_6` by `H(P_6)=2*lam` coincidence). Repaired by exact dual $W^* = D_{1:,1:}/(dd^\top)$ (`W^*_{ii}=x_i/P_i`, all 5 edges `> 0`). Even repaired, `P_6` (`n=6`) has a huge fake finite-size gap (`Unif m_6(1)=1.822`, `e^{6\lambda}/\vartheta=108/45=2.40`) vanishing as $n\to\infty$. |

---

## (a) Kill / Wound / Survive Audit of All 4 Convocation 2 Proposals

### 1. `T1-C2-U` ($\Lambda^2$-Anchored Class #1 `2+2` Partition Rank) — **`KILLED`**
- **Missed prior theorem (fatal):** Both Chair T1 and Chair T2 cited the *superseded* lemma `[S41-6]` and missed **`Thm CS41-Class1-2x`** ([`STAGE41_REPORT.md`](../../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md) §2.1, [`M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md`](../../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md) L40–L115, line-by-line verified in [`00_ADVERSARIAL_DIRECTION_AUDIT_S41.md`](../../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S41.md) §7), conditional only on Stage 34 `Thm 34-T2.2(1)`:
  $$\operatorname{minrk}_{\overline{F}}(G) \;\le\; \mu + 2m_{01} + m_2 + m_3 \;\le\; 2\,\operatorname{pr}_{\overline{F}}(T) \qquad \forall F,\;\forall G.$$
- **Why even finite $d = 2$ tests (`C_5^2 k=5`, `Cbar_7^2 k=5`, `C_7^2 k=11`) are already refuted:** Applying `Thm CS41-Class1-2x` to $T^{\otimes m}$ yields $\mathcal{H}_f^{\overline{F}}(G)^{2m} \le 2\,\operatorname{pr}_{\overline{F}}(T)^m$:
  - $C_5^{\boxtimes 2}$ at `pr <= 5`: $6.25^m \le 2\cdot 5^m$ — **impossible** for $m \ge 4$.
  - $\overline{C_7}^{\boxtimes 2}$ at `pr <= 5`: $(49/9)^m = 5.444^m \le 2\cdot 5^m$ — **impossible** for $m \ge 9$.
  - $C_7^{\boxtimes 2}$ at `pr <= 11` (or even `12`): $12.25^m \le 2\cdot 11^m$ — **impossible** for $m \ge 7$ (and $12.25^m \le 2\cdot 12^m$ fails for $m \ge 34$).
- **All-$s \ge 2$ closure:** `Thm CS41-All-s-PR` seals **every** $\boxtimes$-sound support family of **every** order $s \ge 2$ with factor $2^{\binom{s-2}{2}}$.
- **Dual prior-art check:** `atlas_query.py --search "partition rank"` $\to$ Buckets 2, 28, 31, 46; `archive_search.py "S41-6 OR border partition rank OR M2-5 OR Lambda^2" --all` $\to$ hit `CS41-Class1-2x` directly! (Only *border* $\underline{\operatorname{pr}}_{\mathbb{C}}$ escapes `CS41-Class1-2x`'s exact Zariski contraction — and as T2 caught, Naslund soundness $\underline{\operatorname{pr}}_{\mathbb{C}}(\langle m\rangle_4) = m$ is unproved, so running border searches as an upper bound is unsound until soundness is proved.)

### 2. `T1-C2-L` (Twisted-Transpose `G_{C5}` + `C_5; Q_H` + `H_8; C_7`) — **`WOUNDED`**
- **Double kill of Test A's polytope LP (`B = C_5` control, $\Theta(C_5) = \sqrt{5} = 2.2361$):**
  1. *(Confirming T2)* `M = 0.5 J_5` satisfies all 4-cliques (`2.0 <= 2`) and row/col sums (`2.5 <= 5`), yet $\rho(M) = 2.5000 > \sqrt{5}$.
  2. *(Stronger kill defeating T2's `sum(M) <= 11` repair!)* Let $M_1 = 2 e_{0,0} + 2 e_{0,1}$ and $M_2 = M_1^\top$. Verified in `a1_conv2_probes.py`: `ok_clq=True` (every 4-clique $\le 2$), `ok_rc=True` (row/col sums $\le 5$), `trace=2<=10`, **`sum=4<=11`**, yet **`rho(M_1 M_2)^{1/2} = sqrt(8) = 2.8284 >> 2.2361 = sqrt(5)`**! Local clique + `sum(M)` LP relaxations **cannot** certify a `G_{C5}` capacity wall; only valid-matrix `lyap_ub` (or multi-step product-constrained JSR on `M_all`) is sound.
- **Calibration & scaling caveats:**
  - `G_{C5}` `L=2 = sqrt(10) = 3.162278` only recovers $\alpha(C_7^2)^{1/2}$ (zero gain past `d=2`).
  - `C_5` boundary memory is only $\log_2 5 = 2.32$ bits/step; unproved whether that avoids choking `49`-vertex `Q_H` fibers below `4.944147` (`3.258841^3/7`).
  - `H_8 ⊠ Hbar_8 ⊠ C_7` lacks $C_5$'s twisted-transpose symmetry (`P_2 M^\top P_2^{-1}` verified exact for $C_5$ only) and needs a direct $C_7^{\boxtimes L}$ lifting check.
- **What survives:** `G_{C5}` `L=3, 4` (`3.20753`, `3.22371`) + valid-matrix `lyap_ub`, and **`C_5 ⊠ C_5bar ⊠ Q_H`** (`L=2 > 4.0`, target `4.5826`, record `4.9441`).
- **Dual prior-art check:** `atlas_query.py --search "switching"` $\to$ 0 hits; `archive_search.py "C_5 C_5bar Q_H OR H_8 Hbar_8 C_7 OR twisted transpose" --all` $\to$ 0 prior hits for those switching pairs.

### 3. `T2-C2-1` (Off-Face $s = 1 - \varepsilon$ `R_lin_avg^{(2\ln 2)}` & Diagonal-Pair Adversary) — **`SURVIVES ADVERSARIAL SCREEN`**
- **Exact Kronecker $W_s^{\otimes 2}$ verification (`W_1 = I_7 + s A(C_7)`, `N = 49`):**
  - `I_10` has **4 outside vertices with degree 1** into `I_10` (`min_off(W_s^{\otimes 2} p_{10}) = 0.1 s < 0.1`), so `Unif(I_10)` is **never** a KKT local min for any $s < 1$!
  - True `m_2(s)` global min (`supp = 14 = I_10 + 4` deg-1 shadow vertices):
    - `s=0.70`: `m=0.096525`, `Lam=0.0811`, `rho=1.0607`, `crit=0.2573`, **`ratio=4.122`**, **`R_lin=+0.09030`**
    - `s=0.80`: `m=0.098425`, `Lam=0.0630`, `rho=1.0255`, `crit=0.1610`, **`ratio=6.371`**, **`R_lin=+0.07549`**
    - `s=0.90`: `m=0.099378`, `Lam=0.0497`, `rho=1.0218`, `crit=0.0760`, **`ratio=13.444`**, **`R_lin=+0.06521`**
  - Disjoint twin code `0.5 Unif(I_10) + 0.5 Unif(I_10 + (1,1))` (`cross_edges = 24`): `s=0.70..0.99` yields `rho/crit = 3.178 -> 92.612`, `R_lin = +0.3605 -> +0.5517` (not KKT: `off = 0.070..0.099 < kkt_on`).
- **Exact analytic kill of pure `a = n` twin pair (non-KKT):** Under $W_s^{\otimes n}$, `p = 0.5 d_{(0..0)} + 0.5 d_{(1..1)}` has cross-weight $s^n$, giving:
  $$\rho_{\mathrm{avg}}(p; s) \;=\; \frac{2}{n(1 + s^n)} \qquad\text{vs.}\qquad \rho_{\mathrm{crit}}(s) \;=\; \frac{\ln(1/s)}{2\ln 2}.$$
  For every fixed $s < 1$, **`R_lin_avg < 0`** once $n$ is large (e.g., `n=50, s=0.90`: `rho = 0.03979 < crit = 0.07600`!). However, `m_n(s) = (1+s^n)/2 >> vartheta^{-n}` (exponentially non-KKT), and true code twins $I_n \cup (I_n + (1,\dots,1))$ incur $(3\Theta/7)^n \approx 1.40^n$ cross-edges, blocking 1-to-1 twin concentration.
- **Remaining wound:** `R_lin_avg = 0` on zero-conflict codes (`0/0` trap), so proving $\Delta_n(s) \ge c > 0$ on $[0.65, 0.90]$ still requires a uniform lower bound on **$\Lambda_n(s)$** (not merely $\rho_{\mathrm{avg}} > \rho_{\mathrm{crit}}$) — and no all-$n$ proof separates `C_7` from a sequence with $\Lambda_n(s) = o(1)$.
- **Dual prior-art check:** `atlas_query.py --search "Motzkin"` $\to$ Bucket 09, Seam `S5`; `archive_search.py "diagonal pair OR twin code OR I + (1,1"` $\to$ no prior `s = 1 - \varepsilon` `R_lin_avg` test.

### 4. `T2-C2-2` (Track W Weighted `C_5` Marton–Lovász Face `P_n(C_5, P)`) — **`WOUNDED`**
- **Formula bug caught (`a1_conv2_probes.py`):** T2 defined $W^*_{ii} = x_i^{-1}$ from the primal Marton SDP (`Y_{00}=1, Y_{0i}=Y_{ii}=x_i, Y_{\mathrm{edge}}=0`) and claimed $\sum_i P_i \ln W^*_{ii} = \lambda(C_5, P)$. **False for non-uniform `P`:**
  - `U = (1,1,1,1,1)/5`: `sum P ln(1/x) = 0.804719` vs `lam = 0.804719` (match).
  - `P_6 = (2,1,1,1,1)/6`: `sum P ln(1/x) = 0.780355` vs `lam = 0.780355` (**accidental match** because `H(P_6) = 1.560710 = 2 * lam`!).
  - **`P_7 = (2,2,1,1,1)/7`**: `sum P ln(1/x) = 0.789830` vs `lam = 0.759996` (**off by `+0.029834`**!).
  - **`P*`**: `sum P ln(1/x) = 0.604266` vs `lam = 0.141753` (**off by `+0.462513`**!).
- **Exact repair (verified to `<= 5.2e-7` on `U, P_6, P_7, P*`):** Use the `6×6` PSD **dual** matrix $D$ of $Y \succeq 0$ normalized to $D_{00} = 1$, $d = D_{0,1:}$, setting $W^*(P) := D_{1:,1:}/(d d^\top)$. Verified: $W^* \succeq J$, $W^*_{ij} = 0$ on non-edges, **$W^*_{ij} > 0$ strictly on ALL 5 edges** (even on extreme `P*`, `min_edge = +0.771546` — no negative-edge fallback needed!), $W^*_{ii} = x_i / P_i$, and $\sum_i P_i \ln W^*_{ii} = \lambda(C_5, P)$ identically (and on `U`, $W^*_{ab}/W^*_{aa} = 0.618034 = u_1(C_5)$, confirming the chain-rule sign).
- **Severe finite-size trap:** On `T_{P_6}` (`|T| = 360`), `Unif` already gives **`m_6(1; P_6) = 1.822055`** (`ln(1.822)/6 = +0.1000` nats/coord pure finite-size excess, with `e^{6\lambda}/\vartheta(T_{P_6}) = 108/45 = 2.4000` for ISs — vanishing as $n \to \infty$ by Vrana Prop. 3.4!). Small-`n` tests (`n=6, 12`) will show large **fake** positive `Delta_n` from finite-size Lovász deficit, not genuine `C(C_5, P) < lambda(C_5, P)` separation.
- **Dual prior-art check:** `atlas_query.py --search "Marton"` $\to$ Seam `S6` only; [`trackw-smalltype-lp/README.md`](../../2026-12-18_trackw-smalltype-lp/README.md) confirms `45 -> 108` is purely finite-size.

---

## (b) Brutally Honest Distance Assessment (`<` vs. `=`) & Deepest Blind Spot

- **Steelman for $\Theta(C_7) < \vartheta(C_7)$:** On `C_7`, exact codes are forbidden at every finite $n$ (`CubicBounds.lean`), `c_7 + c_7^2 = 0.862936 < 1` forces strictly positive Lovász shadow defects (`I_10` has 4 deg-1 outside vertices, dropping `m_2(0.70..0.90)` strictly below `0.1000`), `R_lin_avg > 0` holds across every tested crystal, non-crystal projection, and off-face minimizer (`C_7^3: rho/crit = 1.270 -> 9.475`), and 50 closed buckets only killed *low-order / conic / submodular* proxies — not `C_7`'s actual non-code entropy defect.
- **Steelman for $\Theta(C_7) = \vartheta(C_7)$:** `NonPerronBarrier.lean` + `R7/R8/R8'` *predict* a persistent lower-bound deficit (`0.05883`) even at equality (unlike Galois-silent $C_3, C_5, C_9$), `S2` collapsed (`r_{2->3} = 0.4142 < 3/7`), `(\Sigma_7, \sep)` hit a `3.25884409` ceiling, `Class #1..all-s` partition rank collapsed to `3.5` (`CS41-All-s-PR`), `Las_2` is floored at `3.2721` (`A41-4`), and every generic `B_0 = 0` / `k_3 = 1` invariant still hits `0` on `C_5`.
- **THE SINGLE DEEPEST UNEXAMINED ASSUMPTION (Buckets 1–50 & Moves 1–5):**
  **Scale-invariance / $C_5$-blindness.** Almost every upper attack acts on a *constant-order summary that holds verbatim on $C_5$* (`O(1)`-point SDPs, `O(1)`-order tensors, single-coordinate rows, generic `B_0 = 0`), hoping a generic inequality magically rejects `C_7` without rejecting `C_5`. Almost every lower attack locks onto a *fixed finite state alphabet* (`(\Sigma_7, \sep)`, `k=1` 5-state switching, periodic `C23` blow-ups), hitting a rigid finite-state ceiling below $\vartheta(C_7)$. Neither branch has yet operated natively on a **$C_7$-specific multi-scale invariant** (`c_7 + c_7^2 < 1` shadow defect, `(7) = (1+2u_1)^3` ramification, or growing-alphabet switching).

---

## (c) Adversarial Synthesis / Counter-Proposal

1. **Kill `T1-C2-U` immediately** (zero compute on exact `pr` under Class #1; only revisit border $\underline{\operatorname{pr}}_{\mathbb{C}}$ if someone first proves border Naslund soundness $\underline{\operatorname{pr}}_{\mathbb{C}}(\langle m\rangle_4) = m$).
2. **Repair `T1-C2-L`:** Drop the broken local-clique polytope LP. Run **only** (a) valid-matrix `lyap_ub` + `L=3, 4` on `G_{C5}` (`3.20753`, `3.22371`), and (b) **`C_5 ⊠ C_5bar ⊠ Q_H`** (`L=2 > 4.0`, target `4.5826`, record `4.9441`).
3. **Repair `T2-C2-2` before running:** Replace `W^*_{ii} = x_i^{-1}` with the exact dual $W^* = D_{1:,1:}/(dd^\top)$, and normalize any finite-`n` `Delta_n` by **subtracting $\frac{1}{n}\ln(e^{n\lambda}/\vartheta(T_P^n))$** (otherwise `n=6` is pure finite-size illusion!).
4. **One razor-sharp counter-proposal surviving A1's own kill-tests — *Shadow-Defect Normalized Off-Face Ratio $\eta_n^{\mathrm{KKT}}(s)$*:**
   Directly on exact KKT global minimizers $p_{n,s}$ of $W_s^{\otimes n}$ for $s \in [0.65, 0.90]$ (with `C_5` as degenerate control and `G_{27}` as positive control), track:
   $$\eta_n^{\mathrm{KKT}}(s) \;:=\; \frac{R_{\mathrm{lin}}^{\mathrm{avg}}(p_{n,s}; s)}{\frac{1}{n}\ln\big(1/(\alpha_n m_n(s))\big)} \qquad\text{and}\qquad \Lambda_n(s) \text{ vs. } \frac{1}{n}\ln\big(1/(\alpha_n m_n(s))\big).$$
   On `C_7^2` (exact $W_s^{\otimes 2}$): `s=0.70 -> eta_2 = 0.09030/0.01768 = 5.11`, `s=0.80 -> 0.07549/0.00794 = 9.51`, `s=0.90 -> 0.06521/0.00312 = 20.90`. This eliminates the `0/0` code trap, rejects the non-KKT `a=n` twin pair, and targets the **one** concrete `C_7`-vs-`C_5` difference (`m_n(s) < 1/\alpha_n` driven by degree-1 shadow defects).
