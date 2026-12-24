# Chair A2 — Chief Synthesis & Blueprint (`Convocation 6`, Post-Move-18)

- **Chair:** A2 (Chief Synthesis & Blueprint Architect)
- **Date:** 2026-12-24
- **Certified Corridor (unchanged — both `<` and `=` remain open):**
  - Lean 4 pure-kernel LB: `3.258840066218353` (`ShannonC7/Main.lean`, 74 files, 20,010 thms, `0 sorry`)
  - Audited `d=700` `C23` LB: `3.2588407547461085`
  - Lovász $\vartheta$ UB: `3.3176672073940954` ($\overline\vartheta_7 = 2.109916264437976\dots$; $F_0 = 1.5724165\dots$; log-gap `0.0178903522`)
- **Authority rule:** **Chair A1's verified live probes ([`checks/a1_conv6_probes.json`](../checks/a1_conv6_probes.json), `60.414 s`, exit `0`, `-B -W error`) override Round 1 memo claims wherever they disagree.** Every correction (`T4-1` `1.8020×` `IDel` witness kill & `a_2` complex-phase infeasibility; `T1-2` empty literal `P_d`; `T2-1` spurious `7^n` & `L2-1` SDP kill; `T2-2` `th_219 Edm` `deg=1..6 → 1.000000`; `T4-2` $\alpha_{\mathrm{tr}}^{\mathrm{hom}}$ scope & `Cbar_7^2` `pal4` refutation; `T1-1` `pal4` duplicate-row proof, missing Halmos CS condition, & `T1-1a` unconstrained scope; `T3-1` `D > 1.011972` threshold & `T36-2.3` prior art; `T3-2` `30 = 3×10 < 33` trivial lift) is adopted directly below without spin.

---

## 1. Master Blackboard Synthesis

### 1.1 Reconciled Answers to the Three Diagnostic Paradoxes

1. **Paradox 1 (Route B `E_+*(S)` scaling & lifting beyond `Theta_lin`):**
   - **Why `min E_+*(M)` appeared to decay (`1.1704 → 1.1080 → 1.0605`):** An **underdetermined-primal (`n_zp > n_cp`) effect** driven by large `n_Z` (`S41-11 ORIG`: `n_zp/n_cp = 1.83`; `r3_min`: `1.60`; `r2_min`: `1.83`). Across all `603` `r=3` classes (`sum = 11,193,792`), `corr(log(E+*-1), log(n_Z)) = -0.535` dominates (`median = 1.6527`, count-weighted mean `1.8255`).
   - **True asymptotic tension:** Random `E[n_Z] = 7^r exp(-(9/7)^r)` is eventually crushed by `|Core*|/2 ~ 3.5714^r/2`, yet **Edmonds/3-block cuts** show `log(E+*)/r` in `[0.067, 0.101]` (`S41-11 Edm: 0.0917`, `th_219 Edm: 0.0672` even with `n_Z = 2,806 = 2.18×` random, `Y6_neg: 0.0849`, `Y8_neg: 0.1011`). This is **healthy, not yet proved monotone-increasing** — and the **scope is strictly `Theta_lin(C_7)`** (rate-`1/2` coset-union bounds $|I_0| \le F_0^r/\sqrt{E_+^*}$), **not** unrestricted $\Theta(C_7)$, because no syndrome parity-check matrix $P$ exists for arbitrary nonlinear sets.
   - **What lifts beyond linear codes:** **`T4-1`** (`IDel_k` marginal realizability + nonlinear `Thm 15-1` + $\ge 44.50\%$ non-DC $B_0$ dispersion) paired with **`T2-1ii`** (repaired fiber circle invariant + entropy chain rule) operates directly on **unrestricted** $I \subseteq C_7^{\boxtimes n}$.

2. **Paradox 2 (Non-monotone `g*(w_1, w_2)` & collapse of 2–3p monotone tilts):**
   - **Fully diagnosed and closed for fixed-degree `core_type_L2` scaling.** Jointly by `T2-2` (Jensen–Farkas convex hull of Lee-defect derivatives $\partial_{\lambda_1}^a\partial_{\lambda_2}^b f_{\lambda_1,\lambda_2}^{(S)}$) and `T4`'s KKT catch (`R^2 = 0.457–0.733`, flat `w_1 mod 2` / `w_2 mod 2` means; dramatic spikes like `(2,10)` are low-mass LP-boundary vertices): degree-1 (`w_1, w_2`) puts `0` inside the 2D convex hull by $r \ge 3$ (killing all monotone/exponential 2–3p tilts), while degree `2` flips the opposing $\cos(2\pi b/7)$ vs $\cos(4\pi b/7)$ signs on $\{2,3\}$-defects (`603/603` at `r=3` verified by A1!).
   - **A1 live kill of fixed-degree `core_type_L2` scaling:** On `th_219 Edm` (`r=6, n_Z=2,806, n_types=57, E_ct=1.001381`), **`deg=1..6` all collapse to `1.000000`** (`deg=7`: `1.000053`, only `3.8%` of `E_ct - 1`). **Consequence:** Stop pursuing `core_type_L2` or fixed-degree falling-factorial duals as asymptotic Route B proofs; any Route B continuation must measure **full `E_+*(S)`** directly on `r = 8..10` Edmonds cuts.

3. **Paradox 3 (`Cbar_7^2` `4.0171` plateau, `pal4` inertness, & unrestricted $\Theta(C_7)$):**
   - **`pal4 = 16.31%` commutative control is a duplicate-row artifact (A1 verified `24/24`).** On all `24/24` non-neighbors of $\overline{C_7}^{\boxtimes 2}$, `canon_comm((0,a,0,a)) == canon_comm((0,a))` (`n_vars = 20` unchanged; SCS splits the `deg2` dual 50/50), whereas `canon_tracial` keeps them distinct (`0/24`).
   - **Why `pal4` is inert in tracial duals (`0.01%–0.20%`) and `T4-2` cannot activate it:** `m_2(a) = \tau((X_0 X_a)^2)` is already constrained by `T_2^{tr}` / `pal3` (not `pal4`, which only adds `m_3`). **T1 wins the conflict with T4-2:** A1's live SDP proves adding `T4-2`'s exact cuts $m_2(a) \le (1-c(k))m_1(a)$ to `Cbar_7^2` `T_2^{tr}` and `T_2^{tr}+pal4` leaves `k = 4.05513` **`feasible = True` (`optimal`, `0.000000` movement)**. Note also A1's catch in `T1` §1.2: the single-Dirac-mass argument omits Halmos trace-mass CS $m_1^2 \le \tau(P)m_2$ (though all 4 orbits of Move 17's table happen to satisfy it; weighted mean `r_a = 0.279295` vs `G_24` `0.400000`).
   - **Asymptotic irrelevance of `4.0171` via `T1-1a`:** Even if $\alpha_{\mathrm{tr}}(\overline{C_7}^{\boxtimes 2}) = 4.017111 > 4$ were realized, $\alpha_{\mathrm{tr}}(C_7^{\boxtimes 2}) \le 49/4.017111 = 12.198 > \vartheta_7^2 = 11.0069$. The `4.0171` plateau diagnoses `F14-C1` word-closure strength (`T2_loop0 = 4.058653`, `T2_pal = 4.056904` vs `T2 = 4.057772` at SCS `eps=1e-4`; full `T2_pal_loop0` + `T2_3IS_30` pending on `wick`), **not** a shortcut around $\vartheta(C_7)$.
   - **Genuinely new unrestricted-$\Theta(C_7)$ attack outside Buckets `1–51`:** **`T4-1` (`IDel_k` + nonlinear `Thm 15-1` + $B_0$-dispersion)**, optionally coupled with repaired **`T2-1ii`** (fiber circle invariant) and, on the $\Theta_{qc} / \Theta_{\mathrm{tr}}^{\mathrm{hom}}$ branch, **`T1-1a` + `T4-2` + repaired `T1-2`**.

### 1.2 Cross-Proposal Conflict & Synergy Matrix (Post-A1)

| Pair | Status | Reconciled Finding |
|---|---|---|
| **`T4-1` × `T2-1ii`** | **Top Synergy (`S1`, Unrestricted `< vartheta`)** | `T4-1` (`SURVIVES`) kills `k=0` `h_1^{\otimes n}` (`1.8020×`) & `a_2` complex phases, forcing $\ge 44.50\%$ non-DC $B_0$ weight. Repaired `T2-1ii` (drop `7^n`, drop killed `L2-1` SDP) adds the exact fiber circle invariant & entropy chain rule (`<= 6.7e-16`) on the same $u_1$-face $p$. |
| **`T1-1a` × `T4-2`** | **Scope Conflict → Clean Composition** | `T1-1a` holds for **unconstrained** $\alpha_{\mathrm{tr}}$; `T4-2` requires $\sum X_v = kI$ ($\alpha_{\mathrm{tr}}^{\mathrm{hom}} / \alpha_{qc}$). They compose strictly as $\alpha_{\mathrm{tr}}^{\mathrm{hom}}(G\boxtimes H)\alpha_{\mathrm{tr}}^{\mathrm{hom}}(\overline{H}) \le |V(H)|\alpha_{\mathrm{tr}}(G)$. `T4-2` does **not** prove unconstrained $\alpha_{\mathrm{tr}}(C_7) = 3$. |
| **`T1` P3 × `T4-2` `pal4`** | **Conflict — `T1` Wins** | `pal4` `16.31%` comm is a duplicate-row artifact (`24/24`); `T4-2` `m_2` cuts move `Cbar_7^2` `T_2^{tr}`/`T_2^{tr}+pal4` by `0.000000` at `k=4.05513`. |
| **`T4-1` × `T4-2`** | **Cross-Scope Bonus (`alpha_qc`)** | In synchronous quantum IS on $C_7^{\boxtimes d}$, $a_X(v) = \tau(X_0 X_v)$ obeys `T4-1`'s `Thm 15-1` verbatim while `T4-2` pinches $\|X_u X_v\|_{\mathrm{op}}^2 \le 1 - c_d(u,v)$. |
| **`T2` P2 × `T4` KKT** | **Jointly Closes `core_type_L2` Scaling** | `T4`'s KKT boundary vertex catch + A1's `th_219 Edm` `deg=1..6 → 1.000000` close fixed-degree `core_type_L2` duals as asymptotic Route B proofs. |
| **`T1-2` × `T4-1`** | **Repairable Synergy (`S2 × S1`)** | Literal `P_d` (`hat_p|_{B_0\{0\}} = 0`) is empty (`linprog` status 2); repairing to `hat_p|_{B_0\{0\}} = -1/(k-1)` couples `T1-2`'s verified 2-block `(Z_a, Y_1)` collapse directly to `T4-1`'s $B_0$-dispersion boundary. |

---

## 2. Reconciled Verdict Ledger (All 8 Proposals — A1 Overriding)

| ID | Exact Scope | Broken Bucket(s) & Hidden Assumption(s) | A1 Live Probe Receipt (`a1_conv6_probes.json`) | Final Verdict |
|---|---|---|---|---|
| **`T1-1`** | `Unrestricted Theta(C_7) < vartheta` (via $\Theta_{\mathrm{tr}}$) | **B16, B38, B39** + Move 17–18 `pal4`-only hypothesis: uses universal $C^*$-algebra $A_G$ tensor-complement duality (`T1-1a`) + `loop`+`pal3` cross-word $X_0X_aX_0X_b$ (`a~b`) instead of finite cones / Halmos-cubic `pal4`. | `T1-1a` valid (no Connes, no $\sum X_v=kI$; `C_5:4<=5, C_5^2:25<=25, C_7:6<=7, G_27:21<=27, P_6:6<=6`). `pal4` dup-row confirmed (`24/24`, `n_vars=20`). **Wounds:** §1.2 omits Halmos CS $m_1^2 \le \tau(P)m_2$ (counterex: $\tau=0.1, m_1=0.05, m_2=0.01$); `T2_loop0=4.058653`, `T2_pal=4.056904` vs `T2=4.057772` (`T2_pal_loop0` deferred to `wick`). | **`WOUNDED`** *(keep `T1-1a` + `wick` test)* |
| **`T1-2`** | `Unrestricted Theta(C_7) < vartheta` (`S2 × S1`) | **B45** + **B27/B44**: replaces classical 2-replica collision bounds with collapsed 2-block synchronous PVM Gram cone `(Z_a, Y_1)` (`Z_b=Y_2=Y_3=Y_4=0`) and row-sum coupling $\lambda_{\mathrm{row}}$. | 2-block collapse **verified** (`C_7^2`: `N=49, m=40, n_p=7, n_t=35`, `k=10` ok / `k=11` refuted `[10.375,10.5]`; `C_5^2`: `k=5/6`; `C_7: k=4`; `G_24 k=6` exact 6-basis sync PVM, err `2.47e-32`). **Wound:** literal `P_d` (`supp <= W, hat_p|_{B_0\{0\}}=0`) is **EMPTY** on `C_7^1, C_7^2` (`linprog` status 2); repair is `hat_p = -1/(k-1)`. | **`WOUNDED`** *(repair `P_d` before lifting)* |
| **`T2-1`** | `Unrestricted Theta(C_7) < vartheta` (`S1`) | **B45**: drops 2-replica collision / 1D SDPI for exact fiber phase-quadrature circle invariant $(\Lambda_i - t_*)^2 + \cot^2(\pi/7)B_i^2 = R_i^2 \le t_*^2$ & `w_3`-filtered binomial moments `L_k(p)`. | Identities verified (`R^2` spread `<= 6.52e-16`, `chain_rule <= 6.66e-16`, `C_5 n=2` err `2.78e-17`). **Two wounds:** spurious `7^n` in `L_k, E_1` (err `6.0, 48.0` vs `<= 4.44e-16` fixed); **`L2-1` SDP kill fired live** (`max_E1_ratio=1.000000, min_Lambda2=0.0`; feasible `p in P_2` reaches `0.565366`). | **`WOUNDED`** *(drop `7^n` & `L2-1` SDP; keep `T2-1ii`)* |
| **`T2-2`** | `Theta_lin(C_7) < vartheta` (Route B) | Move 15 1-shot `s`-tilts & Move 18 monotone 2–3p tilts: replaces convex product tilts with signed Lee-defect derivatives $\partial_{\lambda_1}^a\partial_{\lambda_2}^b f_{\lambda_1,\lambda_2}^{(S)}$. | `M_H5` deriv err `1.33e-15 / 2.36e-16`; **`603/603`** `r=3` classes beat `1.0` at `deg=2` (`deg=1: 533/603`); worst `r=3` exact at `deg=4` (`1.035657`). **Own kill criterion fired live:** on `th_219 Edm` (`r=6, n_Z=2,806, E_ct=1.001381`), **`deg=1..6 → 1.000000`** (`deg=7: 1.000053`, `3.8%`). | **`WOUNDED`** *(closed diagnostic only)* |
| **`T3-1`** | `Asymptotic LB > C23` (`Track W -> H_6`, cap `3.2589102`) | `T36-2.2`, `T3-5`, `W-01`: drops small-$k$ heavy-root jamming (`{0,4}^k`) and `n=2` surrogate for exact $k=\Theta(M)$ balanced-phase Poisson-limit coding of `C_5[M,a,b,a,M]`. | `L(a,b)` verified (`err <= 3.8e-5` across 7 pairs); `C_5[2,1,1,1,2]` `vt_w=3.196558, k=2:10, k=3:31` (`31^{1/3}=3.141381 < sqrt(10)`). **Wounds:** **`1.0^r` density bug** (`L(1-ln L)=0.986058 < 1` → beating `{0,2}^k` requires **`D > 1.011972`**); prior-art misquote (`T36-2.3` already proved `a=b=1` analytically). | **`WOUNDED`** *(use `D > 1.011972`)* |
| **`T3-2`** | `Unrestricted Theta(C_7) = vartheta` / `LB > C23` | `T36-2.4` (period-2), `T3-1` (linear kernel), `T3-4` (rank-1 Korobov), **B51** (`IDel` $C_7^{*n}$ support): unit-amplitude non-parity-2 chiral shifts $c_\psi(b) = (2b+\psi(b))\bmod 7$ + non-cyclic `A_d = 7I-P`. | `d=2` breaks `T36-2.4` (`36/64` valid, `8` symmetric optimal pairs — not "unique" — all open `(6,6)→10`); `d=3` 1-nb `0` cavities (`328/512`). **Wounds:** adjacent to Conv 3 `T1-C3-L`; A1 `d=3` range-2 SA found `7` cavities with `max IS=3`, total **`30 = 3×10 < 33`** (trivial product lift); 81-bit max `4` cavities. | **`WOUNDED`** *(non-product `d=3,4` only)* |
| **`T4-1`** | **`Unrestricted Theta(C_7) < vartheta`** (`IDel_k`, Seam `S1`) | **B51 (`IDel`)** + linear-code restriction of Moves 14–18: adds exact $k$-coordinate probability-marginal realizability $|\widehat{p_S}|^2 = \widehat{a}(\xi_S, 0_{-S})/M^2$ ($p_S \in \Delta(\mathbb{Z}_7^k)$) + nonlinear `Thm 15-1` & $\ge 44.50\%$ non-DC $B_0$ dispersion. | **`idel_witness_n7_M3910.json`** (`marg_sum_err=0.0`) violates $\beta_0^2=0.307979$ by **`1.8020×`** on all 7 coords (`[0.554970, 0.554974]`). `Thm 15-1` verified on `I_10` (`err=1.11e-16`). `a_2` escape **infeasible** for both sym (`-0.018777`) and complex phases (`-0.018053`, 50 L-BFGS restarts). | **`SURVIVES`** *(top discovery of Conv 6)* |
| **`T4-2`** | `Theta_tr^{hom}(C_7) / Theta_{qc}(C_7) < vartheta` | **B16, B38, B39** + inert `pal4`: derives non-polynomial Halmos–Lovász moment decay $(k-2-\vartheta(R))m_{2m-1} \le (\vartheta(N_o)-1)(m_{2m-1}-m_{2m})$ and $\|X_uX_v\|_{\mathrm{op}}^2 \le 1-c(u,v)$. | Numbers verified (`C_7, G_24, C_5^2, Cbar_7^2, C_7^2 k=11, C_7^3 k=36`). **Three wounds:** (1) assumes $\sum X_v=kI$ (**$\alpha_{\mathrm{tr}}^{\mathrm{hom}}/\alpha_{qc}$**, NOT unconstrained $\alpha_{\mathrm{tr}}$); (2) **`Cbar_7^2` `pal4` activation refuted** (`feasible=True` at `4.05513`); (3) `C_7^2 k=11` redundant (`T_2^{tr}+O=11I` already infeasible, `0` cuts). | **`WOUNDED`** *(keep for `C_7^d` `c_d` curve)* |

**Tally:** **`1 SURVIVES` · `7 WOUNDED` · `0 KILLED`** *(with 4 specific sub-claims refuted live by A1: `T2-1i` `L2-1` SDP, `T1-2` literal `P_d`, `T2-2` fixed-degree `th_219` scaling, and `T4-2` `Cbar_7^2` `pal4` activation).*

---

## 3. Distance-to-Proof Scorecard (Honest Separation by Scope)

| Target Claim | Current Certified Best | Gap / Obstacle Remaining | Best Live Lever from Conv 6 | Honest Distance to Proof |
|---|---|---|---|---|
| **Unrestricted $\Theta(C_7) < \vartheta(C_7)$** | $\vartheta(C_7) = 3.3176672074$ (`0` strict gap proved) | Must rule out **all** nonlinear $I \subseteq C_7^{\boxtimes n}$ of size $(\vartheta-\varepsilon)^n$; B1–B51 seal 2-point PSD/`IDel`, `minrk`, cones, `R_full/R_J/R_2`. | **`T4-1` (`IDel_k`, `k>=2`) + repaired `T2-1ii`** (forces non-DC $B_0$ dispersion + joint $k$-marginal positivity + fiber circle invariant). | **Long (high-upside, unblocked):** first concrete mechanism strictly stronger than B51 `IDel` on unrestricted sets; `IDel_2(7,2)` itself is still uncomputed. |
| **Unrestricted $\Theta(C_7) = \vartheta(C_7)$** | `C23`: `3.2588407547` (`-0.058826` below $\vartheta$) | No constructive family beats `3.258841`; `Q_H` is one-way (`sqrt(21)=4.5826` vs `5.2168`); period-2 shifts & rank-1 Korobov closed. | **`T3-2`** non-product unit-amplitude dislocations at `d=3,4` (must beat `33, 108` without product lifting) or nonlinear `Q_H^m`. | **Very long:** `d=3` range-2 SA only reached `30 = 3×10`; no growing-density non-periodic packing mechanism exhibited yet. |
| **$\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$** | `d=5`: `367` unattainable (`7∤367`); `Route B` `Y8_neg`: `E+*=2.2456` (`rt_Dir=0.9255`) | Need uniform $E_+^*(S) \ge c\,e^{4\delta r}$ across **all** edge-free $M \in \mathbb{F}_7^{r\times r}$ (`n_Z` vs `|Core*|` trade-off; `core_type_L2` dead on `th_219 Edm`). | **Full `E_+*(S)`** on `r=8..10` Edmonds cuts (Move 21a; `T2-2` retired as diagnostic). | **Medium:** `log(E+*)/r` sits in `[0.067, 0.101]` on `Edm`/`Y_neg`, but **not yet proved monotone** and no all-$r$ analytic lower bound exists. |
| **$\Theta_{\mathrm{tr}}^{\mathrm{hom}}(C_7)$ / $\Theta_{qc}(C_7) < \vartheta(C_7)$** | $\alpha_{qc}(C_7^2)=10$, $\alpha_{qc}(C_7^3)\le 35 < 36.5173$ (exact $\mathbb{Q}$, B49) | Move 2 `S2_COLLAPSE` deficit ratio `r_{2->3} = 0.414179 < 3/7`; `T1-1a` bounds $\Theta_{\mathrm{tr}}\cdot\Theta_{\mathrm{tr}}(\overline{C_7}) \le 7$; `T4-2` cuts depend on `vt(R(u,v))` asymptotic scaling. | **`T1-1a` + `T4-2` `c_d(u,v)` curve + repaired `T1-2` `(Z_a, Y_1)`** at `hat_p = -1/(k-1)` + `wick` `Cbar_7^2` `T2_pal_loop0`. | **Medium-Long:** `C_7^3 k=36` already has `c_ub <= 0.43..0.72` (active at finite `d`), but asymptotic survival vs decay as $d\to\infty$ is unmeasured. |
| **Asymptotic LB $> \mathrm{C23} = 3.25884075$** | Lean: `3.2588400662`; `C23`: `3.2588407547` (`Track W` cap `3.2589102249`) | `Track W` small-$k$ stalls at `367.087`; `C_5[2,1,1,1,2]` gives `k=3: 31` (`3.1414 < sqrt(10)`); beating `{0,2}^k` in Poisson limit needs **`D > 1.011972`**. | **`T3-1` (corrected `D > 1.011972`)** heavy-root-free mixed-`{1,2,3}` Poisson hypergraph packing + `C_5[2,1,1,1,2]^{4,5}` MWIS. | **Short-to-Medium** (capped at `3.2589102`, `0.12%` of gap — high feasibility, low unrestricted leverage). |

---

## 4. Ranked Actionable Blueprint (`Move 19`, `Move 20`, `Move 21`)

*Ranked strictly by **(unrestricted proof leverage) × (novelty outside Buckets 1–51) × (clean falsifiability)**. All runs use `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1 -B -W error`.*

### Move 19 (Rank #1) — `IDel_k` Marginal Realizability (`T4-1`) + Repaired `T2-1ii` Fiber Phase-Quadrature Coupling

- **Exact scope:** **`Unrestricted Theta(C_7) < vartheta`** (Seam `S1`, strictly outside Bucket 51 `IDel` and Bucket 45).
- **Exact mathematical target:**
  1. Compute exact **`IDel_2(7, 2)`** (and upper/lower relaxation via complex-phase lift / SDP moment tightening for $|\widehat{p_S}(\xi_S)|^2 = \widehat{a}(\xi_S, 0_{-S})/M^2$, $p_S \in \Delta(\mathbb{Z}_7^k)$, plus the exact $k=1$ constraint $\widehat{a}(3e_j)/M^2 \le \beta_0^2$ and `Thm 15-1` non-DC $B_0$-dispersion $\ge 44.50\%$). Specifically ask: **does tensorized `IDel_k(7, n)` for fixed $k \in \{2, 3, 4\}$ stay strictly below $\vartheta_7^n$ as $n \to \infty$, OR does a `k`-marginal-realizable rounding construction exist (a new "Theorem 19-1" sealing `IDel_k`)?**
  2. Test the **non-convex** `T2-1ii` entropy chain rule coupled with the exact fiber circle invariant $(\Lambda_i(x) - t_*)^2 + \cot^2(\pi/7)B_i(x)^2 = R_i(x_{-i})^2 \le t_*^2$ and the **corrected** `L_k(p)` (no `7^n` factor!) on actual feasible $p \in \mathcal{P}_3$ (`7^3 = 343` vertices) and on `IDel_k`-feasible marginals $p_S$, checking whether the circle invariant forces $\sum_i \mathbb{E}_q[\psi(\lambda_i) - \lambda_i D_{\mathrm{KL}}(\cdot)] \ge c n$.
- **Compute host:**
  - **Phase A (local single-threaded macOS, `dense <= 343×343`):** `k = 2` `IDel_2(7, 2)` baseline + **`C_5^2` `I_5` Gate `G1` control** + `a_2`-neighborhood feasibility sweep + `n = 2, 3` `T2-1ii` SLSQP/multi-start entropy + `|b_i|/\lambda_i` audit.
  - **Phase B (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`, `.venv/bin/python`):** `k = 3, 4` `IDel_k(7, k)` phase-realizability & `n = 6..8` randomized-rounding tests against `IDel_1` (`hat_a(3e_j)/M^2 <= beta_0^2`) and `IDel_2`.
- **Zero-shared-code falsifier / promotion gate:**
  - **Mandatory calibration:** Independent verifier confirms `C_5^2` `I_5` (`M=5`) passes `IDel_k` identically for all $k$, `W32.3` preserved, and Haemers `G_27` untouched (no false classicality).
  - **Promote to theorem track** iff (a) a fixed-$k$ `IDel_k` relaxation yields an asymptotic upper bound $\sup M^{1/n} < \vartheta_7$ (or an explicit `n`-growing `IDel_1`-valid rounding witness fails — sealing `IDel_1` vs opening `IDel_2`), OR (b) `n=3` non-convex `T2-1ii` yields a provable positive floor on $\psi(\lambda_i) - \lambda_i D_{\mathrm{KL}}$ across all sampled extremal $p \in \mathcal{P}_3$.
  - **Clean kill (pivot to `IDel_{k+1}`):** If an explicit `IDel_1` (or `IDel_2`) rounding construction satisfies `|\hat p_S|^2 = \hat a/M^2` with `M_n^{1/n} -> vartheta_7` (preserving `hat_a(3e_j)/M^2 <= beta_0^2` via `>= 44.50%` non-DC $B_0$ dispersion), seal `IDel_k` for that $k$ immediately and jump to $k+1$.
- **Explicitly NOT to be re-run (dead paths closed by A1):**
  - `T2-1i`'s `L2-1` convex SDP (`max_E1_ratio = 1.000000`, killed live).
  - Literal `7^n`-inflated `L_k(p)` / `E_1(p)` formulas (`err = 6.0, 48.0`).
  - `a_2` realizability (`-0.018777` sym, `-0.018053` complex — already killed).
  - `k = 0` `IDel` (`Bucket 51`, already sealed by `Thm 14-1`).

---

### Move 20 (Rank #2) — Homogeneous Tracial Product Bound (`T1-1a`) + Halmos–Lovász Moment Decay (`T4-2`) + Repaired `T1-2` `(Z_a, Y_1)` Scaling

- **Exact scope:** **`Theta_tr^{hom}(C_7) / Theta_{qc}(C_7) < vartheta`** (plus closing `F14-C1` `Cbar_7^2` `loop`+`pal3` and `S2 × S1` repaired boundary scaling).
- **Exact mathematical target:**
  1. **Asymptotic `T4-2` curve on $C_7^{\boxtimes d}$ ($d = 3, 4, 5$):** Compute rigorous **upper** bounds on $\vartheta(G[R(u,v)])$ (not just lower bounds like A1's `vt_R_lb`) across the representative orbits of $C_7^{\boxtimes 3}$ (`k=36`) and $C_7^{\boxtimes 4}$ (`k=121`), plus $|I| = 2, 3$ meet-vanishing thresholds $k - |I| - \vartheta(R(I))$, to measure directly whether $c_d(u,v) = (k - 2 - \vartheta(R))/(\vartheta(N_o) - 1)$ stays strictly bounded away from `0` as $d$ grows or decays toward `0`.
  2. **Repaired `T1-2` 2-block `(Z_a, Y_1)` boundary probe (`S2 × S1`):** Enforce the **corrected** `u_1`-face boundary condition **`hat_p|_{B_0 \ {0}} = -1/(k-1)`** at $k = \lceil \vartheta_7^d \rceil$ (and soft `B_0`-neighborhood perturbation) for $d = 2, 3, 4$, extracting the `d=2→3→4` relative deficit ratio against Move 2's `r_{2->3} = 0.414179 < 3/7 = 0.428571` and testing low-rank Kronecker structure $Y_1^{(3)} \approx Y_1^{(2)} \otimes Y_1^{(1)}$.
  3. **Finish `F14-C1` `Cbar_7^2` `loop`+`pal3` verdict (pending `T1-1` check on `wick`):** Run `T2_pal_loop0` (`m=57`, `max_blk=114`) and `T2_3IS_30 + all loop + pal3` on $\overline{C_7}^{\boxtimes 2}$ (with `T1-1a` recorded accurately as the unconstrained product bound $\alpha_{\mathrm{tr}}^{\mathrm{hom}}(G\boxtimes H)\alpha_{\mathrm{tr}}^{\mathrm{hom}}(\overline{H}) \le |V(H)|\alpha_{\mathrm{tr}}(G)$ when combined with `T4-2`).
- **Compute host:**
  - **Local single-threaded macOS:** Exact `d=2` repaired `T1-2` check (`k = 11.01`, `11.0069`) + `C_5^2` / `G_24` (`k=6`) / `W32.3` calibration controls.
  - **`wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`):** `Cbar_7^2` `T2_pal_loop0` & `T2_3IS_30 + loop + pal3`; `C_7^3, C_7^4` exact `B_d`-symmetrized `vt(R)` SDPs for `T4-2`; `C_7^3, C_7^4` repaired 2-block `(Z_a, Y_1)` SDPs.
- **Zero-shared-code falsifier / promotion gate:**
  - **Calibration:** `G_24 k=6` remains feasible (exact 6-basis sync PVM), `C_5^2 k=5` feasible / `k=6` refuted, `C_7` `T1-1a` exact checks pass, zero hidden classicality.
  - **Promote** if (a) `T4-2`'s `c_d(u,v)` exhibits non-vanishing lower bound / active $|I|=2,3$ meet vanishing at $k = \lceil (\vartheta-\varepsilon)^d \rceil$, OR (b) repaired `T1-2` yields a strictly positive Kronecker-liftable margin at `d=3→4` (`r_{d->d+1} >= 3/7`).
  - **Clean kill:** On `F14-C1`, if `T2_3IS_30 + all loop + pal3` moves `4.017111` by `< 0.002` with `delta_comm > 0.005` on all 4 orbits, close the `0`-anchored degree-3 `loop`+`pal3` ansatz and pivot `F14-C1` to commutator-sector (`X_aX_b - X_bX_a`) degree-4 basis words.
- **Explicitly NOT to be re-run (dead paths closed by A1):**
  - `Cbar_7^2` `pal4` in `comm` (`24/24` duplicate-row artifact) or `T4-2` `m_2` cuts on `Cbar_7^2` `T_2^{tr}` / `T_2^{tr}+pal4` (`0.000000` move at `4.05513`).
  - `T4-2` cuts on `C_7^2` `k=11` (`T_2^{tr} + O = 11I` already infeasible with `0` cuts).
  - Literal `T1-2` `P_d` (`supp <= W, hat_p|_{B_0\{0\}} = 0` — proved empty).
  - Claiming `T4-2` proves unconstrained $\alpha_{\mathrm{tr}}(C_7) = 3$ (it proves $\alpha_{\mathrm{tr}}^{\mathrm{hom}}(C_7) = \alpha_{qc}(C_7) = 3$).

---

### Move 21 (Rank #3) — Dual-Track Resolution: Full `E_+*(S)` Scaling (`Route B`, `Theta_lin`) & `Track W` Balanced-Phase `D > 1.011972` (`T3-1` / `T3-2`)

- **Exact scope:**
  - **21a (`Route B`):** `Theta_lin(C_7) < vartheta` (strictly linear/coset-union codes — NOT unrestricted $\Theta(C_7)$).
  - **21b (`Track W -> H_6`):** `Asymptotic LB > C23` (capped at `3.2589102249`) + narrow `T3-2` non-product dislocation check (`d=3,4`, non-cyclic `A_d`).
- **Exact mathematical target:**
  - **21a:** Compute **full `E_+*(S)`** (direct primal/dual LP/SDP, **not** `core_type_L2`) on `r = 8..10` Edmonds-repaired cuts and track `log(E+*)/r` and `n_Z / F_0^r` beyond `Y8_neg` (`2.2456`, `0.1011`). Test whether `E_+*` is bounded below exponentially (`>= c^r`) when `n_Z / F_0^r` is controlled.
  - **21b:** Test heavy-root-free mixed-`{1,2,3}` Poisson hypergraph packing over $S_1 \sqcup S_2 \sqcup S_3$ ($r = t\,L(1,1)$) against the **A1-corrected density threshold `D > 1.011972`** (cite `Stage 36 Thm T36-2.3` for `a=b=1`!) plus exact `C_5[2,1,1,1,2]^{4,5}` MWIS vs `I_2^2 = 100` / `300`. Alongside, run a compact `d=6, 7` sparse non-cyclic `A_d = 7I_d - P_d` `sum_p < 2` check and `d=3, 4` non-product dislocation check (`>= 33` at `d=3`, `>= 108` at `d=4` — rejecting any `3×10 = 30` product lift!).
- **Compute host:**
  - **Local single-threaded macOS:** Mixed-`{1,2,3}` Poisson hypergraph density checks (`k=6..12, r=2..3`) and `d=6,7` non-cyclic `A_d` `sum_p` scan.
  - **`wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`):** `r = 8..10` full `E_+*(S)` solves; `C_5[2,1,1,1,2]^{4,5}` MWIS and `d=3,4` CP-SAT non-product cavity search.
- **Zero-shared-code falsifier / promotion gate:**
  - **21a:** Independent primal/dual gap check on `E_+*(S)` (`M_H5`, `r3_min`, `Y6_neg` replay). Promote if `log(E+*)/r` stays bounded below by `> 0.05` across `r = 6..10` with controlled `n_Z/F_0^r`; otherwise document the exact `n_Z`-blowup decay.
  - **21b:** Exact MWIS/IS certificate check (`0` edges, exact weight). Promote `Track W` iff `D > 1.011972` grows with `r` (or `C_5[2,1,1,1,2]^k^{1/k} > sqrt(10) = 3.162278`); promote `T3-2` iff a **non-product** shift clears `33` (`d=3`) or `108` (`d=4`) or a non-cyclic `A_d` (`d>=6`) achieves `sum_p < 2`.
- **Explicitly NOT to be re-run (dead paths closed by A1):**
  - `core_type_L2` / fixed-degree `poly deg=1..6` on `th_219 Edm` (`1.000000`, killed live by A1) and all monotone/exp 2–3p tilts for `r >= 4`.
  - `T3-1`'s erroneous `D > 1.0` density bar (must use **`D > 1.011972`**).
  - `T3-2`'s `d=3` 1-neighbor cyclic shifts (`0` cavities across `328/512`) or reporting `30 = 3×10` product lifts as progress.

---

## 5. Erratum Note on Move 14-1 (`IDel` Bucket 51)

> **Does `T4-1`'s `1.8020×` finding refute Bucket 51 (`Thm 14-1`)?**
> **No.** It **keeps `k = 0` (`IDel`, Bucket 51) completely intact**, and **only** kills the `k = 0` randomized-rounding witness as a **`k >= 1` marginal-realizable** autocorrelation — opening **`IDel_k` (`k >= 1`)** as a strictly stronger, unsealed hierarchy.

Precise separation:
1. **What `Thm 14-1` (`Bucket 51`) actually proves:** Under axioms `(i)–(vi)` of Move 14 (`a(0)=M`, `a(-x)=a(x)`, `a(x)=0` on edges, `0<=a(x)<=M-1`, `sum a(x)=M^2`, `hat_a(chi)>=0` — call this `IDel_0` or `IDel`), rounding `f = M_n delta_0 + lambda_n (h_1^{otimes n} - delta_0)` **unconditionally satisfies `(i)–(vi)`** for all $n \ge 8$ on $C_7$ (`D_int(7, n)^{1/n} -> vartheta(C_7)`; `n=11: M=451,573, rate=3.266376 > C23`) and all $n \ge 13$ on $C_5$ (`-> sqrt(5)`). The sparse file `idel_witness_n7_M3910.json` (`marg_sum_err = 0.0`, `min_hat = +207.24`) **remains a 100% valid `IDel_0` witness**, so Bucket 51 **stays sealed** (`IDel_0` alone cannot prove $\Theta(C_7) < \vartheta(C_7)$).
2. **What `T4-1` (`1.8020×`) actually kills:** Because the Lovász primal $h_1$ satisfies $\widehat{h_1}(\pm 3)/\vartheta_7 = \beta_0 = 0.554958$ identically, Move 14-1's `h_1^{\otimes n}` construction puts $\widehat{a}(3e_j)/M_n^2 \approx \beta_0 = 0.554958$ on every coordinate (`idel_witness_n7_M3910.json`: **`[0.554970, 0.554974]`** vs $\beta_0^2 = 0.307979$, exact ratio $1/\beta_0 = 2\cos(\pi/7) = \mathbf{1.8020\times}$). Therefore:
   - `idel_witness_n7_M3910.json` **cannot** come from any genuine independent set $I \subseteq C_7^{\boxtimes 7}$ (and is **not** feasible in `IDel_k` for any $k \ge 1$);
   - Move 14-1's `h_1^{\otimes n}` rounding proof **fails uniformly across all $n$** under `IDel_1` (adding the single 1-marginal realizability axiom $|\widehat{p_j}(\xi)|^2 = \widehat{a}(\xi e_j)/M^2$, $p_j \in \Delta(\mathbb{Z}_7)$), and its $k=2$ candidate escape `a_2` is infeasible even with arbitrary complex phases (`-0.018053`).
3. **Consequence for the atlas & Move 19:** Bucket 51 (`IDel_0`, axioms `(i)–(vi)`) should carry a 1-line **scope-clarification note** (*does not apply to `IDel_k` for $k \ge 1$*), while **Move 19** attacks the genuinely open question: whether `IDel_k` (`k = 1, 2, 3, 4`) collapses to $\vartheta(C_7)$ (via a different `>= 44.50%` non-DC $B_0$-dispersed rounding witness) or separates $\Theta(C_7) < \vartheta(C_7)$.
