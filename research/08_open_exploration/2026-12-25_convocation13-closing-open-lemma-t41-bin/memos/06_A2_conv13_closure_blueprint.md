# Convocation 13 — Chair A2 Reconciled Closure Blueprint (`Open Lemma T4-1-BIN`)

_Campaign:_ `research/08_open_exploration/2026-12-25_convocation13-closing-open-lemma-t41-bin/`  
_Chair:_ **A2 — Chief Synthesis Architect** · _Date:_ 2026-12-25 · _Anchor:_ `origin/main` `65c6a1a9b` (post-Move 52)  
_Inputs reconciled in full:_ [`00_BLACKBOARD_BRIEF.md`](00_BLACKBOARD_BRIEF.md), [`01_T1`](01_T1_conv13_algebraic_bin_t41.md)–[`04_T4`](04_T4_conv13_provocateur_closure.md), [`05_A1_conv13_redteam_audit.md`](05_A1_conv13_redteam_audit.md), and [`checks/a1_conv13_probes.json`](../checks/a1_conv13_probes.json) (`AST = 0` on `16,400` nodes, `0` warnings, `2.00 s`).  
_Scope:_ Only this file written. Zero other files modified. Zero quit talk, zero arbitrary limits or blocking gates, zero §3 resurrections.

---

## §1. Reconciled Verdict Tally (`K = 30`, 1-to-1 Match to `A1` §2) & Mandatory Override Checklist

### 1.1 Exact 30-Row Reconciled Verdict Table

Every row number, source tag, claim label, and status below matches [`05_A1_conv13_redteam_audit.md`](05_A1_conv13_redteam_audit.md) §2 row-for-row with zero drops, merges, or relabels.

| # | Source | Claim / Theorem / Erratum / Mechanism | Status | Reconciled Evidence & Exact Caveat |
| :-: | :--- | :--- | :--- | :--- |
| 1 | `T1-B` | `H^\perp` binary fluid (`49v`, `7 C_7`, exact `(49/(1+2s_0^3))^{1/3}`, `s_* = 0.592412 > C23`) | `SURVIVES (proved)` | `formula_err = 0.0` (`<= 4.3e-14`); edges from `(0,0,0)` = `{(1,1,6),(6,6,1)}`; `mu(u_1) = 0.254749` (`2.0650×` flatter than `V^n = 0.526048`). **Lower bound on `Theta^{bin}(s_0)`, NOT upper bound on `Theta(C_7)`.** |
| 2 | `T1-B` | `H^\perp × Z_7^r / (H^\perp)^2` overturns `m52a` on `C_7^{3..6}` at `s_0 = 0.580` (`18/18` pts) | `SURVIVES (proved)` | Positive `delta_root` on all `18/18` `(n,k)` pts at `0.580` (eliminates `I_367+15` snap: `3.26347 > 3.26228`, `mu = 0.3832`; `C_7^6 k=6`: `+0.01516`). At `0.600 > s_*`, `m52a` wins `C_7^{5,6}` (`k=n`: `-0.04064, -0.00493`). |
| 3 | `T1-B` | `H^\perp` is exact `u_1`-tight in anisotropic `Cbar_7^3` | `SURVIVES (proved)` | `Psi = 9.392813 == vt(Cbar_7)^3`, `mu = 0.698583`. |
| 4 | `T1-C1` | Conjecture: linear `u_1`-tight `L <= F_7^n` has `bar_mu(u_1) >= 0.254749` | `SURVIVES` | **Unproved conjecture.** Survived exhaustive `codim=1` `n=3..5` (`8, 128, 1360` tight; mins `0.254749, 0.322574, 0.363269`), `40` coset-shifts, & `21`-seed 1-flip on `C_7^3(0.580)`. Test `codim=2..4`, `n=4..10` in `M53-1`. |
| 5 | `T1-A` | Real-space `K_s` kernel identity & flat-spectrum damping autopsy of `I+{0,1}^n` | `SURVIVES (proved)` | `damp_ratio = [0.41543, 0.28883, 0.22027, 0.13546, 0.19709]` on `C_7^{2,3,4,5,8}`; `C_5` 1-axis exact `1.037855` (`33.30%` recovery). |
| 6 | `T1-A2` | Non-product parity shift `T_even/T_odd` `19.1957^k` `±3` Fourier boost as `C_7` gain engine | `WOUNDED` | `tan^2(3pi/7) = 19.195669` is exact, **but** beaten by `max(T_all, T_right)` on ALL tested `C_7^{3,4,5}` `(k, s_0=0.580)` points (`C_7^5 k=5: 0.96399 < 0.96438`). |
| 7 | `T1-C` | Discrete threshold KKT & strict separation gap `>= 1/Psi*` | `SURVIVES (proved)` | Exact 2-line `J \ {x}` / `J U {x}` proof; necessary condition only, does not close `T4-1-BIN` alone. |
| 8 | `T1-D.1/2` | `s_0/u_1` edge-amplification & `a_0`-truncated halo ceiling | `WOUNDED` | Inequalities valid, **but** arithmetic typo in `T1`: `I_367` `a_0=3` bound is **`440.07`**, NOT `404.5` (`a_0=4` is `423.10`); `D.1` permits `P_bar = 0` when `eps_n n -> inf`. |
| 9 | `T1-D.3` | `S_\tau(I)` hole-independence ceiling | `SURVIVES` | Exact Markov + Lovász bound; properly self-disclosed as slack when `eps_n n -> inf` (random translate hits `S_\tau`). |
| 10 | `T1-E` | `mu_*^{bin}(C_7; eps_0) >= c > 0 => Theta(C_7) < vt_7` & rank-`M` Lovász isometry `R_I` | `SURVIVES (proved)` | 3-line reduction & `V_I^* V_I = P_I` exact; `T1-OSL-1/2` open; bare `Tr(R_{I+T}^2)` slack (`2.6541 <` random null `3.0635`). |
| 11 | `T2-1` | `m52b` L269 `is_b0` bug & true 6-class DFT split (`doth` is `S_2 > 0`, NOT negative mixed modes) | `SURVIVES (proved)` | Verified verbatim `m52b` L269; exact `< 1e-11` match to `m52b_out.json` on `C_7^{2..5}`; `S_2` share `72.7%->90.9%`, `\|dS2\|/dneg = 5.42->2.77`. |
| 12 | `T2-2` | `r_1^{\otimes n}` adversarial counter-model defeating ALL `T subset {0,1}^n` & `tau in Delta` at `s >= u_1^n` | `SURVIVES (proved)` | Exact `< 1e-12` for all `s in {u_1, 0.58, 0.65, 1.0}`, `dl in {0, 1}`; `H_2(q_1) = 1.01337 > ln(7/vt_7) = 0.74665`. |
| 13 | `T2-2` | Passive-shift monotonicity (`T_right` weakens as `s_0 > u_1`) & `T_{u_1}` BB failure | `SURVIVES (proved)` | `C_7^5 T_all` drops by `0.97738 ≈ e^{-0.023460}` per active coord; `1_{0,1}` BB ratio `1.4740 / 1.2367 = 1.1918 > 1` (`p = 1.4454`). |
| 14 | `T2-3 / T3-1` | Universal ceiling `Psi(J; gamma_k(s_0)) <= vt_7^n` (for all `J`, `s_0 >= u_1`, `k`) | `SURVIVES (proved)` | Entrywise `W_{s_0} >= W_{u_1}` + PSD `W_{u_1}`; verified `8/8` on `m52b_out.json`. |
| 15 | `T2-4 / SLICE-m` | Unconditional slice spectral floors (`0.09058` on `C_7`, kills `q_1^{\otimes n}`) | `SURVIVES (proved)` | Exact 1D `min = 0.09058` (`{0,2,4}`), `C_5 = 0.07639`, `m=1..3` RHS `[0.09575, 0.09148, 0.09632]`. Does NOT force joint `B_0^n \ {0}` mass (`T2-OPEN-1` open). |
| 16 | `T2-3 / T3-1` | `PROOF_NOTE_BIN_T41.md` §3 L53 literal target: `ln(Psi(I_n+T; gamma_k(s_0))/\|I_n\|)/n >= c > 0` | `KILLED` | Mathematically impossible for every `c > 0` by `#14` (bounded above by `eps_n -> 0`). |
| 17 | `T3-2` | Flat-spectrum non-product `I+T` ceiling (`W_s\|_{\{0,1\}^n} > 0`) & real `C_7^{2..8}` `T_tot/DC_k > 1` | `SURVIVES (proved)` | All `C_7^{2..8}` `T_right` at `0.58^{n//2}` have `T_tot/DC_k in [1.00201, 1.04655] > 1`; `I_aneg/DC_k` tracks `-0.023738 * k`. |
| 18 | `T3` | `m52a` `C_5^5_KFchx2_defect` global-opt miss (`KF_chiral × V_1`, `7/9` pts) | `SURVIVES (proved)` | Direct check `1/psi(0.65) = 0.018400 < 0.019055`; beats `m52a` at `0.620..0.700`, ties at `0.750` (`m52a` wins `1.000`: `0.020 < 0.024`); grid `kappa_bin: 3.67324 -> 5.91395`. |
| 19 | `T3 & T4` | `C_7^2 I_10` `T_even > T_all` (`T3`) and `T_odd > T_all` (`T4`) claims | `WOUNDED` | Both numbers match real orbits (`orbit_2` = `T3`, `orbit_0` = `T4`), **but** `C_7^2` has **`3` canonical `I_10` orbits**; `orbit_1` best is `{(0,0),(0,1)}`, NOT parity! |
| 20 | `T3` | `theta_V(s_0, eps_n)` explanation of `B_half = 0.1434/0.1445` & `C_5^{2k}×{0,2}^{m_n}` decay | `WOUNDED` | Law & `n=11..420` exact to 5 decimals; **two minor errors:** `n=5` `B_half_defect_first` is **`0.26492`** (not `0.15219`), and `T3` summary #3 wrote `382×7=2674` instead of **`I_367×V_1=2569`**. |
| 21 | `T3` | `17-B3` `S_x^{(2m)}` kill of all 1-point `T4-1-BIN` routes | `SURVIVES (proved)` | Explicit `dist_inf==2` verified `m=1..4`, closed form `m=1..20`: `P(1/2) < 5/6`, `1-P(u_1) = u_1^{2m}/A_2`, `P(A_2)^{1/2m} -> 2.246980`, `P(0.58) -> 1.086932`. |
| 22 | `T3` | Bimodal-`D` `P_J(s) = 1+(s/s_0)^n` kill of non-telescoping single-shot `I+T` replacements | `SURVIVES (proved)` | `bar_mu = 0.50` identically, yet actual rate = `0.00681` (`n=100`), `0.00139` (`n=500`) `<< 0.02159`. |
| 23 | `T1–T4` | Post-Move-51 `S4` verdict: zero active competitive `S4` target; 100% Move 53 to contradiction proof | `SURVIVES` | `Q_H` lifts `[3.17738, 3.20087, 3.12974, hypo 3.17652] << C23 = 3.25884`; narrow residuals deferred. |
| 24 | `T4` | Self-Audits #2–#4 (`I_k×Z_7^{n-k}` counter-model, shrinking-window cancellation, 1-v insert-KKT collapse) | `SURVIVES` | Verified `I_2×Z_7^4 = 1211.52 > 1120` & `m52a C_7^6 k=4@0.60 = 1234.65 > 1188.75`. |
| 25 | `T4` | `M-T4-13A` (`F_I(z; u_1) <= 1`, `1-|I|/Psi >= sin^2(pi/7)(1-mu)`, BSG–PFR `NL-1/NL-2` split) | `SURVIVES` | Thms A1–A3 exact on all 6 test sets; `NL-1`/`NL-2` open; constant-`T` parity boost `WOUNDED` on `C_7^{3..5}` (`#6`). |
| 26 | `T4` | `M-T4-13B` (adaptive stopping-time path + slice `H_2(p_j) >= ln vt_7`) | `SURVIVES (proved)` | Exact Danskin/concavity + `H_2` floor (`1.8326..1.9453 >= 1.1993` on `C_7^{2..5}`); kills `I_k×Z_7^{n-k}` (`mu=0.5260`) & defect dilution (`mu=0.5528`), **cannot** alone kill true `I_n` (`mu_j === 0`). |
| 27 | `T4` | `M-T4-13C` (sub-cube carving `J subset I_n+{0,1}^n` + FD susceptibility identity) | `WOUNDED` | Disjointness, `C_5` exact `1.00000`, `Cbar_7` `{0,1}` overlap domain boundary verified; **but** `C_7^2` (`orbit_0`) `s>=0.60` wins via `1`-vertex halo `sz=11` (`mu=0.061..0.071`), and `C_7^3 S_264` **collapses to `I_33` at `s=0.600` (`mu_R1k=1.02444`)** while staying `< H^\perp` for all `s<=0.590`. |
| 28 | `52-B` | Standalone bare `I + {0, 1}^n` (at `u_1` or product shifts at `s_0 > u_1`) closing `T4-1-BIN` | `KILLED` | Capped at `vt_7^n` at `u_1`, flat-spectrum `damp_ratio = 0.135..0.289`, loses at `s_0 > u_1`, universally defeated by `r_1^{\otimes n}`. |
| 29 | `52-A` | `m52a` global-argmin claims on `C_7^{3..6}@s_0<=0.580`, `C_5^5 kappa_bin=3.673`, & finite `B_half` separation | `KILLED` | Overturned `18/18` by `H^\perp` at `0.580`, `7/9` by `KF_chiral × V_1` on `C_5^5`, and `B_half` matches `theta_V` / `C_5^{2k}×{0,2}^{m_n}`. (**`M-T4-1a-BIN` theorem itself stays `SURVIVES (proved)`!**) |
| 30 | `T1–T4` | Consolidated Move 53 Zero-Matmul Suite (`M53-1..5`, `wick` 32c CPU, `AST = 0`) | `SURVIVES` | 100% contradiction proof, exact `7`-target calibration (`len(periods)==1` asserted on `KF_chiral` & `I_3^{ch}(f)`). |

**Exact Status Tally Verification:**
- `SURVIVES (proved)`: rows `#1, 2, 3, 5, 7, 10, 11, 12, 13, 14, 15, 17, 18, 21, 22, 26` = **`16`**
- `SURVIVES`: rows `#4, 9, 23, 24, 25, 30` = **`6`**
- `WOUNDED`: rows `#6, 8, 19, 20, 27` = **`5`**
- `KILLED`: rows `#16, 28, 29` = **`3`**
- **Total:** `16 + 6 + 5 + 3 = 30`. **Exact 1-to-1 match to `A1` §2.**

### 1.2 Mandatory `A1` §4 Override Checklist (All 6 Enforced Verbatim)

- [x] **Override 1 — Retire `PROOF_NOTE_BIN_T41.md` §3 L53 literally:** The statement $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0))/|I_n|) \ge c > 0$ is **KILLED** (`#16`) by Thm `T2-3 / T3-1` (`#14`: $\Psi(J; \gamma_k(s_0)) \le \vartheta_7^n$ unconditionally for all $J$, $s_0 \ge u_1$, $k$). Replaced verbatim in §2.2 below with non-circular contradiction targets requiring **true global `Argmin` telescoping** (not single-shot `I + T`, killed by bimodal-`D` `#22`).
- [x] **Override 2 — Record both Move 52 errata prominently:**
  - `m52b_binary_inflation_wick.py` L269 verbatim: `if (xi != 0 && xi != 1 && xi != 6) is_b0 = 0;` — encodes $S_1 = \{0, \pm 1\}^n$, **not** $B_0^{\mathrm{Lov}} = \{0, \pm 1, \pm 2\}^n$. Hence `m52b`'s `doth` is strictly positive $S_2$ (`72.7%–90.9%` of $E_{u_1}(B_0 \setminus \{0\})$), **never** "negative-sign mixed modes" (`#11`).
  - `m52a` missed `H^\perp × Z_7^r / (H^\perp)^2` on **`18/18`** `(n, k)` points at `s_0 = 0.580` (overturning `I_367+15`'s `mu = 0.0204` snap on `C_7^5` with `3.26347 > 3.26228`, `mu = 0.3832`, and beating `C_7^6 k=6` by `+0.01516`), AND missed `KF_chiral × V_1` (`|J|=125`, `m = 0.04(1+2s)/5`) on **`7/9`** grid points of `C_5^5_KFchx2_defect` (`s=0.650`: exact `0.018400` vs `m52a` `0.019055`; grid `s_c_bin: 0.700 -> 0.750`, `kappa_bin: 3.67324 -> 5.91395`). **`M-T4-1a-BIN` itself stays `SURVIVES (proved)`; only `m52a`'s global-argmin and `B_half` separation claims are killed (`#29`).**
- [x] **Override 3 — Enforce hard quantifier honesty on `H^\perp` and `M-T4-13B`:** `H^\perp` only **lower-bounds** $\Theta^{\mathrm{bin}}(s_0)$ (it does **not** upper-bound $\Theta(C_7)$ or prove $\Theta(C_7) < \vartheta(C_7)$); `M-T4-13B` only kills `I_k × Z_7^{n-k}` and defect dilution (it does **not** defeat a true $I_n$ where $\mu_j \equiv 0$). **`Open Lemma T4-1-BIN` remains OPEN.**
- [x] **Override 4 — Enforce all minor errata corrections:**
  - `T1-D.2` `I_367` halo bound at `a_0 = 3` is **`440.07`**, not `404.5` (`a_0 = 4` is `423.10`).
  - `T3` `C_5^{2k} × {0,2}^{m_n}` `n = 5` `B_half_defect_first` is **`0.26492`**, not `0.15219` (`n = 11..420` match to 5 digits).
  - `I_367 × V_1` size is **`2569`**, not `2674` (`2674 = 382 × 7 = (I_367 + 15) × V_1`).
  - `C_7^2` has **`3` canonical `I_10` orbits** (`orbit_0`, `orbit_1`, `orbit_2`): never quote `T_even` or `T_odd` on `C_7^2` without naming the orbit! (`orbit_0`: `m52b` DFS, `T_even=T_odd=1.011184 > T_all=1.010908` at `k=2@0.58`, `T_all=1.033459` wins `k=1`; `orbit_1`: non-parity `{(0,0),(0,1)}` wins `1.044620@k1, 1.022579@k2, 1.002004@k2,0.60`; `orbit_2`: `T3` rep, `T_even=1.035310@k1, 1.015950@k2`.)
  - `T4` `mu_2 R_1(0.62)^2` exact value is **`1.02400`**, not `1.023`. (Also note `A1` `orbit_0` `C_7^2 S_40` at `0.580` gives `10.47997, sz=25`, whereas `T4` reported `10.51356, sz=24` without specifying orbit — always record orbit ID in Move 53!)
- [x] **Override 5 — Zero §3 resurrections & full 7-target calibration:** Zero 1-point Galois norm (`T1-C3-U` / `B50` / `17-B3`), zero fixed-level `P_0`-loc `m_n^{qc}` / `m_4^{qc}` (`52-C` / `B49` / `S29-A1.5`), zero `S4-PIVOT-1/2` (`51-A/B`), zero standalone bare `I + {0, 1}^n` (`52-B`), zero naive `W_B0_frac -> 0`, `M-T4-2`, `49B W(y)/U^3`, `T4-KILL-1`, `k=1` saturation, `RLT-3 A2`, `Track M`, `Cay(S_7)`, `IDel` (`B51`), `H_9^4/H_12^3` polish, or `B16/B38/B39` cones. Every Move 53 script asserts `len(periods) == 1` on `KF_chiral` and `I_3^{ch}(f)`, restricts `Cbar_7` carving away from `{0, 1}^n`, and checks `17-B3` `S_x^{(2m)}` immunity.
- [x] **Override 6 — 100% contradiction-proof Move 53 priority order:** Follows `A1` §4.6 verbatim (`M53-1 -> M53-2 -> M53-3 -> M53-4 -> M53-5`). All `S4` equality work is deferred (zero active competitive `S4` target post-Move 51-A/B; only plain `Q_H`, growing-block substitution beyond `d = 700`, and `alpha >= 4`-constrained `p = 1` foliations remain untested residuals, none prioritized for Move 53).

---

## §2. Surviving Proof Architecture to Close `Open Lemma T4-1-BIN`

### 2.1 Ground-Truth Corridor & Exact Obstruction Matrix Count (Unchanged)

- **Corridor (both `<` and `=` remain OPEN):**
  - Lean 4 certified lower bound: `3.258840066218353` (`ShannonC7/Main.lean`, 74 files, 20,010 thms, `0 sorry`)
  - `d = 700` `C23` lower checkpoint: `3.2588407547461085` (Cycle24A `3.2588407547489267`; ext `3.258840854198368...`, not re-audited)
  - Lovász theta upper bound: `3.3176672073940954` (`vt(Cbar_7) = 2.109916264437976...`, `F_0 = 1.5724165...`, `c_2 = 0.8019377358048383`, `c_3 = 0.35689586789220956`, `u_1 = 0.5549581320873712`, log-gap `0.0178903522`)
- **Obstruction matrix (`docs/OBSTRUCTION_MATRIX.json`):** **`49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`** (never write "51 closed").

### 2.2 Corrected Non-Circular Contradiction Targets (Replacing Killed `PROOF_NOTE` §3 L53)

By the unconditional universal ceiling (**`#14`, `PROVED`**), $\Psi(J; \gamma_k(s_0)) \le \Psi(J; u_1^n) \le \vartheta_7^n$ holds for every nonempty $J \subseteq \mathbb{Z}_7^n$, every $k$, and every $s_0 \ge u_1$. Therefore **the killed literal target $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0))/|I_n|) \ge c > 0$ is permanently retired**.

The **exact, valid, non-circular routes** to prove $\Theta(C_7) < \vartheta(C_7)$ from the proved `M-T4-1a-BIN` / `M-T4-13B` staircase (with **true global `Argmin` telescoping**, never single-shot `I + T` due to bimodal-`D` `#22`) are:

1. **Route I — Staircase Activity Floor (`Open Lemma T4-1-BIN`, corrected):** Prove there exist fixed $s_0 \in (u_1, 0.58]$, $\theta_0 \in (0, 1)$, and $c > 0$ such that for all sufficiently large $n$:
   $$\frac{1}{n}\sum_{k=\lceil \theta_0 n\rceil}^{n} \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \;\ge\; c > 0, \qquad \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) := \sup_{J^* \in \operatorname{Argmin} M_n^{\mathrm{bin}}(\gamma_k(s_0))} \frac{1}{k}\sum_{j=1}^{k}\mu_j(\gamma_k(s_0); u_{J^*}).$$
   By `M-T4-1a-BIN` (`SURVIVES (proved)`), this forces $\ln\vartheta(C_7) - \frac{1}{n}\ln\alpha(C_7^{\boxtimes n}) \ge (1 - u_1/s_0)c > 0$.  
   *(Equivalent adaptive formulation via `M-T4-13B`, **`#26`**, `SURVIVES (proved)`: exhibit a monotone stopping surface $\Sigma \subset [u_1, s_0]^n$ and a binary competitor beating every $I_n$ of size $\vartheta_7^n e^{-\varepsilon_n n}$ so no adaptive path $\Gamma: u_1^n \to s_0^n$ stays inside $\max_j \mu_j \le \delta$.)*

2. **Route II — Contradiction Inflation / `c_0 - C\varepsilon_n` Form (replacing `PROOF_NOTE` §3 L53):** Assuming for contradiction $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ with $\varepsilon_n \to 0$, prove there exist constants $c_0 > 0, C \ge 0$ (and a positive fraction of $k$) and binary subsets $J_n$ (e.g., global minimizers or carved subsets $J_n \subseteq S_n$) such that:
   $$\frac{1}{n}\ln\frac{\Psi(J_n; \gamma_k(s_0))}{|I_n|} \;\ge\; c_0 - C\,\varepsilon_n,$$
   which contradicts $\frac{1}{n}\ln(\Psi(J_n; \gamma_k(s_0))/|I_n|) \le \varepsilon_n$ once $(C+1)\varepsilon_n < c_0$. *(Or equivalently, in `M-T4-13C`, prove a supercritical carving gain $\ge c_0 - C\varepsilon_n$ on $J_n \subseteq S_n$ — recognizing `C_7^3 S_264`'s `s = 0.600` collapse in `#27` already warns that carving inside $S_n$ alone may fail past $\mu_n R_1^k > 1$!)*

3. **Route III — Direct `u_1`-Face Binary Activity Constant & Non-Separable Lovász Isometry (`T1-E`, `#10`, `SURVIVES (proved)`):** Prove there exist $\varepsilon_0 > 0, c > 0$ such that:
   $$\mu_*^{\mathrm{bin}}(C_7; \varepsilon_0) \;:=\; \liminf_{n\to\infty} \min_{\substack{\emptyset \neq J \subseteq \mathbb{Z}_7^n \\ \Psi(J; u_1^n) \ge \vartheta_7^n e^{-\varepsilon_0 n}}} \bar{\mu}_n(u_1^n; u_J) \;\ge\; c > 0.$$
   *3-line proof:* every independent set $I_n$ has $\bar{\mu}_n(u_1^n; u_{I_n}) = 0 < c$, forcing $|I_n| = \Psi(I_n; u_1^n) < \vartheta_7^n e^{-\varepsilon_0 n}$. Equivalent operator handle: the exact rank-$M$ orthogonal projection $R_I := V_I V_I^*$ inside $\mathcal{H}_{B_0}$ ($V_I := W_{u_1}^{\otimes n/2} P_I$, $V_I^* V_I = P_I$, $0 \preceq R_I \preceq W_{u_1}^{\otimes n}$, $\|R_I e_0\|_2^2 = M/\vartheta_7^n = e^{-\varepsilon_n n}$, $(R_I)_{\xi,\eta} = \sqrt{\lambda_{u_1}(\xi)\lambda_{u_1}(\eta)}\,\widehat{\mathbf{1}_I}(\xi-\eta)/7^n$), coupling `B_0` pairs directly across `C_1` `±3` flips.

### 2.3 Exact Role of `H^\perp` and `CONJECTURE T1-C1` (Strict Quantifier Honesty)

- **`H^\perp := \{(x_1, x_2, x_3) \in \mathbb{Z}_7^3 : x_1 + 2x_2 + 3x_3 \equiv 0 \pmod 7\}` (`#1–#3`, `SURVIVES (proved)`):**
  - `49` vertices, `7` disjoint $C_7$'s, `2`-regular (edges from `(0,0,0)` are $\pm(1,1,6)$).
  - Exact formula for all $m \ge 1, s_0 \in [u_1, 1]$ (`formula_err = 0.0`):
    $$\Psi\bigl((H^\perp)^m; s_0^{3m}\bigr)^{1/(3m)} = \left(\frac{49}{1 + 2s_0^3}\right)^{1/3}, \qquad \bar{\mu}\bigl((H^\perp)^m; s_0^{3m}\bigr) = \frac{2s_0^3}{1 + 2s_0^3}.$$
  - Key values: `3.317667` (`mu = 0.254749`) at `u_1`, **`3.278716` (`mu = 0.280691`) at `0.580`**, crossover vs `C23` (`3.2588407547461085`) at **`s_* = 0.59241161` (`mu = 0.293693`)**. Exact `u_1`-tight in anisotropic `Cbar_7^3` (`Psi = 9.392813 = vt^3`, `mu = 0.698583`).
  - Overturns `m52a` on all **`18/18`** `(n, k)` points on `C_7^{3..6}` at `s_0 = 0.580` (replacing `I_367+15`'s `mu = 0.0204` snap on `C_7^5 k=5` with `3.26347 > 3.26228`, `mu = 0.3832`, and beating `C_7^6 k=6` by `+0.01516`).
  - **QUANTIFIER HONESTY (mandatory):** `H^\perp` proves a sharper **LOWER** bound $\Theta^{\mathrm{bin}}(s_0) \ge (49/(1+2s_0^3))^{1/3}$ on the *binary-subset relaxation* $\Theta^{\mathrm{bin}}(s_0)$ (where $\Theta(C_7) \le \Theta^{\mathrm{bin}}(s_0) \le \vartheta(C_7)$). It is **NOT** an upper bound on $\Theta(C_7)$: if $\Theta(C_7) = \vartheta(C_7)$, independent sets $I_n$ beat $(H^\perp)^m$ at `s_0 = 0.580` once $\varepsilon_n < 0.011810$. Its real structural role is (a) serving as the **true baseline** for `M-T4-1a-BIN` benchmarks at $s_0 \le s_*$ and (b) exposing the `2.0650×` flatter `u_1`-face binary fluid ($\mu(u_1) = 0.254749$ vs $V^n$'s $0.526048$).
- **`CONJECTURE T1-C1` (`#4`, `SURVIVES` — unproved conjecture):** For every $n \ge 1$ and every linear subspace $L \le \mathbb{F}_7^n$ with $d_{\mathrm{Lee}_\infty}(L^\perp) = 3$ (equivalently $\Psi(L; u_1^n) = \vartheta_7^n$),
  $$\bar{\mu}_n(u_1^n; u_L) \;\ge\; \frac{2u_1^3}{1 + 2u_1^3} = 0.25474932\dots,$$
  with equality iff $L$ is $B_n$-equivalent to $(H^\perp)^m$ ($3 \mid n$).
  - *Status:* Survived exhaustive `codim = 1` scans on `n = 3..5` (`8, 128, 1360` tight; mins `0.254749, 0.322574, 0.363269`), `40` coset-shifts, and `21`-seed 1-flip descent on `C_7^3(0.580)`. Notice `T1-C1` is strictly weaker than `T1-OSL-1` (linear subspaces only, not nonlinear sets), yet falsifiable at scale in `M53-1` — and paired with a `codim = 2..4` + nonlinear `u_1`-face check it maps the exact binary `u_1`-face floor!

### 2.4 Surviving Proof Architecture — Exact Open Sub-Lemmas & Why Every Closed Bucket Is Bypassed

```mermaid
flowchart TD
    B["PROVED Backbone: M-T4-1a-BIN (#29 note) + M-T4-13B adaptive (#26) + H^perp baseline (#1-#3) + T1-C KKT (#7) + T1-E R_I (#10) + T2-4 slice floor (#15)"]
    B --> O1["OPEN: T2-OPEN-1 (Joint B_0^n \ 0 coupling beyond slice marginals)"]
    B --> O2["OPEN: T1-OSL-1 / T1-C1 (mu_*^{bin}(C_7; eps_0) >= c > 0; linear T1-C1 >= 0.254749)"]
    B --> O3["OPEN: T1-OSL-2 (Non-separable R_I^2 = R_I + {0,1}^{7^n} + W_{s_0} rigidity)"]
    B --> O4["OPEN: M-T4-13B Stopping Surface (kill true I_n, not just I_k x Z_7^{n-k})"]
    B --> O5["OPEN: NL-1 / NL-2 (T4-13A copositivity) & T4-13C supercritical carving (if M53-3 lives)"]
    O1 --> G["Goal: bar_mu_{n,k}^{bin}(s_0) >= c > 0 or mu_*^{bin} >= c > 0"]
    O2 --> G
    O3 --> G
    O4 --> G
    O5 --> G
    G --> T["Theta(C_7) < vartheta(C_7)  (BOTH < and = remain OPEN)"]
```

**Exact Open Sub-Lemmas standing between Move 52 and $\Theta(C_7) < \vartheta(C_7)$:**

| Open Sub-Lemma | Exact Statement Needed | Current Honest Gap |
| :--- | :--- | :--- |
| **`T2-OPEN-1`** | Joint $B_0^n \setminus \{0\}$ coupling: rule out $\sum_{\xi \in B_0^n \setminus \{0\}} \Lambda_{u_1^n}(\xi) q_{I_n}(\xi) \to 0$ on binary $I_n \subseteq C_7^{\boxtimes n}$ (while allowing it on `KF_chiral`, `I_3^{ch}(f)`, `C_5^{2k}×{0,2}^{m_n}`). | `T2-4 / SLICE-m` (`#15`) forces marginal $B_0^m \setminus \{0\}$ mass (`>= 0.09148..0.09632`), **but** marginal mass can pair with $\xi_{-A} \notin B_0^{n-m}$ (exact behavior of `KF_chiral` and `I_3^{ch}(f)`!). |
| **`T1-OSL-1`** | $\exists \varepsilon_0 > 0, c > 0$ with $\mu_*^{\mathrm{bin}}(C_7; \varepsilon_0) \ge c > 0$ (Rule out binary $J_n$ with $\Psi(J_n; u_1^n) \ge \vartheta_7^n e^{-\varepsilon_0 n}$ and $\bar{\mu}_n \to 0$). | When $\varepsilon_n \to 0$ with $\varepsilon_n n \to \infty$ (e.g., $n^{-1/2}$), `T1-D.1` permits $\bar{P} = 0$, `T1-D.3` permits random translates inside $S_\tau(I)$, and $\|R_I e_0\|_2^2 = e^{-\varepsilon_n n} \to 0$. |
| **`T1-C1`** | Linear `u_1`-face-tight $L \le \mathbb{F}_7^n$ satisfies $\bar{\mu}_n(u_1^n; u_L) \ge 0.25474932$ (equality iff $(H^\perp)^m$). | Proved on `n=3..5, codim=1` and sampled `codim=2`; open for general `(n, codim)` and **does not** by itself cover nonlinear $J \subseteq \mathbb{Z}_7^n$. |
| **`T1-OSL-2`** | Non-separable idempotence rigidity: $R_I^2 = R_I$ ($\operatorname{rank} R_I = M$) + $\mathbf{1}_I \in \{0,1\}^{7^n}$ + indefinite $W_{s_0}$ ($s_0 \in (u_1, 0.58]$) forbids $\frac{1}{n}\ln\|R_I e_0\|_2^2 \to 0$. | Bare $\operatorname{Tr}(R_{I+T}^2)$ is slack (`2.6541 <` random null `3.0635`); needs explicit binary integrality coupling across `B_0 × C_1`. |
| **`M-T4-13B` (open `T4-13B`)** | Exhibit a monotone stopping surface $\Sigma \subset [u_1, s_0]^n$ and binary competitor beating every $I_n$ of size $\vartheta_7^n e^{-\varepsilon_n n}$ so no adaptive path stays in $\max_j \mu_j \le \delta$. | `M-T4-13B` (`#26`) **already** kills `I_k × Z_7^{n-k}` (`mu = 0.5260`) and defect dilution (`mu = 0.5528`), **but** cannot alone defeat a true $I_n$ ($\mu_j \equiv 0$ everywhere). |
| **`NL-1 / NL-2` (`T4-13A`) & `T4-13C`** | `NL-1` (high additive energy $U \le \mathbb{F}_7^n$) / `NL-2` (low energy) binary copositivity of $F_I$ (`#25`), OR supercritical carving `J subset S_n` (`#27`). | Constant-$T$ parity boost already `WOUNDED` on `C_7^{3..5}` (`#6`); carving `S_264` collapsed at `0.600` (`#27`), so `M53-3` & `M53-4` are decisive falsifiers. |

**Why Every Major Closed Bucket Is Explicitly Bypassed:**
- **`17-B3 / Bucket 50` (1-point Galois norm / $S_x^{(2m)}$):** Bypassed — zero 1-point `P_x(u_1)` locality or orbit-separable group-ring norm is used; `T1-E` couples all Galois orbits via non-separable $R_I^2 = R_I$, `T1-D.3` uses global Markov $\mathbb{E}_x[P_x] = e^{-\varepsilon_n n}$, and `T2-4` uses global binary slices.
- **`52-C / B49 / S29-A1.5` (fixed-level $P_0$-loc `m_n^{qc}` scaling):** Bypassed — zero fixed-level quantum/tracial NPA-2 hierarchy or $d \to d+1$ `r_{2->3}` extrapolation; `M-T4-1a-BIN` is exact classical binary combinatorics for all $n$.
- **`T4-KILL-1` (`Phi_Sh / psi_n / T2-1 / M-T3-1`):** Bypassed — random sets have $\bar{\mu}(R; u_1) = 0.52605 \gg 0$ (not `0`), and `M-T4-1a-BIN` requires binary `Argmin` at $s_0 > u_1$ rather than continuous/entropy-only ratios killed by `KF_chiral` or `I_3^{ch}(f)`.
- **`49B` (`W(y)/U^3`):** Bypassed — zero `W(y)/U^3` density ratio; exact binary threshold KKT (`T1-C`) and `M-T4-1a-BIN` concavity telescoping replace continuous `C_1` heuristics.
- **`B16 / B38 / B39` (PSD / positive-map / submodular-rank cones):** Bypassed — $W_{s_0}$ for $s_0 > u_1$ is strictly **indefinite** ($\lambda_{0.58}(\pm 3) = -0.045124 < 0$) and binary subsets $\{0,1\}^{7^n}$ are strictly non-conic.
- **`S4-PIVOT-1/2` (Move 51-A/B):** Bypassed — deferred completely; zero `Q_26` rotating templates or `S_add` chiral foliations in Move 53.
- **`r_1^{\otimes n}` (`T2-2`, `#12`) & `B09` (pure Parseval/`T_rho`):** Bypassed as targets — `r_1^{\otimes n}` kills every shift-only / pure-Parseval / Bonami–Beckner / reverse-hypercontractivity route (`BB ratio = 1.1918 > 1`), forcing every surviving lemma (`T1-C/E`, `T2-4`, `T2-OPEN-1`, `M53-3`) to invoke **binary integrality $\mathbf{1}_I \in \{0,1\}^{7^n}$** explicitly.
- **Additional closed buckets respected:** `B12` ($U^2$ `(3/7)^d`), `B19` (bare hole-set cardinality), `B26` (2-pt LP/subcube-$\alpha$ cuts), `B27` (fixed-level Lasserre), `B34` (cluster expansion/contours), `B35` (constant-$r$ `M_2(J)`), `B45` ($u_1$-face $R_2/R_J$/SDPI), `B51` (`IDel`), naive `W_B0_frac -> 0`, `M-T4-2`, `k=1` saturation, `RLT-3 A2`, `Track M`, `Cay(S_7)`, `H_9^4/H_12^3` polish.

### 2.5 Exact 7-Target Calibration Table (Mandatory Q2 Gate for Every Candidate Lemma)

Every Move 53 script MUST load and assert `len(periods) == 1` on targets #2 and #3, verify `Cbar_7` away from `{0,1}^n`, and pass all 7 targets:

| # | Calibration Target | `M-T4-1a-BIN` / `H^\perp` (`T1-B/C/E`) | `T2-1 / T2-4 / SLICE-m` (6-class DFT & Slice) | `M-T4-13B` (Adaptive Path + `H_2`) | `M-T4-13C` (Sub-Cube Carving `S_n`) |
| :-: | :--- | :--- | :--- | :--- | :--- |
| **1** | **`C_5^2 I_5`** (`vt=sqrt(5)`, `alpha=5`) | `Psi = 5.0`, `bar_mu = 0.0`, `H^\perp(C_5)=I_5`, `mu_*^{bin}(C_5; 0)=0`, exact KKT fixed pt | `max_gain == 1.000000` (all `15` `T`); `E[w]=(0.2,0.4,0.4)`, `q(B_0\0)=0`, `w_1 >= 0.0764` | `mu_j === 0` all paths; `H_2 = ln 5 = 1.6094 >= ln vt_5` | `Psi^{carve} === 5.0`, `gain === 1.000000`, `bar_mu === 0.0` |
| **2** | **True `p=1` `KF_chiral`** (`C_5^4, 25v`, **`assert len(periods)==1`**) | `Psi = 25.0`, `bar_mu = 0.0`, exact KKT fixed pt (`P_x(u_1)===1` on `I^c`) | `max_gain == 1.000000`; `E[w]=(0.2,0.4,0.4)`, `H_2/n = 1.0834`, **joint `B_0^4\0 = 0`** (flags `T2-OPEN-1`!) | `mu_j === 0` all `4` coords & paths | `Psi^{carve} === 25.0`, `gain === 1.000000`, `bar_mu === 0.0` |
| **3** | **True `p=1` `I_3^{ch}(f)`** (`C_5^6, 125v`, **`assert len(periods)==1`**) | `Psi = 125.0`, `bar_mu = 0.0`, exact KKT fixed pt (`P_x(u_1)===1` on `I^c`) | `max_gain == 1.000000`; `E[w]=(0.2,0.4,0.4)`, `H_2/n = 1.1971`, **joint `B_0^6\0 = 0`** | `mu_j === 0` all `6` coords & paths | `Psi^{carve} === 125.0`, `gain === 1.000000`, `bar_mu === 0.0` |
| **4** | **`C_5^{2k}×{0,2}^{m_n}` defect** (incl. `C_5^5_KFchx2_defect`) | Exact `KF_chiral × V_1` (`1/psi(0.65) = 0.018400`, `s_c_bin = 0.750`, `kappa_bin = 5.91395`); `n=5` `B_half = 0.16159 / 0.26492 -> 0` as `O(n^{-1/2})` | 1-axis exact `gain = 1.037855` (`33.30%` recov.); `ln g/n = O(m_n/n) -> 0` | Flips defect coords first (`mu_j = 0.5528`), zero dilution onto `C_5^{2k}` | `C_5^3_def S_80@u_1`: `gain = 1.115277` (`sz=55, mu=0.44245`); rate `-> 0` if `m_n = o(n)` |
| **5** | **Anisotropic `Cbar_7`** (`c_2=.801938, c_3=.356896, vt=2.109916`) | **`H^\perp` exact `u_1`-tight in `Cbar_7^3`:** `Psi = 9.392813 == vt^3`, `mu = 0.698583`; `W32.3` respected | Use `W_s(c_2,c_3)` & shifts `T subset {0,2}^n` (`0~2` in `Cbar_7`); inverted spectrum exact | `W(t)` non-decreasing; `Psi_2: 4.4517 -> 4.0000` | **`cbar7_01_overlaps = True`!** MUST restrict `T_x` away from `{0,1}^n` (use `{0,3}` or general `J subset V^n`) |
| **6** | **Haemers `G_27`** (`vt=9.0, alpha=6, u_1=0.2`) | `psi_V(0.2) = 9.0, mu_V = 2/3, alpha = 6`; `mu_*^{bin}(G_27; eps) > 0` for `eps < ln(9/7)=0.2513` | Non-cyclic (DFT & translation `I+T` N/A); slice floor `1 - 6/9 = 1/3` applies to `G_27^{\boxtimes n}` | `W(t)` non-decreasing (`9.0 -> 7.4074 -> 6.0`) | Generalize to `J subset I U N(I)` (no disjoint-cube block claim without Cayley group) |
| **7** | **`CYCLE17 17-B3` `S_x^{(2m)}`** (`P_3^{\boxtimes 2m}`, `|S|=m+1`) | **Immune:** `P(1/2) < 5/6`, `1-P(u_1) = u_1^{2m}/A_2`, `P(A_2)^{1/2m} -> 2.246980`, `P(0.58) -> 1.086932`; zero 1-pt Galois norm | **Immune:** single-hole set fails global KKT & slice coupling; `T2-4`/`SLICE-m` require global binary `I_n` | **Immune:** never queries 1-pt `P_x(u_1)`; global density `e^{-o(n)}` required | **Immune:** global `S_n` packing required; `M53-5` checks multi-vertex `Cov` instead |

---

## §3. Executable Zero-Matmul Move 53–54 Build & Test Blueprint (`wick` 32c CPU)

### 3.1 Strict Compute, AST, & Hygiene Specification

- **Target host:** `wick` (`/home/callard/shannon`, `.venv/bin/python -B`, `32` CPU cores, `CUDA_VISIBLE_DEVICES=""`, `TMPDIR=/home/callard/shannon/scratch`). Run `WICK_CLEAN` after each campaign step so `scratch/` and compiled binaries are clean before committing. No arbitrary time/size/line caps or blocking kill gates (runtimes below are *planning estimates only*).
- **Zero-matmul implementation primitives (`AST = 0` mandatory):**
  - Pure C99/OpenMP kernels (compiled `-O3 -march=native -fopenmp`, deleted pre-commit) + pure Python stdlib orchestrator/verifier.
  - Representations: `uint64` bitsets + `__builtin_popcountll` (sparse `S_n` packing: at `C_7^8`, `S_8 = 12,143 × 256 = 3.11M` bits ≈ `389 KB`, fits in L3 cache!), `uint8 Z/256Z` (or `uint8` indicator arrays of size `7^n`), 1D cyclic axis stencils ($O(n \cdot 7^n)$ energy/activity/KKT sweeps), and in-place radix-7 DFT (`C_7^8`: `N = 5,764,801`, `2 × 46 MB = 92 MB` for `float64` re/im).
  - **Forbidden AST tokens (checked across operators, names, attributes, AND embedded C99 string constants):** `@`/`MatMult`, `matmul`, `dot`, `vdot`, `inner`, `outer`, `einsum`, `tensordot`, `kron`, `svd`, `eig*`, `dgemm`, `sgemm`, `cblas_`, `lapack`, `blas`. **Zero conic solvers.**
  - **Mandatory script assertions:** `assert len(periods) == 1` on `KF_chiral` and `I_3^{ch}(f)`; explicit `orbit_id` recorded on `C_7^2 I_10` (`orbit_0/1/2`); `Cbar_7` carving restricted away from `{0,1}^n`; all `7` calibration targets printed in receipt JSON.
- **`S4` Verdict:** Zero active competitive `S4` target remains post-Move 51-A/B (`#23`). **100% of Move 53 targets closing the $\Theta(C_7) < \vartheta(C_7)$ contradiction proof.**

### 3.2 Exact Move 53 Priority Order (`A1` §4.6 Verbatim)

| Priority | Task ID (Est. Runtime) | Exact Build & Experiment Spec (Zero-Matmul Primitives) | Crisp Binary `PASS` | Crisp Binary `KILL` |
| :-: | :--- | :--- | :--- | :--- |
| **P1** | **`M53-1`** (`~60–120 s` est.) | **Seeded `M-T4-1a-BIN` Re-Benchmark + `T1-C1` GF(7) Search + Nonlinear `u_1`-Tight Hunt.** Re-run `C_5^5` (`KF_chiral × V_1` check), `C_5^7`, `C_7^{3..6}` at `s_0 in {0.560, 0.570, 0.574, 0.580, 0.590, 0.600}` **seeded with** `(H^\perp)^m`, `H^\perp × Z_7^r`, `KF_chiral × V^{n-4}`, `I_m × V^{n-m}`, `J_2^* × V^{n-2}`, `I_367 × V_1` + 1-flip threshold-KKT descent (`T1-C`), checking greedy adaptive `M-T4-13B` path & `m_over_mprod` vs `I_k × Z_7^{n-k}`. Run bitset/GF(7) zero-matmul `d_{Lee_inf}(L^\perp) = 3` backtracker for `n = 4..9`, `codim = 1..4` (+ `n = 10, codim = 3` guided) testing **`Conjecture T1-C1`**, plus fiber-twisted nonlinear `u_1`-tight search in `C_7^{4..6}`. | **`T1-C1` PASS:** `0` linear `u_1`-tight `L <= F_7^n` with `mu(u_1) < 0.254749 - 1e-9` across all tested `(n, codim)`, exact `KF_chiral × V_1 = 0.018400 @ 0.650` recovered (`<= 1e-12`), `0` concavity violations, AND any nonlinear `J` beating `H^\perp` at `0.580` is isolated cleanly. | **`T1-C1` KILL:** ANY linear `u_1`-tight `L <= F_7^n` with `mu(u_1) < 0.254749 - 1e-9` (immediately record `Psi(L; 0.580^n)^{1/n}` vs `3.27872` and `3.31767`!). **Padding KILL** on `B_half`: `C_7^{6,7}` collapse to `max(H^\perp × Z_7^r, I_m × V^{n-m})` past `k_V`. |
| **P2** | **`M53-2`** (`~60 s` est.) | **Fixed 6-Class Radix-7 DFT + `R_I` + `L^2`-to-$V_Q$ + Exact KKT & `S_{0.5}(I)` Audit.** Output all 6 exact classes ($S_{\mathrm{dc}}, S_1, S_2, S_{\mathrm{neg,odd}}, S_{\mathrm{neg,even}}, S_{\mathrm{null}}$ — fixing `m52b` L269!) for `I_n` (`C_7^{5..8}`, `I_367..I_12143` side-by-side to control `I_6`'s slack) AND `M53-1` minimizers `J*` (`C_7^{5..7}, k = n-2..n, s_0 = 0.580`). Add matched-size random-set null (`100` draws) for `I + {0,1}^n` (`damp_ratio`), `M53-T2-C` `dist_{L^2}(1_I, V_Q)^2 / |I|` & nearest-binary error of `P_Q(1_I)`, exact `T1-E` `R_I` `B_0 × C_1` spectrum, and `T1-C/D` `P_x(u_1)` / `S_{0.5}(I)` vs `1 - 2e^{-eps_n n}` + KKT escape descent from `I_n` at `s_0 in {0.570, 0.580, 0.600}`. | All 3 exact `C_5` controls give `E_{u_1}(S_1+S_2) <= 1e-12`, `E[w]=(0.2,0.4,0.4)`, `dist_{L^2} == 0`, `S_{0.5} == empty`, `Phi(I)=I`; on `C_7^{5..8}`, `S_2 / (S_1+S_2) >= 0.70`, `J*(k=n-2)` keeps `bar_mu >= 0.30`, `dist_{L^2}(1_I, V_Q)^2 / |I|` stays flat/rising `n=4->8` (while dropping as `m_n/n` on `C_5` defects), AND KKT descent escapes `I_n` to `mu >= 0.20` beating `H^\perp × Z_7^r`. | **`S_2`-fluid KILL:** `C_7^{7,8}` drops `S_2/(S_1+S_2) < 0.50` or `J*(k=n-2)` falls to `bar_mu < 0.10`. **`V_Q`-idempotence KILL:** `dist_{L^2}(1_I, V_Q)^2 / |I|` decays faster than `0.85^n`. **Local-descent/`S_{0.5}` KILL:** descent stalls at `I_n + O(1)`-halo `< H^\perp` while `|(I_n+t) cap S_{0.5}| / |I_n| -> 1`. |
| **P3** | **`M53-3`** (`~3–10 m` est.) | **Sparse `uint64`/1D-Stencil Sub-Cube Carving `J subset S_n = I_n + {0,1}^n` (`M-T4-13C`) on `C_7^{5..8}`.** Test `(s_0, k) in {0.575, 0.580, 0.590, 0.600, 0.620} × {n//2, 2n//3, n}` with 32c C99 incremental 1-flip + `T_x` block-flip ILS inside `S_n` (record exact `orbit_id` on `C_7^2`!). Measure `gain_carve`, **`bar_mu_carve`** (explicitly filtering `+O(1)` halos like `C_7^2 orbit_0 sz=11, mu=0.061..0.071`!), supercritical **`mu_n R_1(s_0)^k > 1.05`**, comparison **against `H^\perp × Z_7^r`**, AND 2-state Gibbs variance `Var_pi(bar_mu_k)` (`beta = 20, 50, 100`). Run `C_5^2, KF_ch, I_3^{ch}` (`gain === 1.000000`), `C_5^{3,5}` defects, and `Cbar_7` (`T_x` away from `{0,1}^n`). | **PASS (Supercritical bulk carving lives):** On `C_7^{5..8}`, `gain_carve > 1.005` AND bulk **`bar_mu_carve >= 0.15`** persist past **`mu_n R_1^k > 1.05`** (not `+O(1)` halos!), with `gain_carve` growing in `n` (and `C_5` exact `1.000000`); track explicitly whether it beats `H^\perp × Z_7^r` at `s_0 <= s_*`. | **KILL (`S_n`-carving retired):** `S_n` collapses to `I_n` or `I_n + O(1)`-halo (`bar_mu_carve < 0.10` or `gain_carve -> 1.000`) once `mu_n R_1^k > 1.05` (matching `C_7^3 S_264` at `0.600`: `mu_R1k = 1.02444, gain = 1.00000`!). |
| **P4** | **`M53-4`** (`~30 s` est.) | **Non-Product `T subset {0,1}^n` (`uint64` ILS) + `D`-Histogram Audit.** Compute `F_I(z; s)` on `{-1,0,1}^n` for `C_7^{2..8}` (all 3 `I_10` orbits labeled separately!) + max-rate linear `U <= F_7^n` (`NL-1`, `n=4..7`), plus `C_5` controls & defects, at `s_0 in {u_1, 0.580, 0.600}`, `k in {n//2, n}`. Test `T_all, T_right, T_even, T_odd, T_H`, Hamming slices, `F_2`-linear codes, `uint64` 1-flip ILS on `T`, and continuous `tau in Delta({0,1}^n)` exponentiated gradient. Record exact `D = 0..k` histograms on `J*` and `I_n + T` (`ln(P(s_0^k)/P(u_1^k))/k` vs `(1 - u_1/s_0) bar_mu_k`). | **`T1-A2 / M-T4-13A` PASS:** Controls `max_gain == 1.000000`, AND some non-product `T` drives **`T_tot / DC_k < 0.98`** (trending down `n=4->8`) with `gain > 1.000` at `mu_n R_1^k > 1.02` (or `ln(gain)/n` rising on `odd k` `n=5->7`). **`D`-shortcut PASS:** unimodal/log-concave `D` with ratio `>= 0.8`. | **`T1-A2 / I+T` KILL:** `T_tot / DC_k >= 1.000` and best non-product `T` fails to beat `max(T_all, T_right)` by `>= +0.005` on `C_7^{7,8}` (`k >= n/2`). **`D`-shortcut KILL:** bimodal `D` with ratio `< 0.5` -> enforce strict coordinate-by-coordinate `Argmin` telescoping permanently. |
| **P5** | **`M53-5`** (`~60 s` est.) | **Multi-Vertex `17-B3`-Immune `Cov(Y_Lov(x), Y_Lov(x'))` Census.** Across adjacent outside-vertex pairs `x ~ x'` (and distance-2 pairs) on `I_367..I_12143` (`C_7^{5..8}`), extract neighborhood vectors, check `S_x^{(2m)}`-packing prevalence, and measure `Cov(Y_Lov(x), Y_Lov(x'))` vs matched random-MIS nulls (`100` draws) and all 3 exact `C_5` controls (`Var(Y_Lov) === 0`). | Statistically significant (`> 3 sigma` vs matched random-MIS nulls) multi-vertex `Cov` scaling stably across `n = 5..8` that single-hole `S_x^{(2m)}` cannot reproduce. | `Cov -> 0` or sits within `1 sigma` of matched random-MIS nulls across `n = 5..8` — closing single-step Lovász neighbor covariance as an open invariant. |

*(Every sub-task above also records `C_5^{2k}×{0,2}^{m_n}` matched `s_0/u_1` scaling `0.6392, 0.6459`, `I_n + {0, e_j}` batch test `E[d_{u_1}(x+e_j)] < u_1/0.580 = 0.95682`, and `m_over_mprod` vs `I_k × Z_7^{n-k}`.)*

### 3.3 Move 54 Conditional Branching Tree

- **If `M53-1` finds a linear or nonlinear `u_1`-tight set with `mu(u_1) < 0.254749`:** Dissect its exact algebra/coset structure (`T1-C1` refuted!) and measure whether its `Psi(J; 0.580^n)^{1/n}` marches from `3.27872` toward `3.31767` (mapping the true binary `u_1`-face boundary and guiding exact `T1-OSL-1` formulation). If **`T1-C1` holds** across all `(n, codim)` up to `n = 10` with `0` counterexamples: launch a Move 54 algebraic proof sprint proving `Conjecture T1-C1` first (minimal linear-code `u_1`-face theorem!), then investigate nonlinear generalizations (`KF_chiral`-analogs in $\mathbb{Z}_7^n$!).
- **If `M53-2` shows `dist_{L^2}(1_I, V_Q)^2 / |I|` stays flat/rising AND `S_2` share `>= 0.70`:** Focus Move 54 on proving **`T2-OPEN-1`** (Fourier-idempotence coupling from `T2-SLICE-m` marginals into joint `B_0^n \ {0}` mass, exploiting `lambda_{u_1}(±3) == 0` in `C_7` vs `C_5`'s `p=1` codes) and **`T1-OSL-2`** (`R_I^2 = R_I` + `{0,1}^{7^n}` across `B_0 × C_1`). If `dist_{L^2}/|I|` decays faster than `0.85^n`, drop unweighted `V_Q` distance and work directly in $\Lambda_{u_1}$-weighted / $W_{s_0}$-coupled norms.
- **If `M53-3` PASSES (`gain_carve > 1.005`, `bar_mu_carve >= 0.15` at `mu_n R_1^k > 1.05`):** Extract the local distance-2 carving rule $T_x = \phi(\text{local contacts of } I_n \text{ near } x)$ and run a Move 54 proof sprint bounding $\mathbb{E}[\mathbf{1}_{T_x}^\top W_{\mathbf{s}}^{(x-y)}\mathbf{1}_{T_y}]/\mathbb{E}[|T_x|]^2$ via discrete Fourier / LLL averaging over $x \in I_n$ (paired with `M-T4-1a-BIN` + Thm C1). If **`M53-3` KILLS** (collapses past `mu_n R_1^k > 1.05` like `C_7^3 S_264`), retire $S_n$-only carving cleanly and move outside $S_n$ into the $7^n \setminus S_n$ voids (guided by `M53-2`'s threshold-KKT escape witness) AND/OR `Seam S2/S3` non-binary operator extremes.
- **If `M53-4` finds a non-product `T` with `T_tot / DC_k < 0.98` and `gain > 1` past `mu_n R_1^k > 1.02`:** Promote `M-T4-13A` (`NL-1`/`NL-2`) into a Move 54 BSG–PFR copositivity proof track. Otherwise retire standalone `I + T` (product AND non-product) permanently as a proof engine.
- **If `M53-5` finds `> 3 sigma` multi-vertex `Cov` scaling stably across `n = 5..8`:** Formalize that exact multi-vertex `x ~ x'` observable as a `17-B3`-immune replacement for retired 1-point `P_x(u_1)` bounds. Otherwise close neighbor-Lovász covariance cleanly and concentrate Move 54 entirely on the surviving global binary-fluid (`M53-1/2`) and void-escape mechanisms.

---

## §4. Hygiene & Reconciliation Receipt

- **Single file written:** `memos/06_A2_conv13_closure_blueprint.md`. Zero other files touched (`ShannonC7/`, `papers/`, `RESULTS.md`, `memory/`, `PLAN.md`, `docs/`, `research/campaigns.json`, `00..05`, and `checks/` all untouched).
- **Exact 30-row tally:** `SURVIVES (proved): 16` + `SURVIVES: 6` + `WOUNDED: 5` + `KILLED: 3` = **`30`** (1-to-1 match to `A1` §2).
- **All 6 `A1` §4 overrides enforced verbatim** (§1.2), zero §3 sealed-item resurrections, all 7 calibration targets explicit (§2.5), zero arbitrary limits or quit talk, and Move 53 priority order `M53-1 -> M53-2 -> M53-3 -> M53-4 -> M53-5` strictly zero-matmul (`AST = 0`, `wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`).
