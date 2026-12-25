# Chair T3 Memo — Adversarial Stress-Test of `Open Lemma T4-1-BIN`, `I + T`, and Post-Move-51 `S4` Verdict (`Convocation 13`)

_Date: 2026-12-25 · Anchor: `origin/main` `65c6a1a9b` (post-Move 52) · Chair: **T3 — Constructive Equality Theorist** (strongest possible adversary to `Open Lemma T4-1-BIN` and `I + T`) · Scope: This memo only; zero other files modified, zero stray scripts or binaries._

> **Bottom Line (5 Sentences):**
> 1. **PROVED — `PROOF_NOTE_BIN_T41.md` §3's literal stated target is mathematically impossible:** because $W_{s_0} \ge W_{u_1}$ entrywise for every $s_0 \ge u_1$ and $W_{u_1^n} \succeq \vartheta_7^{-n}\mathbf{1}\mathbf{1}^\top$, **every** nonempty $J \subseteq V^n$ (in particular every $I_n + T$ for product or non-product $T \subseteq \{0, 1\}^n$) obeys $\Psi(J; \gamma_k(s_0)) \le \vartheta_7^n$, so $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0))/|I_n|) \le \varepsilon_n \to 0$ — no constant $c > 0$ can exist.
> 2. **PROVED — Product *and* non-product `I + T` fail on flat-spectrum sets at $s_0 > u_1$, and fail to beat $\mathrm{DC}_k$ even on `C_7^{2..8}`:** since $W_{\mathbf{s}}|_{\{0,1\}^n} \succ 0$ strictly for all $s_j \in [0, 1)$, no $T \subseteq \{0, 1\}^n$ pushes a flat-spectrum set below $\mathrm{DC}_k(1 - 1/|I_n|)$ (forcing `gain < 1` once $k/n > \theta_V(s_0, \varepsilon_n) \to 0$); even on real `C_7^{2..8}` at `s_0 = 0.580, k = n//2`, `T_tot / DC_k` stays in `[1.002, 1.047] > 1`, though non-product `T_even = {(0,0),(1,1)}` strictly beats product `T_all` on `C_7^2 I_10` (`1.03531` vs `1.02918` at `k=1`, `1.01595` vs `1.00663` at `k=2`).
> 3. **PROVED + EMPIRICAL — `M-T4-1a-BIN` is sound, but Move 52-A's `B_half = 0.1434 / 0.1445` and `s = 0.575 -> 0.580` jump match the exact uniform-fluid boundary $\theta_V(s_0, \varepsilon_n)$, and `m52a` missed `KF_chiral × V_1` on `C_5^5`:** `7/(1+2·0.580) = 3.24074` crosses `I_367^{1/5} = 3.25787` at `s_V = 0.5743` (`k_V = 3.88` on `C_7^5`), `C_7^6` (`2750` at `k=6`) is `I_367 × V_1` (`382×7=2674`) plus halo, `C_5^{2k}×{0,2}^{m_n}` drives `B_half -> 0` as $O(n^{-1/2})$ unconditionally, and `m52a`'s heuristic missed exact `KF_chiral × V_1` (`|J|=125`) on `7/8` points of `C_5^5` (`s=0.650`: `0.019055` vs exact `0.018400`).
> 4. **PROVED — Naive 1-point versions of `Open Lemma T4-1-BIN` are killed by `CYCLE17 17-B3`'s $S_x^{(2m)}$ and bimodal-$D$ pathologies:** $S_x^{(2m)}$ kills every 1-point neighborhood route (Galois norm, Subcube-Kraft `P_x(1/2) < 5/6`, Width-4 `N_4`, `u_1+u_1^2 < 1`), and a bimodal $D \in \{0, n\}$ set shows a non-telescoping `bar_mu_k(J) >= c` does NOT imply exponential decay of `P_J(u_1^k)/P_J(s_0^k)`. Any surviving proof **must** use global multi-vertex binary integrality at $s_0 > u_1$ together with true `Argmin` telescoping (or $D$-concentration).
> 5. **`S4` post-Move-51 verdict:** **No active, competitive non-retired `S4` equality construction remains** after Move 51-A/B (`Q_H^2`, `Q_H×C_7^2`, `Q_H^3` all lift to `3.130–3.201 << C23 = 3.2588`); devote **100%** of Move 53 `wick` 32c CPU (`AST = 0`) to the 5 adversarial stress tests `M53-ADV-1..5` aimed at closing the contradiction proof on $\Theta(C_7)$.

---

## 1. Mandatory Prior-Art Query Receipts (`AGENTS.md` Rule 2)

Obstruction matrix verified directly from [`docs/OBSTRUCTION_MATRIX.json`](../../../../docs/OBSTRUCTION_MATRIX.json): **`51` entries = `49 closed + B49 (positive-finite-d) + B50 (closed-duplicate-diagnostic)`** (never "51 closed").

| Tool & Exact Query | Result Summary & Key Prior Hits |
| :--- | :--- |
| `atlas_query.py --open-seams` | `6` open seams (`S1–S6`); `S1` (`T4-KILL-1` + surviving `s>u_1`), `S4` (`Q_H` one-way + `d=700` row-dependent substitution). |
| `atlas_query.py --search "Q_H"` | `1` bucket (`48`: `H3 -> F_2(Q_H)` closed), `2` seams (`S1, S4`). |
| `atlas_query.py --search "chiral"` | `1` bucket (`30`: signed/chiral/MPS diagonal-slice Haemers/CLP/CNS closed). |
| `atlas_query.py --search "subcube"` | `1` bucket (`26`: UOR deg-4 frame / subcube-$\alpha$ cuts closed). |
| `atlas_query.py --search "Galois"` | `1` bucket (`50`: exact `B_0=0, Q_d=0` box-positivity & Galois-unit AM-GM decay, `closed-duplicate-diagnostic`). |
| `atlas_query.py --search "u_1"` | `1` bucket (`45`: $R_2/R_J/R_{\mathrm{full}}/$Gibbs-CE/SDPI closed), `3` seams (`S1, S2, S6`). |
| `atlas_query.py --search "foliation" / "S_add" / "17-B3" / "staircase" / "inflation" / "Q_26" / "KF_chiral" / "binary"` | `0` buckets, `0` seams each (also compound searches returned `0` due to AND-matching). |
| `archive_search.py "S4 Q_H Q_26"` | `8` hits: Conv 12 `T3/T2/A1/A2`, Move 51 `README`, `research/08_open_exploration/README.md`. |
| `archive_search.py "S_add KF_chiral"` | `8` hits (logged in `task-7.log`). |
| `archive_search.py "I_3^{ch}"` | `8` hits: Move 43 `LEAN4_SPECS.md`, Conv 11 `T3` forensic catch, Conv 12 `T4` (`M-T4-1/2`), Move 49 `README`, Stage 26 `CYCLE1`, Conv 11 `A2`, Stage 38 `D2`. |
| `archive_search.py "S_x"` | `8` hits: Step 18 `Thm 2C-1` (`P_x <-> F_y <-> W_y <-> [S_x]`), `upper_attack_v6`, Stage 26 `CYCLE17_FRONTIER_REPORT.md` (`17-B3` `S_x^{(2m)}`), Stage 14 `pos2_ub_sifter`, Phase 3 `Q_H^2 <= 23`. |
| `archive_search.py --raw "17-B3"` / `"2.2470"` | `0` FTS hits; located directly at [`CYCLE17_FRONTIER_REPORT.md#L114-L146`](../../../05_exact_theta_stages/stage26_theta_c7/frontier/cycle17_quorum/CYCLE17_FRONTIER_REPORT.md#L114-L146) and `memory/WORKING_STATE_HISTORY.md:84,222`. |
| `archive_search.py --raw "Q_26"` | `8` hits: Conv 12 `T3/T2/A2`, Move 51 `README`, Conv 13 `00_BLACKBOARD_BRIEF.md`. |
| `archive_search.py --raw "KF_chiral"` | `8` hits: Conv 10 `T3/A1/A2`, Conv 11 `T3/A2/README`, Conv 12 `T4`. |
| `archive_search.py "M-T4-1-BIN"` / `"I+T"` / `"B_half"` / `"kappa_bin"` | Hits logged in `task-7.log`: `PROOF_NOTE_BIN_T41.md`, Move 52 `README`, Move 50 `README`, `PLAN.md`, Conv 13 `00_BLACKBOARD_BRIEF.md`. |

**Closed buckets checked:** `12` ($U^2$), `17` ($L^{2q}$ Hölder/codim-1 Bohr), `18` (Bohr dichotomy vs flat sets, `d=6 M=980`), `19` ($2^d$-cube hole-counting), `22` (3-pt $S_3$/macroscopic $B_0$), `26` (subcube-$\alpha$ cuts), `27` (fixed-level Lasserre/Terwilliger), `30` (signed/chiral/MPS diagonal slice), `34` (hard-core cluster/Pirogov–Sinai/Kikuchi–Bethe), `35` (KM/cube-packed $M_2(J)$), `44` ($k(d) \ge (1-o(1))(7/3)^d$), `45` ($u_1$-face $R_2/R_J/$SDPI), `48` ($H_3\to F_2(Q_H)$), `49` (`positive-finite-d`, exact-$Q$ tracial NPA-2), `50` (`closed-duplicate-diagnostic`, Galois-unit AM-GM / $Q_d=0$), `51` (`IDel`).

**Broken-assumption statements (one sentence per attack):**
- **Against `PROOF_NOTE_BIN_T41.md` §3 (`I+T` exponential rate $\ge c > 0$):** Breaks the unstated assumption that binary inflation can exceed the Lovász ceiling $\vartheta_7^n$ at $s_0 \ge u_1$, where $W_{\gamma_k(s_0)} \ge W_{u_1^n}$ entrywise (extending `Bucket 50`'s ceiling across all $s_0 \ge u_1$ and all $T \subseteq \{0,1\}^n$).
- **Against product/non-product `I+T` beating $\mathrm{DC}_k$ at $s_0 > u_1$:** Tests `Bucket 18` (flat-spectrum sets) and `Bucket 19` ($2^d$-cube packing) by breaking the assumption that shifting $I_n$ by $T \subseteq \{0,1\}^n$ can defeat the strictly positive definite kernel $W_{\mathbf{s}}|_{\{0,1\}^n} \succ 0$ on quasi-random sets.
- **Against `B_half = 0.1434 / 0.1445` & `s = 0.575 -> 0.580` jump:** Breaks the hidden assumption that high `B_half` at `n = 5, 6` signals $C_7$-specific rigidity rather than the uniform-fluid boundary $\theta_V(s_0, \varepsilon_n) = \varepsilon_n / \ln((1+2s_0)/(1+2u_1))$ (matching `C_5^{2k}×{0,2}^{m_n}`'s $O(n^{-1/2})$ decay and `I_367 × V_1` padding).
- **Against naive 1-point `T4-1-BIN` and non-telescoping `I+T` substitutions:** Breaks the hidden assumption of 1-point neighborhood rigidity (refuted by `17-B3`'s $S_x^{(2m)}$ and `Bucket 26/50`) and single-shot unimodality of the edge-weight distribution $D$ (refuted by bimodal $D \in \{0, n\}$).
- **Against post-Move-51 `S4`:** Breaks Move 51-A/B's hidden assumptions of fixed `28`-IS templates (`51-A`) and unconstrained `alpha(Q_F)` (`51-B`), while honestly concluding no competitive `S4` construction survives in Move 53.

---

## 2. Q1 & Q2 — Adversarial Attack on `Open Lemma T4-1-BIN` and `I + T`

### 2.1 **PROVED** — Exact Spectral Ceiling Refuting `PROOF_NOTE_BIN_T41.md` §3's Stated Target

**Theorem T3-1 (Universal Ceiling on $\Psi(J; \gamma_k(s_0))$).** For **every** $n \ge 1$, **every** $k \in \{0, \dots, n\}$, **every** $s_0 \ge u_1$, and **every** nonempty binary subset $J \subseteq \mathbb{Z}_7^n$ (in particular $J = I_n + T$ for **any** product or non-product $T \subseteq \{0, 1\}^n$):
$$\Psi\bigl(J; \gamma_k(s_0)\bigr) \;\le\; \vartheta_7^n.$$

*Proof (3 lines):* (1) Since $s_0 \ge u_1$ and $A(C_7) \ge 0$ entrywise, $W_{s_0} = I + s_0 A(C_7) \ge W_{u_1}$ entrywise, so $W_{\gamma_k(s_0)} = W_{s_0}^{\otimes k} \otimes W_{u_1}^{\otimes(n-k)} \ge W_{u_1}^{\otimes n}$ entrywise. (2) Since $\mathbf{1}_J \ge 0$ and $W_{u_1}^{\otimes n} \succeq \vartheta_7^{-n}\mathbf{1}\mathbf{1}^\top$, we get $\mathbf{1}_J^\top W_{\gamma_k(s_0)} \mathbf{1}_J / |J|^2 \ge \mathbf{1}_J^\top W_{u_1}^{\otimes n} \mathbf{1}_J / |J|^2 \ge \vartheta_7^{-n}$. (3) Taking reciprocals yields $\Psi(J; \gamma_k(s_0)) \le \vartheta_7^n$. $\square$

**Corollary (Literal Refutation of `PROOF_NOTE_BIN_T41.md` §3).** Under the contradiction hypothesis $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ with $\varepsilon_n \to 0$,
$$\frac{1}{n}\ln\frac{\Psi(I_n + T; \gamma_k(s_0))}{|I_n|} \;\le\; \varepsilon_n \xrightarrow{n\to\infty} 0$$
for **all** $s_0 \ge u_1$, **all** $k$, and **all** $T \subseteq \{0, 1\}^n$. The target posed in [`PROOF_NOTE_BIN_T41.md#L51-L53`](../../2026-12-25_move52-binary-staircase-inflation-and-c7cube-p0loc/PROOF_NOTE_BIN_T41.md#L51-L53) (*"non-vanishing exponential inflation rate $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0))/|I_n|) \ge c > 0$"*) is **strictly false** for every $c > 0$.

*(Verified empirically on all `C_7^{1..8}` in `m52b_out.json`: `Psi_u1 <= vt_7^n` and `ln(s058_half_gain)/n <= eps_n` hold `8/8`, e.g., `C_7^8`: `Psi_u1 = 14097.83 <= 14677.85`, `ln(1.06260)/8 = 0.00759 <= eps_8 = 0.02370`.)*

**What the proof actually needs instead (logical direction fix):** By `M-T4-1a-BIN`, to contradict $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$), one needs **either** `bar_mu_{n,k}^{bin}(s_0) >= c > 0` on a positive fraction of `Argmin M_n^{bin}(\gamma_k(s_0))` (**not** `Psi(I_n+T)/|I_n| >= e^{cn}`!), **or** a single witness $J$ (re-optimized coordinate-by-coordinate along $\gamma_k \to \gamma_{k-1} \to \dots$) achieving `Psi(J; \gamma_k(s_0)) >= |I_n|` (`gain >= 1`, NOT `e^{cn}`!) while keeping $\bar{\mu}_k \ge c > 0$.

### 2.2 **PROVED** — Non-Product `I + T` Quasi-Random Ceiling & `T_even` Surprise

For **any** nonempty $T \subseteq \{0, 1\}^n$ (product or non-product), disjointness gives $|I_n + T| = |I_n| \cdot |T|$ and exact Parseval identity:
$$E_{\mathrm{tot}}(I_n + T; \gamma_k(s_0)) = \mathrm{DC}_k + \frac{1}{N|I_n|^2}\sum_{\xi \neq 0} \lambda_{\gamma_k(s_0)}(\xi)\, d_T(\xi)\,|\widehat{\mathbf{1}_{I_n}}(\xi)|^2,$$
where $d_T(\xi) := |\widehat{\mathbf{1}_T}(\xi)|^2 / |T|^2 \in [0, 1]$ and $\mathrm{DC}_k := \vartheta_7^{-n}\bigl(\frac{1+2s_0}{1+2u_1}\bigr)^k$.

**Theorem T3-2 (Non-Product `I + T` Ceiling on Flat-Spectrum Sets).** For every $s_j \in [0, 1)$, the restriction $W_{s_j}|_{\{0,1\}} = \begin{pmatrix}1 & s_j \\ s_j & 1\end{pmatrix}$ has eigenvalues $\{1 - s_j, 1 + s_j\} > 0$, hence $W_{\mathbf{s}}|_{\{0,1\}^n} \succ 0$ strictly. Consequently, for **any** flat-spectrum set with $|\widehat{\mathbf{1}_{I_n}}(\xi)|^2 / |I_n|^2 = \frac{1}{|I_n|}(1 - |I_n|/N)$ ($\xi \neq 0$) and **any** nonempty $T \subseteq \{0, 1\}^n$ (product or non-product):
$$E_{\mathrm{tot}}(I_n + T; \gamma_k(s_0)) \;=\; \mathrm{DC}_k\!\left(1 - \frac{1}{|I_n|}\right) + \frac{1}{|I_n|}\frac{\mathbf{1}_T^\top W_{\gamma_k(s_0)}\mathbf{1}_T}{|T|^2} \;\ge\; \mathrm{DC}_k\!\left(1 - \frac{1}{|I_n|}\right) + \frac{(1-s_0)^k(1-u_1)^{n-k}}{|I_n|}.$$
Hence **no** $T \subseteq \{0, 1\}^n$ beats $|I_n|$ (`gain > 1`) once $k/n > \theta_V(s_0, \varepsilon_n) := \frac{\varepsilon_n}{\ln((1+2s_0)/(1+2u_1))} \to 0$.

- *Explicit flat-spectrum numerical check (`s_0 = 0.580, k = n//2, eps_n = 0.02/sqrt(n/5)`):* `T_all@u_1` approaches the ceiling (`n=50: Psi/M = 1.3719 vs ceil 1.372`), while at `k = n//2`, `T_all` drops to `Psi/M = 0.9589 (n=20) -> 0.7632 (n=50) -> 0.4839 (n=100)` (`T_right`: `0.8961 -> 0.7621 -> 0.4839`).
- *Honest IS caveat:* A true independent set $I_n$ satisfies $\mathbf{1}_{I_n}^\top W_{\gamma_k(s_0)}\mathbf{1}_{I_n} = |I_n|$ identically, so it **cannot** be identically flat on $|\xi_j|=3$ modes (its negative modes must satisfy `I_aneg / DC_k ≈ -0.0237*k` at `s_0 = 0.580`, matching `m52b`'s exact `[-0.0237, -0.0237, -0.0472, -0.0467, -0.0729, -0.0756]` on `C_7^{2..7}` because `1 - (1+2·0.580)/(1+2u_1) = -0.023738`!).
- **EMPIRICAL — Yet real `C_7^{2..8}` ALSO fail to beat $\mathrm{DC}_k$ at `s_0 = 0.580, k = n//2`!** From `m52b_out.json`:
  - `T_right` `T_tot / DC_k`: `C_7^2: 1.04655 · C_7^3: 1.03262 · C_7^4: 1.02615 · C_7^5: 1.00201 · C_7^6: 1.03300 · C_7^7: 1.03481 · C_7^8: 1.0357`.
  - `T_all` `T_tot / DC_k`: `1.04036 · 1.02975 · 1.02511 · 1.01172 · 1.02721 · 1.04731`. At `k = 8, s_0 = 0.580` on `C_7^8`, `T_all` **already collapses** to `gain = 0.96780 < 1` (`mu = 0.5213`).
  - Why did `m52b` observe `|doth / daneg| = 3×–5×`? Only because at finite `n = 2..7`, `I_tot / DC = 1.09–1.16` leaves `I_oth / DC = 0.08–0.16` larger than `|I_aneg| / DC ≈ 0.0237·k`. As $\varepsilon_n \to 0$ with $k = \theta n$, `I_tot / DC_k = e^{n\varepsilon_n - 0.02346k} -> 0`, forcing `I_aneg / DC_k -> -1` (while `T_right` damps `I_aneg` by `0.51–0.77×`, leaving `daneg > 0`).
  - Also, `I_n + T_all` at `s_0 = 0.580, k = n//2` has `mu >= s_0/(1+s_0) = 0.3671` on diagonal pairs alone (`m52b C_7^8`: `mu = 0.5169`, surviving `gain = 1.06081 > 1` *only* because `0.5·(1-u_1/0.580)·0.5169 = 0.01116 < eps_8 = 0.02370`!).
- **PROVED + EMPIRICAL — Non-product `T_even` strictly beats product `T_all` (key test for Move 53!):** Exhaustive enumeration of all `15` nonempty $T \subseteq \{0,1\}^2$ on `C_7^2 I_10` finds **`T_even = {(0,0),(1,1)}`** strictly optimal at `s_0 = 0.580`:
  - `s = (0.580, 0.555)`: `T_even = 1.035310` vs `T_all = 1.029180`.
  - `s = (0.580, 0.580)`: `T_even = 1.015950` vs `T_all = 1.006629` (**`2.4×` larger excess gain**).
  - Exact Fourier reason: at $\xi = (3, 2)$ (`w_058 = -0.00718 < 0`), `d_even(3,2) = cos^2(2π/7) = 0.3887` vs `d_all(3,2) = 0.0192` — a **`20×` band-pass boost** on the negative-eigenvalue mixed mode! (On `C_5^2 I_5`, `best_T_gain = 1.000000` identically across all `15` subsets and all `s >= u_1`.)

### 2.3 **PROVED + EMPIRICAL** — Exact `s_0`-vs-`k/n` Phase Boundary of `M-T4-1a-BIN` (`B_half` & `I_367 × V_1`)

Evaluating $M_n^{\mathrm{bin}}(\gamma_k(s_0))$ at $J = V^n$ yields $M_n^{\mathrm{bin}}(\gamma_k(s_0)) \le \vartheta_7^{-n}\bigl(\frac{1+2s_0}{1+2u_1}\bigr)^k$, while $I_n$ gives $\vartheta_7^{-n} e^{\varepsilon_n n}$. Hence $V^n$ **unconditionally beats $I_n$** (with `mu_V = 2s_0/(1+2s_0) = 0.5370` at `s_0 = 0.580`) whenever:
$$\frac{k}{n} \;<\; \theta_V(s_0, \varepsilon_n) \;:=\; \frac{\varepsilon_n}{\ln\!\bigl(\frac{1+2s_0}{1+2u_1}\bigr)}, \qquad \text{equivalently } s_0 \;<\; s_V(\varepsilon_n) := \frac{1}{2}\!\left(\frac{7}{\vartheta_7 e^{-\varepsilon_n}} - 1\right).$$

| Code | Rate $M^{1/n}$ | $\varepsilon_n$ | $\theta_V(0.580, \varepsilon_n)$ | $k_V = n\theta_V$ | `M-T4-1a` UB $\frac{\varepsilon_n}{1-u_1/0.580}$ | Observed `m52a` Behavior at `s_0 = 0.580` |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`C_7^5` (`I_367`)** | `3.25787` | `0.01819` | **`0.7753`** | **`3.88`** | `0.4213` | `s_V = 0.5743`: jumps `\|J\|=777 (0.575) -> 382 (0.580)` at `k=5`; `k=3,4` sit in fluid (`mu=0.344, 0.353`) |
| **`C_7^6` (`I_1120`)** | `3.22257` | `0.02908` | `1.2396` | `7.44` | `0.6735` | `k=5: sz=2743 ≈ 382×7+69` (`eff=3.2679`); **`k=6: sz=2750 ≈ I_367×V_1 (2569)+181`**, `mu=0.1266` vs `I_367×V_1` `mu_avg=0.1065` |
| **`C_7^7` (`I_3686`)** | `3.23232` | `0.02608` | `1.1115` | `7.78` | `0.6039` | Below `7/2.16 = 3.24074` (not run in `52-A`) |
| **`C_7^8` (`I_12143`)** | `3.23997` | `0.02370` | `1.0101` | `8.08` | `0.5488` | Below `7/2.16 = 3.24074` (not run in `52-A`) |
| **`C23 d=700`** | `3.25884` | `0.01789` | `0.7626` | `533.8` | `0.4144` | `s_V = 0.57400`: crosses `7/(1+2s_0)` just below `0.580` |
| **$\varepsilon \to 0$** | $\to \vartheta_7$ | $\to 0$ | **$\to 0$** | $o(n)$ | **$\to 0$** | $\kappa_V = (s_V - u_1)/\varepsilon \to u_1 + 1/2 = \mathbf{1.0550}$ (`[1.055, 1.082]` for $\varepsilon \in [0.001, 0.05]$) |

**Three decisive adversarial findings from `m52a_out.json`:**
1. **Why `C_7^5` jumped at `0.575 -> 0.580` and `C_7^6` hit `B_half = 0.1445`:** `I_367` (`3.25787`) is the *only* `d <= 8` code above `7/2.16 = 3.24074`, with `k_V = 3.88` right between `k = 4` (`mu = 0.3530`) and `k = 5` (`mu = 0.0204`). On `C_7^6`, `sz` scales by `~7×` across `k = 1..5` (`6913->47623`, `3790->26302`, `4302->29494`, `3770->25838`, `382->2743`, and `367->2569=367×7` at `s_0=1.0`), revealing **`I_367 × V_1` padding** (plus non-product `u_1`-mode boost `eff = 3.26792 > 3.26228` at `k = 5` and `3.26356 > 3.25868` at `k = 6`). And `C_7^5`'s `kappa_bin = 5.225` spike (`s_c_bin = 0.650`, `|J| = 372 = 367 + 5`) is a finite-5-vertex halo, not bulk phase resistance (unlike `kappa_V -> 1.055`).
2. **PROVED — Exact `B_half -> 0` on `C_5^{2k} × {0, 2}^{m_n}` (`m_n = floor(sqrt(n))`, matched `s_0/u_1 = 1.045124`, `s_0 = 0.645922`):**
   - `n=5 (2k=2, m=3)`: `B_half_end = 0.16159`, `B_half_front = 0.15219` (matching `C_7^{5,6}`'s `0.1434 / 0.1445`!).
   - `n=11`: `0.02992 / 0.11323` · `n=24`: `0.01023 / 0.07103` · `n=57`: `0.00504 / 0.04858` · `n=110`: `0.00264 / 0.03622` · `n=420`: **`0.00068 / 0.01870 -> 0`** as $O(n^{-1/2})$.
   - More generally, **`M-T4-1a-BIN` itself proves** unconditionally that $\Theta(C_7) = \vartheta_7 \iff \liminf_n \frac{1}{n}\sum_{k=1}^n \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) = 0$ (i.e., `bar_mu_{n,k}^{bin}(s_0) -> 0` on a.e. $k/n \in (0, 1)$ for every fixed $s_0 > u_1$). That is *equivalent* to the hypothesis of `Open Lemma T4-1-BIN`, **not** refuted by constructing a `C_5` defect — what *is* refuted is claiming finite `B_half = 0.1434 / 0.1445` already separates `C_7` from `C_5^{2k} × {0, 2}^{m_n}`!
3. **Weak points caught for Chair `A1` (exact verification targets):**
   - **`m52a` missed global optimum `KF_chiral × V_1` (`|J| = 125`, `m = (1/25)(1+2s)/5`) on `7/8` points of `C_5^5_KFchx2_defect`:** `s=0.620`: `0.018035` vs exact `0.017920`; `s=0.650`: `0.019055` vs exact `0.018400`; `s=0.700`: `0.019723` vs exact `0.019200` (giving false `s_c_bin = 0.70` vs true `0.750` and distorted `kappa_bin = 3.673`). **Critical proof-integrity consequence:** replacing true `Argmin M_n^{bin}` by a suboptimal heuristic $\hat{J}$ can break `M-T4-1a-BIN`'s concavity telescoping even if `ineq_ok` passes empirically.
   - **Bimodal-$D$ counterexample to non-telescoping `I+T` replacements:** Take a fixed $J$ with $P_J(s) = 1 + (s/s_0)^n$ (half weight at edge-degree $D = 0$, half at $D = n$). Then $\bar{\mu}(J; s_0) = \frac{1}{n}\mathbb{E}[D] = \mathbf{0.50}$ identically, **yet** $\frac{1}{n}\ln(P_J(s_0)/P_J(u_1)) = \frac{1}{n}\ln\frac{2}{1 + (u_1/s_0)^n} \to \mathbf{0}$ (`n=100: 0.00681`, `n=500: 0.00139` $\ll (1 - u_1/0.580)\cdot 0.50 = 0.02159$)! `M-T4-1a-BIN` is **immune** because it re-optimizes `Argmin` one coordinate at a time (where $D_k \in \{0, 1\}$ is Bernoulli), **but** any single-shot `I + T` proof claiming $\bar{\mu}_k(I_n + T) \ge c \implies$ exponential gap fails without $D$-unimodality/concentration.

### 2.4 **PROVED** — `CYCLE17 17-B3` $S_x^{(2m)}$ Audit & 7-Target Calibration Matrix

Directly re-verified for $2m \in \{2, 4, 10, 20, 40\}$: $S_x^{(2m)} \subset \{-1, 0, +1\}^{2m}$ is a valid pairwise-disjoint $P_3^{\boxtimes 2m}$ independent set of size $m + 1$ with:
- $P_x(1/2) = \frac{5}{6} - \frac{1}{3\cdot 4^m} < \frac{5}{6} < 1$ (`0.7500 -> 0.83333333`),
- $0 < 1 - P_x(u_1) = u_1^{2m}/A_2$ (`1.3706e-1 -> 2.6231e-11`, where $A_2 = 1/(1-u_1) = 2.246980$),
- $P_x(A_2)^{1/(2m)} \to 2.2470 < \mu_3 = 2.6039$ (`2.7011 -> 2.2594`).

**Consequence:** Any candidate `Open Lemma T4-1-BIN` that collapses to a **1-point** outside-vertex constraint — even combining Galois norm (`51-C`/Bucket 50), Subcube-Kraft $P_x(1/2) \le 1$, Width-4 `N_4`, or $u_1 + u_1^2 = 0.8629 < 1$ — is **immediately killed** by $S_x^{(2m)}$. **However**, `17-B3` does **not** tile $S_x^{(2m)}$ into a global code $I_n \subset C_7^{\boxtimes n}$ (a global code must satisfy $\mathbb{E}_x[(W_{u_1}^n \mathbf{1}_{I_n})(x)] = |I_n|/\vartheta_7^n$ and couples adjacent centers $x \sim x'$), leaving **multi-vertex** binary integrality at $s_0 > u_1$ **open** (`OPEN SUB-LEMMA`).

| Calibration Target | `M-T4-1a-BIN` (`52-A`) | `I + T` (`T_all` / non-prod `T_even`) | Naive `PROOF_NOTE §3` (`rate >= c`) | Naive 1-pt `T4-1-BIN` | Required Target: Multi-Vertex $s_0 > u_1$ Lemma |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **1. `C_5^2 I_5`** | `Psi = 5.0`, `bar_mu = 0` (**PASS**) | `max_gain = 1.000000` (all `15` `T`) (**PASS**) | False (`eps=0`) | Vacuous | Must yield `bar_mu = 0`, no contradiction |
| **2. `p=1 KF_chiral` (`C_5^4`)** | `Psi = 25.0`, `bar_mu = 0` (**PASS**) | `max_gain = 1.000000` (**PASS**) | False (`eps=0`) | Vacuous | Must yield `bar_mu = 0` (`assert len(periods)==1`) |
| **3. `p=1 I_3^{ch}(f)` (`C_5^6`)** | `Psi = 125.0`, `bar_mu = 0` (**PASS**) | `max_gain = 1.000000` (**PASS**) | False (`eps=0`) | Vacuous | Must yield `bar_mu = 0` (`assert len(periods)==1`) |
| **4. `C_5^{2k}×{0,2}^{m_n}`** | `B_half = O(n^{-1/2}) -> 0`; **`m52a` missed `KF×V_1`** | `gain = 1.0379^{m_n}`, `ln(g)/n = O(n^{-1/2}) -> 0` | **FALSE** (rate `-> 0`) | **PASS** (deg-1 defect) | Must **not** falsely separate using `B_half` at fixed $n$ or `s_c = 1` |
| **5. Aniso `Cbar_7`** | `4.4517 -> 4.0000` (`t=0..1`) (**PASS**) | N/A (aniso `t`: `d=1` gives `4.0`) | **FALSE** (Thm T3-1) | Fails if 1-pt only | Must give `B_half >= c > 0` for $t > 0$ ($\Theta = 2 < 2.1099$) |
| **6. Haemers `G_27`** | `9.0 -> 7.4074 (|J|=10) -> 6.0` (**PASS**) | Non-cyclic (`I+T` N/A) | **FALSE** ($\Psi \le 9$) | Fails if cyclic-only | Must give `bar_mu >= c > 0` for $s_0 > 0.20$ ($\Theta \le 7 < 9$) |
| **7. `17-B3` `S_x^{(2m)}`** | Not a global code (`|S|=m+1`, crushed by $V^{2m}$) | Single-point local set (no global `I+T`) | **FALSE** (Thm T3-1) | **KILLED** (`1-P(u_1)=u_1^{2m}/A_2`) | Must explicitly use multi-vertex coupling across $x \sim x'$ |

**Q1 Verdict (`OPEN SUB-LEMMA`):** `Open Lemma T4-1-BIN` cannot be closed by `I + T` at $s = u_1$ (ceiling $\varepsilon_n \to 0$), nor by `I + T` beating `DC_k` via `T_all`/`T_right` (fails flat-spectrum Thm T3-2 and real `C_7^{2..8}`), nor by finite `B_half` (`theta_V`), nor by 1-point `S_x^{(2m)}`-vulnerable invariants. The **only** unbroken direction to close Q1 is a **multi-vertex binary-integrality contradiction at strictly $s_0 > u_1$** showing that if $J_n \in \mathrm{Argmin}\,M_n^{\mathrm{bin}}(\gamma_k(s_0))$ has $\bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \to 0$ and $\Psi(J_n;\gamma_k(s_0)) \ge \vartheta_7^n e^{-o(n)}$, then the *coupled* neighborhood/shift matrix across adjacent centers $x \sim x'$ (specifically exploiting both $C_7$'s `|xi|=3` negative eigenvalue and **non-product** correlations across coordinates) violates binary integrality `{0, 1}^{7^n}` — while remaining satisfiable on `p = 1 KF_chiral`, `p = 1 I_3^{ch}(f)`, and `C_5^{2k}×{0,2}^{m_n}`!

---

## 3. Q3 — Ruthless Post-Move-51 `S4` Verdict & Move 53 Adversarial Stress Tests

### 3.1 `S4` Equality Verdict (Ruthlessly Honest)

**Verdict: NO active, empirically competitive non-retired `S4` equality construction remains post-Move 51-A/B.**
- `Q_H` (`49v`, `vt = 5.216755`, one-way): `alpha(Q_H^2) = 21` lifts to `(21×49)^{1/6} =` **`3.1774`**; `alpha(Q_H × C_7^2) = 48` lifts to `(48×7)^{1/5} =` **`3.2009`**; `Q_H^3 = 84` lifts to **`3.1297`** (even hypothetical `Q_H^3 = 96` only lifts to `3.1765`, all far below `C23 = 3.258841`).
- `51-A` (`S4-PIVOT-1`, `Q_26` rotating lines): **KILLED** (`cross_line_overlap = 1`, `0` compatible 28-IS template pairs, `JSR = 0.0000`, `C_7^4` seeds stuck at `84`).
- `51-B` (`S4-PIVOT-2`, `p = 1` nonlinear chiral `S_add` foliations): **KILLED** (`|E| 637 -> 490`, `sadd 147 -> 0`, **but** `alpha 4 -> 3`, `Q_F^2 21 -> 10`, `Q_F × C_7^2 48 -> 33`; `S_add`-penalized free ILS `105/325/959` vs unbiased `105/326/953`).
- *Two narrow untested theoretical residuals (record for completeness; do NOT spend Move 53 cycles here unless a new algebraic mechanism appears):* (i) **growing-block** row-dependent nonlinear substitution $d_1 < d_2 < \dots$ generalizing `d=700 C23` (`3.258840854...`) beyond fixed-template `Q_26` gluing (`51-A` only tested fixed `28`-IS `Q_H` templates); (ii) `p = 1` nonlinear foliations **constrained to `alpha(Q_F) >= 4` / maximizing `alpha(Q_F^2)`** directly (`51-B` only minimized `|E|` and `sadd_edges`, collapsing `alpha` to `3`).

**Recommendation:** Devote **100% of Move 53 `wick` 32c CPU compute** to stress-testing and closing the $\Theta(C_7)$ contradiction proof (`Open Lemma T4-1-BIN` / multi-vertex $s_0 > u_1$).

### 3.2 Move 53 Zero-Matmul Adversarial Stress Suite (`AST = 0`, `wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`)

Implementation substrate: pure C99/OpenMP with `uint64` bitsets/popcount, `uint8 Z/256Z`, 1D cyclic stencils, and radix-7 DFT (`AST = 0` verified).

| Test ID | Target & Exact Method | Binary `PASS` (Survives Adversary) | Binary `KILL` (Retire Candidate Claim) |
| :--- | :--- | :--- | :--- |
| **`M53-ADV-1`** | **Exact `M-T4-1a-BIN` Global-Opt Audit:** Seed `m52a` optimizer with **all** `I_m × V^{n-m}`, `KF_chiral × V^{n-4}`, `J_2^* × V^{n-2}`, and `I_367 × V_1` products across `C_5^5`, `C_5^7`, `C_7^{2..7}` (`s_0 = 0.565, 0.574, 0.580, 0.600`). Check exact `KF_chiral × V_1` (`0.018400 @ 0.650`). | Optimizer recovers exact `KF_chiral × V_1` (`<= 1e-12`), `0` concavity violations, and `eff(k)` stays strictly above `I_367 × V_1` + `7/(1+2s_0)` as `k` grows past `k_V`. | `C_7^{6,7}` collapse to `I_m × V^{n-m}` padding with `eff(k) -> 7/(1+2s_0)` (`3.24074 @ 0.580`) — proving `B_half` is pure `theta_V` finite-size padding. |
| **`M53-ADV-2`** | **Non-Product `T subset {0,1}^n` Band-Pass Sweep:** Evaluate `T_all`, `T_right`, `T_even`, `T_odd`, Hamming/dual-Hamming linear codes, and bitset-SA non-product $T \subseteq \{0, 1\}^n$ on `C_7^{2..8}` (plus `C_5^2, p=1 KF_chiral, p=1 I_3^{ch}(f)` controls) at `s_0 = 0.580, k = n//2` and `k = n`. Measure `T_tot / DC_k` and `gain`. | Controls keep `max_gain == 1.000000`, AND some structured non-product $T$ drives **`T_tot / DC_k < 0.98`** (and trending **down** with $n$ from `n=4` to `n=8`) with `gain > 1`. | `T_tot / DC_k >= 1.000` (or trends upward toward `>= 1`) across all non-product $T$ on `C_7^{4..8}` — retiring `I + T` (product *and* non-product) as a proof engine at $s_0 > u_1$. |
| **`M53-ADV-3`** | **Matched-`s_0/u_1` `B_half` Scaling vs `C_5^{2k}×{0,2}^{m_n}`:** Compare `B_half(C_7^n) / (eps_n/(1-u_1/s_0))` on `C_7^{4..8}` (`I_108..I_12143` + `I_367×I_3, I_367×I_10`) at `s_0 = 0.574, 0.580` against exact `C_5^{2k}×{0,2}^{m_n}` at matched `s_0/u_1` (`0.6392, 0.6459`). | `C_7` ratio stays strictly above `0.35` and **flat/rising** as $\varepsilon_n$ drops (`I_1120 -> I_12143 -> I_367`), separating from `C_5` defect curve. | `C_7` tracks `C_5` defect curve / collapses once $k > k_V(s_0, \varepsilon_n)$ (confirms no empirical gap beyond `theta_V`). |
| **`M53-ADV-4`** | **Multi-Vertex `17-B3` Coupling Census (`I_367..I_12143`):** Extract exact outside-vertex neighborhood vectors, test pairwise disjoint `S_x^{(2m)}`-type packing prevalence, and measure `Cov(Y_Lov(x), Y_Lov(x'))` across adjacent $x \sim x'$ (vs `C_5^2, p=1 KF_chiral, p=1 I_3^{ch}(f)` controls where `Var(Y_Lov) = 0`). | Statistically significant (`> 3σ` vs matched random-MIS nulls) negative/positive multi-vertex `Cov` scaling stably across `n = 5..8` that `S_x^{(2m)}` cannot mimic. | `Cov -> 0` or matches random-MIS nulls within `1σ`, showing no yet-identified multi-vertex invariant survives past `n = 8`. |
| **`M53-ADV-5`** | **Edge-Degree `D` Distribution Unimodality / Bimodality Audit:** Record full histogram `c_D` (`D = 0..k`) of $\mathbf{1}_{J^*}^\top W_{\gamma_k(s_0)}\mathbf{1}_{J^*}$ for both `M-T4-1a-BIN` `J*` and `I_n + T` (`T_all, T_right, T_even`) on `C_7^{3..7}`, checking $\ln(P(s_0^k)/P(u_1^k))/k$ vs $(1-u_1/s_0)\bar{\mu}_k$. | `D` is unimodal/log-concave with ratio $\ge 0.8$ (supporting any future concentration-based shortcut). | Bimodal `D` mass near `0` and `k` drives ratio `< 0.5` as `n` grows — enforcing strict coordinate-by-coordinate `Argmin` telescoping in all proofs. |

---

## 4. Summary of Weak Points Handed to Chair `A1` (Live Probes)

1. Verify `m52a` missed **`KF_chiral × V_1`** (`|J| = 125`, `m = 0.04*(1+2s)/5`) on `C_5^5_KFchx2_defect` at `s in [0.620, 0.700]` (and check whether `M-T4-1a-BIN`'s `ineq_ok` depends on true global `Argmin` vs heuristic $\hat{J}$!).
2. Verify **Theorem T3-1** (`Psi(I_n + T; gamma_k(s_0)) <= vt_7^n`) and re-check `PROOF_NOTE_BIN_T41.md` §3's literal `>= c > 0` statement (must be corrected in `A2`'s reconciled blueprint).
3. Test **non-product `T_even`** (and `T_odd` / dual-Hamming / random non-product $T \subseteq \{0, 1\}^n$) on **`C_7^{3..6}`** (`I_33, I_108, I_367, I_1120`) at `s_0 = 0.580, k = n//2` — does `T_even`'s `20×` `(3,2)` boost scale past `n = 2` and ever beat `DC_k` (`T_tot / DC_k < 1`)?
4. Check **`I_367 × V_1`** (`sz = 2569`, `mu_avg = 0.1065`) vs `m52a`'s `C_7^6` `k = 5, 6` (`sz = 2743, 2750`, `mu = 0.0475, 0.1266`) and inspect `saved_witnesses` overlap in `m52a_out.json` to confirm how much of `B_half = 0.1445` is pure `I_367 × V_1` padding plus free `|xi_6|=3` cancellation.
5. Verify **`C_5^{2k}×{0,2}^{m_n}`** matched-`s_0/u_1` (`0.645922`) `B_half` decay and **7-target calibration** (explicitly asserting `len(periods) == 1` on `KF_chiral` and `I_3^{ch}(f)`).
