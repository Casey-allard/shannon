# Move 115 Track 1 (`S1 <-> S6` Upper) — Multi-Barrier Quantum-Tunneling ($r \in [2, r_0(\delta)]$) $\leftrightarrow H_2^{\mathrm{fiber}}$ Collision-Entropy Floor & High-Weight Fourier Tail

**Campaign:** Move 115 (`2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa`) · **Baseline Commit:** `a79cc7c3ad1796b4e7da5de92f4b73b371696076`  
**Certified Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Interpolated Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954` (`proved (Lean)`). Lean 4 lower: `3.258840066218353` (`ShannonC7/Main.lean`); `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Standalone Verifier:** [`checks/check_track1_tunneling_h2fiber.py`](../checks/check_track1_tunneling_h2fiber.py) $\to$ [`data/track1_tunneling_h2fiber.json`](../data/track1_tunneling_h2fiber.json) (`PASS` under strictly single-threaded `python3 -B -W error`, `dim <= 500, size <= 250_000` dense `float64` cap, zero `sympy`/`ortools`/`multiprocessing`, `allow_nan=False`).  
**Cross-Family `agy` Council:** Two isolated `mktemp -d` adversarial review rounds (`gemini-4-neon-low` $\times$ `claude-opus-5-5-low`, directory deleted immediately after reading; zero raw transcripts in Git). *Tool log:* Round 1 (`90s` print timeout) hit partial-output truncation after both models algebraically verified Claims A & B; Round 2 (`150s` timeout) completed cleanly on both models, verifying the exact Loewner vs. tensor-PSD distinction (`M + (1 - 2u_1^2)I = 2(I + u_1 A_{C_7})`) and independently confirming complete decoupling of local shift-invariant phase constraints from $H_2^{\mathrm{fiber}}$, $\pi_{\mathrm{IS}}(B(\delta n))$, and `SliceLoss - DTC/n`.

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Implication to $\Theta(C_7)$

### 0.1 Prior-Art Queries (`atlas_query.py` & `archive_search.py`)
Executed prior to formulation:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams` (`S1`, `S3`, `S4`, `S6` open; `S2`, `S5` closed)
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "wake"`, `"tunneling"`, `"tunneling H_2^fiber Fourier tail"` (`Bucket 183`, `Bucket 187`, `Bucket 189`)
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "H_2^fiber Fourier tail r_0 tunneling Anderson"`

Reviewed Move 111 `TRACK1_HN_TUNNELING_REPAIR.md` (`Thms P1.1–P1.4`, `I_sep`, `Shallow Trap A`, `T_MDS`, Partial-Locking Rigidity), Move 112 `TRACK1_OPEN_LEMMA_T2_GA.md` (`r in [2, r_0(\delta)]`, `{0,2,4}^{(1-\lambda)n} \times I_{10}^m`), Move 113 `TRACK1_BIANCHI_MEMBRANES_S1.md` (3D Bianchi $\sum w = 0$, `PTS30_VFREE_H1`, `PTS32_GLOBAL_LIFT`, `PTS12_AX0_VORTEX`), and Move 114 `TRACK1_WAKE_ANTICONC_FRACTION_S1_S6.md` (`M114.T1.1–T1.5`, $H_2^{\mathrm{fiber}}$, `f_sharp`, `g_unip4`, `SliceLoss = Delta_dec + DTC/n`).

- **Closed Bucket & Broken Hidden Assumption (One Sentence):** Breaks **`Bucket 189`** (fixed-threshold `f_sharp`, $L^p \to L^2$ `g_unip4`, Galois-norm-only bounds, and uncalibrated `SliceLoss`) and **`Bucket 186`/`Bucket 183`** (local 2D/3D `w===0` loops and single-barrier $r > r_0(\delta)$ tails) by coupling physical-space multi-barrier jumps ($c$ simultaneous distance-2 walls, $r$ distance-1 overlaps) and the `G-a` Conservation-Law budget directly to $H_2^{\mathrm{fiber}}(I_n)$ and the Fourier active-mode weights $(w_1(k), w_2(k))$ of $\pi_{\mathrm{IS}}$.

### 0.2 Quantified Implication to $\Theta(C_7)$ & Explicit Falsifiability Criterion
- **Positive equivalence (`M114.T1.1`):** For every $\{0,1\}$ IS $I_n \subseteq C_7^{\boxtimes n}$, $H_2^{\mathrm{fiber}}(I_n) \le \min(\Delta_{\mathrm{dec}}(I_n), g_n)$, so $\Theta(C_7) < \vartheta_7 \iff \liminf_{n\to\infty} H_2^{\mathrm{fiber}}(I_n^*) > 0$ along cardinality-optimal $I_n^*$. By `M115.T1.1`, any sequence sustaining $H_2^{\mathrm{fiber}}(I_n) = o(1)$ must derive $\Omega(1)$ collision mass from macroscopic multi-barrier crossings $c > \alpha^* n$ ($\alpha^* = 0.01108921$).
- **Explicit Falsifiability Criterion:** Any claim that consecutive-barrier phase constraints in $(U_3(j), \chi_j)$ ($\Delta\chi_j \not\equiv \pm 1 \pmod 7$, 7-ring $\le 20$, 3D Bianchi $\sum w = 0$, `Thm P1.3` on $r \in [2, r_0(\delta)]$) **alone** force $H_2^{\mathrm{fiber}} \ge c > 0$, $\pi_{\mathrm{IS}}(w_1 + w_2 \le \delta n) \le e^{-c' n}$, or `SliceLoss - DTC/n >= c > 0` is **falsified** unless one simultaneously rules out: (i) `T_MDS` ($U_3 = \emptyset$), (ii) shift-invariant/flat-phase $w \equiv 0$ global-lift configurations (`PTS32_GLOBAL_LIFT`, `I10_sq`, `{0,2,4}^{(1-\lambda)n}\times I_{10}^m$), (iii) `Shallow Trap A` ($r=2$ Conservation-Law absorption) + `DTC/n` cancellation (`bundle_1089`, `C5_2`, `C5_4_KF`), and (iv) macroscopic $c > 0.01108921\,n$ coherent overlaps / $\pi_{\mathrm{IS}}(0) = 1 - O(1)$. **Result (`M115.T1.4`):** In the stated local/phase-constrained form without global cardinality/entropy bounds, that positive coupling is **refuted** by `(O1)–(O4)`.

### 0.3 Executive Claims Table

| Claim ID | Rigor Label | Verified | Headline Finding |
|---|---|---|---|
| **`M115.T1.1`** | `proved (written proof, independently reviewed)` | `true` | **Multi-Barrier Physical-Space Expansion of $H_2^{\mathrm{fiber}}$ & Exponential Elimination of $c \le 0.011089\,n$ Barriers:** $e^{-n H_2^{\mathrm{fiber}}} = \sum_{c=0}^n T_c(I_n)$ (`d_7 = 3` gives $0$); $T_0 = 0.76588682^n$, $T_1 \le O(n \cdot 0.94790492^n)$, and $T_k \le \binom{n}{k} 0.48427053^k 0.94790492^{n-k}$, killing $\sum_{k \le \alpha n} T_k \to 0$ $\forall \alpha < \alpha^* = 0.01108921$. |
| **`M115.T1.2`** | `proved (written proof, independently reviewed)` | `true` | **Conservation-Law $\leftrightarrow$ Active Fourier Mode $(w_1, w_2)$ Budget Identity & Defeat of `f_sharp` / `g_unip4`:** $\frac{1}{n}\mathbb{E}_{\pi_{\mathrm{IS}}}[w_1+w_2] = \bar{\eta}$, giving $\frac{\vartheta_7}{n}\mathbb{E}_{\pi_{\mathrm{IS}}}[w_1+w_2] + \sum_{r=2}^{n-1}((2u_1)^r - 2u_1)\bar{q}(r) \ge 0.0978347$; exact `0 = 0` on `C5_2`, `C5_4_KF`, `P13_2`, `P17_2`, while defeating `f_sharp` (`0.000062 -> 0`, $\sum\pi_f = 0.8630 < 1$) and `g_unip4` ($0 < 0.097835$). |
| **`M115.T1.3`** | `computer-assisted (exact arithmetic)` | `true` | **Exact Fourier Tail $(w_1, w_2)$, Multi-Barrier $T_c$, $r \in [2, r_0(\delta)]$ Hopping, & `DTC` Census:** Across `I_3..d6_1109` + controls (`bundle_1089`, `PTS30`, `PTS32`, `PTS12`, `T_MDS`, `I10_sq`, `I3_x_I10`, `C5_2`, `C5_4_KF`, `C9_3_I64`), $T_{\ge 2}$ grows `0.0000 -> 0.1912`, $r \ge 2$ share of $\mathbb{E}[\psi]$ grows `0 -> 60.14%`, $\bar{\eta} \in [0.07169, 0.09681]$, `H_2^{fiber} in [0.015789, 0.040291]`. |
| **`M115.T1.4`** | `refuted` | `true` | **Complete Decoupling of Consecutive-Barrier Phase Constraints ($\Delta\chi_j \not\equiv \pm 1$, 7-ring $\le 20$, Bianchi $\sum w = 0$, $r \in [2, r_0]$) from $H_2^{\mathrm{fiber}}$, $\pi_{\mathrm{IS}}(B(\delta n))$, and `SliceLoss - DTC/n`:** Proved and verified across `(O1)` `T_MDS` ($U_3 = \emptyset$), `(O2)` flat/global-lift $w \equiv 0$ codes (`PTS32`, `I10_sq`, `{0,2,4}^{(1-\lambda)n}\times I_{10}^m`), `(O3)` `Shallow Trap A` ($r=2$, $\bar{\eta}=0$) & `bundle_1089` (`DTC/n = 0.2470`), and `(O4)` first-moment $\bar{\eta} > 0 \not\Rightarrow H_2^{\mathrm{fiber}} > 0$. |

---

## 1. Multi-Barrier Physical-Space Decomposition of $H_2^{\mathrm{fiber}}$ (`M115.T1.1`)

For any $\{0,1\}$ independent set $I_n \subseteq C_7^{\boxtimes n}$, since $q_{u_1}(y) = \frac{p_0^n}{|I_n|}\psi_{u_1}(y)$ and $\psi_{u_1} = (I + u_1 A_{C_7})^{\otimes n}\mathbf{1}_{I_n}$:
$$e^{-n H_2^{\mathrm{fiber}}(I_n)} = \mathbb{E}_{q_{u_1}}[\psi_{u_1}(Y)] = \frac{p_0^n}{|I_n|}\big\langle \mathbf{1}_{I_n},\, \big((I + u_1 A_{C_7})^2\big)^{\otimes n}\mathbf{1}_{I_n}\big\rangle.$$
Because $C_7$ is triangle-free and any distance-2 pair has a unique common neighbor,
$$(I + u_1 A_{C_7})^2 = M + u_1^2 A_2, \qquad M := (1 + 2u_1^2)I + 2u_1 A_{C_7},$$
where $(A_2)_{x,x'} = \mathbf{1}_{|x-x'|_7 = 2}$ and distance-$3$ pairs have entry **exactly $0$**. Grouping pairs $(x, x') \in I_n \times I_n$ with $\|x - x'\|_\infty \le 2$ by $c(x,x') := \#\{j : |x_j - x'_j|_7 = 2\}$ and $b(x,x') := \#\{i : |x_i - x'_i|_7 = 1\}$ yields the exact expansion $\mathbb{E}_{q_{u_1}}[\psi_{u_1}(Y)] = \sum_{c=0}^n T_c(I_n)$ with
$$T_c(I_n) := \frac{p_0^n}{|I_n|} \sum_{\substack{x, x' \in I_n : \|x-x'\|_\infty \le 2 \\ c(x,x') = c}} (1 + 2u_1^2)^{n - c - b(x,x')}(2u_1)^{b(x,x')}(u_1^2)^c.$$

1. **Zero-Barrier ($c = 0$):** Independence of $I_n$ forbids $c=0, \|x-x'\|_\infty \le 2$ except $x = x'$ ($b=0$), so $T_0(I_n) = (p_0(1+2u_1^2))^n = \mathbf{0.76588682}^n \to 0$.
2. **Single-Barrier ($c = 1$, ALL $r = b \in [0, n-1]$):** Dropping $|x_j - x'_j|_7 = 3$ pairs gives $\mathrm{count}(c=1, b=r) \le n |I_n|\,2^r\bar{q}(r)$. Applying `Thm P1.3` ($\bar{q}(r) \le (\vartheta_7 - 1)(2u_1)^{-r}$) turns $(2^r (2u_1)^r p_0^r)(2u_1)^{-r}$ into $(2p_0)^r = 0.94790492^r$, yielding
   $$T_1(I_n) \le n\,p_0 u_1^2 (\vartheta_7 - 1)\sum_{r=0}^{n-1} 0.76588682^{n-1-r} 0.94790492^r \le 5.505\,n\cdot 0.94790492^{n-1} \to 0.$$
3. **General $k$-Barrier Bound & Unique Minimal PSD Loewner Majorant:**
   For any $K \subseteq [n]$ of size $k$, entrywise $u_1^2 A_2 \le_{\mathrm{entry}} u_1^2 J_7$ and $M \ge 0$ yield $\langle \mathbf{1}_{I_n}, ((u_1^2 A_2)^{\otimes K} \otimes M^{\otimes K^c})\mathbf{1}_{I_n}\rangle \le \langle \mathbf{1}_{I_n}, ((u_1^2 J_7)^{\otimes K} \otimes M^{\otimes K^c})\mathbf{1}_{I_n}\rangle$. Note that although $M \preceq 1.817982(I + u_1 A_{C_7})$ holds at $n-k=1$, $M$ has negative eigenvalue $2u_1^2 - 1 = -0.38404294 < 0$ at $m = \pm 3$, so it does *not* tensorize in Loewner order. Adding the minimal shift $(1 - 2u_1^2)I$ to zero $\lambda_3(M)$ yields the **exact unique minimal PSD Loewner majorant** $M + (1 - 2u_1^2)I = 2(I + u_1 A_{C_7}) \succeq 0$, so $0 \preceq M_+^{\otimes K^c} \preceq 2^{n-k}(I + u_1 A_{C_7})^{\otimes K^c}$ (and entrywise $M \le_{\mathrm{entry}} 2(I + u_1 A_{C_7})$ directly). Using the exact $k$-tube Parseval identity
   $$\frac{1}{|I_n|}\big\langle \mathbf{1}_{I_n},\, \big(J_7^{\otimes K} \otimes (I + u_1 A_{C_7})^{\otimes K^c}\big)\mathbf{1}_{I_n}\big\rangle = \vartheta_7^k\,\pi_{\mathrm{IS}}(k_K = 0) \le \vartheta_7^k,$$
   summing over all $\binom{n}{k}$ subsets $K$ gives
   $$T_k(I_n) \le \binom{n}{k} (p_0 u_1^2 \vartheta_7)^k (2p_0)^{n-k} = \binom{n}{k} (0.48427053)^k (0.94790492)^{n-k}.$$
   Solving $h_2(\alpha) + \alpha\ln(0.48427053) + (1-\alpha)\ln(0.94790492) = 0$ yields **$\alpha^* = 0.01108921$**: for every $\alpha < \alpha^*$, $\sum_{k \le \alpha n} T_k(I_n) \to 0$ exponentially! Thus keeping $H_2^{\mathrm{fiber}} = o(1)$ forces $\Omega(1)$ collision mass at macroscopic multi-barrier crossings $c > 0.01108921\,n$. *(By contrast, tight `C5_2` satisfies $T_0 = 0.62229124, T_1 = 0.37770876$, so `C5_2^m` concentrates at $c = 0.188854\,n \gg \alpha^* n$.)*

---

## 2. Conservation-Law $\leftrightarrow$ Fourier $(w_1, w_2)$ Budget Identity (`M115.T1.2`)

Because $\pi_{\mathrm{IS}}(k) \equiv \nu_{u_1}(k)$ is a probability distribution supported on $\{0, \pm 1, \pm 2\}^n$ with $\pi_{\mathrm{IS}}(k_j = 0) = \frac{1 + F_j(u_1)}{\vartheta_7}$, averaging over $j = 1, \dots, n$ yields:
$$\frac{1}{n}\mathbb{E}_{K \sim \pi_{\mathrm{IS}}}[w_1(K) + w_2(K)] = \bar{\eta} = 1 - \frac{1 + F(u_1)}{\vartheta_7}.$$
Substituting into Move 111's Conservation Law gives the **exact Fourier-to-Tunneling Budget Identity**:
$$\frac{\vartheta_7}{n}\mathbb{E}_{K \sim \pi_{\mathrm{IS}}}[w_1(K) + w_2(K)] + \sum_{r=2}^{n-1}\big((2u_1)^r - 2u_1\big)\bar{q}(r) = (\vartheta_7 - 1 - 4u_1) + 2u_1\varepsilon + (2u_1 - 1)\bar{q}(0) \ge 0.0978347.$$
- **Tight controls (`C5_2`, `C5_4_KF`, `P13_2`, `P17_2`):** Both sides vanish (`0.0 = 0.0`).
- **Fake defeat (`f_sharp`, `g_unip4`):** On `g_unip4`, $\pi = \delta_0$ and $\bar{q} \equiv 0$, violating $0 \ge 0.0978347$. On `f_sharp` ($n=2..5$), $\sum \pi_f = 0.865938 \to 0.863019 < 1$ (non-Boolean), $\mathbb{E}_{\pi_f}[w_1+w_2]/n = 0.002549 \to 0.000062 = O(1/n) \to 0$, and $\pi_f(w_1+w_2 > 0.1 n) = 0.003001 \to 0.000082 \to 0$ (while $H_2^{\mathrm{fiber}} = 0.072961 \to 0.029479 = O(1/n) \to 0$).

---

## 3. Exact Fourier Tail, Multi-Barrier $T_c$, $r \in [2, r_0(\delta)]$, & `DTC` Census (`M115.T1.3`)

At $\delta = 0.01$, $r_0(\delta) = \frac{\ln((\vartheta_7 - 1)/\delta)}{\ln(2u_1)} = 52.219912$.

| Benchmark | $d, M$ | $H_2^{\mathrm{fiber}}$ | $\Delta_{\mathrm{dec}}$ | `DTC/n` | $\pi_{\mathrm{IS}}(0)$ | $\bar{\eta} = \frac{\mathbb{E}[w_1+w_2]}{d}$ | $\pi_{\mathrm{IS}}(>0.1d)$ | $T_0$ | $T_1$ | $T_{\ge 2}$ | $r \ge 2$ share of $\mathbb{E}[\psi]$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **`I_3`** | `1, 3` | `0.040291` | `0.066684` | `0.000000` | `0.904250` | `0.095750` | `0.095750` | `0.765887` | `0.194623` | `0.000000` | `0.0%` |
| **`I_10`** | `2, 10` | `0.026515` | `0.035906` | `0.182707` | `0.908520` | `0.082822` | `0.091480` | `0.586583` | `0.357509` | `0.004261` | `0.0%` |
| **`I_33`** | `3, 33` | `0.025137` | `0.029221` | `0.225302` | `0.903682` | `0.082971` | `0.096318` | `0.449256` | `0.447680` | `0.030425` | `18.74%` |
| **`I_108`** | `4, 108` | `0.022486` | `0.025490` | `0.266555` | `0.891441` | `0.090102` | `0.108559` | `0.344079` | `0.498548` | `0.071356` | `33.34%` |
| **`I_367`** | `5, 367` | `0.015789` | `0.016901` | `0.288497` | `0.913066` | `0.071692` | `0.086934` | `0.263526` | `0.548993` | `0.111570` | `55.99%` |
| **`d6_1109`** | `6, 1109` | `0.022085` | `0.026016` | `0.258602` | `0.831639` | `0.096809` | `0.168361` | `0.201831` | `0.482862` | `0.191201` | `60.14%` |
| **`bundle_1089`** | `6, 1089` | `0.027305` | `0.030379` | `0.247024` | `0.816641` | `0.112055` | `0.183359` | `0.201831` | `0.457826` | `0.189230` | `52.00%` |
| **`PTS30_VFREE_H1`** | `3, 30` | `0.047126` | `0.055546` | `0.189401` | `0.821529` | `0.152783` | `0.178471` | `0.449256` | `0.374244` | `0.044661` | `12.72%` |
| **`PTS32_GLOBAL_LIFT`** | `3, 32` | `0.028092` | `0.035369` | `0.179446` | `0.876297` | `0.098074` | `0.123703` | `0.449256` | `0.428605` | `0.041317` | `16.48%` |
| **`PTS12_AX0_VORTEX`** | `3, 12` | `0.082167` | `0.110755` | `0.057215` | `0.328612` | `0.322823` | `0.671388` | `0.449256` | `0.278196` | `0.054077` | `0.0%` |
| **`T_MDS`** | `3, 9` | `0.234970` | `0.268766` | `0.041004` | `0.246459` | `0.698583` | `0.753541` | `0.449256` | `0.000000` | `0.044898` | `0.0%` |
| **`I10_sq`** | `4, 100` | `0.026515` | `0.035906` | `0.182707` | `0.825408` | `0.082822` | `0.174592` | `0.344079` | `0.419417` | `0.135877` | `6.71%` |
| **`I3_x_I10`** | `3, 30` | `0.031107` | `0.046165` | `0.121805` | `0.821529` | `0.087131` | `0.178471` | `0.449256` | `0.387973` | `0.073672` | `0.0%` |
| **`C5_2`, `C5_4_KF`** | `2/4, 5/25` | `0.000000` | `0.000000` | `0.266007` | `1.000000` | `0.000000` | `0.000000` | — | — | — | — |

All $C_7$ benchmarks satisfy `0` 3D Bianchi violations and 7-ring $\le 20$ (`I_367`: $N_1/N_2/N_3 = 1243/3935/6749$, `3586` vortices; `d6_1109`: $15373/28522/46837$, `20430` vortices; `bundle_1089`: $11443/30910/45275$, `11092` vortices, $F_0(0.60) = 2.313231$).

---

## 4. Complete Decoupling Obstruction (`M115.T1.4`, `refuted`)

Consecutive-barrier phase constraints in $(U_3(j), \chi_j)$ ($\Delta\chi_j \not\equiv \pm 1 \pmod 7$, 7-ring $\le 20$, 3D Bianchi $\sum w = 0$, $r \in [2, r_0(\delta)]$) are closed under global phase shifts $\chi_j \mapsto \chi_j + c$ and local defect avoidance, and decouple completely from $H_2^{\mathrm{fiber}} \ge c > 0$, $\pi_{\mathrm{IS}}(B(\delta n)) \le e^{-c'n}$, and `SliceLoss - DTC/n >= c > 0`:
- **(O1) `T_MDS` annihilation of $U_3$:** Has $N_3 = 0$ (`[108, 0, 0]`), `0` 7-rings in $U_3$, `0` vortices, yet achieves $\Theta(C_7)$ as $B = B_d^*$ approaches capacity (`H2_fiber` governed by base $B$).
- **(O2) $w \equiv 0$ global-lift & `{0,2,4}^{(1-\lambda)n} \times I_{10}^m$ decoupling:** `PTS32_GLOBAL_LIFT` (`0` vortices, global height lifts), `I10_sq` (`0` vortices, `H2_fiber = 0.026515`), and `I3^a x I10` (`a=1..6`, $\varepsilon = 0.066667 \to 0.025000 \to 0$ with $w \equiv 0$ and $H_2^{\mathrm{fiber}} = 0.031107 \to 0.036847$ driven by `I_3` gap, not $r \ge 2$ barriers) satisfy every local phase constraint with zero frustration.
- **(O3) `Shallow Trap A` & `DTC` absorption:** `Shallow Trap A` ($\bar{q}(0) = 0.630238, \bar{q}(2) = 1.369762$ at $r = 2 \in [2, r_0(\delta)]$) absorbs `100%` of the Conservation-Law budget (`0.167108 = 0.167108`), leaving $\bar{\eta} = 0$; on `bundle_1089`, `DTC/n = 0.247024` absorbs `89.1%` of `SliceLoss = 0.277403` (and `100%` on `C5_2`, `C5_4_KF`).
- **(O4) First-moment $\not\Rightarrow H_2^{\mathrm{fiber}} > 0$:** A measure with $\pi(0) = 0.90$ and $\pi(k^*) = 0.10$ at $w_1+w_2 = d$ has $\bar{\eta} = 0.10$ yet $H_2^{\mathrm{fiber}} = 0.009321$ ($d=10$) $\to 0.001054$ ($d=100$) $= O(1/d) \to 0$; by `M114.T1.1` ($H_2^{\mathrm{fiber}} \le g_n$), proving $H_2^{\mathrm{fiber}}(I_n^*) \ge c > 0$ uniformly is equivalent to $\Theta(C_7) < \vartheta_7$ itself.

---

## 5. Full A3 Calibration Gauntlet (`PASS` — `check_track1_tunneling_h2fiber.py`)

| Control | Reference | Track 1 Verified Result | Status |
|---|---|---|---|
| `selftest`, `K_1..K_6_bar` | `calibration_suite.py` | `selftest = PASS`; `K_m_bar = 1.0..6.0` | **PASS** |
| `P_6`, `H_8`, `W32.3`, `G_27` | `P_6=3, H_8<=3.301694, rk=7, vt=9` | `P_6=3.00000001, H_8=3.30169438, W32.3 ok, G_27 rk=7, vt=9.00000009` | **PASS** |
| `C5_2`, `C5_4_KF`, `C5_tree5/7/9`, `d=20` | `H2=Dd=0.0`, `O(1/d)`, `mu>1` | `C5_2, C5_4_KF: 0.0`; trees `0.014885->0.010632->0.008270`; `d20 = 32505856/9765625` | **PASS (exact)** |
| `P_13^2`, `P_17^2`, `C_9^3` | `alpha=3, vt=sqrt(p), I_64, psi0=1` | `P13/P17 max|psi-1|=0.0`; `I_64 H2=0.036138`; `4-pt |psi(0)-1|=1e-15` | **PASS (exact)** |

## 6. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa/checks/check_track1_tunneling_h2fiber.py
```
