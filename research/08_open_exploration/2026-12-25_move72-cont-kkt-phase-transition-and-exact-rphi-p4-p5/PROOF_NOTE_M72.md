# Move 72 Proof Note — Dual-Track All-$n$ Pivot: Continuous KKT Phase Transition (`72-A`) & Exact $O(n\cdot 7^n)$ $R_\varphi$ Stress-Test on $\mathcal{P}_2..\mathcal{P}_5$ (`72-B`)

_Date: 2026-12-25 · Campaign: `move72-cont-kkt-phase-transition-and-exact-rphi-p4-p5` · Remote: `wick` 32c CPU (`m72a`: `1074.50 s`, `m72b`: `3389.61 s`, `WICK_CLEAN`) · Local independent verifier: [`checks/verify_move72.py`](checks/verify_move72.py) **`29/29 PASS` (`OVERALL: PASS`, `AST = 21,395` nodes / `0` violations)**._

---

## 0. Three Exact Theorems Grounding Move 72

1. **`Thm 72-1` (Thinned-$C_5$ Barrier — Retires Single-Axis $G(I_n) \ge c$ Alone):**
   Retaining each vertex of $I_5^{n/2} \subset C_5^{\boxtimes n}$ independently with probability $p_n = e^{-\sqrt{n}}$ yields $|I_{\mathrm{thin}}|^{1/n} \to \sqrt{5} = \vartheta(C_5)$ ($\varepsilon_n = n^{-1/2} \to 0$), **yet**
   $$G(I_{\mathrm{thin}}) \to h_5(0) - k_2(0) = \frac{2}{\sqrt{5}} - \frac{2}{5}(-2\cos\tfrac{4\pi}{5}) = \mathbf{0.247214 > 0}, \qquad \bar{P}_1(I_{\mathrm{thin}}) \to u_1(C_5) = 0.618034 < 1.$$
   Paired with `stage8/ub1_spatial_fiber` (local cylinder LPs collapse to $3.5^{1/d}\Theta(C_7)^{(d-1)/d} \to \Theta(C_7)$), any single-axis ($k = 1$) floor $G(I_n) \ge c > 0$ **cannot alone** prove $\Theta(C_7) < \vartheta(C_7)$ unless lifted exponentially or tied to global maximality.

2. **`Thm 72-2` (`M-T4-1a` Fixed-$s_0$ Global-Maximizer Constraint):**
   For every fixed $s_0 > u_1$ and every $p \in \Delta(\mathbb{Z}_7^n)$,
   $$\frac{1}{n}\ln\frac{1}{p^\top K_{s_0}^{\otimes n} p} \le \ln\vartheta_7 - \int_{u_1}^{s_0} \frac{\bar{\mu}(p; s)}{s}\,ds.$$
   Thus if $\Theta(C_7) = \vartheta(C_7)$ ($\varepsilon_n \to 0$), **every** global minimizer $p_n^*(s_0)$ of $p^\top K_{s_0}^{\otimes n} p$ over $\Delta(\mathbb{Z}_7^n)$ must satisfy $\bar{\mu}(p_n^*; s_0) = O(\varepsilon_n) \to 0$. Checked numerically along all optimal curves $C_7^{2..7}$: **`thm72_2_viols = 0`**.

3. **`Thm 72-3` (Exact $O(n \cdot 7^n)$ Forward–Backward Stencil Factorization of $R_\varphi(p; \pi)$):**
   For $p \in \mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$ and coordinate order $\pi = (\pi_0,\dots,\pi_{n-1})$, define $F_n = p$, $F_t = K_{u_1}^{(\pi_t)} F_{t+1}$ ($t = n-1 \to 0$) and $B_0 = p$, $B_{t+1} = K_{u_1}^{(\pi_t)} B_t$ ($t = 0 \to n-1$), with $Z = \sum_x p(x) F_0(x) = \vartheta_7^{-n}$ and $\tau = 1/Z$. Conditioning on $(x, d_{\pi_{<t}})$ depends **solely** on the hybrid state $z_t = (y_{\pi_{<t}}, x_{\pi_{\ge t}})$ with exact marginal mass $w_t(z_t) = \tau B_t(z_t) F_t(z_t)$ and exact conditional step probabilities $q_{t,\delta}(z_t) = u_1^{|\delta|} F_{t+1}(z_t + \delta e_{\pi_t}) / F_t(z_t)$ ($\delta \in \{-1,0,+1\}$). This reduces exact evaluation and reverse-mode gradients of $R_\varphi, R_2, R_J, R_{\mathrm{conv}}, R_{\mathrm{lin}}, H-L$ from $O(21^n)$ to **$O(n \cdot 7^n)$** with zero approximation.
   - **Verified vs naive $O(21^n)$ pair grouping:** max error **`2.22e-16` to `2.22e-15`** across `C_5^2 I_5`, `C_7^2 p_2`, `C_7^3 H^perp`, and random $\mathcal{P}_3$.
   - **Verified reverse-mode gradients vs central FD (6/6 checks):** `P_2`: `R_phi = 1.10e-8`, `R_2 = 7.01e-10`, `H-L = 1.51e-8`; `P_3`: `R_phi = 7.15e-9`, `R_2 = 4.84e-9`, `H-L = 1.09e-7`.

---

## 1. Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- **Retires Move 71 §4's proposed $P_3^2 \times C_7$ local-cylinder LP** (`Thm 72-1` + `stage8/ub1_spatial_fiber`).
- **Breaks Move 69 `P1` binary `J_low` lockout & Move 68-B locked-$I_n$ assumption:** Releasing binary-locked `J_low` ($\bar{\mu} = 0.009\text{–}0.022$) into continuous simplex KKT flow unlocks **`+0.36% to +1.77%`** rate gain across **100%** of tested `C_7^5, C_7^6` points (`7/9` escape strictly past the `bar_mu > max(0.05, 2*bm_jlow)` fluid threshold).
- **Breaks Bucket 45 / Move 3a's $O(21^n)$ $\mathcal{P}_3$ computational ceiling:** `Thm 72-3` scales exact unclipped $R_\varphi$ optimization to full **$\mathcal{P}_4$ (`2,401`v) and $\mathcal{P}_5$ (`16,807`v)** with strict `b0_err <= 7.98e-12` feasibility and zero conic SDP / matmul.

---

## 2. Track 1 (`72-A`) — Continuous KKT Phase Transition & `J_low` Escape (`wick` 32c, `1074.50 s`)

### A. Calibration Suite (All Exact)

| Control | Parameter | Result (`1/f` or `rate`) | `bar_mu` | `kkt` / `rel_kkt` | `supp` | Note |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `C_5^2 I_5` | `s0 = 0.70` | `2.2360679775` | `0.00e+00` | exact | `5` | exact $\sqrt{5}$ |
| `C_5^4 I_5^2` | `s0 = 0.70` | `2.2360679775` | `0.00e+00` | exact | `25` | exact $\sqrt{5}$ |
| `C_5^4 KF_chiral` | `s0 = 0.70` | `2.2360679775` | `0.00e+00` | exact | `25` | exact $\sqrt{5}$ |
| `Thinned-C_5` (`drop=1`) | `s0 = 0.65` | `2.23606798` | `0.00e+00` | `6.60e-13` | `25` | escaped back to $I_5^2$ |
| `Thinned-C_5` (`drop=3`) | `s0 = 0.65` | `2.23606798` | `0.00e+00` | `1.24e-13` | `25` | escaped back to $I_5^2$ |
| `Thinned-C_5` (`drop=5`) | `s0 = 0.65` | `2.22991351` | `0.05402` | `1.60e-14` | `45` | local KKT trap `< sqrt(5)` |
| `Cbar_7^2` (`W32.3`) | `mult = 1.00` | `4.45174664` | — | `1.95e-13` | `49` | exact $\vartheta(\overline{C_7})^2$ |
| `Cbar_7^2` (`W32.3`) | `mult = 1.50, 2.00` | `4.00000000` | — | `3.66e-15` | `4` | exact $\alpha(\overline{C_7}^2)=4$ |
| `G_27` | `s0 = 0.20 → 1.00` | `9.0000 → 6.0000` | — | `-8.33e-17` | `26 → 6` | exact $\vartheta \to \alpha(G_{27})=6$ |

### B. Main `C_7^{5..7}` Continuous KKT Phase Transition (Key Points)

| $n$ ($N$) | $s_0$ | Best `rate` | `In_rate` | `unif` | $\bar{\mu}$ | `supp` | `mass_I` | `rel_kkt` | Best Seed |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `5` (`16,807`) | `0.5600` | `3.311107` | `3.257866` | `3.301887` | `0.2129` | `2,675` | `0.0230` | `2.33e-05` | `Fl_S87_x_p2star` |
| `5` | `0.5800` | `3.288405` | `3.257866` | `3.240741` | **`0.1808`** | `2,250` | `0.0228` | `7.45e-07` | `FlJit_S87_x_p2star` |
| `5` | `0.5924` | `3.279688` | `3.257866` | `3.203955` | **`0.0749`** | `766` | `0.5785` | `5.65e-06` | `InJit_W55555` |
| `5` | `0.6000` | `3.277011` | `3.257866` | `3.181818` | `0.0537` | `631` | `0.5974` | `1.32e-08` | `In_W55555` |
| `5` | `0.6100` | `3.274339` | `3.257866` | `3.153153` | `0.0411` | `564` | `0.8651` | `2.32e-09` | **`Jlow_exact`** |
| `5` | `0.6200` | `3.272589` | `3.257866` | `3.125000` | `0.0312` | `487` | `0.6131` | `1.05e-09` | `InJit_W55555` |
| `5` | `0.6500` | `3.268558` | `3.257866` | `3.043478` | `0.0218` | `419` | `0.9023` | `3.32e-12` | `In_I367` |
| `5` | `0.8000` | `3.260267` | `3.257866` | `2.692308` | `0.0039` | `374` | `0.9826` | `3.55e-12` | `InJit_I367` |
| `6` (`117,649`) | `0.5800` | `3.291551` | `3.222575` | `3.240741` | `0.1465` | `8,100` | `0.0087` | `4.37e-06` | `Fl_S87_sq` |
| `6` | `0.6000` | `3.276175` | `3.222575` | `3.181818` | `0.1296` | `7,569` | `0.0085` | **`-1.30e-14`** | `Fl_S87_sq` (exact KKT!) |
| `6` | `0.6200` | `3.265578` | `3.222575` | `3.125000` | `0.0527` | `1,949` | `0.5754` | `5.29e-04` | `InJit_I1120` |
| `6` | `0.6500` | `3.255402` | `3.222575` | `3.043478` | `0.0457` | `1,707` | `0.6578` | `5.75e-03`\* | `InJit_I1120` |
| `6` | `0.7000` | `3.241659` | `3.222575` | `2.916667` | `0.0292` | `1,489` | `0.8462` | `3.98e-08` | `InJit_I1120` |
| `6` | `0.8000` | `3.231914` | `3.222575` | `2.692308` | `0.0134` | `1,299` | `0.9119` | `1.29e-10` | `InJit_I1120` |
| `7` (`823,543`) | `0.5800` | `3.290233` | `3.232272` | `3.240741` | `0.1602` | `40,025` | `0.0043` | `1.71e-02`\* | `Fl_S87_sq_x_V1` |
| `7` | `0.6000` | `3.273756` | `3.232272` | `3.181818` | `0.0898` | `12,080` | `0.6683` | `8.55e-04` | `InJit_I3686` |
| `7` | `0.6200` | `3.265781` | `3.232272` | `3.125000` | `0.0569` | `7,181` | `0.7236` | `6.74e-05` | `InJit_I3686` |
| `7` | `0.6500` | `3.258272` | `3.232272` | `3.043478` | `0.0396` | `5,831` | `0.7496` | `1.07e-04` | `InJit_I3686` |

*\*Honest caveat: `C_7^6@0.650` (`rel_kkt = 5.75e-3`, `2,500` iters) and `C_7^7@0.580` (`rel_kkt = 1.71e-2`, `1,800` iters) hit their iteration budget before full KKT polish.*

### C. Binary-Locked `J_low` Escape Under Continuous KKT Flow

| $n$ | $s_0$ | `J_low` $M$ (`flips`) | `rate_jlow` | `bm_jlow` | After `rate` | After `bm` | `gain` | Escaped Fluid? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `5` | `0.5700` | `381` (`14`) | `3.264281` | `0.0180` | `3.295038` | `0.1913` | `+0.9422%` | **True** |
| `5` | `0.5800` | `381` (`14`) | `3.263227` | `0.0191` | `3.286314` | `0.1205` | `+0.7075%` | **True** |
| `5` | `0.5924` | `375` (`8`) | `3.262135` | `0.0100` | `3.279587` | `0.0759` | `+0.5350%` | **True** |
| `5` | `0.6000` | `375` (`8`) | `3.261711` | `0.0104` | `3.276893` | `0.0551` | `+0.4655%` | **True** |
| `5` | `0.6100` | `375` (`8`) | `3.261133` | `0.0110` | `3.274339` | `0.0411` | `+0.4050%` | False (stays high-mass `I_367`) |
| `5` | `0.6200` | `374` (`7`) | `3.260596` | `0.0092` | `3.272478` | `0.0303` | `+0.3644%` | False |
| `6` | `0.5800` | `1,180` (`60`) | `3.228088` | `0.0224` | `3.285346` | `0.1406` | **`+1.7737%`** | **True** |
| `6` | `0.5924` | `1,169` (`49`) | `3.226541` | `0.0190` | `3.277458` | `0.1028` | **`+1.5781%`** | **True** |
| `6` | `0.6000` | `1,160` (`40`) | `3.225869` | `0.0152` | `3.273587` | `0.0850` | **`+1.4792%`** | **True** |

**Key structural take-away:** The binary `J_low` lockout that killed `Move 69 P1` **vanishes completely** in continuous simplex space: every `J_low` seed improves immediately (`+0.36% to +1.77%`), and `C_7^5` exhibits a sharp fluid→code crossover at **$s_c^{\mathrm{cont}}(5) \in (0.580, 0.5924)$** (`bar_mu` plunges `0.1808 → 0.0749`).

---

## 3. Track 2 (`72-B`) — Global Stress-Test of `S1` Sole Survivor $R_\varphi$ on $\mathcal{P}_2..\mathcal{P}_5$ (`wick` 32c, `3389.61 s`)

*(Bug caught & fixed before final run: initial `m72b` line search accepted infeasible Dykstra iterates with `b0_err ~ 1e-3`, masking `H^perp × p_1^*`. Final run enforces a hard `b0_err <= 1e-11` feasibility gate and monotonic best tracking.)*

### A. Controls & Dykstra-Projected Optimal Independent Sets

- `C_5^2 I_5`, `C_5^4 I_5^2`, `C_5^4 KF_chiral`: **`R_phi = R_2 = H - L = 0.000000000`** exact.
- `C_7^1 p_1^*`: `R_phi = 0.327956932`, `R_2 = 0.263963026`, `H-L = 0.328375897`.
- `C_7^3 H^perp`: **`R_phi = 0.152490663` (`0.050830/coord`)**, `R_2 = 0.081251211`, `H-L = 0.294034635`.
- Projected IS (`R_phi/n`): `I_10`: `0.315958` (`b0=8.3e-13`), `I_33`: `0.281714` (`9.4e-13`), `I_108`: `0.303558` (`4.4e-11`), `I_367`: `0.291496` (`2.5e-8`), `W55555`: `0.293098` (`3.0e-9`), `I_1120`: `0.288052` (`5.6e-4`).

### B. Full $\mathcal{P}_2..\mathcal{P}_5$ Global Minimization (`any_rphi_le_0 = False`)

| Polytope ($N$) | Starts | Best Seed | Best `R_phi` (best ord) | `R_phi/n` | vs $H^\perp/3$ | `R_2` (min) | `H-L` (min) | `supp` | `b0_err` |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathcal{P}_2$ (`49`) | `53` | **`kkt_0.580`** | **`0.431685351`** | `0.215843` | `4.2463×` | `0.311469` | `0.448010` | `21` | `7.90e-13` |
| $\mathcal{P}_3$ (`343`) | `55` | `Hperp_jit2` | **`0.152490663`** | **`0.050830`** | **`1.0000×`** | `0.081251` | `0.294035` | `49` | `3.73e-13` |
| $\mathcal{P}_4$ (`2,401`) | `39` | `Hperp_x_p1` | **`0.480447595`** | `0.120112` | `2.3630×` | `0.345214` | `0.622411` | `245` | `1.28e-16` |
| $\mathcal{P}_5$ (`16,807`) | `23` | `Hperp_x_p2best` | **`0.584176014`** | `0.116835` | `2.2985×` | `0.392622`\* | `0.742045` | `1,029` | `7.98e-12` |

*\*Note: on $\mathcal{P}_5$, `R_2` dropped `-0.000098` below `R_2(H^perp) + R_2(P_2^best) = 0.392720` (`b0 = 7.55e-12`, `160` iters) — a tiny genuinely non-product `R_2` improvement while `R_phi` remained strictly tensor-additive (`diff = 4.36e-12`).*

**Cross-track discovery:** Our `72-A` continuous KKT minimizer projected from `s_0 = 0.580` (`kkt_0.580`) discovered a sharper extremal law on $\mathcal{P}_2$ (**`R_phi = 0.431685351`**, `supp = 21`, beating all 48 cold starts and Move 3a's `0.454437` by **`-0.0228`**!). On $\mathcal{P}_3$, even a 20% random perturbation of $H^\perp$ snapped cleanly back to exact $H^\perp$ (`0.152490663`). On $\mathcal{P}_4$ and $\mathcal{P}_5$, zero starts beat the exact additive products $H^\perp \times p_1^*$ and $H^\perp \times P_2^{\mathrm{best}}$.

---

## 4. Next Move (`Move 73`)

1. **Exploit `72-B`'s non-product `R_2` dip (`-0.000098` on $\mathcal{P}_5$):** Inspect the exact support/DFT anatomy of the non-product `R_2` descent vector on $\mathcal{P}_5$ (and test $\mathcal{P}_6$ around $H^\perp \times H^\perp$ with perturbed non-product twists — e.g., Move 54's 16 non-product `n=6` $H^\perp$-twists!).
2. **Bridge `72-A`'s exact $s_c^{\mathrm{cont}}(n)$ crossover to an analytical all-$n$ proof:** Because `J_low` vanishes continuously and `C_7^5` drops from $\bar{\mu} = 0.1808 \to 0.0749$ across $(0.580, 0.5924)$ while `C_7^6 Fl_S87_sq` reaches exact `kkt = -1.30e-14` at `s_0 = 0.600`, characterize the exact dual certificate / minimum-activity constraint forcing $\bar{\mu}(p_n^*; s_0) \ge c > 0$ on continuous global minimizers (and check why `C_7^6@0.600` beats `I_1120` by `+0.0536` in rate!).
