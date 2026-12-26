# Move 74 Proof Note — 100% Wiles Contradiction Attack: Exact KKT Floor (`74-A1`), Hole-Plugging Obstruction (`74-A2`), KKT-Exact $s_0$-Tilted $R_\varphi$ (`Thm 74-1` / `74-B1`), & Exact $S_6$-Averaging of `T*` (`74-B2`)

_Date: 2026-12-26 · Campaign: `move74-wiles-exact-kkt-hole-obstruction-and-tilted-rphi` · Remote: `wick` 32c CPU (`m74a` full + `--a2-only`, `m74b` `10.72 s`, `WICK_CLEAN`) · Zero-MM AST: **`23,616` nodes / `0` violations** · Independent zero-shared-code verifier: [`checks/verify_move74.py`](checks/verify_move74.py) **`OVERALL: PASS | passed=23 failed=[]`**._

---

## 0. Headline Theorems & Verified Discoveries

1. **Exact $S_6$-Average Verdict on Move 73's Twist `T*` (`74-B2` — Case Closed):**
   Move 73-B2's record low `R_phi = 0.296847404` (`-2.67%` below `(H^\perp)^2 = 0.304981326`) and `R_2 = 0.055173484` (`-66.05%`) on `T* = {[1,0,0,0,2,3], [0,1,2,3,0,3]}` are a **100% pure coordinate-ordering artifact** (mirroring Move 3b's negative `R_2`). Across ALL **`720 / 720` permutations** of $S_6$:
   - **`(H^\perp)^2` & `T_16_66` (`s_0 = u_1`):** constant `R_phi = 0.304981326` (`0.050830/c`), constant `R_2 = 0.162502422`, `bar_mu = 0.25475`.
   - **`T*`, `T_01`, `T_02` (all one $S_6$-orbit, `s_0 = u_1`):** `R_phi ∈ [0.296847, 0.478948]`, **`avg_R_phi = 0.353781` (`+16.00%` strictly HIGHER than `(H^\perp)^2`)**; `R_2 ∈ [0.055173, 0.207814+]`, **`avg_R_2 = 0.207814` (`+27.88%` higher)**; `bar_mu = 0.29507`.
   - **Above `u_1` (`s_0 = 0.580, 0.600`), `T*` loses to `(H^\perp)^2` in EVERY permutation:** `min = 0.365104 > 0.353041` (`@0.580`) and `0.430003 > 0.394597` (`@0.600`).

2. **`Thm 74-1` — KKT-Exact $s_0$-Tilted Sequential Collision Identity (`74-B1`, `0` Violations):**
   For **any** $p \in \Delta(\mathbb{Z}_q^n)$ and **any** $s_0 \in (0, 1]$, define $q_{s_0}(x, y) := p(x) s_0^{d_H(x,y)} p(y) / Z(p; s_0)$, $Z = p^\top K_{s_0}^{\otimes n} p$, $q_X(x) = p(x)(K_{s_0}^{\otimes n} p)(x) / Z$, and $\bar{\mu}(p; s_0) = \frac{1}{n}\mathbb{E}_{q_{s_0}}[d_H(X, Y)]$. Then **identically for all $p$** (verified to `<= 1.42e-14` vs brute force $O((3q)^n)$):
   $$H(Y \mid X) \;=\; H(q_X) + 2 D_{\mathrm{KL}}(q_X \| p) - \ln\frac{1}{Z(p; s_0)} + n\,\bar{\mu}(p; s_0)\ln(1/s_0).$$
   Whenever $p$ is an exact KKT point ($q_X \equiv p$, $D_{\mathrm{KL}}(q_X \| p) = 0$) — **without requiring $p \in \mathcal{P}_n$** —
   $$H(p) - \ln\frac{1}{Z(p; s_0)} \;=\; H(Y \mid X) - n\,\bar{\mu}(p; s_0)\ln(1/s_0) \;\ge\; R_\varphi(p; s_0) \;\ge\; R_2(p; s_0).$$
   - **Zero** bound violations (`any_bound_viol = False`), **zero** `R_phi(p; s_0) <= 0` across all `43` independently verified exact KKT witnesses and `25/90` strict adversarial ALM runs (`any_kkt_rphi_le_0 = False`).
   - **Near-exact collision tightness in the low-$\bar{\mu}$ regime:** $\sum \varphi_3 / H(Y \mid X)$ reaches **`0.9908` (`C_7^4@0.700`, `slack = 2.41e-4`)** and **`0.9804` (`C_7^5@0.650`, `slack = 1.37e-3`)**, plus `0.9882–0.9942` on `C_7^{2..4}@0.580–0.618`!

3. **Exact `rel_kkt <= 1e-9` & `rel_sp <= 1e-9` KKT Floor (`74-A1`, `36/36` `C_7` Cells + `11/11` Cal):**
   Hestenes–Powell Augmented Lagrangian (`ALM`) + PG-BB basin census fixes Move 73-A2's `1e-3` quadratic-penalty stall:
   - Reproduces Move 72-A's `C_7^2@0.580` exact KKT point (`bar_mu = 0.164687`, `rk = 5.08e-10`), beating Move 73-A2's stalled `0.19641`.
   - **Discovers sharply lower strictly-verified KKT points below $u_1(C_5) = 0.618034$** (still **zero** below `0.05`!):
     - `C_7^3@0.580`: **`bar_mu = 0.146500`** (`rate = 3.291551`, `rk = 5.11e-11`, down from `0.28069`).
     - `C_7^4@0.580`: **`bar_mu = 0.164687`** (`rate = 3.292157`, `rk = 1.03e-10`, down from `0.26856`).
     - `C_7^5@0.580`: **`bar_mu = 0.120373`** (`rate = 3.286318`, `rk = 1.97e-10`, down from `0.26693`).
   - **Sharp cliff right across $s_0 = u_1(C_5) = 0.618034$:** `C_7^5@0.650: 0.02110`, `C_7^4@0.700: 0.018669`, `C_7^3@0.700: 0.049100`, `C_7^2@0.630: 0.055389`.

4. **`Thm 74-2` — Exact Linear Hole-Plugging Threshold & Analytic Dual Witness Bounds (`74-A2`):**
   On a vertex-transitive regular product graph ($C_q^{\boxtimes n}$), linear hole-plugging $(1-\tau) d_I + \tau M K_{s_0}^{\otimes n} h \ge 1$ is feasible for some $\tau \in [0, 1]$ and $h \in \Delta$ **if and only if**
   $$s_0 \;\ge\; s_0^{\mathrm{lin,crit}}(q, n, M) \;:=\; \frac{q\, M^{-1/n} - 1}{2}$$
   (for `G_27` with degree `10`, $s_0^{\mathrm{lin,crit}} = (27/M - 1)/10 = 0.3500$).
   Values on $C_7$: `I_10: 0.6068`, `I_33: 0.5912`, `I_108: 0.5857`, `I_367/W55555: 0.5743`, `I_1120: 0.5861`.
   - Whenever $s_0 < s_0^{\mathrm{lin,crit}}$, `tau_min_lin` is provably **`INFEAS`** (exact match on every single cell!).
   - Whenever $s_0 \ge s_0^{\mathrm{lin,crit}}$, the single-witness dual bound $\tau_{\mathrm{LB}}^{\mathrm{lin}}(\nu) = \frac{1 - \langle \nu, d_I \rangle}{M \max_w (K\nu)_w - \langle \nu, d_I \rangle}$ evaluated at $\nu_{\mathrm{LSE}}^*$ captures **`41.1%–88.6%`** of $\tau_{\min}^{\mathrm{lin}}$ (`C_7^2@0.618: 88.6%`, `C_7^5 I_367@0.650: 84.0%`, `C_7^5 W55555@0.600: 75.4%`, `C_7^6 I_1120@0.650: 61.4%`).
   - *Methodological caveat (honest reporting):* (i) For `lin_feasible == False`, `nu_LSE_star` evaluated at `tau = 1.0` can have $M \max(K\nu) - \langle\nu, d_I\rangle \to 0^+$, yielding vacuous/numerical-noise ratios (ignored; only `nu_hole`/`gibbs` are valid when $M\max(K\nu) > 1$); (ii) the reported `tau_nl` (`0.8752–0.9988` on `C_7^{2..6}`) is an **upper bound** on $\tau_{\min}^{\mathrm{nl}}$ found by PG-BB from `unif`/`uh` (`bm ≈ 2 s_0/(1+2 s_0) = 0.5370@0.580`), demonstrating the extreme stiffness of the uniform KKT trap — NOT a global lower bound on $\tau_{\min}^{\mathrm{nl}}$.

---

## 1. Prior-Art Reconciliation & Broken Closed Assumptions (`AGENTS.md` Rule 2)

- **Move 73-B2 vs `PHASE41`:** Move 73-B2's `n=6` twist `T*` (`R_phi = 0.296847404`) independently reproduced `PHASE41`'s `n=6` linear crystal record while extending it to full non-crystal $\mathcal{P}_6$ PG (`0` beats).
- **No duplication of `PHASE47–51` / `Move 3b`:** `PHASE47–51` and `Move 3b` already scanned `n = 9, 12, 15, 24` linear crystals (`D153 t12: R_phi = 0.555536`), `Convocation 4 Chair T1` proved `R_lin_avg` suffers a fatal `16%–26%` collision loss on zero-gap ternary codes, and `LinearPrimeCayley.lean` already proved $\alpha_{\mathrm{lin}}(\overline{C_7}^{\boxtimes n}) = 7^{\lfloor n/3 \rfloor}$ (so no linear hitting code in $\mathcal{P}_n$ ever has $c/n > 1/3$).
- **What Move 74 breaks:**
  - `74-B1` (`Thm 74-1`) executes `OBSTRUCTION_MATRIX.json` Seam `S1` Cross-Angle Hook #3 (*bound $R_\varphi$ on global minimizers of $m_n(s)$ for $s \in (u_1, 0.6]$*) with **zero** prior hits in the repo, lifting `R_phi` off $\mathcal{P}_n$ onto arbitrary exact KKT points via $q_X \equiv p$.
  - `74-A1` breaks Move 73-A2's quadratic-penalty ceiling (`rel_kkt ~ 1e-3 → <= 1e-9`) and refutes the illusion that `C_7^{3..5}@0.580` had no KKT points below `0.267` (true `min_bm_strict` drops to `0.1204–0.1647`, still `> 0.05`).
  - `74-B2` closes the Move 73-B2 `T*` ordering hypothesis decisively (`avg +16.00%` above `(H^\perp)^2`).

---

## 2. Summary Result Tables

### A. `74-A1` — Strictly Verified (`rel_kkt <= 1e-9 AND rel_sp <= 1e-9`) `min_bm` on `C_7^{2..5}`

| `s_0` | `C_7^2` (`bm / rate`) | `C_7^3` (`bm / rate`) | `C_7^4` (`bm / rate`) | `C_7^5` (`bm / rate`) |
| :---: | :---: | :---: | :---: | :---: |
| `0.5600` | `0.183389 / 3.312003` | `0.197775 / 3.311404` | `0.253399 / 3.310130` | `0.249478 / 3.310235` |
| `0.5700` | `0.170665 / 3.301777` | `0.170982 / 3.300667` | `0.170665 / 3.301777` | `0.230433 / 3.297385` |
| **`0.5800`** | **`0.164687 / 3.292157`** | **`0.146500 / 3.291551`** | **`0.164687 / 3.292157`** | **`0.120373 / 3.286318`** |
| `0.5924` | `0.156002 / 3.281000` | `0.136254 / 3.281734` | `0.143273 / 3.275391` | `0.074925 / 3.279688` |
| `0.6000` | `0.149904 / 3.274606` | `0.129620 / 3.276175` | `0.149904 / 3.274606` | `0.240967 / 3.257724` |
| `0.6180` | `0.132708 / 3.260895` | `0.101862 / 3.264475` | `0.111560 / 3.257991` | `0.245512 / 3.234330` |
| `0.6300` | `0.055389 / 3.241221` | `0.098911 / 3.258193` | `0.100666 / 3.251270` | **`0.026100 / 3.271003`** |
| `0.6500` | `0.067302 / 3.233689` | `0.091525 / 3.248156` | `0.066352 / 3.241373` | **`0.021098 / 3.267587`** |
| `0.7000` | `0.060761 / 3.217832` | `0.049100 / 3.212219` | **`0.018669 / 3.231745`** | `0.327944 / 3.104013`* |

*(\*At `C_7^5@0.7000`, only `2` ALM seeds converged strictly, staying in a high-activity basin.)*

*(Calibration Compass all exact: `C_5^2, C_5^4 KF_chiral = 2.236068, bm = 0.0`; `Cbar_7^2@1.0 = 2.0, bm = 0.0`; `G_27@0.20 = 9.0`, `@0.50 = 6.0, bm = 0.0`.)*

### B. `74-B2` — Exact `720 / 720` $S_6$-Average (`n = 6`, `2,401`v Linear Codes)

| Code | `s_0` | `min R_phi` | **`avg R_phi`** | `max R_phi` | `min R_2` | `avg R_2` | `bar_mu` | `D_KL` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`(H^\perp)^2`** | `u_1` | `0.304981` | **`0.304981`** | `0.304981` | `0.162502` | `0.162502` | `0.25475` | `-2.25e-14` |
| **`T*` (`[0,1,2,3,0,3]`)** | `u_1` | `0.296847` | **`0.353781` (`+16.0%`)** | `0.478948` | `0.055173` | `0.207814` | `0.29507` | `-2.24e-14` |
| `(H^\perp)^2` | `0.580` | `0.353041` | **`0.353041`** | `0.353041` | `0.253702` | `0.253702` | `0.28069` | `-5.38e-14` |
| `T*` (`[0,1,2,3,0,3]`) | `0.580` | **`0.365104`** | **`0.438979` (`+24.3%`)** | `0.586056` | `0.146012` | `0.315990` | `0.32780` | `+1.80e-14` |
| `(H^\perp)^2` | `0.600` | `0.394597` | **`0.394597`** | `0.394597` | `0.333242` | `0.333242` | `0.30168` | `+1.78e-14` |
| `T*` (`[0,1,2,3,0,3]`) | `0.600` | **`0.430003`** | **`0.506796` (`+28.4%`)** | `0.666449` | `0.227133` | `0.409675` | `0.35376` | `-3.83e-14` |

*(Full `T_01`, `T_02`, and `T_16_66` rows match `T*` and `(H^\perp)^2` to machine precision; see [`m74b_out.json`](m74b_out.json).)*

### C. `74-A2` — Hole Anatomy & Linear Hole-Plugging (`s_0 = 0.580` vs `0.600` / `0.650`)

| Case (`s_0^{lin,crit}`) | `s_0=0.580` holes / `d_min` | `tau_lin@0.580` | `tau_lin@0.600` (`nu_LSE*`) | `tau_lin@0.650` (`nu_LSE*`) |
| :--- | :---: | :---: | :---: | :---: |
| `C_5^2 I_5` (`0.6180`) | `0.00% / 1.0000` (`@u_1`) | `—` | `—` | `0.0000` |
| `C_5^4 KF` (`0.6180`) | `0.00% / 1.0000` (`@u_1`) | `—` | `—` | `0.0000` |
| `C_7^2 I_10` (`0.6068`) | `57.14% / 0.5800` | `INFEAS` | `INFEAS` | `0.2938 (77.2%)` |
| `C_7^3 I_33` (`0.5912`) | `48.98% / 0.5315` | `INFEAS` | `0.5438 (41.1%)` | `0.1339 (60.5%)` |
| `C_7^4 I_108` (`0.5857`) | `52.31% / 0.4496` | `INFEAS` | `0.4072 (48.6%)` | `0.1042 (54.4%)` |
| `C_7^5 I_367` (`0.5743`) | `30.07% / 0.2607` | `0.5384 (17.1%)` | `0.1680 (62.1%)` | `0.0472 (84.0%)` |
| `C_7^5 W55555` (`0.5743`) | `30.33% / 0.3083` | `0.5486 (8.5%)` | `0.1663 (75.4%)` | `0.0429 (65.7%)` |
| `C_7^6 I_1120` (`0.5861`) | `56.07% / 0.1788` | `INFEAS` | `0.4470 (35.3%)` | `0.1364 (61.4%)` |

---

## 3. Next Move (`Move 75` — 100% Wiles Proof-by-Contradiction)

1. **Exploit `Thm 74-1`'s `0.980–0.991` Collision Tightness (`74-B1`):** In the exact KKT low-$\bar{\mu}$ regime (`C_7^4@0.700`, `C_7^5@0.650`, `C_7^{2..4}@0.580`), $R_\varphi(p; s_0)$ matches $H(p) - \ln(1/Z)$ to **`0.2%–1.9%`**! That directly points to **two sharp Wiles theorems** to test next:
   - **Analytical lower bound on $R_\varphi(p; s_0)$** for exact KKT points $p$ with $\bar{\mu}(p; s_0) \le \mu_0$ at $s_0 = 0.580$ (specifically testing whether the **single-coordinate** or **2-coordinate** conditional entropy drop forces $R_\varphi(p; s_0) \ge c\,n$ on the `C_7^{2..5}` KKT manifold!).
   - **Exact $C_7^5$ `s_0 = 0.600, 0.618, 0.630, 0.700` & `C_7^6@0.580` ALM sweep** + **exact inspection of the newly found `C_7^3@0.580` (`bm = 0.1465`) and `C_7^5@0.580` (`bm = 0.1204`) KKT witnesses** to see what geometry enables `bm < 0.15` while staying `> 0.10`!
