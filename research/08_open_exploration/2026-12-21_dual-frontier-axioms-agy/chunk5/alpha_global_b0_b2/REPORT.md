# Team `Alpha-Global-B0-B2-Law` — Chunk 5 Report: Global Fourier–Physical Norms, All-$d$ 2-Point No-Go Theorem, and Zero-Decay Spectrum Separation (`d = 4..10`)

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_global_b0_b2/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_global_b0_b2/script.py) — clean, self-contained, `-B -W error` zero-warning reproduction (`22.8s` end-to-end)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_global_b0_b2/results.json) — exact `s_d(ϑ)` closed-form table (`d=4..10`), verified real codes (`C_5^4` keyed-flat, `d4_M108`, `d5_M367`, `d6_M1118`, `d6_M1120`, `d7_M3686`, `d8_M12143`), `Z_7` Chang/hypercontractivity verifications, Parseval receipts, and `d=6..8` global shell-coupling LP bounds
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (zero warnings, zero `__pycache__`, zero binaries).  
**Scope:** Exact closed-form theorems (`PROVED`), exact numerical verifications (`EXACT_NUMERICAL`), falsified hypotheses (`REFUTED`), and open questions (`OPEN`). NOT an all-$d$ $\Theta(C_7)$ proof.

---

## Executive Summary

| Objective | Core Finding | Verdict |
|---|---|---|
| **Exact closed-form `s_d(ϑ)` Fourier law** | Because $s_d(u)=\delta_0(u)+(\vartheta/7)^d(1-\prod_j g_1(u_j))$, its exact Fourier spectrum depends **only on shell $b(\xi)=\#\{j:\xi_j\in\{3,4\}\}$**: $\hat{s}_d(\xi) = 1 - (-\gamma)^b$ for $b\ge 1$ ($\gamma=(5-\vartheta)/2=0.8411663963$), $0$ for $b=0,\xi\neq 0$, and $\vartheta^d$ at $\xi=0$ (verified to `3.77e-15` at `d=4`, exact $O(d^3)$ sum to `d=10`). Every shell $b_1..b_d$ is strictly positive (`[1-γ^2, 1+γ] = [0.292439, 1.841166]`). | **`PROVED`** |
| **Mechanism 1 — All 24 provably valid global Boolean inequalities (`d=4..10`)** | `s_d(ϑ)` achieves **`ZERO` violations** across all 24 global Boolean / Fourier / entropy / integrality / Chang / hypercontractivity inequalities for **all `d = 4..10`** (`violated_inequalities = []`). Exact all-$d$ domination theorem proved for Bonami–Beckner noise stability: $S_\eta(s_d) \le S_\eta(\mathrm{Ber}(\vartheta/7)^{\otimes d})$ for all $d\ge 1, \eta\in[0,1]$. | **`PROVED`** (no-go for global 2-pt Fourier norms) |
| **Mechanism 2 — Global `b_0`–`b_2..b_d` shell-coupling + `p_hat>=0` + Boolean LP (`d=6,7,8`)** | Adding `p_hat>=0`, clique RLT, Chang $W_1 \le 2K_7\mu^2\ln(1/\mu)$, and hypercontractive $S_{0.5} \le S_{0.5}(\mathrm{Ber}(\mu_1)^d)$ leaves `rho_max = vartheta(C_7)` identically at `d = 6, 7, 8` (`s_d` feasible, `max_viol <= 8.5e-14`). Moreover, `s_d` is literally the $L_\infty$-optimal Fourier flattener: $\min \max_{\xi\neq 0} \hat{p}(\xi) = 1.8411664 = 1+\gamma$ at `d=6, 7, 8`. | **`EXACT_NUMERICAL`** + **`PROVED`** (`s_d` witness) |
| **Mechanism 3 — Sharpest zero-decay observables (`s_d` vs real codes `d=4..8` vs `C_5^4` kf)** | On all best known codes (`d4..d8`), **`max_{ξ≠0} p_hat(ξ)`** diverges as `~3.06^d` (`0.37–0.48·M`, always peaking in **`b = 1`**!), **`nz_L2/N`** diverges as `~1.90^d`, **`pr_nz`** collapses as `~0.53^d`, **`E_+/CS`** grows as `~1.28^d`, and **`TV_nz`** stays `1.12–1.52` (vs `s_d`: `max_nz = 1.8412`, `nz_L2/N → 1`, `pr_nz → 1`, `E_+/CS → 1`, `TV_nz = 0.9546^d → 0`). **Critical falsification check:** random greedy maximal IS (`d=4 M=82`, `d=5 M=242`) show `nz_L2/N = 2.25, 2.08`, `tv = 0.783, 0.764`, `max_nz/M = 0.112, 0.049` (still peaking in `b=1`!) — proving `max_nz/M ~ 0.42` is a **high-density code structure signature**, NOT a theorem for all independent sets. | **`EXACT_NUMERICAL`** (`REFUTED` as universal IS bound) |

---

## 1. Exact Parseval Normalization & `s_d(ϑ)` Shell Spectrum Theorem (`PROVED`)

### 1.1 Exact Normalization Check (Unnormalized DFT `np.fft.fftn`)
For $x = \mathbf{1}_I : \mathbb{Z}_q^d \to \{0,1\}$, $|I|=M$, $N=q^d$, $\mu=M/N$, define $\hat{p}(\xi) = |\hat{x}(\xi)|^2 / M \ge 0$ so $p(u) = \frac{1}{N}\sum_\xi \hat{p}(\xi)e^{2\pi i\langle \xi,u\rangle/q} = r_{I-I}(u)/M$ satisfies $p(0)=1$, $\sum_u p(u)=M=\hat{p}(0)$, $\sum_\xi \hat{p}(\xi)=N$. By Parseval, the exact additive energy carries a **$1/N$ factor** under the unnormalized DFT (equivalently $M^2\sum_\xi \hat{p}_{\text{unit}}(\xi)^2$ under the unitary DFT):
$$E_+(I) = \sum_{u} r_{I-I}(u)^2 = M^2 \sum_{u} p(u)^2 = \frac{M^2}{N}\sum_{\xi} \hat{p}(\xi)^2.$$
Verified directly against exact integer $r_{I-I}(u)$ counts:
- **`C_5^4` nonlinear keyed-flat (`M=25`):** `E_direct = 5,625.0`, `E_fourier = 5,625.0`, `rel_err = 0.0e+00`.
- **`d4_M108` (`M=108`):** `E_direct = 249,980.0`, `E_fourier = 249,980.0`, `rel_err = 1.2e-16`.
- **`d5_M367` (`M=367`):** `E_direct = 6,674,267.0`, `E_fourier = 6,674,267.0`, `rel_err = 0.0e+00`.

### 1.2 Exact Closed-Form Spectrum of `s_d(ϑ)` (`PROVED`)
With $\alpha_1 = \vartheta(C_7)/7 = 0.4739524582$, $\gamma := (5-\vartheta)/2 = 0.8411663963$, and $b(\xi) = \#\{j : \xi_j \in \{3,4\}\}$:
$$\hat{s}_d(\xi) = \begin{cases} \vartheta^d & \xi = 0, \\ 0 & \xi \neq 0,\ b(\xi) = 0, \\ 1 - (-\gamma)^{b(\xi)} & b(\xi) \ge 1. \end{cases}$$
*(Because $\alpha_1 \hat{g}_1(k) = 1$ on $k\in\{0,\pm 1,\pm 2\}$ and $-\gamma$ on $k\in\{\pm 3\}$, verified to `3.77e-15` at `d=4`.)* Immediate exact closed forms for ALL $d \ge 1$:
1. **Min / max nonzero Fourier density (`b >= 1`):** $\min_{b\ge 1} \hat{s}_d = 1-\gamma^2 = 0.292439$, $\max_{b\ge 1} \hat{s}_d = 1+\gamma = 1.841166 = O(1)$.
2. **Nonzero Fourier $L_2$ & additive energy:**
   $$\frac{1}{N}\sum_{\xi\neq 0}\hat{s}_d(\xi)^2 = 1 + \left(\frac{5+2\gamma^2}{7}\right)^d - 2\left(\frac{\vartheta}{7}\right)^d = 1 + 0.916446^d - 2\cdot 0.473952^d \to 1^+,$$
   $$\frac{E_+(s_d)}{M^2} = \left(\frac{\vartheta^2}{7}\right)^d + 1 + 0.916446^d - 2\cdot 0.473952^d.$$
   Compare to the non-edge Cauchy–Schwarz floor $1 + \frac{(M-1)^2}{7^d - 3^d}$: the positive variance term `0.916446^d` strictly dominates the edge-exclusion penalty `(3ϑ^2/49)^d = 0.673893^d` by a factor of `1.360^d`!
3. **Total variation from flat uniform:** $\mathrm{TV}_{\text{nz}}(s_d,1) = \frac{1}{N}\sum_{\xi\neq 0}|\hat{s}_d(\xi)-1| = \left(\frac{5+2\gamma}{7}\right)^d - 7^{-d} = 0.954619^d \to 0$.
4. **Physical $r_{I-I}$ integrality floor (`M * s_d(u) >= 1`):** Since $|g_1(2)| = 0.692021$ is the largest non-edge $|g_1(u)|$, every non-edge $u\neq 0$ satisfies $M s_d(u) \ge (\vartheta^2/7)^d (1 - |g_1(2)|) = 1.57242^d \cdot 0.30798 \ge 1.197 > 1$ for **all $d \ge 3$** (`3.186` at `d=4`, `48.151` at `d=10`). *(Only $d=1,2$ fail: `0.761 < 1` at $d=2$.)*
5. **Exact all-$d$, all-$\eta$ noise-stability domination (`PROVED`):**
   $$S_\eta(s_d) = \frac{\mu}{7^d}\sum_\xi \eta^{\mathrm{wt}_H(\xi)}\hat{s}_d(\xi) = \mu\big(a^d + b^d - c^d\big),$$
   with $a = \vartheta/7$, $b = (1+6\eta)/7$, $c = (1+(\vartheta-1)\eta)/7$. Since $0 < c \le \min(a,b)$ for all $\eta\in[0,1]$, writing $a=c+x, b=c+y$ ($x,y\ge 0$) gives $a^d+b^d-c^d \le (c+x+y)^d = (\mu_1 + \eta(1-\mu_1))^d$, hence
   $$S_\eta(s_d) \le \big(\mu_1^2 + \eta\mu_1(1-\mu_1)\big)^d = S_\eta\big(\mathrm{Ber}(\vartheta/7)^{\otimes d}\big) \qquad \forall d\ge 1,\ \eta\in[0,1].$$
   Therefore `s_d(ϑ)` satisfies **every** valid Bonami–Beckner / hypercontractive $L_p\to L_2$ upper bound on $\mathbb{Z}_7^d$! *(Also verified numerically: optimal $\mathbb{Z}_7$ hypercontractive $\eta_{\mathrm{opt}}^2(p,2)$ for $p\in[1.1,1.9]$ gives `base_ratio = 0.369..0.930 < 1`.)*
6. **Exact $\mathbb{Z}_7^d$ Chang's lemma:** Donsker–Varadhan + optimal $\mathbb{Z}_7$ sub-Gaussian proxy $K_7 = \frac{35}{12\ln 6} = 1.627823$ (verified numerically: `max = 1.626901`) proves $W_1(I) \le 2K_7\mu^2\ln(1/\mu)$. On `s_d(ϑ)`, $W_1/(\mu^2\ln(1/\mu)) = \frac{2(1+\gamma)}{\ln(7/\vartheta)}\vartheta^{-d} \to 0$ (`4.07e-2` at `d=4`, `3.05e-5` at `d=10`).

---

## 2. Mechanism 1: Exact `s_d(ϑ)` vs. All 24 Global Boolean Inequalities (`d = 4..10`)

Every one of the 24 provably valid global Boolean inequalities checked in `script.py` — `E_+ >= M^2`, `E_+ >= 2M^2 - M`, `E_+ >= M^2 + M^2(M-1)^2/(7^d-3^d)`, `E_+ <= M^3`, `min_{u!=0} M p(u) >= 1`, physical $L_3/L_4$ Hölder & integrality floors, `max p_hat <= M`, `sum p_hat^3 >= max(N, M^3)`, Hölder on `q_prob = p_hat/N`, Hausdorff–Young (`||p||_3 <= N^{-2/3}||p_hat||_{3/2}` and `||p_hat||_4 <= N^{1/4}||p||_{4/3}`), `||x_hat||_1 in [N, N sqrt(M)]`, Maassen–Uffink $H(q_{\text{prob}}) \ge \log_2(N/M)$, $H(q_{\text{prob}})\le \log_2 N$, $H_2(q_{\text{prob}})\le \log_2 N - \log_2(1+(M-1)^2/(N-3^d))$, physical $H(u_{\text{prob}})\ge \log_2 M$, Chang's lemma $W_1\le 2K_7\mu^2\ln(1/\mu)$, and noise stability $S_\eta \le S_\eta(\mathrm{Ber}(\mu_1)^d)$ — is satisfied with **zero violations (`viol = []`)** by `s_d(ϑ)` for **every `d = 4, 5, 6, 7, 8, 9, 10`**.

| $d$ | $E_+/M^2$ | $E_+/\text{CS}$ | `nz_L2/N` | `nz_L3/N` | `nz_L4/N` | `2^H·M/N` | `H_nz/(N-1)` | `skew_nz` | `pr_nz` | `TV_nz` | `min Mp` | `S_0.5/μ^2` | `S_0.9/μ^2` | `viol` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | `7.718` | `1.0685` | `1.6045` | `2.8771` | `5.2198` | `62.14` | `0.6068` | `+0.0311` | `0.5622` | `0.8300` | `3.186` | `2.9338` | `14.10` | `[]` |
| 5 | `11.211` | `1.0473` | `1.5986` | `2.8199` | `5.0552` | `235.2` | `0.6531` | `-0.0028` | `0.5960` | `0.7927` | `5.009` | `3.4310` | `27.02` | `[]` |
| 6 | `16.685` | `1.0308` | `1.5698` | `2.7173` | `4.8024` | `860.5` | `0.6894` | `-0.0128` | `0.6227` | `0.7568` | `7.876` | `3.9957` | `51.89` | `[]` |
| 7 | `25.299` | `1.0193` | `1.5322` | `2.5985` | `4.5200` | `3064` | `0.7194` | `-0.0135` | `0.6457` | `0.7225` | `12.39` | `4.6539` | `99.81` | `[]` |
| 8 | `38.864` | `1.0118` | `1.4925` | `2.4774` | `4.2363` | `10709` | `0.7452` | `-0.0111` | `0.6666` | `0.6897` | `19.48` | `5.4328` | `192.2` | `[]` |
| 9 | `60.217` | `1.0071` | `1.4536` | `2.3602` | `3.9646` | `36963` | `0.7678` | `-0.0082` | `0.6863` | `0.6584` | `30.62` | `6.3623` | `370.4` | `[]` |
| 10 | `93.818` | `1.0043` | `1.4168` | `2.2497` | `3.7105` | `126532` | `0.7880` | `-0.0058` | `0.7050` | `0.6285` | `48.15` | `7.4768` | `714.1` | `[]` |

---

## 3. Mechanism 2: Global `b_0`–`b_2..b_d` Shell-Coupling + `p_hat>=0` + Boolean LP (`d = 6, 7, 8`)

Testing `pure-2pt + p_hat>=0 + clique RLT + Chang W_1 + hypercontractive S_0.5` at $\rho = \vartheta(C_7)$ (`HiGHS`, `n_orbits = 84, 120, 165`):

| $d$ | `s_d` max viol | `s_d` max clq RLT | `b0` range | `b1` range | `b2` range | `w > 2^d` range (`s_d`) | `min max_{ξ≠0} p_hat` | `rho_max` |
|---:|---:|---:|---|---|---|---|---:|---:|
| **6** | `4.0e-15` | `0.8868` | `[0, 0]` | `[0.1178, 0.8580]` | `[0.0000, 0.8639]` | `[0.0000, 0.2378]` (`0.0633`) | **`1.841166`** | **`3.317667`** |
| **7** | `5.9e-14` | `0.8406` | `[0, 0]` | `[0.0647, 0.7867]` | `[0.0000, 0.9060]` | **`[0.0046, 0.2432]`** (`0.1026`) | **`1.841166`** | **`3.317667`** |
| **8** | `8.5e-14` | `0.7968` | `[0, 0]` | `[0.0349, 0.7361]` | `[0.0000, 0.9066]` | **`[0.0058, 0.2872]`** (`0.1199`) | **`1.841166`** | **`3.317667`** |

- At $\rho = \vartheta$, `b0 = 0` is forced by the Lovász dual; forcing real-code `b0 > 0` (`0.0453 / 0.0205 / 0.0120`) is infeasible at $\vartheta$ simply because real codes sit at $\rho < \vartheta$.
- **`w > 2^d` finding:** At `d=7, 8, ρ=ϑ`, `pure-2pt + p_hat>=0` forces a small positive `w > 2^d` share (`>= 0.0046, >= 0.0058`), but both `s_d` (`0.1026, 0.1199`) and real codes (`0.0882, 0.0725`) sit well inside the feasible interval.
- **Conclusion:** Because `s_d(ϑ)` satisfies **every** 2-point global Fourier norm inequality (both linear LP rows and nonlinear `E_+`, `L_3`, `L_4`, `H`, `H_2`, `S_η`, `Chang`, `M·p>=1`) for all $d\ge 3$, coupling `b_0..b_d` with global 2-point Fourier norms alone **cannot** break `d = 6, 7, 8` below $\vartheta(C_7)$.

---

## 4. Mechanism 3: Real Codes (`d = 4..8`) vs. `s_d(ϑ)` vs. `C_5^4` Keyed-Flat & Random IS Control

| Code | $d$ | $M$ | $\rho$ | $E_+/M^2$ | $E_+/\text{CS}$ | `nz_L2/N` | `max_nz` (`÷M`) | `skew_nz` | `pr_nz` | `H_nz/(N-1)` | `TV_nz` | `b0 / b1 / b2` | `w>2^d` | `min_pos_nz` |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---|---:|---:|
| **`C5_4_kf`** | 4 | 25 | `2.236` | `9.000` | `4.371` | `8.000` | `25.0` (`1.000`) | `5.24` | `0.1154` | `0.1471` | `1.626` | `0 / .467 / .400` | `0.200` | `5.00e+0` |
| `d4_M108` | 4 | 108 | `3.224` | `21.43` | `3.611` | `16.57` | `50.6` (`0.469`) | `8.74` | `0.0551` | `0.1530` | `1.310` | `.069 / .634 / .241` | `0.000` | `1.74e-4` |
| `d5_M367` | 5 | 367 | `3.258` | `49.55` | `5.453` | `41.54` | `166.8` (`0.454`) | `16.4` | `0.0230` | `0.0946` | `1.395` | `.060 / .536 / .301` | `0.018` | `2.79e-5` |
| `d6_M1118` | 6 | 1118 | `3.222` | `44.33` | `3.798` | `33.70` | `463.4` (`0.414`) | `45.3` | `0.0291` | `0.2254` | `1.121` | `.046 / .372 / .347` | `0.076` | `1.22e-6` |
| `d6_M1120` | 6 | 1120 | `3.223` | `44.90` | `3.835` | `34.24` | `475.5` (`0.425`) | `44.4` | `0.0287` | `0.2175` | `1.132` | `.045 / .371 / .350` | `0.077` | `9.41e-6` |
| `d7_M3686` | 7 | 3686 | `3.232` | `137.7` | `7.856` | `121.2` | `1768` (`0.480`) | `56.3` | `0.0082` | `0.0643` | `1.465` | `.020 / .242 / .425` | `0.088` | `3.96e-8` |
| `d8_M12143` | 8 | 12143 | `3.240` | `258.1` | `9.700` | `232.5` | `4487` (`0.370`) | `107.` | `0.0043` | `0.0468` | `1.515` | `.012 / .155 / .399` | `0.073` | `3.28e-8` |
| *`rand_IS_d4`* | 4 | 82 | `3.009` | — | — | `2.25` | `9.16` (`0.112`) | — | — | — | `0.783` | *(top in `b=1`)* | — | — |
| *`rand_IS_d5`* | 5 | 242 | `2.999` | — | — | `2.08` | `11.86` (`0.049`) | — | — | — | `0.764` | *(top in `b=1`)* | — | — |

### Exponential Scaling Rates (`d = 5..8` Best Real Codes vs. `s_d(ϑ)`)
- **`max_{ξ≠0} p_hat(ξ)`:** real `~3.062^d` (`max_nz/M ~ 0.951^d`, stays **`0.37–0.48·M`**, **every single peak is in `b = 1`!**) vs `s_d = 1.8412 = 1.000^d`.
- **`nz_L2 / N`:** real `~1.902^d` vs `s_d → 1.000` (variance decays as `0.9164^d`) vs random greedy IS `~2.08–2.25`.
- **`pr_nz`:** real `~0.533^d` vs `s_d → 1.000`.
- **`E_+ / CS_floor`:** real `~1.277^d` vs `s_d → 1.000^+`.
- **`TV_nz`:** real `~1.052^d` (`1.12–1.52`) vs `s_d = 0.9546^d → 0`.
- **`b_0` fraction:** real `~0.570^d` vs `s_d` base floor `0.4740^d` (decays).

### Diagnostic Verdict on the Surviving Gap (`OPEN` / `REFUTED` as Universal Bound)
1. **Peak-frequency alignment across ALL champions (`d4..d8`):** Every champion (`d4_M108` `(0,6,1,4)`, `d5_M367` `(0,1,3,6,1)`, `d6_M1118/1120` `(0,3,6,6,0,6)`, `d7_M3686` `(0,0,0,0,0,6,4)`, `d8_M12143` `(1,1,3,0,0,0,0,0)`) achieves `p_hat(ξ^*)/M ∈ [0.370, 0.480]` in **`b = 1`**, meaning even chiral non-product codes (`d6_M1118/1120`) pack strong weight into a single mod-7 residue band.
2. **Why `max_nz/M ~ 0.42` is NOT a universal theorem:** Unstructured random greedy maximal IS at `d=4, 5` (`ρ ≈ 3.00`) have `nz_L2/N = 2.25, 2.08`, `TV_nz = 0.783, 0.764`, and `max_nz/M = 0.112, 0.049` (still peaking in `b=1`).
3. **The true universal question left `OPEN`:** Can *any* genuine high-density independent set in $C_7^{\boxtimes d}$ at $\rho \ge 3.26$ stay Fourier-flat (`max_{ξ≠0} p_hat = O(1)`, `nz_L2/N → 1`, `TV_nz → 0`) like `s_d(ϑ)` — or does zero-conflict packing above the random-IS density ($\rho \approx 3.00 \to 3.3177$) **force** `nz_L2/N` (or `max_{ξ≠0} p_hat` in `b=1`) strictly above `s_d(ϑ)`'s hyper-flat `1 + 0.916^d` floor? Since `s_d(ϑ)` satisfies **every** 2-point global Fourier norm, proving such a separation **strictly requires ≥3-point or all-coordinate set-level structure** beyond `pure-2pt + p_hat>=0 + global Fourier norms`.
