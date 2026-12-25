# Chair T3 Memo — Constructive Equality Counter-Attack & Post-Move 49A `S4` Pivot (`Convocation 12`)

_Date: 2026-12-25 · Anchor: `origin/main` `486daa4d8` (post-Move 49) · Chair: **T3 — Constructive Equality Theorist** · Scope: Read-only audit + memo only; zero other files modified._

> **Bottom Line (5 Sentences):**
> 1. **Raw `W_B0_frac` (`0.275–0.484`) is NOT an asymptotic floor:** the Product-Code Decay Theorem proves raw `W_B0_frac -> 0` exponentially on *every* product code including `I_3^{\otimes n}` (`0.9524^n`) and `I_367^{\otimes k}` (`0.7817^k`), and on the exact-equality-approaching aperiodic family `I_{2k} \times \{0,2\}^{\lfloor\sqrt{n}\rfloor} \subset C_5^n` (`0.8^{n/2}`), so Route II's stated hypothesis fails outright unless replaced by the scale-invariant energy $\mathcal{E}_{B_0}(I_n) = \frac{1-\mu_F}{\mu_F} W_{B_0\text{-frac}}(I_n) \asymp \eta_n = \vartheta_7^n/|I_n|-1$.
> 2. **Move 49B's `s_c = 1.000000` on `I_3686` (`d=7`) and `I_12143` (`d=8`) is an exact finite-$n$ single-neighbor defect artifact, NOT a $C_7$-vs-$C_5$ capacity obstruction:** decoding `m49b_out.json` identifies an exact `s^3` deg-1 outside vertex in `I_3686` (crossing below `s^4+s^5` at `s=0.618`) and a deg-1 outside vertex at Hamming distance `a in {1,2}` in `I_12143`, while `C_5^{2k} \times \{0,2\}^{m_n}` exhibits `s_c = 1.000000` for *all* $n$ despite $\alpha_n^{1/n} \to \vartheta(C_5)$.
> 3. **Route I's surviving `C_1 >= 0` is consistent with $\Theta(C_7) = \vartheta(C_7)$:** any near-code family with $\varepsilon_n = \ln\vartheta_7 - \frac{1}{n}\ln|I_n| \to 0$ collapses $\Lambda_n(s)$ across a shrinking boundary layer $s_*(n) - u_1 \approx 4 u_1 \varepsilon_n \approx 2.22\varepsilon_n$ (matching `I_367`: predicted `0.595` vs observed drop between `0.58` and `0.60`; note `m49b` `C_7^4` actually got trapped on `I_10^{\otimes 2}`, `supp=100` at `s=1`), driving $\Delta_n(s) \to 0$ uniformly on every compact $[s_1, s_2] \subset (u_1, 1]$.
> 4. **Move 49A's `loc_sadd_cond` decline (`0.2763 -> 0.2452`) is suggestive (`-0.024` to `-0.026` vs flat global `0.269–0.279`) but confounded** by missing `d=7,8` random-MIS nulls and single-witness `coll_max` spikes (`0.516, 0.793`, vs `0.102–0.119` on `d=5,6`).
> 5. **`S4` should pivot from fixed-$H$-fibered `Q_H^+` coset-lifting to layer-twisted non-$H$-fibered row-dependent substitution JSR (`S4-PIVOT-1`)** rotating across all `8` `Q_26` lines (plus nonlinear fibered quotients), and **Move 50** should run a single zero-matmul `wick` falsifier measuring transition-width scaling $\kappa_n = (s_{1/2}(n)-u_1)/\varepsilon_n$ on `C_7^{1..8}` (seeding `I_108`!), `E_B0/eta`, and `d=7,8` `loc_sadd_cond` nulls.

---

## 1. Mandatory Prior-Art Query Receipts (`AGENTS.md` Rule 2)

| Tool & Exact Query | Result Summary & Key Prior Hits |
| :--- | :--- |
| `atlas_query.py --open-seams` | `6` open seams (`S1–S6`); `S1` notes `T4-KILL-1` + surviving `s>u_1` (`C_1/SP`); `S4` notes `Q_H` one-way + `d=700` row-dependent substitution. |
| `atlas_query.py --search "non-periodic multi-scale Danskin R30-1 boundary single neighbor"` | `0` buckets, `0` seams. |
| `atlas_query.py --search "keyed flat C5 chiral equality counterexample W_B0_frac"` | `0` buckets, `0` seams. |
| `atlas_query.py --search "Q_H Q_H^+ quotient H-fibered Cayley abelian non-linear S4"` | `0` buckets, `0` seams. |
| `atlas_query.py --search "C_1 Lambda_n Delta_n s_c code KKT detachment"` | `0` buckets, `0` seams. |
| `atlas_query.py --search "row-dependent substitution periodic quotient"` | `0` buckets, `1` seam (`S4`). |
| `atlas_query.py --search "M41-A Q_H^+ quotient co-homomorphism"` | `0` buckets, `0` seams. |
| `archive_search.py "s_c kkt detachment W_B0_frac"` | `8` hits: `M49` README, Conv 12 brief, `PLAN.md`, Stage 33 `BEAT1_T33_C` (`s_c` detachment on `G_27`). |
| `archive_search.py "KF_chiral I_3^{ch} multi-scale non-periodic equality"` | `8` hits: Stage 37 §5, Stage 41 `WP 2.3`, Stage 28 `A-1`, Stage 25 handoff (`NonPerronBarrier.lean`), Conv 2 A1, Stage 38 `D3`, Stage 27 Round 2. |
| `archive_search.py "Danskin R30-1 Delta_n Lambda_n C_1"` | `8` hits: Conv 12 brief, Conv 2 A2/T2, `M49` README, Stage 33 audit, Stage 30 `R30-1` blueprint & `BEAT2`. |
| `archive_search.py "loc_sadd_cond Q_H^+ non-H-fibered S4 pivot"` | `8` hits: `M49` README, Conv 11 T4/A1/A2, Conv 1 `A2`, `PLAN.md`. |
| `archive_search.py "B_0 complement Fourier void hard-core equality"` | `8` hits: Stage 10 `M2` (`b_0`/`b_1` boundary fragility), `operation_c7_crash`, Stage 28 `C5.3`, `upper_attack_v6` `G77`, `socratic_step19`. |
| `archive_search.py "row-dependent substitution d=700 C23 non-periodic"` | `8` hits: Conv 1 `A2`, Conv 9 `T3`/`A2`, Conv 10 `T3`, Conv 8 `A2`, `founding_lab/checks/external_record/README.md` (`d=700` `3.258840854198368...`). |
| `archive_search.py "H_9 H_12 Cayley circulant non-H-fibered"` | `8` hits: Conv 9 `T4`/`A2`/`A1`, Conv 8 `A2`, Conv 10/11 briefs. |
| `archive_search.py "Q_H5 non-abelian equitable partition quotient C_7"` | `8` hits: `HISTORICAL_BASELINE_V2` cat I, ten-square quotient attempt, `W5_C1.md` (non-equitable weight partition). |
| `archive_search.py "Gamma_Tbar multi-template C_7^4 C_7^5 non-periodic"` | `8` hits: `M36` (`36A`: `204` on `C_7^5`, `498` on `C_7^6`; `36B`: `alpha(C_7^2; Q_Hbar) >= 41`, lift `287`), Conv 8 `T3`/`A2`, Stage 28 `ATTACK3`, Stage 26 `CYCLE1`, Stage 37 `P2_3`. |

**Closed buckets checked (`docs/OBSTRUCTION_MATRIX.json`):** Buckets `12` ($U^2$), `18` (Bohr dichotomy), `19` ($2^d$-cube holes), `20` ($l_\infty$/deg-2), `22` (3-pt $S_3$/$B_0$-leakage), `34` (hard-core cluster/Pirogov-Sinai/Kikuchi-Bethe), `45` ($u_1$-face $R_2/R_J/$Gibbs-CE/SDPI), `48` ($H_3\to F_2(Q_H)$), `50` (box-positivity duplicate), `51` (`IDel`).

**Broken assumption (one sentence per claim):**
- **Against Route II (`W_B0_frac`):** Breaks the hidden assumption that raw `W_B0_frac` (`0.275–0.484` at $d=2..6$) measures scale-invariant $B_0$-leakage instead of decaying exponentially with $\mu_F$ (unlike `Bucket 22`'s macroscopic $B_0$-leakage kill).
- **Against `s_c = 1.0`:** Breaks the hidden assumption that `s_c = 1.000000` diagnoses a $C_7$ asymptotic obstruction rather than a single deg-1 outside vertex (`Bucket 19`/Stage 10 `b_1` boundary fragility).
- **Against `S4` $H$-fibered quotients:** Breaks `Move 49A`'s fixed-subgroup $H = \langle(1,b,c)\rangle$ linear abelian foliation assumption by rotating across all `8` `Q_26` lines via nonlinear keyed fiber switching (escaping `Bucket 48` and `NonPerronBarrier`).

---

## 2. Exact Diagnosis of `W_B0_frac` & How an Equality Family Escapes Routes I & II

### 2.1 Exact Fourier Identity for `W_B0_frac` (Kills Raw `W_B0_frac` as an All-$n$ Floor)

For any independent set $I \subset C_q^{\boxtimes n}$ ($q \in \{5, 7\}$), let $F(y) = \sum_{e \in \{0,1\}^n} 1_I(y - e) \in \{0, 1\}$, $W(y) = 1 - F(y)$, $\mu_F = (2/q)^n |I|$, and $\mathrm{Var}(W) = \mu_F (1 - \mu_F)$. Because $\widehat{W}(\xi) = -\widehat{F}(\xi) = -\widehat{1_I}(\xi)\prod_{j=1}^n(1+\omega^{-\xi_j})$ for $\xi \ne 0$, with $|1+\omega^{-\xi_j}|^2 = 4\cos^2(\pi\xi_j/q)$, and $p_I = 1_I/|I|$ satisfies $\sum_{\xi\in B_0\setminus\{0\}} \prod_{j=1}^n \frac{\lambda(\xi_j)}{\lambda_0} |\widehat{p_I}(\xi)/\widehat{p_I}(0)|^2 = \eta_n := \frac{\vartheta_q^n}{|I|} - 1$:

$$\mathcal{E}_{B_0}(I) := \frac{1-\mu_F}{\mu_F}\,W_{B_0\text{-frac}}(I) = \sum_{\xi \in B_0\setminus\{0\}}\left(\prod_{j=1}^n \cos^2\frac{\pi\xi_j}{q}\right)\left|\frac{\widehat{p_I}(\xi)}{\widehat{p_I}(0)}\right|^2.$$

Per-coordinate ratio $r_k := \cos^2(\pi k/q) / (\lambda_k/\lambda_0)$:
- **$C_7$** ($u_1 = 0.554958$, $2\vartheta_7/7 = 0.947905$): $r_0 = 1.000000$, $r_1 = 1.012229$ ($0.959497$), $r_2 = 1.089224$ (**$1.032481 > 1$**), $r_3 = \infty$ ($\lambda_3 = 0$).
- **$C_5$** ($u_1 = 0.618034$, $2\vartheta_5/5 = 0.894427$): $r_0 = 1.000000$, $r_1 = 1.059017$ ($0.947214$), $r_2 = \infty$ ($\lambda_2 = 0$).

Verified on Move 49B's exact `C_7` codes (`m49b_out.json`):

| Code | $\mu_F$ | Raw `W_B0_frac` | $\mathcal{E}_{B_0}(I)$ | $\eta_n = \vartheta_7^n/|I|-1$ | $\mathcal{E}_{B_0}/\eta_n$ | Max $r_2^n$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `C7^2_I10` | `0.81633` | `0.48382` | `0.10886` | `0.10069` | **`1.0811`** | `1.1864` |
| `C7^3_I33` | `0.76968` | `0.40025` | `0.11977` | `0.10658` | **`1.1237`** | `1.2923` |
| `C7^5_I367` | `0.69876` | `0.27516` | `0.11863` | `0.09521` | **`1.2459`** | `1.5332` |
| `C7^6_I1120` | `0.60927` | `0.36337` | `0.23303` | `0.19064` | **`1.2224`** | `1.6699` |

**Theorem T3-1 (Product-Code `W_B0_frac` Decay).** For *any* nonempty independent set $I_m \subset C_7^{\boxtimes m}$ with $a_m := W_{B_0\text{-frac}}(I_m) < 1$ and $\mu_{F_m} = (2/7)^m|I_m| < 1$, the tensor power $I_m^{\otimes k} \subset C_7^{\boxtimes mk}$ has $F = F_m^{\otimes k}$ and $B_0(mk) = B_0(m)^k$, hence
$$W_{B_0\text{-frac}}(I_m^{\otimes k}) = \frac{\rho_m^k - \mu_{F_m}^k}{1 - \mu_{F_m}^k} \xrightarrow{k\to\infty} 0 \quad\text{exponentially}, \qquad \rho_m := \mu_{F_m} + a_m(1-\mu_{F_m}) < 1.$$
Concrete decay (even when the code rate is strictly below $\Theta(C_7)$!):
- `I_3^{\otimes n}` (rate **`3.0000`**): $\rho_1 = 0.95238$ (`n=20: 0.3470`, `n=50: 0.0868 -> 0`).
- `I_10^{\otimes k}`: $\rho_2 = 0.90519$ (`d=20: 0.2739 -> 0`).
- `I_33^{\otimes k}`: $\rho_3 = 0.86187$ (`d=30: 0.1652 -> 0`).
- `I_367^{\otimes k}`: $\rho_5 = 0.78165$ (`d=50: 0.0590 -> 0`).
- `I_1120^{\otimes k}`: $\rho_6 = 0.75125$ (`d=60: 0.0506 -> 0`).

**Why `0.275–0.484` appeared in Move 49B:** on `C_5` exact controls, $\eta_n = 0 \implies \mathcal{E}_{B_0} = 0 \implies W_{B_0\text{-frac}} = 0$ (and on `P_4/P_5` $u_1$-face minimizers, $\hat{p}|_{B_0\setminus\{0\}} = 0$ identically, giving `1e-13..1e-11`). On `C_7^{2..6}`, `W_B0_frac` simply equals $\frac{\mu_F}{1-\mu_F} \cdot \eta_n \cdot (\mathcal{E}_{B_0}/\eta_n)$ at small $n$ where $\mu_F \in [0.61, 0.82]$! As $n \to \infty$, $\mu_F \le (2\vartheta_7/7)^n = 0.9479^n \to 0$. Even when $\eta_n = e^{n\varepsilon_n}-1 \to +\infty$, `W_B0_frac -> 0` exponentially whenever the fraction $\alpha$ of coordinates with $|\xi_j|=2$ in the $B_0$-energy satisfies
$$\alpha < \alpha^* = \frac{\ln(7/(2\vartheta_7))}{\ln r_2} = \mathbf{0.625996}.$$
(Observe `I_367` has $\mathcal{E}_{B_0}/\eta_5 = 1.2459 \approx 1.0892^{2.57}$, i.e., mean $\alpha \approx 0.51 < \alpha^*$ — and `I_1120` has `1.2224 \approx 1.0892^{2.35}`, mean $\alpha \approx 0.39 < \alpha^*$!)

### 2.2 Unconditional Proof-of-Concept Defeating Routes I, II, AND `s_c < 1` Simultaneously

Take $I_{2k} \subset C_5^{\boxtimes 2k}$ to be any aperiodic (`p=1`) exact code built from `KF_chiral` and `I_3^{ch}(f)`, and set
$$I_n := I_{2k} \times \{0, 2\}^{m_n} \subset C_5^{\boxtimes n}, \qquad n = 2k + m_n, \quad m_n = \lfloor\sqrt{n}\rfloor.$$
Every single property holds unconditionally (exact verification checked for $(k,m)=(1,1),(2,1),(2,2),(10,4),(50,10)$):
1. **Strictly aperiodic & strictly sub-$\vartheta^n$ at every finite $n$** (mimicking `C_7`'s `NonPerronBarrier`): `periods = 1`, $|I_n|/\vartheta(C_5)^n = (2/\sqrt{5})^{m_n} \to 0$, so $n\varepsilon_n = m_n\ln(\sqrt{5}/2) \to +\infty$ and $\eta_n \to +\infty$ (yet $\varepsilon_n = O(n^{-1/2}) \to 0$, so $\lim_n |I_n|^{1/n} = \sqrt{5} = \vartheta(C_5)$).
2. **Defeats `s_c < 1`:** $I_n$ is maximal, and $x = (v, 3, 2, \dots, 2)$ ($v \in I_{2k}$) has unique neighbor $(v, 2, 2, \dots, 2)$ at Hamming distance $a = 1$, forcing $(W_s u_{I_n})(x) = s/|I_n| < 1/|I_n|$ for all $s < 1$, hence **`s_c(I_n) = 1.000000` for ALL $n$**.
3. **Defeats raw `W_B0_frac` floor:** $F = F_{I_{2k}} \cdot F_{\{0,2\}}^{\otimes m_n}$ gives exact closed form
   $$W_{B_0\text{-frac}}(I_n) = \frac{0.8^k \cdot 0.9^{m_n} - 0.8^{k+m_n}}{1 - 0.8^{k+m_n}} \le 0.8^k \cdot 0.9^{m_n} \xrightarrow{n\to\infty} 0 \quad\text{exponentially},$$
   even while $\mathcal{E}_{B_0}(I_n) = 1.125^{m_n} - 1 \to +\infty$ (`C_5^5`: `W_B0_frac=0.1311`, `C_5^24`: `0.0277`, `C_5^110`: `3.44e-6`).
4. **Defeats Route I ($\Lambda_n(s) \to 0$ and $\Delta_n(s) \to 0$ on $(u_1, 1]$):** By R30-1, $\int_{u_1}^1 \Lambda_n(s)\frac{ds}{s} = \ln\vartheta_5 - \frac{1}{n}\ln\alpha_n \le \varepsilon_n = O(n^{-1/2}) \to 0$. Since $\Lambda_n \ge 0$, $\Lambda_n \to 0$ in measure (and pointwise on all of $(u_1, 1]$ whenever `C_1 >= 0`, making $\Lambda_n(s)/s$ nonincreasing!), so $\Delta_n(s) \le F_s(\Lambda_n(s)) \to 0$ uniformly on every compact $[s_1, s_2] \subset (u_1, 1]$!

### 2.3 Concrete Non-Periodic / Multi-Scale $C_7$ Equality Blueprint (Evading `NonPerronBarrier`)

Because $\vartheta(C_7)$ has minimal polynomial $x^3 + 7x^2 - 49x + 49 = 0$ with Galois conjugates **`[3.317667, 1.274127, -11.591794]`** (and `Q_H`'s $\vartheta(Q_H) = \vartheta_7^3/7$ has conjugates **`[5.216755, 0.295488, -222.512243]`**; reciprocals `1/vt_7` have `[0.301417, 0.784851, -0.086268]`), `NonPerronBarrier` kills every finite-state transfer matrix, periodic lattice, and finite-power equality $\alpha(C_7^d) = \vartheta_7^d$.

A genuine $C_7$ equality family $I_n \subset C_7^{\boxtimes n}$ must therefore be **non-Perron / multi-scale** with $\varepsilon_n = \ln\vartheta_7 - \frac{1}{n}\ln|I_n| \to 0$ and $n\varepsilon_n \to +\infty$:
1. **Growing-block row-dependent nonlinear substitution tower:** Generalize the `d=700` `C23` row-dependent substitution (`3.258840854198368...`, `+9.95e-8` above fixed-block `C23`) to a **growing block-length schedule** $d_1 < d_2 < \dots < d_t$ with nonlinear `KF_chiral`/`I_3^{ch}(f)`-style keying maps $f_t: \mathbb{Z}_7^{d_t} \to \mathrm{Aut}(C_7^{d_{t+1}})$ and layer-dependent `GL(2,7)` basis twists across $(7) = (1 + 2u_1)^3$ in $\mathbb{Z}[2\cos(2\pi/7)]$ (matching the continuous-torus representation $\lim_n M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n)^{1/n}$).
2. **Shrinking Boundary-Layer Mechanism (Why Route I Still Fails Even With `C_1 >= 0` & `s_c = 1.0`):** Evaluating the Rayleigh quotient at $p_{I_n}$ gives $m_n(s) \le 1/|I_n| = \vartheta_7^{-n} e^{n\varepsilon_n}$ for all $s \in [u_1, 1]$. Thus the optimal $p_s^*$ only maintains a non-code boundary cloud inside a transition layer where $\Lambda_n(s) \approx 0.25$ until $0.25 \cdot (s_*(n) - u_1)/u_1 \approx \varepsilon_n$, i.e.,
   $$s_*(n) - u_1 \approx 4 u_1 \varepsilon_n \approx 2.22\,\varepsilon_n,$$
   after which $\Lambda_n(s)$ collapses to $o(1)$ on $(s_*(n), 1]$ even with $s_c(I_n) = 1.0$ and `C_1 >= 0`!
   - **Checked directly on Move 49B:**
     - `C7^5` (`I_367`, $\varepsilon_5 = 0.01819$): predicted $s_*(5) = 0.5550 + 0.0404 = \mathbf{0.5953}$ — observed `L(s)` drops **`4.64×`** from `0.2550` (`0.56`) / `0.1759` (`0.58`) to `0.0549` (`0.60`), `0.0119` (`0.70`), `0.0021` (`0.85`), with `supp(0.60) = 647` (`1.76× |I_367|`).
     - `C7^6` (`I_1120`, larger $\varepsilon_6 = 0.02908$): predicted $s_*(6) = 0.5550 + 0.0646 = \mathbf{0.6196}$ — observed `L(0.60) = 0.0968` (`1.76×` larger than `d=5`, tracking the `1.60×` larger gap!).
     - **Important `m49b` data catch:** `C7^4` in `m49b_out.json` did NOT seed `I_108` and fell into the **`I_10 x I_10` product saddle**: `m4 / m2^2 = 1.00000000`, `supp4 = 400 = 20^2` (and `100` at `s=1.0`), `C1_4 / C1_2 = 2.000000` across `s = 0.56..0.85` (only dipping to `0.999486` at `s=0.65`), explaining why Danskin gave `3.1758` instead of `108^{1/4} = 3.2237`.

---

## 3. Exact Diagnosis of Move 49B's `s_c = 1.000000` Detachment (`I_3686` & `I_12143`)

**Lemma T3-2 (Single-Neighbor Boundary Equivalence).** For any maximal independent set $I \subset G^{\boxtimes n}$ and $W_s = I + s A(G)$, let $c_a(x) := |\{v \in I : d_H(x, v) = a\}|$ ($a \ge 1$). Then $(W_s^{\otimes n} u_I)(x) = \frac{1}{|I|}\sum_{a=1}^n c_a(x) s^a$ for $x \notin I$, so:
1. $s_c(I) \le 1$ (maximality gives $\sum_a c_a(x) \ge 1$).
2. **$s_c(I) = 1$ if and only if** there exists $x \notin I$ with $\deg_I(x) = \sum_a c_a(x) = 1$ (since $s^a < 1$ for all $s < 1$, whereas $\deg_I(x) \ge 2$ implies $s_c(I) \le 2^{-1/\max a} < 1$).

**Exact Polynomial Decode of Move 49B (`m49b_out.json`):**

| Code | `s = 0.56` `min_Wu*|I|` | `s = 0.58` | `s = 0.60` | `s = 0.75` | `s = 1.00` | Exact Minimum-Degree Witness |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`I_3686` (`d=7`)** | `0.1534181376 = s^4+s^5` | `0.1788006368 = s^4+s^5` | `0.2073600000 = s^4+s^5` | **`0.4218750000 = s^3`** | **`1.000000`** | **Deg-1 vertex at $a=3$** (beats `s^4+s^5` for $s > 0.618034$) |
| **`I_12143` (`d=8`)** | `0.1409873347 = 2s^5+s^6` | `0.1693400461 = 2s^5+s^6` | `0.2021760000 = 2s^5+s^6` | `0.5537109375 = s^4+s^5` | **`1.000000`** | **Deg-1 vertex at $a \in \{1, 2\}$** (since $0.75^2 = 0.5625 > 0.5537 > 0.4219 = 0.75^3$) |

**Comparison to Exact `C_5` Controls (Verified Directly):**
Because any code achieving $|I| = \vartheta(G)^n$ lies in $\ker(A_n) = \ker(W_{u_1}^{\otimes n} - \vartheta^{-n} J^{\otimes n})$, it obeys **exact equality** $\sum_{a=1}^n c_a(x) u_1^a = 1$ for *every* $x \notin I$ (forcing $\deg_I(x) \ge 2$ since $u_1 < 1$, hence $s_c(I) = u_1$):
- **`C5^2` (`I_5`):** `uncov=0`, `min_deg=2`, `deg1=0`, unique poly `s + s^2` (`u_1 + u_1^2 = 1`).
- **`C5^4` (`KF_chiral`, `p=1`):** `uncov=0`, `min_deg=2`, `deg1=0`, `4` distinct polys; `u_1`-min `s^2 + 2s^3 + s^4 = u_1^2(1+u_1)^2 = 1`.
- **`C5^6` (`I_3(f)` `p=5` & `I_3^{ch}(f)` `p=1`):** `uncov=0`, `min_deg=2`, `deg1=0`, `19` distinct polys; `u_1`-min `s^2 + 2s^3 + s^5 + s^6 = 1`.
- **`C7^1` (`I_3`):** `min_deg=1`, `2` deg-1 vertices at $a=1 \implies s_c = 1.000000$.

**Deeper Structural Note (`u_1` Golden-Ratio Deficit):** For $C_5$, $u_1 + u_1^2 = 1$ exactly, so a deg-2 outside vertex at Hamming distances `(1, 2)` is admissible in $\ker(A_n)$. For $C_7$, $u_1^3 - 2u_1^2 - u_1 + 1 = 0$, giving $2u_1 = 1.1099 > 1$ and $u_1 + u_1^2 = 0.8629 < 1$ (strict deficit `0.1371`), so **no deg-2 outside vertex can satisfy exact equilibrium in $\ker(A_n)$ for $C_7$** (minimum outside degree would have to be $\ge 3$!). **However**, that does NOT explain `s_c = 1.000000` on `I_3686`/`I_12143` (which have deg-1 defects, matching `C_5^{2k}\times\{0,2\}^{m_n}` where $\alpha^{1/n} \to \vartheta_5$ yet `s_c = 1.0` for all $n$). Therefore `s_c = 1.0` is purely a finite-$n$ single-neighbor defect artifact.

---

## 4. Move 49A Audit (`loc_sadd_cond`) & Non-$H$-Fibered `S4` Pivot

### 4.1 Is `loc_sadd_cond: 0.2763 -> 0.2452` Meaningful or Finite-$d$ Noise?

| Witness | $M$ | Triples | `loc_sadd_cond` | `global_sadd_cond` | `loc - glob` | `triple_max` | `ent_norm_min` | `coll_max` | `M`-scale SE |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C7^3_I33` | 33 | 1 | `0.27626` | `0.27626` | `+0.00000` | `0.27626` | — | — | `0.07784` |
| `C7^5_I367` | 367 | 10 | `0.26770` | `0.27125` | `-0.00355` | `0.30901` | — | `0.1020` | `0.02311` |
| `C7^6_I1120` | 1,120 | 20 | `0.26842` | `0.27213` | `-0.00371` | `0.31338` | `0.9837` | `0.1191` | `0.01324` |
| `C7^7_I3686` | 3,686 | 35 | **`0.25302`** | `0.27910` | **`-0.02608`** | `0.30767` | **`0.9072`** | **`0.5157`** | `0.00716` |
| `C7^8_I12143` | 12,143 | 56 | **`0.24515`** | `0.26935` | **`-0.02420`** | `0.30814` | **`0.8666`** | **`0.7932`** | `0.00390` |
| `null_C7^{3,5,6}` | 27–695 | 1–20 | `0.2621–0.2650` | — | — | — | — | — | — |

*(Uniform `S_add/(S_add + S_{Q_H^+ non}) = 6/22 = 0.27273`. Naive pair-count SE at `d=7,8` is `0.00024 / 0.00009` and `M*tr`-scale SE is `0.00121 / 0.00052`, but pairs share vertices across triples, so `M`-scale SE `0.00716 / 0.00390` is the honest lower bound on variance.)*

**Verdict:** **Tentative real local anti-`S_add` signal (`~2.4–2.6%` below flat global `0.2727` and `~1.7–2.0%` below `d=6` null `0.2650`), NOT yet established as asymptotic** because: (i) **`d=7,8` random-MIS nulls were not run**; (ii) `I_3686` and `I_12143` are single structured seeds showing **`coll_max` spikes of `0.516 / 0.793`** (5–7× higher than `d=5,6`) and `ent_norm_min` drops to `0.907 / 0.867` — characteristic of low-$d$ product/substitution structure embedded in specific coordinate triples, not homogeneous convergence.

### 4.2 Highest-Leverage Non-$H$-Fibered `S4` Pivot

`Q_H` / `Q_H^+` stalled because fixing a linear cyclic subgroup $H = \langle(1,b,c)\rangle \subset \mathbb{Z}_7^3$ enforces abelian translational invariance along one 3D line (`ent_norm in [0.99415, 0.99608]` across **all `8`** `Q_26` lines on `I_1120` shows no single line owns `I_1120`!), while `Q_H^+` collapses (`(Q_H^+)^2 in [17, 20] < 21`, `Q_H^+ \times C_7^2 = 43 < 48`).

- **Primary Pivot (`S4-PIVOT-1` — Layer-Twisted Non-$H$-Fibered Substitution JSR):** Build row-dependent multi-template overlap transition matrices $M_\sigma$ (zero-matmul `uint8` bitmask/popcount, sizes `<= 64`) indexed by **nonlinear** keying maps $\sigma = f(x_{\text{prev}})$ that **rotate across all `8` `Q_26` lines $H_i$ between layers** (or across `M36B` `C_7^2 \times Q_H = 48` / `M49A` `Q_H^3` fragments with non-constant line choices). Directly lifts `KF_chiral` / `I_3^{ch}(f)`'s `p=1` nonlinear twist mechanism and generalizes the `d=700` `C23` row-dependent substitution beyond a fixed block size $d_0$ (no single subgroup $H$ invariant; Gripenberg/invariant-polytope JSR lower bound).
- **Secondary Pivot (`S4-PIVOT-2` — Nonlinear Foliation / `S_add`-Avoiding Local Quotient):** Replace cosets of linear $H$ with a **nonlinear** independent-set foliation of $\mathbb{Z}_7^3$ (or $\mathbb{Z}_7^4$), e.g., $g(a,b)$-shifted fibers $\{(t, a+2t, b+3t) + \delta(a,b)\}$ with chiral `p=1` shifts, explicitly penalizing `S_add` locally (if `d=7,8` nulls confirm `loc_sadd_cond <= 0.253` as genuine!). *(Also note `49A`'s `Q_H^3` ran only a single-seed `15 s` ILS stalling at `84 = 21*4` — far from `21^{3/2} = 96.23` and `C23` parity `4.9441^3 = 120.86`, so non-product 3-way twisted `Q_H^3` seeds are not exhaustively refuted.)*

---

## 5. Explicit Answers to Q1, Q2, and Q3

### Q1 — Adversarial T3 Audit of All-$n$ Contradiction Routes (I, II, III)

| Route | Survives `KF_chiral` & `I_3^{ch}(f)` (`p=1`)? | Closed Buckets Escaped & Broken Assumption | T3 Verdict (What Actually Forces $\Theta < \vartheta$?) |
| :--- | :--- | :--- | :--- |
| **Route I (`s > u_1`: `C_1 >= 0` + $\Delta_n(s_0) \ge c$ or interval floor)** | **YES** ($\Delta_{2k}(s) = 0$ on `C_5^{2k}`, `C_1 = 0`, `m(u_1^+) = 5^{-n/2}$). | Escapes `T4-KILL-1` (`s=u_1` random-set collapse), `Bucket 9` (continuous saddle), `Bucket 45` (`u_1`-face `SDPI`). | **`C_1 >= 0` is optional and consistent with $\Theta = \vartheta$.** Defeated by shrinking transition layer $s_*(n) - u_1 \approx 2.22\varepsilon_n$ (`C_5^{2k}\times\{0,2\}^{\sqrt{n}}`). **Only** an analytic uniform-in-$n$ lower bound on **transition width $s_{1/2}(n) - u_1 \ge \delta > 0$** (or $\Delta_n(s_0) \ge c > 0$ at fixed $s_0 \in (u_1, 0.58]$) defeats T3. |
| **Route II (Binary + `W_B0_frac -> 0` + `Y_1 ±3`)** | On `KF_chiral`/`I_3^{ch}`: `W_B0_frac = 0` AND all synchronous 3-color PVM trace rules hold (`alpha_q(C_5^2)=5`). | Would escape `Bucket 12` (`U^2`), `49B` (`CLOSE_T1_2_WY_U3`), `Bucket 22` (macroscopic $B_0$) via `47C` `B_0×comp` coupling. | **REFUTED in raw-`W_B0_frac` form** (Thm T3-1: `W_B0_frac -> 0` exponentially on `I_3^{\otimes n}`, `I_367^{\otimes k}`, and `C_5^{2k}\times\{0,2\}^{\sqrt{n}}$). Must replace `W_B0_frac` by **$\mathcal{E}_{B_0}(I_n) = \frac{1-\mu_F}{\mu_F}W_{B_0\text{-frac}}$** AND prove a strictly $C_7$-specific incompatibility with `Y_1 ±3` escaping `Thm S29-A1.5` (supermultiplicativity at fixed $k$) and `Bucket 50`. |
| **Route III (`T3-R3`: Shifted-$s_0$ Binary Reverse-HC / Non-Perron Integrality Coupling)** | **YES** iff the lemma requires either $\alpha_n < \vartheta^n$ (fails on `C_5^{2k}`) or $u_1 + u_1^2 < 1$ (exact `1` on `C_5`, `0.8629` on `C_7`!). | Escapes `Bucket 11/30` (slice rank), `Bucket 34` (cluster/Pirogov-Sinai/Kikuchi-Bethe), `Bucket 45` (`u_1`-face `SDPI`), `Bucket 51` (`IDel`) by working at $s_0 > u_1$ where $W_{s_0} \succ 0$ on **binary hard-core supports** $p_I \in \{0, 1/|I|\}$. | **Sharpest genuine open target:** prove that on any binary $I_n \subset C_7^{\boxtimes n}$ with $\varepsilon_n = o(1)$, $C_7$'s `u_1 + u_1^2 < 1` (minimum equilibrium outside deg $\ge 3$) + $W_{s_0} \succ 0$ reverse-HC/Brascamp-Lieb forces a **non-vanishing** cloud entropy $\Delta_n(s_0) \ge c > 0$ at some fixed $s_0 \in (u_1, 0.58]$ — i.e., **proves Route I's missing width bound** without assuming `C_1 >= 0`. *(Note: pure Galois non-Perronity alone cannot refute a non-periodic limit!)* |

### Q2 — 5-Graph Calibration Table & Move 50 Zero-Matmul Falsifier

| Graph | $\vartheta$ / $\alpha$ | `s_c` (`u_I`) | `min_deg_out` | Raw `W_B0_frac` | $\mathcal{E}_{B_0}$ / $\eta_n$ | $\Delta_n(s)$ on $(u_1, 1)$ | `loc_sadd_cond` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`1. C_5` (`C_5^2`, `I_5`)** | $\sqrt{5}$ / `5` | `u_1 = 0.6180` | `2` (`s+s^2`) | `1.39e-32` | `0 / 0` | `0` identically | `0.000` (N/A) |
| **`2. KF_chiral` (`C_5^4`, `p=1`)** | `25` / `25` | `u_1 = 0.6180` | `2` (`s^2+2s^3+s^4`) | `1.66e-32` | `0 / 0` | `0` identically | `0.000` (N/A) |
| **`3. I_3^{ch}(f)` (`p=1`) / `I_3(f)` (`p=5`)** | `125` / `125` | `u_1 = 0.6180` | `2` (`s^2+2s^3+s^5+s^6`) | `1.84e-32` / `2.05e-32` | `0 / 0` | `0` identically | `0.000` (no `S_add`) |
| **`4. W32.3` / `Cbar_7`** | `2.1099` / `2` (`W32: [2.1099, 2.2361]`) | `1.0000` (`deg=1` at $x=2$ for `{0,1}`) | `1` | `> 0` | `O(1)` (`vt` uses 2-param `(s_2,s_3)`, uniform `W_s` gives `2.5178`) | `> 0` (gap `0.0535`) | N/A |
| **`5. Haemers G_27`** | `9` / `6` ($\Theta \le 7 < 9$) | `0.500–0.750` (note `49B`: `min C_1=0`) | `>= 1` | N/A (non-cyclic) | N/A | `> 0` (Danskin `5.9179` vs `6`) | N/A |
| *Defect Ctrl: `C_5^{2k}\times\{0,2\}`* | $\sqrt{5}^n$ / $2\cdot 5^k$ | **`1.0000`** ($a=1$) | **`1`** | **`0.222 -> 0.131 -> 0` ($0.8^k$)** | **`1.059` (`0.125/0.118`)** | $\to 0$ ($s_{1/2}-u_1 = O(\varepsilon_n)$) | N/A |

**Move 50 Executable Falsifier (`M50-T3-TRANSITION-WIDTH`, `wick` 32c CPU, strictly zero-matmul `AST 0`, `< 5 min`):**
1. **Transition-width scaling $\kappa_n := (s_{1/2}(n) - u_1) / \varepsilon_n$** (where $s_{1/2}(n)$ solves $\Lambda_n(s_{1/2}) = 0.10$, using C99 1D cyclic stencil `apply_ws_exact` + simplex SPG — `7^8 = 5.76M` doubles = `46 MB` RAM!): run **true `I_108` (`d=4`, fixing `m49b`'s `I_10^2` trap!)**, `I_367` (`d=5`), `I_1120` (`d=6`), **`I_3686` (`d=7`)**, **`I_12143` (`d=8`)** on fine grid $s \in [u_1+0.002, 0.70]$, alongside `C_5^{3,5,7}` (`I_{2k}\times\{0,2\}`), `C_5^4 KF_chiral`, `C_5^6 I_3^{ch}(f)`, and `G_27`.
2. **Exact scale-invariant $\mathcal{E}_{B_0}(I_n) / \eta_n$** via zero-matmul 1D axis radix-7 DFT on `d=2..7` (checking whether $\alpha$ ever approaches $\alpha^* = 0.6260$).
3. **`d=7,8` random-MIS `loc_sadd_cond` nulls** (`5` trials each via `greedy_mis_cq_d` / sparse bitmask) + **exact outside-vertex `(deg, a)` polynomial histogram** on `I_3686` and `I_12143` (verifying our `a=3` and `a in {1,2}` decode).

**Binary Pass / Kill Threshold:**
- **PASS (Equality Counter-Hypothesis Confirmed / Tighten Theory):** $\kappa_n \le 3.0$ across `C_7^{4..8}` (matching `C_5^{3,5,7}` shrinking-layer law), **AND** $\mathcal{E}_{B_0}(I_n)/\eta_n \le 1.35$ across `d=2..7`, **AND** `d=7,8` nulls give `loc_sadd_cond <= 0.258` $\implies$ retire raw `W_B0_frac`, retire `loc_sadd_cond` as an anomaly, focus S1 strictly on proving $s_{1/2}(n)-u_1 \ge \delta > 0$ analytically (NOT `C_1 >= 0`), and execute `S4-PIVOT-1`.
- **KILL (Counter-Hypothesis Refuted / Genuine $C_7$ Rigidity Anomaly):** $\kappa_n$ grows monotonically past `3.5` on `I_367 -> I_3686 -> I_12143` while staying flat/bounded on `C_5^{3,5,7}` (meaning transition width refuses to shrink with $\varepsilon_n$!), **OR** `I_3686`/`I_12143` `loc_sadd_cond` drops $>3\sigma$ below matched `d=7,8` nulls across $\ge 2$ distinct orbits, **OR** $\mathcal{E}_{B_0}/\eta_n > 1.0892^{0.7n}$ (extreme $|\xi_j|=2$ localization).

### Q3 — Concise Equality Counter-Hypothesis & `S4` Pivot Summary

Assuming $\Theta(C_7) = \vartheta(C_7)$, `NonPerronBarrier` forces $\varepsilon_n = \ln\vartheta_7 - \frac{1}{n}\ln|I_n| > 0$ with $\varepsilon_n \to 0$ and (generically) $n\varepsilon_n \to +\infty$, realized by a **growing-block nonlinear chiral substitution tower** (generalizing `d=700 C23` and `KF_chiral`/`I_3^{ch}(f)` with layer-rotating `GL(2,7)` twists). Such a sequence **simultaneously** keeps `s_c(I_n) = 1.000000` (via single deg-1 outside defects, Lemma T3-2), drives **raw `W_B0_frac -> 0` exponentially** (Thm T3-1 whenever $|\xi_j|=2$ coordinate fraction $< 0.6260$), satisfies `C_1 >= 0`, and collapses $\Lambda_n(s), \Delta_n(s) \to 0$ uniformly on every compact $[s_1, s_2] \subset (u_1, 1]$ across a shrinking transition layer $s_*(n) - u_1 \approx 2.22\varepsilon_n$. Accordingly, `S4` drops fixed-$H$-fibered `Q_H^+` coset-lifting and pivots immediately to **`S4-PIVOT-1`** (layer-twisted non-$H$-fibered row-dependent substitution JSR) and, pending Move 50's `d=7,8` null test, **`S4-PIVOT-2`** (nonlinear chiral foliations / `S_add`-avoiding local quotients).
