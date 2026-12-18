# Stage 8 Door 1 (`UB-1`) Report — Multi-Vertex Spatial Coupling Across Overlapping $\mathbb{Z}_7^d$ Neighborhoods

## 1. Direct-Hit Hypothesis Tested
Can replacing single-vertex neighborhood multiplicities $n_k(y)$ (which Stage 7 proved collapse via Poisson-Integer independence: $\operatorname{Var}(P_1) \le 0.76588682^d \to 0$, $D_{\mathrm{KL}}/d, D_2/d \to 0$) with **multi-vertex spatial invariants across overlapping $\mathbb{Z}_7^d$ neighborhoods** $\{(y, y+e_i)\}$ and coupled 7-slice fibers $(s_0, \dots, s_6)$ separate the feasible density from $(\vartheta/7)^d$ while respecting $\Theta(C_5) = \sqrt{5}$?

Script & raw log:
- [spatial_fiber_probe.py](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub1_spatial_fiber/spatial_fiber_probe.py)
- [spatial_fiber.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub1_spatial_fiber/spatial_fiber.log) (`10.46s`, exit `0`)

---

## 2. Exact Spatial Dirichlet Energy & 7-Slice Monodromy (`C_5^2` vs `C_7^{1..5}`)

For the exact Lovász 1-step potential $P_y(r_1) = \sum_x 1_I(x) K(y - x)$ (with $K = (I + r_1 A_{C_n})^{\otimes d}$), we computed the spatial Dirichlet energy across adjacent shifts $\mathcal{E}_{\mathrm{dir}}(I) = \frac{1}{d}\sum_{i=1}^d \mathbb{E}_y[(P_{y+e_i}(r_1) - P_y(r_1))^2]$, its dimensionless ratio $\mathcal{E}_{\mathrm{dir}} / (2\operatorname{Var}(P_1))$, and the 7-slice monodromy autocorrelations of $s_t(y_{-0}) = (I_t * K_{d-1})(y_{-0})$ along axis $0$:

| Instance | $\|I\|$ | $\operatorname{Var}(P_1)$ | $\mathcal{E}_{\mathrm{dir}}$ | $\mathcal{E}_{\mathrm{dir}}/(2\operatorname{Var})$ | 7-Slice Autocorrelation `s_step1..3` |
|---|---|---|---|---|---|
| $C_5^2$ (`I_5`, $\eta=0$) | `5` | `0.000000` | `0.000000` | `0.000000` | `s_var=0.15279`, `[-0.809, +0.309, +0.309]` |
| $C_7^1$ | `3` | `0.050873` | `0.063493` | `0.624034` | `d=1` |
| $C_7^2$ | `10` | `0.032469` | `0.035845` | `0.551979` | `s_var=0.18209`, `[-0.777, +0.465, -0.168]` |
| $C_7^3$ | `33` | `0.023553` | `0.023339` | `0.495449` | `s_var=0.14956`, `[-0.796, +0.501, -0.172]` |
| $C_7^4$ | `108` | `0.019414` | `0.017099` | `0.440384` | `s_var=0.11839`, `[-0.803, +0.538, -0.210]` |
| $C_7^5$ (`WIT_CAL5` / exact) | `367` | `0.009548` | `0.008157` | `0.427164` | `s_var=0.08411`, `[-0.830, +0.552, -0.191]` |

Optimal finite $C_7^d$ independent sets satisfy $\frac{1}{2}\operatorname{Var}(P_1)$ smoother than product noise (`0.624 -> 0.427`), and have strong alternating adjacent-slice anti-correlation (`s_step1 = -0.777 .. -0.830`), whereas $C_5^2$ achieves exact uniform cancellation $P_y(g_5) \equiv 1$ (`Var(P1) = E_dir = 0`).

---

## 3. Shared-Vertex Spatial Bernoulli Extension of Wall 17 (`d = 4..7`)

Does true **physical vertex overlap** between adjacent closed neighborhoods $N[y]$ and $N[y+e_i]$ on $\mathbb{Z}_7^d$ rescue spatial dispersion when $X_x \sim \operatorname{Bernoulli}(\rho)$ with $\rho = (\vartheta(C_7)/7)^d$ (`20` trials for `d=4..6`, `5` trials for `d=7`)?

**No — physical neighborhood overlap changes the constant, NOT the exponential decay rate:**
- Exact analytic shared-vertex Bernoulli Dirichlet ratio:
  $$\frac{\mathcal{E}_{\mathrm{dir}}}{2\operatorname{Var}(P_1)} = 1 - \frac{2 r_1}{1 + 2 r_1^2} = 0.313152.$$
- Measured across `d = 4..7`:
  - `d=4`: `Var(P1)=0.32415` (`theory=0.32672`), `E_dir/(2Var)=0.32058`, `D_KL/d=0.040623`, `D2/d=0.068444`
  - `d=5`: `Var(P1)=0.24851` (`theory=0.25722`), `E_dir/(2Var)=0.32056`, `D_KL/d=0.024975`, `D2/d=0.044188`
  - `d=6`: `Var(P1)=0.19857` (`theory=0.19954`), `E_dir/(2Var)=0.31396`, `D_KL/d=0.016584`, `D2/d=0.030380`
  - `d=7`: `Var(P1)=0.15274` (`theory=0.15375`), `E_dir/(2Var)=0.31386`, `D_KL/d=0.010915`, `D2/d=0.020520`

Because $\operatorname{Var}(P_1) = \rho(1-\rho)(1 + 2 r_1^2)^d \le 0.7659^d \to 0$ holds **identically** on true shared-vertex configurations $X \in \{0,1\}^{\mathbb{Z}_7^d}$, every local neighborhood functional and pairwise adjacent-neighbor spatial difference $\mathbb{E}[(P_{y+e_i}-P_y)^2]$ collapses exponentially with $d$. Even exact two-point correlation across overlapping neighborhoods cannot distinguish $X \sim \operatorname{Bernoulli}((\vartheta/7)^d)$ from a hyperuniform packing without enforcing **hard-core non-adjacency across $\mathbb{Z}_7^d$**.

---

## 4. Coupled Adjacent-Slice 7-Line Fiber LP (`Sep(A_t, A_{t+1})`)

We also tested an exact spatial transfer-graph LP at `d = 2` where every $(d-1)$-dimensional slice $A_t \subseteq \mathbb{Z}_7$ is constrained to be an exact independent set (`29` states) and adjacent transitions $A_t \to A_{t+1}$ must satisfy exact strong-product separation $N[A_t] \cap A_{t+1} = \emptyset$ (`127` directed edges). Maximizing stationary slice density via HiGHS LP yields:
- **`max cycle-avg slice weight = 1.500000`** (`10.500000` per 7-cycle vs $\alpha(C_7^2)=10$, $\vartheta(C_7)^2 = 11.006916$).

Structural obstruction: relaxing global 7-cycle closure to local stationary transition balance across $(A_t, A_{t+1})$ immediately realizes the 2-periodic alternating cylinder $( \{0,2,4\} \to \{6\} \to \{1,3,5\} \dots )$? Wait: more simply, the bipartite even/odd cylinder bound $\frac{7}{2}\alpha(C_7^{d-1}) = 3.5 \cdot \alpha(C_7^{d-1})$ gives `10.50` at `d=2` and scales asymptotically as $3.5^{1/d}\Theta(C_7)^{(d-1)/d} \to \Theta(C_7)$ (`Wall 3`/`chi_bar_f = 3.5` on the fiber coordinate).

---

## 5. Verdict
- **Door 1 (`UB-1`) Partial Closure Added to Wall 18:**
  1. Overlapping-neighborhood spatial variance / Dirichlet energy $\mathcal{E}_{\mathrm{dir}}(P_1)$ on shared-vertex Bernoulli realizations $(\vartheta/7)^d$ still satisfies $\mathrm{Var}(P_1) \le 0.7659^d \to 0$, $D_{\mathrm{KL}}/d \to 0$, $D_2/d \to 0$.
  2. Local adjacent-slice transfer LPs collapse along the fiber axis to the bipartite-cylinder ceiling $3.5^{1/d}\Theta(C_7)^{(d-1)/d} \to \Theta(C_7)$.
- **What Remains Open Under `UB-1`:** Only a mechanism pairing **hard-core local independence constraints** (zero edges inside $X$, which forces $\mathrm{Var}(P_1) \approx 0$ *without* allowing adjacent-edge collisions present in $\operatorname{Bernoulli}((\vartheta/7)^d)$) with an obstruction across **non-bipartite odd 7-cycles in $d$ coordinates simultaneously** (beyond local 2-slice Markov transitions).
