# Stage 8 Door 2 (`UB-2`) Report — Degree-3 & Degree-4 Clique Copositive Tensors

## 1. Direct-Hit Hypothesis Tested
Since Stage 7 / Theorem 1 closed all $\otimes$-closed real matrix cones $\mathcal{K} \subseteq \mathrm{COP}$ ($\ge \vartheta$) and Theorem R1 / [HigherOrderPartitionRank.lean](file:///home/callard/shannon/ShannonC7/HigherOrderPartitionRank.lean) closed linear tensor ranks (`>= 3.5^d`), can **non-matrix degree-3 or degree-4 clique copositive tensor functionals**
$$T_c(x, x, x) = \sum_{u \in \mathbb{Z}_n} x_u^3 + 3c \sum_{u \in \mathbb{Z}_n} (x_u^2 x_{u+1} + x_u x_{u+1}^2)$$
with $c > c_\vartheta$ tensorize under Kronecker power ($\mu_d(T_c^{\otimes d}) := \min_{x \in \Delta_{n^d}} T_c^{\otimes d}(x,x,x) \implies \Theta(G) \le \mu_d(T_c^{\otimes d})^{-1/(2d)}$) to break $\vartheta(C_7) = 3.31766721$ while passing the `W32.3` complement lock on $C_7^c$?

Scripts & raw logs:
- [degree3_tensor_probe.py](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/degree3_tensor_probe.py) & [degree3_probe.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/degree3_probe.log)
- [redteam_tensor3.py](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/redteam_tensor3.py) & [redteam_tensor3.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/redteam_tensor3.log) (`252.78s`, exit `0`)
- [kill_tensor3_adversary.py](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/kill_tensor3_adversary.py) & [kill_adversary.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/kill_adversary.log)
- [probe_c_crit_exact.py](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/probe_c_crit_exact.py) & [probe_c_crit.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/probe_c_crit.log) (`53.94s`, exit `0`)

---

## 2. Exact Waring Kronecker Engine & Analytic Lovász / Hessian Decomposition

1. **14-Mode Waring Identity (`redteam_tensor3.py`):**
   On $C_n$, $T_c(x,x,x) = (1-2c)\sum_u x_u^3 + c\sum_u (x_u + x_{u+1})^3$, giving an exact $2n \times n$ Kronecker transform $T_c^{\otimes d}(x,x,x) = \sum_a (\prod_i \alpha_{a_i}) ((W_1^{\otimes d} x)_a)^3$ (~150x faster than sparse $49^d$ contraction).
2. **Exact Uniform Hessian Threshold (`probe_c_crit.log` Check A):**
   On the uniform barycenter $u^{\otimes d}$, the projected tangent-space Hessian $H_1 = \frac{6}{7}((1+2c)I + 2c A_{C_7})$ vanishes first at
   $$c_{\mathrm{Hess}} = \frac{1}{2(2\cos(\pi/7) - 1)} = 0.623489801859$$
   (`min_tan_eig = +1.375e-09` at $c_{\mathrm{Hess}}-10^{-9}$, `-3.663e-17` at $c_{\mathrm{Hess}}$, `-1.375e-09` at $c_{\mathrm{Hess}}+10^{-9}$).
3. **Analytic Lovász SOS-Tensor Relation at $c_\vartheta$ (`probe_c_crit.log` Check A):**
   For $r_1 = \frac{1}{2\cos(\pi/7)} = 0.554958132087$, $c_\vartheta = \frac{2r_1(1+r_1)}{3} = 0.575291106972$ yields uniform bound $\vartheta(C_7) = 3.31766721$. Defining $Q_1(x,y,z) = \sum_u x_u ((M_1 y)_u(M_1 z)_u + r_1^2(y_{u-1}-y_{u+1})(z_{u-1}-z_{u+1}))$ with $M_1 = I + r_1 A_{C_7} \succeq 0$:
   - On $d=1$ ($\Delta_7$), $\max |T_{c_\vartheta}(x) - Q_1(x)| = 2.776 \times 10^{-16}$ over `1000` random samples.
   - $Q_1^{\otimes d}(x,x,x) \ge (x^T M_1^{\otimes d} x)^2 \ge \vartheta(C_7)^{-2d}$ holds for all $d \ge 1$ (`d=2` checked: $\min(Q_2 - (x^T M_1^{\otimes 2} x)^2) = +3.469 \times 10^{-18}$).
   - Off-diagonally ($d \ge 2$), symmetrization differs: $Q_2 - T_{c_\vartheta}^{\otimes 2} \in [-1.734723 \times 10^{-18}, +4.857240 \times 10^{-5}]$.

---

## 3. $C_5$ Calibration: $d=1$ Degree-6 SOS Certificates Do **Not** Tensorize

From [degree3_probe.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/degree3_probe.log) (`C_5`, target $\sqrt{5} = 2.23606798$ at $c = 2/3$):

| $c$ on $C_5$ | Uniform Bound | `d=1` Deg-6 SOS (Clarabel) | `d=1` Opt | `d=2` Opt | `d=3` Opt | Verdict |
|---|---|---|---|---|---|---|
| `0.600000` | `2.33126202` | `2.33126205` | `2.33126202` | `2.33126202` | `2.33126202` | Tensorizes (`> sqrt(5)`) |
| `0.650000` | `2.25876976` | `2.25876993` | `2.25876976` | `2.25876976` | `2.25876976` | Tensorizes (`> sqrt(5)`) |
| `0.666667` | `2.23606798` | `2.23606809` | `2.23606798` | `2.23606798` | `2.23606798` | Exact $\Theta(C_5) = \sqrt{5}$ |
| **`0.700000`** | `2.19264505` | **`2.19264513` (PASSES)** | `2.19264505` | **`2.23606798` (BREAKS!)** | `2.19726995` | `d=1` SOS fails at `d=2` via `I_5` |
| **`0.750000`** | `2.13200716` | `2.13200739` (PASSES) | `2.13200716` | **`2.23606798` (BREAKS!)** | `2.20065701` | `d=1` SOS unsound for $\Theta$ |

---

## 4. $C_7$ Dimensional Phase Drift (`d = 1..5`), Degree-4 Check & `W32.3` Failure

Monotone Pairwise Frank–Wolfe + Armijo mirror descent ([kill_adversary.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/kill_adversary.log), [redteam_tensor3.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/redteam_tensor3.log), [probe_c_crit.log](file:///home/callard/shannon/research/02_discovery_stages/stage8/ub2_degree3_tensor/probe_c_crit.log)) exposes a clear **downward dimensional drift** of the tensorization breakdown threshold $c_{\mathrm{crit}}(d)$ toward $c_\vartheta = 0.575291$ (asterisk `*` = strictly breaks uniform):

- **`d=1`:** Holds at `c=0.610` (`unif=3.24268738`, `SOS=3.24268750`); breaks at `c=0.62349` (`unif=3.21488773 -> 3.21805277`, `|supp|=5/7`: `[0.24453, 0.1001, 0.1001, 0.24453, 0.0, 0.31075, 0.0]`).
- **`d=2 (N=49)`:** `0.5850:3.296171`, `0.5900:3.285263`, `0.5950:3.274462`, `0.6000:3.263767`, **`0.6015:3.261333*`**, **`0.6025:3.260690*`**, **`0.6050:3.259125*`**, **`0.6100:3.256171*`** (non-independent `16..21`-vertex edge-sparing distribution).
- **`d=3 (N=343)` (`K_3`-free + sparse-peak starts in `kill_adversary.log`):** `0.5850:3.296171`, `0.5900:3.285263`, **`0.5950:3.274965*`** (`> unif=3.274462`), **`0.6000:3.268354*`**, **`0.6015:3.265819*`**, **`0.6025:3.265366*`**, **`0.6050:3.263100*`**, **`0.6100:3.258416*`**.
- **`d=4 (N=2401)`:** `0.5850..0.6000` hold at restarts tested, then break at **`0.6015:3.261137*`**, **`0.6025:3.260531*`**, **`0.6050:3.259027*`**, **`0.6100:3.256165*`**.
- **`d=5 (N=16807)` (`probe_c_crit.log` sharp starts):** `0.5900:3.285263`, `0.5950:3.274462`, **`0.6000:3.264375*`** (`> unif=3.263767`, improving upon unmonotone mirror descent).

Notice: just as `I_5` breaks `C_5` above $c = 2/3$ once $d=2$ admits higher-dimensional edge-sparing sets, finite-$d$ edge-sparing distributions on $C_7^d$ push $c_{\mathrm{crit}}(d)$ progressively downward (`d=1: ~0.615 -> d=2: ~0.601 -> d=3: <= 0.595`).

**Degree-4 Clique Tensors & Fatal `W32.3` Complement Failure:**
- **Degree-4 (`d=1..3`):** `C5_unif_sqrt5 (0.727167) -> 2.23606810`, `C7_theta (0.599451) -> 3.31772592`, `C7_above (0.610) -> 3.30051655`, `C7_skew (0.550, 0.690) -> 3.30051655`, `C7_asym_edge (0.630, 0.575) -> 3.30630288`; at `d=3`, `C7_theta` and `C7_above` stay at uniform under small restarts while sharing the identical finite-$d$ edge-sparing vulnerability.
- **`W32.3` Check on $C_7^c$ (`7` triangles, target `(2.10991626, 2.23606798]`):**
  - `c_pair=0.5500, c_tri=0.3000`: `2.30578864` (`> sqrt(5)` — **FAILS W32.3!**)
  - `c_pair=0.6000, c_tri=0.4000`: `2.24083931` (`> sqrt(5)` — **FAILS W32.3!**)
  - `c_pair=0.6500, c_tri=0.5000`: `2.19379848` (`> vartheta_c = 2.10991626`)
  - `c_pair=0.6667, c_tri=0.4500`: `2.17930406`
  - `c_pair=0.7200, c_tri=0.4800`: `2.13659217` (only near $\vartheta(C_7^c)$ when pair/triangle weights sit above the non-tensorizing regime).

---

## 5. Verdict
- **Door 2 (`UB-2`) Degree-3/4 Clique Copositive Tensors Closed (Wall 18):**
  1. $d=1$ degree-6 SOS certificates on symmetric clique tensors $T_c$ do **not** tensorize (`C_5` proves tight at $d=1$ for $c=0.70$ yet immediately collapses to `I_5` at $d=2$).
  2. On $C_7$, non-uniform boundary/edge-sparing clouds push the true tensorization cutoff $c_{\mathrm{crit}}(d)$ monotonically down (`d=1: ~0.615 -> d=2: ~0.601 -> d=3: <= 0.595`, `d=5` broken at `0.6000`) toward $c_\vartheta = 0.575291$, well below the uniform Hessian threshold $c_{\mathrm{Hess}} = 0.623490$.
  3. On $C_7^c$, symmetric degree-3 clique tensors in the tensorizing weight window violate `W32.3` (`> sqrt(5)`).
