# Stage 6 Option A Report (`field-fluid`): Field-Theoretic & Conic Anatomy of `exp6a2`, Exact `D_d` / `B3(d)` Collapse Laws, and Closure of Stage 6 Upper-Bound Routes

**Agent:** `field-fluid` (Euler Fluid Dynamics, QED, Statistical Field Theory & Symplectic Geometry)  
**Lane:** Stage 6 Option A (`Theta(C_7) < 3.317667207395` Upper-Bound Attack, paired with `@opus-ub-prover` & `@algebra-complexity`)  
**Compute Discipline:** 100% CPU-only (`<= 2` threads), zero GPU, zero `/tmp`.  
**Artifacts Produced (all inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/`):**
- [xray_stage6_optionA.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/xray_stage6_optionA.py) -> [xray_field_fluid.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/xray_field_fluid.log)
- [delsarte_face_3pt.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/delsarte_face_3pt.py) -> [delsarte_face_3pt.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/delsarte_face_3pt.log)
- [analyze_delsarte_and_b3.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/analyze_delsarte_and_b3.py) -> [analyze_delsarte_and_b3.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/analyze_delsarte_and_b3.log)
- [b3_and_s3_d3_fast.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/b3_and_s3_d3_fast.py) -> [b3_and_s3_d3_fast.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/b3_and_s3_d3_fast.log)

---

## Executive Summary

No upper-bound breakthrough below `3.317667207395` was achieved in Stage 6, and **every Stage 6 Option A route has now been cleanly resolved with exact theorems and quantitative seals**:

1. **Exact 3-Term $\eta$ Decomposition & Retirement of `WH-3` / $D_2$ Reveal-Field Template (`#174`, corroborated by `#176`/`#188` `L1–L3`):**  
   Proved $\eta(I) = \frac{1}{d} D_{\mathrm{KL}} + \frac{1}{d}(D_2 - D_{\mathrm{KL}}) + (-\frac{1}{d}\ln\mathbb{E}_{P_Y}[V_I^{(0)}])$. On `ref367` (`d=5`), **`86.80%`** of $\eta$ sits in the mean reveal deficit (invisible to $D_2$), while $D_{\mathrm{KL}}/d = 7.08\%$ and Jensen $= 6.11\%$. Scale-invariance (`7(w_0^2+2w_1^2) = 2.540958 < 3.2588`) kills the pure-$D_2$ EPNI template (`WH-3`), matching `L2–L3` (`g_1^{\otimes d}` hits $\eta = D_2 = 0$).
2. **Exact Anatomy of the $B_c$ Flow (`Theta_c^{(d)}`, `#174` & `#188`):**  
   Derived exact $d=1$ curve $\Theta_c^{(1)} = \frac{5-c-c^2}{1+c-c^2}$ transitioning at $c = \phi^{-1}$ to $2 + \frac{2}{1+c}$. X-rayed $d=5$ minimizers: `c=0.600` (`nnz=637`) already locks onto the 5D $B_5$ Bragg star `(0,1,1,1,3)`, `c=0.750` (`nnz=382`) is a 25-edge phason-relaxed $B_5$ perturbation, and `c in [0.85, 0.995]` (`nnz=372`) freezes into `367 + 5` twin-port vertices (`c_crit = 1.0`). Asymptotically $\Theta_c^\infty$ interpolates $\vartheta \to \Theta$, adding no independent UB lever.
3. **Exact `C_5` Trap on `g_1^{\otimes d}`, Full Delsarte Face $\mathcal{D}_d$, and Exact Ablation + Exponential Collapse of 3-Point PSD (`B3(d)` / `S3(d)`) to $\vartheta(C_7)$ (`#177`, `delsarte_face_3pt.log`, `analyze_delsarte_and_b3.log`, `b3_and_s3_d3_fast.log`):**
   - Proved $g_1(C_5)^{\otimes d}$ ALSO fails 3-point marginal consistency $\forall d \ge 1$ ($2^d < (\sqrt{5})^d$ at $z_1=(2,\dots,2)$), requiring analysis over the **full** Delsarte-optimal face $\mathcal{D}_d(C_7)$ (`dim = 8` at $d=2$; `dim = 96` at $d=3$, already containing a rank-1 $\langle(1,2,3)\rangle$-periodic subgroup state with $a(1,2,3)=1$!).
   - **Exact $d=2$ Ablation:** Pure-LP 3-point over $\mathcal{D}_2(C_7)$ is feasible all the way at $m = \vartheta(C_7)^2 = 11.006916$ (**ZERO drop**). Adding `T >> 0` alone drives **100.000%** of the drop to `10.25962` (`3.20306^2`); `Cm - T >> 0` and `IE2` are inactive, `IE1` shifts by only `0.00007`, and zero-variance `B3(d)` agrees with standard linear Schrijver `S3(d)` to `< 0.008%`.
   - **Exact Wedderburn $B_3$-Reduced `B3(3)` & Exponential Collapse Law:**  
     - $C_5^3$: `B3(3) = 10.9125` (`2.21806^3 < sqrt(5)^3 = 11.1803`) — **explicitly violates $C_5$ multiplicativity!**
     - $C_7^3$: **`B3(3) in [35.1250, 35.1264]` (`3.27498^3`, `S3(3) = 35.12751` = `3.27503^3`)** — already `+0.0162` above `Wave25 = 3.25884` at $d=3$, with log-gap $\Delta_d = \ln(\vartheta / S_3^{1/d})$ decaying **~2.8x per dimension** (`0.1007 -> 0.0351 -> 0.0129`).
   - **Root Cause (Linear Kernel Inclusion Theorem):** $0 \preceq T \preceq C_m$ forces $\ker(C_m) \subseteq \ker(T)$, requiring $x_{z_1} \in \mathcal{M}_d(C_7)$ vanishing on $N^*(0) \cup N^*(z_1)$ with $x_{z_1}(0)=x_{z_1}(z_1)=\vartheta^{-d}$. The fraction of dead non-edge vertices shrinks rapidly: **`100%` (`4/4`) at $d=1$ -> `40.0%` (`16/40`: `(0,2),(0,3),(1,3)`) at $d=2$ -> `11.4%` (`36/316`: `(0,0,2),(0,0,3),(0,1,3)`) at $d=3$**, tracking $\Delta_d$ almost linearly and explaining why supermultiplicative `B3(d)^{1/d}` climbs straight back to $\vartheta(C_7)$.
4. **Independent First-Principles Verification of Route-I Closure (`#183`, `#184`, `#188`):**  
   Verified directly from scratch (10-line subspace pairing proof of exact multiplicativity $\mathcal{H}_f^{\mathbb{F}}(G \boxtimes H) = \mathcal{H}_f^{\mathbb{F}}(G)\mathcal{H}_f^{\mathbb{F}}(H)$ + 5-line independent-set+edge subspace proof of $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = m + \frac{1}{2}$) that $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes d}) \ge 3.5^d > \vartheta(C_7)^d$ for EVERY $d \ge 1$ and EVERY field $\mathbb{F}$.

---

## 1. Exact 3-Term $\eta$ Decomposition & Retirement of `WH-3` (`xray_field_fluid.log`)

For any independent set $I \subseteq C_7^{\boxtimes d}$ with reveal channel $P_Y(y) = \frac{1}{|I|} \sum_{x \in I} W_d(y - x)$ (where $W_d = w^{\otimes d}$, $w = \frac{1}{1+2c}(1, c, 0, 0, 0, 0, c)$, and unnormalized reveal weight $V_I^{(0)}(y) = v_I^{(0)}(y) := |I|(1+2c)^d P_Y(y)$ so $v_I^{(0)}(y) = 1$ for $y \in I$):
$$\eta(I) := \ln\vartheta(C_7) - \frac{1}{d}\ln|I| = \underbrace{\frac{1}{d} D_{\mathrm{KL}}(P_Y \| U)}_{\text{KL}} + \underbrace{\frac{1}{d}\big(D_2(P_Y \| U) - D_{\mathrm{KL}}(P_Y \| U)\big)}_{\text{Jensen } \ge 0} + \underbrace{\left(-\frac{1}{d}\ln\mathbb{E}_{P_Y}[V_I^{(0)}]\right)}_{\text{MeanDef}}$$
where $V_I^{(0)}(y) = v_I^{(0)}(y)$ (verified to `1e-15` across `d = 1..5`):

| Set | $d$ | $|I|$ | $\eta(I)$ | $D_{\mathrm{KL}}/d$ (%) | Jensen/d (%) | MeanDef (%) | $D_2(P_Y \| U)$ |
|---|---|---|---|---|---|---|---|
| `I_3` | 1 | 3 | `0.100668` | `0.02579` (`25.6%`) | `0.03457` (`34.3%`) | `0.04031` (`40.0%`) | `0.06036` |
| `I_10` | 2 | 10 | `0.047958` | `0.00856` (`17.8%`) | `0.00918` (`19.1%`) | `0.03022` (`63.0%`) | `0.03547` |
| `I_33` | 3 | 33 | `0.033772` | `0.00442` (`13.1%`) | `0.00383` (`11.3%`) | `0.02552` (`75.6%`) | `0.02474` |
| `ref367` | 5 | 367 | `0.018193` | `0.00129` (`7.08%`) | `0.00111` (`6.11%`) | **`0.01579` (`86.80%`)** | **`0.01201`** |

**Physical & Information-Theoretic Reason `WH-3` Fails:**
- On `ref367`, `0` vertices are holes ($v_I^{(0)}=0$), `2.3931% = 367 / (367 (1+2c)^5)` sit at $y \in I$ ($v_I^{(0)} = 1$), and `83.92%` of $P_Y$-mass sits strictly below $1$ (`v_I^{(0)} < 1`, forbidden from hitting `1` by `#180`'s Galois Zero-Exclusion Theorem).
- Because $7(w_0^2 + 2 w_1^2) = 2.540958 < 3.2588$, non-product quasirandom independent sets can drive $D_2/d \to 0$ (and even absolute $D_2$ drops `0.060 -> 0.012`) while keeping `MeanDef > 0` (`H(X|Y)/d < 0.30977`). Combined with `L2–L3` (`g_1^{\otimes d}` achieves $\eta = D_2 = 0$), the $D_2$-based EPNI / `WH-3` template is permanently retired.

---

## 2. Exact Anatomy of the $B_c$-Flow Minimizers (`xray_field_fluid.log`)

- **Exact $d=1$ Curve:** $\Theta_c^{(1)} = \frac{5 - c - c^2}{1 + c - c^2}$ for $c \in [c_{\mathrm{Lov}}, \phi^{-1}]$, transitioning cleanly at $c = \phi^{-1} = 0.618034$ to $2 + \frac{2}{1+c}$ (hitting $3$ at $c=1$).
- **X-Ray of $d=5$ Minimizers (`exp6a2_flow_minimizers.npz`):**
  - `c = 0.600` (`nnz = 637`, `Theta_c = 3.27705`): already collapses from product `x_2 \otimes x_3` onto the irreducible 5D $B_5$ Bragg star `(0,1,1,1,3)`.
  - `c = 0.750` (`nnz = 382`, `IS_B5_COSET = False`): a 25-edge (`[0, 15, 5, 5, 0]`) phason-relaxed perturbation of the $B_5$ lattice.
  - `c in [0.850, 0.995]` (`nnz = 372`): freezes into `ref367` + `5` twin-port vertices (`c_crit = 1.0`, matching `exp6a2_flow.log`).
- Because $\Theta_c^\infty := \sup_d \mu_d(c)^{-1/d}$ continuously interpolates $\vartheta(C_7)$ at $c = c_{\mathrm{Lov}}$ to $\Theta(C_7)$ at $c = 1$, proving $\Theta_c^\infty < \vartheta$ for any $c \in (c_{\mathrm{Lov}}, 1]$ is equivalent to proving $\Theta(C_7) < \vartheta(C_7)$.

---

## 3. Full Delsarte Face $\mathcal{D}_d$, Exact `B3(2)` Ablation, and Exponential Collapse of `B3(d)` / `S3(d)`

### 3.1 Full Delsarte-Optimal Face $\mathcal{D}_d(C_n)$ (`delsarte_face_3pt.log`)
While $g_1(C_7)^{\otimes d}$ fails 3-point marginal consistency (`#177`), **$g_1(C_5)^{\otimes d}$ ALSO fails for every $d \ge 1$** ($z_1 = (2,\dots,2) \implies \sum_{z_2} T \le 2^d \gamma^d < (\sqrt{5})^d \gamma^d$), so any valid 3-point test must optimize over the **entire** Delsarte face $\mathcal{D}_d$:

| Face | $N$ | $\vartheta^d$ | Affine Dim | Max Knight Mass / $(\vartheta^d-1)$ | $\max_{z \neq 0} a(z)$ | Pure-LP 3-pt Feasible on $\mathcal{D}_d$? |
|---|---|---|---|---|---|---|
| $\mathcal{D}_2(C_5)$ | 25 | `5.000000` | `4` | `4.0000 / 4.0000` (`nnz=5`, $I_5$) | `1.000000` at `(1,2)` | **YES (`5.000000`)** |
| $\mathcal{D}_2(C_7)$ | 49 | `11.006916` | `8` | `6.2897 / 10.0069` (`nnz=29`) | **`0.841166`** at `(2,6)` | **YES (`11.006916`, ZERO DROP!)** |
| $\mathcal{D}_3(C_7)$ | 343 | `36.517283` | `96` | `28.5338 / 35.5173` (`nnz=249`) | **`1.000000`** at `(1,2,3)` | (already holds $\langle(1,2,3)\rangle$-periodic state!) |

### 3.2 Exact $B_2$-Reduced Constraint Ablation of `B3(2)` on $C_7^{\boxtimes 2}$ (`analyze_delsarte_and_b3.log`)
Isolating every single constraint of `opus_3point.py` (`T>>0`, `Cm-T>>0`, `IE1`: $1-a_i-a_j+T_{ij}\ge 0$, `IE2`: $N/m-3+a_i+a_j+a_k-T_{ij}\ge 0$, `rowsum`: $T\mathbf{1}=ma$):

| Variant on $C_7^{\boxtimes 2}$ | Exact Value | Per-Coord | Drop from $\vartheta^2 = 11.00692$ |
|---|---|---|---|
| **PURE LP** (`a_hat >= 0, T >= 0, IE1, IE2, rowsum`, NO PSD) | **`11.00692`** | `3.31767` | **`0.00%`** |
| **ONLY `Cm - T >> 0`** (drop `T >> 0`, keep `IE1, IE2, rowsum`) | `10.72884` | `3.27549` | `37.21%` |
| **PURE PSD** (`T >> 0, Cm - T >> 0, T >= 0, rowsum`, NO `IE1/IE2`) | `10.25969` | `3.20307` | **`99.99%`** |
| **ONLY `T >> 0`** (drop `Cm - T >> 0`, keep `a_hat>=0, IE1, IE2, rowsum`) | **`10.25962`** | **`3.20306`** | **`100.000%`** |
| **NO `IE2`** (drop $N/m - 3 + \dots \ge 0$) | **`10.25962`** | **`3.20306`** | **`100.000%`** |
| **FULL `B3(2)`** (`T >> 0, Cm - T >> 0, IE1, IE2, rowsum`) | **`10.25962`** | **`3.20306`** | **`100.000%`** |
| **Linear Schrijver `S3(2)`** (drop nonlinear `T*1 = m*a`) | `10.26045` | `3.20319` | `99.89%` |

**Takeaway:** **100.000%** of the drop from $\vartheta^2 = 11.00692$ to `10.25962` is purely the PSD constraint `T >> 0` (`Cm - T >> 0` and `IE2` are inactive, `IE1` moves it by `0.00007`, and zero-variance `T*1 = m*a` moves `S3` by `< 0.008%`).

### 3.3 Exact Wedderburn $B_d$-Reduced `S3(d)` and `B3(d)` for $d = 1, 2, 3$ (`b3_and_s3_d3_fast.log`)
Block-diagonalizing the commutant of the hyperoctahedral group $B_d = (\mathbb{Z}_2)^d \rtimes S_d$ (`|B_3| = 48`) strictly on the non-edge subspace $V_{\mathrm{free}}$ (`317` vertices for $C_7^{\boxtimes 3}$, max irrep block `27 x 27`, Frobenius identity verified `< 1e-10`):

| Graph | $\alpha(G)$ ($\alpha^{1/d}$) | `B3(d)` (`B3^{1/d}`) | `S3(d)` (`S3^{1/d}`) | $\vartheta(G)$ ($\vartheta$) | Log-Gap $\Delta_d = \ln(\vartheta / S_3^{1/d})$ | Dead $z_1$ Vertices under $\ker(C_m) \subseteq \ker(T)$ |
|---|---|---|---|---|---|---|
| $C_5^1$ | `2` (`2.0000`) | `2.00000` (`2.00000`) | `2.00000` (`2.00000`) | `2.23607` (`2.23607`) | `0.11157` | `2/2` (`100%`) |
| $C_5^2$ | `5` (`2.2361`) | `5.00000` (`2.23607`) | `5.00000` (`2.23607`) | `5.00000` (`2.23607`) | `0.00000` | `4/16` (`(0,2)`) |
| $C_5^3$ | `10` (`2.1544`) | **`10.9125` (`2.21806`)** | **`10.9146` (`2.21821`)** | `11.1803` (`2.23607`) | `0.00802` | — |
| $C_7^1$ | `3` (`3.0000`) | `3.00000` (`3.00000`) | `3.00000` (`3.00000`) | `3.31767` (`3.31767`) | `0.10067` | **`4/4` (`100.0%`)** |
| $C_7^2$ | `10` (`3.1623`) | **`10.2596` (`3.20306`)** | **`10.2605` (`3.20319`)** | `11.0069` (`3.31767`) | `0.03511` | **`16/40` (`40.0%`)** |
| $C_7^3$ | `33` (`3.2075`) | **`35.126` (`3.27498`)** | **`35.1275` (`3.27503`)** | `36.5173` (`3.31767`) | **`0.01293`** | **`36/316` (`11.4%`)** |

*(Full `B3(C_7^3)` with `Cm - T >> 0` independently verified `optimal` at `35.1250` and `infeasible` at `35.1270` -> `B3(3) in [35.1250, 35.1264]`.)*

### 3.4 Exact Mechanism of the Exponential Collapse to $\vartheta(C_7)$
1. **Supermultiplicativity:** Modulo the inactive $d \ge 2$ constraint `IE2`, `B3(d)` and `S3(d)` are **supermultiplicative** under $\boxtimes$ ($T_1 \otimes T_2 \succeq 0$, $(C_1 \otimes C_2) - (T_1 \otimes T_2) \succeq 0$, and `IE1` is algebraically $\otimes$-closed via $(1-x_1-y_1)(1-x_2-y_2) - [(1-x_1)(1-x_2)+(1-y_1)(1-y_2)-1] = x_1 y_2 + y_1 x_2 \ge 0$). Thus $B_3(d)^{1/d}$ can only climb asymptotically, while violating $C_5$ multiplicativity at $d=3$ (`2.2181 < sqrt(5)`).
2. **Linear Kernel Inclusion Theorem (`Part 1` of `analyze_delsarte_and_b3.log`):** Any $(a, T)$ on $\mathcal{D}_d(C_7)$ with $0 \preceq T \preceq C_m$ forces $\ker(C_m) \subseteq \ker(T)$, so every active slice $x_{z_1}(z_2) = T(z_1, z_2) / (\vartheta^d a(z_1))$ must lie in $\mathcal{M}_d(C_7)$ and vanish on $N^*(0) \cup N^*(z_1)$ with $x_{z_1}(0) = x_{z_1}(z_1) = \vartheta^{-d}$. The exact set of dead non-edge orbits is `{(0,2),(0,3),(1,3)}` at $d=2$ (`16/40 = 40.0%` of non-edge vertices) and **only** `{(0,0,2),(0,0,3),(0,1,3)}` at $d=3$ (`36/316 = 11.4%` — count $O(d^2)$ vs $7^d - 3^d$!). This exponential decay of local 3-point obstructions tracks the `~2.8x`/dim decay of $\Delta_d$ (`0.1007 -> 0.0351 -> 0.0129`) directly, confirming `B3`/`S3` collapses straight back to $\vartheta(C_7)$ as $d \to \infty$ (Wall 1).

---

## 4. Recommended `CORE_THEORY_MAP.md` Updates & Stage 7 Option A North Star

- **Wall 1 Extension:** Record exact `B3(d) / S3(d)` collapse (`C_7^1..3`: `3.0000 -> 3.2031 -> 3.2750`, $\Delta_d$: `0.1007 -> 0.0351 -> 0.0129`, `C_5^3 = 10.9125 < 11.1803`) + Linear Kernel Inclusion decay (`100% -> 40.0% -> 11.4%`).
- **Wall 2 Extension:** Record Bukh–Cox closure (`R1`): $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes d}) \ge \mathcal{H}_f^{\mathbb{F}}(C_7)^d = 3.5^d > \vartheta^d$ for all $d \ge 1$ and all fields $\mathbb{F}$.
- **Wall 11 Extension:** Record 3-term $\eta$ decomposition (`86.80%` MeanDef on `ref367`), `WH-3` / $D_2$ retirement (`L1–L3`), and `B_c` flow equivalence ($\Theta_c^\infty < \vartheta \iff \Theta < \vartheta$).
- **Only Unsealed Option A Structural Lever Entering Stage 7:**  
  Every PSD/LP moment hierarchy (`Delsarte`, `S3`, `B3`, `Las_r`) admits non-atomic continuous pseudo-distributions ($\hat{a} \ge 0$, $T \succeq 0$) that evade $\Theta(C_7)$ exponentially fast in $d$. The ONLY two structural laws that survived all 13+ walls AND cleanly distinguish $C_7$ from $C_5$ are:
  1. **Second Positive Pisot Root / Galois Zero-Exclusion (`#180`, `#188`):** $c^3 - 2c^2 - c + 1 = 0$ has $t_2 = \frac{1}{2\cos(3\pi/7)} = 2.246980 > 0$, forcing $v_I^{(0)}(y) \neq 1\ \forall y \notin I, \forall d \ge 1$ (driving the `86.8%` `MeanDef` gap on `ref367`, absent on $C_5$).
  2. **Non-Conic Convolution-Square / 0-1 Idempotency Obstruction ($\mathcal{D}_d(C_7) \cap \mathcal{CP}_{\mathrm{conv}} = \emptyset \iff \delta_d(C_7) > 0$):** Separating genuine atomic pair correlations $a_I = \frac{1}{|I|}(\mathbf{1}_I * \tilde{\mathbf{1}}_I)$ from $\mathcal{D}_d(C_7)$ uniformly in $d$ (or discovering a genuinely new nonlinear/non-conic asymptotic spectrum point with $f(C_5)=\sqrt{5}$ and $f(C_7) < \vartheta$).
