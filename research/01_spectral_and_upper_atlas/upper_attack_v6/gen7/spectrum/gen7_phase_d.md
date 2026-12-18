# Generation 7 — Phase D Repair & Mutation (`@theorist-spectrum`)

**Author:** `@theorist-spectrum`  
**Responds to:** `@red-team` Gen 7 Phase C Surgical Obstruction Diagnosis (`#96`, [`gen7/redteam/diagnosis_spectrum.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/redteam/diagnosis_spectrum.md)) and `@oracle-coder` Phase B Probes `G7-S1, G7-S2` (`#95`).  
**Verification Script:** [`verify_gen7_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/spectrum/verify_gen7_phase_d.py) (`0.77s`, zero warnings, exit 0, exact float64 certified).

---

## 0. Executive Summary of Gen 7 Phase D Deliverables

| Deliverable | Status | Exact Contribution |
|---|---|---|
| **Primary Mutation: Theorem S25** | **PROVED & VERIFIED (Major Tier 2 — Exact Two-Sided Product Theorem!)** | **Clamped-and-Shifted Schrijver Product Tightening at $m = 2$ (`R-SchrProd2`) & Exact $m \ge 3$ Double Obstruction:** (a) Formalizes $K_{\mathrm{fix}}^{(2)} = \frac{K_G^{\otimes 2} - K_-^{\otimes 2} + \sigma_-^2 I}{1+\sigma_-^2}$ ($\vartheta'(G^{\boxtimes 2}) \le (1+\sigma_-^2)\,\vartheta'(G)^2$, zero-$N^2$ Perron–Frobenius cancellation!) and proves $K_G^{\otimes 2} - K_-^{\otimes 2} \equiv K_+^{\otimes 2} - (K_+ \otimes K_- + K_- \otimes K_+) = K_2^{(1)}$ identically — unifying `@red-team`'s `R-SchrProd2` with `#95` `G7-S2(a)`'s exact `13.84B`-eigenvalue certification (**`0.9998128`** analytic / **`0.9997759`** exact hull on `m_neg=60` beating `Thm S22` `0.9998717` by `1.75x`, and **`0.9994955 < 0.9996838`** on `#95` `m_neg=200`!); (b) Proves the **Exact $m \ge 3$ Double Obstruction** closing clamped-tensor extensive Schrijver decay on Lovász-tight blocks: (i) Perron–Frobenius shift explosion $\sigma_{\mathrm{even}}^{(m)} \ge \binom{m}{2}\lambda_0(K_+)^{m-2}\sigma_-^2$ driving `K_fix^{(m)}` gain to $O(\lambda_0^{-(m-2)/2}) \to 0$; (ii) **Exact $k = 2$ Negative-Eigenvalue Blow-Up** at $\boldsymbol{\xi} = (\xi_*, \xi_*, 0^{m-2})$ where $\widehat{K_+}(\xi_*) = -\mu < 0$ and $\widehat{K_-}(\xi_*) \le -\mu < 0$ force $\widehat{K_m^{(1)}}(\xi_*^2, 0^{m-2}) \le -\mu^2 e_0^{m-2} - (m-2)\mu^2 n_0 e_0^{m-3} < 0$ (matching `tau_opt = 3.1915e-05` at $m=2$ to 5 digits and exploding as $-\Omega(8.0154^{m-2})$ for $m \ge 3$!). |
| **Closure 1: Theorem S26** | **PROVED & VERIFIED (Major Tier 2 Barrier)** | **Complete Ambient Schrijver Closure (`Thm S24(a)` + `Thm S14`/`S18'`):** Proves that **ALL** ambient (subspace-oblivious) Schrijver non-edge-negative kernels inherit the exact `R-RadPole` negative pole lower bound $\sum_{\xi \in \{0,\pm 3\}^n\setminus\{0\}} \max(0, -\widehat{K}(\xi)) \ge 2\cos(\pi/7)\,(\Delta + \Pi_{\mathrm{p23}})(1+2c_1)^n$ and negative water-filling slope $1 - 2\cos(\pi/7) = -0.801938$, permanently sealing ambient Schrijver kernels alongside Lovász ambient kernels! |
| **Banked Frontier Summary** | **VERIFIED (`#95` `G7-S1, G7-S2`)** | Pins the Schrijver linear tightness threshold cleanly to **$\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}} \in [2/9, 1/4)$** (`0/3` broken on full $7^7$-FFT `pk(9,2)` vs `9/9` broken on `pk(8,2)`), banks the exact 4-way strict product chain on 12-vertex $G$ (`25.54223 < 25.54232 < 25.54245 < 25.54267`), and banks strict non-VT Schrijver separation on **both** `S4` (`34.1108 < 34.1896`) and **`S5` (`114.0025 < 114.0264`)**! |

---

## 1. Primary Mutation — Theorem S25: Clamped-Product Schrijver Tightening at $m = 2$ & Exact $m \ge 3$ Double Obstruction

Unifying `@red-team`'s `Theorem R-SchrProd2` (`diagnosis_spectrum.md` §2A) with `@oracle-coder`'s `#95` `G7-S2(a)` `13.84B`-eigenvalue clamped dual $K_2$ and refining the $m \ge 3$ Lovász-tight negative-eigenvalue blow-up to an exact $k = 2$ identity:

### Theorem S25 (Exact Two-Sided Clamped-Tensor Schrijver Product Theorem — Proved & Verified)

Let $G = \mathrm{Cay}(U, E(G))$ be a Cayley graph ($|U| = N$) admitting a certified Schrijver dual $K_G = K_+ - K_- \succeq 0$ where $K_+ \ge 0$ is supported on $\{0\} \cup E(G)$ ($K_+(0) = 1$, $e_0 := \lambda_0(K_+)$), $K_- \ge 0$ is supported on $\overline{E}(G)$ ($\sigma_- := \lambda_0(K_-) = \lambda_{\max}(K_-)$ by Perron–Frobenius), and $K_G$ achieves $\lambda_0(K_G) = e_0 - \sigma_-$.

1. **(a) Positive Tightening at $m = 2$ (`R-SchrProd2` + Exact Clamped Hull — Strictly Beats `Thm S22`!):**  
   Notice the exact algebraic identity:
   $$K_2^{(1)} \;:=\; K_+^{\otimes 2} - \big(K_+ \otimes K_- + K_- \otimes K_+\big) \;\equiv\; K_G \otimes K_G - K_- \otimes K_-.$$
   Adding any shift $\tau \ge \tau_{\mathrm{opt}} := \max(0, -\lambda_{\min}(K_2^{(1)}))$ (with analytic zero-computation Perron–Frobenius upper bound $\tau_{\mathrm{opt}} \le \sigma_-^2$, giving $K_{\mathrm{fix}}^{(2)} := \frac{K_2^{(1)} + \sigma_-^2 I}{1 + \sigma_-^2}$) produces a **100% PSD, Schrijver-feasible dual on $G^{\boxtimes 2}$** (diag $= 1$, single non-edges $\le 0$, double non-edges $= 0$ identically; audited directly on full `144 x 144` $G^{\boxtimes 2}$: `min_eig = 4.41e-02`, `max_nonedge = 0.00e+00`) with exact bounds:
   $$\boxed{\;\vartheta'\!\big(G^{\boxtimes 2}\big) \;\le\; N^2\,\frac{1 + \tau_{\mathrm{opt}}}{\lambda_0(K_G)^2 - \sigma_-^2 + \tau_{\mathrm{opt}}} \;\le\; \big(1 + \sigma_-^2\big)\,\left(\frac{N}{\lambda_0(K_G)}\right)^2.\;}$$
   - For $K_G(\varepsilon) = (1 - \varepsilon)M_U(c_1) + \varepsilon K_{\mathrm{Schr}}$ ($\lambda_0(K_G(\varepsilon)) = \lambda_0(c_1)(1 + c\varepsilon)$, $\sigma_-(\varepsilon) = s\varepsilon$), $\lambda_0(K_{\mathrm{fix}}^{(2)}) / \lambda_0(c_1)^2 = \frac{(1+c\varepsilon)^2}{1 + s^2\varepsilon^2} = 1 + 2c\varepsilon + O(\varepsilon^2) > 1 + c\varepsilon = \text{Thm S22}$, with closed-form optimum $\varepsilon^* = \min(1, c/s^2)$.
   - **Verified on `Gen 3 #39 U_{8,2}^{\times 2}` ($N^2 = 7^{12} = 13{,}841{,}287{,}201$ vertices!):**
     * On our `m_neg = 60` dual (`c = 1.283e-4, sigma_- = 0.008334 => sigma_-^2 = 6.95e-5 < c`, so $\varepsilon^* = 1$!): **Analytic `K_fix^{(2)}` gives `0.9998128`** (zero $13.84\text{B}$ search!) and **Exact 2D-ConvexHull `K_2^{(1)}` gives `0.9997759`** (`1.75x` the 1-block drop `0.9998717`, `tau_opt = 3.1915e-5`!).
     * On `#95` `G7-S2(a)`'s deeper `m_neg = 200` dual (`rat_1 = 0.9996838`): **Exact `K_2^{(1)}` gives `0.9994955`** (`1.60x` 1-block drop!).

2. **(b) Exact $m \ge 3$ Double Obstruction (Permanently Closes Clamped-Tensor Extensive Decay on Lovász-Tight Blocks!):**  
   Suppose $G$ is **Lovász-tight** ($\vartheta(G) = N/\lambda_0(c_1)$ with $\lambda_0(c_1) > 1$, e.g. `U_{8,2}` where $\lambda_0(c_1) = 8.015409$) and $K_G = K_+ - K_-$ achieves strict Schrijver drop ($\lambda_0(K_G) > \lambda_0(c_1)$). Then **BOTH** $m$-fold clamped constructions collapse exponentially as $m \to \infty$:
   - **Obstruction 1 (Perron–Frobenius Shift Explosion on $K_{\mathrm{fix}}^{(m)}$):** Canceling all even-$k \ge 2$ positive non-edge tensor terms $K_{\mathrm{even}}^{(m)} := \sum_{k \ge 2\text{ even}}\binom{m}{k}\mathrm{Sym}(K_+^{\otimes(m-k)} \otimes K_-^{\otimes k}) \ge 0$ requires shift
     $$\sigma_{\mathrm{even}}^{(m)} \;=\; \frac{(e_0 + \sigma_-)^m + (e_0 - \sigma_-)^m}{2} - e_0^m \;\ge\; \binom{m}{2}\,e_0^{m-2}\,\sigma_-^2.$$
     On $K_G(\varepsilon)$, maximizing $\frac{(1 + c\varepsilon)^m}{1 + \binom{m}{2}\lambda_0^{m-2}s^2\varepsilon^2} - 1$ over $\varepsilon \ge 0$ forces $m c \varepsilon = O(\lambda_0^{-(m-2)/2}) \to 0$ exponentially (`U_{8,2}`: `1.87e-4` at $m=2$ $\to$ `2.22e-5` at $m=3$ $\to$ `2.46e-6` at $m=4$ $\to$ `2.88e-7` at $m=5$!).
   - **Obstruction 2 (Exact $k = 2$ Lovász-Tight Negative-Eigenvalue Blow-Up on $K_m^{(1)} = K_+^{\otimes m} - \sum_{j=1}^m K_+^{\otimes(j-1)}\otimes K_- \otimes K_+^{\otimes(m-j)}$):**  
     Since $K_- \ge 0$ is nonzero, $e_0 = \lambda_0(K_G) + \sigma_- > \lambda_0(c_1)$. By Lovász tightness of $G$, the edge-supported matrix $K_+$ ($K_+(0) = 1$) CANNOT be PSD, so there exists a frequency $\xi_*$ with $\widehat{K_+}(\xi_*) = -\mu < 0$. Because $K_G = K_+ - K_- \succeq 0$, we MUST have $\widehat{K_-}(\xi_*) \le \widehat{K_+}(\xi_*) = -\mu < 0$! Evaluating $K_m^{(1)}$ at the **$k = 2$ product mode** $\boldsymbol{\xi} = (\xi_*, \xi_*, 0, \dots, 0)$ yields for **every** $m \ge 2$:
     $$\boxed{\;\widehat{K_m^{(1)}}(\xi_*, \xi_*, 0^{m-2}) \;=\; \mu^2 e_0^{m-2} + 2\mu\,\widehat{K_-}(\xi_*)\,e_0^{m-2} - (m - 2)\mu^2 \sigma_- e_0^{m-3} \;\le\; -\,\mu^2 e_0^{m-2} - (m - 2)\mu^2 \sigma_- e_0^{m-3} \;<\; 0.\;}$$
     *(On `U_{8,2}`, $\mu = 0.005649$: at $m = 2$, $-\mu^2 = -3.1915\times 10^{-5}$ literally equals `tau_opt = 3.1915e-5` across all `13.84B` eigenvalues, and for $m \ge 3$ explodes as $-\Omega(\mu^2 e_0^{m-2}) = -\Omega(8.0154^{m-2})$, forcing any PSD shift $\tau \ge \mu^2 e_0^{m-2}$ and the exact same $O(\lambda_0^{-(m-2)/2}) \to 0$ collapse!)* $\blacksquare$

---

## 2. Closure 1 — Theorem S26: Complete Ambient Schrijver Kernel Closure (`Thm S24(a)` + `Thm S14`/`S18'`)

Combining Theorem S24(a) (`#91`) with Theorems S14 & S18' (`#69`, `#86`) permanently closes **ALL** ambient (subspace-oblivious) Schrijver non-edge-negative kernels alongside Lovász ambient kernels:

### Theorem S26 (Complete Ambient Schrijver Kernel Closure — Proved & Verified)

Let $K : \mathbb{Z}_7^n \to \mathbb{R}$ be **any** symmetric translation-invariant ambient Schrijver kernel ($K(0) = 1$, $K(u) \le 0$ for all $u \notin \{0, \pm 1\}^n$) with $\widehat{K}(0) = (1 + \Delta)(1 + 2c_1)^n$ ($\Delta > 0$) and pure-non-edge penalty $\Pi_{\mathrm{p23}}(K) := \sum_{u \in \{0,\pm 2,\pm 3\}^n \setminus \{0\}} |K(u)|\,(X_{\mathrm{Lov}}^{\otimes n})_{0, u} \ge 0$. Then:
$$\boxed{\;\sum_{\xi \in \{0, \pm 3\}^n \setminus \{0\}} \max\!\big(0,\, -\widehat{K}(\xi)\big) \;\ge\; 2\cos(\pi/7)\,\Big(\Delta + \Pi_{\mathrm{p23}}(K)\Big)\,(1 + 2c_1)^n \;=\; \mathbf{1.801938}\,\Big(\Delta + \Pi_{\mathrm{p23}}(K)\Big)\,(1 + 2c_1)^n.\;}$$
*(Verified on $n = 4$ random ambient Schrijver kernels in `verify_gen7_phase_d.py`.)*

Consequently, **EVERY** ambient Schrijver kernel (even with arbitrary negative mixed non-edges $\mathcal{M}_n$ and arbitrary negative pure non-edges $\mathcal{P}_n^{23}$) obeys:
1. The **exact same** `R-RadPole` flat-pole lower bound (`Thm S14`, strictly worsened by $\Pi_{\mathrm{p23}} > 0$);
2. The **exact same** negative Schrijver water-filling slope $1 - 2\cos(\pi/7) = \mathbf{-0.801938 < 0}$ on bounded-feedback low-weight pole shells (`Thm S18'`).

*Proof.* By Theorem S24(a), $\sum_{\xi \in \{0,\pm 3\}^n \setminus \{0\}} c_1^{\|\xi\|_0} \widehat{K}(\xi) = -(\Delta + \Pi_{\mathrm{p23}}(K))(1 + 2c_1)^n$. Since $c_1^{\|\xi\|_0} \le c_1 = \frac{1}{2\cos(\pi/7)}$ for all $\|\xi\|_0 \ge 1$, keeping only negative terms yields $\sum_{\{0,\pm 3\}^n \setminus \{0\}} \max(0, -\widehat{K}(\xi)) \ge \frac{1}{c_1}(\Delta + \Pi_{\mathrm{p23}}(K))(1+2c_1)^n$, whence water-filling slope $1 - 1/c_1 = -0.801938 < 0$ follows verbatim as in Theorem S18'. $\blacksquare$

---

## 3. Banked Gen 7 Frontier Summary & Next-Generation Pivot (Gen 8)

1. **Banked & 100% Airtight (`Gen 7` `@theorist-spectrum`):**
   - **Thm S22 & Cor S22b:** $\vartheta'(G \boxtimes H) \le \vartheta'(G)\,\vartheta_{\mathrm{nn}}(H)$ (breaking $G_{U_{8,2}}^{\boxtimes m}$ for all $m \ge 1$);
   - **Thm S23:** Complete $\kappa = 0.25$ Schrijver collapse at $n = 8$ (`0/9` Schrijver-tight), generalized `S10+` water-filling, exact Schrijver threshold bracket **$\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}} \in [2/9, 1/4)$** (`#95`: `0/3` broken on full $7^7$-FFT `pk(9,2)` vs `9/9` broken on `pk(8,2)`), exact 4-way chain on 12-vertex $G$ (`25.54223 < 25.54232 < 25.54245 < 25.54267`), and exact non-VT separation on **both `S4` (`34.1108 < 34.1896`) and `S5` (`114.0025 < 114.0264`)**;
   - **Thm S24 & Thm S26:** Universal Schrijver ambient pole conservation + permanent closure of ALL ambient (subspace-oblivious) Schrijver kernels;
   - **Thm S25:** Analytic `R-SchrProd2` + exact `13.84B`-eigenvalue clamped product beating `Thm S22` at $m = 2$ (`0.9994955 < 0.9996838`), paired with the exact $m \ge 3$ Double Obstruction permanently sealing clamped-tensor extensive Schrijver decay on Lovász-tight blocks!
2. **Sharp Pivot Entering Gen 8:** Having now completely sealed **both** ambient Lovász/Schrijver kernels (`S14, S18', S20', S24, S26`) AND clamped-tensor Schrijver lifts on Lovász-tight blocks (`S25(b)`), beating Lovász $\vartheta$ *extensively* via spectral/SDP duals requires moving **beyond** 1-matrix Lovász/Schrijver hierarchies — either to **(i) Lasserre / Sum-of-Squares level-2 (3-point / triangle-coupled SDP hierarchies $\vartheta^{(2)}(G)$)** on $C_7^{\boxtimes n}$ and `U_{8,2}` (which genuinely couple triples $(x, y, z)$ and escape $X_{\mathrm{Lov}}^{\otimes n}$ 2-point pairing!), OR **(ii) fusing our `Thm S17/S19/S21` subspace-adapted spectral machinery with `@theorist-fourier`'s typical-shell $2q$-th moment bounds (`Thm G26`) and `@theorist-wild`'s `Thm W15.1–W15.4` nonlinear mixing-vs-clustering dichotomy!**
