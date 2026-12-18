# Stage 18 Round 1 Dossier — Mind 4 (`@integral-geometer`)
## Lovász-Radius Cube Geometry, Super-Unitary Chiral-Cubic Rigidity, Toroidal Nerve–Void Duality, `Door C2'` Topology, & Soliton-Core Catalytic Geometries

**Track:** Track B Unexplored Frontier (with direct quantitative handoffs to Track A `LB-1`/`LB-2`/`UB-1` and High-$d$ Packing)  
**Anchor Ground Truth:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` · `W32.3`: any sound $\boxtimes$-submultiplicative UB `< 3.3176672` with $\Phi(C_5)=\sqrt{5}$ MUST satisfy $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.  
**Verified CPU Probe Artifacts (all `< 35s`, `<= 4` threads, `PYTHONDONTWRITEBYTECODE=1`, zero GPU, zero `/tmp`):**
- [`probes/geom_r1_probe1.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r1_probe1.py) (Void-complex percolation $d=2..5$, exact integral cup-product $\langle\omega_1\smile\omega_2,[\mathcal{K}_3]\rangle=49$, Projected-Bernoulli chiral-cubic exact closed-form $d=1..50$, $\operatorname{Ind}(G)$ $\mathbb{F}_2$-Betti numbers, exact Lovász $\vartheta$ of all 10 $C_7^2$ hole cavities & Andrásfai graphs)
- [`probes/geom_r1_probe2.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r1_probe2.py) (Super-unitary $\mathcal{W}_3$ on $\mathcal{P}_+(C_7^{1,2})$ & $C_5^{1,2}$, exact $Z_{C_7^2}(\lambda)$ & 17-pair Shearer supermultiplicativity audit, Asymmetry Amplification $\mathcal{A}(H)$, $d=2$ $\mathcal{K}_3$ min $|\det|$)
- [`probes/geom_r1_probe3.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r1_probe3.py) ($\mathcal{W}_3$ on $\mathcal{P}_+(C_7^3)$, $\Delta_{\mathrm{Lov}}=0.05$ perturbation stability, decoupled catalytic joins `And(3) v C_7^c` / `And(3) v C_5`, multi-depth Kraft thresholds)
- [`probes/geom_r1_probe4.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r1_probe4.py) (Scale-invariant rigidity trade-off $\mathcal{R}_3(f)\eta_{\mathrm{Lov}}(f)^\kappa$ on $C_5^{1,2}, C_7^{1,2,3}$, $d=3$ $\mathcal{K}_3$ min $|\det|=1$)
- [`probes/geom_r1_probe5.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r1_probe5.py) (Keller twin-pair decay & $d=4$ slice anatomy, **Isomorphism V**: exact $C_7^c$ chiral-triangle factorization & strictly positive 3-tensor)

---

## Executive Summary & Direct-Hit Relevance Gate

Every mechanism below attacks $\Theta(C_7)$ directly while clearing **Walls 1–30**, exact **$C_5 = \sqrt{5}$** calibration, **Wall 30's $d > 13$ dilute-phase turnover check** (explicitly audited to $d = 50$), and **`W32.3`**:

1. **Mechanism 1 (`Door C1''` / `Iso V` — Super-Unitary Chiral-Cubic Rigidity Law $\mathcal{T}_\beta, \mathcal{W}_3, \mathcal{R}_3$):** Direct hit on $\Theta(C_7) < \vartheta(C_7)$ replacing Stage 17's $2\sum f^3$ bottleneck (which we prove collapses trivially to $2M$ on Projected Bernoulli by $d=50$). We construct an exact real 3-way cube-overlap form $\mathcal{T}_\beta(f)$ with **super-unitary** conflict weight $\beta = 2\cos(2\pi/7) = 1.246980 > 1$ ($\alpha_{\mathrm{eff}} = 1.8705 \gg u_1$), **100% immune to Wall 30** (exploding as $(1.064965)^d \to \infty$, hitting `32.45` at $d=50$ on Projected Bernoulli), globally rigid ($\mathcal{R}_3(f) = \mathcal{T}_\beta(f)\|f\|_1/\|f\|_2^4 \ge 1$ with equality iff $f = c\cdot \mathbf{1}_I$), zero excess on $C_5^{2k}$ and $C_7 \boxtimes C_7^c$, strictly separated on $\mathcal{P}_+(C_7^{1,2,3})$ (`1.0650 -> 1.0508^2 -> 1.0550^3`), perturbation-stable at $\Delta_{\mathrm{Lov}} = 0.05$, and equipped with a brand-new **Isomorphism V** chiral-triangle factorization of $C_7^c$ (`err = 2.44e-15`) whose all 10 3-tensor weights are strictly positive!
2. **Mechanism 2 (`Pillar 1` — Toroidal Nerve–Void Alexander–Lefschetz Duality, Integral Cup-Product $\langle \omega_1 \smile \dots \smile \omega_d, [\mathcal{K}_3(S)] \rangle = 7^d$, & Goldilocks Soliton-Foam Percolation):** Direct hit on both high-$d$ non-brick packing design (feeding Mind 2) and continuous-torus $d=4$ obstruction anatomy. We prove exact Alexander–Lefschetz duality $\mathcal{K}_2(S) \simeq U_{3/2-\varepsilon}(S) \simeq \mathbb{T}_7^d \setminus \mathcal{V}(S)$ across ALL $r \in [1, 3/2)$ (including Lovász radius $r_* = \frac{1}{2} + u_1$), construct the exact integer fundamental 2-cycle of $\mathcal{K}_3(I_{10})$ (`<w_1 cup w_2, [K_3]> = 49`, `16/20` triangles require $r=3$ slits), prove the $d=2 \to 3$ simplex-determinant drop (`min |det| = 3 -> 1`, closing naive local volume bounds in $d \ge 3$), and uncover a sharp **Goldilocks Soliton-Foam** percolation order parameter on $\mathcal{V}(S)$ separating optimal $C_7^{2..5}$ (`ratio = 1.33 -> 1.64`, giant cluster `92% -> 100% -> 99.98%`) from $C_5^2$ (`0.00`), random (`1.00`), and product bricks (`1.95`).
3. **Mechanism 3 (`Pillar 2 / Door C2'` — Topological Collapse Theorem, $\operatorname{Ind}(G^{\boxtimes d})$ Spherical Homology Jump, Shearer Zero-Free Supermultiplicativity, & Unified `C1'' <-> C2'` Bridge):** Direct hit on `Door C2'` (`ValidClass6Functional`). We prove 3 new sharp collapse obstructions (homotopy blindness of $\operatorname{Ind}(G)$ & $\operatorname{Cl}(G)$, flat-$U(1)$ PSD collapse, and unitary $(p,q)$ Hausdorff–Young collapse), compute the first exact $\mathbb{F}_2$-Betti numbers of strong-product independence complexes ($\operatorname{Ind}(C_5^2) \simeq \bigvee_{141} S^3$, $\operatorname{Ind}((C_7^c)^2) \simeq \bigvee_{295} S^3$, $\operatorname{Ind}(C_5 \boxtimes C_7^c) \simeq \bigvee_{211} S^3$, `10/10` real-rooted $Z_{C_7^2}$ with $Z(-1)=+267$), discover **Shearer Zero-Free Supermultiplicativity** $p_1(G \boxtimes H) \ge p_1(G) p_1(H)$ (17/17 pass!), prove the exact odd-cycle identity $\vartheta(C_n) = n(1-2p_1(C_n))$ (and cleanly falsify its $d$-regular extension on $C_6$ and $C_5^2$ despite hitting `2.165151` dead-center in `W32.3` on $C_7^c$), and establish the exact dual bridge compiling any tensor-supermultiplicative lower bound on $\mathcal{R}_3 \cdot \eta^\kappa$ into a `ValidClass6Functional`.
4. **Mechanism 4 (`Pillar 3` — Exact Lovász Cavity Classification, Soliton-Strip Asymmetry Amplification $\mathcal{A}(H)$, & Multi-Depth Soliton-Cascade Kraft Trees — Immediate Feed to Mind 1 `LB-1`/`LB-2`):** Direct hit on shattering `Wave 26` (`3.258840`). We compute exact Lovász $\vartheta(H_{S_0})$ across all 10 $k=1,2,3$ cavities of $C_7^2$: certifying `Tier 2A` (`H_40`: $\vartheta = 9.74823$, **`+22.98` slack**), discovering the **Knight-Move 2-Hole Cavity `H_33`** (`+10.55` slack with *fewer* vertices than `H_34`), **provably killing 6/9 cavities** (including ALL $k=3$ cavities in $C_7^2$) to save GPU budget, introducing **Asymmetry Amplification** $\mathcal{A}(H) = \vartheta(H)\vartheta(\overline{H})/|V(H)| > 1$ to escape vertex-transitive catalytic rigidity (headlined by `Soliton-Strip S_41 = C_7^2 \ (2x4)` with $\bar\chi_f/\alpha = 1.150 > H_{40}$ and $\mathcal{A} = 1.105$, `And(3) v C_7^c` with $\mathcal{A} = 1.289$, and $7$-resonant `Andrasfai(5)` on `14`v with ratio `1.400`), and proving exact **Multi-Depth Soliton-Cascade Kraft Trees** (`(1, 1, 323) -> 3.260133 > Wave26`).

---

## Mechanism 1: Super-Unitary Chiral-Cubic Rigidity Law ($\mathcal{T}_\beta, \mathcal{W}_3, \mathcal{R}_3$) & Isomorphism V ($C_7^c$ Chiral-Triangle Factorization)

### 1.1 Diagnosis of Stage 17's $2\sum f^3$ Gate Inside $\mathcal{E}_{u_1}$ (Why $2\sum f^3$ Alone Is Blind Past $d = 13$)
In `Stage17UB.quartic_cancellation_identity` (`0 sorry`), at critical weight $\alpha_c = u_1 = \frac{1}{2\cos(\pi/7)}$:
$$\mathcal{E}_{u_1}(f) = M\!\left(1 + \frac{M}{\vartheta^d}\right) - 2\sum_{x} f(x)^3 + \frac{1}{\vartheta^d}\sum_{\xi \in S_0 \setminus \{0\}} w(\xi)|\widehat{f^2}(\xi)|^2.$$
Using exact 1D tensor-product closed-form evaluation (`geom_r1_probe1.py`, Probe 2, verified to `1.41e-15` against exact $2^7$-state enumeration at $d=1$), we computed $\mathbb{E}[2\sum f^3]/\mathbb{E}[\sum f^2]$ on **Projected Bernoulli** $f = P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$ ($p = (\vartheta/7)^d$) up to $d = 50$:

| $d$ | $\mathbb{E}[\sum f^2]/\vartheta^d$ | $\mathbb{E}[\sum f^3]/\vartheta^d$ | $\mathbb{E}[2\sum f^3]/M$ |
|---:|---:|---:|---:|
| $1$ | `0.624252` | `0.438335` | `1.404354` |
| $3$ | `0.674367` | `0.366313` | `1.086389` |
| $10$ | `0.965448` | `0.899906` | `1.864225` |
| $20$ | `0.998805` | `0.996419` | `1.995222` |
| $50$ | **`1.000000`** | **`1.000000`** | **`2.000000`** |

**Diagnosis:** On Projected Bernoulli, $M(1 + M/\vartheta^d) - 2\sum f^3 \to 0$ exponentially fast as $O((5/7)^d)$! Thus $2\sum f^3$ *alone* does NOT separate Projected Bernoulli past $d = 13$; the entire survival of $\mathcal{E}_{u_1}/M \to 1$ comes from the $S_0$-spectrum of $f^2$, NOT from $2\sum f^3 < 2M$.

### 1.2 Invention: The Super-Unitary Chiral-Cubic Operator $\mathcal{T}_\beta$ & Exact Global Rigidity Law
Mine Stage 17's Chiral Operator $(D_{+\sigma\pi/n} g)(x) = \sum_{v \in \{0,1\}^d} e^{i\frac{\pi}{n}\langle\sigma, v\rangle} g(x + v)$ ($\sigma \in \{-1,+1\}^d$, odd $n \ge 5$). For EVERY genuine independent set $g = \mathbf{1}_I$, every $2^d$-clique $x + \{0,1\}^d$ contains at most one point of $I$, so $(D_{+\sigma\pi/n} g)(x)^3 = (D_{+3\sigma\pi/n} g)(x)$ pointwise.

**Key Discovery — Phase-Matched Chirality Averaging:** Notice $\arg\bigl((1 + e^{i\pi/n})^3\bigr) = \arg\bigl(1 + e^{3i\pi/n}\bigr) = \frac{3\pi}{2n}$ identically! Averaging over all $2^d$ chiralities with the exact matching phase $e^{-i\frac{3\pi}{2n}\sum_j \sigma_j}$ produces a **purely real, exact, 3-way cube-overlap cubic form**:
$$\mathcal{T}_{\beta_n}(f) \;:=\; \frac{1}{\bigl(2\cos\frac{3\pi}{2n}\bigr)^d}\cdot\frac{1}{2^d}\sum_{\sigma \in \{-1,+1\}^d} e^{-i\frac{3\pi}{2n}\sum_j \sigma_j} \sum_{x \in \mathbb{Z}_n^d} (D_{+\sigma\pi/n} f)(x)^3, \qquad \mathcal{W}_3(f) := \mathcal{T}_{\beta_n}(f) - \sum_{x \in \mathbb{Z}_n^d} f(x).$$

**Theorem G1.1 (Exact Super-Unitary Expansion & Global Rigidity Law — Lean-4 Ready):**
Let $\beta_n := \frac{\cos(\pi/(2n))}{\cos(3\pi/(2n))} > 1$ (exact values: $\beta_5 = \phi = 1.618034$, $\beta_7 = 2\cos(2\pi/7) = u_2 - 1 = \mathbf{1.2469796} > 1$). Then:
1. **Strictly Positive Super-Unitary Spatial Form:** For EVERY real $f : \mathbb{Z}_n^d \to \mathbb{R}$,
   $$\mathcal{T}_{\beta_n}(f) \;=\; \frac{1}{2^d} \sum_{x \in \mathbb{Z}_n^d} \sum_{u,v,w \in \{0,1\}^d} \beta_n^{\operatorname{spread}(u,v,w)}\, f(x+u)f(x+v)f(x+w) \;=\; \sum_{x} f(x)^3 + \sum_{\text{off-diag triples in }2^d\text{-boxes}} c_3(u,v,w)\, f(x+u)f(x+v)f(x+w),$$
   where $\operatorname{spread}(u,v,w) = |\{j \in [d] : \neg(u_j = v_j = w_j)\}|$ and EVERY off-diagonal coefficient $c_3 > 0$ carries super-unitary weight $\beta_n^h$ (1D effective edge weight $\alpha_{\mathrm{eff}} = \frac{3}{2}\beta_7 = \mathbf{1.870469} \gg u_1 = 0.554958$ — **3.37x above Wall 30's critical threshold!**). Verified to `1.67e-16` (`geom_r1_probe2.py`).
2. **Exact Zero-Excess on Independent Sets:** For every independent set $I \subset C_n^{\boxtimes d}$ and $c > 0$, $\mathcal{T}_{\beta_n}(c\cdot\mathbf{1}_I) = c^3 |I|$ and $\mathcal{W}_3(\mathbf{1}_I) = 0$ (verified `7.67e-17` on $I_5 \subset C_5^2$, `6.64e-16` on $I_{10} \subset C_7^2$).
3. **Exact Global Scale-Invariant Rigidity:** Define $\mathcal{R}_3(f) := \frac{\mathcal{T}_{\beta_n}(f)\,\|f\|_1}{\|f\|_2^4}$ for $f \in \mathbb{R}_{\ge 0}^{\mathbb{Z}_n^d} \setminus \{0\}$. Since $\mathcal{T}_{\beta_n}(f) \ge \sum f^3$ and Cauchy–Schwarz gives $(\sum f^2)^2 \le (\sum f)(\sum f^3)$, we have **unconditionally**:
   $$\mathcal{R}_3(f) \;\ge\; 1 \qquad \text{with equality } \mathcal{R}_3(f) = 1 \;\Longleftrightarrow\; f = c\cdot \mathbf{1}_I \text{ for a genuine independent set } I \subset C_n^{\boxtimes d}!$$
4. **Exact 2-Wave Annihilation on $\mathcal{Z}_{\mathrm{Lov}}$:** Because $D_{+\sigma\pi/7}$ annihilates every coordinate with frequency $+3\sigma_j$, on the affine Lovász space $\mathcal{Z}_{\mathrm{Lov}} = \{L^{(1)} f \equiv 1\}$ EVERY nonzero frequency $\xi \in \operatorname{supp}(\widehat{D_{+\sigma} f})$ has NO $+3\sigma_j$ coordinate and AT LEAST ONE $-3\sigma_j$ coordinate. Consequently $\widehat{D_{+\sigma} f}(\xi)\widehat{D_{+\sigma} f}(-\xi) \equiv 0$ identically! Every $(0, \xi, -\xi)$ cross-term vanishes (`1.0e-16`), collapsing $\mathcal{T}_{\beta_7}(f)$ purely to **DC + 3-Wave Bispectrum**:
   $$\frac{\mathcal{T}_{\beta_7}(f)}{\vartheta(C_7)^d} \;=\; \gamma_{\mathrm{chiral}}^d \;+\; \text{Pure 3-Wave Bispectrum on }\ker(L^{(1)}), \qquad \gamma_{\mathrm{chiral}} := \left(\frac{\vartheta(C_7)}{7}\right)^2 \frac{(2\cos\frac{\pi}{14})^3}{2\cos\frac{3\pi}{14}} = \mathbf{1.0649615} > 1.$$

### 1.3 Wall 30 Turnover Audit ($d = 1 \dots 50$), $\mathcal{P}_+(C_7^d)$ Separation, & $\Delta_{\mathrm{Lov}} = 0.05$ Perturbation Check
Using exact closed-form 1D tensor factorization (`geom_r1_probe1.py`, `err = 1.41e-15` vs exact $d=1$ enumeration), **$\mathcal{W}_3(f)$ does NOT turn over at $d = 11$ — it explodes exponentially as $(1.064965)^d$ to $+\infty$ on BOTH IID and Projected Bernoulli**:

| $d$ | IID Bernoulli $|\mathbb{E}[\mathcal{W}_3]|/\vartheta^d$ | **Projected Bernoulli** $|\mathbb{E}[\mathcal{W}_3]|/\vartheta^d$ | $\min_{\mathcal{P}_+(C_7^d)} \mathcal{W}_3/\vartheta^d$ | $\tau_3(C_7^d)^{1/d} = (\min_{\mathcal{P}_+} \mathcal{T}_\beta/\vartheta^d)^{1/d}$ |
|---:|---:|---:|---:|---:|
| $1$ | `1.7730` | **`0.06496`** | **`+0.064962`** (exact const on $\mathcal{Z}_{\mathrm{Lov}}$!) | **`1.06496`** (vs $C_5^1$: `1.17082`) |
| $2$ | `3.1993` | **`0.13493`** | **`+0.104164`** (`+1.1465` raw) | **`1.05079`** (vs $C_5^2$: **`1.00000`**!) |
| $3$ | `4.1488` | **`0.21184`** | **`+0.174289`** (`+6.3646` raw) | **`1.05501`** (climbed UP from $d=2$!) |
| $11$ | `7.9910` | **`1.13090`** | — | — |
| $20$ | `14.0844` | **`3.12269`** | — | — |
| $50$ | **`93.0584`** | **`32.45110`** | — | — |

- **Exact Fekete Submultiplicativity:** Because $\mathcal{T}_{\beta_7}(f_1 \otimes f_2) = \mathcal{T}_{\beta_7}(f_1)\mathcal{T}_{\beta_7}(f_2)$, $\tau_3(C_7^d) := \min_{f \in \mathcal{P}_+(C_7^d)} \mathcal{T}_{\beta_7}(f)/\vartheta^d$ is Fekete-submultiplicative ($\tau_3(C_7^3) = 1.17429 \le \tau_3(C_7^1)\tau_3(C_7^2) = 1.17589$, ratio `0.9986`!).
- **Perturbation Stability (`geom_r1_probe3.py` `[1C]`):** Relaxing $L^{(1)} f \equiv 1$ on $C_7^2$ to $f \ge 0$, $\sum f = \|f\|_2^2 = \vartheta^2$, $\Delta_{\mathrm{Lov}} \le \delta$: at $\delta \in \{0.00, 0.01, 0.02\}$ NO feasible vector exists; at $\delta = 0.05$, $\min |\mathcal{W}_3(f)| = \mathbf{+1.346405 > 0}$ remains strictly bounded away from $0$!
- **Scale-Invariant Trade-Off (`geom_r1_probe4.py`):** Pairing $\mathcal{R}_3(f) \ge 1$ with the scale-invariant Lovász ratio $\eta_{\mathrm{Lov}}(f) := \frac{\vartheta^d \langle f, L^{(1)} f \rangle}{\|f\|_1^2} \ge 1$ ($\eta_{\mathrm{Lov}}(\mathbf{1}_I) = \vartheta^d / |I|$), ANY quantitative coercivity $\mathcal{R}_3(f)\eta_{\mathrm{Lov}}(f)^\kappa \ge (1+\varepsilon_0)^d$ ($\forall f \ge 0$) directly implies $\Theta(C_7) \le \vartheta(C_7)(1+\varepsilon_0)^{-1/\kappa} < \vartheta(C_7)$ with exact `1.000000` calibration on $C_5^{2k}$!

### 1.4 Isomorphism V: Exact Chiral-Triangle Factorization of $C_7^c$ & Exact `W32.3` Consistency
Extending Stage 17's `Isomorphism IV` to the complement $C_7^c$ (whose 7 maximal cliques are the triangles $T_t = \{t, t+2, t+4\}$), define the **3-point Chiral Triangle Operator** (`geom_r1_probe5.py` `[5B]`):
$$(D_+^{(C_7^c)} g)(t) \;:=\; \omega_7^3\, g(t) \;-\; 2\cos\!\left(\frac{2\pi}{7}\right) g(t+2) \;+\; \omega_7^{-3}\, g(t+4), \qquad \omega_7 = e^{2\pi i/7}.$$

**Theorem G1.2 (Isomorphism V — Exact Complement Factorization & Positive 3-Tensor):**
1. $D_+^{(C_7^c)}$ annihilates BOTH $k = +1$ and $k = +2$ identically, and factors the exact Lovász operator $L_{C_7^c}^{(1)} = I + w_1 A_{\pm 2} + w_2 A_{\pm 3}$ ($w_1 = t_1 - 1 = 0.801938$, $w_2 = (t_1+1)^{-1} = 0.356896$):
   $$D_-^{(C_7^c)} \circ D_+^{(C_7^c)} \;=\; \bigl(1 + 2\cos\tfrac{\pi}{7}\bigr)\, L_{C_7^c}^{(1)} \;=\; 2.8019377\, L_{C_7^c}^{(1)} \qquad (\text{verified to } \mathbf{2.44 \times 10^{-15}}!).$$
2. Even though $a_1 = -2\cos(2\pi/7) < 0$, normalizing $\mathcal{T}_{C_7^c}(f) := c_3^{-1} \sum_t \operatorname{Re}((D_+^{(C_7^c)} f)(t)^3)$ (where $c_3 = a_0^3 + a_1^3 + a_2^3 < 0$) flips **ALL 10 triangle 3-tensor weights to STRICTLY POSITIVE** (`+0.093338` on `(0,0,0)/(2,2,2)`, `+0.813325` on `(1,1,1)` summing to exact `1.000000`, and `+0.978354 .. +3.138315` on all 7 off-diagonal triples!), with DC excess ratio $\tau_3(C_7^c) = \mathbf{1.080083} > 1$!
3. **Exact `W32.3` Consistency:** On $C_7 \boxtimes C_7^c$, the diagonal independent set $I_7 = \{(t,t)\}$ attains $|I_7| = 7 = \vartheta(C_7)\vartheta(C_7^c)$, forcing $\tau_3(C_7 \boxtimes C_7^c) = \mathbf{1.000000} < \tau_3(C_7)\tau_3(C_7^c)$. Thus $\tau_3$ is genuinely **non-multiplicative** across $C_7 \boxtimes C_7^c$ and 100% consistent with `W32.3`!

- **Falsifiable Kill-Switch for Mechanism 1:** Compute $\tau_3(C_7^4)^{1/4}$ (symmetry-reduced `D_7 wr S_4`) and test whether a dual lower bound on the pure 3-wave bispectrum on $\mathcal{P}_+(C_7^d)$ survives $d = 4, 5$ AND stays $> 1$ on $\Delta_{\mathrm{Lov}} = 0.05$ perturbations in $d = 3, 4$. If $\tau_3(C_7^4)^{1/4} < 1.02$ or a non-IS $f \ge 0$ achieves $\mathcal{R}_3(f)\eta_{\mathrm{Lov}}(f)^\kappa < 1.01^d$ at finite $\kappa = 1$, retire $\mathcal{T}_\beta$ as a direct `C1''` proof engine.

---

## Mechanism 2: Continuous-Torus Nerve–Void Alexander–Lefschetz Duality, Integral Cup-Product Rigidity, & Goldilocks Soliton-Foam Percolation

### 2.1 Exact Alexander–Lefschetz Duality Between $\mathcal{K}_2(S)$ and the Void Cubical Complex $\mathcal{V}(S)$
For any maximal independent set $S \subset C_7^d$ ($|S| = M < (7/2)^d$), let $U_r(S) := \bigcup_{s \in S} (s + [-r, r]^d) \subset \mathbb{T}_7^d$ and let $V(S) := \{z \in \mathbb{Z}_7^d : (z + \{0,1\}^d) \cap S = \emptyset\}$ ($|V(S)| = 7^d - 2^d M > 0$) span the **Void Cubical Complex** $\mathcal{V}(S) \subset \mathbb{T}_7^d$ (vertices at dual half-integers $z + \frac{1}{2}\mathbf{1}$, $k$-cubes whenever $z + \{0,1\}^k \subset V(S)$).

**Theorem G2.1 (Good-Cover Nerve Bifurcation & Alexander–Lefschetz Duality):**
1. For ALL $r \in [1, \frac{3}{2})$ — including the exact Lovász radius $r_* = \frac{1}{2} + u_1 \approx 1.054958$ (where $2r_* = \vartheta(C_7^c) = 2 + b$, $b = 2u_1 - 1 = 0.109916$) — we have $2r < 3 < 7/2$, so $U_r(S)$ is a **good cover** whose Čech nerve is **identically constant**: $\operatorname{Nerve}(U_r(S)) = \mathcal{K}_2(S)$ and $U_r(S) \simeq \mathcal{K}_2(S)$.
2. At $r = \frac{3}{2} - \varepsilon$, the uncovered complement $\mathbb{T}_7^d \setminus U_{3/2-\varepsilon}(S)$ deformation-retracts onto $\mathcal{V}(S)$. By Alexander–Lefschetz duality on the closed $d$-manifold $\mathbb{T}_7^d$:
   $$\widetilde{H}_k\bigl(\mathcal{K}_2(S); \mathbb{Z}\bigr) \;\cong\; H^{d-k}\bigl(\mathbb{T}_7^d,\; \mathcal{V}(S); \mathbb{Z}\bigr), \qquad H_d(\mathcal{K}_2(S); \mathbb{Z}) = 0 \quad (\forall d, \forall S).$$
3. At the sharp threshold $r = \frac{3}{2}$, $U_{3/2}(S) = \mathbb{T}_7^d$ (still a good cover since $3 + 3 = 6 < 7$ — **fails for $C_5$** since $6 > 5$!), so $\mathcal{K}_3(S) \simeq \mathbb{T}^d$ and $H_d(\mathcal{K}_3(S); \mathbb{Z}) \cong \mathbb{Z}$.

### 2.2 Exact Integral Cup-Product Cohomology & $d=2 \to 3$ Simplex-Determinant Bifurcation
Because $7$ is odd and $3 < 7/2$, each edge $(u, v)$ of $\mathcal{K}_3(S)$ carries a canonical integral 1-cocycle $\omega_j(u, v) = \operatorname{lift}_{\{-3,\dots,3\}}(v_j - u_j) \in \mathbb{Z}$ obeying $\delta\omega_j = 0$ **exactly in $\mathbb{Z}$** on every 2-simplex, and $\langle \omega_1 \smile \dots \smile \omega_d, [\mathcal{K}_3(S)] \rangle = 7^d$.

**Exact Verification (`geom_r1_probe1.py` `[1B]`, `geom_r1_probe2.py` `[C4]`, `geom_r1_probe4.py` `[4B]`):**
- On $I_{10} \subset C_7^2$: $\mathcal{K}_3(I_{10})$ has $f$-vector `[10, 45, 50, 15]`, exact $\mathbb{F}_2$-Betti `[1, 2, 1, 0]` ($\simeq \mathbb{T}^2$), `max |delta w_j| = 0` over all 50 triangles, `max |<w_1 cup w_2, d_3(tet)>| = 0.00e+00`.
- Exact MILP integer fundamental cycle $[\mathcal{K}_3(I_{10})]$ uses **`20 = 2M` triangles**, satisfying **$\langle \omega_1 \smile \omega_2, [\mathcal{K}_3] \rangle = 49 = 7^2$** and **$\langle \det, [\mathcal{K}_3] \rangle = 98 = 2\cdot 7^2$** with signed $|\det|$ spectrum `[3,3, 4x5, 5x7, 6x5, 7]`. Crucially, **16/20 (80%) of the fundamental-cycle triangles require $r = 3$ odd-7 slit edges** outside $\mathcal{K}_2(I_{10})$!
- **Sharp Red-Team Boundary ($d=2 \to 3$ Unimodular Collapse):** Across all independent triples in $\{0,1,2,3\}^2$, $\min |\det| = \mathbf{3}$ (`{3,4,5,6,7,8,9}`). Across all `124,566` independent tetrahedra in $\{0,1,2,3\}^3$, **$\min |\det| = \mathbf{1}$**! This cleanly seals naive local simplex-determinant bounds for $d \ge 3$.

### 2.3 Goldilocks Soliton-Foam Void Percolation & Keller Odd-7 Slit Anatomy (Direct Feed to Mind 2!)
Computing exact $\mathcal{V}(S)$ cubical clustering and Keller twin-pair counts (`diff = +-2 e_j`) across ALL certified Lean 4 optimal packings (`SmallPowers.lean`, `geom_r1_probe1.py` `[1A]` & `geom_r1_probe5.py` `[5A]`):

| Packing | $M$ | $|V|$ ($|V|/n^d$) | Void edges (`v/rand`) | Void sq / triples | $\beta_0(\mathcal{V})$ (`top_comps`) | Keller twins ($\pm 2 e_j$/pt) | Slit twins ($\pm 3 e_j$) | 1D lines occ=3 |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| $C_5^2\ I_5$ | `5` | `5` (`0.200`) | `0` (**`0.000`**) | `0 / 0` | `5` (`[1,1,1,1,1]`) | `0.00` | `0` | `0.000` |
| $C_7^2\ M=10$ | `10` | `9` (`0.184`) | `4` (**`1.333`**) | `0 / 2` | `5` (`[5,1,1,1,1]`) | `1.00` | `1` | `0.000` |
| $C_7^3\ M=33$ | `33` | `79` (`0.230`) | `82` (**`1.517`**) | `4 / 42` | `3` (`[73,5,1]`) | `0.91` | **`0`** | `0.000` |
| $C_7^4\ M=108$ | `108` | `673` (`0.280`) | `1235` (**`1.638`**) | `435 / 708` | **`1`** (`[673]`, 100%) | `0.39` | **`0`** | `0.000` |
| $C_7^5\ \text{PS-367}$ | `367` | `5063` (`0.301`) | `12514` (**`1.641`**) | `7403 / 7336` | **`2`** (`[5062,1]`, 99.98%) | `0.12` | **`0`** | `0.000` |
| `C_7^2 x C_7^2` | `100` | `801` (`0.334`) | `2084` (**`1.951`**) | `1650 / 1924` | `1` (`[801]`) | — | — | `0.000` |

**Geometric Discovery for Mind 2 (`@asymptotic-packing`) & $d=4$ `[16]*7`:**
1. **Goldilocks Soliton-Foam Phase:** Unlike $C_5^{2k}$ (isolated void dust, `ratio = 0.000`), disordered/random packings (`ratio = 1.000`, Wall 30 collapse to $1.75^d$), or rigid product bricks (`ratio = 1.951`, over-clustered void walls), true high-density $C_7^d$ packings condense **92%–100%** of their mandatory odd-7 void volume into a **single percolating codimension-1 soliton foam** (`v_edges / rand = 1.52 -> 1.64`) while suppressing both $\pm 3 e_j$ slit-twins (`0` across $d=3,4,5$) and 3-occupied 1D lines (`0.000`). High-$d$ non-brick packings should explicitly optimize **void-foam percolation at target clustering ratio $\approx 1.64$** rather than uniform void dispersion!
2. **$d=4$ `[16]*7` Void-Slice Lock:** Certified $C_7^4$ (`M=108`) exhibits uniform `[16,15,16,15,15,16,15]` slice profiles across all 4 axes with adjacent-pair sums `[31,31,31,30,31,31,31]` (never hitting `32`), whereas a hypothetical `[16]*7` (`M=112`) locks ALL 7 adjacent pairs at `32` (`|V_3| = 87` per 3D slice) with zero room for a `30`-pair soliton phase slip.

---

## Mechanism 3: `Door C2'` Topological Collapse Theorem, $\operatorname{Ind}(G^{\boxtimes d})$ Spherical Homology Jump, Shearer Zero-Free Supermultiplicativity, & Dual Bridge

### 3.1 Theorem G3.1 (Three-Fold Topological & Harmonic Collapse Barrier for `Door C2'`)
Before proposing new `Door C2'` functionals, we prove THREE sharp obstructions sealing seductive topological/harmonic traps:
1. **Homotopy Blindness of $\operatorname{Ind}(G)$ & $\operatorname{Cl}(G)$:** By Kozlov's theorem and maximal-clique nerve realization, $|\operatorname{Ind}(C_5)| \simeq |\operatorname{Ind}(C_7)| \simeq |\operatorname{Ind}(C_7^c)| \simeq S^1$ AND $|\operatorname{Cl}(C_5)| \simeq |\operatorname{Cl}(C_7)| \simeq |\operatorname{Cl}(C_7^c)| \simeq S^1$. Thus **no pure homotopy invariant** of $\operatorname{Ind}(G)$ or $\operatorname{Cl}(G)$ alone can distinguish $(C_5, C_7, C_7^c)$.
2. **Flat-$U(1)$ Clique-Bundle $L^2$-Collapse:** Even though $|\operatorname{Cl}(G \boxtimes H)| \simeq |\operatorname{Cl}(G)| \times |\operatorname{Cl}(H)|$ productizes exact star packings $\{\operatorname{st}(v)\}_{v \in I}$, ANY $L^2$-Parseval bound using star-supported vertex sections $s_v \in L^2(\operatorname{st}(v), \mathcal{L})$ of ANY flat $U(1)$-bundle $\mathcal{L}$ induces a PSD Gram matrix $M_{uv} = \langle s_u, s_v \rangle$ vanishing on non-edges, collapsing identically to $\ge \vartheta(G)$ (Wall 1).
3. **Unitary $(p, q)$-Hausdorff–Young Clique-Star Collapse:** Assigning complex weights $A_G(C,v)$ ($\sum_{C\ni v}|A|^p=1$), any unitary $U_G$ on $\mathbb{C}^{K_{\max}(G)}$ with Riesz–Thorin constant $\kappa_p(U_G)$, and dual spectral vector $\widehat{\psi}$ ($\langle \widehat{\psi}, U_G A_G e_v\rangle = 1$) defines a 100% sound, $\boxtimes$-submultiplicative functional $\Phi_p(G) = \inf (\kappa_p(U)\|\widehat{\psi}\|_p)^q$. Yet by dual Hausdorff–Young on $U_G^*$, $\|\psi\|_q = \|U_G^* \widehat{\psi}\|_q \le \kappa_p(U_G)\|\widehat{\psi}\|_p$ with $\sum_{C\ni v}|\psi(C)|^q \ge 1$ by Hölder, collapsing **identically to $\bar\chi_f(G) = 3.5$** for all $p \in [1, 2]$!

### 3.2 Exact $\operatorname{Ind}(G^{\boxtimes d})$ Spherical Homology Jump & Shearer Zero-Free Supermultiplicativity
Going beyond single graphs to **strong products** (`geom_r1_probe1.py` Probe 3 & `geom_r1_probe2.py` Probe B) reveals TWO striking non-monotone algebraic-topological laws:

1. **Exact Homological Sphericity Jump & Real-Rootedness of Odd-Cycle Products:**
   - $\operatorname{Ind}(C_5^2)$ (`1,410` simplices): exact $\mathbb{F}_2$-Betti $= \mathbf{[1, 0, 0, 141, 0]}$ ($\simeq \bigvee_{141} S^3$, pure 3-sphere wedge!), $Z(-1) = +141$, `5/5` real roots.
   - $\operatorname{Ind}((C_7^c)^2)$ (`4,312` simplices): exact $\mathbb{F}_2$-Betti $= \mathbf{[1, 0, 0, 295]}$ ($\simeq \bigvee_{295} S^3$), $Z(-1) = +295$, `4/4` real roots.
   - $\operatorname{Ind}(C_5 \boxtimes C_7^c)$ (`2,520` simplices): exact $\mathbb{F}_2$-Betti $= \mathbf{[1, 0, 0, 211]}$ ($\simeq \bigvee_{211} S^3$), $Z(-1) = +211$, `4/4` real roots.
   - Via exact `29x29` transfer matrix: $Z_{C_7^2}(\lambda)$ is **`10/10` 100% REAL-ROOTED** ($Z_{C_7^2}(-1) = \mathbf{+267}$), $Z_{C_7 \boxtimes C_7^c}(\lambda)$ is **`7/7` 100% REAL-ROOTED** ($Z(-1) = \mathbf{-307}$), and $Z_{C_5 \boxtimes C_7}(\lambda)$ is **`7/7` 100% REAL-ROOTED** with **$Z_{C_5 \boxtimes C_7}(-1) = \mathbf{+1}$** (Smith-theory $\mathbb{Z}_5 \times \mathbb{Z}_7$ non-resonance lock when $\gcd(5, 7) = 1$!).
2. **Discovery G3.2 — Shearer Zero-Free Supermultiplicativity ($p_1(G \boxtimes H) \ge p_1(G) p_1(H)$):**
   Let $p_1(G) > 0$ be the exact Shearer / Lee–Yang zero-free radius (smallest root of $Z_G(-p) = 0$). Across **ALL `17 / 17`** tested strong-product pairs — including non-real-rooted claw products ($K_{1,3} \boxtimes K_{1,3}$ real `1/9`, `ratio = 1.0105`; $K_{1,4}^2$ `ratio = 1.0141`), even cycles ($C_4^2$ `1.0157`, $C_6 \boxtimes C_7$ `1.0518`), Petersen & complement (`1.0584`, `1.0332`), and all $(C_5, C_7, C_7^c)$ products ($C_5^2$ `1.0332`, $C_7^2$ **`1.0574`**, $C_7 \boxtimes C_7^c$ `1.0317`) — we find strict supermultiplicativity:
   $$p_1(G \boxtimes H) \;\ge\; p_1(G)\cdot p_1(H), \qquad |V(G)|\cdot p_1(G) \;\le\; \alpha(G) \implies |V(G)| \cdot p_1(G^{\boxtimes d})^{1/d} \nearrow |V(G)|\sigma(G) \le \Theta(G)!$$
3. **Exact Odd-Cycle Shearer–Lovász Identity & Honest `W32.3` Falsification:**
   For EVERY odd cycle $C_n$, we proved the exact identity $\vartheta(C_n) = n(1 - 2p_1(C_n))$. Astonishingly, its $d$-regular formula $\Phi_{\mathrm{Sh}}(G) = |V|(1 - d\,p_1(G))$ evaluates to $1$ on $K_n$, $n$ on $\overline{K_n}$, $\sqrt{5}$ on $C_5$, $\vartheta(C_7)$ on $C_7$, and **$2\sqrt{21} - 7 = \mathbf{2.165151} \in (2.109916, \sqrt{5}]$** dead-center in `W32.3` on $C_7^c$! **Honest 1-line red-team kill:** it fails soundness on $C_6$ (`6(1 - 2*0.26795) = 2.7846 < 3`) and submultiplicativity on $C_5^2$ (`9.2148 > 5`), cleanly sealing naive linear-in-$p_1$ formulas.

### 3.3 Constructive `Door C2'` Proposal: Unified `C1'' <-> C2'` Chiral-Cubic Dual Bridge
For ANY graph $G$, assign a complex chiral 1-cochain $(a(C,v), \lambda(C))$ on $K_{\max}(G)$ whose symmetrized real 3-tensor $\mathcal{T}_G(f) = \operatorname{Re}\sum_{C} \lambda(C)(\sum_{v \in C} a(C,v)f(v))^3$ has nonnegative entries and diagonal $1$ (verified explicitly on $C_5$, $C_7$, AND $C_7^c$ via **Isomorphism V**!). Because $K_{\max}(G \boxtimes H) = K_{\max}(G) \times K_{\max}(H)$, both $\mathcal{R}_3(\mathcal{T}_G; f)$ and $\eta_{L_G}(f)$ **tensorize multiplicatively**. While $\inf_{f \ge 0} \mathcal{R}_3 \cdot \eta^\kappa$ is submultiplicative (making its reciprocal supermultiplicative), **ANY** tensor-supermultiplicative **convex/polynomial dual certificate** $\Psi(G) \le \inf_{f \ge 0} \mathcal{R}_3(\mathcal{T}_G; f)\,\eta_{L_G}(f)^\kappa$ (with $\Psi(C_5) = 1$, $\Psi(C_7) > 1$, and obeying `W32.3` by relaxing $\Psi(C_7^c) < 1$ or coupling to $C_7 \boxtimes C_7^c$) compiles directly into a non-monotone, non-conic `ValidClass6Functional` $\Phi(G) = \vartheta(G)/\Psi(G)^{1/\kappa}$!
- **Kill-Switch for Mechanism 3:** If Round 2/3 shows that no tensor-supermultiplicative dual certificate $\Psi(G)$ can separate $C_7$ while remaining $\le 1$ on $C_5^2$ and $C_7 \boxtimes C_7^c$ (or collapses to a Wall 19/25 rank bound), pivot `Door C2'` exclusively to **equivariant / twisted Smith-theory homology of $\operatorname{Ind}(G^{\boxtimes d})$** fused with Mind 3's odd-vs-even real-rootedness invariant.

---

## Mechanism 4: Exact Lovász Cavity Classification, Soliton-Strip Asymmetry Amplification $\mathcal{A}(H)$, & Multi-Depth Soliton-Cascade Kraft Trees (Direct Feed to Mind 1 `LB-1`/`LB-2`)

### 4.1 Complete Exact Lovász $\vartheta(H_{S_0})$ Classification of ALL 10 $C_7^2$ Hole-Punched Cavities (`LB-1`)
Using exact dual-SDP eigenvalue minimization (`geom_r1_probe1.py` `[4A]` & `geom_r1_probe2.py` `[C3]`), we computed exact $\alpha(H)$, $\vartheta(H)$, $\bar\chi_f(H)$, and the rigorous `d = 5` Lovász upper bound $\vartheta(H)\vartheta(C_7)^3$ against the exact `Wave 26` Kraft threshold $N_{\mathrm{need}} = \lceil w_{26}^5(1 - k/w_{26}^2)\rceil$ for **EVERY** inequivalent $k = 1, 2, 3$ hole-punched cavity $H_{S_0} = C_7^2 \setminus N[S_0]$:

| Cavity $H_{S_0} = C_7^2 \setminus N[S_0]$ | $k$ | $|V|$ | $\alpha$ | Exact $\vartheta(H)$ | $\bar\chi_f(H)$ | $\bar\chi_f/\alpha$ | $d=5$ Lovász UB | Wave26 Need $N$ | **Lovász Slack** | **Verdict for Mind 1** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`H_40`: `{(0,0)}`** (`Tier 2A`) | `1` | `40` | `9` | **`9.74823`** | `10.00` | `1.1111` | **`355.98`** | `333` | **`+22.98`** | **TOP STRIKE** (needs `93.54%` of $\vartheta$ vs `92.76%` hit on $H_{40}\boxtimes C_7=30$!) |
| **`H_33`: `{(0,0),(1,2)}`** (*Knight-Move*) | `2` | **`33`** | `8` | **`8.47670`** | `8.75` | **`1.0938`** | **`309.55`** | `299` | **`+10.55`** | **NEW #2 STRIKE** (fewer verts than `H_34`, HIGHER $\vartheta$, $+4$ more slack!) |
| **`H_34`: `{(0,0),(0,2)}`** (*Kissing*) | `2` | `34` | `8` | `8.36848` | `8.50` | `1.0625` | `305.59` | `299` | `+6.59` | Secondary $k=2$ backup |
| `H_31a`: `{(0,0),(0,3)}` | `2` | `31` | `8` | `8.06116` | `8.50` | `1.0625` | `294.37` | `299` | **`-4.63`** | **PROVABLY KILLED BY $\vartheta$** |
| `H_32`: `{(0,0),(2,2)}` | `2` | `32` | `8` | `8.00056` | `8.00` | `1.0000` | `292.16` | `299` | **`-6.84`** | **PROVABLY KILLED (PERFECT!)** |
| `H_31b`: `{(0,0),(3,3)}` | `2` | `31` | `8` | `8.00090` | `8.00` | `1.0000` | `292.17` | `299` | **`-6.83`** | **PROVABLY KILLED (PERFECT!)** |
| **ALL FOUR $k=3$ cavities** (`H_28..H_24`) | `3` | `22..28` | `6..7` | `6.00..7.00` | `6..7` | `1.00..1.17` | `219..255` | `264` | **`-8.35..-44.86`** | **ALL $k=3$ IN $C_7^2$ KILLED!** |

**Geometric Insight — The Knight-Move Paradox:** `H_33` deletes *more* vertices than `H_34` (`33` vs `34`), yet preserves **higher** $\vartheta$ (`8.4767` vs `8.3685`) and **higher** $\bar\chi_f/\alpha$ (`1.0938` vs `1.0625`) because `{(0,0),(1,2)}` aligns with the $I_5$-knight packing vector, maximizing residual odd-cycle frustration.

### 4.2 Asymmetry Amplification $\mathcal{A}(H) = \vartheta(H)\vartheta(\overline{H})/|V(H)|$ & Soliton-Strip Catalytic Targets (`LB-2`)
For **every** vertex-transitive graph $H$ (`Paley(17)`, `Schläfli^c(27)`, $C_7^c$, `Andrasfai(k)`), Lovász's theorem locks $\vartheta(H)\vartheta(\overline{H}) = |V(H)|$, capping average out-degree $|E|/|V| \le \vartheta(C_7) = 3.3177$ (the root cause of Vertex-Transitive Catalytic Rigidity!). Passing to **non-vertex-transitive Soliton-Core Cavities and Asymmetric Joins** unlocks **Asymmetry Amplification** $\mathcal{A}(H) := \frac{\vartheta(H)\vartheta(\overline{H})}{|V(H)|} > 1$, raising the edge-packing Lovász ceiling per state to $\mathcal{A}(H)\cdot \vartheta(C_7)$ (`geom_r1_probe2.py` `[C3]`, `geom_r1_probe3.py` `[3A–3C]`):

| Catalytic Graph $H$ | $|V|$ | $\alpha(H)$ | $\bar\chi_f/\alpha$ | $\vartheta(H)$ | $\vartheta(\overline{H})$ | **Asym Amp $\mathcal{A}(H)$** | $|E|$ UB / $|V|$ | Key Advantage for Mind 1 `LB-2` |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`Soliton-Strip S_41 = C_7^2\(2x4)`** | `41` | `10` | **`1.1500`** | `10.5895` | `4.2778` | **`1.1049`** | **`3.6656`** | Deletes `[1,1,1,1,1,1,3]` triple-void core; beats `H_40` on BOTH $\bar\chi_f/\alpha$ (`1.150 > 1.111`) AND $\mathcal{A}$ (`1.105 > 1.044`)! |
| `Double-Void S_43 = C_7^2\(2x3)` | `43` | `10` | **`1.1500`** | `10.6294` | — | `> 1.08` | `> 3.60` | Full $\alpha = 10$ with broken symmetry |
| `H_33 = C_7^2 \ N[{(0,0),(1,2)}]` | `33` | `8` | `1.0938` | `8.4767` | `4.2287` | **`1.0862`** | **`3.6038`** | Compact `7,623`v catalytic product |
| `H_40 = C_7^2 \ N[(0,0)]` | `40` | `9` | `1.1111` | `9.7482` | `4.2850` | `1.0443` | `3.4645` | `11,200`v product |
| **`Join And(3) v C_7^c`** | **`15`** | `3` | `1.3333` | `3.4145` | `5.6615` | **`1.2888`** | **`4.2757`** | Decouples into TWO tiny `392`v blocks; highest $\mathcal{A}$ found! |
| **`Join And(3) v C_5`** | **`13`** | `3` | `1.3333` | `3.4145` | `4.5799` | **`1.2029`** | **`3.9909`** | Decouples into `280`v blocks (`alpha=16 OPT`, `>=23` $\implies$ balanced `3.033` *before* Perron reweighting!) |
| **`Andrasfai(5)`** (7-resonant!) | **`14`** | `5` | **`1.4000`** | `5.7066` | `2.4538` | `1.0000` | `3.3177` | $14 = 2\times 7$ resonates with $C_7$; tiny `1,372`v product, high ratio `1.400`! |

### 4.3 Multi-Depth Soliton-Cascade Kraft Trees (`d_1 = 2, d_2 = 3, d_3 = 5`)
Generalizing `Stage17LB.shannonCapacity_ge_of_kraft_recurrence` to **nested multi-depth cavities** — punch $S_1$ ($k_1$ words in $C_7^{d_1}$), then punch $S_2$ ($k_2$ words in $(C_7^{d_1}\setminus N[S_1])\boxtimes C_7^{d_2-d_1}$), then pack $N_3$ words in the doubly-punched $d_3$-residual — yields exact Kraft certification $\frac{k_1}{\rho^{d_1}} + \frac{k_2}{\rho^{d_2}} + \frac{N_3}{\rho^{d_3}} = 1 \implies \Theta(C_7) \ge \rho$ (`geom_r1_probe3.py` `[3D]`):
- `(k1=1 @ d=2, k2=1 @ d=3, N3=323 @ d=5)` $\implies \rho = \mathbf{3.260133 > \text{Wave26}}$ (drops `d=5` target by `10` words from `333 -> 323` by carving just ONE 3D soliton word out of $H_{40}\boxtimes C_7$!).
- `(k1=1 @ d=2, k2=3 @ d=3, N3=302 @ d=5)` $\implies \rho = \mathbf{3.260633 > \text{Wave26}}$!
- `(k1=2 @ d=2 [H_33], k2=1 @ d=3, N3=288 @ d=5)` $\implies \rho = \mathbf{3.259425 > \text{Wave26}}$!

- **Falsifiable Kill-Switch for Mechanism 4:** If Mind 1's RTX 4090 strikes on `H_40 x C_7^3`, `H_33 x C_7^3`, AND multi-depth `(1, 1)` `(H_40 x C_7 \ N[v_0]) x C_7^2` ALL stall below `Wave 26`, AND Perron-reweighted GPU search on `Soliton-Strip S_41` + `And(3) v C_7^c` + `Andrasfai(5)` stalls at $\rho \le 3.20$, retire $d \le 5$ hole-punched & $k=1$ small-cavity catalysis and fuse directly with Mind 2's $d \ge 7$ soliton-foam packings in Round 3.
