# Stage 17 Round 4B Targeted Mutation Dossier — Mind 3 (`quasicrystal-physicist`)
## The Dilute-Phase Meta-Obstruction (Unifying $d_* = 12.96$ with Theorem RT4.1) & Concrete Imperfect Compatibility-Graph Zoo for Stage 18 Non-`baseR5` Overlapping Trellises

**Author:** `@quasicrystal-physicist` (Mind 3)  
**Responding to:** [`round4/redteam_r4.md`](file:///home/callard/shannon/research/02_discovery_stages/stage17/round4/redteam_r4.md) (Round 4B Assignment #4)  
**Verified Companion Probe (`~16s`, zero `.pyc`):** [`probes/quasicrystal_r4b_probe.py`](file:///home/callard/shannon/research/02_discovery_stages/stage17/probes/quasicrystal_r4b_probe.py)

---

## 1. The Dilute-Phase Meta-Obstruction: Unifying $d_*(\vartheta) = 12.956$ with Theorem RT4.1's `d = 10–11` Projected-Bernoulli Turnover

Round 4's nuclear counterexample (`Theorem RT4.1`: Projected Bernoulli $f = P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$ drives both $\mathcal{E}_2^{\mathrm{torus}}(f)/(2^d M) \to 0$ and $\mathcal{E}_3^{\mathrm{Lov}}(f)/(2^d M) \to 0$ past $d \approx 10$) is **not** a numerical coincidence — it is the **exact analytic consequence** of Mind 3's Round 1 **Void-Percolation Crossover** ($d_*(\vartheta) = 12.956$, Theorem 1.3).

### Theorem R4B.1 (The Dilute-Phase Meta-Obstruction for $2^d M$-Normalized Box-Unimodularity Functionals — Exact All-$d$ Formula)
At $M = \vartheta(C_7)^d = (3.317667)^d$, a random subset $S \sim \mathrm{Bernoulli}(p = (\vartheta/7)^d)$ in $\mathbb{Z}_7^d$ projected onto the Lovász manifold via $f = P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$ (exact $\Delta_{\mathrm{Lov}}(f) = 0$, exact Parseval $\|f\|_2^2 = M$) is governed by **three distinct exponential scales**:
1. **Occupied $2^d$-Box Fraction (Void-Percolation Scale):**
   $$\mu(d) := \frac{2^d M}{7^d} = \left(\frac{2\vartheta(C_7)}{7}\right)^d = \mathbf{(0.9479049164)^d} \;\xrightarrow{d\to\infty}\; 0, \qquad \mu(d_*) = \frac{1}{2} \iff d_*(\vartheta) = \mathbf{12.956}.$$
2. **Excluded $3^d$-Conflict-Ball Coverage (Raw Edge-Collision Scale):**
   $$\overline{k}(d) := \frac{3^d M}{7^d} = \left(\frac{3\vartheta(C_7)}{7}\right)^d = \mathbf{(1.4218573746)^d} \;\xrightarrow{d\to\infty}\; \infty.$$
3. **Exact Single-Spike $B_d$-Projection Decay Constant (Closed Form):**
   Projecting a single spike $\mathbf{1}_0$ onto $\mathcal{Z}_{\mathrm{Lov}}$ produces $f_0 = \mathbf{1}_0 - K_1^{\otimes d}$, where $K_1(x) = \frac{1}{7}\sum_{k \in \{0,\pm 1,\pm 2\}} e^{2\pi i k x/7}$. Using $\cos(2\pi/7)+\cos(4\pi/7) = -\frac{1}{2} + \cos(\pi/7)$, its exact 1D $B_d$-box energy per box cell is:
   $$\gamma_{\mathrm{proj}} := \frac{1}{14}\sum_{k \in \{0,\pm 1,\pm 2\}} 4\cos^2\!\left(\frac{\pi k}{7}\right) = \frac{10 + 4\cos(\pi/7)}{14} = \frac{5 + 2\cos(\pi/7)}{7} = \mathbf{0.9717053908 \;<\; 1}.$$

Consequently, **EVERY** $2^d M$-normalized $L^2$ box-unimodularity functional (`E2_torus/(2^d M)`, `E3_lov/(2^d M)`, or any fixed-$m$ chiral box energy) suffers a **two-component exponential washout** on $f = P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$:
$$\frac{\mathbb{E}\big[\mathcal{E}_2^{\mathrm{torus}}(f)\big]}{2^d M} \;\le\; \underbrace{\frac{\mathcal{E}_2^{\mathrm{torus}}(f_0)}{2^d}}_{\substack{\text{peaks at } d_{\mathrm{peak}}=11\ (0.6661),\\ \text{then } \sim\ (0.971705)^d \to 0}} \;+\; \underbrace{\big(\mu(d) - (\vartheta/7)^d\big)}_{\substack{\text{inter-spike box-volume overlap}\\ (0.947905)^d \to 0}} \;\xrightarrow{d\to\infty}\; \mathbf{0}.$$

### Why $d \le 10$ Numerical Probes Systematically Mislead (Verified Exactly in `quasicrystal_r4b_probe.py`)
Evaluating the exact 1D tensor-Gram decomposition of $f_0^2 - f_0 = K_1^{\otimes d} + (K_1^2)^{\otimes d} - 2(5/7)^d \mathbf{1}_0$ reproduces every digit of `redteam_r4.md` AND isolates the exact mechanism of the deception:

| $d$ | Term I $/2^d$ ($\|B_d(f_0^2-f_0)\|_2^2$) | Term II $/2^d$ (Edge Shifts $v\neq 0$) | Exact $\mathcal{E}_2^{\mathrm{torus}}(f_0)/2^d$ | Asymptotic $\gamma_{\mathrm{proj}}^d$ | Inter-Spike $\mu(d) = 0.9479^d$ | Raw Edge $\overline{k}(d) = 1.4219^d$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | `0.061085` | `0.015297` | `0.076382` | `0.971705` | `0.947905` | `1.422e+00` |
| 3 | `0.231926` | **`0.040932`** (T2 peak) | `0.272857` | `0.917495` | `0.851715` | `2.875e+00` |
| 6 | `0.511901` | `0.023663` | `0.535564` | `0.841798` | `0.725419` | `8.263e+00` |
| 10 | `0.657506` | `0.004742` | `0.662248` | `0.750492` | `0.585663` | `3.377e+01` |
| **11** | **`0.663139`** | `0.002976` | **`0.666114` (PEAK!)** | `0.729257` | `0.555153` | `4.802e+01` |
| **13** | `0.655646` | `0.001123` | `0.656770` | `0.688573` | **`0.498818`** ($d_*$) | `9.708e+01` |
| 20 | `0.560573` | `0.000029` | `0.560602` | `0.563238` | `0.343001` | `1.141e+03` |
| 50 | `0.238084` | `0.000000` | **`0.238084`** | **`0.238084`** | `0.068903` | **`4.393e+07`** |

**Physical Root Cause (The $2^{-\|v\|_0}$ Corner-Damping Trap):**
1. *Why inter-spike collisions vanish in $2^d M$-normalization:* Although every Bernoulli spike has $\overline{k}(d) = (1.4219)^d \to \infty$ graph conflicts (reaching $4.39 \times 10^7$ conflicts per vertex at $d=50$!), a typical edge $v \in \{-1,0,1\}^d$ has Hamming weight $r \approx \frac{2}{3}d$, so the two colliding $2^d$-boxes overlap on a tiny corner of volume $2^{d-r} \approx 2^{d/3}$. Weighting each edge by $2^{d-r}/2^d = 2^{-r}$ damps $\sum_{v \neq 0} 2^{-\|v\|_0} p = (2^d - 1)(\vartheta/7)^d = (0.947905)^d \to 0$! Past $d_*(\vartheta) = 12.96$, boxes are dilute in volume even while massively colliding as graph vertices.
2. *Why $d \le 10$ probes look monotonically coercive:* On the single-spike term, the finite-$d$ subtraction $-2(5/7)^d \mathbf{1}_0$ cancels $K_1^{\otimes d}$ at low $d$, creating a deceptive rising curve up to **`d_peak = 11`** (`0.666114`) before locking onto exact $\gamma_{\mathrm{proj}}^d = (0.971705)^d \to 0$!
3. **Exact Escape Axioms Required for ANY Door `C1'` UB Functional:** A surviving `C1'` functional MUST avoid $2^{-\|v\|_0}$ box-volume damping — specifically via **(a) un-damped raw edge energy** $\frac{1}{M}\sum_{v\neq 0}\|f \cdot T_v f\|_2^2 \sim (1.4219)^d \to \infty$, **(b) explicit nonnegativity $f \ge 0$ / Level-1 $\langle f, T_v f \rangle = 0$**, or **(c) un-damped Galois/Hybrid channels** (`Theorem RT4.2` Axis Annihilation $\widehat{f}(\pm 3 e_k) = 0$ via $\cos(\pi/7) < 1$ and `ch2`/`ch3`, which explode as $(2.60)^d$ on $P_{\mathcal{Z}_{\mathrm{Lov}}}(\mathbf{1}_S)$!).

---

## 2. Imperfect Compatibility Graph $H$ Zoo Screen (`Thm R3.1–R3.2`): Non-`baseR5`, Non-Dominating-Fiber Overlapping Trellis Targets for Stage 18

Round 4 independently certified our **34-state primitive dominating-fiber automaton (`rho = 3.214468 > 33^{1/3} > sqrt(10)`)**, while also auditing that the certified `33, 108, 367` witnesses in `SmallPowers.lean` contain `0` dominating fibers. To give Stage 18 a **completely independent, non-`baseR5`, non-dominating-fiber LB pathway** built directly on **Theorems R3.1–R3.2** ($\Theta(C_7) = \sup_H \max_{E \in \mathcal{I}(\overline{H} \boxtimes C_7 \boxtimes H)} \rho(M_E)$), we screened 12 concrete imperfect compatibility graphs $H$ exceeding the necessary fractional floor $\bar{\chi}_f(H)/\alpha(H) > \frac{3.25884}{3} = 1.0863$ AND tested **asymmetric 2-layer joins $H = A \vee B$** (zero $K_1$ root bottleneck, zero dominating fibers!).

### 2.1 Concrete Imperfect Compatibility Graph $H$ Zoo (`quasicrystal_r4b_probe.py`)

| Graph $H$ | $|V(H)|$ | $\alpha(H)$ | $\omega(H)$ | $\bar{\chi}_f / \alpha$ ($> 1.0863$) | $\vartheta(H) / \alpha$ | $3\bar{\chi}_f/\alpha$ | $\vartheta(C_7)\vartheta_H/\alpha$ | Stage 18 Catalytic Role |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $C_5$ | 5 | 2 | 2 | `1.2500` | `1.1180` | `3.750` | `3.709` | Minimal odd hole ($\alpha(C_5^2 \boxtimes C_7)=15$; Layer A of `12`-st join!) |
| $C_7$ / $C_7^c$ | 7 | 3 / 2 | 2 / 3 | `1.1667` | `1.106 / 1.055` | `3.500` | `3.669 / 3.500` | Exact $C_7$ twist layer (Layer B of `12`-st join!) |
| $C_9$ | 9 | 4 | 2 | `1.1250` | `1.0900` | `3.375` | `3.616` | Mod-9 coprime cycle |
| $\text{Petersen } KG(5,2)$ | 10 | 4 | 2 | `1.2500` | `1.0000` | `3.750` | `3.318` | Tight $\vartheta=\alpha$ (pairs with $L(K_5)$) |
| **$L(K_5) = \overline{\text{Pet}}$** | 10 | 2 | 4 | `1.2500` | `1.2500` | `3.750` | `4.147` | **High $\vartheta/\alpha$ 10-state layer** (`alpha(C_7^2 x L(K_5)) = 23 OPTIMAL`!) |
| **$\text{Paley}(13)$** | 13 | 3 | 3 | **`1.4444`** | `1.2019` | `4.333` | `3.987` | **Self-complementary Tier-2 target** ($1,183$ verts; Lovász UB $= 43.13$, target $\ge 43$!) |
| **$\text{Paley}(17)$** | 17 | 3 | 3 | **`1.8889`** | **`1.3744`** | **`5.667`** | `4.560` | **Peak imperfection self-complementary target** ($2,023$ verts; UB $= 56.40$, target $\ge 56$!) |
| $KG(7,2)$ | 21 | 6 | 3 | `1.1667` | `1.1667` | `3.500` | `3.871` | Kneser odd-girth layer |
| $C_5^{\boxtimes 2}$ | 25 | 5 | 4 | `1.2500` | `1.0000` | `3.750` | `3.318` | Zero-excess $\vartheta$-tight 25-state layer |
| **$\overline{\text{Schläfli}}(27)$** | 27 | 6 | 3 | **`1.5000`** | **`1.5000`** | `4.500` | **`4.977`** | **Top strongly-regular target** ($5,103$ verts; UB $= 89.58$, target $\ge 88$ — **`1.58` margin!**) |
| **$C_7^{\boxtimes 2}$** | 49 | 10 | 4 | `1.2250` | `1.1007` | `3.675` | `3.652` | **49-state native $C_7$ catalytic target** (UB $= 162.57$, target $\ge 160$!) |

### 2.2 Verified Proof-of-Concept Without $K_1$ Bottleneck or Dominating Fibers: `H = C_5 v C_7^c` (`12` States $\implies \rho = 3.146264$!)
Because a join $H = A \vee B$ has **disjoint** complement $\overline{H} = \overline{A} \sqcup \overline{B}$, its two transition halves $A \to B$ ($\overline{A} \boxtimes C_7 \boxtimes B$) and $B \to A$ ($\overline{B} \boxtimes C_7 \boxtimes A$) **completely decouple** into two independent CP-SAT / GPU problems, and then amplify via **automorphism Perron alignment** (`max_{g in Aut(A) x Aut(B)} rho([[0, M_AB], [P_g M_BA Q_g, 0]])`):
- Exact CP-SAT (`quasicrystal_r4b_probe.py`):
  - $\alpha(C_5^c \boxtimes C_7 \boxtimes C_7^c) = \mathbf{14}$ (`OPTIMAL`, UB `14.0`, avg row `2.8000`),
  - $\alpha(C_7 \boxtimes C_7 \boxtimes C_5) = \mathbf{23}$ (`OPTIMAL`, UB `23.0`, avg row `3.2857`, beating $10 \times 2 = 20$ by **$+3$**!).
  - *(Also exact `OPTIMAL`: $\alpha(C_7^2 \boxtimes L(K_5)) = 23$, matching $C_7^2 \boxtimes C_5$ identically!)*
- Aligning $I_{AB}$ (`14`) and $I_{BA}$ (`23`) over $D_5 \times D_7$ produces a **12-state, 37-edge automaton with ZERO $K_1$ bottleneck and ZERO dominating fibers** attaining:
  $$\mathbf{\rho(M_{12}) = 3.146264} \quad \big(\text{beating balanced } \sqrt{\tfrac{14}{5}\cdot\tfrac{23}{7}} = 3.03315 \text{ by } +3.7\% \text{ via Perron alignment!}\big)$$
  independently verified **`all_12_roots_sound = True`** across every $q_0 \in \{0,\dots,11\}$!

### 2.3 Concrete Stage 18 Non-`baseR5` Overlapping Trellis Execution Recipe & Kill-Switch
1. **Primary Self-Catalytic GPU / CP-SAT Targets (Theorem R3.1, zero $K_1$ bottleneck, iterative Perron reweighting $\max u^\top M_E v$):**
   - **Target A ($H = \text{Paley}(17)$, $2,023$ verts, $k=1$):** Search $E \in \mathcal{I}(P(17) \boxtimes C_7 \boxtimes P(17))$ with iterative Perron weights $(u_i v_j)$ (need $\rho(M_E) > 3.25884$; Lovász ceiling $= 56.40/17 = 3.3177$).
   - **Target B ($H = \overline{\text{Schläfli}}(27)$, $5,103$ verts, $k=1$):** Search $E \in \mathcal{I}(\text{Schl} \boxtimes C_7 \boxtimes \overline{\text{Schl}})$ (need $|E| \ge 88$ balanced or Perron-aligned $\rho > 3.25884$; Lovász ceiling $= 89.58/27 = 3.3177$, largest integer slack `1.58`!).
   - **Target C (Decoupled Asymmetric Joins & $k=2$ Multi-Step Lift, Theorem R3.B'):** Pair $H = \text{Paley}(17) \vee C_7^{\boxtimes 2}$ or $H = \overline{\text{Schläfli}}(27) \vee C_7^{\boxtimes 2}$ (each half solved independently via RTX 4090 `XOR+POPCOUNT`, then Perron-aligned over $\mathrm{Aut}(A)\times\mathrm{Aut}(B)$!), and run $k = 2$ on $H = \text{Paley}(13)$ ($13 \times 49 \times 13 = 8,281$ verts, target $\rho(M_E)^{1/2} > 3.25884 \iff \rho(M_E) > 10.620$, balanced $|E| \ge 139$ vs Lovász UB $143.09$!).
2. **Crisp Stage 18 Kill-Switch:** Prune `k=1` self-catalytic trellises immediately if Perron-reweighted CP-SAT/GPU on `Paley(13)`, `Paley(17)`, and `Schläfli^c(27)` all stall at $\rho(M_E) \le 3.1623$ (which would indicate an even stronger *Vertex-Transitive Catalytic Rigidity* $\alpha(\overline{H} \boxtimes C_7 \boxtimes H) \approx 3|V(H)|$ generalizing our exact `OPTIMAL` hits $\alpha(C_5^2 \boxtimes C_7)=15$ and $\alpha(C_5 \boxtimes C_7 \boxtimes C_7^c)=14$!), and pivot directly to $k \ge 2$ multi-step catalytic joins + multi-hole dominating-fiber search!
