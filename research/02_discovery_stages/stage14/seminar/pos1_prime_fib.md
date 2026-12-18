# Stage 14 Round 1 Position Paper — Prime-d & Fibonacci/Heptanacci Non-`baseR5` High-d Lower Bounds (`@prime-fib`)

**Direct-Hit Relevance Gate (`Rule #2`):** Constructing a genuinely non-`baseR5`, non-linear-quotient independent set in prime dimension $p \ge 7$ (or torus-wrapped Rauzy-7 cut-and-project $\mathbb{T}_7^p \to C_7^{\boxtimes p}$) with $|S| > (3.258840066218353)^p$, `maxF/M <= 0.72`, and `effMult < 4.0` directly raises the certified lower bound on $\Theta(C_7)$ beyond [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean) via [`Fekete.lean`](file:///home/callard/shannon/ShannonC7/Fekete.lean) and [`continuous_torus7_exact_equivalence`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean#L519).

**Anti-Duplication Audit (`Rule #8`):** Checked [`DEAD_ENDS_REGISTRY.md`](file:///home/callard/shannon/DEAD_ENDS_REGISTRY.md), `CORE_THEORY_MAP.md` (`Walls 1–26`), [`STAGE13_CONVERGENCE_MEMO.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/STAGE13_CONVERGENCE_MEMO.md), and `^theorem ` across `ShannonC7/*.lean` (`LinearPrimeCayley.lean`, `ContinuousTorusAndCatalytic.lean`, `LayeredSubstLower.lean`, `Wave26Lower.lean`). Zero `baseR5`/`H_705`/`Sep18` seeds, zero `HetGao` port gadgets, zero rank-1 Korobov (`Wall 13`), zero `D_7 \wr S_d` monomial orbits (`Wall 25`), and zero linear sublattice quotients $C_7^d / L$ (`Walls 25–26`) are reused.

---

## 1. Why Low Dimensions (`d <= 10`) Systematically Blind Us to Genuine $\Theta(C_7)$ Asymptotics

Low-dimensional probes ($d \le 10$) do not sample generic $\Theta(C_7)$ asymptotics; they are dominated by **four interacting finite-$d$ arithmetic locks**:

1. **Cubic Galois Degree vs. Quadratic $C_5$ (`Minimal Polynomial Trap`):**
   - For $C_5$, $\vartheta(C_5) = \sqrt{5}$ is **quadratic**, so $\alpha(C_5^{\boxtimes 2}) = 5 = (\sqrt{5})^2$ hits an exact integer lattice in $d = 2$ via $\{(x, 2x) \bmod 5\}$.
   - For $C_7$, $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ is a **cubic** algebraic number with minimal polynomial $x^3 + 7x^2 - 49x + 49 = 0$ (Galois conjugates $\approx +1.274127$ and $-11.591794$). Simultaneously, $r = 2\cos(\pi/7) \approx 1.801938$ ($x^3 - x^2 - 2x + 1 = 0$, conjugates $+0.445042, -1.246980$) and the **cubic Pisot unit** $r_2 = 1 + 2\cos(2\pi/7) = r^2 - 1 \approx 2.246980$ ($x^3 - 2x^2 - x + 1 = 0$, conjugates $\lambda_2 \approx +0.554958, \lambda_3 \approx -0.801938 \in (-1, 1)$) govern the spectrum. Because $\vartheta(C_7)$ is cubic irrational, no finite power $\vartheta(C_7)^d$ can ever be an integer, and for $d \le 10$ the discrete window $\lfloor \vartheta^d \rfloor - 3.25884^d$ (`d=5: 401-367`, `d=6: 1333-1198`, `d=7: 4424-3904`, `d=8: 14677-12721`) severely quantizes small-$d$ constructions.

2. **The $d=5$ Resonance Singularity (`7^5+1 = 44*382`) & $d=6$ Korobov/Circulant Crash (`Walls 12–13`):**
   - In $d=5$, $B_5$ arises from an accidental Diophantine resonance: $7^5 + 1 = 44 \times 382$ makes both the rank-1 Korobov vector $(1, 7, 49, 343, 109) \bmod 382$ and our probed 5D circulant matrix (`det = 382`, first row `[3, -1, 0, -1, 1]`) achieve $r_{\min} = 1.9791$, `sum_p = 0.1725` (`37` discrete floor edges across `382` points $\to 367$).
   - At $d=6..8$, `7^d +- 1` has no matching twin (`Wall 13`: `sum_p` jumps $5.9\times$–$12.4\times$ to `1.01, 1.50, 2.14`; our $d=6$ circulant scan crashed to `sum_p = 2.2431` at `M = 1352, r_min = 1.4808`). Consequently, $d=6..10$ optimization collapses onto `5 + (d-5)` broken-axis slabs (`1,109`, `3,686`), leaking `32.8%–45.0%` of the $\lambda_{\pm 3}=0$ Lovász deficit into `1D+2D` marginals (`effMult = 4.25..4.53 > 4.0`).

3. **Small-$d$ Linear Quotient Condensation & Corridor Collapse (`Walls 25–26`):**
   - Any linear sublattice $L \le \mathbb{F}_7^d$ large enough to kill `1D+2D` marginals (`k = 1, 2, 3` for $d = 6, 7, 8..10$) leaves a small quotient $7^{d-k} \le 823,543$ where Parseval point-edge conservation forces every coset conflict to hit a rigid fraction of $L$, locking `G28` (`d=8`) and `G310` (`d=10`) at `maxF/M > 0.72` (`0.7308`) or `88.9%` isolated-$K_2$ matching collapse (`9,702 / 103,586`).

4. **Critical Dimension $d_{\mathrm{crit}}$ for Genuine Prime & Aperiodic Mechanisms:**
   Using exact Python arithmetic ($\log_7 \vartheta = 0.6162987$, $\log_7(3.258840066) = 0.6071048$):

| $d$ | `Wave26^d` | $\vartheta(C_7)^d$ | $k = \lfloor d \log_7 \vartheta \rfloor$ | $7^k$ | `Wave26^d / 7^k` | Lovász Slack $(\vartheta/3.25884)^d - 1$ | `(1D+2D) / 5^d` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 367.55 | 401.94 | 3 | 343 | 1.0716 | 9.36% | 6.72000% |
| 6 | 1,197.78 | 1,333.51 | 3 | 343 | 3.4921 | 11.33% | 1.95840% |
| 7 | 3,903.38 | 4,424.15 | 4 | 2,401 | 1.6257 | 13.34% | 0.53760% |
| 8 | 12,720.51 | 14,677.85 | 4 | 2,401 | 5.2980 | 15.39% | 0.14131% |
| 10 | 135,092.26 | 161,557.90 | 6 | 117,649 | 1.1483 | 19.59% | 0.00891% |
| 11 | 440,244.07 | 535,995.35 | 6 | 117,649 | 3.7420 | 21.75% | 0.00216% |
| **13** | **4,675,409.05** | **5,899,655.63** | **8** | **5,764,801** | **0.8110** | **26.18%** | **0.00012%** |
| 17 | 527,317,035.30 | 714,756,218.13 | 10 | 282,475,249 | 1.8668 | 35.55% | 0.00000% |
| **23** | **6.3161e11** | **9.5314e11** | **14** | **6.7822e11** | **0.9313** | **50.91%** | **0.00000%** |
| **31** | **8.0344e15** | **1.3990e16** | **19** | **1.1399e16** | **0.7048** | **74.13%** | **0.00000%** |

   - **Diophantine Threshold ($d_{\mathrm{crit}} = 13$):** The continued fraction convergents of $\log_7(\vartheta)$ ($3/5, 5/8, \mathbf{8/13}, 11/18, \mathbf{14/23}, \mathbf{19/31}$) first place a prime-field integer power $7^k$ between `Wave26^p` and $\vartheta^p$ at **$p = 13$** ($7^8 = 5,764,801 < \vartheta^{13} = 5,899,656$, needing only `81.10%` of $7^8$), with Lovász slack jumping from `9.4%` ($d=5$) to **`26.18%` ($p=13$)** and **`50.91%` ($p=23$)** while `1D+2D` modes shrink to `0.00012%` of $5^{13}$.
   - **Aperiodic Boundary Threshold ($d_{\mathrm{crit}} \ge 11$–$13$) & Starling $k=7 > 6$ Topological Shear (`#245`):** Just as Greenfeld–Tao tilings require high dimension so boundary discrepancies of incommensurable windows become sub-leading, unwrapped cut-and-project boxes lose $(5/7)^d$ at $0 \equiv 7$, and 1D Bohr intervals lose $\ge 50\%$ (`27` vs `33` at $d=3$). Clearing boundary and Brunn–Minkowski overheads requires multi-dimensional Pisot internal spaces ($m \ge 2$ for $r_2$) inside a torus-wrapped projection at $d \ge d_{\mathrm{crit}}$, where topological co-moving shear (`#245`: $k=7$ above $k=6$ hex lock) avoids the $3^d - 1$ metric neighbor freeze.

---

## 2. Mechanism A — Cubic-Pisot / Rauzy-7 ($\mathcal{R}_7$) Torus-Wrapped Meyer Cut-and-Project (`T_7^d -> C_7^d`)

### 2.1 Toy Falsifications Observed (`<10s` Python Probes)
Before formulating the surviving vertical chain, we tested and **immediately pruned** three naive aperiodic constructions:
1. **Naive 1D Kronecker $k \cdot (r_2^j \bmod 7)$:** Hits only `6, 11, 25, 50` on $C_7^{2..5}$ (`Wall 14` Fubini $(3/7)^d$ collisions).
2. **Unwrapped Algebraic-Integer Cut-and-Project:** Projecting $\mathbb{Z}[r]$ ($r = 2\cos(\pi/7)$) into $[0, 7)^2$ (`m=1`) gives `6` (`< 10`, and `4 < 5` on $C_5^2$); projecting $\mathbb{Q}(\cos(2\pi/11))^+$ (`d=3, m=2`) into $[0, 7)^3$ gives `9` (`< 33`), because avoiding $0 \equiv 7$ wraparound clips the boundary by $(5/7)^d$.
3. **1D-Hyperplane Pisot-Weyl Slice on $\mathbb{Z}_7^d$ (`vals < W`):** Gives `18` ($d=3$), `71` ($d=4$), `186` ($d=5$) because $\psi(x_j)$ breaks at $0 \leftrightarrow 6$ and 1D slabs starve density.

### 2.2 Surviving Exact Definition (`Meyer-Rauzy7` Torus Cut-and-Project)
We construct the exact unimodular 3-letter **Rauzy-7 cubic Pisot substitution** (discovered directly among nonnegative $3\times 3$ matrices with characteristic polynomial $x^3 - 2x^2 - x + 1 = 0$):
$$\sigma_{\mathcal{R}_7}: \quad 0 \mapsto 1,\qquad 1 \mapsto 02,\qquad 2 \mapsto 022, \qquad M_{r_2} = \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 1 \\ 1 & 0 & 2 \end{pmatrix},$$
whose Perron root is $r_2 = 1 + 2\cos(2\pi/7) \approx 2.246980$ and whose contracting Galois conjugates $\lambda_2 \approx +0.554958, \lambda_3 \approx -0.801938$ define a 2D contracting internal plane $E_{\mathrm{int}} \cong \mathbb{R}^2$ and non-convex Rauzy-7 fractal tile $\mathcal{R}_7 \subset \mathbb{R}^2$.

To eliminate $(5/7)^d$ boundary clipping while keeping **zero** linear sublattice $L \le \mathbb{F}_7^p$ and **zero** `baseR5`:
1. Fix prime dimension $p \ge 7$ and a **multi-generator / circulant dense torus grid** $\Lambda_M = \{7 A^{-1} z \bmod 7 : z \in \mathbb{Z}^p\} \subset \mathbb{T}_7^p$ with $M = |\det A| > \vartheta^p$, $\gcd(M, 7) = 1$, and sparse continuous short-vector set $C = \{v \in \Lambda_M \setminus \{0\} : \|v\|_{\mathbb{T}_7,\infty} < 2\}$.
2. Map $\Lambda_M$ into internal torus $\mathbb{T}^m$ ($m \ge 2$) via an incommensurable dual map $\pi_{\mathrm{int}}: \Lambda_M \to \mathbb{T}^m$ (aligned by Rauzy-7 phases so $\pi_{\mathrm{int}}(C)$ avoids $W - W$), and define the strictly aperiodic Meyer subset
   $$S_{\mathcal{R}_7} = \left\{ \lfloor x \rfloor \bmod 7 \;:\; x \in \Lambda_M,\; \pi_{\mathrm{int}}(x) \in W \right\} \subset \mathbb{Z}_7^p,$$
   guaranteed edge-free in $C_7^{\boxtimes p}$ by [`continuous_torus7_exact_equivalence`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean#L519).

### 2.3 Solved Toy Anchors (`<10s` Verified)
- **$C_5^{\boxtimes 3}$ (linear cap $= 5$):** On $\Lambda_{37}$ (`M=37, r=2, |C|=6`), a 1-interval Bohr cut achieves **`8 > 5`**, and discrete floor selection inside $\Lambda_{37}$ hits **`10 = \alpha(C_5^{\boxtimes 3})`** (`100%` tight).
- **$C_5^{\boxtimes 5}$ (linear cap $= 25$):** On $\Lambda_{151}$ (`M=151, r=2, |C|=10`), a 1-interval Bohr cut achieves **`32 > 25`** (multi-interval `33`, floor MIS `37`).
- **$C_7^{\boxtimes 3}$ (`\alpha=33`):** On $\Lambda_{59}$ (`M=59, r=3, |C_{\mathrm{cont}}|=2`), 1-interval Bohr achieves **`27`** and exact CP-SAT on $\mathrm{Circ}(59, \{1, 5\})$ achieves **`30`** (`90.9%` of $\alpha(C_7^{\boxtimes 3})$).
- **$C_7^{\boxtimes 5}$ (`\alpha=367`):** Sparse circulant scan recovers $\det = 382$ (`[3,-1,0,-1,1]`) with `sum_p = 0.1725`, `avg_disc_deg = 0.19` (`37` floor edges $\to 355$ greedy / `367` pruned).

### 2.4 Single Lift Obstruction & Falsifiable Kill-Switch
- **Single Lift Obstruction (Brunn–Minkowski + `Wall 13/14` Multi-Generator Gap):**
  1) By Brunn–Minkowski, any **convex** window $W \subset \mathbb{T}^m$ obeys $\mathrm{vol}(W - W) \ge 2^m \mathrm{vol}(W)$ (capping 1-interval Bohr at $\le M/2$, observed at `27/59` and `32/151`). Clearing $> 3.25884^p$ from $M \approx (1.3\text{--}2.0)\cdot 3.32^p$ requires a **non-convex disconnected Rauzy-7 fractal window** $W$ (`\mathrm{vol}(W) > 0.5`) whose difference set $W - W$ forms pockets missing $\pi_{\mathrm{int}}(C)$.
  2) At $d \ge 6$, rank-1 Korobov (`Wall 13`), `2-gen` lattices (`37x37`, `61x67` failed `r_min >= 1.85`), and 1-parameter circulants (`d=6, M=1352` gave `sum_p = 2.243, r_min = 1.481`) do not concentrate $C$ cleanly. Thus Mechanism A only lifts if a **non-Korobov prime-$p$ lattice** ($p \ge 7$) aligns $C$ into a small dual Pisot cone.
- **Kill-Switch (A):** Prune Mechanism A immediately if for prime $p \in \{7, 11, 13\}$ no multi-generator lattice $\Lambda_M$ ($M \in [1.2\cdot 3.3^p, 2.5\cdot 3.3^p]$) concentrates its short-vector set $C$ onto a $\le 2$D Pisot subspace admitting a Rauzy-7/multi-interval window with $|S| > 3.258840066^p$, `maxF/M <= 0.72`, and `effMult < 4.0`.

---

## 3. Mechanism B — Prime-Dimension $p \in \{7, 11, 13, 17, 19, 23\}$ Non-Linear Galois-Trace & Orthogonal Coset-Switching Codes

### 3.1 Toy Falsifications Observed (`<10s` Python Probes)
We tested and pruned four naive nonlinear constructions:
1. **Random Quadratic Perturbations $A x + Q(x)$:** On $C_7^{\boxtimes 5}$ ($k=3 \to 2$, linear $A$ has `0` edges), random quadratics $Q$ exploded collisions from `0` to `693` edges (MIS `343 -> 141`).
2. **Naive Rank-1 Shifts on `graph(A)`:** At $d=8$ ($k=5 \to 3$, hill-climbed $A$ has `|B_bad| = 2`), adding $x_0 < 3$ or $x_0^3 \bmod 7$ on coordinate 0 broke `weak25 = 6` fragile directions, increasing edges from `33,614` to `38,416–112,161`.
3. **1D Hyperplane Shift-Table Switching `s[w*x]`:** Selecting `w` orthogonal to `8/13` fragile directions at $d=8$ and optimizing arbitrary shift tables `s[0..6]` via exact CP-SAT still capped at `3/7` slices (`7,203` pts vs target `12,721`), proving **Lemma B0 (`7`-Cycle Cap):** *any unshifted bad direction $\delta_0 \in B_{\mathrm{bad}}(A)$ induces disjoint $C_7$ cycles capping every linear-subspace subset at $\le \frac{3}{7} \cdot 7^k$ (`42.86%`).*
4. **Full-Rank Kerdock Matrix Differences & Random Rotating Lines:** When $\mathrm{rank}(A_1 - A_2) = p - k$, cross-edges scale as $3^p / 7^{p-k}$ (`13.55` edges/vertex at $p=13, k=7$); randomly rotating 7-lines in $C_7^4, C_7^5$ collapsed greedy packings from `84 -> 49` and `245 -> 77`. Also multiplicative powers in $\mathbb{F}_{7^5}^\times$ hit random Fubini degree `8.42` (greedy `171` on 600 powers).

### 3.2 Surviving Prime-$p$ Formulations (`Path B1` & `Path B2`)
Two genuinely distinct prime-$p$ structures escape `Walls 12–26` and the traps above:

- **Path B1 (Near-Exact $p=13$ `[13, 8]_7` / $p=23$ `[23, 14]_7` Multi-Coordinate Nonlinearly-Repaired Code):**
  Exploit the convergent `8/13` ($7^8 = 5,764,801$ vs `Wave26^{13} = 4,675,409 = 0.8110 * 7^8`, $\vartheta^{13} = 5,899,656$) and the cubic-residuosity identity $t \in \{0, \pm 1\} \iff t^3 \equiv t \pmod 7$ ($t^2 \in \{0,1\}$ vs non-edges $t^2 \in \{2,4\}$).
  1) Construct $A \in \mathbb{F}_7^{k \times (p-k)}$ minimizing $|B_{\mathrm{bad}}(A)| = |\{\delta \in \{0,\pm 1\}^k \setminus \{0\} : A\delta \in \{0,\pm 1\}^{p-k}\}|$. Even a 40-step hill-climb at $p=13, k=8\to 5$ already drops $|B_{\mathrm{bad}}(A)|$ from `~47` to **`14 / 3,280`** (`0.43%`), while **`2,934 / 3,280` (`89.5%`) of good $\delta$'s possess $\ge 2$ non-edge coordinates** (`[14, 332, 856, 1161, 749, 168]` for $0..5$ non-edge coords)!
  2) Because $89.5\%$ of directions have $\ge 2$ non-edge coordinates, apply a **multi-coordinate nonlinear switching map** $f(x) = A x + s(x) \in \mathbb{F}_7^{p-k}$ (breaking the `3/7` cycle cap on the `14` bad directions *without* using a single linear hyperplane `w * x`, keeping `maxF/M <= 0.72`). *(Note: Even $|B_{\mathrm{bad}}(A)| = 0$ is checked first as a structural benchmark, though prohibited as a pure linear code and likely blocked by Delsarte Lee-metric bounds.)*

- **Path B2 (Pure $\mathbb{Z}/p\mathbb{Z}$-Cyclic-Shift Nonlinear Orbit Code over $\mathbb{F}_{7^p}$ — Zero Linear Kernel $L$):**
  Identify $\mathbb{F}_7^p \cong \mathbb{F}_{7^p}$ via a normal basis so Frobenius $x \mapsto x^7$ acts as cyclic coordinate shift $\sigma$. Unlike Stage 12's `F_21` (`Wall 25`, which enforced $\times 2$ and collapsed to `3,111` at $d=7$), enforce **ONLY cyclic shift symmetry $\sigma$** (`|H| = p`) filtered by nonlinear Galois trace/cubic-residue shells (`Tr(x^3), Tr(x^{1+7^j})`), retaining `~99.33%` (`~116,860`) self-independent orbits in $C_7^{\boxtimes 7}$ with **zero** linear kernel $L$, zero `1D+2D` axis asymmetry (`effMult` isotropic across all $p$ axes), and zero `baseR5`.

### 3.3 Solved Toy Anchors (`<10s` Verified)
- **$C_5^{\boxtimes 5}$ (`\alpha = 55`, linear cap $= 25$, product cap $= 50$):**
  - Pure $\mathbb{Z}/5\mathbb{Z}$-cyclic-shift nonlinear orbits (`B2` toy) hit **`50`** ($2\times$ the linear cap $25$, exact CP-SAT on `550` self-indep orbits) with zero linear kernel.
  - Meanwhile, our X-ray of the `55`-point `v=(2,2,2,2,2)` witness (`11` cosets) measured **`maxF/M = 0.7333 > 0.72`** and **`1D+2D_AC = 3.9976%`**, confirming empirically why 1D linear cosets fail the `maxF/M <= 0.72` spectral gate even when optimal!
- **Toy $d=8, k=5 \to 3$ (`7^5 = 16,807` vs `12,721 = 75.69%` of $7^5$):**
  - Hill-climb reduced `|B_bad|` to **`2 / 121`** (`bad_d = {[1,1,1,0,0], [1,6,0,0,6]}`), cleanly modeling the exact `[13, 8]_7` tradeoff (`14 / 3,280`, target `81.10%` of $7^8$) at 340$\times$ smaller scale.

### 3.4 Single Lift Obstructions & Falsifiable Kill-Switches
- **Single Lift Obstruction (`Path B1`):** Lifting past `Lemma B0` (`3/7 = 42.86%`) to `> 81.10%` at $p=13$ (or `> 75.69%` in toy $d=8$) requires a nonlinear switching function $s(x)$ whose discrete derivatives $s(x+\delta) - s(x)$ break all $7$-cycles in $B_{\mathrm{bad}}(A)$ while keeping collisions across the `332` weight-1 fragile directions below `18.9%` of $\mathbb{F}_7^8$ (`maxF/M <= 0.72`).
- **Single Lift Obstruction (`Path B2`):** In $C_5^5$, pure $\mathbb{Z}/5\mathbb{Z}$ cyclic symmetry capped at `50 < 55` (`-9.1%`); thus in $C_7^{\boxtimes 7}$, pure $\mathbb{Z}/7\mathbb{Z}$-invariance must clear `3,904` (`+5.9%` above `3,686`) without hitting the same cyclic-symmetry ceiling.
- **Kill-Switch (B):**
  - *B1:* Prune immediately if at toy $d=8$ ($k=5\to 3$, `|B_bad|=2`) multi-coordinate nonlinear switching + CP-SAT cannot lift `|I|` past `12,721` (`75.69%`), OR if at $p=13$ ($k=8\to 5$) Delsarte/Lee bounds or switching conflicts cap `|I| <= 4,675,409` (`maxF/M > 0.72`).
  - *B2:* Prune immediately if pure $\mathbb{Z}/7\mathbb{Z}$-orbit MIS in $C_7^{\boxtimes 7}$ stays `< 3,904` (`< 558` orbits) or breaks `maxF/M <= 0.72` / `effMult < 4.0`.

---

## 4. Mechanism C — Topological Observer Shear Synthesis (`#245` Starling Dynamics $\times$ Mechanisms A & B)

In our `<5s` toy probe of naive **Starling 7-NN metric repulsion** in $\mathbb{T}_7^d$, repelling only the 7 nearest topological neighbors jammed immediately at `min_Linf = 1.6167` ($d=2$), `1.2481` ($d=3$), and `1.1797` ($d=4$), because $C_7^{\boxtimes d}$ has $3^d - 1 \gg 7$ close neighbors in $d \ge 2$. The mathematically faithful translation of `#245` (`k = 7 > 6` topological flock shear) to $C_7^{\boxtimes p}$ is **co-moving rank/phase frame selection** rather than truncated nearest-neighbor repulsion:
- Combine **Path B2** ($\mathbb{Z}/p\mathbb{Z}$-cyclic-invariant prime coordinates, eliminating `5+(d-5)` axis asymmetry so `1D+2D` bleed $\to 0$, `effMult < 4.0`) with **Mechanism A** (`Rauzy-7` Pisot continuous-phase displacement in $\mathbb{T}_7^p$ mapped via `continuous_torus7_exact_equivalence`, breaking `maxF/M > 0.72` hyperplane Bragg spikes).
- **Recommended Vertical Toy-to-Target Priority for Round 2:** Test **Path B1** (`d=8` toy $\to$ `p=13`, `[13, 8]_7` nonlinear repair of `|B_bad|=2 -> 14`) and **Path B2** ($\mathbb{Z}/7\mathbb{Z}$-cyclic `p=7` vs `C_5^5` `50/55` obstruction), while keeping **Mechanism A (`Meyer-Rauzy7` multi-generator torus cut)** ready only if a non-Korobov prime-$p$ lattice clusters $C$ onto a 2D Pisot dual cone.
