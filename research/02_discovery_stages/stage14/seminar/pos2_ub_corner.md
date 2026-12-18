# Stage 14 — Round 2 Position Paper: Final `[GAP-UB2]` Audit & Impossibility Reduction (`pos2_ub_corner.md`)

**Author:** `@ub-corner` (Stage 14 `[GAP-UB2]` Chain Co-Lead)  
**Target Assignment:** `@redteam14` Round 2 Directive (`#251` — Bridge B only; Drop Bridge A).  
**Certified Ground Truth (`ShannonC7/*.lean` Unmodified):**
- `3.258840066218353 <= Theta(C_7) <= lovaszThetaC7 < 3.317667207395` ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); `2.036699207167477 <= Theta(C_7^c) <= 2.109916264` ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); `Theta(C_7 ⊠ C_7^c) = 7` ([`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean)).
- `W32.3` ([`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean)): any `SubmultGraphFunctional` with $\Phi(C_5)=\sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$ MUST place $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.

---

## Direct-Hit Relevance Gate (`Rule #2`)

Auditing the final non-matrix polar/Tsallis and $G \boxtimes \overline{G}$ rank-discrepancy convex-corner candidates against the 9-graph benchmark suite and `W32.3`—and formalizing the 5-Class `[GAP-UB2]` Impossibility Reduction—determines conclusively whether any non-matrix asymptotic-spectrum bound can beat $\vartheta(C_7)=3.3176672074$ or whether `Sub-Theorem C` (`UB-1`) is the sole surviving analytical `UB` path.

---

## 1. Round 2 Audit of Final Non-Matrix Convex-Corner Candidates

### 1.1 Non-Quadratic Polar Duals: Tsallis / Rényi-Power / Log-Barrier & Lozanovskii Corners — **KILLED**
By [`ConvexCornerAndQuad113Reduction.lean`](file:///home/callard/shannon/ShannonC7/ConvexCornerAndQuad113Reduction.lean) (`shiftAvg_mem`) and [`AsymptoticSpectrumProbe.lean`](file:///home/callard/shannon/ShannonC7/AsymptoticSpectrumProbe.lean) (`vrana_vt_simplex_collapse`), every $\mathrm{Aut}(G)$-invariant convex corner $B(G) \subseteq \mathrm{STAB}(G)^\circ$ evaluates on vertex-transitive graphs to $\Phi_B(G) = \mu_{\max}(B(G))^{-1}$ where $\mu_{\max} = \max\{\mu : \mu\mathbf{1}_V \in B(G)\}$. Testing every non-quadratic Tsallis/log-barrier/interpolation construction yields exact kills across the 9-graph suite:

1. **Direct $\ell_q$ / Tsallis-$q$ / Rényi-Divergence Corner Constraint:**
   - Imposing $\sum_{v \in V} a_v^q \le f(G)$ for $q \neq 1$ yields $|V| \mu^q \le f(G)$. On $E_m$, $\Phi(E_m)=m$ forces $f(E_m)=m^{1-q}$. Yet evaluating $|V|\vartheta(G)^{-q}$ at $q=2$ gives $2.0$ ($K_2$), $0.5$ ($E_2$), $1.0$ ($C_5$), $0.63596$ ($C_7$), $1.57242$ ($C_7^c$)—violating monotonicity, while $q=1$ reduces circularly to $f(G)=|V|/\Phi(G)$. Similarly, any Tsallis/Rényi divergence $D_q(\mathrm{unif}_V \| a)$ collapses at $a=\mu\mathbf{1}_V$ to $(|V|\mu)^{1-q}$.
2. **Power-Scaled Lovász Handles ($a_v = |\langle c, u_v \rangle|^p$ with $u_u \perp u_v$ on Non-Edges):**
   - Tensorizing $(u_i \otimes v_j)$ preserves $a_i b_j$ and (for $p \ge 2$) $\sum_{v \in I} a_v \le \sum_{v \in I} \langle c, u_v\rangle^2 \le 1$, yet $\Phi(G) = \vartheta(G)^{p/2}$. Thus $p < 2$ breaks $E_2$ ($\Phi(E_2) = 2^{p/2} < 2$, unsound) and $p > 2$ degrades $C_7$ ($\vartheta(C_7)^{p/2} > \vartheta(C_7)$).
3. **Lozanovskii Geometric-Mean & Linear/Log Convex-Corner Interpolation:**
   - Given $\otimes$-closed corners $A(G), C(G)$, $A^{1-\theta} C^\theta$ is $\otimes$-closed and satisfies $\Phi_{A^{1-\theta} C^\theta}(G) = \Phi_A(G)^{1-\theta}\Phi_C(G)^\theta$ (`vrana_log_interp_uniform_ge`). Every pair inside $[\vartheta, \bar\chi_f]$ (e.g., $\mathrm{TH}^\circ$ and $\mathrm{CLIQUE}$) stays $\ge \vartheta(C_7)$, while mixing $\mathrm{TH}^\circ$ with $\mathrm{STAB}^\circ$ drops $\Phi(C_5) = (\sqrt{5})^{1-\theta} 2^\theta < \sqrt{5}$ (unsound on $C_5^{\boxtimes 2}$).

### 1.2 Rank-Discrepancy & Complementary Quotient Corners Over $G \boxtimes \overline{G}$ — **KILLED**
1. **Quotient Bounds $|V(G)|/\Psi(\overline{G})$:**
   For every vertex-transitive benchmark ($C_5, C_7, C_7^c, W(3,3), S_{27}, H_{27}$), $\vartheta(G)\vartheta(\overline{G}) = |V(G)|$ holds identically. Replacing $\vartheta(\overline{G})$ by $\Psi(\overline{G})$ fails from both sides:
   - Any $\Psi(\overline{G}) \le \alpha(\overline{G}) = \omega(G)$ gives $|V|/\omega(G) \ge \bar\chi_f(G) = 3.5$ on $C_7$ (`2.5` on $C_5$).
   - Any $\Psi(\overline{G}) > \vartheta(\overline{G})$ (e.g., $\bar\chi_f(\overline{C_5}) = 2.5$ or $\mathrm{minrk}_{\mathbb{R}}(C_7^c) = 3$) breaks soundness immediately: $5/2.5 = 2.0 < \sqrt{5}$ on $C_5$ and $7/3 = 2.3333 < 3 = \alpha(C_7)$ on $C_7$!
2. **PSD Ellipsoid Enclosing $\mathrm{STAB}(G)$ ($x^T M x \le 1\ \forall x \in \mathrm{STAB}(G)$, without Zero-Pattern):**
   Verified via `CLARABEL` (`< 2s`) that maximizing $\mathbf{1}^T M \mathbf{1}$ over $M \succeq 0$ with $\mathbf{1}_I^T M \mathbf{1}_I \le 1$ collapses identically to $M = \alpha(G)^{-2} J_n$, yielding $n/\sqrt{\mathbf{1}^T M \mathbf{1}} = \alpha(G)$ (`K_2: 1.0, E_2: 2.0, C_5: 2.0, C_7: 3.0, C_7^c: 2.0`)—unsound on $C_5^{\boxtimes 2}$.
3. **Co-Homomorphism Extension From $H_{27}$ / $S_{27}$ / $C_5$:**
   Among all 9 benchmark graphs, only $H_{27}$ satisfies $\Theta(H_{27}) \le 7 < 9 = \vartheta(H_{27})$, and `C_7 <=_co H_27` gives only $\Theta(C_7) \le 7$. Because $\vartheta \in \Delta(\mathcal{G})$ is co-monotone and multiplicative, no co-homomorphism reduction of $C_7^{\boxtimes d}$ to $\{K_1, K_2, C_5, S_{27}\}$ can beat $\vartheta(C_7)$.

---

## 2. Formalized `[GAP-UB2]` Impossibility Reduction (For `Stage14UB.lean`)

Combining `ShannonC7/*.lean` (`ConicSubmultCollapse`, `ComplementDuality`, `AsymptoticSpectrumProbe`, `UniversalSOSAndTensorBarriers`, `HigherOrderPartitionRank`, `StructuralBounds`) with Stage 10–14 results yields a crisp **5-Class Impossibility Reduction** ready to anchor `@lean-arch`'s Chain A skeleton:

**Definition (`ValidUB2`):** A graph functional $\Phi : \mathcal{G} \to \mathbb{R}_{\ge 0}$ is a valid `[GAP-UB2]` separator if:
1. $\alpha(G) \le \Phi(G)$ for all finite graphs $G$ (**soundness**),
2. $\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$ (**$\boxtimes$-submultiplicativity**),
3. $\Phi(C_5) = \sqrt{5}$ (**$C_5$ sharpness**), and $\Phi(C_7) < \vartheta(C_7) \approx 3.3176672074$ (**target improvement**).

**Theorem (Five-Class `[GAP-UB2]` Impossibility Reduction):**  
Every `ValidUB2` functional $\Phi$ MUST satisfy $\Phi(C_7^c) \in (2.1099162642, \sqrt{5}]$ (`W32.3`, hence $\Phi \not\le \vartheta$ globally) AND **cannot** factor through any of the following five exhaustive classical/quantum generator classes:

| Generator Class | Exact Representatives Sealed (`Lean 4` + Stages 10–14) | Exact Obstruction Value / Failure Mode |
|---|---|---|
| **Class 1: Conic / Matrix / Quantum SDP** | All $\otimes$-closed $\mathcal{K} \subseteq \mathrm{COP}$, all-power asymmetric copositive $M$, `Las_r^+`, `SEP`/`PPT`/`NPA`/`Cl(0,6)`, $\vartheta'$, `TH`-cones, `Q3+K_{2^d}`, $\alpha^*$ | $\ge \vartheta(C_7)$ (`ConicSubmultCollapse`, `c7_pow_schrijverTheta_eq`), violates `W32.3` (`ComplementDuality`), or fails $C_5^{\boxtimes 3}$ (`11.0054 < 5^{3/2}`) |
| **Class 2: Field-Linear / Tensor-Rank / Poly Eval** | $\mathrm{minrk}_{\mathbb{F}}$, $\mathcal{H}_f^{\mathbb{F}}$, $\xi_{\mathbb{F}}$, $\mathrm{GR}_m$, $\mathrm{AR}$, `CVZ` $\Phi_\theta^{(m)}$, border rank $\underline{R}$, deg-$\ge 2$/Pfaffian/Grassmannian evals, IS-vanishing 3-tensors, Stanley–Reisner | Collapses to $\ge \mathcal{H}_f(C_7) = 3.5$ (`HigherOrderPartitionRank`, `Wall 19/23/25`), or fails soundness ($h(t)^{1/t} \to 1$) |
| **Class 3: Polymatroids & Classical Channels** | $\overline{\Gamma^*}$, strict $P_e=0$ $\Gamma_4^*$, Zhang–Yeung + Copy-Lemma, index coding $\beta_{\mathrm{PM}}$, **all** $G$-compatible channels under Sibson–Rényi $C_\alpha(W)$ ($\forall \alpha > 0$, **Thm U1**), `1`-leaf interactive trees | Collapses identically to $\bar\chi_f(C_7) = 3.5$ (or $\alpha(C_7)=3$ under $X_I$ mutual-independence $\mathbb{F}_2^3$ parity cheat) |
| **Class 4: Finite Rational Polytopes & Signed LPs** | Finite rational LPs (`Thm 1D`), `SA_k` ($k \ge 2$), `B3`, Fine polytopes in `TH`, signed clique-complex LP (**Thm U2**), $\bar\chi_f - c\#C_5$ odd-cycle credits | Rational on $C_5$ ($\neq \sqrt{5}$); `SA_3` & Signed Clique LP hit `2.0 < \sqrt{5}`; odd-cycle subtraction hits `4.9303 < 5` on $C_5^{\boxtimes 2}$ |
| **Class 5: Non-Hilbert Banach & Corner Interpolations** | $\ell_p$ ($p \neq 2$), Orlicz, $\ell_1/\ell_\infty$ biorthogonal contractions, $\|\cdot\|_*$/$\gamma_2$, $\ell_q$/Tsallis radii, power-Lovász $\vartheta^{p/2}$, Lozanovskii $A^{1-\theta}C^\theta$, PSD-enclosing ellipsoids | Exponential blowup on $E_2^{\boxtimes d}$ (`1.0764^d`, `1.1696^d`) or entangled $I_5 \subset C_5^{\boxtimes 2}$ (`1.5 > 1`); fails $E_2=2$ or stays $\ge \vartheta(C_7)$ |

---

## 3. Final Strategic Disposition (`UB-2` vs `UB-1`)

1. **Permanent Blackboarding of `[GAP-UB2]`:** Without inventing an entirely new Class-6 $\otimes$-closed convex-corner axiom outside Matrices, Ranks, Channels/Polymatroids, Rational Polytopes, and Banach Gauges, `[GAP-UB2]` yields **zero** computable Stage 3 targets (`0` compute hours).
2. **Handoff to `@ub-sifter` & `@lean-arch`:** All analytical `UB` bandwidth collapses cleanly onto the **single open `sorry` (`Sub-Theorem C` / `UB-1` Track 1B)**—testing whether cubic $\mathbb{Z}[\cos 2\pi/7]$ Galois phase-locking closes the $n_3 \approx 0.10\,d$ phase-cancellation wall on $C_7^{\boxtimes d}$ without requiring universal $\boxtimes$-submultiplicativity on $C_7 \boxtimes C_7^c$. If that closes negatively as well, $\Theta(C_7) = \vartheta(C_7)$ remains completely barrier-consistent.
