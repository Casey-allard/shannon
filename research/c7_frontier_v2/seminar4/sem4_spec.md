# Seminar 4 Specification (`[sem4-spec]`): 70-Year Structural Anatomy & 6-Axiom Framework Blueprint for $\Theta(C_7)$

**Author:** `synthesis-redteam` (First-Principles Socratic Red-Team & Framework Architect)  
**Target Window:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); complement `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`; `Theta(C_7 ⊠ C_7^c) = 7`.  
**Mode:** 100% Pure First-Principles Mathematics & Framework Invention (**Zero Code in Seminar 4**).

---

## PART I — 70-Year Historical-Structural Anatomy: Why Every Classical Era Stalled on $C_7$

Seven decades of attacks on $\Theta(C_7)$ partition cleanly into **four obstruction epochs** corresponding directly to **Walls 1–13**:

1. **Epoch I — Combinatorial / Packing / Zerosumfree Bounds (Shannon 1956, Rosenfeld 1967, $\bar{\chi}_f$ — Wall 3):**
   - Established $\alpha(G) \le \Theta(G) \le \bar{\chi}_f(G)$ (`3 <= Theta(C_7) <= 3.5`) and $\Theta(C_5) \ge \sqrt{5}$.
   - **Exact Failure Mechanism:** Purely nonnegative / tropical / Boolean relaxations lack signed or complex destructive phase cancellation, so they cannot distinguish odd $C_7$ from a half-shifted continuous cycle (`7/2 = 3.5`).

2. **Epoch II — Hilbert-Space, Conic & Quantum-Information Relaxations (Lovász 1979 $\vartheta$, Schrijver $\vartheta'$, Lasserre/SOS, NPA, Entanglement/PPT/SEP/DPS — Walls 1, 6, 7, 11):**
   - Lovász's 3D Euclidean umbrella broke odd-parity on $C_5$ ($\vartheta(C_5) = \sqrt{5}$) and lowered $C_7$ to $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672074$.
   - **Exact Failure Mechanism:** Every $\otimes$-closed **convex** cone family $\mathrm{PSD}_n \subseteq \mathcal{K}_n \subseteq \mathrm{COP}_n$ — including Lasserre/SOS, NPA, `SEP`/`DPS-inf`, and non-spectrahedral hyperbolicity cones (`095`, `UB-AC3`) — satisfies $\Theta \le \Phi_{\mathcal{K}} \le \vartheta$ universally. Because $7 = \Theta(C_7 \boxtimes C_7^c) \le \Phi_{\mathcal{K}}(C_7)\Phi_{\mathcal{K}}(C_7^c) \le \vartheta(C_7)\vartheta(C_7^c) = 7$, **no submultiplicative refinement of $\vartheta$ can ever beat $\vartheta(C_7)$ (`W32.3` Anti-Domination Lock)**. Meanwhile, smooth simplex relaxations hit positive-Gram exponential flatness (`Wall 6`), indefinite $k$-loop 3-wave/Muirhead instability (`Wall 7`), and subset-entropy swamping unless flavor $p \gg d(1.3057)^d$ (`Wall 11: F-UB0`).
   - **The Unique $C_7$ Singularity vs. $\{C_5, C_7^c, C_7 \boxtimes C_7^c\}$:** $C_7$ is the **unique** member of $\{C_5, C_7, C_7^c, C_7 \boxtimes C_7^c\}$ possessing ALL THREE non-Lovász anomalies simultaneously: (i) a **sub-unit live band** $\lambda_{\pm 2} = 4\sin^2(\pi/7) = 0.75302 < 1$, (ii) a **positive $>1$ Galois conjugate** $\beta_2 = 2.24698 > 1$ forbidding $v_I^{(0)}(x)=1\ \forall x\notin I$, and (iii) an **extensive Fischer threshold** $\beta_0^{-2} = 3.24698 < \Theta(C_7)$. All three turn **OFF** identically on $C_5$, $C_7^c$ ($c_2^2+c_3\equiv 1$), and $C_7\boxtimes C_7^c$ ($v_{I_{\mathrm{diag}}}\equiv 1$, $g_{\min}^{-2}=25.49\gg 7$).

3. **Epoch III — Field-Linear Rank & Asymptotic Spectrum Theory (Haemers 1979 $\operatorname{minrk}_{\mathbb{F}}$, Strassen 1988, Zuiddam 2018 $\Delta(\mathcal{G})$ — Walls 2, 11):**
   - Zuiddam's Strassen-duality theorem proves $\Theta(G) = \min_{\Phi \in \Delta(\mathcal{G})} \Phi(G)$ over the asymptotic spectrum $\Delta(\mathcal{G})$ ($\sqcup$-additive, $\boxtimes$-multiplicative, co-homomorphism-monotone, $\Phi(K_1)=1$).
   - **Exact Failure Mechanism:** Every *explicitly known* point of $\Delta(\mathcal{G})$ comes from conic PSD geometry ($\vartheta = 3.317667$), fractional cover ($\bar{\chi}_f = 3.5$), or field-linear/multilinear rank ($\operatorname{minrk}_{\mathbb{F}}$, fractional Haemers, projective rank $\xi_f$, Crofton/partition/slice rank — all $\ge 3.5$ or $\ge \vartheta$ on $C_7$, `Wall 2`). If $\Theta(C_7) < \vartheta(C_7)$, there **MUST** exist a genuinely **nonlinear, $\mathrm{PSD}$-incomparable** spectral point $\Phi \in \Delta(\mathcal{G})$ placing $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$!

4. **Epoch IV — Finite-$d$ Packing, Quasicrystal & Port-Substitution Lower Bounds (BMRR 1971 `108`, Polak–Schrijver 2019 `367`, BPZ/Tandon `Wave25Lower = 3.258839` — Walls 4, 5, 8, 9, 10, 12, 13):**
   - Exact torus equivalence $\alpha_{\mathrm{open}\text{-}2}(\mathbb{T}_7^d) = \alpha(C_7^{\boxtimes d})$ ($\forall d \ge 1$) identifies $\Theta(C_7)$ with $L_\infty$ unit-cube packing on the incommensurate odd-7 torus.
   - **Exact Failure Mechanism:** Local search/flows jam (`Walls 4, 8`); quotients and balanced co-graphs invert efficiency (`Walls 5, 9`); `B_5` ($7^5+1 = 44\times 382$, `sum_p = 0.1725`) is a singular rank-1 Korobov resonance with no $d \in \{6, 7, 8\}$ 1-/2-coset or GPU superfluid twin (`Walls 10, 13`); and `Wave25Lower.lean`'s `baseR5` ($b=8$ on $C_5 + \text{leaf}$, ceiling `3.25932`) is sealed inside $C_7^{\boxtimes 5}$ by shared-$S_1$ stabilizer alignment (`|Stab|=40`), the `>= 106` v/port shadow-quantum wall, `5.31`-covering annihilation, $q=3$ binary-rounding pigeonhole, and $\mathbb{Z}_2$-gauge bulk conservation (`Wall 12`).

---

## PART II — Exact 6-Axiom Framework Specification (Necessary & Sufficient Blueprint)

Every Round 1 framework proposal (`[sem4-r1]`) MUST explicitly map its components against **Axioms F1–F6**, distinguishing **(i) components already satisfied by existing mathematics/physics**, **(ii) components that fail**, and **(iii) the exact new mathematical object invented to close the gap**:

1. **Axiom F1 (Odd-Cycle Phase / Topological Cancellation — Escaping Wall 3):**
   Must possess genuine signed, complex, non-abelian, or topological odd-period interference (e.g., balanced ternary $\{-1,0,+1\}$ cancellation, $A_{\mathrm{alt}}$ odd-period inverse, symplectic/Ricci curvature, octonion/`Cl(0,6)` phases, or Kuramoto frustration) strictly beating $\bar{\chi}_f(C_{2k+1}) = k+\frac{1}{2}$ while remaining exact on even cycles ($\Theta(C_6)=3$).

2. **Axiom F2 (`W32.3` Anti-Domination & $\mathrm{PSD}$-Incomparability — Option A Escaping Walls 1, 2, 11):**
   Every Option A upper-bound / exact theory MUST explicitly live in one of two provably disjoint branches:
   - **Branch A-I (Route I — $\mathrm{PSD}$-Incomparable $\Phi \in \Delta(\mathcal{G})$):** Sound ($\alpha \le \Phi$), $\boxtimes$-submultiplicative, preserves **$\Phi(C_5) = \sqrt{5}$**, and **deliberately sacrifices tightness on $C_7^c$** so that **$\Phi(C_7^c) \in (2.109916264,\; \sqrt{5}]$** (impossible for any $\otimes$-closed convex super-PSD cone `UB-AC3` or linear rank `Wall 2`).
   - **Branch A-II (Route II — $C_7$-Specific Supermultiplicative Obstruction):** Directly exploits $\Theta(C_7)\Theta(C_7^c) < \Theta(C_7 \boxtimes C_7^c) = 7$ on $C_7^{\boxtimes d}$, vanishing identically on **all three** of $\{C_5, C_7^c, C_7 \boxtimes C_7^c\}$ and activating uniquely on $C_7$.

3. **Axiom F3 (Rate-Scale Multi-Coordinate Coupling at $\rho = e^{-\eta d} \to 0$ — Escaping Walls 6, 7, 11):**
   Must remain **exponentially sensitive** in the entire open gap $\eta = \frac{1}{d}\ln(\vartheta^d/|I|) \in (0, 0.01789)$, avoiding: (i) subset-sum entropy swamping (`F-UB0`), (ii) additive $(1-\rho)$ blindness & $O(1/d)$ vanishing local deviations (`Catch AC-S3-3`), (iii) single-vertex Kraft slack (`0.36463 > 0.30977` in `UB-SR1`), and (iv) smooth continuous-simplex $\Delta$ instabilities (`Wall 7`). Under `UB-SR1`, closing the gap requires a genuinely **multi-coordinate** equivocation contraction $\frac{1}{d}H(X \mid Y) \le 0.309771 - \eta$ when $Y = X + \Delta$ is near-uniform.

4. **Axiom F4 (Exact Tensor / Renormalization / Flow Law Across $d \to \infty$):**
   Must supply an exact scale-transport law across $G^{\boxtimes d}$ (e.g., mean-width/curvature/catalyst tensor monotonicity, polar-product symplectic capacity on $\mathrm{TH}(G^{\boxtimes d}) \times \mathrm{TH}((G^c)^{\boxtimes d})$, Perelman-style $\mathcal{W}$-entropy monotone under metric/scale flow, profinite $7$-adic / Rauzy self-similarity, or non-associative/ternary spectral composition) whose $d \to \infty$ fixed point does NOT degenerate back to $\vartheta(C_7)$ or $\bar{\chi}_f(C_7)$.

5. **Axiom F5 (Constructive Escape Beyond $B_5$ & Beyond `S2` Bulk Conservation — Option B Escaping Walls 4, 5, 8, 9, 10, 12, 13):**
   Every Option B lower-bound framework targeting $> 3.2588391806$ MUST explicitly bypass **both** Wall 12 and Wall 13 via:
   - **Branch B1 ($d \ge 9$ Arithmetic/Geometric/Fractal Resonances):** Exploiting $7^d \pm 1$ arithmetic, cyclotomic/non-rank-1 Bragg stars, 9D Borsuk rank-1 projectors, bell-tone phase lattices, or Rauzy IFS fractals — noting that required $\vartheta$-efficiency drops monotonically as $(3.258839/3.317667)^d = 0.98227^d$ (`85.1%` at $d=9$, `83.6%` at $d=10$, `80.7%` at $d=12$, far below `ref367`'s `91.31%`!); OR
   - **Branch B2 (Non-`S2` Higher-Arity / Asymmetric Dynamical Codes):** Breaking Wall 12's $S2$ bulk-pairing conservation law $B' + \sum H_c' = a^2 + b^2 - 2(1-f)bD$ via genuinely non-`S2` ($k \ge 4$) codes, asymmetric `HetGao`, or reversible cellular-automaton (`CA-184`) defect transport on `zsym0_M2_2+8` / `zsym2` (`\vartheta' = 3.25966–3.26002`), paired cleanly with RTX 4090 `XOR+POPCOUNT` compute where applicable.

6. **Axiom F6 (The 5-Graph Blackboard Calibration & Falsifiability Gate):**
   Before proposing any Stage 6 code, every candidate framework MUST explicitly pass:
   1. **$C_5$ check:** $\le \sqrt{5}$ (UB) or recovers $I_5$ (LB);
   2. **$C_6$ check:** exact $\Theta(C_6) = 3$;
   3. **$C_7^c$ & $C_7 \boxtimes C_7^c$ check (`W32.3`):** Route I puts $\Phi(C_7^c) \in (2.109916, \sqrt{5}]$; Route II turns off identically on $C_7^c$ and $C_7 \boxtimes C_7^c$;
   4. **$d = 1..8$ ground-truth check:** consistent with `3, 10, 33, 108, 367, 1109, 3686, 12127` and $\alpha_{\mathrm{open}\text{-}2}(\mathbb{T}_7^d) = \alpha(C_7^{\boxtimes d})$;
   5. **Crisp Component Map & 1-Line Kill-Switch:** Explicitly states what existing theory supplies, what new primitive is invented, and the exact blackboard counterexample or Stage 6 kill-switch that refutes it.
