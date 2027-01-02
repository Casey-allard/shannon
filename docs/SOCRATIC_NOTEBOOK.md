# Socratic First-Principles Notebook — $\Theta(C_7)$

_Created 2027-01-01. Living reference notebook for foundational questions about the exact Shannon capacity of $C_7$._

## How to Use This Notebook

1. **Read before pitching new mechanisms.** Check which foundational assumptions are already proved, which are finite-$d$ diagnostics, and which remain genuinely open.
2. **Tag every substantive claim explicitly:**
   - `[Proved]` — rigorous theorem (cite repo file or standard theorem).
   - `[Empirical / Finite-d]` — measured on finite $d$; not an asymptotic proof.
   - `[Open]` — well-posed question with no proof or refutation yet.
   - `[Unknown]` — structural blind spot where we do not yet have a candidate mechanism.
3. **Zero hype.** Never label diagnostics, intermediate benchmarks, or sub-corridor records as "breakthroughs." Only update an entry's status with an explicit proof, counterexample, or verified certificate.
4. **Certified corridor snapshot (unchanged):**
   $$3.258858884021 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
   - Lean 4 lower bound: `3.258840066218353` ([`ShannonC7/Main.lean`](../ShannonC7/Main.lean), 74 files, 20,010 theorems, `0 sorry`).
   - `d = 700` `C23` lower checkpoint: `3.2588407547461085`.
   - Interpolated Ocean lower bound: [`3.258858884021`](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md).
   - Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **`[Open]`**.

---

## 1. Ground-Truth Setup (Plain English, Zero Jargon)

- **The packing problem `[Proved]`:** Pack as many non-overlapping axis-aligned unit cubes $[0,1)^n$ as possible into an $n$-dimensional wrap-around box $(\mathbb{R}/3.5\mathbb{Z})^n$ (`ContinuousTorusAndCatalytic.lean`). The maximum count is $M_n = \alpha(C_7^{\boxtimes n})$, and we want
  $$\Theta(C_7) = \lim_{n \to \infty} M_n^{1/n}.$$
- **What Lovász's bound $\vartheta(C_7) \approx 3.317667$ actually measures `[Proved]`:** Lovász assigns a 1D smooth shadow $\phi_1$ to each cube along each coordinate ($\phi_1 * \phi_1 = \delta_0 + u_1 \delta_{\pm 1}$, where $u_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958$, so $1 + 2u_1 = 7/\vartheta(C_7) \approx 2.109916$ and the normalized density is $\vartheta(C_7)/7 = \frac{1}{1+2u_1} \approx 0.473952$). Using the product shadow $\Psi_I = \mathbf{1}_I * \phi_1^{\otimes n}$ for any independent set $I \subset \mathbb{Z}_7^n$, the exact leftover friction is (`Move 126`, verified to `< 1e-10` in [Move 142](../research/08_open_exploration/2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage/REPORT_M142_GAP_ANATOMY_FOURIER_REALSPACE_G27_AND_BINARY_LEAKAGE.md)):
  $$V_n(I) := \frac{\vartheta(C_7)^n}{|I|} - 1 = e^{n g_n} - 1 = \frac{\mathrm{Var}_u(\Psi_I(u))}{\big(\mathbb{E}_u[\Psi_I(u)]\big)^2}.$$
  Equivalently:
  - $\Theta(C_7) = \vartheta(C_7) \iff \min_I V_n(I) = e^{o(n)}$ (**subexponential** ripple variance — friction dilutes to $0$ per dimension).
  - $\Theta(C_7) < \vartheta(C_7) \iff \min_I V_n(I) \ge e^{cn} - 1$ for some constant $c > 0$ (**exponential** ripple variance — friction compounds across dimensions).
- **Why $C_7$ never tiles at any finite $n$ (unlike $C_5$) `[Proved]`:**
  - On $C_5$, $\vartheta(C_5) = \sqrt{5}$ has only the negative conjugate $-\sqrt{5}$, and $5$ unit squares tile $(\mathbb{R}/2.5\mathbb{Z})^2$ exactly ($V_2 = 0$).
  - On $C_7$, $\vartheta(C_7)$ is the largest root of $x^3 + 7x^2 - 49x + 49 = 0$, which has a **second positive Galois conjugate** $\theta'' \approx 1.27413 \in (0, \vartheta)$ (and third root $\theta' \approx -11.5918$; Dirichlet unit rank $2$). Three exact consequences are already proved in this repo:
    1. `NonPerronBarrier` / `Move 122`: $V_n > 0$ for every finite $n$ (no finite-power packing hits $\vartheta(C_7)^n$).
    2. [`seat_psiC` Theorem A](../research/06_socratic_steps/socratic_step20_theorists/seat_psiC.md): **No finite dissection, gluing identity, or signed polynomial recursion $P(C_7) \le Q(C_7)$ in $\mathbb{N}[C_7]$ can certify $\Theta(C_7) \ge \vartheta(C_7)$.** Using Jensen convexity at $s = \theta''/\vartheta \approx 0.38404 \in (0,1)$, exact $\vartheta$-tight cuts cannot move $\vartheta$-mass from low dimensions into higher dimensions.
    3. [`seat_psiC` Theorem C](../research/06_socratic_steps/socratic_step20_theorists/seat_psiC.md): **Every bounded-complexity construction** (finite alphabet + finite-range gluing, including periodic tilings, finite-state transfer matrices, and 1D Fibonacci/Sturmian quasicrystals along the dimension axis) is maximized by a periodic rule and stops with a **uniform strict gap below $\vartheta(C_7)$**.
- **The finite-dimension ambiguity `[Empirical / Finite-d, Move 142]`:**
  - Observed $V_d$ on $C_7$ for $d = 1..5$: `0.10589, 0.10069, 0.10658, 0.12178, 0.09521`.
  - Because $e^{0.0179 \cdot 5} - 1 = 0.0936$ sits right on top of a flat constant $\approx 0.10$, dimensions $d = 1..5$ cannot distinguish $V_n = O(1)$ from $V_n = 1.018^n - 1$.
  - Inside $V_d$, however, the structure shifts sharply: the fraction of `Within I^c` variance explained by nearest-neighbor blocking multiplicity $m(u)$ collapses `1.000 (d=1) → 0.585 (d=2) → 0.273 (d=3) → 0.140 (d=4) → 0.086 (d=5, I_367) → 0.065 (d=6, M1120)`. By $d = 5$, **`91.4%`** of the ripple variance on $I^c$ is **long-range signed $\pm 2 / \pm 3$ interference** at fixed $m(u)$, living in diffuse high-weight (`wt/d = 0.821`) `n_2 >= 1` (`90.9%`) Fourier modes (`N_eff = 421.6`, `13.5%` of `3,124` active modes).
  - By contrast, in [Move 142](../research/08_open_exploration/2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage/REPORT_M142_GAP_ANATOMY_FOURIER_REALSPACE_G27_AND_BINARY_LEAKAGE.md), Galois-silent $C_9$ drains `V_d: 0.090 → 0.056 → 0.023` with `R^2_mult = 1.000, N_eff_frac = 0.006` on its linear `81`-IS, while Galois-obstructed $C_{11}$ mirrors $C_7$ (`V_d: 0.077 → 0.075 → 0.093`, `R^2_mult = 0.190, N_eff_frac = 0.322`).

---

## 2. Foundational Question A — How Can Non-Tiling Friction Dilute to Zero Without Ever Tiling?

**Question:** If $V_n > 0$ at every finite $n$ AND every bounded-complexity construction stops strictly below $\vartheta(C_7)$, what known mathematical mechanisms still let per-dimension friction go to $0$ as $n \to \infty$?

### Precedent A1 — Global $O(1)$-Bit / $o(n)$-Bit Boundary Defects (`K_2 ⊔ C_5`) `[Proved]`
- Consider $G = K_2 \sqcup C_5$. By additivity of $\vartheta$ and $\alpha(K_2)=1, \Theta(C_5)=\sqrt{5}$, its capacity is $\Theta(G) = \vartheta(G) = 1 + \sqrt{5}$.
- Yet **no finite power $n \ge 1$ attains $(1+\sqrt{5})^n$**: expanding $G^{\boxtimes n} = \bigsqcup_{k=0}^n \binom{n}{k} K_2^{\boxtimes(n-k)} \boxtimes C_5^{\boxtimes k}$, every odd-$k$ term satisfies $\alpha(C_5^{\boxtimes k}) < 5^{k/2}$ (since $5^{k/2}$ is irrational), while every even-$k$ term tiles cleanly with $5^{k/2}$.
- Summing just the even-$k$ layers gives
  $$\alpha(G^{\boxtimes n}) \ge \sum_{k\text{ even}} \binom{n}{k} 5^{k/2} = \frac{(1+\sqrt{5})^n + (1-\sqrt{5})^n}{2}.$$
  Therefore $V_n = \frac{(1+\sqrt{5})^n}{\alpha(G^{\boxtimes n})} - 1 \le 1 + o(1) = O(1)$ (in fact strictly smaller once odd-$k$ terms are included), so the per-dimension gap dilutes as $O(1/n) \to 0$.
- **Lesson:** Finite non-attainment does **not** force exponential loss whenever the defect is a global $O(1)$-bit or $o(n)$-bit constraint (like parity, the $O(\sqrt{n})$ typical-shell boundary in Shannon's noisy-channel theorem, or Behrend/Salem–Spencer progression-free shells of density $e^{-O(\sqrt{\log N})}$) rather than an extensive $\Omega(n)$-bit bulk constraint.

### Precedent A2 — Unattainable Asymptotic Limits Requiring Unbounded Complexity `[Proved]`
- **Coppersmith–Winograd (1982) / Strassen laser method:** The matrix multiplication exponent $\omega$ is not attained by any single finite algorithm, yet is approached by sequences of constructions with growing complexity (larger base tensors + Behrend outer packing).
- **Alon–Lubetzky (2006):** There exist graphs whose root capacities $\alpha(G^{\boxtimes n})^{1/n}$ climb arbitrarily slowly and stay flat over arbitrarily long finite horizons before jumping closer to $\Theta(G)$.
- **Exact $C_7$ equivalent (`seat_psiC` Theorem A + Zuiddam duality) `[Proved]`:**
  $$\Theta(C_7) = \vartheta(C_7) \iff 49\cdot C_7 \lesssim C_7^{\boxtimes 3} \sqcup 7\cdot C_7^{\boxtimes 2} \sqcup 49\cdot K_1$$
  in the asymptotic cohomomorphism preorder — while the exact finite relation is proved false.

### Standard Shortcuts That Do Not Work on $C_7$ `[Proved]`
- **Transfer through a fixed intermediate graph $H$ (`seat_psiC` Theorem B.3):** Every spectral point $f$ (including $\bar{\chi}_f(C_7) = 3.5$) enforces $f(H) \le \Theta(H)^{\ln 3.5 / \ln \vartheta} = \Theta(H)^{1.04461}$. This rules out $C_5$ and $\overline{C_7}$, and existing 5D intermediates (`baseR5`, `G_710`) already lose $\ge 96\%$ of the excess inside $\vartheta(H)$.
- **Fixed-alphabet quasicrystals along the dimension axis (`seat_psiC` Theorem C):** Any bounded alphabet with finite-range gluing is beaten by a periodic word and hits a uniform gap below $\vartheta(C_7)$.
- **Standard Rödl nibble:** The unit-cube packing hypergraph on $\mathbb{Z}_7^n$ is $2^n$-uniform with codegree/degree $= 1/2$ (both nibble hypotheses fail) and targets the LP bound $3.5^n$, not $\vartheta(C_7)^n$.

### What Question A Reduces To on $C_7$ `[Open]` / `[Unknown]`
- To dilute friction to $0$, packings in $(\mathbb{R}/3.5\mathbb{Z})^n$ must **pool** the $n$ per-coordinate $0.5$ slacks across all $n$ dimensions simultaneously — using **unbounded complexity** and **non-local coupling** — so that the total ripple variance $V_n$ stays $e^{o(n)}$ despite `91%+` long-range signed interference.
- `[Unknown]` Through $d = 5$, slack pooling empirically works (`V_1..V_5 ≈ 0.10`). We do **not** know whether any growing-complexity renormalization/dissection map can keep $V_n = e^{o(n)}$ for $n \ge 6 \to \infty$, or whether pooling hits a finite correlation-length wall.

---

## 3. Foundational Question B — What Mechanisms Force Non-Tiling Friction to Compound Exponentially ($\Theta < \vartheta$)?

**Question:** What mathematical mechanisms force a finite defect to multiply exponentially across dimensions ($V_n \ge e^{cn} - 1$), and which survive on $C_7$?

### Mechanism B1 — Algebraic Dimension / Rank / Submodular Bottleneck `[Proved — FAILS on C_7]`
- **How it compounds:** If every independent set maps to linearly independent vectors in a space of dimension $r < \vartheta(G)$, tensor powers multiply the dimension strictly to $r^n$, forcing $V_n \ge (\vartheta/r)^n - 1$.
- **Concrete example:** Haemers' $G_{27}$ ($\overline{\text{Schläfli}}$) has $\vartheta = 9$, $\mathrm{minrank}_{\mathbb{F}_2} = 7$, $\alpha(G_{27}^d) = 6^d$ on tested $d = 1..3$ (`V_d = 0.500, 1.250, 2.375`, `R^2_mult = 1.000` in Move 142), and asymptotically $V_n \ge (9/7)^n - 1$.
- **Why it fails on $C_7$ (`Bucket 16`, `StructuralBounds.lean`):** Every field minrank, fractional Haemers bound, slice rank, partition rank, projective rank, von Neumann quasitrace, and crossing sum evaluates to $\ge 3.5 > 3.31767$ on $C_7$.

### Mechanism B2 — Geometric Curvature / Continuous Harmonic Analysis `[Proved — FAILS on C_7]`
- **How it compounds:** For spheres in $\mathbb{R}^n$, 2-point positive-definite harmonic analysis detects curved kissing defects and yields an exponential gap below the volume bound (Kabatiansky–Levenshtein, Blichfeldt, Cohn–Elkies).
- **Why it fails on $C_7$ (`Buckets 38–39`, `CE-TORUS`):** Unit cubes have flat faces. On $(\mathbb{R}/3.5\mathbb{Z})^n$, continuous non-binary waves (`p_mix`, `B_4^{ent}`) satisfy 2-point/3-point Cohn–Elkies, PSD, positive-map, and fixed-level Lasserre constraints at **exact $V_n = 0$ ($\vartheta(C_7)^n$)**. Therefore, **any compounding mechanism on $C_7$ MUST use $\{0,1\}$ atomicity / integrality**, not just positive-definiteness.

### Mechanism B3 — Thermodynamic / Free-Energy Phase Transition (`Seam S1`) `[Open — ALIVE on C_7]`
- **How it compounds:** Soften non-overlap into the simplex quadratic form
  $$m_n(s) = \min_{p \in \Delta(V)} p^T (I + s A)^{\otimes n} p, \qquad s \in (u_1, 1).$$
  Any independent set of size $M_n$ achieves $H(p) + \ln m_n(s) = 0$. If every global minimizer $p \in \Delta$ is forced to satisfy a uniform per-coordinate excess
  $$\Delta_n(s) = \frac{H(p) + \ln m_n(s)}{n} \ge c > 0$$
  for all $n$ on one closed interval in $(u_1, 1)$, that excess compounds linearly in the exponent and proves $\Theta(C_7) \le e^{-c}\vartheta(C_7) < \vartheta(C_7)$.
- **Why it survives B1 & B2:** It enforces **pointwise nonnegativity $p \ge 0$ + simplex normalization + entropy**, rather than PSD relaxations or algebraic rank.
- **Missing step `[Unknown]`:** Ruling out delocalized/mixture minimizers so $\inf_n \Delta_n(s) > 0$ holds uniformly as $n \to \infty$.

### Mechanism B4 — Extensive Combinatorial Frustration / Finite Correlation Length `[Open — ALIVE on C_7]`
- **How it compounds:** If you stop coupling coordinates at any finite block size $d$, a block remainder $V_d \approx 10\%$ immediately compounds as $(1 + V_d)^{n/d}$. Avoiding compounding requires **global phase coherence across all $n$ coordinates**. If $\{0,1\}$ edge-freeness + the positive Galois conjugate $\theta'' = 1.27413$ imposes a finite correlation length $d_*$ (or forces quantitative stability of `seat_psiC` Lemma A3 / `n_2 >= 1` Fourier uncertainty), independent regions each pay their own non-tiling tax, forcing $V_n \ge e^{cn} - 1$.
- **Sharp empirical caveat `[Empirical / Finite-d, Move 142 Track 3]`:** Relaxing strict edge-freeness while keeping $\{0,1\}$ values of size $\lfloor \vartheta^d \rfloor$ (`V_free`) actually **lowers** $V$ on $C_7$ (`d=5, M=401` with `124` internal edges gives `0.09020 < 0.09521` on `I_367`). So $\{0,1\}$-ness *without* strict $0$-edge independence has not yet exhibited a growing floor through $d = 5$ (whereas on $C_9$ at $d = 3, M = 82$, `V_free` rises `0.02330 → 0.03463`).

### Mandatory Calibration Gate (`W32.3` Complement-Sacrifice) `[Proved]`
- Any upper-bound functional $\Phi$ proving $\Theta(C_7) < \vartheta(C_7)$ while remaining tight on $C_5$ ($\Phi(C_5) = \sqrt{5}$) **must** sacrifice tightness on $\overline{C_7}$:
  $$\Phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5} \approx 2.236067977].$$
  See [`docs/OPEN_PROBLEMS.md`](OPEN_PROBLEMS.md).

---

## 4. The Unified Socratic Fork & Open-Question Ledger

> **The single unifying question:** Through $d = 5$, coupling coordinates pools all $d$ half-unit slacks into one $\sim 10\%$ remainder ($V_d \approx 0.10$). As $n \to \infty$, can a $\{0,1\}$ packing keep pooling slack across all $n$ dimensions simultaneously ($V_n = e^{o(n)}$), or does $\{0,1\}$ edge-freeness + the positive Galois conjugate $\theta'' = 1.27413$ impose a finite correlation length / extensive frustration ($V_n \ge e^{cn}$)?

| ID | Foundational Question | What It Decides | Status | Known Anchor / Pitfall |
| :--- | :--- | :--- | :--- | :--- |
| **Q5** | **Does mathematics know even one graph $G$ where $\Theta(G) < \min\!\big(\vartheta(G),\; \min_{\mathbb{F}} \mathcal{H}_f^{\mathbb{F}}(G)\big)$** — i.e., a strict gap below $\vartheta(G)$ proved *without* a field minrank / Haemers / submodular rank bound? | Reveals whether proving $\Theta(C_7) < \vartheta(C_7)$ needs a genuinely new proof paradigm in combinatorics (not just a cleverer variant of existing tools) | `[Answered for general graphs (Vrana 2021); Open / ZERO known proofs for vertex-transitive graphs]` | See §5.1 & §6. On VT graphs, Vrana interpolation has slope $D(G) \ge 0$; every known $\Delta(\mathcal{G})$ element fails when $\min_{\mathbb{F}} \mathcal{H}_f^{\mathbb{F}} \ge \vartheta$ |
| **Q5a** | **(`Crack 2A` kill-test)** At $n = 3$ ($\overline{C_7}^{*3}$, $343$v, $\bar\vartheta_7^3 = 9.39281$, $\chi(C_7^{\boxtimes 3}) \ge 11$), is $\mathrm{minrk}_{\mathbb{C}}(\overline{C_7}^{*3}) \le 9$, and what is $\mathrm{minrk}_{\mathbb{F}_2}$ vs. $\mathrm{minrk}_{\mathbb{F}_3}$? | Kills char-0 OR-power rigidity (`Avenue 1` / `Lemma B2.6`) permanently with one witness, or exposes a live parity split | `[Proved at n=3: minrk >= 10 > vtbar^3 over ALL fields (Thm 143.1); n=4 r=19 non-circulant Open]` | See §6.2 & [`Move 143`](../research/08_open_exploration/2027-01-01_move143-q5a-cbar7-or-minrank-and-q2-d6-s401-lovasz-homotopy/README.md). `H_n` induces $\overline{C_7}[\overline{K_{2^{n-1}}}]$; `n=4 r=19` is first live dim (`0` circulant hits) |
| **Q5b** | **(`Crack 2B` multi-class invention)** What genuinely multi-class / non-2-body sound $\boxtimes$-submultiplicative mechanism (or proof/refutation of `Conj 37-C1` on Li's $O_p$) can handle BOTH non-adjacency classes ($d = 2, 3$) of $C_7$ simultaneously while passing $C_5 = \sqrt{5}$, $G_{27} < 9$, and `W32.3`? | Tests whether a brand-new spectral point in $\Delta(\mathcal{G})$ can beat $\vartheta(C_7)$ without rank collapse | `[Dissected — Hidden Assumption H0 & W32.3 Paradox expose single-copy wall; shifts focus to Architecture II (direct all-n {0,1}) or Q5a]` | See §6.4. Zero-on-non-edges kills 6 single-copy families; 3-body independent triples fail $\boxtimes$-closure (`(0,0),(1,2),(3,1)` in $C_7^2$); single-copy refinements of $\vartheta$ violate `W32.3` |
| **Q6** | **(`Architecture II` core)** Beyond 2-point autocorrelations, active-cone `V_n`, global additive energy, and low-$d$ Fourier spikes, what direct all-$n$ $\{0,1\}$ mechanism can exploit the `4.717^n` unweighted zero-edge wall + two-class $\phi_1$ sign alternation without being circular (like containers) or failing on Keller-like non-hierarchical high-$d$ $C_5^{\boxtimes 2m}$ codes? | Tests whether a direct dimension-$n$ $\{0,1\}$ proof of $\Theta(C_7) < \vartheta(C_7)$ exists without building a single-copy $\Phi \in \Delta(\mathcal{G})$ | `[Dissected — 4 traps + container circularity mapped; no candidate proof engine yet]` | See §6.5. Random set of size $\vartheta^n/n^2$ has active-cone energy $n^2$ vs. IS $n^2 - 1$ (indistinguishable via $V_n$ alone) despite $4.717^n$ unweighted edges |
| **Q1** | In [`seat_psiC`](../research/06_socratic_steps/socratic_step20_theorists/seat_psiC.md) Lemma A3, exact $\vartheta$-tightness at $\theta'' = 1.27413$ forces $P = Q$. What is its **exact quantitative stability** when $V_n > 0$ — and where does a naive stability bound break? | Pinpoints whether Galois obstruction can force $V_n \ge e^{cn}$, or exposes the exact slack channel Branch A must use | `[Proved — stability fails at V > 0; reduces directly to Q5]` | See §5.2. Galois conjugation preserves equalities ($V=0$) but **not** inequalities ($V>0$) |
| **Q3** | Galois-silent $C_9$ drains `V_d: 0.090 → 0.056 → 0.023` (`R^2_mult = 1.000, N_eff_frac = 0.006`), while $C_7, C_{11}$ stay diffuse (`R^2_mult <= 0.19, N_eff_frac >= 0.135`). What lets $9 = 3^2$ pack $81 = 3^4$ so cleanly, and does $C_9$ achieve $\Theta(C_9) = \vartheta(C_9)$? | Tests whether Galois silence actually separates draining vs. diffuse odd cycles | `[Proved — naive "Galois-silence" hypothesis REFUTED; C_9 capacity still Open]` | See §5.3. $C_9^2$ has positive conjugate $+3.5768$; `81`-IS is a finite $d=3$ subgroup coincidence |
| **Q4** | In Mechanism B3 (`Seam S1`), what is the physical structure of global minimizers of $m_n(s) = \min_{p \in \Delta} p^T (I + s A)^{\otimes n} p$ on $C_7$ for fixed $s \in (u_1, 1)$ as $n$ grows — clustered (finite correlation length, $\Delta_n \ge c > 0$) or delocalized ($\Delta_n \to 0$)? | Determines whether the only surviving nonnegative-simplex upper-bound route has a genuine asymptotic floor | `[Diagnosed through n=5 (Move 132); asymptotic floor Open]` | See §5.4. Crossover at `s = 0.60, n = 5` (`0.1815 → 0.0450`); `s ∈ (0.555, 0.60)` only holds while no code beats `3.292` |
| **Q2** | Currently $V_1..V_5 \approx 0.10$ while `d6_M1120` sits at $V_6 = 0.191$ (`wt/d = 0.740`). Does the true $\alpha(C_7^{\boxtimes 6})$ reach $\sim 1{,}210\text{–}1{,}220$ ($V_6 \approx 0.09\text{–}0.10$, beating Ocean `1,198`), or is $V_6$ genuinely forced higher? | Tests whether slack pooling continues past $d = 5$ or bends upward | `[Open — S_401-lift & short homotopy closed (Move 143); deep non-product search still untested]` | See §5.5 & [`Move 143`](../research/08_open_exploration/2027-01-01_move143-q5a-cbar7-or-minrank-and-q2-d6-s401-lovasz-homotopy/README.md). `S_367..S_500 ⊠ C_7` exact `Optimal = 1,101`; short C99 homotopy `982..1,001` (`gamma=0` polarizes to `span=299`) |

---

## 5. Order-of-Operations Socratic Investigation (`Q5 → Q1 → Q3 → Q4 → Q2`) & Cross-Pollination

### 5.1 Q5 — Do Non-Rank Proofs of $\Theta(G) < \vartheta(G)$ Even Exist?

- **General graphs `[Proved, Vrana 2021, Combinatorica 41, 873–904]`:** **YES.** For any two incomparable spectral points $f, g \in \Delta(\mathcal{G})$ (such as $\vartheta$ and a fractional Haemers bound $\mathcal{H}_f^{\mathbb{F}}$), Vrana's probabilistic refinement produces a third spectral point $h \in \Delta(\mathcal{G})$ and a graph $G$ such that $h(G) < \min\{f(G), g(G)\}$.
- **Vertex-transitive graphs `[Open — ZERO known examples in literature]`:** On any vertex-transitive graph $G$, the optimal vertex distribution $P$ is uniform, so Vrana's log-convex interpolation $F_\theta(G)$ between $\vartheta$ and $\mathcal{H}_f^{\mathbb{F}}$ has nonnegative derivative $D(G) \ge 0$ at $\theta = 0$ ([`round7_c9audit.md`](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/round7_c9audit.md) §2 BD + `Stage 34-T2.1`). Consequently, it cannot dip below $\vartheta(G)$ whenever $\mathcal{H}_f^{\mathbb{F}}(G) \ge \vartheta(G)$. Every currently known explicit element of $\Delta(\mathcal{G})$ (Wigderson–Zuiddam: $\vartheta$, $\mathcal{H}_f^{\mathbb{F}}$, $\bar{\xi}_f \ge \mathcal{H}_f^{\mathbb{C}}$, $\bar{\chi}_f$, and Vrana refinements) fails to certify $\Theta(G) < \vartheta(G)$ on any vertex-transitive graph satisfying $\min_{\mathbb{F}} \mathcal{H}_f^{\mathbb{F}}(G) \ge \vartheta(G)$.
- **Decision impact:** Proving $\Theta(C_7) < \vartheta(C_7)$ cannot come from tuning an existing graph invariant — it requires inventing a **first-in-combinatorics** non-rank, non-PSD upper-bound paradigm for vertex-transitive graphs.

### 5.2 Q1 — Exact Quantitative Stability of `seat_psiC` Lemma A3 at $\theta'' = 1.27413$

- **Where stability breaks `[Proved]`:** At $V = 0$ (exact tightness), [`seat_psiC`](../research/06_socratic_steps/socratic_step20_theorists/seat_psiC.md) Lemma A2 yields an exact algebraic **equality** $\sum_e r_e \vartheta^e = \vartheta^j$ in $\mathbb{Q}(\vartheta)$. Galois conjugation $\sigma_2: \vartheta \mapsto \theta'' \approx 1.27413$ preserves polynomial equalities, forcing $\sum_e r_e (\theta'')^e = (\theta'')^j$, and Jensen convexity forces $P = Q$. At **any $V > 0$** (even $V = 10^{-100}$), Lemma A2 gives only a real **inequality** $\Delta_\ell := \vartheta^j - \sum_e r_e \vartheta^e \ge 0$. **Galois conjugation does NOT preserve real inequalities:**
  - For a single code $M \cdot K_1 \le C_7^{\boxtimes n}$, taking $M = \lfloor \vartheta^n \rfloor$ achieves $V_n \le \vartheta^{-n}$ while $\sigma_2(\Delta) = (\theta'')^n - M \approx -\vartheta^n$ is massively negative.
  - For general near-tight relations $P(C_7) \le Q(C_7)$, rational combinations $\sum_e r_e \vartheta^e$ are dense in $\mathbb{R}$, so $\Delta_\ell \in (0, \varepsilon \vartheta^j)$ places **zero lower bound** on $\sigma_2(\Delta_\ell)$.
- **Cross-pollination with Q5 `[Proved]`:** Q1 and Q5 are **two sides of the exact same wall**. Controlling $\sigma_2(\Delta_\ell)$ from below at $V > 0$ requires an independent order-preserving monotone bound acting at $\theta''$ — i.e., a new spectral point or monotone $\vartheta$-derivation (Q5). Conversely, **this exact break is where Branch A lives**: an asymptotic family with $V_n = e^{o(n)}$ is completely free to let $\sigma_2(\Delta_\ell) \to -\vartheta^n$, so $\theta'' = 1.27413$ kills *exact finite certificates* ($V = 0$) without obstructing $\Theta(C_7) = \vartheta(C_7)$.

### 5.3 Q3 — $C_9$ vs. $C_7$: Why $C_9$ Drained at $d = 3$ and Refutation of "$k = 1$ Galois Silence"

- **Why $C_9$ looked crystalline at $d = 3$ (`V_3 = 0.0233`, `R^2_mult = 1.000`, `N_eff_frac = 0.006`) `[Proved]`:** Because $9 = 3^2$ is composite, $\mathbb{Z}_9^3$ admits the exact index-$9$ linear subgroup
  $$H = \{(x,y,z) \in \mathbb{Z}_9^3 : x + 2y + 4z \equiv 0 \pmod 9\}$$
  of size $81 = 3^4$ (since $|dx + 2dy + 4dz| \le 7 < 9$ with zero collisions on $\{-1,0,1\}^3 \setminus \{0\}$; Baumert–McEliece–Rodemich–Rumsey–Stanley–Taylor 1971). Because $H$ is a linear subgroup, $\hat{\mathbf{1}}_H$ is supported strictly on the $9$-element dual subgroup $H^\perp$, forcing `R^2_mult = 1.000` and `N_eff_frac = 0.006`.
- **It does NOT keep draining via subgroups `[Proved]`:** For $d = 4, 5$, the largest power $3^k \le \vartheta(C_9)^d$ drops to $243 \ll 361.39$ (`V = 0.487`) and $729 \ll 1575.7$ (`V = 1.16`), and repeating $H^{d/3}$ still compounds (`V_3 = 0.0233 → V_6 = 0.0471 → V_9 = 0.0715`). The capacity $\Theta(C_9) \in [4.326749, 4.360090]$ remains open since 1971.
- **Power-Instability Kill (`[Proved]`, [`round7_c9audit.md`](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/round7_c9audit.md) §2 & §3.2):** $\vartheta(C_9) \approx 4.360090$ (minimal polynomial $x^3 + 27x^2 - 81x - 243 = 0$, conjugates $-29.468845, -1.891245$) is Galois-silent at $k = 1$, **but $C_9^{\boxtimes 2}$ is NOT silent**: $\vartheta(C_9)^2 \approx 19.0104$ has the **positive conjugate** $(-1.891245)^2 = +3.5768 \in (0, 19.0104)$. Since $\Theta(C_9^{\boxtimes 2}) = \Theta(C_9)^2$ and $\vartheta(C_9^{\boxtimes 2}) = \vartheta(C_9)^2$, $C_9$ and $C_9^{\boxtimes 2}$ are either both $\Theta = \vartheta$ or both $\Theta < \vartheta$.
- **Cross-pollination with Q1 `[Refuted]`:** **Refutes** the assumption that $k = 1$ Galois silence separates $\Theta = \vartheta$ from $\Theta < \vartheta$. Together, Q1 and Q3 establish that Galois conjugates govern exact finite certificates ($V = 0$), not asymptotic capacity.

### 5.4 Q4 — `Seam S1` (Mechanism B3) Global Minimizers in Move 132 & `SLOPE_ENVELOPE.md`

- **Measured behavior through $n = 5$ (`[Empirical / Finite-d]`, [`REPORT_M132`](../research/08_open_exploration/2027-01-01_move132-trackm-proportional-rank-s1-entropy-and-d6-cavity-milp/REPORT_M132_TRACKM_S1_ENTROPY_AND_D6_CAVITY_MILP.md) Theorem 132.2):**
  - For $s \ge 0.65$, minimizers collapse onto discrete blurred independent sets and $\Delta_n(s) \to 0$ (`s = 0.65`: `0.1890 → 0.0135`; `s = 0.75`: `0.2035 → 0.0032`).
  - At **`s = 0.60`**, a sharp crossover hits right at $n = 5$: $n = 1..4$ sat on the fluid product `20^2 × 5` (root `3.2746`, `Delta = 0.1815`), then at $n = 5$ blurred `I_367` (`s = 664`) beats it (`3.2767 > 3.2746`) and $\Delta_5$ plunges **`0.1815 → 0.0450`**.
  - Only inside **`s ∈ (u_1 = 0.554958, 0.60)`** (`s = 0.56` root `3.3120`, `s = 0.58` root `3.2922`) does the `n = 2` fluid tensor product beat `I_367` through $n = 5$ (`Delta_5 = 0.2383, 0.2239`).
- **Cross-pollination & honest verdict `[Proved / Structural]`:** Because any independent set of rate $R$ gives $m_n(s)^{-1/n} \ge R$ with $\Delta_n(s) = 0$, the fluid phase at $s = 0.58$ survives at $n = 5$ **only because our best known code (`3.258`) plus blur has not yet crossed `3.292`** (just as `I_108` had not crossed `3.275` before `I_367` broke `s = 0.60` at $n = 5$). Proving $\inf_n \Delta_n(0.58) > 0$ already requires proving no higher-$n$ blurred code beats `3.292` (and [`SLOPE_ENVELOPE.md`](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_ENVELOPE.md) explicitly notes its single-graph reformulation $U$ remains an unbounded-length problem). Thus `Seam S1` is an exact reformulation, not a finite-$n$ shortcut.

### 5.5 Q2 — True $d = 6$ Pooling Test (`d6_M1120` Diagnosis & Cross-Pollination)

- **What Moves 129, 132, and 142 established about `d6_M1120` `[Empirical / Finite-d]`:**
  - [`Move 129`](../research/08_open_exploration/2027-01-01_move129-entangled-2block-collapse-psi-integrality-and-d6-unfreezing/README.md) (`33,920` LNS/SA iterations) and [`Move 132`](../research/08_open_exploration/2027-01-01_move132-trackm-proportional-rank-s1-entropy-and-d6-cavity-milp/REPORT_M132_TRACKM_S1_ENTROPY_AND_D6_CAVITY_MILP.md) (`67/67` exact `HiGHS` `2^6`-clique cavity MILPs) proved `d6_M1120` (`V_6 = 0.191`) is a **rigid, axis-0-polarized local basin** (`ax0_span = 129`, `E_I = 1.8035`, `wt/d = 0.740` vs `I_367`'s `0.821`), NOT a balanced 6D optimum.
  - Unpolarized seeds moved readily (`Z[i]_993 → 1,014` in `25` cavities; `O_K` reached `988` from `20` unshifted moduli).
  - [`Move 142`](../research/08_open_exploration/2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage/REPORT_M142_GAP_ANATOMY_FOURIER_REALSPACE_G27_AND_BINARY_LEAKAGE.md) explained *why* past 6D heuristics stalled: `91.4%` of `Within I^c` on `I_367` is invisible to local blocking multiplicity `m(u)` (`R^2_mult = 0.086`), and at $d = 5$ the soft-edge seed `S_401` (`124` internal edges) actually achieves lower `V` (`0.09020 < 0.09521`) than `I_367`.
  - **Move 143 result `[Proved / Exact MILP + Finite-d]` ([`REPORT_M143`](../research/08_open_exploration/2027-01-01_move143-q5a-cbar7-or-minrank-and-q2-d6-s401-lovasz-homotopy/REPORT_M143_Q5A_CBAR7_MINRANK_AND_Q2_D6_HOMOTOPY.md)):** Lifting `S_367`, `S_401` (`124` edges), `S_450` (`391` edges), and `S_500` (`641` edges) via exact `HiGHS` returns **`Optimal = 1,101 == 3 × 367`** on all four (`S_600`: `1,086`, time limit) — cleanly closing the `S_401`-lift hypothesis. Seven single-threaded C99 Lovász-homotopy runs (`M_target = 1,150..1,220`) stall at `385–457` residual edges (`982–1,001` polished; `18/18` cavity MILPs leave `S_lift_1101` at `1,101`). Notably, `RANDOM_M1150_g0.00` (`gamma = 0`) **spontaneously polarizes** from uniform random to `span = 299` before pruning.

### 5.6 Cross-Pollinated Decision Fork (What Our Notes Tell Us To Do Next)

**Eliminated by this order-of-operations audit:**
1. Do **not** chase $k = 1$ Galois-silence / finite-conjugate stability arguments as asymptotic proofs (Q1 + Q3 closed that door).
2. Do **not** treat `Seam S1`'s `n = 5, s = 0.58` fluid gap as evidence of an asymptotic floor without a proof blocking higher-$n$ codes above `3.292` (Q4).
3. Do **not** perturb `d6_M1120` locally or guide 6D search by local blocking multiplicity `m(u)` (Q2 + Move 142).

**Two live, non-redundant paths forward:**
- **Path 1 (Test Q2 cleanly at $d = 6$ — Diagnostic + Potential Corridor Move):** Lift `S_401` from $d = 5 \to 6$ by resolving its `124` internal edges via 6th-coordinate shifts, and/or run FFT-based global $\Psi_I$-variance descent targeting high-`wt/d` diffuse spectra (NOT `m(u)`). Hitting `~1,200–1,220` would BOTH break Ocean's `3.258859` corridor AND show slack pooling (`V_6 ≈ 0.10`) continues past $d = 5$.
- **Path 2 (Confront Q5 directly — First-Principles Upper-Bound Invention):** Ask directly: *On a vertex-transitive graph where every field's fractional Haemers bound is $\ge \vartheta(G)$, what brand-new $\{0,1\}$-integrality mechanism (escaping B1 rank and B2 continuous PSD waves, and passing `W32.3` on $\overline{C_7}$) could EVER prove $\Theta(G) < \vartheta(G)$?* Start on a small vertex-transitive testbed or directly interrogate the exact gap between continuous waves (`p_mix`, `B_4^{ent}`) and $\{0,1\}$ sets.

---

## 6. Path 2 Deep Dive (Q5): Anatomy of the Vertex-Transitive Non-Rank Wall & Surviving Cracks

### 6.1 Why Haemers Worked on $G_{27}$ (and Higman–Sims / McLaughlin) and Why $C_7$ Breaks It `[Proved]`

- **Single non-adjacency class vs. two classes ([`r6_branchB.md`](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_branchB.md) Theorems B1 & B1′):**
  - On strongly regular graphs (`G_27`, Higman–Sims, McLaughlin), there is a **single** non-adjacency class. One small eigenspace $E_s$ (dimension `6` on `G_27`) serves both sides simultaneously: paired with a **real** handle, it certifies $\vartheta(S_{27}) = 3$; paired with a **timelike** (imaginary) handle, it zeroes that single non-adjacency class to yield a rank-`7` Lorentzian fitting matrix (`7 < 9 = \vartheta(G_{27})`).
  - On $C_7$, non-adjacent pairs split into **two** distance classes (`d = 2` and `d = 3`). Flipping $\vartheta(\overline{C_7})$'s eigenspace $E_{\pm 3}$ with a timelike handle can zero only one of the two classes (zeroing both would give $\Theta(C_7) \le 3$, false). The cheapest Lorentzian fitting system that zeroes both classes has rank `5 > 3.318` (and exactly `5^n` in the $D_7^n \rtimes S_n$-symmetric algebra for $n \le 4$).
- **Handle-Sign Dichotomy (`r6_branchB.md` Theorem B2.5):** Every sound, tensor-submultiplicative `(signature + handle)` functional collapses to $\ge \min(\text{Euclidean},\, \mathrm{minrk}_{\mathbb{R}}) \ge \vartheta(C_7)$, because any single timelike direction lets Lorentz boosts erase all angle information, forcing full rank.
- **Conic, positive-map, and submodular locks (`Buckets 16, 38, 39`, [`MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md`](../research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md)):**
  - `Bucket 16`: Every submodular / field / slice / partition / projective rank bound evaluates to $\ge 3.5$ on $C_7$.
  - `Bucket 38`: Every sub-PSD cone ($CP_n \subseteq K_n \subseteq S_+^n$) with $\phi_K(C_7) < \vartheta$ breaks `ComplementDuality` ($\phi_K(C_7)\phi_K(\overline{C_7}) < 7$); every super-PSD cone ($S_+^n \subseteq K_n$) satisfies $\phi_K(C_7) \ge \vartheta$.
  - `Bucket 39`: Every finite positive-map cone $\mathcal{PSD} + \sum (\mathrm{id} \otimes \Phi_j^*)(\mathcal{PSD})$ collapses identically to $c_{\mathcal{P}}(D, W) \cdot \vartheta(G)$ for every graph $G$.
- **Important correction (`r6_branchB.md` §2):** The capture ratio $\kappa_\vartheta(C_7) \ge 0.749$ is **not** protective — Higman–Sims has $\kappa_\vartheta \in [0.765, 0.810]$ and still loses to Haemers (`23 < 80/3`). The real structural wall separating $C_7$ from every SRG gap graph is the **two-class non-adjacency split**.

### 6.2 Surviving Crack 2A — Char-0 OR-Power Minrank Rigidity (`Lemma B2.6` / Avenue 1) `[Open]`

- **Exact identity `[Proved]`:**
  $$\Theta(C_7) \;=\; \frac{7}{\lim_{n \to \infty} \chi(C_7^{\boxtimes n})^{1/n}} \;\le\; \frac{7}{\lim_{n \to \infty} \mathrm{minrk}_{\mathbb{C}}(\overline{C_7}^{*n})^{1/n}}.$$
- **Why it escapes Bucket 16:** Rather than taking minrank of $C_7^{\boxtimes n}$ ($\ge 3.5^n$), it asks for **anti-Haemers rigidity** on the complement OR-power $\overline{C_7}^{*n}$ (lower-bounding the chromatic number $\chi(C_7^{\boxtimes n}) \ge 7^n/\alpha(C_7^{\boxtimes n})$).
- **Exact razor-thin constraints `[Proved]`:**
  1. Any valid lower bound must be **false in char 2**: Step 12 already found $\mathcal{H}_f^{\mathbb{F}_{16}}(\overline{C_7}^{*6}) \le 87 < 88.22 = \bar\vartheta_7^6$ and $\mathcal{H}_f^{\mathbb{F}_{16}}(\overline{C_7}^{*8}) \le 365 < 392.76 = \bar\vartheta_7^8$.
  2. Any valid lower bound must be **exactness-sensitive**: Step 12 `Thm A2` proved border-minrank over $\mathbb{C}$ collapses to $2^n$.
  3. Precedent for char-2 vs. char-$\neq 2$ parity separation exists: Step 16 [`Thm 16-3A.2`](../research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/TRACK3_REPORT.md) certified literal $2 \in I_6(M_{G_{\min}}) \subset \mathbb{Z}[a, b]$ on a 15-vertex undirected graph $G_{\min}$.
  4. On $\overline{C_7}^{*2}$, `r6_branchB.md` B3.5 proved circulant char-0 minrank is $> 5$ (the true minrank is `5`, attained by a non-circulant 5-coloring pulled back along $C_7 \to C_5$).
- **Sharpest immediate test (`Q5a` — updated by Move 143 `Thm 143.1` `[Proved]`):** `H_n := {0,1}^{n-1} × Z_7` induces the exact lexicographic blow-up $\overline{C_7}[\overline{K_{2^{n-1}}}]$ inside $\overline{C_7}^{*n}$, proving $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*n}) \ge \lceil 2^{n-1}\cdot 7/3\rceil$ over **every field $\mathbb{F}$**. That **unconditionally closes `n = 3`** (`10 > 9.39281 = \bar{\vartheta}_7^3`) and shifts the first live `Crack 2A` test squarely to **`n = 4, r = 19 < 19.81805`** (circulant probes gave `0/800` over $\mathbb{C}/\mathbb{F}_{29}$ and `0/1,500` over $\mathbb{F}_2$, so any live test must be **non-circulant**; see [`REPORT_M143`](../research/08_open_exploration/2027-01-01_move143-q5a-cbar7-or-minrank-and-q2-d6-s401-lovasz-homotopy/REPORT_M143_Q5A_CBAR7_MINRANK_AND_Q2_D6_HOMOTOPY.md)).

### 6.3 Surviving Crack 2B — Multi-Class / Non-2-Body Sound $\boxtimes$-Submultiplicative Mechanisms (or `Conj 37-C1`) `[Unknown]`

- **Only known 2-body escape from Theorem B2.5:** Li's Schatten spectral-mass point $O_p$ (`G_27: 7.035 < 9`, sound and $\boxtimes$-submultiplicative), which empirically stalls at `3.5` on $C_7$ in every probe (`Conj 37-C1`, unproved).
- **Outside 2-body:** Either (a) a genuinely multi-class / non-2-body multiplicative invariant gluing distinct certificates across the $d = 2$ and $d = 3$ classes without symmetric `5^n` collapse or field-rank `3.5^n` collapse, or (b) growing-degree ($\deg = cn$) non-univariate SOS (which must first beat `9` on $G_{27}$ beyond `Las_2 >= 7.089` without relying on univariate Chebyshev degree $\Omega(7^{n/2})$).
- **Mandatory 3-gate calibration for any Crack 2B proposal:**
  1. $\Phi(C_5) = \sqrt{5}$ (including nonlinear keyed-flat $C_5^4$);
  2. $\Phi(G_{27}) < 9$;
  3. $\Phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5}]$ (`W32.3`).

### 6.4 Socratic Dissection of `Q5b`: Hidden Assumption `H0`, Six Kills, and the Architecture Pivot

- **Hidden Assumption `H0` ("Zero-On-All-Non-Edges") `[Proved]`:** Every classical single-copy $\boxtimes$-submultiplicative representation $x \mapsto \mathrm{obj}(x)$ proves $\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$ via a tensor or Cartesian product whose non-edge vanishing (`x ≁ x' OR y ≁ y'`) relies on a **zero-product law** ($a \cdot b = 0 \iff a = 0 \text{ or } b = 0$). Setting every non-edge to `0` erases the geometric split between distance $d = 2$ and distance $d = 3$ on $C_7$.
- **Six single-copy mechanisms tested and killed on `Q5b` `[Proved]`:**
  1. *Disjoint convex bodies / volume packing* ($u \not\sim v \implies K_u \cap K_v = \emptyset$ inside $B$): volume additivity turns pointwise indicator integration into a fractional clique cover, forcing $\Phi(G) = \bar{\chi}_f(G)$ (`3.5` on $C_7$).
  2. *Signed inequality on non-edges* ($M_{u,v} \le 0$, like Schrijver $\vartheta'$): multiplying two negative off-diagonal entries gives `(-) × (-) = (+)`, breaking $\boxtimes$-submultiplicativity.
  3. *Near-orthogonality perturbation* ($M|_{I \times I} = I + E$, $\|E\| < 1$): additive error $\|E\|$ grows under tensor powers $(I + E)^{\otimes n}$ and crosses `1` in finite steps.
  4. *3-body constraints on independent triples:* **Not $\boxtimes$-closed.** Explicit counterexample in $C_7 \boxtimes C_7$: $\{(0,0),\, (1,2),\, (3,1)\}$ is an independent triple even though coordinate 1 contains the edge $0 \sim 1$ and coordinate 2 contains the edges $0 \sim 1$ and $1 \sim 2$.
  5. *3-body clique-supported tensors:* Trivial on triangle-free $C_7$, moves $\overline{C_7}$ in the wrong direction for infima, and minimal-flattening $\mathcal{S}_{\max}^{(3)}$ 3-tensors of $C_5$ lock rigidly to $\Delta_3(3)$ ($Q = 3 > \sqrt{5}$; [`T2_SUPERMODULAR_NONPSD_SPECTRUM.md`](../research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T2_SUPERMODULAR_NONPSD_SPECTRUM.md) `Thm CS39-T2-7(b)`).
  6. *Topological Box / Hom / Fadell–Husseini complexes:* Lean-sealed at asymptotic rate $\le 2 < \bar\vartheta_7 = 2.1099$ (`p7_multilinear_biclique_separation`); clique-complex Betti numbers are multiplicative but unsound ($\beta(\mathrm{Cl}(C_7)) = 2 < 3$).
- **The `W32.3` Paradox `[Proved]`:** No refinement of $\vartheta$ (satisfying $\Phi \le \vartheta$ on all graphs, such as Lasserre, $\vartheta'$, Terwilliger, or NPA) can ever be $\boxtimes$-submultiplicative and beat $\vartheta(C_7)$, because $\Phi(C_7) < \vartheta(C_7)$ forces $\Phi(C_7)\Phi(\overline{C_7}) \le \Phi(C_7)\vartheta(\overline{C_7}) < 7 = \alpha(C_7 \boxtimes \overline{C_7})$.
- **Exact $\phi_1$ calibration ($C_5$ vs. $C_7$) `[Proved]`:**
  - $C_5$: $\phi_1 = [0.769298,\; +0.444378,\; -0.081353,\; -0.081353,\; +0.444378]$; $\phi_1(0)/\sqrt{\vartheta_5/5} = 1.150369 > 1$. The exponential self-spike growth occurs on $C_5$ too, yet $C_5^{\boxtimes 2k}$ cancels it cleanly because every non-adjacent step carries a **single negative sign** (`-0.081353`).
  - $C_7$: $\phi_1 = [0.827092,\; +0.384058,\; -0.098573,\; +0.027246,\; +0.027246,\; -0.098573,\; +0.384058]$; $\phi_1(0)/\sqrt{\vartheta_7/7} = 1.201397 > 1$, with **alternating signs** across the two non-adjacency classes ($\pm 2$: `-0.098573`; $\pm 3$: `+0.027246`).
  - *Lesson:* Self-spike growth ($\phi_1(0)/\mu > 1$) alone cannot separate $C_7$ from $C_5$; any direct all-$n$ $\{0,1\}$ obstruction must exploit the **sign alternation across $d = 2$ vs. $d = 3$** and survive nonlinear keyed-flat $C_5^{\boxtimes 4}$.
- **Architecture Pivot (what survives across the whole problem):**
  - Zuiddam's duality theorem guarantees the existence of an abstract $F \in \Delta(\mathcal{G})$ *after* an all-$n$ proof of $\Theta(C_7) < \vartheta(C_7)$ — not that $F$ must be written as a closed-form single-copy representation. Major non-rank packing upper bounds in combinatorics (MRRW/Delsarte on $\{0,1\}^n$, Kabatiansky–Levenshtein, Kelley–Meka, GGMT PFR, Hypergraph Containers) operate directly in dimension $n$ (**Architecture II**).
  - Three concrete, non-redundant moves remain across the entire project:
    1. **`Q5a` (Crack 2A finite kill-test on $\overline{C_7}^{*3}$):** Sole untested concrete algebraic upper-bound kill-test (`minrk_{\mathbb{F}_2}` vs. `minrk_{\mathbb{F}_3 / \mathbb{C}}` against `9 < 9.39281`).
    2. **`Path 1 / Q2` ($d = 6$ global slack-pooling test):** Lift `S_401` (`V = 0.0902`) + FFT $\Psi_I$-variance descent to test whether $V_6 \approx 0.10$ survives past $d = 5$ (and potentially move the certified lower corridor past Ocean `3.258859`).
    3. **`Architecture II` (direct all-$n$ $\{0,1\}$ contradiction):** Attack the sign-alternating $\phi_1^{\otimes n}$ cancellation / low-additive-energy (`Branch NL-2`) regime directly in dimension $n$, calibrated strictly against nonlinear keyed-flat $C_5^{\boxtimes 4}$.

### 6.5 Socratic Dissection of Option 3 (`Architecture II`: Direct All-$n$ $\{0,1\}$ Contradictions)

- **Exact active-cone vs. unweighted-edge formula `[Proved]`:** For any subset $S \subset \mathbb{Z}_7^n$ of size $M = \rho \vartheta_7^n$ ($\rho \le 1$) with Lovász-weighted edge energy per vertex $E_{\mathrm{edge}}(S) := \frac{1}{M}\sum_{x \neq y \in S} u_1^{\mathrm{wt}(x-y)}\mathbf{1}_{x-y \in \{-1,0,1\}^n} \ge 0$, Parseval gives
  $$\sum_{\xi \in A_n} \frac{\lambda(\xi)}{\lambda(0)} \left|\frac{\hat{\mathbf{1}}_S(\xi)}{M}\right|^2 \;=\; \frac{1 + E_{\mathrm{edge}}(S)}{\rho} - 1.$$
  - For a Branch A independent set of size $M = \vartheta_7^n / n^2$ ($\rho = 1/n^2$, still $\Theta = \vartheta$), $E_{\mathrm{edge}} = 0$ gives active-cone sum $n^2 - 1$.
  - For a **random** set $R$ of the same size $M = \vartheta_7^n / n^2$, $\mathbb{E}[E_{\mathrm{edge}}(R)] \approx \rho = 1/n^2$, giving active-cone sum $\approx n^2$ — differing by only `1` part in `n^2` from the independent set, **even though** $R$ violates independence by $\approx \frac{1}{2n^4}(3\vartheta_7^2/7)^n = \frac{1}{2n^4}\cdot \mathbf{4.717^n}$ unweighted edges (and $\mathbf{3.1448^n}$ full-weight edges). Lovász's $u_1$-weighting scales typical weight-$\frac{2}{3}n$ edges by $u_1^{2n/3} \approx 0.675^n$, hiding `4.717^n` unweighted edges inside $V_n$.
- **Four `Architecture II` traps mapped & sealed `[Proved]`:**
  1. *Trap 1 — Any 2-point / all-$s$ autocorrelation constraint (`Buckets 3, 25, 41`):* Even requiring $\mathbf{1}^T(I + sA)^{\otimes n}\mathbf{1} = M$ for all $s \in \mathbb{R}$ (zero edges at every Hamming weight $k = 1..n$) is linear in $|\hat{f}(\xi)|^2$ and satisfied at exact $\vartheta_7^n$ by continuous non-binary ghosts (`p_mix`, `B_4^{ent}`).
  2. *Trap 2 — Active-cone `V_n` energy alone (`seat_psiC` §1.3 & formula above):* Cannot distinguish an independent set of size $\vartheta_7^n / n^2$ (`n^2 - 1`) from white noise (`n^2`).
  3. *Trap 3 — Global additive energy `E(I)` ([`CYCLE6_REPORT.md`](../research/04_specialized_attacks/stage25_theta_c7/dual/CYCLE6_REPORT.md) `Thm C6-B1`):* Triangularly twisted fiber crystals $I_f \subset C_5^{\boxtimes 2m}$ achieve exact $V_{2m} = 0$ (`M = 5^m`) while collapsing global additive energy exponentially to $E(I_f) \le (10m - 8) M^3 \cdot 5^{-m}$. (Direct check: `C5^4_keyed_flat` drops `E/M^3` from `1.0000` to `0.5200` while keeping `psi_x/mu = [1.0000, 1.0000]` identically because every 2D fiber still tiles $\mathbb{Z}_5^2$.)
  4. *Trap 4 — Low-$d$ $L^\infty$ Fourier spike (`max |F|/M`) & coordinate rigidity ([`Move 94`](../research/08_open_exploration/2026-12-27_move94-wiles-cubic-galois-tensor-s0123-sandwich-and-c5-4-switched-census/README.md) + Keller $d \ge 8$ warning):* Exhaustive census of `2,330` switched $C_5^{\boxtimes 4}$ codes refutes `max|F|/M == 1` (drops to `15/25 = 0.60`, and `2,180/2,330` are chiral), while all `2,330/2,330` keep $v_1 \equiv 1, v_2 \equiv 1$. Moreover, just as Keller's cube-tiling conjecture holds for $d \le 7$ but fails for $d \ge 8$ (Mackey 2002), observed coordinate/Fourier rigidity at $d = 4..7$ (`max|F|/M ≈ 0.644` on $C_7^{5..7}$) is not evidence of an all-$n$ floor.
- **Hypergraph / Graph Containers circularity check `[Proved]`:** Standard container theorems (Sapozhenko, Balogh–Morris–Samotij, Saxton–Thomason) bound the *count* of independent sets using a supersaturation theorem as input; proving sub-$\vartheta$ supersaturation on $C_7^{\boxtimes n}$ is strictly stronger than proving $\alpha(C_7^{\boxtimes n}) \le (\vartheta_7 - \varepsilon)^n$ itself.
- **Honest strategic summary after completing the full Socratic map (`Q1–Q6`):**
  - **Upper bound ($\Theta < \vartheta$):** Both single-copy `Q5b` (`H0` + `W32.3` Paradox) and direct all-$n$ `Architecture II` (`Q6`: 4 traps + container circularity) currently have **zero** viable proof engine beyond **`Q5a` (Crack 2A: char-0 OR-power minrank rigidity on $\overline{C_7}^{*3}$)** — the sole concrete, untested upper-bound kill-test left.
  - **Lower bound / gap reality ($\Theta = \vartheta$ or tighter lower bound):** Everything proved across `Q1, Q3, Q4, Q5, Q5b, Q6` leaves $\Theta(C_7) = \vartheta(C_7)$ open, making **`Path 1 / Q2` ($d = 6$ global slack-pooling test via `S_401`-lift + FFT $\Psi_I$-descent)** the sole untested concrete lower/diagnostic experiment that can both test whether $V_6 \approx 0.10$ survives past $d = 5$ and potentially move the certified corridor past Ocean `3.258859`.

---

## 7. Log of Socratic Updates

- **2027-01-01 (initial):** Notebook initialized after stripping away hype from prior diagnostic summaries. Established the ground-truth formulation (`V_n = Var(Psi_I)/mu^2`), documented Question A (Precedents A1–A2 + `seat_psiC` Thms A/B/C) and Question B (Mechanisms B1–B4 + `W32.3` gate), and logged open questions Q1–Q5. Certified corridor unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`).
- **2027-01-01 (Q5 → Q1 → Q3 → Q4 → Q2 audit):** Fixed Section 1 `u_1` constant mix-up (`u_1 = 1/(2 cos(pi/7)) ≈ 0.554958`, density `vartheta/7 ≈ 0.473952`). Completed order-of-operations Socratic audit in §5: Vrana 2021 separates general graphs but ZERO known proofs exist for VT graphs with `min_F H_f^F >= vt` (Q5); Lemma A3 stability fails at any `V > 0` and reduces to Q5 (Q1); naive `$k=1$` Galois-silence hypothesis refuted via `$C_9^2$` positive conjugate `+3.5768` and linear `81`-IS coincidence (Q3); `Seam S1` crossover pinned to `s = 0.60, n = 5` with `s ∈ (0.555, 0.60)` dependent on no code beating `3.292` (Q4); `d6_M1120` diagnosed as a rigid axis-0 trap while `S_401` (`V = 0.0902`) + FFT $\Psi_I$-descent remain untested (Q2). Cross-pollinated into Path 1 vs. Path 2 (§5.6). Certified corridor unchanged.
- **2027-01-01 (Path 2 / Q5 deep dive):** Recorded §6 cross-pollinating `r6_branchB.md` (Theorems B1, B1′, B2.5, Lemma B2.6), `Buckets 16/38/39`, Step 12 `Thm A2` (border-minrank `2^n`) and `F_16` records (`87 < 88.22` at $n=6$, `365 < 392.76` at $n=8$), Step 16 `Thm 16-3A.2` (`2 ∈ I_6` on $G_{\min}$), and Li's `O_p` (`Conj 37-C1`). Narrowed Path 2 to Crack 2A (`Q5a`: finite $n=3$ char-2 vs. char-$\neq 2$/$\mathbb{C}$ minrank kill-test on $\overline{C_7}^{*3}$) and Crack 2B (`Q5b`: multi-class / non-2-body sound $\boxtimes$-submultiplicative invariant). Certified corridor unchanged.
- **2027-01-01 (`Q5b` dissection & Architecture Pivot):** Recorded §6.4 exposing Hidden Assumption `H0` ("zero-on-all-non-edges") and the `W32.3` Paradox; killed 6 single-copy multi-class candidates (disjoint volume $\to \bar{\chi}_f$, signed non-edge inequalities, near-orthogonality $I+E$, 3-body independent triples failing $\boxtimes$-closure on `{(0,0),(1,2),(3,1)}`, 3-body clique tensors locking $C_5$ to $\Delta_3(3)$, and Box/Hom complexes capped at rate $\le 2$). Recorded exact $\phi_1$ sign-alternation calibration ($C_5$: `1.150369`, single `-0.081353`; $C_7$: `1.201397`, alternating `-0.098573, +0.027246`). Pivoted to 3 surviving moves: `Q5a`, `Path 1 / Q2`, and `Architecture II` (direct all-$n$ $\{0,1\}$ contradiction). Certified corridor unchanged.
- **2027-01-01 (Option 3 / `Architecture II` / `Q6` dissection):** Recorded §6.5 & ledger row `Q6`: proved exact active-cone vs. unweighted-edge formula (random set of size $\vartheta_7^n/n^2$ has active-cone energy $n^2$ vs. IS $n^2 - 1$ despite `4.717^n` unweighted edges), mapped 4 traps (2-point/all-$s$ ghosts, active-cone `V_n`, global additive energy killed by twisted $C_5^{2m}$ `Thm C6-B1`, low-$d$ Fourier spike killed to `0.60` on switched $C_5^4$ `Move 94` + Keller $d \ge 8$ warning), and checked Hypergraph Containers circularity. Distilled the entire `Q1–Q6` map down to two concrete untested experiments: `Q5a` ($\overline{C_7}^{*3}$ minrank kill-test) and `Path 1 / Q2` ($d=6$ `S_401`-lift + FFT $\Psi_I$-descent). Certified corridor unchanged.
- **2027-01-01 (Move 143 — `Q5a` & `Q2` executed):** Proved `Thm 143.1` ($\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*n}) \ge \lceil 2^{n-1}\cdot 7/3\rceil$ over all fields), unconditionally closing `n = 3` (`10 > 9.39281`) and shifting `Crack 2A` to non-circulant `n = 4, r = 19 < 19.81805` (`0` circulant hits). On `Q2`, exact `HiGHS` lifts prove `alpha(S_M ⊠ C_7) == 1,101` (`Optimal`) for `S_367..S_500`, refuting the `S_401`-lift hypothesis; short C99 Lovász-homotopy stalls at `385–457` edges (`982–1,001` polished, spontaneous `span = 299` at `gamma = 0`). Certified corridor unchanged.
