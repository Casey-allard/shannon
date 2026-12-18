# Stage 25 Cross-Field Playbook & Diagnostic Audit Framework

**Author:** `cross-field-synth`  
**Companion Verifier:** [`audit_suite.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_suite.py) (zero shared code; 6/6 calibration self-tests + port/saturation end-to-end tests verified)  
**Target:** $\Theta(C_7) \in [3.258840066218353,\; 3.317667207394096]$ (gap `0.058827`)

---

## 1. Unified Physical & Algebraic Picture of the $C_7$ Gap

The central obstacle in resolving $\Theta(C_7)$ is that **the Lovász optimum $\vartheta(C_7)^d$ behaves like a flat, reversal-symmetric, 2-point Gaussian fixed point**:
- Every **dual relaxation** built on 2-/3-point positive cones, matrix Kronecker closure, field-linear rank, or 1-marginal operator systems admits an exact interior fixed-point solution at $\vartheta(C_7)^d$ for all $d \ge 4$.
- Every **primal construction** built on 5D `baseR5` substitution, flat lattices, permutation quotients, or hard $5^d$ waveguide walls gets trapped in a finite-state basin at $\le 3.259317$.

Closing the gap from **either** direction requires breaking the hidden structural symmetry that holds that side in its basin—and discoveries on one track directly expose the blind spots of the other.

---

## 2. Five Concrete Cross-Disciplinary Bridges (Track 1 $\leftrightarrow$ Track 2)

### Bridge 1 — Optics / Waveguides & the Exact `H_6 = C_5 + Pendant N` Anatomy of `baseR5`
- **Structural Anatomy (Verified Independently):** In `baseR5`'s 7-letter realization (`B=359, N=322, A=19, D=26, O=8, H=8, V=8`), dropping the zero-marginal port `O` leaves conflict graph $H_6$ on `{B, N, A, D, H, V}`. Its induced subgraph on `{B, A, V, H, D}` is **literally an induced 5-cycle** (`B–A–V–H–D–B`), with `N` attached as a **single pendant vertex adjacent only to `B`**.
  - All `baseR5`-based layered substitution (`HetGao`, `S3b`, `C21`, `Wave26`) simply harvests the $\sqrt{5}$ multiplicative gain of that embedded $C_5$, hard-capped at $\vartheta_w(H_6)^{1/5} = 3.25931652$.
  - Exact envelope-theorem marginal capacity values $\mu_a = \partial \vartheta_w(H_6) / \partial w_a$ (certified by `audit_suite.py`, Euler sum error `< 1e-13`):
    - `B`: `0.669431` · `V`: `0.440518` · `H`: `0.414855` · `N`: `0.330569` · `D`: `0.320602` · `A`: `0.308963`.
  - Because `H` and `V` sit **antipodally across the $C_5$ from `B`**, every vertex shifted out of `N/A/D` into `H/V` yields a `+30%` net marginal capacity boost, whereas `baseR5` holds only `(w_H + w_V)/w_B = 16/359 = 0.04457`.
- **Optical Cavity Interpretation:** Hard $5^d$ waveguide walls (`W_{55555}`) impose Dirichlet boundary conditions that quantize packing modes onto Cartesian standing waves (`12,111` at $d=8$). Breaking past `3.259317` requires either:
  1. **Full-torus non-Dirichlet cores ($d \ge 6$)** realizing `H_6` with dramatically higher `(w_H + w_V)/w_B`, OR
  2. **Richer non-$C_5$ port graphs** (e.g., weighted odd-hole / non-bipartite port graphs not bottlenecked by a single `B–N` edge carrying $>90\%$ of vertex mass).
- **Track 2 $\to$ Track 1 Translation (Active-Mode Migration):** By exact Parseval conservation on $\mathbb{Z}_7^d$, every independent set $S$ obeys
  $$\sum_{\xi \in \mathcal{A}_d \setminus \{0\}} |\widehat{\mathbf{1}_S}(\xi)|^2 \prod_{j=1}^d f_7(\xi_j) \;=\; 7^d |S| \left(1 - \frac{|S|}{\vartheta(C_7)^d}\right), \qquad \mathcal{A}_d = \{0, 1, 2, 5, 6\}^d.$$
  Flat lattices dump deficit energy onto weight-1 and weight-2 active shells (`wt = 1, 2`, Fubini $\operatorname{sinc}^2$ damping). When Track 2's full-torus / chiral packings dissolve 1D+2D spikes, the deficit energy migrates strictly into **`wt >= 3` active shells**. This tells Track 1 quantitatively *where* near-optimal primal sets hide their Lovász slack—and why every 2-body / low-weight dual stays blind to it.

---

### Bridge 2 — Incompressible Euler Vorticity, Chirality, & Fourier Bispectrum Helicity
- **Continuous-Torus Fluid Lens:** On $(\mathbb{R}/3.5\mathbb{Z})^d$ (proven equivalent to $\Theta(C_7)$ in `ContinuousTorusAndCatalytic.lean`), flat lattices are **irrotational laminar flows** ($x \mapsto Ax$). Volume-preserving nonlinear **Euler shear / symplectic horseshoe maps** ($\det DF = 1$) bend packing fibers around half-integer bottlenecks (`3.5/2 = 1.75`) without compressing clearance, breaking `105 -> 108` at $d=4$.
- **Chirality as Fluid Helicity (Warning Against Fake Shift-Chirality!):**
  - Spontaneous chiral symmetry breaking abandons $D_7$ reversal invariance ($x \mapsto -x$), avoiding the self-collision wall at $2x \equiv 0 \pmod 7$.
  - **Critical Audit Rule:** Testing only $|S \cap (-S)| = 0$ can be fooled by a **shifted centrally-symmetric set** ($S = c - S$ with $c \ne 0$)! Because $2$ is invertible mod $7$, genuine chirality MUST be certified via **translation-invariant reversal overlap**:
    $$\chi_{\mathrm{inv}}(S) := \max_{c \in \mathbb{Z}_7^d} |S \cap (c - S)| = \max_c (\mathbf{1}_S * \mathbf{1}_S)(c) < |S|.$$
    (`audit_suite.py` computes both exact raw $|S \cap (-S)|$ and exact $\chi_{\mathrm{inv}}(S)$ via $7^d$ FFT convolution / exact sumset hash.)
- **Track 2 $\to$ Track 1 Translation (Phase-Sensitive Bispectra):**
  - Every symmetric 2-point PSD / `THETA + SA_3 + CLQ + MET` witness has real, even Fourier spectrum and erases all Fourier phases $\arg \widehat{\mathbf{1}_S}(\xi)$.
  - A genuinely chiral set ($\chi_{\mathrm{inv}}(S) < |S|$) has **nonzero imaginary sine components** $\mathrm{Im}\,\widehat{\mathbf{1}_S}(\xi) \ne 0$, producing a **non-vanishing imaginary 3-wave bispectrum** $\mathrm{Im}\big[\widehat{f}(\xi_1)\widehat{f}(\xi_2)\widehat{f}(-\xi_1-\xi_2)\big]$ (the Fourier analogue of fluid helicity!).
  - Comparing Track 2's chiral $d=6,7$ witnesses against symmetric `B_n`-invariant SDP witnesses (`Thm W22.3'`) isolates which **phase-coupled, non-reversal-invariant 3-wave constraints** govern true discrete packings.

---

### Bridge 3 — QED 3-Wave Annihilation ($K_3 - 1$) Coupled With Boolean Idempotence ($f^2 = f$)
- **Two Coupled Nonlinear Field Equations:** For any independent set $S \subseteq \mathbb{Z}_7^d$, $f = \mathbf{1}_S$ satisfies:
  1. **Hard-core 3-wave vertex annihilation:** $f \cdot (B * f) = f$ (where $B = \mathbf{1}_{\{-1,0,1\}^d}$), equivalent in momentum space to the exact convolution identity $\widehat{f} * (\widehat{B} \cdot \widehat{f}) = 7^d \widehat{f}$.
  2. **Boolean double-well constraint:** $f^2 = f$ (pinning $f(x) \in \{0, 1\}$, preventing negative lobes).
- **Why Uncoupled Signed Relaxations Escape (`RESEARCH_CHRONICLE.md` Family E):** Without $f(x) \in \{0, 1\}$, signed real solutions $f : \mathbb{Z}_7^d \to \mathbb{R}$ exploit **destructive interference** (negative field values canceling positive neighbors inside $B * f$) to satisfy $f \cdot (B * f) = f$ with $\sum f > \alpha(C_7^{\boxtimes d})$.
- **Why 1D Factorized Products Fail (`Thm W31.4`):** Lifting a $C_7$-exclusive signed inequality like `Thm G78(c)` ($\eta_{\mathrm{eq}} = -0.094413$ on $C_7$ vs $+0.309017$ on $C_5$) via coordinatewise products $\prod_{j=1}^d \phi(x_j)$ triggers uncontrollable $(-1)^k$ parity flips across $d$ dimensions.
- **Concrete Ways to Couple Both Equations Globally (Track 1 Targets):**
  - **Non-factorized global $\{0, 1\}$ coupling:** Couple $f \in [0, 1]$ globally via binary free-energy / KL-divergence duality ($\sum_x [f(x)\log f(x) + (1-f(x))\log(1-f(x))]$) or global Hamming-shell / level-set weights that depend non-multiplicatively on the full $d$-dimensional difference vector $x - y$, so negative lobes are penalized exponentially rather than allowed to cancel across axes.
  - **Mandatory Pre-Flight Margin:** Any candidate global $\{0,1\}$-coupled dual MUST hold a **strict margin below $\vartheta(C_7)^d$ at $d = 4$ (`< 121.1508`) and $d = 5$ (`< 401.9427`)**—the exact dimensions where ALL 2-/3-point positive cones (`THETA + SA_3 + CLQ + MET`) snap identically to $\vartheta(C_7)^d$.

---

### Bridge 4 — Strassen's Asymptotic Spectrum $\Delta(\mathcal{G})$, `W32.3`, & the Haemers-27 Sacrifice Blueprint
- **The Exact Universal Complement-Sacrifice Geometry:**
  - Every complementary pair obeys $\alpha(G \boxtimes \overline{G}) \ge |V(G)|$.
  - On **Haemers-27** ($\mathrm{srg}(27,10,1,5)$) vs **Schläfli-27** ($\mathrm{srg}(27,16,10,8)$): Lovász gives $9 \times 3 = 27$. Haemers' minrank breaks $\vartheta(\mathrm{Haemers27}) = 9 \to 7$ **precisely by sacrificing** $\mathrm{Schlafli27}$ from $\vartheta = 3$ up to $\operatorname{minrk} \ge 27/7 > 3.857$ (actual $= 6$).
  - On **$C_7$ vs $\overline{C_7}$**: because $C_7 \to C_5$ is a valid graph homomorphism (`0-1-2-3-4-3-4-0`), $\overline{C_7} \le_{\mathrm{cohom}} \overline{C_5} \cong C_5$ in Strassen's co-homomorphism preorder. Hence any $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$ MUST satisfy:
    $$\Phi(\overline{C_7}) \;\in\; \big(1 + \sec(\pi/7) \approx 2.109916264,\;\; \sqrt{5} \approx 2.236067977\big].$$
- **What Breaks Both SDP Self-Duality AND Field-Rank Floors (`3.5`):**
  - All self-dual SDP/convex-corner/1-marginal quantum functionals stay tight on $\overline{C_7}$ ($\le 2.109916$), automatically locking $\Phi(C_7) \ge \vartheta(C_7)$.
  - All field-linear minrank / fractional Haemers / $s$-tensor fitting functionals sacrifice $\overline{C_7}$ too coarsely and hit the universal Grassmann submodularity floor $\mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5 > \vartheta(C_7)$.
  - **Structural Asymmetry to Exploit:** $C_7$ is **girth-7, triangle-free** ($\omega = 2$, zero $K_3, C_4, C_5, C_6$), whereas $\overline{C_7}$ is **triangle-dense** ($\omega = 3$, every vertex lies in 3 triangles). A genuinely new point in $\Delta(\mathcal{G})$ must detect **odd-hole sparsity vs dense clique-overlap asymmetry** through a **non-conic, non-field-linear** mechanism (e.g., genuinely multi-party / non-1-marginal nonlinear operator invariants, or non-additive combinatorial/semiring submultiplicative functionals) and immediately pass all 7 `W32.3` calibration graphs in `audit_suite.py`.

---

### Bridge 5 — Algebraic Beachhead: Exact Galois-Triple Factorization of `H_cyc (15, 4)`
- **First-Principles Discovery (Verified in `audit_suite.py`):**
  The canonical Tier-3 symmetric $d_{\mathrm{dual}} = 6$ cyclic parity-check matrix `H_cyc (15, 4)` over $\mathbb{F}_7$ has generator polynomial
  $$g(x) = \frac{x^{15}-1}{x^4 + 2x^3 + 4x^2 + x + 2} \equiv (3 + 2x)\big(1 + 2x^5 + 4x^{10}\big) \pmod 7.$$
- **Exact Structural Consequences:**
  1. Every dual codeword $h \in C_{\mathrm{cyc}}^\perp$ is an exact eigenmode of the 5-step shift:
     $$h_{j+5} \equiv 2 h_j \pmod 7, \qquad h_{j+10} \equiv 4 h_j \pmod 7 \qquad (j = 0, 1, 2, 3, 4).$$
  2. This proves in two lines why `H_cyc` is simultaneously **Active-Free** (every nonzero $h_j$ generates a coset of the Frobenius subgroup $\{1, 2, 4\} \subset \mathbb{F}_7^\times$, which always contains $4$ or $3$!) and has **$d_{\mathrm{dual}} = 6$** ($3$ Galois copies $\times$ minimum weight $2$ on the 5-block).
  3. **Exact Weight-3 Primal Edge Orbit Inside $E_U(H_{\mathrm{cyc}})$:** Because $1 + 2 + 4 = 7 \equiv 0 \pmod 7$, the five **Galois-triple vectors** $\pm v_j \in \{-1, 0, 1\}^{15}$ supported on $T_j = \{j, j+5, j+10\}$ with entries $(+1, +1, +1)$ or $(-1, -1, -1)$ all lie in $E_U(H_{\mathrm{cyc}})$ (`|E_U| = 6,386`).
  4. **Sharp Cycle-1 Diagnostic Dichotomy on `H_cyc (15, 4)`:**
     - Why `LP_coord = 0`: cyclic invariance forces $\delta_0 = \dots = \delta_{14}$, reducing coordinate perturbations to uniform scaling of $\alpha_1$.
     - **Surgical Non-Kronecker Attack:** Cyclic invariance does **NOT** merge pair distances $d \in \{1..7\}$ (especially **distance-5 pairs** linking $T_j$) or **3-body Galois-triple weights** ($e_j e_{j+5} e_{j+10}$ on $T_j$).
     - **Crucial Alternative Hypothesis (Same Parameters as `H_{15,4}^{priv_glue}`!):** Since `H_cyc` has the *exact* saturation rate $R = 4/15$ where `H_{15,4}^{priv_glue}(2,3)` saturated $\vartheta_7^{15}$, either cyclic pair/3-body perturbations achieve strict contraction (`margin > 0`), **OR** `H_cyc` itself is **globally Lovász-saturated** (which `audit_suite.py`'s `verify_saturation_witness` can certify in exact integer arithmetic!). Either resolution cracks Tier-3 wide open.
- **Linear $\to$ Nonlinear Bridge (Track 1C $\leftrightarrow$ Track 2):**
  Notice the duality: any $\mathbb{F}_7$-linear edge-free code $C = \ker(H)$ has `|E_U| = 0`, whereas `H_cyc` has `|E_U| = 6,386` populated by weight-3 Galois triples $T_j$. Conversely, if Track 2 builds nonlinear chiral packings via **coset unions of $\mathbb{F}_7$-subspaces** (breaking linearity by shifting fibers by nonlinear offsets, just as `Stage20Records` beat $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3}$ on $\overline{C_7}$!), then any $\mathbb{F}_7$-PFR / Marton-style bridge from $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ to $\Theta(C_7) < \vartheta(C_7)$ MUST control **small-doubling coset unions**—and Track 2's best $d=6,7,8$ chiral witnesses immediately provide empirical stress-tests for their additive doubling constant $|S + S|/|S|$ and Fourier Gowers uniformity!

---

## 3. Diagnostic Assumption Audit Matrix (Red-Team Check for Every Cycle 1–3 Proposal)

Every candidate reported by `dual-theorist` or `primal-architect` will be audited against this matrix **before** claiming progress:

| Prior Wall (`RESEARCH_CHRONICLE.md`) | Hidden Assumption That Caused Collapse | Red-Flag Telltale in a Disguised Proposal | Zero-Shared-Code Audit Test (`audit_suite.py`) |
| :--- | :--- | :--- | :--- |
| **Family A:** Conic / SDP / Copositive / `THETA+SA_3+CLQ+MET` / `N_+^{o(n)}` / 1-vtx Schrijver / `Las_2^+` | Matrix $\otimes$-closure or local 2-/3-point marginal positivity | Admits $d \ge 4$ tensor-power interior witness $M_4^{\otimes k}$; stays $\le 2.109916$ on $\overline{C_7}$ | `check_w32_3_gate()` + strict margin `< theta^d` at $d=4, 5$ |
| **Family B:** Minrank / Haemers / $\mathcal{H}_f^{\mathbb{F}}$ / $s$-tensor fitting / wire-network / CLP | Linear-algebraic fitting over a field $\mathbb{F}$ or $\boxtimes$-closed support | Grassmann submodularity / telescoping peeling floors $C_7$ at $\ge 3.5$ | `check_w32_3_gate()` (checks $\Phi(C_7) < 3.317667$ vs $3.5$ floor & Haemers-27 behavior) |
| **Family C:** Single-party `NPA_k` / 1-marginal cones $\mathcal{C}_m \supseteq \mathrm{SEP}_m$ / Rényi / Holevo / ONB stab. | Single-party POVM / 1-marginal state reduction / uniform VT collapse | Reduces to $\mathrm{Aut}(G)$-invariant concave functional on $\Delta(V)$ or stays tight on $\overline{C_7}$ | `check_w32_3_gate()` (tests `C_5 = sqrt(5)`, `C_7⊠C_7^c <= prod`, `C_7^c in (2.1099, sqrt(5)]`) |
| **Family D & E:** Equivariant cohomology / 2-,3-body torus / Galois norm / 1D Poisson / uncoupled 3-wave | Continuous signed relaxation (no $f^2=f$), coordinate factorization, or $\tau(C_7) \le 2$ | Fails soundness on $C_5$ / $C_7^3$ signed escape, or collapses at $d \ge 4$ | Exact soundness on certified $d=1..5$ records + `C_5`/`C_7^c` + strict $d=4,5$ margin |
| **Family F:** Single-term / Block-Kronecker Genus-2 MacWilliams / `LP_coord` | Factorized Kronecker dual weights or 1-coordinate perturbations | Gives `LP_coord = 0` on cyclic `H_cyc`; locks at $\vartheta(C_7)$ under Kronecker lift | `analyze_f7_parity_check()`, `compute_lp_coord_baseline()`, `verify_linear_dual_fft()`, `verify_saturation_witness()` |
| **Family G:** `baseR5` substitution / single lattices / perm quotients / hard $5^d$ walls / fake chirality | Reusing `baseR5`'s $C_5$+pendant orbit, $|\mathrm{Stab}|=|S|$, zero coordinate marginals, or shifted symmetry | `min_coord_marginal == 0`, $|\mathrm{Stab}| \ge 7$, $\chi_{\mathrm{inv}}(S) = |S|$, or $\vartheta_w(H_6)^{1/d} \le 3.259317$ | `verify_c7_indep_set()` (conflicts, raw & shift-invariant chirality, marginals, stabilizer, 5D fibers, FFT/3-wave) + `verify_port_realization()` |

---

## 4. Cycle Gate Verification Protocol
1. **Immediate Zero-Shared-Code Run:** When `dual-theorist` or `primal-architect` posts Cycle 1/2/3 results to `@cross-field-synth`, run independent verification via `audit_suite.py` (never importing track code).
2. **Exact Pass/Fail + Assumption Diagnosis:** Report exact verified metrics (never approximate prose claims), name the exact hidden assumption broken or hit, and flag any subtle pitfalls (e.g. fake shift-chirality, solver-trust SDP gaps, missing `W32.3` graphs, or `LP_coord` normalization mismatches).
3. **Cross-Track Translation:** Feed concrete quantitative signals across tracks for Cycle 2 (e.g., active-shell `wt >= 3` & bispectrum helicity from Track 2's best packings $\to$ Track 1's `{0,1}` duals; forbidden motifs / saturation geometry from Track 1's duals $\to$ Track 2's core/port search).
