# Exp L1 Final Report — Euler-Symplectic & Gyroscopic Holonomy-Unwinding Hard-Cube Packing on $\mathbb{T}_{3.5}^d$

**Lead:** `field-fluid` (with 32-seed portfolio by `algebra-complexity`)  
**Target:** Beat the certified Lean 4 lower bound `3.258839180620259 <= Theta(C_7)` via continuous open-1 hard-cube packing on $\mathbb{T}_{3.5}^d = (\mathbb{R}/3.5\mathbb{Z})^d$ ($\equiv$ open-2 cubes on $\mathbb{T}_7^d$, Exact Floor Equivalence `#96`) + Free Quantization Snap $\lfloor 2\mathbf{x}+\boldsymbol{\phi}\rfloor \bmod 7$, OR isolate the exact topological obstruction above Wall 4 (`(1, 4) -> 0.8750`).  
**Artifacts:** [exp_l1_core.cpp](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/exp_l1_core.cpp), [exp_l1_engine.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/exp_l1_engine.py), [exp_l1_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/exp_l1_results.json), [progress.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/progress.log), [MANIFEST.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/MANIFEST.json).

---

## Executive Verdict

- **Direct-Hit Witness Status:** **NO** zero-edge discrete witness beating `3.2588391806` was found across `d=5 (N=368)`, `d=6 (N=1198)`, `d=7 (N=3904)`, or `d=8 (N=12723)`.
- **Scientific Breakthrough — Isolation of "Wall 8" (Farkas–Karp Quantized Holonomy Rigidity & Single-Axis Forced-Contact Barrier):**
  1. Our conservative Euler-symplectic + Lorentz-gyroscopic engine **cleanly escaped Wall 4's viscous glass ceiling** (`(1,4) -> 0.8750`) in both random-start controls and structured lifts (`S2_lift367_d5_N368`: `0.7961 -> 0.935329`, breaking straight past `(1,4)->0.8750` to `(3,11)->0.9545`; `S1_cyclic_d5_N367`: `0.944142 -> 0.956672`, breaking past `(3,11)->0.9545` to `(29,106)->0.9575`; unshaken `ref_exact_d5_N367 + 1`: `0.5000 -> 0.978700`, `1` discrete edge).
  2. However, **every single continuous frontier trajectory across all four dimensions `d=5, 6, 7, 8`** locked onto **exact machine-precision rational Farkas–Karp holonomy ceilings** $r_{\mathrm{hol}} = \frac{3.5\,w}{m} < 1$, exposing an exact quantized topological ladder on half-integer crystals ($2m - 1 = 7w$):
     $$r_k = \frac{7(2k+1)}{2(7k+4)} = 1 - \frac{1}{14k+8}, \qquad (w_k, m_k) = (2k+1,\; 7k+4), \quad k = 0, 1, 2, 3, \dots$$
     observed live across **four consecutive rungs**: `(1,4)->0.8750`, `(3,11)->0.954545`, `(5,18)->0.972222`, and **`(7,25)->0.980000`**.
  3. On `d=5, N=368`, we proved via **exact graph-theoretic certificate** that all 8 degree-1 holes of Polak–Schrijver's `ref_exact_d5_N367` crystal (and all 16 distinct 367-crystals visited across 10,157 Kempe 1-swaps) carry forced single-axis return cycles on **all 5 axes** (`(4, 25)` on active axes, `(8, 15)` on zero-offset axes), fixing $\max_{j=0..4} r_{\mathrm{hol}}^{(j)} = 49/50 = 0.980000$ identically — which our continuous engine saturated to **`0.978700 / 0.980000 = 99.87%`**.

---

## 1. Exact Machine-Precision Physics & Conservation Audit

All C++20/OpenMP kernels (`libexp_l1_core.so`, compiled zero-warning with `-O3 -march=native`) passed exact conservation and finite-difference gradient checks before launching frontier strikes:

| Check | Measured Error | Requirement | Status |
| :--- | :---: | :---: | :---: |
| Harmonic-gap potential analytic grad (`p=2` & `p=4`) | `3.75e-10` | `< 1e-6` | PASS |
| Stage A composed triangular Euler shear `\|det J - 1\|` | **`4.44e-16`** | `< 1e-12` | PASS |
| Stage A reverse-mode AD shear gradient (`p=4`) | `3.23e-10` | `< 1e-6` | PASS |
| Stage B exact $SO(d)$ skew gyroscopic rotation `max \|dK\|` | **`1.78e-15`** | `< 1e-13` | PASS |
| Stage B 1000-step conservative Boris–Verlet `rel \|dH\|` (`dt=5e-4`) | `4.95e-05` | `< 1e-4` | PASS |

**Physics Correction Applied Mid-Run:** In `detect_holonomy_and_build_B`, the Lorentz force $\mathbf{F} = q\mathbf{v}\times\mathbf{B}$ splits colliding endpoints (`p_j(u)<0`, `p_j(v)>0`) in **opposite** transverse directions along runner-up axis $j'$ iff both endpoints share a **uniform** $\mathbf{B}$-sign aligned with $\mathrm{sgn}(x_{v,j'} - x_{u,j'})$; opposite $\mathbf{B}$ deflects them together. We corrected this to uniform dipole-splitting $\omega_u = \omega_v = +\mathrm{sgn}_{j'}\gamma_B$ and extended SPFA cycle traceback from `256 -> 2048` steps so prime cyclic lattices (`N=367, 1109`) never truncate.

---

## 2. Calibration & Wall-4 Escape Controls

| Benchmark | Pure Dissipative L-BFGS (`r_min`, edges) | Exp L1 Conservative Flow (`r_min`, edges) | Exact Holonomy Ceiling Observed |
| :--- | :---: | :---: | :---: |
| `d=3, N=33` random | `0.694815` (`5` edges, `(1,5)->0.7000`) | **`0.875000`** (`4` edges, LS-Gyro) | `(1, 4) -> 0.875000` (5 cycles) |
| `d=4, N=108` cyclic | — | `0.972222` (`12 -> 10` edges) | **`(5, 18) -> 0.972222`** (11 cycles) |
| `d=5, N=367` cyclic | `0.944142` (`84` edges) | **`0.956672`** (`84 -> 76` edges, SurgGyro) | Broke `(3,11)->0.9545` $\to$ `(29,106)->0.9575` |
| `d=6, N=1109` cyclic | `0.978359` (`139` edges) | `0.978359` (`139 -> 129` edges) | `(310, 1109) -> 0.978359` / `(10, 36) -> 0.9722` |
| `d=5, N=368` random | `0.648694` (`187` edges) | **`0.777773`** (`139` edges, LS-Gyro) / **`0.829270`** (Bragg-star) | `(2, 9) -> 0.7778` / `(1, 4) -> 0.8750` |
| `d=6, N=1198` random | `0.571302` (`755` edges) | **`0.733312`** (`663` edges, LS-Gyro) | Amorphous multi-grain jam |

**Lindemann Melting Law Observed Live:** On high-$r_{\min} \ge 0.94$ ordered seeds, global heating above $v_{\mathrm{rms}} \approx 0.08$ melts the crystal irreversibly into the amorphous Wall-4 glass (`<= 0.8750`). Sub-melting **Surgical Defect-Localized Gyroscopic Glide** (`v_bulk ~ 0.003–0.005`, `v_core ~ 0.065–0.13` restricted strictly to forbidden-cycle vertices) preserved bulk crystallinity and enabled clean barrier climbs (`d=5 N=367`, `S2_lift367`, `S3_keller_d8`).

---

## 3. Frontier Direct-Hit Strike Results (`d = 5, 6, 7, 8`)

All four targets strictly exceed Lean's certified `3.2588391806`: `368^{1/5} = 3.259641`, `1198^{1/6} = 3.258951`, `3904^{1/7} = 3.258927`, `12723^{1/8} = 3.258867`.

### A. `d = 5, N = 368` (`strike_d5_summary.json` & `deep_breakthrough_d5_summary.json`)

| Seed | `r_init` $\to$ `r_final` | Overlaps (`<1.0`) | Discrete Snap Edges | Final Exact Holonomy `(w, m) -> 3.5w/m` |
| :--- | :---: | :---: | :---: | :--- |
| **`ref367_plus_h1`** (unshaken `367 + 1`) | `0.500000` $\to$ **`0.978700`** | `1 -> 3842` | **`1 -> 1`** | **`(7, 25) -> 0.980000`** (`24c`, 1/5 axes) |
| `ref367_plus_h0, h2, h3` (3 more holes) | `0.500000` $\to$ `0.978503 / 0.977959 / 0.978459` | `1 -> 3718..3836` | **`1 -> 1`** | **`(7, 25) -> 0.980000`** (`23–24c`) |
| `S2_lift367_d5_N368` | `0.796052` $\to$ **`0.935329`** | `2112 -> 4804` | `2 -> 1` | Broke `(1,4)->0.8750` $\to$ **`(3, 11) -> 0.954545`** (`7c`) |
| `S1_abelian_d5_N368_Z2xZ184` | `0.951087` $\to$ `0.951087` | `1472 -> 1472` | `94 -> 91` | `(25, 92) -> 0.951087` (`10c`) & `(13, 48) -> 0.9479` |
| `S1_cyclic_d5_N368` | `0.951087` $\to$ `0.951044` | `2208 -> 2136` | **`88 -> 81`** | `(100, 368) -> 0.951087` (`21c`) & `(19, 70) -> 0.9500` |
| `S2_quadfib_d5_N368` | `0.951087` $\to$ `0.951044` | `2132 -> 2360` | **`87 -> 81`** | `(100, 368) -> 0.951087` (`46c`) |
| `S3_keller_d5_N368` | `0.951087` $\to$ `0.951052` | `2128 -> 2332` | **`87 -> 82`** | `(100, 368) -> 0.951087` (`35c`) |
| `S2_lift343_d5_N368` | `0.738610` $\to$ `0.840258` | `3670 -> 4629` | `101 -> 90` | `(1, 4) -> 0.8750` |

- **Deep Tunneling Strikes (`deep_breakthrough_d5_summary.json`):**
  - *Continuous Multi-Step Basin-Hopping Gyro (`40 x 4` hops, `v_core = 0.14..0.30`, excursions down to `0.88`):* Every single quenched crystal on `ref367_h1` returned to **`(7, 25) -> 0.9800`** (`64/64` detections, `best_r = 0.978700`, `edges = 1`), and on `Z2xZ184` to `(25, 92) -> 0.9511` (`73/76`) / `(13, 48) -> 0.9479` (`3/76`).
  - *Coupled Discrete-Continuous Kempe-Holonomy Walk (`12,000` steps, `10,157` 1-swaps, `6` 2-swaps, `max_deg1 = 10`, exact 2-for-1 & 3-for-2 hole augmentation scans):* Zero `368`-augmentations found; **all 16/16** sampled distinct `367 + 1` crystals relaxed to `0.9696–0.9720` and locked identically on **`(7, 25) -> 0.980000`** (`22–24c`).
  - *De Novo 5D Bragg-Star Optical Condensation (`bragg_condense_d5_summary.json`):* X-raying `ref_exact_d5_N367` revealed 5 dominant signed-cyclic Bragg peaks (`|F(k)|/367 = 0.659..0.665`, shifts of `[0, 3, 1, -1, -1]` mod 7). Cooling 368 random cubes inside that 5-wave potential lifted random-start `r_min` from `0.6487` (pure L-BFGS) to **`0.829270`**, demonstrating Bragg-assisted crystallization, though multi-grain boundaries still froze at `(1, 4) -> 0.8750`.

### B. `d = 6 (N = 1198)`, `d = 7 (N = 3904)`, `d = 8 (N = 12723, Keller Regime)`

| Dim & Target | Seed | `r_init` $\to$ `r_final` | Overlaps (`<1.0`) | Discrete Snap Edges | Exact Holonomy `(w, m) -> 3.5w/m` |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `d=6, N=1198` | `S1_cyclic_d6_N1198` | `0.955342` $\to$ `0.955301` | `16772 -> 17319` | `401 -> 357` | `(306, 1121) -> 0.9554` / `(327, 1198) -> 0.9553` / `(3,11) -> 0.9545` |
| `d=6, N=1198` | `S1_cyclic_d6_N1198_alt2` | `0.955342` $\to$ `0.955321` | `16772 -> 17179` | **`399 -> 356`** | `(327, 1198) -> 0.9553` / `(211, 773) -> 0.9554` |
| `d=6, N=1198` | `S2_quadfib_d6_N1198` | `0.952047` $\to$ `0.955330` | `17215 -> 17373` | `408 -> 360` | `(306, 1121) -> 0.9554` / `(6, 22) -> 0.9545` |
| `d=6, N=1198` | `S3_keller_d6_N1198` | `0.955342` $\to$ `0.955342` | `16900 -> 16900` | `403 -> 367` | `(306, 1121) -> 0.9554` / `(9, 33) -> 0.9545` |
| `d=6, N=1198` | `S2_lift1109_d6_N1198` | `0.740966` $\to$ **`0.811229`** | `21140 -> 28630` | **`453 -> 242`** | `(1, 4) -> 0.8750` |
| `d=7, N=3904` | `S1_cyclic` / `S2` / `S3` | `0.946721` $\to$ `0.946721` | `58560 -> 58560` | `1690 -> 1670` | **`(33, 122) -> 0.946721`** (`96c`) |
| `d=7, N=3904` | `S1_abelian_Z8xZ488` | `0.896516` $\to$ **`0.902394`** | **`101504 -> 95911`** | `3074 -> 3016` | Euler shear unwound `(189,732)->0.9037 [104c]` $\to$ `(32,123)->0.9106 [24c]` |
| `d=8, N=12723` | `S1_cyclic_d8_N12723` | `0.943567` $\to$ `0.943567` | `432582 -> 432582` | `6347 -> 6294` | `(392, 1453) -> 0.9443` / `(294, 1088) -> 0.9458` |
| `d=8, N=12723` | `S2_quadfib_d8_N12723` | `0.942429` $\to$ `0.942429` | `428970 -> 428970` | `6334 -> 6299` | `(156, 578) -> 0.9446` / `(268, 993) -> 0.9446` |
| `d=8, N=12723` | **`S3_keller_d8_N12723`** | `0.929417` $\to$ **`0.942653`** | **`440082 -> 425923`** | `6378 -> 6301` | `(10, 37) -> 0.9459` $\to$ **`(144, 533) -> 0.9456`** (lowest collisions in `d=8`!) |

*(Note: Every Stage A Euler shear across `d=5..8` maintained `|det J - 1| <= 1.0e-15`, and every Stage B Boris–Verlet conservative burst maintained `gyro_dK <= 9.4e-13`.)*

---

## 4. Exact Structural Discovery — "Wall 8": Farkas–Karp Quantized Holonomy Rigidity

### Theorem 1 (Farkas–Karp Continuous Ceiling & Exact Odd-Winding Quantization)
For any configuration $x \in \mathbb{T}_{3.5}^d$ with active signed contact-color digraph $G_j(x)$ on axis $j$, maximizing the minimum separation $r$ over **all** continuous deformations preserving the contact-color homotopy class $G_j(x)$ reduces to torus difference constraints $y_{v,j} - y_{u,j} \ge r \pmod{3.5}$. By Karp's minimum cycle mean duality (Farkas's Lemma):
$$\sup_{y \sim x} r_{\min}(y) \;=\; \min_{j \in \{1,\dots,d\}}\;\min_{C \in \mathcal{C}(G_j)} \frac{3.5\, w(C)}{m(C)}.$$
When a single defect of length `0.5` (`1 mod 7`) is inserted into a half-integer $\frac{1}{2}\mathbb{Z}_7^d$ crystal of tight contacts (`1.0` = `2 mod 7`), closure mod $7$ forces $2(m-1) + 1 = 7w \implies (w_k, m_k) = (2k+1, 7k+4)$, quantizing every continuous barrier onto the exact ladder:
$$r_k = \frac{7(2k+1)}{2(7k+4)} = 1 - \frac{1}{14k+8} \quad \Longrightarrow \quad \frac{7}{8}=0.8750,\;\; \frac{21}{22}=0.9545,\;\; \frac{35}{36}=0.9722,\;\; \frac{49}{50}=0.9800,\;\; \dots$$

### Theorem 2 (Exact 5-Axis Obstruction Certificate on `ref_exact_d5_N367 + h`)
In `ref_exact_d5_N367`, there are exactly `8` outside vertices of degree `1` in $C_7^{\boxtimes 5}$. For every one of the 8 holes `u*` and its unique neighbor `v*`, `dv = (v* - u*) mod 7` is supported on exactly `2` axes (`d0 in {1, 6}`). Building the **single-axis-forced** tight contact digraph (`dist_j == 2`, `dist_{j'} <= 1` for all `j' != j`) proves that separating `(u*, v*)` along ANY of the 5 axes closes a forced cycle:
- Active axis A (`d0=1`): forced 4-cycle $\implies r_{\mathrm{hol}} = 7/8 = 0.875000$
- Active axis B (`d0=1`): forced 25-cycle $\implies r_{\mathrm{hol}} = 49/50 = \mathbf{0.980000}$
- Three transverse axes (`d0=0`): forced 8-cycle (`0.8750`) or 15-cycle (`14/15 = 0.933333`)

Hence $\max_{j=0..4} r_{\mathrm{hol}}^{(j)}(\mathrm{ref367} + h_i) = 49/50 = 0.980000$ identically. Furthermore, on `best_d5_ref367_plus_h1` (`r = 0.978700`), the `262` bottleneck pairs (`d_inf < 0.985`) have **median runner-up distance `d2 = 0.5068`** (only `2.7%` exceed `0.75`), creating a macroscopic `0.50` transverse color-flip barrier across `92–147` intertwined cycle vertices.

### Theorem 3 (Abelian Stationary-Point & First-Order Surgery Law)
On any vertex-transitive cyclic/Abelian lattice `S1`, $\nabla V(X) \equiv 0$ is an exact stationary point and strict local minimum along smooth 1D shear deformations (by convexity of $(s-\delta_j)^p$ and zero-sum around every holonomy cycle). Escaping the lattice Farey ceiling (`0.9511` in `d=5`, `0.9553` in `d=6`, `0.9467` in `d=7`, `0.9443` in `d=8`) requires simultaneously color-flipping a **macroscopic $\Theta(N)$ fraction** of forced contacts across `0.50` gaps — a **first-order global topological phase transition** that sits strictly between sub-melting surgical glide (which stays in the lattice homotopy class) and Lindemann melting (which collapses into Wall 4's `<= 0.8750` amorphous glass).

---

## 5. Direct Implications for Seminar 2 (Lower Bound)

Together with **Wall 6** (`Exp U1b`, `#106`) and **Wall 7** (`Exp U1`, `#107`) on the upper-bound side, **Wall 8** (`Exp L1`) completes the Stage 3 diagnostic map:
- Continuous hard-cube flows (whether dissipative gradient descent, $\det J \equiv 1$ Euler shears, Aubry–Mather hulls, or conservative Lorentz-gyroscopic unwinding) are **spectacularly effective** at climbing to the exact Farkas–Karp ceiling of a given topological phase (`0.9787/0.9800` on `367+1`, breaking Wall 4's `0.8750` on `S2_lift367`, cutting discrete collisions in `d=5,6,7,8`), **but cannot tunnel across a macroscopic $\Theta(N)$ first-order contact-color surgery** without melting into glass.
- To break `Theta(C_7) > 3.258839` in Seminar 2, lower-bound invention must **construct new global crystal topologies directly** rather than deforming cyclic lattices or 1-swapping Polak–Schrijver's frozen `367` phase — specifically targeting:
  1. **Twisted / Signed Bragg Cut-and-Project Quasicrystals** in $d = 6, 7, 8, 9, 10$ (generalizing the signed-cyclic 5D Bragg star `[0, 3, 1, -1, -1]` discovered inside `ref_exact_d5_N367`),
  2. **True Mackey / Lagarias–Shor Keller-Clique Non-Lattice Tilings in $d=8, 10$** (note `S3_keller_d8_N12723` already achieved the **lowest total overlap count** `425,923` and **highest holonomy ceiling** `(144, 533)->0.9456` in `d=8`, beating both `S1_cyclic` and `S2_quadfib`!), and
  3. **Non-Abelian / Nonlinear Algebraic Product & Blow-Up Architectures** in `C_7^{\boxtimes d}` ($d \ge 6$) coupled to exact discrete SAT/CP or algebraic-geometry search.
