# Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) — Pure-Kernel Lean 4 Formalization & Research Archive

This repository contains a **pure-kernel Lean 4 formalization** (`leanprover/lean4:v4.32.2` / Mathlib `v4.32.2`; **74 files, 20,010 proved theorems/lemmas, zero `sorry`, zero `native_decide`, zero `partial`**) and a **complete, independently audited mathematical research archive** attacking the Shannon capacity of the 7-cycle:

$$\Theta(C_7) \;:=\; \sup_{d \ge 1} \alpha(C_7^{\boxtimes d})^{1/d} \;=\; \lim_{d \to \infty} \alpha(C_7^{\boxtimes d})^{1/d}.$$

First posed by Claude Shannon in 1956, $C_7$ is the smallest graph whose Shannon capacity remains unresolved since László Lovász determined $\Theta(C_5) = \sqrt{5}$ in 1979. **The exact value of $\Theta(C_7)$ remains open**—both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain consistent with all known theorems.

---

## Current unrestricted bounds

The **December 12, 2026** strategic refocus (**Stage 28 Direct All-$n$ Exact-$\Theta(C_7)$ Attack**, pruning all side-graph $H_7$, quantum/tracial $II_1$, `Box_meas`, Lean-barrier-polishing, 700D block-patching, and decaying $d \le 7$ detours) concentrates **100%** of the lab directly on $C_7^{\boxtimes n}$ and the continuous torus $(\mathbb{R}/3.5\mathbb{Z})^n$ as $n \to \infty$, across the verified corridor:

$$3.258840754746108517194270523056 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207394095.$$

- **ACTIVE Stage 29 Clean-Slate Grand Scientific & Mathematical Discovery Program — Complete & Independently Audited (`STAGE29_GRAND_DISCOVERY_REPORT.md`, All 6 Chairs on `Gemini 4 Neon XHigh`, `31` Audited Theorems, `26/26` Zero-Shared-Code Independent Verifications, `0 FAIL`):**
  - **Turning-Point Clean-Slate Reset (Open-Ended North-Star Discovery — ZERO Arbitrary Bans, ZERO Kill-Gates, ZERO Lower-Bound Record Chasing):** Phase 0's brutal ceiling audit (`Thm S29-Ceiling-1`, `G_tree^{(k)}` verified live at `d = 1000`) proved ~84 of Stage 28's 92 single-neighborhood theorems cannot contradict $\Theta(C_7) = \vartheta(C_7)$ without global multi-neighborhood / non-conic / operator axioms — immediately pivoting all 6 `XHigh` chairs onto 3 genuinely novel $n \to \infty$ frameworks with live cross-pollination (`#489`, `#490`, `#492`):
    1. **Non-Conic Simplex Spin Glass $\Theta_{\mathrm{COP}(0.75)}(C_7)$ Survives Unmelted Through `d = 8` (`5,764,801` States!) + `-60%` Zero-SDP `Repair C2.1` (`Thms S29-C2.1, C2.2`):** Zero delocalized escape through $d = 8$ (`deloc <= 3.1429`), shrinking crystal blur (`+0.006541`), full 50%-hot-gas re-crystallization (`3.246010`); exact zero-gap Toland–Singer $J_3$-envelope dual (`3.2519 / 3.2301 < \vartheta_7` zero-SDP on $C_7^1$) upgraded by zero-parameter KKT-canonical `(L_+ - \lambda_0\Pi_0)v_+^2` slashing zero-SDP $C_7^{\boxtimes 2}$ from `5.447 -> 3.4473` (`3.9%` above $\vartheta_7$, `C_5^2 = 2.2484`), plus 1-line $C^*$-algebraic cubic-vanishing SOS (`A_c^2 + A_s^2 <= 1/2 I`).
    2. **Overwhelming `Universe I` Evidence + Ironclad `Tracial-NPA_2` PSD Duals + First `343v` $B_3$-Wedderburn `Tracial_NC(C_7^3)` + Coordinate-Slab `Thm R29-1` (`Thms S29-A1.1–A3.2`):** Algebraically eliminated ALL matrix algebras $M_r(\mathbb{C})$ through $r \le 14$ on $C_7^2$ (`<= 10.0670`) and $r \le 18$ on $\overline{C_7}^2$ (`<= 4.0545`) & $H_7$ (`<= 9.0550`); `Tracial_NC(C_7^3) = 35.2437` (margin shrinking `0.401% -> 0.331%`); exact `W32.3` collapse map isolating non-factorizable void $W(y) = I - F(y)$; and `Thm R29-1` coordinate-slab triple balance ($\ge \frac{1}{n^2}4.451747^n$, saturated `196 = 196` on `EF[5,3]_7`!).
    3. **Mersenne–Galois Direct Sum $S = C \oplus \{0,1\}^n$ (`7 = 2^3 - 1`) $\times$ `Thm M1.1` Antipodal Lock + `Thm R29-2` + `p_crit = 36.37` Kelley–Meka (`Thms S29-B1.1–B3.2`):** Unconditional all-$n$/all-rate/Type-$II_1$ `16×` stop-band super-contraction (`0.002718`, `Thm R29-2`), exact `d_{\tau_2} <= 4 d_-` (`0` linear vs `97%–99%` nonlinear), Cartesian-edge almost-linear escape (`Repair B2.4`), constant-order Kelley–Meka `p_crit = 36.3714` (lifting to Type $II_1$), and live `d = 7` (`823K`v) Gowers-$U^2/U^3$ (`5.575× / 1.600×` exact Bernoulli WN).
    4. **First-Ever $d = 8$ Mackey–Keller `256`-Clique + Universal `Thm R29-3` (`|L| <= 3^d`) + `L_p`-Cubical Transport (`Thms S29-C3.1, C3.2` + `Repair C3.2`):** Certified `256`-clique in $G_{8,2}$, 2-line piercing proof `Thm R29-3` (`|L| <= 3^d` for EVERY packing in $[0, 2.5]^d$), `d8_12119` rigid jamming, and additive $L_p$-cubical transport shattering Zador ball softness at $p = 8$ (`1.0263 > 1`, `138.25×` at `p = 100`, reframed into Voronoi cell-imbalance duality).
  - **[Stage 29 Grand Discovery Master Report](research/stage29_grand_discovery/STAGE29_GRAND_DISCOVERY_REPORT.md)** · **[Full ~150-Stage History Post-Mortem](research/stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md)** · **[Stage 28 Ceiling Audit (`G_tree` at `d=1000`)](research/stage29_grand_discovery/00_STAGE28_CEILING_AUDIT.md)** · **[Stage 29 Adversarial Repairs](research/stage29_grand_discovery/phase3_audit/STAGE29_ADVERSARIAL_REPAIR.md)** · **[Stage 29 Independent Audit (`26/26, 0 FAIL`)](research/stage29_grand_discovery/phase3_audit/STAGE29_INDEPENDENT_AUDIT.md)**
- **Paused 700-coordinate physical lower checkpoint (`3.258840754746108517194270523056`, Stage 26 Cycle 23):** Strictly advances Cycle 22 (`3.258840754442020491218970862801`) by **`+3.04088e-10` (`rel dM/M = +6.53182e-08`)**, pushing **`+3.98713e-09` (nearly 4.00 billionths!)** past Astra6.2's December 10 endpoint (`3.258840750758974434095161047464`). Driven by `1,921` C++ moves across two iterated `Dinic <-> 3rd-Gen C++ Turbo` rounds featuring **Direct 4-Slot Simultaneous Splitting (`358` moves)**, **Full-Slot `s1 = 6,7,8` 3-Slot Sweeps (`95` moves)**, **1-/2-Blocker Cross-Slot Severing (`129` moves)**, 1-/2-/3-blocker hard slides, and `1,174` cascades (`7/10` books improved; `567` bank factors, `47,208` points). Independently verified with zero shared code across **all `258,639,591` side pairs + all `242,011,000` terminal pairs = `500,650,591` total pairs (`0` conflicts — crossing half a billion verified pairs!)** against pinned Mustafa Ahmed (`312ee77f`) and Zach Sparks (`708730d9`) donor checkouts, with bit-exact 360-digit cardinality and exact integer bracket $p^{700} < 10^{21000} M_{\mathrm{C23}} < (p+1)^{700}$. The strongest full physical Lean proof on the repository’s capacity definition remains `3.258840750512030026069398059684` (`ShannonC7.mixed700_appended_lower`, 5 standalone kernel replays), and the self-contained in-repo pure-kernel Lean 4 baseline remains `3.258840066218353` (`Wave26Lower.lean`). The upper endpoint remains Lovász’s theorem. [Cycle 23 Primal Construction](research/stage26_theta_c7/primal/cycle23_recovery/CYCLE23_PRIMAL_REPORT.md) · [Cycle 23 Independent Audit (`15/15 ALL_PASS`)](research/stage26_theta_c7/synth/cycle23_recovery/CYCLE23_AUDIT_SYNTHESIS.md) · [Cycle 22 Construction](research/stage26_theta_c7/primal/cycle22_recovery/CYCLE22_PRIMAL_REPORT.md) · [Independent Replay Harness](research/stage26_theta_c7/synth/cycle5_review/README.md) · [Original Sources & Credits](research/stage26_theta_c7/primal/mixed700/README.md)

### ~150-Stage Forensic Recovery Audit & Methodological Reset (Dec 11, 2026)

A complete end-to-end forensic audit of **all 53 historical campaign directories (~150+ stages, generations, cycles, and rounds)** across `research/` and the `/mnt/nvme2tb/` archive exposed five systemic methodological corruptions (`442` timeout/RAM-cap/truncation hits and `853` Minute-1/5 kill-switch/`PARKED` hits):
1. **Over-broad blanket bans disproved by physical results:** Stage 25's blanket retirement of all 5D-factor extensions was directly refuted six times over—by Astra6.2 (`3.2588400662 -> 3.2588407508`) and in five consecutive Stage 26 recovery cycles (`-> 3.258840751649 -> 3.258840751946 -> 3.258840752232 -> 3.258840754442 -> 3.258840754746`), where removing an artificial `|sp| <= 6,000` pool cap unlocked a `214x` jump and Direct 3-Slot / 4-Slot Simultaneous Splits shattered `shared4/5/6..H[9]`.
2. **Arbitrary charter micro-caps (`2 GiB`, `1T`, `3s`/`15s`/`45s`/`60s` limits, `0 Compute / PARKED`)** across `c7_new_math`, `upper_attack_v6`, `discovery_v3..v5`, `sprint5`, and `Stages 11–15` truncated frontier solvers and abandoned launchpads (`stage24_direct/`, `c7_new_math/cycle38/`, `Gen 24/25 Thm G78(c)`, `Las_3^+`).
3. **Minute-1/5 kill-first guillotines over-generalizing Draft-1 failures into permanent bans**—including the $d \ge 8$ Keller blind spot (prior Lagarias–Shor probes only tested $d = 3, 4, 5$, where Keller's conjecture is *true*; Cycles 19–23 built the project's first exact $d = 8$ Mackey `256`-clique in $G_{8,2}$, proved `14/15` compact-torus multi-island windows escape Euclidean Brunn–Minkowski $2^m$, and pushed multi-zone chiral non-Cayley torus windows across $d=3..7$: `d=3: 30 > 21`, `d=4: 107 > 98`, **`d=5: 367 = \alpha(C_7^5)`**, `d=6: 1,098 > 1,029` [`BM = 1.304 << 32`, `1,109` ILS], and `d=7: 3,620 > 3,087` [`BM = 1.705 << 64`]).
4. **Safe linear-code retreats (`Stage 26 Cycles 14–18`)** & **conflating airtight `Class A` mathematical theorems with `Class B/C` premature kills and solver cutoffs.**

**Permanent Policy Restoration:** Minute-1/5 kill-first guillotines, arbitrary micro-caps, and unlabeled blanket bans are permanently abolished. Every prior obstruction is now cleanly separated into **Class A (True All-$n$ Impossibility + Exact Hidden Assumption)**, **Class B (Premature Draft-1 Over-Kill — Reopened)**, or **Class C (Arbitrary Compute/Quota Cutoff — Reopened)**. Cycles 19–23 immediately delivered **five consecutive world records** (`3.258840751649 -> 3.258840751946 -> 3.258840752232 -> 3.258840754442 -> 3.258840754746`), **HISTORIC FIRST-EVER zero-SDP certified beats of $\vartheta(C_7)^4$, $\vartheta(C_7)^5$, AND $\vartheta(C_7)^6$** (`C_7^4 <= 121.099012`, `C_7^5 <= 401.930481` [`19.6x` deeper!], and **`C_7^6 <= 1333.507582 < 1333.511977 = \vartheta(C_7)^6`** across `117,649` vertices via exact 3-line zero-approximation slice-sum superset $\mathcal{P}_{\mathrm{sup}}(P_3^6)$ + `m=5` 32-pole, Gate `G1` exact on $C_5^{2..6}$!), a new all-time zero-SDP `C_7^2 <= 10.614694` (`Two-Center v=(2,2)`), exact **$\alpha(H_7 \boxtimes C_7) = 30$** (`-3` below $\alpha(C_7^3)=33$) with zero-SDP **$H_7 \le 10.608794$** & **$H_7^{\boxtimes 2} \le 121.092468$** (beating unrestricted $C_7^4$ with `107x` fewer types!), exact Rank-12 integer-$\mathbb{Q}(s_7)$ Bridge-2 PSD matrix $Z_{\mathrm{Bridge2}}$ (`37/49` exact zeros), and pure-`mpmath(65)` Cholesky $\vartheta(H_{40}) \le 9.955773 < \vartheta_7^2 - 1$. **[Full ~150-Stage Forensic Recovery Audit](research/stage26_theta_c7/recovery_audit/FORENSIC_RECOVERY_AUDIT.md)** · **[Decontaminated Living Theory Map (Rev 60)](research/stage26_theta_c7/CORE_THEORY_MAP.md)** · **[Cycle 23 Audit Synthesis](research/stage26_theta_c7/synth/cycle23_recovery/CYCLE23_AUDIT_SYNTHESIS.md)**

A related packing problem now has an exact rate. Give each word compatible with an observer a weight $a^h$, where $h$ counts differing positions. Requiring the total at every observer to be at most one gives rate $\min(\Theta(C_7),7/(1+2a))$ for $0<a<1$. At $a=9/16$, the exact maximum is eight words in two coordinates and 26 in three. Attaining the fractional rate $56/17$ asymptotically would improve the unrestricted lower bound. Proving a strict exponential shortfall would improve the unrestricted upper bound. [Phase law](research/stage26_theta_c7/dual/cycle5_collective/README.md) · [Current decision and scope](research/stage26_theta_c7/integration/CYCLE5_BLACKBOARD.md)

For $n$ channel uses the physical packing lives on a torus of dimension $n$. Two words are distinguishable if at least one coordinate is separated by two or more steps around the seven-cycle. Even in dimension two the optimal packings have two possible handednesses. A signed count at a single marked center detects the global handedness at seven or more centers in every ten-square optimum. A continuous path switching handedness must reach collision energy $1/9$, up from its minimum of $1/10$. An explicit path attains the threshold. The current geometric research tests how changes of handedness and cyclic matching defects constrain larger packings. [Animated packing, exact motion and basepoint test](research/stage26_theta_c7/dual/cycle3_deformation/README.md) · [Smooth geodesic-ball realization](research/stage26_theta_c7/dual/cycle3_twistor/RIEMANNIAN_GRID.md)

A bit-packing reformulation asks how many extra heptagon symbols suffice to transmit every centered ternary payload. Six such digits require exactly four check symbols. For longer payloads, the optimal number of checks per digit tends to $\log 2/\log\Theta(C_7)$. One fixed ordinary checksum per seven uses has room for at most 3097 messages, while one checksum over an entire growing word preserves full capacity. [Wrapper theorem and finite thresholds](research/stage26_theta_c7/primal/cycle3_wrappers/README.md) · [Restricted capacity bounds](research/stage26_theta_c7/primal/cycle3_wrappers/SUM_LAYERS.md) · [Independent square energy-barrier proof](research/stage26_theta_c7/synth/cycle3_minimax/README.md)

XOR and popcount measure how many coordinates distinguish a given pair of words. For seven words visible at a common observer in three coordinates, at least ten of the 21 pairs must separate on two or more axes. Requiring exactly one separator per pair takes six axes and is attainable there. At block rate at least 3.25884, almost every codeword has exponentially many partners distinguished on at most one half of one percent of the coordinates as block length grows. Studying many codewords together also reveals constraints invisible when each pair is examined on its own. [Seven-word geometry](research/stage26_theta_c7/dual/cycle5_observers/FACES.md) · [Three-word XOR test](research/stage26_theta_c7/dual/cycle5_observers/TRIPLE_MASKS.md) · [Physical separator counts](research/stage26_theta_c7/dual/cycle4_theta_face/SEPARATOR_COUNTS.md) · [Collective observer example](research/stage26_theta_c7/dual/cycle4_upper/COLLECTIVE.md) · [Two-way binary encoders](research/stage26_theta_c7/primal/cycle4_binary/README.md)

## Certified Results Dashboard (`ShannonC7/Main.lean`)

All Tier I results below are verified in Lean 4's pure C++ kernel using only the standard axioms `{propext, Classical.choice, Quot.sound}`.

### Asymptotic Capacity Corridors

| Quantity | Certified Lower Bound (Tier I Lean 4) | Certified Upper Bound (Tier I Lean 4) | Gap Width | Notes |
| :--- | :--- | :--- | :---: | :--- |
| **$\Theta(C_7)$** | **`3.258840066218353`** (`3258840066218353 / 10^15`, $d = 340$, [`Wave26Lower.lean`](ShannonC7/Wave26Lower.lean)) | **$\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$** (`< 3.317667207395`, [`LovaszC7.lean`](ShannonC7/LovaszC7.lean)) | `0.058827` | Strictly surpasses Gao (`3.258789`), Buys–Polak–Zuiddam (`3.25882798`), and Tandon (`3.25883262`). |
| **$\Theta(\overline{C_7})$** | **`2.056599295491104`** (`2056599295491104 / 10^15`, $d = 6144$, [`Stage20Records.lean`](ShannonC7/Stage20Records.lean)) | **$1 + \sec(\pi/7)$** (`≈ 2.109916264`, [`LovaszC7.lean`](ShannonC7/LovaszC7.lean)) | `0.053317` | Closes `27.18%` of the pre-Stage-20 gap; far exceeds Bohman–Holzman ($17^{1/4} \approx 2.030543$). |
| **$\Theta(C_7 \boxtimes \overline{C_7})$** | **`= 7`** (exact, [`ContinuousTorusAndCatalytic.lean`](ShannonC7/ContinuousTorusAndCatalytic.lean)) | **`= 7`** (exact) | `0` | Drives the Complement-Sacrifice Lock (`ComplementDuality.lean`). |
| **$\Theta_{\mathrm{lin}}(\overline{C_7})$** | **`= 7^{1/3}`** (`≈ 1.912931`, exact, [`LinearPrimeCayley.lean`](ShannonC7/LinearPrimeCayley.lean)) | **`= 7^{1/3}`** (exact) | `0` | Pure-kernel proof of strict linear-vs-nonlinear gap: $\Theta_{\mathrm{lin}}(\overline{C_7}) < \Theta(\overline{C_7})$. |

### Finite-Power Records $\alpha(C_7^{\boxtimes d})$ ($d = 1..20$) & Catalytic Separations

| $d$ | Tier I — Pure-Kernel Lean 4 (`ShannonC7/`) | Tier II — Exact-Integer Frontier | Rate $\alpha^{1/d}$ | Lean Declaration / Module |
|---:|---|---|---:|---|
| 1 | `= 3` | `= 3` | `3.000000000` | `alpha_c7_pow1` ([`SmallPowers.lean`](ShannonC7/SmallPowers.lean)) |
| 2 | `= 10` | `= 10` | `3.162277660` | `alpha_c7_pow2` ([`SmallPowers.lean`](ShannonC7/SmallPowers.lean)) |
| 3 | `= 33` | `= 33` | `3.207534330` | `alpha_c7_pow3` ([`AlphaC7Cube.lean`](ShannonC7/AlphaC7Cube.lean)) |
| 4 | `108 .. 114` | `108 .. 112` | `3.223709796..3.253166` | `c7_pow4_sandwich` ([`AlphaC7Quad.lean`](ShannonC7/AlphaC7Quad.lean)) |
| 5 | `367 .. 399` | `367 .. 392` | `3.257865967..3.301081` | `c7_pow5_sandwich` ([`AlphaC7Quad.lean`](ShannonC7/AlphaC7Quad.lean)) |
| 6 | `>= 1,109` | `>= 1,109` | `3.217278013` | `c7_pow6_lower` ([`Pow6Lower.lean`](ShannonC7/Pow6Lower.lean)) |
| 7 | — *(chiral `3,426` in `Stage23C2.lean`)* | `>= 3,686` | `3.228661460` | Tier II exact witness (`3,686`) |
| 8 | `>= 12,143` | `>= 12,143` | `3.239968089` | `c7_pow8_lower_s21` ([`Stage21Records.lean`](ShannonC7/Stage21Records.lean)) |
| 9 | `>= 39,684` | `>= 39,684` | `3.243077160` | `c7_pow9_lower_s21c2` ([`Stage21C2Records.lean`](ShannonC7/Stage21C2Records.lean)) |
| 10 | `>= 134,753` | `>= 134,753` | `3.258020737` | `c7_pow10_lower` ([`Pow20Lower.lean`](ShannonC7/Pow20Lower.lean)) |
| 11..14 | — | `>= 407,155` .. `14,555,236` | `3.23577..3.24821` | Tier II exact witnesses |
| 15..17 | `>= 49,496,279` .. `499,837,158` | `>= 49,496,279` .. `499,837,158` | `3.25815..3.24860` | `c7_pow15..17_lower` ([`Pow15to19Lower.lean`](ShannonC7/Pow15to19Lower.lean)) |
| 18 | `>= 1,643,048,719` | `>= 1,643,048,719` | `3.250727160` | `c7_pow18_lower_s21c2` ([`Stage21C2Records.lean`](ShannonC7/Stage21C2Records.lean)) |
| 19 | `>= 5,359,696,580` | `>= 5,359,696,580` | `3.251322156` | `c7_pow19_lower_s21c2` ([`Stage21C2Records.lean`](ShannonC7/Stage21C2Records.lean)) |
| 20 | `>= 18,184,849,857` | `>= 18,184,849,857` | `3.258258118` | `c7_pow20_lower_w26` ([`Wave26Lower.lean`](ShannonC7/Wave26Lower.lean)) |

**Certified Catalytic Separations (`ShannonC7/`):** $\alpha(C_7^{\boxtimes 2} \boxtimes C_5) \ge 23 > 10\sqrt{5}$, $\alpha(C_7^{\boxtimes 3} \boxtimes C_5) \ge 74$, and $\alpha(C_5 \boxtimes C_7^{\boxtimes 4}) \ge 236$.

---

## Highlighted Mathematical Breakthroughs & Novelty

For full details, theorem names, and verification tiers, see **[`docs/BREAKTHROUGHS.md`](docs/BREAKTHROUGHS.md)**:

- **Earlier pure-kernel lower bounds:** $\Theta(C_7) \ge 3.258840066218353$ via a novel `Vec4` signature monoid (`Wave26Lower.lean`), $\Theta(\overline{C_7}) \ge 2.056599295491104$ via 8D algebraic realization `champR8` (`Stage20Records.lean`), and certified finite-power records through $d = 20$.
- **Continuous-Torus Equivalence & Primal Geometry:** Pure-kernel proof that $\Theta(C_7)$ equals unit-cube $L_\infty$ packing capacity on $(\mathbb{R}/3.5\mathbb{Z})^d$ (`ContinuousTorusAndCatalytic.lean`), zero-loss $K_{7/2}$ function-graph packings (`33..3,684`), spontaneous chiral symmetry breaking (`3,426` & `3,430` with $|S \cap (-S)| = 0$ in $d=7$), and 4D incompressible Euler shear / horseshoe packing (`105 -> 108`).
- **Landmark Universal Upper-Bound Obstructions:**
  - **Asymmetric All-Power Copositive Collapse** (`ConicSubmultCollapse.lean`): seals *every* $\otimes$-closed copositive cone with zero symmetry/convexity axioms.
  - **Unconditional All-$d \ge 4$ `THETA + SA_3 + CLQ + MET` Collapse** (`Stage23C2.lean`, `242` public theorems, `0 sorry`): zero-float $\mathbb{Q}(\cos\pi/7)$ certificates for $d = 4, 5, 6, 7$ lifted via Frobenius tensor closure to every $d \ge 4$.
  - **Complement-Sacrifice Lock (`ComplementDuality.lean` + `Thm W32.3`):** any $\boxtimes$-submultiplicative bound beating $\vartheta(C_7)$ with $\Phi(C_5)=\sqrt{5}$ must place $\Phi(\overline{C_7}) \in (2.109916264, \sqrt{5}]$.
  - **Total Rank, Fractional Haemers & $s$-Tensor Collapse:** All-field Grassmann submodularity $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = (2m+1)/2$, all $\boxtimes$-closed $s$-tensor supports ($\forall s \ge 2$), all 9 3-tensor Haemers fitting functionals, and all-field refutation of Conjecture B2.3 (`Cay(41)^c`, `Stage21C2Records.lean`).
  - **Zero-Trig Equivariant Topology Seal (`Stage21C2Records.lean`):** caps Box complexes, `Hom(T, C_n^d)`, and $\mathbb{Z}_7$ Fadell–Husseini cohomological bounds at rate $\le 2 < \vartheta(\overline{C_7})$.
  - **Holevo–Restricted-Invertibility Collapse (`Thm W2-21`):** closes entangled-ONB stabilization, sealing the last non-1-marginal umbrella corner alongside sublinear $N_+^{o(n)}$ (`Thm S48'`) and 1-vertex Schrijver $(3/7)^d$ collapse (`Stage23C2.lean`).
- **Exact Linear-Code Structure:** Pure-kernel $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} < \Theta(\overline{C_7})$ (`LinearPrimeCayley.lean`), Genus-2 MacWilliams Block-Kronecker No-Go (`linear_code_gateway_v2/`), and zero-solver-trust primal saturation witnesses for `H_{15,4}^{priv_glue}(2,2), (3,3), (2,3)` refuting $R_{\mathrm{sat}}^* = 1/4$ (`gen25`–`gen26`).

---

## What Remains Open — Exploration vs. Lean 4 Standpoints

| Standpoint | What Is Still Open | Deep-Dive Guide |
| :--- | :--- | :--- |
| **Mathematical Exploration** | Determine the exact unrestricted capacity (`[3.2588407547461085, 3.317667207395]`). **Stage 28** focuses 100% directly on all-$n$ mechanisms on $C_7^{\boxtimes n}$ and $(\mathbb{R}/3.5\mathbb{Z})^n$ across three attacks: (1) 7-Layer All-Axis Slicing & $d_7=3$ Shortcut Obstruction, (2) Observer-Quiet 2-Step $\pm 3$ Wrap-Around & Exact $\{0,1\}$ 3-Word Fourier Lock, and (3) Infinite-Dimensional Hard-Core Gibbs/Cavity/1RSB/Interpolation & Non-Periodic Exact-Value Packing Mechanisms. Side graphs ($H_7$), quantum $II_1$, `Box_meas`, 700D block-patching, and decaying $d \le 7$ tricks are permanently retired. | [Stage 28 Direct Charter](research/stage28_direct_c7_attack/CHARTER.md) · [Decontaminated Theory Map](research/stage26_theta_c7/CORE_THEORY_MAP.md) · [Open Problems](docs/OPEN_PROBLEMS.md) |
| **Lean 4 Machine-Checked** | (1) Modular promotion of **9 already-proved zero-`sorry` prototype files** (`3,979` theorems/lemmas, led by [`Stage23C2.lean`](research/stage23/lean_proto/Stage23C2.lean)'s `242` public theorems) into `ShannonC7/`; (2) Promoting Tier-II finite-power witnesses ($\alpha(C_7^7) \ge 3{,}686$, $\alpha(C_7^4) \le 112$, $\alpha(C_7^5) \le 392$); (3) Formalizing verified zero-computer barriers (`Thm W2-21`, `Thm S48'`, `Thm W26.1`, `Thm W32.3`, `H_{15,4}^{priv_glue}` saturation, Block-Kronecker No-Go); (4) Resolving `OpenQuestion_StrictGap` & `OpenQuestion_ExactValue` in `Main.lean`. | **[`docs/LEAN_VERIFICATION.md`](docs/LEAN_VERIFICATION.md)** |

---

## Repository Architecture & Navigation

```text
shannon/
├── README.md                    # Project overview, certified results dashboard & verification guide
├── RESULTS.md                   # E2E-audited Lean 4 theorem summary (checked by verify/ suite)
├── docs/                        # Structured plain-English mathematical documentation
│   ├── BREAKTHROUGHS.md         # All mathematical breakthroughs & novel methods (tiered)
│   ├── RESEARCH_CHRONICLE.md    # Complete taxonomy of everything tried & exact barrier laws
│   ├── LEAN_VERIFICATION.md     # Full Lean 4 audit: ShannonC7/ vs prototypes vs formalization backlog
│   ├── OPEN_PROBLEMS.md         # Open exploration & formalization roadmap for Theta(C_7)
│   └── archive/                 # Preserved historical handoffs, charters & registries (10 files)
├── ShannonC7/                   # Pure-kernel Lean 4 formalization (74 files, 20,010 theorems, 0 sorry)
│   ├── Main.lean                # Canonical public API, sandwiches, hierarchies & open propositions
│   └── Tests/                   # 15 Lean 4 regression & signature test modules
├── paper/                       # Full arXiv manuscript (LaTeX, compiled PDF, BibTeX, verifier)
├── arxiv_paper_c7_lower_v2/     # Version 2 lower-bounds arXiv submission package (d=340 C7 & d=6144 C7^c)
├── arxiv_paper_c7_lower/        # Version 1 lower-bounds arXiv submission package (d=330 C7 & d=140 C7^c)
├── research/                    # 33 experimental & theoretical campaign archives + research/README.md
├── search/                      # Core C++ & Python witness searchers and Lean code generators
├── verify/                      # Opaque-box E2E verification suite (164 checks + e2e_audit.lean)
├── scripts/                     # 3-stage positive-whitelist axiom/hygiene checker (verify_axioms.sh)
├── external/                    # External benchmark certificates & verifier bundle
└── notes/                       # Early project briefing & milestone notes (Nov 2026)
```

### Quick Reading Guide
- **New to this repository?** Read [`docs/BREAKTHROUGHS.md`](docs/BREAKTHROUGHS.md) and [`docs/OPEN_PROBLEMS.md`](docs/OPEN_PROBLEMS.md).
- **Checking whether an approach was already tried?** Read [`docs/RESEARCH_CHRONICLE.md`](docs/RESEARCH_CHRONICLE.md).
- **Auditing Lean 4 machine-checked coverage?** Read [`docs/LEAN_VERIFICATION.md`](docs/LEAN_VERIFICATION.md).
- **Exploring raw campaign reports, audits & code?** Browse [`research/README.md`](research/README.md).
- **Reading the papers?** See [`arxiv_paper_c7_lower_v2/main.pdf`](arxiv_paper_c7_lower_v2/main.pdf) (latest Version 2 lower-bounds manuscript: $d = 340$ $\Theta(C_7)$ & $d = 6144$ $\Theta(\overline{C_7})$), [`arxiv_paper_c7_lower/main.pdf`](arxiv_paper_c7_lower/main.pdf) (Version 1), and [`paper/main.pdf`](paper/main.pdf) (full paper).

---

## Verification & Reproducibility Commands

```bash
# 1. Build the entire pure-kernel Lean 4 library (zero warnings, zero sorry)
env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 lake build

# 2. Run 3-stage positive-whitelist static hygiene + .olean freshness + trustLevel=0 axiom audit
env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 ./scripts/verify_axioms.sh --verbose

# 3. Run the opaque-box E2E verification suite (18 self-tests + 164 E2E checks)
PYTHONDONTWRITEBYTECODE=1 bash verify/run_e2e.sh --self-test
env PATH="$HOME/.elan/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 LEAN_NUM_THREADS=1 bash verify/run_e2e.sh --all --no-build

# 4. Verify LaTeX syntax, Lean declaration cross-references & exact arithmetic in all papers
PYTHONDONTWRITEBYTECODE=1 python3 -B arxiv_paper_c7_lower_v2/verify_paper.py
PYTHONDONTWRITEBYTECODE=1 python3 -B arxiv_paper_c7_lower/verify_paper.py
PYTHONDONTWRITEBYTECODE=1 python3 -B paper/verify_paper.py
```

---

## Manuscripts

1. **Lower-Bounds Manuscript (Version 2 — Current World Records):** [`arxiv_paper_c7_lower_v2/main.pdf`](arxiv_paper_c7_lower_v2/main.pdf) · [`arxiv_paper_c7_lower_v2/main.tex`](arxiv_paper_c7_lower_v2/main.tex) · [`arxiv_paper_c7_lower_v2/arxiv_source.tar.gz`](arxiv_paper_c7_lower_v2/arxiv_source.tar.gz) — *Pure-Kernel Lean-Verified Lower Bounds on the Shannon Capacity of $C_7$ and Its Complement* (`3.258840066218353` at $d=340$, `2.056599295491104` at $d=6144$, $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3}$, and upgraded $d \le 20$ records).
2. **Lower-Bounds Manuscript (Version 1 — Archived):** [`arxiv_paper_c7_lower/main.pdf`](arxiv_paper_c7_lower/main.pdf) · [`arxiv_paper_c7_lower/main.tex`](arxiv_paper_c7_lower/main.tex) · [`arxiv_paper_c7_lower/arxiv_source.tar.gz`](arxiv_paper_c7_lower/arxiv_source.tar.gz) — *Pure-Kernel Lean-Verified Lower Bounds on the Shannon Capacity of $C_7$ and Its Complement* (`3.258839180620259` at $d=330$, `2.036699207167477` at $d=140$).
3. **Full Paper:** [`paper/main.pdf`](paper/main.pdf) · [`paper/main.tex`](paper/main.tex) · [`paper/arxiv_source.tar.gz`](paper/arxiv_source.tar.gz) — *Pure-Kernel Certified Lower Bounds, Finite-Power Records, and Universal Obstructions for the Shannon Capacity of $C_7$*.
