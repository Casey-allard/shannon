# Stage 25 Living Discovery Map: Exact Shannon Capacity of the 7-Cycle ($\Theta(C_7)$)

**Campaign Directory:** `/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/`  
**Maintainer:** Swarm Coordinator (updated after Cycle 2 + Sprint 2.5 Zero-Shared-Code Audit)  
**Policy:** Clear, plain-English mathematics only—no cryptic shorthand or seal-ID compression.

---

## 1. Exact Target & Certified Ground Truth

The central open problem is determining the exact Shannon capacity of the 7-cycle:
$$\Theta(C_7) := \sup_{d \ge 1} \alpha(C_7^{\boxtimes d})^{1/d} = \lim_{d \to \infty} \alpha(C_7^{\boxtimes d})^{1/d}.$$

### Pure-Kernel Lean 4 Certified Corridor (`ShannonC7/Main.lean`) & Stage 25 Verified Breakthroughs
- **Primary Target:**
  $$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.317667207394096 < 3.317667207395.$$
  Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain consistent with every known theorem. Corridor width: `0.058827` (`1.77%` of $\vartheta(C_7)$).
- **Complement & Product Identities:**
  - $\Theta(\overline{C_7}) \in [2.056599295491104,\; 1 + \sec(\pi/7) \approx 2.109916264]$.
  - $\Theta(C_7 \boxtimes \overline{C_7}) = 7$ (exact).
  - $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} \approx 1.912931 < \Theta(\overline{C_7})$ (exact).
  - $\Theta_{\mathrm{lin}}(C_7) \in [7^{3/5} \approx 3.214096,\; \vartheta(C_7) \approx 3.317667]$ (open).
- **Stage 25 Zero-Shared-Code Verified Finite-Power & Structural Breakthroughs:**
  - **$d = 6$ ALL-TIME GENERAL RECORD BROKEN (Stop Condition 2 — Promoting to Pure-Kernel Lean 4):** **$\alpha(C_7^{\boxtimes 6}) \ge 1{,}118$** (`r = 3.221615`, **`+9` over `Pow6Lower.lean`'s `1,109`**), realized by two provably distinct maximal strictly chiral full-torus crystals (`primal/d6_chiral_1118_champion.json` & `primal/d6_cycle2_champion.json`; `raw = 0`, `stab = 1`, `free = 0 / 117,649`, `min1d = 95`), rigidity-confirmed across `10,000+` exact `OPT` Max-Shear cavities and `672` complete 5D torus hyperplane solves.
  - **$d = 7$ NEW CHIRAL FULL-TORUS RECORD (Promoting to Pure-Kernel Lean 4):** **$\alpha(C_7^{\boxtimes 7}) \ge 3{,}674$** (`r = 3.230767`, **`+248` over `Stage23C2`'s `3,426`**, **`+244` over `3,430`**, only `12` shy of `3,686`; `primal/d7_chiral_3674_champion.json`; `raw = 0`, `max_c = 17.0%`, `min1d = 435`, `stab = 1`, `free = 0`).
  - **$d = 8$ NEW NON-`baseR5` CHIRAL RECORD:** **$\alpha(C_7^{\boxtimes 8}) \ge 12{,}119$** (`r = 3.239167`, `raw = 0`, `min1d = 1,105`, `stab = 1`, `24` shy of `12,143`; `primal/d8_venn_v2x4_12119.json`, realized as $V_2(3) \boxtimes V_4(5)$).
  - **FIRST `{0,1}`-Coupled Fourier Dual Beating BOTH $\vartheta(C_7)^4$ AND $\vartheta(C_7)^5$ (`WrapSlab`):** Independently certified (`dual/c2_wrap_slab_certs_d345.json`): `C_7^3 <= 34.997620 < 36.517283`, **`C_7^4 <= 119.149067 < 121.152193`** (`-1.653%`, `20×` deeper than Cycle 1), and **`C_7^5 <= 401.746263 < 401.942659`** (`-0.0489%`, unlocked specifically by quadratic Parseval $\widehat{W}(0) = 1$).
  - **Cycle-2 Non-Conic Probe Self-Catch (`Phi_T` — Withdrawn for $\Theta$, `#27`):** Fractional `{K_1, C_5, Haemers-27}` Co-Homomorphism Tower `Phi_T` passed Level-1 $\alpha$ calibration and exact catalysis **$\alpha(C_5 \boxtimes \mathrm{Haemers\text{-}27}) = 13 > 12$** (`OPTIMAL`), **HOWEVER** `dual-theorist` caught in `#27` (confirmed by `theory-integrator` `#30`) that multiplying $\vartheta(C_5)^a \cdot \mathcal{H}_f(H)^b$ is **UNSOUND for $\Theta$** because $\Theta$ is not submultiplicative (Haemers 1979), and single-bound co-homomorphisms obey a 1-line no-go (`Thm W30.4`). Withdrawn cleanly before wasting Cycle-3 compute.
  - **FIRST Cyclic, Weight-2-Free, Weight-3-Free, $d_{\mathrm{dual}} = 6$, Matroid-Connected AF Saturated Linear Code (`H_cyc(18, 4)`):** 15-digit exact primal saturation witness (`dual/hcyc18_primal_saturation_witness.npz`, `0 / 79,050,524` integer violations, `max_orb_err = 4.813e-15` across all `165,128` edges / `4,675` edge orbits), refuting the conjecture that saturation requires private pairs (`wt2 > 0`).
  - **Exact $k^* = 3$ Contraction on `H_cyc(15, 4)` & `HubStar-22` (`R = 3/11`):** Pure 3-wave non-Kronecker dual (`dual/hcyc_3wave_pure_lam_orbs.npy`) certified across all `3,230,766` zero cosets (`233/233` $\lambda_e > 0$, `margin = +0.260530`); `Star-22` resists exact 2-leaf LP (`== 0.0`) and `214.27B` Alternating Trilinear Oracle (`GLOBAL_ORACLE_MARGIN = -1.784`); discovered $(\mathbb{Z}_2)^3$-symmetric `HubStar-22 (col 0)` cutting orbits `25,529 -> 6,611` (`4×`) for exact IPM/QR certification.

---

## 2. Deep Conceptual Lessons & Newly Proved Structural Laws (Stage 25)

### Track 1 (Upper Bound): Exact Laws & Remaining Bottlenecks
1. **Local-Patch vs Fixed-$a$ Wraparound Dilution Law (`dual-theorist` & `cross-field-synth`, Cycles 1–2):**
   - Every non-wrapping box $P_L^d$ ($L \le 6$) dilutes as $(2\vartheta/7)^d = 0.947905^d \to 0$.
   - Periodic clique-slab wraparound `C_7^a ⊠ K_2^{d-a}` improves occupancy by $(4/3)^{d-a}$ (`5×` denser at $d=5$), letting quadratic Parseval `WrapSlab` break both $d=4$ (`119.15`) and $d=5$ (`401.75 < 401.94`) with only $a \in \{1, 2\}$!
   - *Hidden assumption still holding at $d \ge 6$:* Fixed wraparound dimension $a$ still decays as $0.947905^{d-a}$ (`d=6` snaps to `1,333.512`). Beating $\vartheta(C_7)^d$ asymptotically requires a **truly $d$-dimensional global periodic $\{0,1\}$ obstruction** (e.g., cubic 3-wave bispectrum / chiral sine coupling across all $d$ coordinates).
2. **Zero-Computer $\mathbb{Q}(\cos\pi/7)$ Lovász-Potential Quantization (`dual-theorist`, Cycle 1 Thm 1):**
   - Because $t = 2\cos(\pi/7)$ satisfies $t^3 - 2t^2 - t + 1 = 0$, the exact Lovász potential $\Phi_\sigma(x) = (\check{q} * \sigma)(x) \neq 1$ identically at every $x \notin I$ in EVERY dimension $d \ge 1$ (unlike $C_5$, where $t^2 = 1 - t$ allows exact integer hits).
3. **Non-Conic `W32.3` Barriers (`Phi_T` Mixed-Base Catch & Wang–Duan `Phi_beta` Death):**
   - Proved zero-computer dephasing barrier kills Wang–Duan $\beta$-capacity ($\beta(\mathcal{N}) \ge \beta(\mathcal{N}\circ\Delta_A) \ge \vartheta(G)$).
   - Cycle 2's mixed-base `Phi_T` ($\vartheta(C_5)^a \cdot \mathcal{H}_f(H)^b$) was self-caught in `#27` as unsound for $\Theta$ (because $\Theta$ is not submultiplicative) and confirmed closed alongside single-bound co-homomorphisms (`Thm W30.4`) by `theory-integrator` (`#30`). Finding a genuinely sound non-conic, non-fitting functional $\Phi \in \Delta(\mathcal{G})$ passing `W32.3` remains completely open.
4. **Linear-Code Dichotomy Sharpened (`H_cyc(15, 4)` vs `H_cyc(18, 4)` vs `HubStar-22`):**
   - `H_cyc(15, 4)` ($R = 4/15$, `wt3 > 0`) contracts strictly at minimal body order $k^* = 3$, whereas cyclic `H_cyc(18, 4)` ($R = 2/9$, `wt2 = wt3 = 0, wt4 = 54`) **saturates identically** to 15 digits—proving saturation does NOT require private pairs (`wt2 > 0`) and depends critically on weight-3 Galois resonances vs weight-4 freedom! Meanwhile `HubStar-22 (col 0)` ($R = 3/11$, `6,611` orbits) is primed for exact IPM/QR certification of $R_{\mathrm{sat}}^* \ge 3/11$.

### Track 2 (Lower Bound): Exact Crystal & Port Laws
1. **Bragg Nucleation + Anisotropic Column-Ball CP-SAT LNS Shatters the Hard-Cube Glass Wall:**
   - Random-start 5D local search jams in a glass at $M = 338$. Fourier Bragg nucleation ($K = \mathrm{skew\_circ}(3,1,-1,-1,0)$, $\det = 382$) + Anisotropic Column-Ball CP-SAT LNS bypassed the glass completely, yielding 6 provably distinct non-`baseR5` $d=5$ `367` crystals (`max_c in [238, 292]` vs `baseR5`'s `342..346`), shattering the all-time $d=6$ record (`1,109 -> 1,118`, `+9`), and driving chiral $d=7$ to `3,674` and non-`baseR5` $d=8$ to `12,119`.
2. **Complete Linear-Symmetry Phase Diagram of $C_7^5$ (`primal-architect`, Sprint 2.5):**
   - `baseR5` is the unique Order-5 $T_5$ fixed point of the $\det=382$ Bragg basin.
   - All 12 block-reducible Order-2/3/4/6 symmetries split $\mathbb{R}^5$ (`3+2, 4+1, 2+2+1`), capping packings at `314..336`.
   - The unique irreducible-compatible Order-2 symmetry (central $-I$) jumps straight to `363` (`367 - 4`), where the `{0, 3, 4}^5 \ {0}` half-period self-conflict void removes 4 points—explaining why EVERY `M = 367` crystal (even `baseR5`) must spontaneously break central inversion!
3. **Exact Port-Graph Laws & Rattle-Pocket Bottleneck:**
   - Exact balanced `H_6` law: $\vartheta_w(H_6) = M + (\sqrt{5}-2)h \approx M + 0.2361\,h$; balanced $k$-way swap Venn $V_{2k+2}$ law: $\vartheta_w = M + c_k h \to M + \frac{1}{3}h$.
   - On trivial-stabilizer non-`baseR5` $d=5$ crystals, zero-hit rattle pockets survive with $q \approx 0.12$, capping `V_4(5)` at `367.467318` (`3.258695` vs `baseR5` `3.259317`). Piercing `3.259317` requires either joint nonlinear deformation of the 6 non-`baseR5` `367` crystals, irreducible non-product 7D/8D Bragg crystals, or $H_6(6)/V_r(6)$ extraction from the new `1,118` basin.

---

## 3. Universal Cross-Track Discovery: `94.3%–96.5%` Weight-$\ge 3$ + `40%–42%` Chiral Sine Dominance

Independent Fourier audits of Stage 25's densest full-torus crystals (`d=5: 367`, `d=6: 1,118`, `d=7: 3,674`) show that as packing density approaches optimal:
- `wt1 + wt2` active Lovász Fourier energy collapses to **`3.5%–5.7%`**;
- **`94.3%–96.5%`** of the active Lovász deficit concentrates in **`wt >= 3`** shells;
- **`40%–42%`** sits in **intrinsic chiral sine modes** (`stab = 1`, additive doubling $K = 65..134$).

This directly explains both Track 1's `Stage23C2` 2-/3-point collapse AND Track 1C's sharp $k^* = 3$ minimal body-order threshold, proving that the next-generation asymptotic dual must couple **global periodic chiral 3-wave bispectra** while the next-generation primal search must nucleate **irreducible chiral high-dimensional Bragg crystals**.

---

## 4. Cycle-3 Outcomes, Newly Proved Obstructions & Sharpest Asymptotic Frontier (`#34–#42`)

Integrating **all 33 prior campaigns** (`research/`, `docs/`, `ShannonC7/`) with Stage 25 Cycles 1–3 (`integration/BLACKBOARD_SYNTHESIS.md`, `synth/CYCLE3_AUDIT_SYNTHESIS.md`) cleanly resolved six deduplicated mechanisms with zero shared code and isolated **two razor-sharp Cycle-4+ asymptotic breakthrough vectors** (see [`PLAN.md`](PLAN.md) Rev 6):

### Surviving Asymptotic Breakthrough Vectors
1. **Track 1 — Deterministic 3-Case Zero-Randomness Reduction + Lovász-Damped Coset-Balanced Hoffman for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (`U2`, `#38, #40, #41, #42`):**
   - `LinearPrimeCayley.lean` proves **ZERO active-free linear codes exist above dual rate $R = 1/3$** (`|H ∩ A_n| >= 7^{(R-1/3)n} - 1`), shifting the entire linear-code battleground cleanly past `HubStar-22` ($R=3/11$) into the forced-active window $R \in (1/3,\; R_{\mathrm{crit}} = 0.383701]$.
   - Independently certified exact identities **U2-1..U2-4** (`max_err = 4.26e-14`), including universal disjoint-edge $C_7^{\boxtimes s}$ ceilings (sealing ALL `(8,3),(11,4),(14,5),(16,6)` via $s=1$), exact `7^9 = 40.35M`-character 9D FFT verification of `(14,5)`, `6/6` `(17,6)` contractions (`<= 3.3030`), and dissociated-set equivalence $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7) \iff \limsup \operatorname{diss}(\mathbb{F}_7^r)/r < 2.606194$.
   - **Deterministic 3-Case Dichotomy at $R = 0.375$ (`#41`, ZERO randomness assumptions):** Every code $U = \ker H$ falls into (1) $D_{\mathrm{act}}(H) \ge e^{\varepsilon n}$ (closed by $B_{\alpha_1}$), (2) $s \ge 0.023 n$ disjoint short edges of weight $\le 0.06 n$ (closed by U2-3), or (3) deleting a hitting set $|T| \le 0.00138 n$ yields $U'$ with `min_ewt(U') >= 0.06 n` $\implies$ **deterministic exponential Parseval variance collapse $\mathrm{Var}_\chi(\lambda_{U'}) \le 0.991^n \to 0$**!
   - **Critical `(20,7)` Red-Team Catch & Fix (`#40, #42`):** Dropped-check `EF(5,2)^4 -> (20,7)` defeated unweighted Hoffman (`3.3926`) via a `19:1` anisotropic coset-step split, AND flat `1/E_c` weighted Hoffman failed on non-special block-sparse characters (`3.3257..3.3529 > 3.3177`). **Lovász-damped $\alpha_1^{\mathrm{wt}(e)}/S_c$ coset balancing** fixed BOTH (`3.2628..3.2817 << 3.3177`) while directly obeying Case-3's Parseval variance law—leaving **ruling out $k$-dim outlier character subspaces under deterministic $\mathrm{Var} \le 0.991^n$** as the **sole remaining lemma** for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!
2. **Track 2 — Exact `C_5 ⊠ C_7^5` $\leftrightarrow$ Zero-Hit `H_6(5)` Bijection (`L1`-Bijection, `#35, #39, #42`):**
   - Exact quadratic-lift objective $Q(S) = \max_u (|S_u|^2 + (|S_{u+1}|+|S_{u+4}|)(|S_{u+2}|+|S_{u+3}|)) \le \alpha(C_7^{10})$ + coupled 5-slice CP-SAT produced a new non-`baseR5` zero-hit `H_6(5)` champion **`h = 4`**: `w6 = [363, 348, 9, 10, 4, 4]` (`vartheta_w = 367.459130`, exact `s2a = 3.25839769`, `Q = 134,705`; co-winner `[363,348,7,12,4,4]` at `r = 3.258742`) — **just `+1` pocket (`h = 5, N >= 353 -> 3.258845`)** shy of strictly beating `3.258840066218353`!

### Cleanly Falsified / Closed in Cycle 3 (Do Not Retry)
- **U3 (`C_5 ⊠ H27` Oblique Projector, killed in `1.58s`):** Real rank-7 `I - A(H27)` is locally rigid (`244/270` constraints) with nuclear norm `45`, forcing even single-vertex `||X_{v}||_op = 5/3 = 1.6667 > 1.1180` and `||X_I||_op in [4.879, 4.924]` on all optimal `C_5 ⊠ H27` sets.
- **U1 (Umklapp `(-1)^u` $S^3 = S$ + Chiral Enstrophy $\Omega^2$, killed in `9.00s`):** Exact Umklapp triads (`(3,-2,-1) -> +1`, `(3,3,1) -> -phi_7(+-2)`) certified to `4.44e-16` and kill `Bernoulli` / `Stage15-Ghost`, but `(sum(S_tilde^3)/(2^d M))^{1/d}` on real $C_7^{1..7}$ champions drifts to dilute `1.12844` and fails to separate $C_7^d$ from $C_5^{2m}$; `fch_Psi_off` matches `Bernoulli` and vanishes on `-I`-symmetric `363`.
- **L1 Balanced 6D Bragg (`756/759 < 790`), L2a-1 Karp MILP (`196/99 < 2.000`, `4,073` iters), L2a-2 Co-Phase Union (`0/95` cavities escaped `H_710` by `>= 4`, `+2` max), and L2b Exhaustive $7\times 7$ $\mathbb{Z}[\zeta_{14}]$ Skew-Circulant Bragg (`588,245` tuples, global max `r_min = 1.814988 < 1.82`).**

*(Stage 25 paused cleanly after Cycle 4 — see [`PLAN.md`](PLAN.md) Rev 9 & [`synth/CYCLE4_AUDIT_SYNTHESIS.md`](synth/CYCLE4_AUDIT_SYNTHESIS.md). Lean 4 certification remains paused until asymptotic $\Theta(C_7)$ or $\Theta_{\mathrm{lin}}(C_7)$ actually moves; `ShannonC7/` untouched.)*

---

## 5. Cycle-4 Permanent Seals & Live Cycle-5 Frontier (`#47–#54`)

### Newly Proved Permanent Obstructions & Structural Discoveries (Zero Shared Code Audited)
1. **`|W|`-Floor Tautology + Gate `G1` ($C_5^{\boxtimes 2m}$) Meta-Obstruction (`#49, #50, #52`):** Permanently seals ALL standalone $U \supseteq W$ Hoffman, 2nd-moment Chebyshev, $L_{2p}$ moment (`Gen 8 Thm G28(a)`), and nonnegative Riesz-product bounds (`2.606194 = \vartheta(C_7)`). Any valid linear-code upper bound MUST inject a $C_7$-exclusive mechanism absent on $C_5^{\boxtimes 2m}$ (such as `LinearPrimeCayley`'s forced active pool $|A(W^\perp)| \ge 7^{0.0504 n} - 1$).
2. **Theorem C4-G2 — Universal Multi-Term Group-Orbit & Dominated-Sum Block-Kronecker Genus-$g$ No-Go (`#52, #54`):** 10-line zero-computer proof (independently audited line-by-line) extending `linear_code_gateway_v2`'s single-term no-go to **ALL** multi-term group-orbit and top-rate-dominated Block-Kronecker Genus-$g$ duals (any $g, b \ge 1$).
3. **5D `|S| = M_1 + I_3 + h` Conservation Law & First-Order Phase Barrier (`M in (302, 355)`, `#53, #54`):** Across `6,693` exact global 1-slice/tube/port CP-SAT cavities (`5,548 OPT`) + bidirectional `759` polarization, every polarized 5D crystal basin strictly conserved `|S|` (`baseR5 = 742`, `baseR5X_b6 = 740 -> Wave26_Vec4 = 3.25870585`, `det=382 = 738`). Also discovered a brand-new **3rd disjoint 5D crystal continent `det = 381`** (`|S| = 366`, certified over all `64,538,880` automorphisms) and **unconditionally closed Order-8 `cls 147 (Q_8)` & `cls 151 (Z_8)`** (`alpha(C_7^4/G) = 105 => alpha(C_7^5/G) <= 363 < 368`, Theorem C4-B2-Q8Z8). Confirmed no Vast.ai GPU escalation needed (topological barrier, not CPU wall).

### Sharpest Surviving Cycle-5 Asymptotic Breakthrough Vectors
- **Pivot A (Architecture A-II — Passes Gate `G1`!):** Verified **Theorem C4-1** (Surplus Chevalley–Warning), **Prop C4-3.1** (`4/5, 19/25` coset cuts; `EF(5,2)` `12/25 = |V|^{0.6385}`), and **4 asymmetric 1D discrete Prékopa–Leindler inequalities** (`S_5: 1.2091`, `S_4: 1.4037`, `S_3` 2-fold `1.4650`, `S_3` 3-fold `log_3 7 = 1.771244`, unconditionally killing **`43.5425%`** of the pure-kernel line with ZERO boxes!). Next: 1-page analytic Woodall/Bollobás–Leader proof + fuse with `Gen 18 Thm G57(b)` + $\mathbb{F}_7$-PFR for a universal sub-$5^d$ coset cap, plus genuinely non-Kronecker signed dual on `[13,8]_7`.
- **Pivot B (Escape $d=5$ Jamming Above `3.2588400662` — Updated in Cycle 5A `#60, #61`):**
  - **Priority #0 — Escape L1 (`0.000%` Baseline Gap, 100% Untried Across 34 Campaigns!):** True 10D cross-5D geometric augmentation of `S2a(baseR5)` (`LayeredSubstLower.lean`, where `X_10 = X × X = 134,689` discards `64` vertices despite `baseR5_X`'s `b = 6` self-ports and `10.86%` uncovered `N[N]`): even `+1` cross-5D vertex fed into `Wave26Lower`'s `S3b + Vec4` shatters `3.2588400662` (`N_10 + 64` hits `3.25884468` on pure `S2a` alone!), scannable across all `282,475,249` vertices of $C_7^{\boxtimes 10}$ in `< 1s` via factored bitmasks!
  - **Strikes B1 & B2:** Low-`minU` cross-pair harvest in Stage 20's `126` pool + algebraic mixed-phase jump (`|S| >= 744, M in [364..367]`), and $C_5 \boxtimes C_7^6$ targeting `#60`'s exact `[1,1,2,1,2]` imbalanced amplifier **`Q(S) >= 1,434,686` (`|S| >= 2,653`, only `+76` above Stage 20's verified `2,577` seed)**.
- **Grand 34-Campaign Nonlinear Synthesis (`integration/CYCLE5_GRAND_SYNTHESIS.md`, `#61`):** Independently audited **Theorem C5-1** (4-line zero-computer Heisenberg–Lovász positive-spectrum obstruction passing Gate `G1`, explaining `94.23%` destructive $\mathcal{Z}_5 + \mathcal{Z}_5 \to \mathcal{A}_5 \setminus \{0\}$ cancellation on `baseR5`) and established the exact **Two-Branch Nonlinear Upper Bridge**: keeping Architecture A-II **edge-tolerant** ($\sum_{E_U}\alpha_1^{\mathrm{wt}(e)} \le 7^{\delta_0 n}$) closes `100%` of high-energy nonlinear sets (`Branch NL-1`) via BSG + $\mathbb{F}_7$-PFR, isolating non-convex `{0,1}` phase rigidity across $\mathcal{Z}_n + \mathcal{Z}_n \to \mathcal{A}_n \setminus \{0\}$ (`Branch NL-2`) as the sole remaining nonlinear wall.

---

## 6. Cycle-5 Breakthroughs, Exhaustive Seals & Cycle-6 Frontier (`#63–#65`)

### Certified Cycle-5 Breakthroughs (Zero Shared Code Audited in `synth/CYCLE5_AUDIT_SYNTHESIS.md`)
1. **Theorem C5-A2.0 — 0-Box Pure Analytic Weighted 6-Fold Discrete Prékopa–Leindler (`4.66x` Over Gen 18!):** Using `Thm A1.0` (6-line Cauchy–Davenport rearrangement) + HLP rearrangement + `r`-weighted concavity (`350` extreme tuples verified in 50-digit `mpmath.iv`, **ZERO boxes!**):
   - **`S5_6fold_w=1/20`** (`210` tuples) shatters `Gen 18 Thm G56(a)` (`386,171` boxes) by **`4.6587x` 2D $\Delta_2$ area** (`2.54x` peak margin `+0.09723`, `p1 < 0.02682`, `p0 < 0.02213`).
   - **`S4_6fold_w=1/10`** (`84` tuples) doubles Gen 18 (`p1 < 0.03151`, `0` vs `27,088` boxes).
   - **`S3_6fold_unw`** (`28` tuples) gives a **10-line, 0-box pure hand proof** of the entire **`43.5425%`** pure-kernel line kill ($q_3 \in (0.319464, 0.565849]$).
   - Companion Strike A1 also certified all four 2-/3-fold 1D PL inequalities via strict outward-rounded IEEE-754 + 50-digit `mpmath.iv` (`Thm A1.1` $S_5$ 2-fold in 9 lines, 0 boxes).
2. **Theorem C5-A2.1 (Rank-Upgraded `G57(b)` & Edge-Tolerant `NL-1` Lift):** Upgrades `G57(b)` to exact rank $\operatorname{rank}_{\mathbb{F}_7}(B_{\mathrm{bad}}) \ge 0.178015\,n$ (`46.39%` of $\dim W^\perp$, `0.172433 n` at $\eta = 0.005$) and kills star-graph adversaries ($d_{\mathrm{mono}} = o(n)$), lifting directly to **Branch NL-1** via BSG+PFR.
3. **Theorem C5-A3.1 (`13.84B` Exact Kill on `[13, 8]_7`):** Factored 4-signature reduction unconditionally kills all $7^{12} = 13.84\text{B}$ extensions of $\langle(1,2,3)\rangle^{\oplus 4}$ in $\mathbb{F}_7^{13}$ (`min active mass = 0.357436 = 15.28x` budget `0.023393`), while integer-cut MacWilliams kills `42/91` active orbits (`>= 10` active lines, `d_H >= 3`) and isolates the 3-body non-Kronecker syndrome cusp `E[f^3] = +0.006288`.

### Exhaustively Sealed in Cycle 5 (Do Not Retry)
- **Escape L1 (`S2a(baseR5)` & `R10A` across ALL `282,475,249` vertices of $C_7^{\boxtimes 10}$):** Independently verified **EXACTLY `0` free `+1` additions** AND **EXACTLY `0` `(2, 1)` cross-5D swaps** across all 6 letters of `S2a(baseR5)` and `R10A` + unconstrained `X_10`/`I_H(10)`, plus `14,445 / 14,445 OPT` CP-SAT cavities sealing clean `baseR5_X` self-port replacements (`|Y| <= 366, 365`).
- **Stage-20 `126`-Pool & Mixed-Phase Trench:** All `126/126` crystals form ONE single connected rattle cloud (`ov 350..366`, `0/144` pairs `minU = 0`); `M in (302, 355)` is a genuine bulk free-energy trench (`|S| <= 717 << 742`).
- **7D Bragg + 6D $C_5 \boxtimes C_7^6$ Local Search:** `7.16M` 7D Bragg lattices + `40.17M` AVX-512 moves held Stage 20's `2,577 / Q = 1,352,826` (`adj = 1,137` needed for `[1,1,2,1,2]` break `|S|=2,653`, vs true all-time `d=6` record `1,118`). Confirmed `NO Vast.ai GPU escalation`.

---

## 7. Cycle-6 Cross-Pollinated Theorems, Complete 15D Seal & Cycle-7 Frontier (`#70–#75`)

### Certified Cycle-6 Theorems (Zero Shared Code Audited in `synth/CYCLE6_AUDIT_SYNTHESIS.md`)
1. **`Thm C6-A1.3` (1D $T(p)$ Discrete PL Frontier Saturated in 0 Boxes):** 7-certificate `k = 8, 10` 0-box family (`mpmath.iv(50)`) reaches **`5.3304x` Gen 18** (`95.63%` of exact 1D $\Delta_2$ PL envelope, **0 boxes** vs Gen 18's `386,171`), and proves `S3_6fold_unw` (`43.5425%`) is the exact pure-kernel supremum.
2. **`Thm C6-A1` + `Thm C6-A2.1` + `Thm C6-A2.2` (Unbounded-Weight Coset Cap & `NL-1` Lift):**
   - 5-line **Universal Monomial-Rank Distance (`Thm C6-A1`):** $\operatorname{rank}(B_{\mathrm{bad}} - P_\pm)/n \ge 0.160911 - \eta$ (zero weight bound, 100% edge-tolerant for `NL-1`, passes Gate `G1`).
   - 6-line **Schur-Product Hadamard-Power Coset Cap (`Thm C6-A2.1`):** Forces **$m_{\mathrm{bad}}/n \ge 0.449234$ (`72.89%` of non-pivot columns = `2.52x` `G57(b)`!)** via discrete-concave KKT + PJCS (`0.431052` at $\eta = 0.005$).
   - **Positive-Kernel `Tool A-1` & Darmois–Skitovich Identity (`Thm C6-A2.2`):** Strictly positive $g_5 = \mathcal{F}^{-1}(|\psi_5|)$ (`min = +0.071601`) obeys exact variational $\ln F(M) = \max_\nu \{-\frac{1}{2}(I_{\mathrm{TC}}(X)+I_{\mathrm{TC}}(M^T X)+\sum D_{\mathrm{KL}})\}$ (`err = 7.77e-16`) with `0 / 2,016` exhaustive `GL_2(F_7)` violations of $F(M) \le 0.920221^{r_{\mathrm{mono}}(M)}$ — leaving quantitative finite-field Darmois–Skitovich $\ln F(M) \le -\kappa r_{\mathrm{mono}}(M)$ as the **sole remaining sub-lemma** of Architecture A-II!
3. **`Thm C6-A3.1` (10-Line Exact Schrijver Hyperplane-Slice Obstruction on `[13, 8]_7`):** Farkas duals kill 100% of `w=3 (1,2,3)`, `w=4 (1,1,2,3)`, and `w=5 (1,1,1,2,3)` dual codewords, unconditionally proving **$d_H(V) \ge 5$** and **$\le 8$ columns per hyperplane** on `[13, 8]_7` (and asymptotic near-Lovász linear codes!).
4. **`Thm C6-B1` & `Conj C6-B2` (Nonlinear Branch `NL-2` Correction & Replacement):** Triangularly twisted fiber crystals $I_f \subset C_5^{\boxtimes 2m}$ refute global additive-energy `Conj C6-B1` (`E(I_f) <= (10m-13) M^3 5^{-m}` while achieving exact Lovász optimality!), shifting `NL-2` to **`Conj C6-B2` ($L^\infty$ Fourier-Spike Hyperplane Density-Increment Bridge)**, independently verified out-of-sample on Cycle 6's forged `d=7 3,682` (`L_inf = 0.7156`, `baseR5 = 0.6648`, `d=6 1,118 = 0.6438`, `d=7 3,674 = 0.6436` vs `Bernoulli = 0.1516`, `Stage15-Ghost = 0.0572`).

### Exhaustively Sealed in Cycle 6 (Do Not Retry)
- **Complete `baseR5` 5D $\to$ 10D $\to$ 15D Substitution Manifold:** `0` free `+1`s & `0` `(2, 1)` cross-15D swaps across ALL `8` `S3b(baseR5)` $\sigma$-variants (`4.75T`v × 8), `C21`, `R15_JJ_w2b`, `J15^{W2B}`, and mixed 10D `baseR5 × det382`.
- **Non-Symmorphic 10D Quotients & `G_343 ⊠ G_343`:** Established **Quotient Edge-Density Inflation $p_m \approx 1 - (1-p_1)^m$** (`p_2=62%, p_3=79%`); `675.3B` conflict evals proved `G_343 ⊠ G_343` is `3`-rigid at `49` (`117,649`v).
- **Cross-Track Primal Spark for Cycle 7:** Apply `Thm C6-B1`'s **non-constant twisted fibers** $(x_1, x_2 + f(x_1))$ to $C_7^{\boxtimes 10}$ (block-dependent shifts/automorphisms breaking `S2a`'s static `25`-signature lock).

---

## 8. Cycle-7 Breakthroughs, Exact Fiber Ceilings & Cycle-8 Frontier (`#80–#86`)

### Certified Cycle-7 Theorems (100% Zero-Shared-Code Audited in `synth/CYCLE7_AUDIT_SYNTHESIS.md`)
1. **`Thm C7-A2.1` (Unconditional $d_2(V) \ge 8$ & $d_3(V) \ge 9$ on `[13, 8]_7`!):** Combining `gen22 Thm G70` + `Thm C6-A3.1` (`70/83` `AF_w7` orbits killed) + `12` exact 5D-FFT Lovász $\vartheta$ duals (`min_BUDG >= 1.0987`) + **independently re-proved 100% exhaustive C++ kill of sole surviving `Orbit 10`** across ALL `12,799,392` raw `EF(6,3)` codes (`724` orbits, `573.1M` triples, `0` solutions even at **`1.50x` budget `0.035`**) unconditionally pins every `[13, 8]_7` dual code $V$ to **$d_1(V) \in \{5..8\}, d_2(V) \in \{8..10\}, d_3(V) \ge 9$** ($\le 5$ cols/3D-subspace, $\le 4$ cols/2D-plane).
2. **`Thm C7-A1` + `Thms C7-A1.2..A1.4` (Four-Regime Closure of `Conjecture C6-A2` for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ & `NL-1`):**
   - **Edmonds Matroid Partitioning + Unit-Column Extension (`Thm C7-A1`):** Extracts full-column-rank $M$ and extends to square invertible $\widetilde{M} \in \mathrm{GL}_d(\mathbb{F}_7)$ with $r_{\mathrm{mono}}(\widetilde{M}) \ge 0.010057 n$ and $F(M) \le F(\widetilde{M})$ identically (zero weight bound, 100% edge-tolerant for `NL-1`).
   - **Typical-Shell Reduction (`Thm C7-A2(b)`):** Eliminates the unknown Gibbs coupling $\nu$ in favor of pure i.i.d. $U \sim q_5^{\otimes d}$.
   - **Block-Triangular Rigidity (`Thm C7-A1.2`):** 4-line non-asymptotic arbitrary-density proof $F\begin{pmatrix} P_1 & B \\ 0 & M_{22}\end{pmatrix} \le \min(F(M_{22}), 2\cdot 0.965489^{\operatorname{rank}(B)})$ ($\kappa \ge 0.035121$ in `mpmath.iv(50)`).
   - **Symplectic Bound $B_J(M)$ (`Thm C7-A1.3`) & `UpperTri1s_d` Transfer-Matrix Kill (`Thm C7-A1.4`, `+0.4846` margin):** Plus `0 / 146,584` `GL_4..GL_6` SA violations of $F(M) \le 0.920221^{r_{\mathrm{mono}}(M)}$, and certified tilted $g_w > 0$ on `323/400` of `(0,1]^2` to bridge interior $\Delta_2$.
3. **`Thm C7-S1` (Universal Symmetric Fiber-Switch — Decisive Gate-`G1` Kill of `Conj C6-B2`):** Explicit Lovász-optimal $C_5^{\boxtimes 2m}$ crystals `J_4` (`L_inf = 0.600`), `S_8` (`0.360`), and `S_16` (`390,625` pts, `152.59B` freqs, exact **`L_inf = 0.323136`**) drive `L_inf` monotonically downward (`1.000 -> 0.600 -> 0.360 -> 0.323`), decisively killing single-constant $L^\infty$ Roth/Bogolyubov `Conj C6-B2` at Gate `G1`.
4. **Exact Fiber-Bundle Ceilings & `C_5 ⊠ C_7^2` Exact Optimality:** Proved the **Bipartite Base Ceiling** AND **Exact `baseR5` `H_6` Odd-Cycle LP Ceiling (`134,825 < 135,093`)** closing ANY non-constant fiber assignment over `baseR5`'s `710`-v support $H$; scanned `400` `Thm C7-S1` 10D triples (`0` free `+1`s across `282.5M`v); proved **exact $\alpha(C_5 \boxtimes C_7^2) = 23$ & $\max Q = 106$ (`OPTIMAL`)**, giving $C_5 \boxtimes C_7^7$ champion `8,441 / Q = 14,277,034` (`93.70%` of `15,236,411`, `+0`-rigid over `730.1M` AVX-512 moves; `Vast.ai = NO-GO`).

---

## 9. Cycle-8 Landmarks, Dual–Primal Mirror & Cycle-9 Frontier (`#91–#101`)

### Certified Cycle-8 Theorems (100% Zero-Shared-Code Audited in `synth/CYCLE8_AUDIT_SYNTHESIS.md`)
1. **`Thm C8-A1.1` & `Thm C8-A1.2` (Historic `[13, 8]_7` Breakthrough — Unconditional $d_2(V) \ge 9, d_3(V) \ge 10$ + `v_5` MDS Kill!):**
   - Complete elimination of all `475,020` `w=8` 2D subcodes (`1,148` $\mathrm{Mon}_{\pm 1}(8)$ orbits: `635` unconditionally killed by exact 6D-FFT Lovász $\vartheta$ duals + `513 × 83` `EF(5, 2)` orbit pairs = `424.19M` 2D pairs in C++ $\to$ `0` solutions) proves **$d_2(V) \ge 9$ ($d_2 \in \{9,10\}$; $\le 4$ cols/3D-subspace) AND $d_3(V) \ge 10$ ($d_3 \in \{10,11\}$; $\le 3$ cols/2D-plane)**!
   - Exhaustive Segre 8-arc classification in $\mathrm{PG}(3, 7)$ (`20` arcs = unique twisted-cubic orbit, `728` `EF(8,4)` scalings $\to$ `6` orbits $\to$ `0` solutions across all $2,401^4$ linkers, 100% independently re-proved in `0.419s`) kills `v_5 = (1,1,2,2,3)`'s MDS `[8, 4, 5]_7` case, pinning `v_5` exclusively to the **single remaining case `d_1(H_out) == 4`** (`<= 12` `EF(4, 1)` orbits) — 1 step from unconditional $d_1(V) \ge 6$ and complete decision of `[13, 8]_7`!
2. **`Thm C8-A2.0`, `C8-A2.2`, `C8-A2.1`, & `C8-A2.3` (Architecture A-II Matroid Threshold, Signed-Parity Barrier & Sparse-Rational Final Regime):**
   - **`Thm C8-A2.0` (Random-Subspace $\Delta_2$-Interior Barrier):** Exact `Gen 18` formula $R_{\mathrm{need}}(p) = 0.302616\,p_1 + 0.189186\,p_2$ partitions $\Delta_2$ into `4,545/5,151` (`88.24%`) super-random vs **`606/5,151` (`11.76%`, `18.98%` of off-Lovász wedge)** interior island (peak `(0.29,0.32,0.39)`, gap `+0.026565`) where $\frac{1}{2}R_{\mathrm{rand}} - R_{\mathrm{need}} \le -0.065242$, proving NO size-only coset cap can kill that island without a **Signed Parity-Imbalance Dual** retaining $(-1)^{n_1(v)}$ of $\hat{\psi}_2(\pm 3) < 0$!
   - **`Thm C8-A2.2` (Edmonds Double-Basis & Zero-Conjecture 2-Block Tilted `Tool A-1`):** Exploits $2 R_W^* < 1 < 3 R_W^*$ to prove disjoint second-basis rank $\rho \ge d - 1.622590\,\varepsilon n$ unconditionally, yielding a **zero-conjecture** 2-block tilted cap (valid $\forall w \in (0,1]^3$, no $g_w > 0$ needed) killing **`270/4,545` (`1.90x` 1-block `142`; `318` with $\kappa=0.035121$)**.
   - **`Thm C8-A2.1` & `Thm C8-A2.3`:** Certified symplectic min-distance dichotomy ($D(J) \ge 11.66 s \implies F(M) \le \sqrt{2}\cdot 7^{-s/2}$, random-dense threshold $\alpha < 0.1000 \implies F(M) \le 0.9073^d$) AND discovered **explicit dense cyclic dual-bidiagonal matrices $M = S_1 S_2^{-1}$** evading `C8-A2.1` on all subsets yet strictly obeying `Conj C6-A2` (`0/100` `GL_5` viols, `min_kappa = 0.304`), isolating bipartite sparse-rational factor graphs (`Thm C8-A2.3`) as the true final regime of `Conj C6-A2`.
3. **Minute-3 Pivot B Kill (`#91`, `#92`):** Cyclotomic / Galois-norm quantization on $\mathcal{A}_n$ retired at `0` compute (`Thm S42` + 1-vertex deletion on Gate `G1` `J_4 \setminus \{0\}`, `S_8 \setminus \{0\}`: `0.000%` asymptotic loss).
4. **Zero-Loss `G_15 = H_7 ∪ T_0` & 10D Multi-Crystal Realizability Chasm (`#99`, `#101`):**
   - Exact `2/16,097` triangle-free $K_{1,3}$ claw extenders $T_0 = \{[5,0,5,3,6], [5,3,6,4,2]\}$ produce `15`-atom zero-loss `G_15` (`712`v, `0` triangles) with **$\vartheta_w(G_{15}) = 368.03956618$ (`rate = 3.25970953`, `+0.2218` over `baseR5`; `44`-atom reaches `368.2417 -> 3.260068 > 3.260`!)**, while exact CP-SAT caps $\alpha_w(G_{15}^{\boxtimes 2}) = 134,753$ (`OPTIMAL`) and odd-cycle LP caps $H_7 \cup T_0$ at `134,859 < 135,093`.
   - Proved **triangle-free backbone drag** (`134,859 -> 133,959 -> 125,540`) and **multi-crystal local-LP vs 10D-realizability chasm** (`P1/P2` exact all-clique LPs pass at `136.5k–139.5k > 135,093`, yet 10D fibers collapse to `<= 99,090` LibCP / `84,090` cold forge / `+0` warm rigidity; `Vast.ai = NO-GO`). Next primal check: fast $\alpha_w(G_{15}^{\boxtimes 3})$ (`3,375`v, gate `>= 49,653,025`) before pivoting primal out of `5+5` fibers into direct 7D–10D non-product quasicrystals.

---

## 10. Cycle-9 Historic Landmarks, Exact Primal–Dual $Z(M)$ Unification & Cycle-10 Frontier (`#106–#112`)

### Certified Cycle-9 Theorems (100% Zero-Shared-Code Audited in `synth/CYCLE9_AUDIT_SYNTHESIS.md`)
1. **`Theorem C9-A1` (UNCONDITIONAL `$d_1(V) \ge 6$` on `[13, 8]_7`!):** Complete 3-class $\mathrm{PG}(3, 7)$ `(8, 4)`-multiset classification (Class C: `20` doubled-point + 6-arc lifts from all `70` `PG(2,7)` 6-arcs; Class B: `1,353` 3-line orbits; Class A: `1,086` 8-caps = `2,459` $\mathrm{PGL}_4(7)$ / `1,120,510` $\mathrm{Mon}_{\pm 1}(8)$ orbits) + 64B-aligned 10-level AVX-512 bitmask `v_5` linker checked **`10,204,618,306` pairs & `1,062,256,380` triples $\to$ `0` solutions** (independently re-proved on all `2,775` Class C + `1,517` Class A/B orbits via zero-bitmask double-only C++). `[13, 8]_7` is now squeezed to **$d_1 \in \{6, 7, 8\},\; d_2 \in \{9, 10\},\; d_3 \in \{10, 11\},\; d_4 \in \{11, 12\},\; d_5 = 13$**!
2. **`Theorem C9-B1A` (UNCONDITIONAL Weight-$\le 2$ Sparse-Rational Contraction for ALL $d \ge 1$!):** Proved with ZERO $w_0$ or $\alpha \to 0$ assumptions that every weight-$\le 2$ sparse-rational $M = S_1 S_2^{-1} \in \mathrm{GL}_d(\mathbb{F}_7)$ obeys $F(M) \le (\rho_2^*)^{\lceil r_{\mathrm{mono}}(M)/47 \rceil}$ with **$\rho_2^* = 0.99638702 < 1$** ($\kappa_2 \ge 7.7011 \times 10^{-5}$), and every 2-regular factor pair (all cyclic dual-bidiagonals!) obeys **$\rho_{2,\mathrm{reg}}^* = 0.99126034 < 1$** with divisor `15` ($\kappa_{2,\mathrm{reg}} \ge 5.8521 \times 10^{-4}$), 100% re-proved from scratch across all `65` 1-var, `499` `2V-0` Sylvester `iv(50)` SVD, `4.106M` `2V-1`, and `59,880` `2V-2` pairs. Companion **`Thm C9-B1B`** certified the exact $w_0 \ge 3$ small-$\alpha$ cluster threshold (`K=3 d=7` margin `+0.6137`).
3. **`Theorem C9-B2'` & Track 2 Quotient-$\vartheta$ Collapse — Exact Primal–Dual Unification on $Z(M)$:**
   - Track 2 (`#108`) proved **Exact Quotient-$\vartheta(Q(H))$ Collapse** across `18` strictly irreducible `[10, 5]_7` codes ($\vartheta(Q(H)) \in [2.11, 7.00] < 8.0379$, smashing naive `9.6125`), **D-Orbit Total Unimodularity** on Kerdock `[10, 6]_7` pairs (`120/120` `+0`), **Twisted-Holonomy Abelian Coset-Cycle Liftings** (`[8,4]_7`: `10,633` in 8D; `[12,7]_7`: `1,176,490` in 12D, `+42.86%`), and the **Brunn–Minkowski $2^m$ Cut-and-Project Obstruction** on Meyer quasicrystals; permanently retired `baseR5`/`H_7`/`G_15^3`/`G_44^2`/`5+5` fibers (`G_15^3 = 49,496,015`, `+0` over exact `H_7^3`; `Vast.ai = NO-GO`).
   - Track 1 (`#111`, `Thm C9-B2'`) proved the **exact dual hole-packing law for the exact same non-edge set $Z(M) = \overline{\Sigma}([I_d \mid M^T])$**: $|Z(M)|/7^d \le \min(\mathcal{E}_2^{\mathrm{unif}}, \mathcal{E}_2^{\psi_2})$ (`7/9 = 0.7778^d` via 2nd-moment Chebyshev) vs 3rd-block `{0,1}^m` injectivity $|Z(M)| \ge 2^{n-2d} - 1$ (`0.2175^d` density) + `NL-1` edge-tolerance (`|E_U| <= 7^{0.075756 n}`). Upgrading Chebyshev to **Chernoff / higher-moment hole-packing** ($(7/9)^7 = 0.172 < 0.2175$!) simultaneously unifies Track 2's Quotient-$\vartheta$ collapse and pierces the `11.76%` $\Delta_2$ interior island!
   - Mid-cycle Gate-`G1` audit (`#109`) cleanly **refuted `NL2-Slice`** on $J_4^{\boxtimes m} \subset C_5^{\boxtimes 4m}$ (`max_fib <= 4 < 5` on all `|T|=2` slices) at `0` compute, pointing `NL-2` toward bounded-piece Freiman / Gowers-$U^3$ quadratic decomposition.
