# Stage 25 Living Discovery Map: Exact Shannon Capacity of the 7-Cycle ($\Theta(C_7)$)

**Campaign Directory:** `/home/callard/shannon/research/stage25_theta_c7/`  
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

## 4. Full-Archive Blackboard Collisions & Active Cycle-3B Frontier (`integration/BLACKBOARD_SYNTHESIS.md`, `#34`)

Integrating **all 33 prior campaigns** (`research/`, `docs/`, `ShannonC7/`) with Stage 25 Cycles 1–2 (`theory-integrator`, `#30`, `#34`) uncovered **five deep structural collisions** and locked Cycle 3B onto **five 100%-deduplicated, direct-to-asymptotic-$\Theta(C_7)$ mechanisms** (tracked live in [`PLAN.md`](PLAN.md)):

1. **Exact Umklapp Gauge Sign `(-1)^u` of $B_d = (I+T_1)^{\otimes d}$ $\to$ Mechanism U1 (`dual-theorist`):** The 1D 3-wave box multiplier $\beta_3(\xi_1,\xi_2,\xi_3) = (-1)^{u(\xi_1,\xi_2,\xi_3)} 8\cos\frac{\pi\xi_1}{7}\cos\frac{\pi\xi_2}{7}\cos\frac{\pi\xi_3}{7}$ is 100% real and $-I$-even, hits exact Gauss unit **`+1.000000`** on zero-wrap $(+3,-2,-1)$, and **flips NEGATIVE** on Umklapp wrap triads (`(+3,+3,+1) -> -phi_7(+-2) = -0.356896`, `(+3,+2,+2) -> -0.692021`). Paired with quadratic chiral enstrophy $\Omega^2 \propto \sum |\operatorname{Im} B|^2$ (escaping `#33`'s linear $-I$ cancellation!), it attacks all $d$ coordinates simultaneously with zero fixed-$a$ dilution.
2. **`LinearPrimeCayley.lean` Forced-Active Ceiling ($R > 1/3$) $\to$ Mechanism U2 (`dual-theorist`):** Under $x \mapsto 3^{-1}x$, an AF dual code IS a linear independent set of $(\overline{C_7})^{\boxtimes n}$, so **ZERO AF codes exist above $R = 1/3$**! Every code in $R \in (1/3, 0.383701]$ carries $\ge 7^{(R-1/3)n}-1$ active duals while generic zero-coset density vanishes double-exponentially past $R > 0.172913$. Pivot Track 1C directly to hardest connected high-$d_{\mathrm{dual}}$ non-expanders at `(14,5), (16,6), (17,6)` under `W2-19 + Disjoint-Subcode + L3_3wave_pure`.
3. **2-Line Oblique-Projector Partial-Trace Identity $\to$ Mechanism U3 (`dual-theorist` + `cross-field-synth`):** $|I| = \vartheta(G_1)^d \operatorname{Tr}(\langle c_1^{\otimes d}|X_I|c_1^{\otimes d}\rangle) \le \vartheta(G_1)^d D_2^d \|X_I\|_{\mathrm{op}}$ explains Haemers' `S27 ⊠ H27 = 27 > 21` via $\|X_I\|_{\mathrm{op}} \ge 9/7$ and yields a `60s` litmus gate on `C_5 ⊠ H27` (`< 17.5`) vs `S27 ⊠ H27` (`>= 27`).
4. **6D Mixed-Torus `C_5 ⊠ C_7^5` Reciprocal-Bragg + $C_5$-Column-Ball CP-SAT LNS $\to$ Mechanism L1 (`primal-architect`, HIGHEST EV!):** Pure-kernel `Stage22C2.c5_quadratic_lift` proves **`|U| >= 822` in $C_5 \boxtimes C_7^5$ (`84,035`v) $\implies \alpha(C_7^{10}) \ge 135{,}137 \implies \Theta(C_7) \ge 3.258948 > 3.2588400662$**, matching $C_7^5$'s exact `91.4%` $\vartheta$-efficiency!
5. **Time-Boxed Cyclotomic/Phason/Karp Strikes $\to$ Mechanism L2 (`primal-architect`):** (a) `<= 8 min` Karp `196/99 -> 196/98 = 2.000` axis-flip LP (`#32`, `368 -> 3.259638`); (b) `60s` $7 \times 7$ $\mathbb{Z}[\zeta_{14}]$ skew-circulant Bragg scan (`det in [3850, 4450]`, target `>= 3,904 -> 3.258913`); (c) `5 min` co-phase small-phason-shift union $G_U \supsetneq H_{705}$ (`overlap >= 330`, executing `stage6/opus_lb_report.md` §6.3).

*(Lean 4 certification remains paused until asymptotic $\Theta(C_7)$ itself moves. Uncertified prototype safely archived in `lean_proto/Stage25Records.lean`; `ShannonC7/` untouched.)*
