# Stage 25 Living Master Plan & Change Log — Cracking Asymptotic $\Theta(C_7)$

**North Star (ONLY Target That Counts):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \approx 3.317667207394096 < 3.317667207395.$$
- **Track 1 (Upper Bound):** Prove **$\Theta(C_7) < 3.3176672074$** (or prove $\Theta_{\mathrm{lin}}(C_7) < 3.317667$ with an explicit nonlinear bridge).
- **Track 2 (Lower Bound):** Prove **$\Theta(C_7) > 3.258840066218353$** (escaping `baseR5`'s `3.259317` ceiling with a concrete asymptotic rate $> 3.258840066218353$).
- **Hard Discipline:** ZERO finite-power trophy chasing (`d=6,7,8` at rate `3.22..3.24` do not move $\Theta(C_7)$); ZERO Lean formalization until asymptotic $\Theta(C_7)$ itself moves; ZERO repeating any work already tried across our 33 prior campaigns (`research/README.md`, `docs/RESEARCH_CHRONICLE.md`, `docs/archive/DEAD_ENDS_REGISTRY.md`); continuous `git commit && git push origin main` at every milestone.

---

## 1. Live Execution Checklist

- [x] **Cycle 1 (Completed & Audited):** `FCLP_3d` broke `Stage23C2`'s $d=4$ wall (`121.065 < 121.152`) + proved $\mathbb{Q}(\cos\pi/7)$ Quantization & Local-Patch Dilution (`0.9479^d -> 0`); `H_cyc(15,4)` broken at exact minimal body order $k^* = 3$ across all `3.23M` zero cosets; chiral $d=7$ `3,570` & Exact `H_6` Balanced-Swap Theorem (`M + (sqrt(5)-2)h`).
- [x] **Cycle 2 + Sprint 2.5 (Completed & Audited):** `WrapSlab` became first `{0,1}`-coupled Fourier dual to beat $\vartheta^5$ (`401.75 < 401.94`, `d=4: 119.15`); `H_cyc(18,4)` (`wt2=wt3=0`) certified saturated to 15 digits across `79.05M` integer pairs; discovered `HubStar-22 (col 0)` (`6,611` orbits, $R=3/11$); `d=6` `1,118 > 1,109`, `d=7` `3,674`, `d=8` `12,119`, and 6 distinct non-`baseR5` `d=5` `367` crystals revealing `baseR5` is the $T_5$ fixed point of the $\det=382$ Bragg basin; audited `94.3%–96.5%` `wt>=3` + `40%–42%` chiral sine dominance across near-optimal crystals.
- [x] **Course Correction & Structural Upgrade (Rev 4 — Committed `b446ee3`):** Killed `lean-certifier` (archived prototype to `lean_proto/Stage25Records.lean`, restored `ShannonC7/` untouched); spawned dedicated **`theory-integrator`** (Gemini 4 Neon XHigh); completed Phase-1 Full-Archive Deduplication Audit across all 33 prior campaigns (`#30`).
- [x] **Cycle 3A — Full-Archive Blackboard Synthesis (`theory-integrator`, `#34`, Rev 5):** Completed [`integration/BLACKBOARD_SYNTHESIS.md`](integration/BLACKBOARD_SYNTHESIS.md) uncovering 5 deep structural collisions across all 33+ campaigns and inventing **5 genuinely brand-new, 100%-deduplicated asymptotic $\Theta(C_7)$ mechanisms** (U1, U2, U3, L1, L2) with exact 5-minute falsifiable CPU pre-flights and hard kill-switches.
- [ ] **Cycle 3B — Deduplicated Asymptotic Execution (`dual-theorist`, `primal-architect`, `cross-field-synth` — IN PROGRESS NOW):** Execute mechanisms L1, L2, U1, U2, U3 strictly per the Action Matrix below; prune immediately on any kill-switch, pour freed CPU into surviving breakthroughs, and push to GitHub.
- [ ] **Cycle 3C — Zero-Shared-Code Audit & GitHub Checkpoint (`cross-field-synth`, `theory-integrator`, Coordinator):** Independently verify every surviving asymptotic lead, update `PLAN.md` + `CORE_THEORY_MAP.md`, commit & push `origin main`, and deliver final Stage 25 synthesis (escalate to Lean 4 ONLY if asymptotic $\Theta(C_7)$ actually moves!).

---

## 2. Active Cycle-3B Execution Matrix (100% Deduplicated Against All 33 Prior Campaigns)

| Priority | Owner | Mechanism (`integration/BLACKBOARD_SYNTHESIS.md`) | CPU Budget & Time-Box | Exact Go / Kill Gate | Direct Asymptotic $\Theta(C_7)$ Impact |
| :---: | :--- | :--- | :--- | :--- | :--- |
| **P1 (Primal #1 — Highest EV!)** | `primal-architect` | **Mechanism L1 — 6D Mixed-Torus `C_5 ⊠ C_7^5` Reciprocal-Bragg Nucleation + Anisotropic $C_5$-Column-Ball CP-SAT LNS** (`84,035`v, $\mathrm{diag}(5,7,7,7,7,7)K^{-1}\mathbb{Z}^6$, `det in [830, 920]`) | `<= 12T` CPU (`5 min` pre-flight $\to$ all-in if `>= 790`) | **GO ALL-IN** if pre-flight clears `790+` (`> 759`); **KILL** if $r_{\min} < 1.75$ and LNS caps `< 775`. | **`|U| >= 822` $\implies \alpha(C_7^{10}) \ge 135{,}137 \implies \Theta(C_7) \ge 3.258948 > 3.258840$** (by pure-kernel `Stage22C2.c5_quadratic_lift`! Even `820..821` + `H_6` het-lift shatters `3.258840`!). |
| **P1 (Dual #1)** | `dual-theorist` | **Mechanism U1 — Exact Umklapp-Parity `(-1)^u` 3-Wave Conservation + Quadratic Chiral Enstrophy $\Omega^2$** ($\beta_3(+3,-2,-1)=+1$, $\beta_3(+3,+3,+1)=-\phi_7(\pm 2)=-0.3569$, breaking $-I$ erasure!) | `<= 8T` CPU (`5 min` exact radix-5/7 FFT gate, `d=2..7`) | **KILL** if Umklapp + $\Omega^2$ decay to `Bernoulli` or fail $C_5^{2m}$; **ESCALATE** to cubic Umklapp + `WrapSlab` (`d=5,6`) if $O(1)$ gap holds across all 5 adversaries. | All-$d$ global periodic cubic coupling with zero fixed-$a$ dilution $\implies \Theta(C_7) \le \vartheta(C_7)e^{-\eta_0} < 3.317667$. |
| **P2 (Dual #2)** | `dual-theorist` | **Mechanism U2 — Forced-Active Window $R \in (1/3, 0.383701]$ Non-Kronecker $k$-Body Contraction** (`LinearPrimeCayley.lean` proves ZERO AF codes exist past $R = 1/3$! Attack `(14,5), (16,6), (17,6)` high-$d_{\mathrm{dual}}$ non-expanders with `W2-19 + Disjoint-Subcode + L3_3wave_pure`; cap `HubStar-22` at $\le 15\%$). | `<= 8T` CPU (`5 min` pre-flight $\to$ main Track 1C) | Uniform contraction across 100% of hardest $R > 1/3$ non-expanders $\to$ analytic proof path; otherwise diagnose exact adversarial structure. | Directly proves **$\Theta_{\mathrm{lin}}(C_7) < 3.317667$** + closes the structured BSG/$\mathbb{F}_7$-PFR branch of general $\Theta(C_7)$. |
| **P2 (Primal #2)** | `primal-architect` | **Mechanism L2 (3 Time-Boxed Strikes):** (a) `<= 8 min` **Karp `196/99 -> 196/98 = 2.000`** axis-flip LP (`#32`); (b) `60s` **$7 \times 7$ $\mathbb{Z}[\zeta_{14}]$ skew-circulant Bragg scan** (`det in [3850, 4450]`); (c) `5 min` **co-phase small-phason-shift $G_U \supsetneq H_{705}$** (`overlap >= 330`). | `<= 12T` CPU (strict time-boxes!) | **L2a-1:** Stop at `8 min` if `r < 2.0`; **L2b:** Kill if $r_{\min} < 1.82$; **L2a-2:** Kill if $\vartheta(G_U) \le 368.5$. | L2a-1: `368` $\implies 3.259638$; L2b: `>= 3,904` $\implies 3.258913$; L2a-2: `q=2` CP-SAT `>= 134,922` $\implies 3.258841+$. |
| **P3 (Dual/Synth)** | `dual-theorist` + `cross-field-synth` | **Mechanism U3 — `60s` Oblique-Projector Partial-Trace Litmus on `C_5 ⊠ H27` vs `S27 ⊠ H27`** ($\|X_I\|_{\mathrm{op}}$ vs `1.118`) + Zero-Shared-Code Audit of all Cycle-3 hits. | `<= 4T` CPU (`60s` gate!) | **PARK `UB-2`** immediately if $\|X_I\|_{\mathrm{op}}$ fails `1.118` or no non-polar bound separates `C_5 ⊠ H27 < 17.5` from `S27 ⊠ H27 >= 27`. | Cleanly gates whether any new point in $\Delta(\mathcal{G})$ exists via oblique partial-trace control; saves 100% of Track 1 compute for U1/U2 if closed. |

---

## 3. Full-Archive Deduplication Matrix (Killed / Blocked Repeats From All 33 Prior Campaigns)

| Blocked / Mutated Line | Verdict | Exact Prior Campaign / Wall Citation |
| :--- | :---: | :--- |
| `Phi_T` mixed-base co-homomorphisms ($C_7^d \le_{\mathrm{co}} C_5^a \boxtimes H^b$) | **KILLED** | `#27`, `#31`, Haemers 1979, `DEAD_ENDS` Wall 19, `stage10/redteam_ub2`, `Thm W30.4`. |
| Spectral-entropy, weakly-fitting / border / analytic ranks, 1-marginal / non-SOS umbrellas | **KILLED** | `Thm W2-21` (Holevo–RI), `Thm W26.1/W26.3(c)`, `Thm W2-12/13/15`, `Thm S80(a)`, `saturn_geometry_c7` (18 functionals), `stage10/11/12/15`. |
| Symmetric / $-I$-invariant 3-wave or unsigned binary bispectrum (`L_bispec`) | **MUTATED $\to$ U1** | `stage10` Wall 21 (`99.98%` cancellation), `boolean_3wave_attack`, `Gen 14 Thm W22.3'`, `Gen 22 Thm W2-9(c)`, `Stage23C2`. |
| Continuous torus $(\mathbb{R}/3.5\mathbb{Z})^5$ as existence escape above $\alpha(C_7^5)$ | **KILLED (Existence)** / **Capped `<=8m` LP (`L2a-1`)** | `ContinuousTorusAndCatalytic.lean` ($\alpha_{\mathrm{cont}} = \alpha(C_7^d)$); `stage12` Wall 25 MD/FIRE jammed at `1.9229 < 2.0`. |
| Generic 3-set `H_6` SA / fixed-`H_705` singletons / distant `241..268`-overlap unions in $C_7^5$ | **KILLED** | `200B+` GPU moves across `stage6/7/8/10/11/20` (`Wall 22, 24, 33C`); `#32` confirmed Stage 25 sisters are `241..260` distant. |
| Direct $d = 10 \ge 134,922$ local/ILS/product search | **KILLED** | `stage6` Wall 16 (`282.5M`v RTX 4090 ILS), `stage7` (`19.25B` GPU), `stage13/21/22`, `opus_lb_report` R4. |

---

## 4. Plan Revision History (Continuously Tracked in GitHub `Casey-allard/shannon`)

- **Rev 1 (12:27 EST):** Launched Stage 25 dual-track lab (`dual-theorist`, `primal-architect`, `cross-field-synth`, CPU-only `<= 24T`).
- **Rev 2 (13:24 EST):** Completed Cycle 1; pivoted Track 1B to periodic wraparound (`WrapSlab`) and Track 2B to balanced-swap `H_6`/Venn cores.
- **Rev 3 (15:04 EST):** Triggered `lean-certifier` on finite-power `d=6=1,118` record.
- **Rev 4 (15:52–15:59 EST — GitHub `b446ee3`):** User course correction — killed `lean-certifier` (archived prototype to `lean_proto/Stage25Records.lean`, restored `ShannonC7/` untouched), spawned `theory-integrator`, completed Phase-1 33-campaign deduplication (`#30`), created living `PLAN.md`, pushed first checkpoint `b446ee3`.
- **Rev 5 (16:12 EST — Pushing Now):** Integrated `theory-integrator`'s Phase-2 [`BLACKBOARD_SYNTHESIS.md`](integration/BLACKBOARD_SYNTHESIS.md) (`#34`) + `#31–#33` diagnostics (`C_5^2` elementary minrank $\ge 6$ proof, Karp `196/99` winding cycle, chiral parity selection rule & exact Lovász-potential variance); launched Cycle-3B deduplicated asymptotic execution on Mechanisms **L1, L2, U1, U2, U3**.
