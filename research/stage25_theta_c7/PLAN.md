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
- [x] **Course Correction & Structural Upgrade (15:52–15:58 EST):**
  - Killed `lean-certifier` (archived its compiled prototype cleanly to `research/stage25_theta_c7/lean_proto/Stage25Records.lean`, restored `ShannonC7/` untouched) — zero Lean time spent on non-asymptotic finite powers.
  - Spawned dedicated **`theory-integrator`** (Gemini 4 Neon XHigh) owning `integration/` for full-archive deduplication across all 33 prior campaigns + blackboard-level theory invention.
  - Completed **Phase 1 Full-Archive Deduplication Audit (`#30`)** blocking duplicated Cycle-3 leads before compute burn.
- [ ] **Cycle 3A — Blackboard Cross-Pollination Seminar (`theory-integrator` In Progress):** Complete `integration/BLACKBOARD_SYNTHESIS.md` synthesizing all 33+ campaigns + Stage 25 into 4–5 genuinely brand-new, never-before-tried asymptotic $\Theta(C_7)$ mechanisms with 5-minute falsifiable CPU pre-flights; commit & push synthesis + revised plan to GitHub.
- [ ] **Cycle 3B — Deduplicated Asymptotic Execution (`dual-theorist`, `primal-architect`):** Execute ONLY verified-novel asymptotic mechanisms approved out of the blackboard seminar (strictly obeying `#30` deduplication bounds and CPU-only `<= 24T` budget); checkpoint findings to GitHub.
- [ ] **Cycle 3C — Zero-Shared-Code Audit & GitHub Synthesis (`cross-field-synth`, Coordinator):** Independently verify any surviving asymptotic breakthrough, update `PLAN.md` + `CORE_THEORY_MAP.md`, commit & push to `origin main`, and report cleanly (escalate to Lean 4 ONLY if asymptotic $\Theta(C_7)$ actually moves!).

---

## 2. Full-Archive Deduplication Matrix (All 33 Prior Campaigns Checked — `#30`)

Every Cycle-3 idea was audited by `theory-integrator` against `docs/BREAKTHROUGHS.md`, `docs/RESEARCH_CHRONICLE.md`, `docs/archive/DEAD_ENDS_REGISTRY.md`, and Stages 1–24:

| Candidate Mechanism | Verdict | Exact Prior Campaign / Wall Citation | Plan Action |
| :--- | :---: | :--- | :--- |
| `Phi_T` co-homomorphisms ($C_7^d \le_{\mathrm{co}} C_5^a \boxtimes H^b$) | **KILLED** | Mixed-base unsound (`#27`, Haemers 1979, `DEAD_ENDS` Wall 19, `stage10/redteam_ub2`); single-bound no-go (`Thm W30.4`). | Stopped before compute; withdrawn honestly in `CORE_THEORY_MAP.md`. |
| Spectral-entropy, weakly-fitting / approximate / border ranks, 1-marginal cones, non-SOS umbrellas | **KILLED** | `Thm W2-21` (Holevo–RI), `Thm W26.1/W26.3(c)`, `Thm W2-12/13/15`, `Thm S80(a)`, `saturn_geometry_c7` (18 functionals), `stage10/11/12/15`. | Held/blocked pending `theory-integrator` Phase-2 genuinely unclosed $\Delta(\mathcal{G})$ constructions. |
| Symmetric / $-I$-invariant 3-wave or binary bispectrum | **MUTATED** | `stage10` Wall 21 (`UB1-EXP2` 99.98% cancellation), `boolean_3wave_attack` Test 2A, `Gen 14 Thm W22.3'`, `Gen 22 Thm W2-9(c)`, `Stage23C2`. | **Mandatory mutation:** Break $-I$ / $B_d$ symmetry to target **sine-odd (imaginary) chiral bispectrum** & `40%–42%` chiral sine energy, or all-axis tensor renormalization! |
| Continuous torus $(\mathbb{R}/3.5\mathbb{Z})^5$ as existence escape above $\alpha(C_7^5)$ | **KILLED (Existence)** / **Time-Boxed (`<=10m`) as LP Solver** | `ContinuousTorusAndCatalytic.lean` proves $\alpha_{\mathrm{cont}} = \alpha(C_7^d)$; `stage12` Wall 25 already ran continuous MD/FIRE at `M=368` (jammed at `1.9229 < 2.0`). | Never treat as existence escape; only sparse-LP axis-swap (`#26`) allowed for `<= 10 min` max. |
| Generic 3-set `H_6` SA / refined `H_705` singletons in $C_7^5$ | **KILLED** | `200B+` GPU moves & CP-SAT across `stage6`, `stage7`, `stage8`, `stage10` Wall 22, `stage11` Wall 24, `stage20` Wall 33C. | **Strictly banned.** Only untried 5D angle: co-phase `det=382` Bragg-basin unions `baseR5 ∪ Stage-25 sisters` (overlap `330..355` vs Stage 20's incoherent `251..268`), or new Phase-2 mechanisms outside $C_7^5$. |
| Direct $d = 10 \ge 134,922$ local/ILS/product search | **KILLED** | `stage6` Wall 16 (`282.5M`v RTX 4090 ILS), `stage7` (`19.25B` GPU), `stage13/21/22`, `opus_lb_report` R4. | **Stopped immediately.** Zero CPU spent on `d=10` local search. |
| `HubStar-22 (col 0)` (`6,611` orbits, $R=3/11$) & cyclic AF phase transition | **GENUINELY NEW (Time-Boxed `<=15%`)** | Absent from `gen25`, `gen26`, `linear_code_gateway_v2`. | Keep `<= 15%` budget; pair with contraction search so it informs $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$. |

---

## 3. Plan Revision History (Tracked in GitHub `Casey-allard/shannon`)

- **Rev 1 (12:27 EST):** Launched Stage 25 dual-track lab (`dual-theorist`, `primal-architect`, `cross-field-synth`, CPU-only `<= 24T`).
- **Rev 2 (13:24 EST):** Completed Cycle 1; pivoted Track 1B to periodic wraparound (`WrapSlab`) and Track 2B to balanced-swap `H_6`/Venn cores.
- **Rev 3 (15:04 EST):** Triggered `lean-certifier` on finite-power `d=6=1,118` record.
- **Rev 4 (15:52–15:58 EST — User Course Correction):** Killed `lean-certifier` (archived prototype out of `ShannonC7/`), eliminated finite-power side quests, spawned dedicated **`theory-integrator`** to audit all 33 prior campaigns (`#30`) and invent brand-new blackboard theories strictly aimed at moving asymptotic $\Theta(C_7)$, established this living `PLAN.md`, and enabled continuous GitHub checkpointing (`origin main`) at every milestone.
