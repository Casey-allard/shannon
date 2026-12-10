# Stage 25 Living Master Plan & Change Log — Cracking Asymptotic $\Theta(C_7)$

**North Star (ONLY Target That Counts):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \approx 3.317667207394096 < 3.317667207395.$$
- **Track 1 (Upper Bound — Pivot A):** Prove **$\Theta_{\mathrm{lin}}(C_7) < 3.3176672074$** via Gate-`G1`-passing $C_7$-exclusive mechanisms (**Architectures A-I, A-II, A-III** in [`integration/CYCLE4_BLACKBOARD.md`](integration/CYCLE4_BLACKBOARD.md), `#50`), exploiting `LinearPrimeCayley`'s forced active pool $|A(W^\perp)| \ge 7^{0.0504 n} - 1$.
- **Track 2 (Lower Bound — Pivot B):** Strictly break **$\Theta(C_7) > 3.258840066218353$** via coupled 5-slice CP-SAT on `C_5 ⊠ C_7^5 <-> zero-hit H_6(5)` seeded from Cycle 3's `h=4` + on-disk goldmines (`witness_c2_baseR5X_self_b6.json` `h=6, N=339` — only **`+4..+6` on `N` or `+1` on `h`** from `#48`'s exact `Wave26Lower` break table! — + `126`-crystal `c2_highport_367_pool.json`), PLUS untried lanes **B2-i** (near-feasible non-circulant $5\times 5$ Bragg) and **B2-ii** (Order-8 $Q_8/\mathbb{Z}_8$ quotient strike for `368 = 46 × 8`).
- **Status:** **Cycle 4B IN PROGRESS (Mid-Cycle Archive Guard & Blackboard Proof Architecture Complete — `#47–#50`).**
- **Hard Discipline:** ZERO finite-power trophy chasing; ZERO Lean formalization until asymptotic $\Theta(C_7)$ or $\Theta_{\mathrm{lin}}(C_7)$ actually breaks; ZERO repeating prior campaigns (`theory-integrator` guards every angle); ZERO local GPU (`CUDA_VISIBLE_DEVICES=""`, `<= 24T` total CPU); continuous `git commit && git push origin main` at every milestone.

---

## 1. Live Execution Checklist

- [x] **Cycles 1–3 Completed & Independently Audited (`b446ee3`, `82742e3`, `14df197`):** Full 33-campaign deduplication & blackboard synthesis complete; killed `Phi_T`, `U3`, `U1`, `L1`-balanced, `L2a-1`, `L2a-2`, `L2b`; isolated Pivot A + Pivot B.
- [x] **Cycle 4A — Blackboard Proof Architecture, `Vec4`/`S_{3b}` Evaluator & Archive Guard (`#47–#50`, Rev 8 — Pushing Now):**
  - `dual-theorist` (`#47`) caught the $n^2$ bug in `#41` Case 2 and proved the 4-line exact probabilistic-subcode replacement (`min_ewt >= 0.24 n`, `Var <= 3 * 0.7795^n`).
  - `cross-field-synth` (`#48`) implemented zero-shared-code `Wave26Lower` (`Vec4`/`S_{3b}`) evaluator (`11/11` PASS) and published the **exact `(h, N)` world-record breaking table** (`h=5, N>=350..353`; `h=6, N>=343..345`; `h=7, N>=334..335`; `h=8, N>=323..324`!).
  - `cross-field-synth` (`#49`) & `theory-integrator` (`#50`) **caught the Pivot-A1 tautology trap BEFORE compute burned** (2nd-moment Chebyshev blindspot, exact $|W|$-floor tautology on $\mathrm{Hoff}(U; w) \ge |W|$, `Gen 8 Thm G28(a)` on $L_{10}$, and Gate `G1` $C_5^{\boxtimes 2m}$ litmus) — and invented **3 brand-new Gate-`G1`-passing Pivot-A proof architectures** (**A-I** Surplus Chevalley–Warning + active-mass truncation; **A-II** RREF $5^d$-cap + $\log_5 7$ doubling + $\mathbb{F}_7$-PFR on $A(W^\perp)$; **A-III** signed 2-word/non-Kronecker dual on `r=5, n=13`).
  - `theory-integrator` (`#50`) blocked 4 prior-campaign repeats on Pivot B (uncoupled `V_r(5)`, `dh>=1`, circulant 5D Bragg, strict `r_inf >= 2/7`) and surfaced **on-disk goldmine seeds** (`witness_c2_baseR5X_self_b6.json` `h=6, N=339`; `Z5_NEW_#0/#1` `h=5`; `126`-crystal `c2_highport_367_pool.json`) + **untried Order-8 $Q_8/\mathbb{Z}_8$ `368 = 46×8` lane**!
- [ ] **Cycle 4B — Pivot A (`dual-theorist`) & Pivot B (`primal-architect`) Execution (IN PROGRESS NOW):** Execute strictly on `#50`'s deduplicated, Gate-`G1`-passing Pivot A architectures (A-I, A-II, A-III) and Pivot B goldmine seeds + B2-i/B2-ii lanes (`#48` exact `Wave26Lower` scoring).
- [ ] **Cycle 4C — Zero-Shared-Code Audit & GitHub Push (`cross-field-synth`, Coordinator):** Red-team & certify all Cycle-4 deliverables, update `PLAN.md` + `CORE_THEORY_MAP.md`, and push to `origin main`.

---

## 2. Updated Cycle-4B Execution Matrix (Post-`#50` Archive Guard)

| Track | Owner | Active Deduplicated Targets (Post-`#50`) | Killed / Blocked Before Compute | Direct Asymptotic Target |
| :--- | :--- | :--- | :--- | :--- |
| **Pivot A ($\Theta_{\mathrm{lin}} < \vartheta$)** | `dual-theorist` (`<= 8T`) | **A-I:** Surplus Chevalley–Warning (`Thm C4-1`: $\exists h \in A(W^\perp)$ with $h|_S \in \{0,\pm 1\}^S$ for $|S| < 0.1511 n$) + `#47` subcode active-mass truncation (`Thm C4-2` at $R = 1/3 + \delta$) + signed edge-free Poisson.<br>**A-II:** 1-line RREF $5^d$-cap (`Prop C4-3`) + $\log_5 7$ doubling ($|S+S| \ge |S|^{1.2091}$) + $\mathbb{F}_7$-PFR on $A(W^\perp)$ via $S+S \subseteq W^\perp$.<br>**A-III:** Signed 2-word / non-Kronecker edge-free dual on `[13,8]_7` (`r=5`), gated against $C_5^{2m}$ and `EF(5,2)`. | **KILLED:** Naive $|W|$-floor coset-balanced Hoffman (`>= |W|`), 2nd-moment Chebyshev, $L_{10}$ `G28(a)`, single-step Bonami–Beckner / nonnegative Riesz products (sealed at `2.606194`). | Prove **$\Theta_{\mathrm{lin}}(C_7) < 3.3176672074$** (must pass Gate `G1` $C_5^{\boxtimes 2m}$!). |
| **Pivot B ($\Theta(C_7) > 3.258840$)** | `primal-architect` (`<= 12T`) | **B1:** Global 1-/2-slice coupled 5-slice CP-SAT on `C_5 ⊠ C_7^5 <-> zero-hit H_6(5)` seeded from **`witness_c2_baseR5X_self_b6.json` (`h=6, N=339`)**, `Z5_NEW_#0/#1` (`h=5`), Cycle 3 `h=4` (`N=348`), and `126`-crystal `c2_highport_367_pool.json` — scored on `#48`'s exact `abs_S3b` + `Wave26_Vec4` evaluator!<br>**B2-i:** Non-circulant $5\times 5$ integer Bragg matrices with near-feasible `r_inf in [1.90, 2.00)` + peeling + LNS.<br>**B2-ii:** Unexplored Order-8 $Q_8/\mathbb{Z}_8$ quotient strike (`cls 147, 150, 151, 152`, `~1,950` orbits) targeting **`368 = 46 × 8`**! | **KILLED:** Uncoupled `V_r(5)`, non-zero-hit `dh>=1`, circulant 5D Bragg `det in [368, 435]`, strict `r_inf >= 2/7` non-circulant lattices. | Break **`3.258840066218353`** (`h=6, N>=343..345`; `h=7, N>=334..335`; `h=5, N>=350..353`; `h=8, N>=323..324`; or **`368 -> 3.259638`**!). |
| **Audit & Red-Team** | `cross-field-synth` (`<= 4T`) | Maintain `Wave26Lower` evaluator (`synth/wave26_vec4_eval.py`), hunt counterexamples to A-I/A-II/A-III, and independently verify all Cycle-4 outputs. | — | Immediate `@coordinator` escalation on any verified break! |

---

## 3. Plan Revision History (Tracked in GitHub `Casey-allard/shannon`)

- **Rev 1–6 (`b446ee3`, `82742e3`, `14df197`):** Completed Cycles 1–3 with full 33-campaign deduplication and zero-shared-code audits.
- **Rev 7 (`190f452`):** Launched Cycle 4 on Pivot A + Pivot B in parallel.
- **Rev 8 (19:28 EST — Pushing Now):** Integrated `#47–#50` (`CYCLE4_BLACKBOARD.md`, exact `Wave26Lower` `(h, N)` break table, Pivot-A1 tautology catch $\to$ Gate-`G1`-passing Architectures A-I/A-II/A-III, Pivot-B on-disk goldmine `h=6, N=339` seed + Order-8 `368` lane).
