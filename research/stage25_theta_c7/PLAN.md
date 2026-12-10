# Stage 25 Living Master Plan & Change Log — Cracking Asymptotic $\Theta(C_7)$

**North Star (ONLY Target That Counts):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \approx 3.317667207394096 < 3.317667207395.$$
- **Track 1 (Upper Bound — Pivot A):** Prove **$\Theta_{\mathrm{lin}}(C_7) < 3.3176672074$** (closing the sole remaining outlier-subspace lemma in our deterministic 3-case zero-randomness reduction, or via dissociated-set bounds $\operatorname{diss}(\mathbb{F}_7^r)/r < 2.606194$) + connect to the BSG/$\mathbb{F}_7$-PFR nonlinear bridge.
- **Track 2 (Lower Bound — Pivot B):** Strictly break **$\Theta(C_7) > 3.258840066218353$** via our verified `C_5 ⊠ C_7^5 <-> zero-hit H_6(5)` bijection (pushing `h = 4, N = 348 -> 3.258398` up to **`h = 5, N >= 353 -> 3.258845`** or `h = 6, N >= 345 -> 3.258841`, plus `Vec4`/`S_{3b}` evaluation and non-`det=382` 5D crystals).
- **Status:** **Cycle 4 IN PROGRESS (Both Pivot A + Pivot B Authorized by User at 19:13 EST).**
- **Hard Discipline:** ZERO finite-power trophy chasing; ZERO Lean formalization until asymptotic $\Theta(C_7)$ or $\Theta_{\mathrm{lin}}(C_7)$ actually breaks; ZERO repeating prior campaigns (`theory-integrator` guards every angle); ZERO local GPU (`CUDA_VISIBLE_DEVICES=""`, `<= 24T` total CPU); continuous `git commit && git push origin main` at every milestone.

---

## 1. Live Execution Checklist

- [x] **Cycles 1–3 Completed & Independently Audited (`b446ee3`, `82742e3`, `14df197`):** Full 33-campaign deduplication & blackboard synthesis complete; killed `Phi_T`, `U3`, `U1`, `L1`-balanced, `L2a-1`, `L2a-2`, `L2b`; isolated Pivot A (`U2` deterministic 3-case zero-randomness reduction + Lovász-damped coset-balanced Hoffman) and Pivot B (`C_5 ⊠ C_7^5 <-> zero-hit H_6(5)` `h=4 -> 3.258398`, 1 pocket shy of `3.258845 > 3.258840`).
- [ ] **Cycle 4A — Blackboard Proof Architecture & Archive Guard (`theory-integrator` — IN PROGRESS):** Deduplicate Pivot A (Lovász-damped $k$-dim outlier-subspace Hoffman + Rudin/Chang–Sanders dissociated-set bounds) and Pivot B (non-`det=382` 5D crystals & global 2-slice `C_5 ⊠ C_7^5` moves) against all 33 prior campaigns; derive the sharpest analytic proof candidate for the sole remaining outlier-subspace lemma.
- [ ] **Cycle 4B — Pivot A Execution (`dual-theorist`, `<= 8T` CPU — IN PROGRESS):** Attack $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ on two fronts: (A1) generalize Lovász-damped $\alpha_1^{\mathrm{wt}(e)}/S_c$ coset-balanced Hoffman to arbitrary $k$-dim outlier character subspaces under deterministic $\mathrm{Var}_\chi(\lambda_{U'}) \le 0.991^n$ and stress-test against brutal multi-block dropped-check adversaries; (A2) directly test dissociated-set bounds for $\limsup \operatorname{diss}(\mathbb{F}_7^r)/r < 2.606194$.
- [ ] **Cycle 4C — Pivot B Execution (`primal-architect`, `<= 12T` CPU — IN PROGRESS):** Attack $\Theta(C_7) > 3.258840066218353$ on two fronts: (B1) global 1-slice / 2-slice coupled 5-slice CP-SAT (and multi-pocket `V_r(5)` / general `H_6(5)`) across all 6 non-`baseR5` `367` crystals to jump `h = 4 -> 5, 6` (`N >= 353 -> 3.258845` or `Vec4`/`S_{3b} > 3.258840`); (B2) nucleate fresh non-`baseR5` `367` (or `368`!) crystals outside the `det = 382` Bragg basin (`det in [368, 430] \ {382}`) and run `c5_h6_coevolution` on every new crystal.
- [ ] **Cycle 4D — Zero-Shared-Code Audit, `Vec4`/`S_{3b}` Evaluator & GitHub Push (`cross-field-synth`, Coordinator):** Add exact zero-shared-code `Vec4`/`S_{3b}` (`Wave26Lower`) rate evaluator to `audit_suite.py`; red-team every candidate proof lemma in Pivot A for counterexamples; verify every witness in Pivot B; update `PLAN.md` + `CORE_THEORY_MAP.md` and push to `origin main`.

---

## 2. Active Cycle-4 Action Matrix

| Track | Owner | Exact Deliverable & Target | CPU Budget | Immediate Escalation Trigger |
| :--- | :--- | :--- | :---: | :--- |
| **Blackboard & Guard** | `theory-integrator` | Deduplicate A1/A2/B1/B2 against Stages 1–24 (`integration/CYCLE4_BLACKBOARD.md`); derive exact analytic proof strategy for $k$-dim outlier-subspace lemma under $\mathrm{Var} \le 0.991^n$. | Blackboard (`<= 2T` tiny checks) | Immediate stop alert if any sub-method repeats a prior wall. |
| **Pivot A ($\Theta_{\mathrm{lin}} < \vartheta$)** | `dual-theorist` | (A1) Generalize Lovász-damped $\alpha_1^{\mathrm{wt}(e)}/S_c$ coset-balanced Hoffman to $k$-dim outlier subspaces + multi-block dropped-check adversary stress test (`EF(5,2)^4, EF(5,2)^5, EF(10,4)^2, EF(12,5)^2`); (A2) Rudin/Bonami–Beckner/Chang–Sanders dissociated-set attack on $\operatorname{diss}(\mathbb{F}_7^r)/r < 2.606194$. | `<= 8T` CPU | Complete airtight analytic proof of **$\Theta_{\mathrm{lin}}(C_7) < 3.3176672074$**! |
| **Pivot B ($\Theta(C_7) > 3.258840$)** | `primal-architect` | (B1) Global 1-/2-slice coupled 5-slice CP-SAT on all 6 non-`baseR5` `367` crystals (`h = 4 -> 5, 6`, `N >= 345..353`, plus general `H_6`/`V_r(5)` directly scored on `s2a` AND `Vec4`/`S_{3b}`); (B2) Fresh non-`det=382` 5D Bragg crystals (`det in [368, 430] \ {382}`) $\to$ `c5_h6_coevolution`. | `<= 12T` CPU | Any verified witness with concrete asymptotic rate **`> 3.258840066218353`** (`s2a`, `Vec4`/`S_{3b}`, `Q(S) >= 134,922`, or `alpha(C_7^5) >= 368`)! |
| **Audit & `Vec4` Eval** | `cross-field-synth` | Add exact `Vec4`/`S_{3b}` (`Wave26Lower`) rate evaluator to `audit_suite.py` (immediately re-scoring Cycle 3's `h=4` champions too!); adversarially red-team Pivot A proof lemmas; zero-shared-code verify all Cycle 4 results. | `<= 4T` CPU | Immediate `@coordinator` escalation on any verified break of `3.2588400662` or $\Theta_{\mathrm{lin}} < 3.317667$! |

---

## 3. Plan Revision History (Continuously Tracked in GitHub `Casey-allard/shannon`)

- **Rev 1–3 (12:27–15:04 EST):** Cycles 1–2 dual-track probes (`FCLP_3d`, `WrapSlab`, `H_cyc(15,4)` $k^*=3$, `H_cyc(18,4)` saturation, `d=6=1,118`, `d=7=3,674`).
- **Rev 4 (15:59 EST — GitHub `b446ee3`):** User course correction — killed `lean-certifier`, spawned `theory-integrator`, audited all 33 prior campaigns (`#30`), created living `PLAN.md`.
- **Rev 5 (16:12 EST — GitHub `82742e3`):** Integrated `BLACKBOARD_SYNTHESIS.md` (`#34`); launched Cycle-3B deduplicated execution (`L1, L2, U1, U2, U3`).
- **Rev 6 (16:58 EST — GitHub `14df197`):** Completed Cycle 3 + Zero-Shared-Code Audit (`#42`); cleanly killed `U3, U1, L1-bal, L2a-1, L2a-2, L2b`; isolated Pivot A + Pivot B.
- **Rev 7 (19:14 EST — Pushing Now):** User approved launching **Cycle 4 on BOTH Pivot A ($\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$) and Pivot B ($\Theta(C_7) > 3.2588400662$)** in parallel with continuous GitHub tracking.
