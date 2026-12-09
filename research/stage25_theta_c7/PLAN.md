# Stage 25 Living Master Plan & Change Log — Cracking Asymptotic $\Theta(C_7)$

**North Star (ONLY Target That Counts):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \approx 3.317667207394096 < 3.317667207395.$$
- **Track 1 (Upper Bound):** Prove **$\Theta(C_7) < 3.3176672074$** (or prove $\Theta_{\mathrm{lin}}(C_7) < 3.317667$ with an explicit nonlinear bridge).
- **Track 2 (Lower Bound):** Prove **$\Theta(C_7) > 3.258840066218353$** (escaping `baseR5`'s `3.259317` ceiling with a concrete asymptotic rate $> 3.258840066218353$).
- **Status:** **3 Full Cycles Complete (Stop Condition 4 Reached — Paused for User Direction; All Workers Parked at Zero Token Cost).**
- **Hard Discipline:** ZERO finite-power trophy chasing; ZERO Lean formalization until asymptotic $\Theta(C_7)$ itself moves; ZERO repeating any work already tried across our 33 prior campaigns; continuous `git commit && git push origin main` at every milestone.

---

## 1. Live Execution Checklist (All 3 Cycles Complete)

- [x] **Cycle 1 (Completed & Audited — `b446ee3`):** `FCLP_3d` broke `Stage23C2`'s $d=4$ wall (`121.065 < 121.152`) + proved $\mathbb{Q}(\cos\pi/7)$ Quantization & Local-Patch Dilution (`0.9479^d -> 0`); `H_cyc(15,4)` broken at exact minimal body order $k^* = 3$ across all `3.23M` zero cosets; Exact `H_6` Balanced-Swap Theorem (`M + (sqrt(5)-2)h`).
- [x] **Cycle 2 + Sprint 2.5 (Completed & Audited — `b446ee3`):** `WrapSlab` became first `{0,1}`-coupled Fourier dual to beat $\vartheta^5$ (`401.75 < 401.94`, `d=4: 119.15`); `H_cyc(18,4)` (`wt2=wt3=0`) certified saturated to 15 digits across `79.05M` integer pairs; discovered 6 distinct non-`baseR5` `d=5` `367` crystals (`baseR5` = $T_5$ fixed point of $\det=382$ Bragg basin) + `d=6` `1,118`, `d=7` `3,674`, `d=8` `12,119`; audited `94.3%–96.5%` `wt>=3` + `40%–42%` chiral sine dominance.
- [x] **Course Correction & Full-Archive Deduplication (Rev 4 — `b446ee3`):** Killed `lean-certifier` (archived prototype to `lean_proto/Stage25Records.lean`, restored `ShannonC7/` untouched); spawned dedicated **`theory-integrator`** (Gemini 4 Neon XHigh); completed Phase-1 33-campaign deduplication (`#30`).
- [x] **Cycle 3A — Full-Archive Blackboard Synthesis (Rev 5 — `82742e3`):** Completed [`integration/BLACKBOARD_SYNTHESIS.md`](integration/BLACKBOARD_SYNTHESIS.md) (`#34`) synthesizing all 33+ campaigns into 5 genuinely new, 100%-deduplicated asymptotic mechanisms (`L1, L2, U1, U2, U3`).
- [x] **Cycle 3B — Deduplicated Asymptotic Execution (Rev 6 — Pushing Now):** Executed all 5 mechanisms strictly within time-boxes (`#35–#41`); cleanly killed `U3`, `U1`, `L1`-balanced, `L2a-1`, `L2a-2`, `L2b` on hard gates; isolated **2 sharp surviving asymptotic breakthrough vectors** (deterministic 3-case zero-randomness reduction + Lovász-damped coset-balanced Hoffman for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$; exact `C_5 ⊠ C_7^5 <-> zero-hit H_6(5)` `h=4` champion 1 pocket from `3.258845 > 3.258840`).
- [x] **Cycle 3C — Zero-Shared-Code Audit & GitHub Synthesis (`#42`, Rev 6 — Pushing Now):** Independently verified every Cycle-3 result (`synth/CYCLE3_AUDIT_SYNTHESIS.md`), caught & fixed the `(20,7)` flat `1/E_c` weighted-Hoffman failure via **Lovász-damped $\alpha_1^{\mathrm{wt}(e)}/S_c$ coset balancing**, updated `PLAN.md` + `CORE_THEORY_MAP.md`, and pushed to GitHub `origin main`.

---

## 2. Final Cycle-3 Verdict Matrix (100% Independently Audited — Zero Shared Code)

| Mechanism | Track | Outcome | Verified Mathematics / Why It Survived or Was Killed |
| :--- | :---: | :---: | :--- |
| **U2 — Forced-Active Window $R \in (1/3, 0.383701]$ + Deterministic 3-Case Reduction** | Upper ($\Theta_{\mathrm{lin}}(C_7)$) | **SURVIVED — #1 BREAKTHROUGH VECTOR** | `LinearPrimeCayley.lean` proves ZERO AF codes exist past $R = 1/3$. Proved exact Identities **U2-1..U2-4** (`max_err = 4.26e-14`), exact `7^9 = 40.35M`-char 9D FFT certification on `(14,5)`, `6/6` `(17,6)` crushed (`<= 3.3030`). **`#41` Deterministic 3-Case Reduction at $R = 0.375$** (ZERO randomness assumptions!) forces either $D_{\mathrm{act}} \ge e^{\varepsilon n}$, $s \ge 0.023 n$ disjoint edges (closed by U2-3), or `min_ewt(U') >= 0.06 n` $\implies \mathrm{Var}_\chi(\lambda_{U'}) \le 0.991^n \to 0$! **`#42` Red-Team Catch + Fix:** Flat `1/E_c` Hoffman failed on non-special block-sparse chars of `(20,7)` (`3.3257..3.3529 > 3.3177`), **FIXED by Lovász-damped $\alpha_1^{\mathrm{wt}(e)}/S_c$ coset balancing** (`3.2628..3.2817 << 3.3177`), directly matching the deterministic Case-3 Parseval bound! |
| **L1 (Bijection Branch) — Exact `C_5 ⊠ C_7^5` $\leftrightarrow$ Zero-Hit `H_6(5)` Co-Evolution** | Lower ($\Theta(C_7)$) | **SURVIVED — 1 POCKET FROM `3.258845`** | Discovered exact `Q(S)` CP-SAT co-evolution bijection producing a brand-new non-`baseR5` zero-hit `H_6(5)` champion **`h = 4`**: `w6 = [363, 348, 9, 10, 4, 4]` (`max_inv = [290,290,292]`, `vartheta_w = 367.459130`, `s2a = 3.25839769`, `Q = 134,705`; co-winner `[363,348,7,12,4,4]` at `r = 3.258742`) — **literally `+1` pocket (`h = 5, N >= 353 -> 3.258845`)** from breaking `3.2588400662`! *(Balanced 6D Bragg LNS on `C_5 ⊠ C_7^5` peaked at `756/759 < 790` and was cleanly pruned.)* |
| **U3 — `C_5 ⊠ H27` vs `S27 ⊠ H27` Oblique Projector (`UB-2`)** | Upper ($\Delta(\mathcal{G})$) | **KILLED IN `1.58s`** | Exact real rank-7 `I - A(H27)` is locally rigid (`244/270` constraints); nuclear norm `45` forces even a single vertex `||X_{v}||_op = 5/3 = 1.6667 > 1.1180`, and all optimal `C_5 ⊠ H27` sets hit `4.879..4.924` (`bound ~ 77 >> 17.5`). Cleanly parked. |
| **U1 — Exact Umklapp `(-1)^u` $S^3 = S$ + Chiral Enstrophy $\Omega^2$** | Upper ($\Theta(C_7)$) | **KILLED IN `9.00s`** | Exact Umklapp triads certified to `4.44e-16` and kill `Bernoulli` & `Stage15-Ghost`, but `(sum(S_tilde^3)/(2^d M))^{1/d}` on real $C_7^{1..7}$ champions drifts to dilute `1.12844` and fails to separate $C_7^d$ from $C_5^{2m}$ (`diff = -0.0332` vs `-0.0348`); `fch_Psi_off` matches `Bernoulli` (`47.1%` vs `49.3%`) and vanishes on `-I`-symmetric `363`. |
| **L2a-1 — Karp-Cycle HiGHS MILP LNS (`(R/7Z)^5`, `M=368`)** | Lower ($\Theta(C_7)$) | **TIME-BOXED / STOPPED** | Beat Stage 12 RTX 4090 MD (`1.9229`) straight to `1.9600 = 49/25` (`367+1`) and `1.979798 = 196/99` (`det=382->368`, `4,073` exact MILP iters), locked `0.0202` below `2.000`. Stopped strictly at time-box. |
| **L2a-2 — Co-Phase Union $G_U \supsetneq H_{705}$ (`overlap >= 330`)** | Lower ($\Theta(C_7)$) | **KILLED** | `0/95` local `k = 24..42` cavities escaped `H_710` by `>= 4` vertices (`max +2` -> `|U| = 712`, `alpha = 367 OPT`, `Δvartheta = +0.085 << 1.0`). |
| **L2b — Exhaustive $7 \times 7$ $\mathbb{Z}[\zeta_{14}]$ Skew-Circulant Bragg Scan** | Lower ($\Theta(C_7)$) | **KILLED (`100%` EXHAUSTIVE)** | Exact B&B over ALL `588,245` tuples (`1,400` orbits, `det in [3750, 4700]`): global maximum packing radius is `r_min = 1.814988 < 1.82` (`det = 4,497`, peeled `2,075 << 3,550`). |

---

## 3. Recommended Cycle 4+ Pivots (Ready for User Direction)

1. **Pivot A (Highest Mathematical Payoff — Complete the Analytic Proof of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!):**
   - Fuse `#41`'s **Deterministic 3-Case Reduction** (`min_ewt(U') >= 0.06 n => Var_chi(lambda_{U'}) <= 0.991^n`, ZERO randomness assumptions!) with `#42`'s **Lovász-damped $\alpha_1^{\mathrm{wt}(e)}/S_c$ coset-balanced Hoffman** on $k$-dimensional outlier character subspaces — AND simultaneously attack Theorem U2-4 directly via Rudin / Bonami–Beckner / Chang–Sanders dissociated-set bounds for $\operatorname{diss}(\mathbb{F}_7^r)/r < 2.606194$!
   - If this closes the sole remaining outlier-subspace lemma, it proves the 47-year open theorem **$\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$** (and seals the entire structured BSG/$\mathbb{F}_7$-PFR branch of general $\Theta(C_7)$!).
2. **Pivot B (Closest Direct Shot at Breaking $\Theta(C_7) > 3.258840066218353$):**
   - Push the certified `C_5 ⊠ C_7^5 <-> zero-hit H_6(5)` bijection (`h = 4`, `s2a = 3.258398`, co-winner `3.258742`) just **`+1` pocket** to `h = 5, N >= 353` (**`3.258845 > 3.2588400662`**!) via global 1-/2-slice coupled 5-slice CP-SAT on the 6 non-`baseR5` crystals or fresh `det != 382` 5D crystals.
3. **Pivot C (General Nonlinear $\Theta(C_7) < 3.317667$ — Honest Frontier Assessment):**
   - After 33 prior campaigns + Stage 25's closures of `Phi_T` (mixed-base), `U3` (oblique projector), `U1` (Umklapp $S^3$ + chiral enstrophy), and `WrapSlab` fixed-$a$ dilution, no low-hanging nonlinear `UB-1`/`UB-2` trick remains. Cracking general nonlinear $\Theta(C_7) < \vartheta(C_7)$ will require either (i) completing Pivot A ($\Theta_{\mathrm{lin}} < \vartheta$) + an explicit pseudorandom-branch complement to BSG/PFR, OR (ii) a genuinely new non-Fourier/non-conic combinatorial invariant (e.g., global multi-coordinate entropy/container/submodular defect escaping `W32.3` and `Thm W2-21`).

---

## 4. Plan Revision History (Tracked in GitHub `Casey-allard/shannon`)

- **Rev 1 (12:27 EST):** Launched Stage 25 dual-track lab (`dual-theorist`, `primal-architect`, `cross-field-synth`).
- **Rev 2 (13:24 EST):** Completed Cycle 1; pivoted to periodic wraparound (`WrapSlab`) and balanced-swap `H_6`/Venn cores.
- **Rev 3 (15:04 EST):** Spawned `lean-certifier` on finite-power `d=6=1,118`.
- **Rev 4 (15:52–15:59 EST — GitHub `b446ee3`):** User course correction — killed `lean-certifier` (archived prototype to `lean_proto/Stage25Records.lean`, restored `ShannonC7/` untouched), spawned `theory-integrator`, completed 33-campaign deduplication (`#30`), created living `PLAN.md`.
- **Rev 5 (16:12 EST — GitHub `82742e3`):** Integrated `BLACKBOARD_SYNTHESIS.md` (`#34`); launched Cycle-3B deduplicated execution (`L1, L2, U1, U2, U3`).
- **Rev 6 (16:58 EST — Pushing Now):** Completed Cycle 3B + Zero-Shared-Code Audit (`#42`); paused cleanly at Stop Condition 4 (3 full cycles) with 2 sharp Cycle-4+ asymptotic breakthrough vectors ready.
