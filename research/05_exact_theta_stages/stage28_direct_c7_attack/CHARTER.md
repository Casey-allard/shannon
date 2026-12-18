# Stage 28 — Direct All-$n$ Exact-$\Theta(C_7)$ Attack (`CHARTER.md`)

**Ruthless Focus Policy (December 12, 2026 — User-Approved Refocus):**
We are working on **ONE** problem only:
> **Find the exact asymptotic Shannon capacity of the 7-cycle:**
> $$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\bigl((\mathbb{R}/3.5\mathbb{Z})^n\bigr)^{1/n}$$
> *(Currently certified: $3.2588407547461085 < \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$.)*

### Permanently Pruned Detours (DO NOT REVIVE!)
1. **NO side graphs (`H_7 = C_7^2 \cup E_{(2,2)}` "Rosetta Stone"):** Proving bounds on a modified easier graph moves $\Theta(C_7)$ by `0.000000`.
2. **NO quantum / tracial $II_1$ von Neumann algebras (`\Theta_{\mathrm{tr}}`, `MIP*=RE`, Connes-embeddability):** Strictly harder than classical $\Theta(C_7)$; tells us nothing about classical $\Theta(C_7)$ if quantum beats classical.
3. **NO `Box_meas` / $\Phi_{\mathrm{Box}}$:** Fails tightness even on $C_5$ (`7 > 5`).
4. **NO incremental lower-bound block-patching (`700D` book splitting, 5D/6D/7D finite-power trophy chasing)** and **NO decaying single-digit ($d = 2..7$) finite upper bounds** whose margin vanishes as $O(c^d) \to 0$.
5. **NO Lean 4 barrier-polishing:** Do not touch `ShannonC7/` until an actual all-$n$ bound moves $\Theta(C_7)$ or solves $\Theta(C_7)$ exactly.
6. **NO arbitrary compute/time/kill-first gates:** Fast probes diagnose and guide collaborative theory repair, never execute concepts on arbitrary limits.
7. **Plain English First:** Every theorem, lemma, and mechanism MUST be explainable in crisp, plain-English geometric/combinatorial/physical terms directly on $C_7^{\boxtimes n}$ or $(\mathbb{R}/3.5\mathbb{Z})^n$ — zero unnecessary jargon!

---

## The Three Direct All-$n$ $C_7^{\boxtimes n}$ Attacks (6-Chair Focused Roster)

| Chair | Worker ID | Model | Direct $C_7^{\boxtimes n}$-Only Mission |
|---|---|---|---|
| **Attack 1 Lead** | `infdim-geometer` | `gemini-4-neon-xhigh` | **7-Layer All-Axis Slicing & Distance-3 Shortcut Obstruction on $C_7^{\boxtimes n}$ (`attack1_slicing/`):** Directly analyze how any optimal $C_7^{\boxtimes(n+1)}$ code decomposes into 7 layers of $C_7^{\boxtimes n}$ simultaneously across ALL $n+1$ axes (`>= 63.53%` deterministic alternation, `2D`/`kD` $7 \times 7$ multi-axis slice grids, multi-axis commutators $[\mathcal{L}_i, \mathcal{L}_j]$, and $C_7$-exclusive distance-3 cross-layer shortcuts vs `0` on $C_5$). |
| **Attack 2 Lead** | `harmonic-physicist` | `gemini-4-neon-xhigh` | **Observer-Quiet 2-Step $\pm 3$ Wrap-Around & Exact $\{0,1\}$ 3-Word Fourier Lock on $C_7^{\boxtimes n}$ (`attack2_observer_fourier/`):** Directly attack `L1.1'(a)` (`|mixed_A(1)| = o(\rho_S)` at zero active defect $\Delta_\vartheta = e^{o(n)} - 1$) and `L1.1'(b)` / `R2-A` (contradicting the frozen pair geometry `(36.30%, 49.86%, 13.84%)`, `+0.1675` 2-step $\pm 3$ bridge, sparse $\le 0.646^{n/2}$ half-slices, and exact $\{0,1\}$ 3-word Fourier cancellation + symmetrized chiral triangle on $C_7^{\boxtimes n}$). |
| **Attack 3 Lead** | `exact-value-theorist` | `gemini-4-neon-xhigh` | **Direct Exact-Value & Infinite-Dimensional Packing Mechanism on $(\mathbb{R}/3.5\mathbb{Z})^n$ / $C_7^{\boxtimes n}$ (`attack3_exact_mechanism/`):** What exact $n \to \infty$ mechanism determines the **true number** $\Theta(C_7)$? Investigate (i) infinite-dimensional statistical physics of hard cubes on $(\mathbb{R}/3.5\mathbb{Z})^n$ & independent sets on $C_7^{\boxtimes n}$ (high-fugacity Gibbs gas, Bethe/cavity free energy, 1RSB clustering/freezing transition, Guerra–Toninelli / Franz–Leone rigorous interpolation upper bounds), AND (ii) genuinely non-periodic $n \to \infty$ packing constructions escaping `NonPerronBarrier` (semi-random Rödl nibble + absorption, continuous-torus flows, recursive 7-layer aperiodic gluing) — aiming either for a matching exact variational formula OR the exact jamming constant where every $n \to \infty$ packing stops! |
| **Adversary & Repair** | `adversarial-repair` | `gemini-4-neon-xhigh` | **100%-$C_7^{\boxtimes n}$-Only Adversarial Stress-Tester & Theory-Repair Architect (`adversarial_audit/`):** Stress-test Attacks 1, 2, 3 ONLY against real infinite-dimensional controls ($C_5^{\boxtimes 2m}$, $C_6^{\boxtimes n}$, `Q(3/5) = 35/11`, `Keyed Selection`, `ROBUST_CODES`, $X_{\mathrm{Lov}}^{\otimes n}$, `OA`, continuous torus), block any detour drift back to $H_7$/quantum/`Box_meas`/5D tricks, and collaboratively patch every exposed hole! |
| **History & Synthesis** | `theory-integrator` | `gemini-4-neon-high` | **~150-Stage Archive Guard & Plain-English Integrator (`synthesis/`):** First excavate `research/` + `/mnt/nvme2tb/` for any prior Gibbs/cavity/replica/interpolation/Rödl-nibble/continuous-torus-flow attempts so Attack 3 never repeats sealed ground; then synthesize all 3 attacks and cross-pollinations into plain-English reports. |
| **Proof Auditor** | `cross-field-synth` | `gemini-4-neon-high` | **Independent Zero-Handwaving Verifier (`adversarial_audit/`):** Independently verify every equation, inequality, saddle-point bound, and finite/asymptotic sanity check (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `scratch/` empty, strictly read-only `ShannonC7/`, `papers/paper/`, `RESULTS.md`, `/mnt/nvme2tb/`, `research/<stage1..27>/`). |
