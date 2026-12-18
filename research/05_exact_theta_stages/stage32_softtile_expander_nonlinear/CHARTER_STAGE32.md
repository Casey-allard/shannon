# Stage 32 Charter — Soft-Tile Packing (`LP_tile`), Product-Aware Quotient Expanders, & Unrestricted Nonlinear Lifting

**Date:** 2026-12-12 | **Program:** Stage 32 (`research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/`)  
**Quorum (Cost-Smart Cross-Family Diversity):**
- **`Gemini 4 Neon (XHigh)`:** `exact-value-theorist` (Track 32-1), `infdim-geometer` (Track 32-2), `harmonic-physicist` (Track 32-3), `cross-field-synth` (Zero-Shared-Code Independent Verifier), `theory-integrator` (Full-History Deduplication, Cross-Pollination & Synthesis), `coordinator`.
- **`Claude Opus 5.5 (High)`:** `adversarial-repair` (Dedicated Cross-Family Adversarial Red-Team & Constructive Theory Repair).

**North Star:** Find the **exact asymptotic solution** of the Shannon capacity of the 7-cycle,
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n},$$
currently certified at $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.3176672074$ (audited `d=700` lower checkpoint `3.2588407547461085`), with **zero shortcuts**, **zero rushing**, **zero arbitrary research limits as gates or kill tests**, **zero incremental lower-bound chasing**, and **mandatory full-history review (local + GitHub history) + live 6-chair collaborative blackboard think tank** before execution.

---

## Three Fused Stage 32 Breakthrough Tracks (Option 4 — Parallel Quorum Sprint)

1. **Track 32-1 (`exact-value-theorist`, `Gemini 4 Neon XHigh`):** **Pure Physical-Space Soft-Tile Packing (`LP_tile` Form B) + `max|L|` & Proportional `A2-Blade` (`Open Lemma S31-2C-Main` $\to \Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$)**
   - Scale pure physical-space `LP_tile` (ZERO FFT!) + subgroup-tiling diagnostic `max|L|` (`LP_tile >= \vartheta'_{A_2} >= |L|`) + proportional-step `A2-Blade` across ALL `d = 4, 5, 6` irreducible bosses & staircases, and attack an **all-$d$ physical-space soft-tile void lower bound** closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ unconditionally!
2. **Track 32-2 (`infdim-geometer`, `Gemini 4 Neon XHigh`):** **Product-Aware Quotient Expander + Bose–Burton Repair of `Cor 31-3.7A` (`Open Problem 31-3-Main` $\to \Theta_{\mathrm{almost\text{-}lin}}(C_7) < \vartheta(C_7)$)**
   - Replace single-block $\rho_{\max}$ with a genuinely **product-aware / blockwise tensorized quotient expander + Bose–Burton theorem** overcoming Stage 31's $I_{367}^2 \times H_0^{m-1}$ counterexample to close Conjecture D / D' / `Thm S31-2A.1`!
3. **Track 32-3 (`harmonic-physicist`, `Gemini 4 Neon XHigh`):** **Fresh Unrestricted Nonlinear Attack — Soft-Tile Lifting $(T_n * \mathbf{1}_C)(x) \le 1$ & Non-Perfect-Support Obstructions Directly on $C_7^{\boxtimes n}$**
   - With Track 31-1's generic minimum-tensorization & perfect-support channel scans formally wound down, test whether pure physical-space Soft-Tile Packing + $C_7$ Galois non-tiling (`Thm 31-1A.2`) lifts from linear quotients $G_M$ to **arbitrary nonlinear independent sets $C \subseteq C_7^{\boxtimes n}$** (explicitly avoiding fractional `g \equiv \vartheta_7^{-n}` & `G_tree^{(k)}` collapse!), AND engineer genuinely novel high-D non-perfect-support mechanisms escaping the 3-Way Wall!

---

## Workflow & Hardware Hygiene (Strict)
- **Phase 0:** Full ~150+ stage historical review (local repo + `git log`) & cross-pollination weapon map (`00_HISTORY_CHECK_STAGE32.md`, `theory-integrator`).
- **Phase 1 (Live 6-Chair Collaborative Blackboard Think Tank — Beats 1 & 2):** Theorists + cross-family adversarial experts debate all 3 tracks, cross-pollinate across the entire project history, expose and repair holes constructively, and lock `01_STAGE32_QUORUM_BLUEPRINT.md`.
- **Phase 2:** Deep uncapped parallel execution of Tracks 32-1, 32-2, and 32-3 with live `[spark]` cross-pollination and strict `[PROVED]` / `[CERTIFIED NUMERIC]` / `[HEURISTIC NUMERIC]` / `[CONDITIONAL]` labels.
- **Phase 3:** Cross-family dual independent audit (`adversarial-repair` on `Opus 5.5 High` + `cross-field-synth` on `Neon XHigh`), plain-English master report (`STAGE32_REPORT.md`), and GitHub push.
- **Strict Hygiene:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (zero local GPU), total CPU `<= 24T` (`<= 6T` per active worker), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/scratch` (leave empty when done, delete temp binaries!), NEVER edit read-only directories (`ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, `research/stage1..31/`).
