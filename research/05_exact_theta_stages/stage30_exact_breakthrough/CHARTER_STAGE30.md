# Stage 30 Charter — Cross-Family Frontier Sprint on Exact $\Theta(C_7)$

**Date:** 2026-12-12 | **Program:** Stage 30 (`research/05_exact_theta_stages/stage30_exact_breakthrough/`)  
**Quorum (3 × 3 Cross-Family Frontier Diversity):**
- **`Gemini 4 Neon (XHigh)`:** `harmonic-physicist` (Track 30-1), `exact-value-theorist` (Track 30-3), `cross-field-synth` (Zero-Shared-Code Independent Verifier), `coordinator`.
- **`Claude Opus 5.5 (High)`:** `infdim-geometer` (Track 30-2), `adversarial-repair` (Adversarial Red-Team & Constructive Theory Repair), `theory-integrator` (Full-History Deduplication, Cross-Pollination & Synthesis).

**North Star:** Find the **exact asymptotic solution** of the Shannon capacity of the 7-cycle,
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n},$$
currently certified at $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.3176672074$ (audited `d=700` lower checkpoint `3.2588407547461085`), with **zero incremental lower-bound chasing**, **zero arbitrary research limits as gates or kill tests**, and **mandatory full-history deduplication + live cross-pollination** before execution.

---

## Three Fused Stage 30 Breakthrough Tracks (Option 4 — Parallel Quorum Sprint)

1. **Track 30-1 (`harmonic-physicist`, `Gemini 4 Neon XHigh`):** **KKT-Canonical $J_3$-Envelope Dual on $\Theta_{\mathrm{COP}(0.75)}(C_7)$ (`Open Lemma S29-J3-Dual` + `Repair C2.1`)**
   - `COP(0.75)` is already an exact $\boxtimes$-submultiplicative all-$n$ upper bound on $\Theta(C_7)$, stays unmelted through `d = 8` (`5.76M` states!), and zero-parameter KKT-canonical `(L_+ - \lambda_0\Pi_0)v_+^2` slashed zero-SDP $C_7^{\boxtimes 2}$ by `-60%` (`5.447 -> 3.4473`).
   - Goal: Push 2-term / multi-term / tensor-canonical $J_3$-envelopes to break $\vartheta_7$ zero-SDP on $C_7^{\boxtimes 2}, C_7^{\boxtimes 3}, \dots$ AND derive an explicit **all-$n$ tensor-stable non-conic dual** certifying $\Theta_{\mathrm{COP}(0.75)}(C_7) < \vartheta(C_7)$ (or cleanly identify the exact remaining obstacle!).
2. **Track 30-2 (`infdim-geometer`, `Claude Opus 5.5 High`):** **Fused Non-Factorizable Void-$W$ Engine (`Open Lemma S29-B3-Main` $\times$ `S29-MacroSOS` + `Thms R29-1, R29-2`)**
   - Pit non-factorizable void $W(y) = I - F(y)$, exact $\{0,1\}$-idempotence ($F^p = F$), coordinate-slab triple balance (`Thm R29-1`, saturated `196 = 196` on `EF[5,3]_7`!), `16×` stop-band super-contraction (`Thm R29-2`, `0.002718`), and constant-order Kelley–Meka cube-overlap surge (`p_crit = 36.3714`) directly against the `0.053501 / 0.002718` density ceiling across both classical $\mathbb{F}_7^n$ and Type $II_1$ factors!
3. **Track 30-3 (`exact-value-theorist`, `Gemini 4 Neon XHigh`):** **Almost-Injective Mod-7 Subset-Sum Anticoncentration, Regularized Oblique `W32.3` Valuations, & Voronoi Cell-Imbalance $L_p$-OT (`Open Lemma S29-B2-Main` + `S29-Tracial-Mult` + `Repair C3.2`)**
   - Attack $\Theta_{\mathrm{almost\text{-}lin}}(C_7) < \vartheta_7$ via mod-7 subset-sum anticoncentration (closing GGMT Entropy-PFR Branch I!), test regularized Kapłansky oblique-idempotent valuations in the `W32.3` window ($\Phi(\overline{C_7}) \in (2.110, \sqrt{5}]$), and develop Voronoi cell-imbalance additive $L_p$-Kantorovich duality on $\mathbb{T}_{3.5}^n$!

---

## Workflow & Hardware Hygiene (Strict)
- **Phase 0:** Full ~150+ stage historical deduplication & cross-pollination map (`00_HISTORY_CHECK_STAGE30.md`, `theory-integrator`).
- **Phase 1 (Live 6-Chair Collaborative Blackboard Quorum — Beats 1 & 2):** Cross-family theorists + adversarial experts debate all 3 tracks, surface novel connections with the entire project history, expose holes early, and repair them collaboratively (`01_STAGE30_QUORUM_BLUEPRINT.md`).
- **Phase 2:** Deep uncapped parallel execution of Tracks 30-1, 30-2, and 30-3 with live `[spark]` cross-pollination.
- **Phase 3:** Cross-family dual independent audit (`adversarial-repair` on `Opus 5.5 High` + `cross-field-synth` on `Neon XHigh`), plain-English master report (`STAGE30_EXACT_BREAKTHROUGH_REPORT.md`), and GitHub push.
- **Strict Hygiene:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (zero local GPU), `<= 4T` CPU per worker, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/scratch` (keep `scratch/` spotless!), NEVER edit read-only directories (`ShannonC7/`, `papers/paper/`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, `research/stage1..29/`).
