# Stage 31 Charter — Non-Conic $\otimes$-Closed Duals, $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$, & Chang Structured Extraction

**Date:** 2026-12-12 | **Program:** Stage 31 (`research/05_exact_theta_stages/stage31_nonconic_linear_pfr/`)  
**Quorum (Cost-Smart Cross-Family Diversity):**
- **`Gemini 4 Neon (XHigh)`:** `harmonic-physicist` (Track 31-1), `exact-value-theorist` (Track 31-2), `infdim-geometer` (Track 31-3), `cross-field-synth` (Zero-Shared-Code Independent Verifier), `theory-integrator` (History Audit, Cross-Pollination & Plain-English Synthesis), `coordinator`.
- **`Claude Opus 5.5 (High)`:** `adversarial-repair` (Dedicated Cross-Family Adversarial Red-Team & Constructive Theory Repair).

**North Star:** Find the **exact asymptotic solution** of the Shannon capacity of the 7-cycle,
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n},$$
currently certified at $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) \approx 3.3176672074$ (audited `d=700` lower checkpoint `3.2588407547461085`), with **zero shortcuts**, **zero rushing**, **zero arbitrary time/compute caps or quick kill-gates**, **zero incremental lower-bound chasing**, and **mandatory full-history deduplication + live cross-pollination** before execution.

---

## Three Fused Stage 31 Breakthrough Tracks (Option 4 — Parallel Quorum Sprint)

1. **Track 31-1 (`harmonic-physicist`, `Gemini 4 Neon XHigh`):** **Non-Conic $\otimes$-Closed Duals for Unrestricted $\Theta_{\mathrm{COP}(s_0)}(C_7) < \vartheta(C_7)$ & Non-Conic `W32.3` Spectral Points**
   - Attack the exact central bottleneck isolated in Stage 30: invent a **genuinely non-conic, $\otimes$-closed functional inequality on $p \in \Delta_{7^n}$** at fixed $s_0 \in (u_1, 0.60)$ (built on `Thm S30-3A.Bridge` Gibbs entropy + pointwise $p \le \vartheta_7^{-n}$ on $\mathcal{M}_n$ + 3-defect splitting, calibrated directly on Stage 30's certified $d = 2$ $\mathcal{K}_1$ & KKT-MILP ground truth) AND explore genuinely non-conic `W32.3` spectral points outside `Thm W26.1` (fitting rank) and `Thm S30-3C.1` ($T_G^{(k)}$ border subrank)!
2. **Track 31-2 (`exact-value-theorist`, `Gemini 4 Neon XHigh`):** **Close $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ Unconditionally via `Open Lemma S30-3A-Main` ($\mathcal{A}_2(M)$-Restricted Schrijver)**
   - Attack $\sup_{d \ge 1, L_0(M)=1} \vartheta'_{\mathcal{A}_2}(G_M)^{1/d} < \vartheta(C_7)^2/7 = 1.5724165$ (**zero $\pm 3$ modes!**): test $d = 5, 6$ irreducible zero-`EF53` bosses, rigorously settle direct-sum / block-diagonal scaling of $\vartheta'_{\mathcal{A}_2}$ (since $\vartheta'$ is non-multiplicative under $\boxtimes$), and attack an all-$d$ primal Farkas / Parseval lower bound on $\mathcal{A}_2(M)$ energy!
3. **Track 31-3 (`infdim-geometer`, `Gemini 4 Neon XHigh`):** **Conjecture D Middle Band `(0.5977, 0.8874)` & $\psi_2$-Carrier via Chang Structured Extraction (`GGMT Branch I Lift`) + `Lemma 2B` Diagnostic**
   - Close the remaining middle weight band $w/n \in (0.597701, 0.887377)$ as $\gamma \to 0$ and the weight-aware $\psi_2$-carrier budget $\sum_{E_{H'}} A_2^{\mathrm{wt}(h)} \le 2.60388^n$ above $w/n = 0.7473$ by making **Chang's large-spectrum subspace $H' = (\operatorname{span}\Lambda_\eta(C))^\perp$** quantitative across all $n \le 12$ adversarial families (keeping `Lemma 2B` $\Lambda_\infty \stackrel{?}{>} 0$ strictly as a rank-one positivity diagnostic)!

---

## Workflow & Hardware Hygiene (Strict)
- **Phase 0:** Full ~150+ stage historical review, deduplication & cross-pollination weapon map (`00_HISTORY_CHECK_STAGE31.md`, `theory-integrator`).
- **Phase 1 (Live 6-Chair Collaborative Blackboard Quorum — Beats 1 & 2):** Cross-family theorists + adversarial experts debate all 3 tracks, connect across the entire historical archive, repair subtle holes collaboratively, and lock `01_STAGE31_QUORUM_BLUEPRINT.md`.
- **Phase 2:** Deep uncapped parallel execution of Tracks 31-1, 31-2, and 31-3 with live `[spark]` cross-pollination and strict `[CERTIFIED]` vs. `[HEURISTIC]` vs. `[CONDITIONAL]` labels.
- **Phase 3:** Cross-family dual independent audit (`adversarial-repair` on `Opus 5.5 High` + `cross-field-synth` on `Neon XHigh`), plain-English master report (`STAGE31_EXACT_CAPACITY_REPORT.md`), and GitHub push.
- **Strict Hygiene:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (zero local RTX 4090 usage), total CPU `<= 24T` (`<= 6T` per active compute worker), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/scratch` (keep `scratch/` spotless when done, delete temp binaries!), NEVER edit read-only directories (`ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, `research/stage1..30/`).
