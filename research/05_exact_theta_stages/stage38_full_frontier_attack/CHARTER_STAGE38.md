# Stage 38 Charter — Full-Frontier Quorum Attack on Exact $\Theta(C_7)$

**Date:** December 13, 2026  
**Repository:** `/home/callard/shannon` (`Casey-allard/shannon`, `main` at `821e96c` / Rev 90)  
**Workspace:** `/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/`  

## 1. The Sole North Star (Zero Inconsequential Sprawl)
Determine the **exact asymptotic Shannon capacity of the 7-cycle**:
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$
Certified ground-truth corridor (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, strictly read-only):
$$3.258840066218353 \;\text{(Lean 4)} \;<\; 3.2588407547461085 \;\text{(audited } d=700 \text{)} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207394095.$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain open. Every single track, theorem, and experiment in Stage 38 MUST aim directly at solving exact $\Theta(C_7)$ (zero inconsequential detours into side graphs, finite-power trophies, or already-sealed families).

## 2. Explicit User Mandate for Stage 38
1. **Pursue ALL genuinely open, non-sprawl doors — and EXPAND beyond 3–4 doors:** Leave no viable mathematical avenue unexplored; use a full-quorum blackboard think tank (expert theorists + adversarial experts) to engineer **5+ genuinely distinct, unsealed doors** directly targeting exact $\Theta(C_7)$.
2. **Full Historical Deduplication & Cross-Pollination First:** Before writing compute code, audit ALL 37 prior stages locally and on GitHub (`research/stage1..37/`, `docs/`, `ShannonC7/`, `git log`, read-only `/mnt/nvme2tb/` including the 16 local OpenAI Math 2026 preprints + `CONTENTS.md`) to ensure zero repetition of already-proved impossibility seals AND maximum cross-pollination of forgotten anomalies, proved lemmas, and structural bridges.
3. **Adversarial Goal & Direction Audit:** Have our adversarial advisor (`Claude Opus 5.5 High`) ruthlessly prune sprawl, challenge hidden assumptions, verify that every door directly attacks $\Theta(C_7)$, and co-invent genuine new attack mechanisms.
4. **ZERO Arbitrary Research Limits, Gates, or Kill Tests:** No 1-minute quick kills, no fail-closed gates, no artificial compute/depth shortcuts. Follow every surviving mathematical mechanism cleanly to a genuine theorem, construction, or exact structural boundary.

## 3. Execution Architecture
- **Phase 0 (Beat 0A + Beat 0B):**
  - *Beat 0A:* `00_HISTORY_CHECK_STAGE38.md` (`@theory-integrator`) + `00_ADVERSARIAL_DIRECTION_AUDIT.md` (`@adversarial-repair`, Claude Opus 5.5 High).
  - *Beat 0B:* Full-quorum live blackboard think tank across ALL 7 chairs (`@exact-value-theorist`, `@harmonic-physicist`, `@infdim-geometer`, `@clean-slate-inventor`, `@cross-field-synth`, `@adversarial-repair`, `@theory-integrator`) expanding Doors 1–3 into an exhaustive, historically deduplicated multi-door blueprint (`01_STAGE38_QUORUM_BLUEPRINT.md`), committed to GitHub (`Rev 91`).
- **Phase 1–2 (Full Parallel Open-Ended Execution Across ALL Surviving Doors):** Every surviving door executed to completion inside `phase1_doors/` and `phase2_synthesis/` with live cross-pollination on the board.
- **Phase 3 (Cross-Family Zero-Shared-Code Independent Audit):** Independent theoretical proof audit (`Claude Opus 5.5 High`) + independent numerical/combinatorial zero-shared-code replay (`Gemini 4 Neon XHigh`) inside `phase3_audit/`.
- **Phase 4 (`STAGE38_REPORT.md` + Top-Level Doc Sync + GitHub Push `Rev 92`).**

## 4. Strict Hardware & Repository Hygiene
- **ZERO LOCAL GPU USAGE:** Prefix every compute command with `CUDA_VISIBLE_DEVICES=""` (external job owns local RTX 4090). `Vast.ai = NO-GO`.
- **CPU Thread Cap:** Total swarm CPU strictly `<= 24T`.
- **Clean Workspace:** `TMPDIR=/home/callard/shannon/scratch` (leave empty!), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, remove compiled binaries before `[done]`.
- **Read-Only Protection:** NEVER modify `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, or `research/stage1..37/`.
