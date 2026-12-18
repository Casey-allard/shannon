# Prior-Work Full Archive Index (`Theta(C7) New-Mathematics Invention Lab`)

**Purpose:** Every inventor, coder, and critic in `c7_new_math` is explicitly authorized and encouraged to **read, cite, cross-pollinate, and build directly upon ALL prior work** across every campaign from Nov 29 – Dec 3.

> **Read-Only Rule:** Treat all legacy directories (`upper_attack_v6/`, `discovery_v5_archive/`, `/mnt/nvme2tb/shannon_exact_attack/`, `ShannonC7/`, `papers/paper/`, `papers/arxiv_paper_c7_lower/`) as **strictly read-only**. All new scripts, proofs, and artifacts go inside `research/01_spectral_and_upper_atlas/c7_new_math/cycle{N}/`.
> **User Strategic Mandate (Option 1 — Exact Solution Only):** Spend **ZERO** effort grinding tiny finite-$n$ lower-bound bumps above `3.2588`. Focus exclusively on mechanisms capable of proving **$\Theta(C_7) < \vartheta(C_7) = 3.3176672074$** OR asymptotically proving **$\Theta(C_7) = \vartheta(C_7)$** exactly.

---

## 0. Matmul-Free Ternary Modulo $\mathbb{Z}/256\mathbb{Z}$ Engine & Full Local OpenAI 2026 Math Corpus

- **Ternary Modulo $\mathbb{Z}/256\mathbb{Z}$ Matmul Replacement:**
  - [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py) — `uint8` add/sub wrap-around arithmetic over `{-1, 0, +1}` with **zero float matmul**; deploy freely for rapid discrete linear algebra, exact zero-testing, syndrome/coset screening, and rank sweeps whenever compute bottlenecks arise.
- **Full Local OpenAI 2026 Math Breakthroughs & Formal Math Corpus (Read-Only):**
  - `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/` — full local `openai/math` repository (`375+` result families / `730+` manuscripts, incl. `F379`, `F380`, `F378`, `F107`, `F095`, `F119`, `F126`, `F172`, `F266`, etc.).
  - `/mnt/nvme2tb/shannon_exact_attack/refs/family379_tex/` — full LaTeX sources of OpenAI Family 379 (`Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors` & `An-exponential-bound-for-sunflowers`).
  - `/mnt/nvme2tb/shannon_exact_attack/refs/anthropics-formal-math/` — local formal math reference archive.
  - [`OPENAI_2026_INSTRUMENTS_REVIEW.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md) & [`agent1_openai/REPORT.md`](file:///mnt/nvme2tb/shannon_exact_attack/agent1_openai/REPORT.md) — prior syntheses of OpenAI's `ten-proofs` and `openai/math` mechanisms.

---

## 1. `upper_attack_v6` (Generations 1–24, Dec 1–2)

- **Authoritative Index & Barrier Ledger:**
  - [`PRIOR_BARRIERS_INDEX.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md) — Complete Gen 1–23 sealed dead ends, verified positive theorems, and phase boundaries (`291` lines).
  - [`RESEARCH_LOG.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/RESEARCH_LOG.md) — Full chronological generation-by-generation log (`505` lines).
  - [`CROSS_POLLINATION.md` (gen24)](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/CROSS_POLLINATION.md) (plus `gen21/`, `gen22/`, `gen23/`, `gen24/`).
- **High-Leverage Banked Results & Unfinished Gen 24 Frontiers Worth Building On:**
  1. **Exact Linear Shannon Capacity of $C_p^c$ (`Thm G13` & `Cor G13b`):** $\alpha_{\mathrm{lin}}((C_7^c)^{\boxtimes n}) = 7^{\lfloor n/3\rfloor} \implies \Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3} \approx 1.912931 < 2.036699 \le \Theta(C_7^c)$, with $\mathfrak{p}$-adic valuation $v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$ in $\mathbb{Z}[\alpha]$ (`gen4/fourier/`).
  2. **Linear $(15, 4)$ Double Contraction & Branch-3 Hard Core (`gen24` Cluster 2 — `Thm G77`, `Thm G78(b)–(c)`):** Certified strict $\vartheta$-contractions at rate $R = 4/15 > 1/4$ on `H_{15,4}^{hub_glue}` and cyclic `H_cyc`; polynomial-time Edge-Span Factorization isolates **$W_E = U$ with $\mathrm{dist}(U^\perp) \ge 3$** as the true non-expander Branch-3 hard core, and equalized 4-triple conservation gives constant $\eta_{\mathrm{eq}} = -0.094412713344$ across all `8` edge pairs.
  3. **Operator Cones & Entangled-ONB Stabilization (`gen24` Cluster 1 — `Thm W2-18`, `W32.1–W32.3`, `S80`):** Proved why all 1-marginal cones $\mathcal{C}_m \supseteq \operatorname{SEP}_m$, tracial/non-tracial 1-party $\mathrm{NPA}_k$, and $\otimes$-closed copositive cones collapse to $\vartheta$, while isolating **entangled/asymptotic ONB stabilization** $M_{\mathrm{ON}}^{\mathrm{stab}}(f) := \sup_m M_{\mathrm{ON}}(f^{\otimes m})^{1/m}$ (`W2-18(b)`) and the circular-spectrum window $\phi(C_7^c) \in (2.109916, \sqrt{5}]$ (`Thm W32.3`).
  4. **Coupled `axis + mixed` `Las_2^+` / Kernel-Triangle `Las_3^+` Lifting (`gen24` Cluster 3 — `Thm S78–S79`, `gen23`):** `Las_3^+(C_7^2) = 10` (`100%` integer!), `Las_3^+(C_7^3) \le 34.189941`, and coupled `axis + mixed` drops `+64%` (`-1.8317%`) vs single-orbit axis-aligned `Las_2^+` snaps (`G_5`).
  5. **Parameter-Free Schrijver Super-Lovász Water-Filling (`Thm S10`, `gen4`)** & **Dual Subspace Transfer `Thm S3'` (`\kappa \in [0, 0.25]` zero-drop plateau via $U_{8,2}$, confining linear obstructions to `(0.25, 0.383701]`)**.

---

## 2. `discovery_v5` Archive (Dec 1)

- **Main Ledger & Stage Reports (`research/01_spectral_and_upper_atlas/discovery_v5_archive/`):**
  - [`LEDGER_V5.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/discovery_v5_archive/LEDGER_V5.md)
  - [`stage1_spectral_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/discovery_v5_archive/stage1_spectral_report.md) — Exact Active-Mode Conservation Law, `92.0% (d=5) -> 99.33% (d=10)` $\{\pm 3\}$-kernel dominance (`S_10 = 134,753`).
  - [`stage1_quad_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/discovery_v5_archive/stage1_quad_report.md) — Complete `486`-orbit atlas of `C_7^4` size-108 codes (`>60%` Fourier power in mixed 3-mode tuples).
  - [`stage2_upper_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/discovery_v5_archive/stage2_upper_report.md) & [`stage2_torus_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/discovery_v5_archive/stage2_torus_report.md).

---

## 3. `/mnt/nvme2tb/shannon_exact_attack/` (Nov 29 – Dec 1: Sprints 1–5 & Discovery v2–v4)

- **Initial Agent Reports & Harness:** `agent1_openai/REPORT.md` .. `agent6_synthesis/REPORT.md`, and mandatory submultiplicativity harness [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py).
- **Sprints 2–5:**
  - `sprint2_{k_networks,non5d_gadgets,noneuclidean,uor_spiralcore}/REPORT.md`
  - `sprint3_cross_swarm/MASTER_SYNTHESIS.md`
  - `sprint4_goal_campaign/PROGRESS_LEDGER.md`
  - [`SOCRATIC_ANATOMY.md`](file:///mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/SOCRATIC_ANATOMY.md) & `SOCRATIC_LEDGER.md` (channel polarization / spatial coupling, 1-RSB cavity / disordered packing, Ruelle dynamical transfer operators / fusion categories, hypergraph containers / flag algebras).
- **Discovery v3–v4:** `discovery_v3/DISCOVERY_LEDGER.md`, `discovery_v4/DISCOVERY_LEDGER_V4.md`, and `refs/`.

---

## 4. `c7_new_math` (Cycles 1–25, Dec 2–3) & Lean 4 Baselines

- **OpenAI 2026 Instruments Synthesis:** [`OPENAI_2026_INSTRUMENTS_REVIEW.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md) (`F379`, `F107`, `F095`, `ten-proofs`, `F119`, `F266`, `F172`).
- **Compute Acceleration:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py).
- **Headline Closures (`cycle{1..24}/critic/cycle{N}_scoreboard.md`):** Notably Cycle 23 `Thm A23.1–A23.2` ($\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}\boxtimes G) = \frac{2m+1}{2}\mathcal{H}_f^{\mathbb{F}}(G)$ retiring ALL Haemers & catalytic-Haemers bounds over all fields) and Cycle 24 (`Thm A24.1–A24.2, B24.1–B24.2, P24.1–P24.2, S24.1–S24.2`).
- **Lean 4 Verified Baselines (`/home/callard/shannon/ShannonC7/`, read-only):** `Wave25Lower.lean` (`3.258839180620259`), `LovaszC7.lean` (`3.317667207394096`), `ComplementLower.lean`, `ContinuousTorusAndCatalytic.lean`.
