# Cycle 26 Execution Plan — Bounded 3-Cycle Option-1 Synthesis (Sprint 1 of 3: Cycles 26–28)

**Prior-Work Index:** [`PRIOR_WORK_ARCHIVE_INDEX.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md)  
**Authoritative Barriers & Banked Results:** [`PRIOR_BARRIERS_INDEX.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md), [`gen24/CROSS_POLLINATION.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/CROSS_POLLINATION.md), [`SOCRATIC_ANATOMY.md`](file:///mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/SOCRATIC_ANATOMY.md)  
**OpenAI 2026 Math Corpus (Read-Only):** `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/` (`CONTENTS.md`, `overview.tex`, `preprints/`)  
**Ternary Mod-256 Compute Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Cycle 25 Scoreboard:** [`cycle25_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/critic/cycle25_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (plus Cycle 25 `Thm B25.2`: $\alpha_q(C_7^{\boxtimes 2}) = 10 < 11$)

---

## 0. Option-1 Strict Strategic Mandate & Read-Only Boundaries
- **Option 1 (Exact Solution Only):** Spend **ZERO** effort chasing incremental finite-$n$ lower-bound bumps above `3.2588`. Attack ONLY mechanisms capable of proving **$\Theta(C_7) < 3.3176672074$** OR asymptotically proving **$\Theta(C_7) = 3.3176672074$** exactly.
- **Strictly Read-Only Directories:** NEVER modify `upper_attack_v6/`, `discovery_v5_archive/`, `/mnt/nvme2tb/shannon_exact_attack/`, `ShannonC7/`, `papers/paper/`, or `papers/arxiv_paper_c7_lower/`. Write all Cycle 26 deliverables inside `research/01_spectral_and_upper_atlas/c7_new_math/cycle26/`.

---

## 1. Permanently Sealed Branches (Gen 1–24 + Cycles 1–25 — DO NOT RE-PROVE)
- ALL Haemers / fractional Haemers / catalytic Haemers / projective rank $\xi_f$ / 3-tensor Haemers (`Thm A23.1–A23.2, P23.1a, W2-12, S76`);
- ALL Kronecker-valid degree-$2k$ SOS (`M_{2k} \succeq 0`, `Thm A24.2, P25.1`), ALL 1-marginal degree-$2m$ non-SOS umbrellas & entangled-ONB stabilization $M_{\mathrm{ON}}^{\mathrm{stab}}$ (`Thm S80(a), W2-21`);
- ALL bipartite $\otimes$-closed DSW operator cones & $\otimes$-closed copositive cones (`Thm W32.2, W32.4(a)–(c)`), single-party `NPA_k` & 2-copy $\alpha_q(C_7^{\boxtimes 2}) = 10$ (`Thm W32.1, B25.2`);
- Continuous-torus Cohn–Elkies (`Thm P25.2a`), weak-clique 3-tensors & $\mathbb{F}_7^n$ CLP degree bounds (`Thm A25.1`), unweighted supersaturation vs $c_{\mathrm{lov}}^n$ & $n \ge 2$ quadratic $c_I(z)$ integrality LPs (`Thm S25.1–S25.2`), reverse-HC / Shearer / Rényi / Vrana $E_\alpha^{\mathrm{QR}}$ / `F379` wire networks (`Thm W5.1, R-F379`).

**Mandatory Discipline & Controls:**
- BOTH coder probes **`< 45s`** and ALL 4 inventor scripts **`< 60s`** standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>` (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`). Every SAT / CP-SAT / MILP call MUST have an explicit `<= 3s` timeout or conflict cap!
- **Mandatory Gates (`G1–G4`):** Exact calibration on `C5 >= sqrt(5)`, `C5_sq`, `C5^4_lin25`, `C5^4_nonlin25`, `C5^6_lin125`, `C5^6_nonlin125`, `Haemers27`, `K(7,3)`, `C7_compl`; complement-product lock ($f(C_7)f(\overline{C_7}) \ge 7$); Alon (1998) single-target soundness checked via [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py); and `Rule #1` asymptotic tensor-power audit.

---

## 2. Four Cross-Campaign Cycle 26 Targets (Sprint 1 of 3)

1. **Target A (`@inventor-algebra`) — `gen24` Cluster 2 Linear Contraction ($w_0^{(4)}$ & `U_{AF,glue}^{(d)}` Multi-Block Detection via `ternary_mod256_engine.py`) (`M26-A1`) + OpenAI `F179` / `F196` Cyclotomic & Group-Ring Obstructions (`M26-A2`):**
   - **`M26-A1`:** Build directly on [`gen24_fourier_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/fourier/gen24_fourier_report.md) (`Thm G77`) and [`gen24_wild2_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild2/gen24_wild2_phase_d.md) (`Thm W2-22`): import [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py) (`uint8` mod-256) to build a fast **multi-block / low-weight dual-block detector** that automatically isolates $U_1$ inside $U_{\mathrm{AF,glue}}^{(d)}$ ($d=3, n=21$, recovering $\vartheta^{1/7} = 3.253636 < 3.317667$), AND test $H_{15,4}^{\mathrm{priv\_glue}}$ + random non-hub AF `(14,4)`/`(15,4)` codes toward proving $w_0^{(4)} = 15$ ($R_{\mathrm{sat}}^* = 1/4$).
   - **`M26-A2`:** Mine OpenAI **`F179`** (*Circulant Hadamard & Barker-sequence conjectures*) & **`F196`** (*Kaplansky zero-divisor counterexample*) from `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`: test whether `F179` cyclotomic field-descent / Turyn self-conjugacy lifts `Thm A25.2`'s $(1-\zeta_7)$-adic / `Thm G13`'s $\mathfrak{p}^k$-adic duals onto linear & nonlinear $C_7^{\boxtimes n}$.

2. **Target B (`@inventor-banach`) — OpenAI `F325` (Complete Crouzeix) / `F262` (Sharp Lieb–Thirring) / `F294/F299` (Quasitrace & $C^*$-Tensor Failures) (`M26-B1`) + Multi-Copy `NPA-(1+AB)` Submultiplicativity Audit (`M26-B2`):**
   - **`M26-B1`:** Evading `gen24` [`gen24_wild_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/wild/gen24_wild_phase_d.md) `Thm W32.4(a)` (which seals linear conic programs with $\otimes$-closed diagonal compression): mine OpenAI **`F325`**, **`F262`**, and **`F294/F299`** from `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/` and test whether nonlinear completely-bounded functional-calculus (`F325`), sharp spectral-moment Lieb–Thirring (`F262`), or non-tracial quasitrace functionals break below $\vartheta(C_7)$ while passing `G1–G3` + `gate_harness.py` (or prove an exact obstruction).
   - **`M26-B2`:** Test Cycle 25 `Thm B25.2`'s symmetry-reduced `NPA-(1+AB)` ($\alpha_q(C_7^{\boxtimes 2}) = 10$) on strong products (`C5 x C7`, `C7 x C7_compl`, `C5_sq`) and check whether `NPA-(1+AB)` obeys `G2/G3` or fails supermultiplicatively like `Las_2^+` (`Thm W30.1`), plus check `C7_sq[\overline{K_2}]` blowup scaling.

3. **Target C (`@inventor-packing`) — OpenAI `F157` (Colin de Verdière) & `F175/F176/F186` (Talagrand / Second Kahn–Kalai Hypergraph Thresholds) (`M26-P1`) + `gen24` Cluster 3 `Las_3^+` Kernel-Triangle & Coupled `axis + mixed` Audit (`M26-P2`):**
   - **`M26-P1`:** Mine OpenAI **`F157`**, **`F175`**, **`F176`**, and **`F186`** from `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`: test whether Colin de Verdière / Strong Arnold Property invariants ($\mu, \nu, \xi$) or fractional expectation-threshold hypergraph covers yield a `G1–G3`-sound upper bound breaking `3.5` / `3.317667` on `C7` (strictly calibrated on `C5, C5_sq, C7_compl, Haemers27, K(7,3)` + `gate_harness.py`).
   - **`M26-P2`:** Decisively audit `gen24` Cluster 3's **coupled `axis + mixed` `Las_2^+`** (`gen24_spectrum_report.md`) and **`Las_3^+` kernel-triangle `T_pack \subset K_2`** (`Las_3^+(C_7^{\boxtimes 2}) = 10` vs `C5 x C7` and `C7 x C7_compl`) against `Thm W30.1` & `Rule #1` to determine whether ANY submultiplicative regularization survives.

4. **Target D (`@inventor-sift`) — OpenAI `F159` (Kelley–Meka Quasipolynomial Szemerédi) + `gen24` `Thm G78(c)` Nonlinear Lifting (`M26-S1`) & Direct Option-1 Exact-Limit $\Theta(C_7) \stackrel{?}{=} \vartheta(C_7)$ Cavity / Polarization Test (`M26-S2`):**
   - **`M26-S1`:** Mine OpenAI **`F159`** (*Erdős reciprocal-sum / quasipolynomial Szemerédi bounds*) from `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`: test whether Kelley–Meka $L^p$ almost-periodicity / Bohr-set sifting coupled with `gen24` `Thm G78(c)` ($\eta_{\mathrm{eq}} = -0.0944127$ on `C7` vs `+0.309017` on `C5`) and `Thm G77` lifts the linear contraction onto arbitrary nonlinear independent sets $I \subset \mathbb{Z}_7^n$ (calibrated strictly on `C5^6_lin125` & `C5^6_nonlin125`!).
   - **`M26-S2`:** Test the **opposite exact-solution hypothesis ($\Theta(C_7) = \vartheta(C_7)$ vs $< \vartheta(C_7)$)** using [`SOCRATIC_ANATOMY.md`](file:///mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/SOCRATIC_ANATOMY.md) + OpenAI **`F229/F234`** (exact reconstruction/cavity thresholds): compute RS & 1-RSB Bethe/Cavity free entropy and Arıkan channel-polarization / algebraic-syndrome asymptotic rates on `C5, C7, C7_compl, C5_sq, C7_sq` — checking whether cavity free entropy predicts `3.317667` or strictly `< 3.317667` (ZERO finite-$n$ lower-bound grinding!).

---

## 3. `@lab-coder` Two `< 45s` Probes (`cycle26/coder/`)

1. **`probe_gen24_privglue_and_openai_corpus.py` (`-> probe_gen24_privglue_and_openai_corpus_results.json`, Targets A & B + shared OpenAI digest):**
   - Extract exact problem statements, mechanisms, and theorem pointers for **`F157, F159, F175, F176, F179, F186, F196, F229, F234, F262, F294, F299, F325`** from `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/{CONTENTS.md,overview.tex}` into JSON so all 4 inventors can cite them accurately.
   - Import [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py) to screen $H_{15,4}^{\mathrm{priv\_glue}}$, random non-hub AF `(14,4)`/`(15,4)` codes, and low-weight dual-block detection on $U_{\mathrm{AF,glue}}^{(3)}$ ($n=21$).

2. **`probe_cavity_polar_and_cdv_las3.py` (`-> probe_cavity_polar_and_cdv_las3_results.json`, Targets C & D):**
   - RS / 1-RSB Bethe cavity free entropy & zero-error polarization channel capacities on `C5, C7, C7_compl, C5_sq, C7_sq`.
   - Colin de Verdière / Strong Arnold Property baselines on `C5, C7, C7_compl, Haemers27`; Kelley–Meka $L^p$ almost-periodicity & Bohr-set density-increment metrics on `C7_p4(108), C7_p5(367), C7_p6(1109)` vs `C5^6_lin125` and `C5^6_nonlin125`.

---

## 4. Verification Protocol (`@gate-critic`)
Verify BOTH coder probes **`< 45s`** & ALL 4 inventor scripts **`< 60s`** standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`), enforce Option 1 compliance (zero minor lower-bound grinding), `G1–G4`, `C5, C5_sq, C5^4_lin25, C5^4_nonlin25, C5^6_lin125, C5^6_nonlin125, Haemers27, K(7,3), C7_compl`, `gate_harness.py`, Alon (1998) single-target soundness, complement-product lock, and `Rule #1`. Write `cycle26/critic/critic_*.md`, post `cycle26/critic/cycle26_scoreboard.md`, and tag `@coordinator`. Escalate immediately if ANY `G1–G4`-sound mechanism breaks `< 3.3176672074` OR proves asymptotically $\Theta(C_7) = 3.3176672074$!
