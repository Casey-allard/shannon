# Stage 41 Charter — Exact `Las_2(G_{27}^4)` & `Las_2(C_7^4)` Decision, `Law M3-D1` Spectral-Leverage Primals, Asymptotic Class #1 4-Tensor Micro-Crack, & $U$-Sensitive Asymmetric `GPI`

**Date:** December 13, 2026  
**Repository:** `/home/callard/shannon` (`Casey-allard/shannon`, `main` at `eb0cd65` / Stage 40 Rev 97)  
**Workspace:** `/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/`  
**Swarm Title:** `Theta(C7) Stage 41 Exact-Capacity Quorum`

---

## 1. Sole North Star (Zero Inconsequential Sprawl)
Determine the **exact asymptotic Shannon capacity of the 7-cycle**:
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$

**Exact Certified Ground-Truth Corridor (UNCHANGED through Stage 40 — 100% honest status):**
- Pure-kernel in-repo Lean 4 ([Main.lean](file:///home/callard/shannon/ShannonC7/Main.lean), 74 files, 20,010 theorems, `0 sorry`, `0 native_decide`, **STRICTLY READ-ONLY**):
  $$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672073940954.$$
- Independently audited `d = 700` physical lower checkpoint (Stage 26 Cycle 23, `500,650,591` pairs verified `0` conflicts):
  $$3.2588407547461085 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7).$$
- Also Lean-certified: $\Theta(\overline{C_7}) \ge 2.056599295491104$, $\Theta(C_7 \boxtimes \overline{C_7}) = 7$, $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3}$, exact equivalence to unit-cube $L_\infty$-packing on $(\mathbb{R}/3.5\mathbb{Z})^n$ (`ContinuousTorusAndCatalytic.lean`), and `NonPerronBarrier.lean` (no finite nonnegative integer transfer matrix can equal $\vartheta(C_7)$).

**Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain completely open.**

### Hard Anti-Drift Rules
1. Every move MUST target either (a) an all-$n$ mechanism capable of proving exact $\Theta(C_7)$ or strictly moving the asymptotic corridor (`< 3.3176672074` or `> 3.2588407548`), OR (b) the explicitly designated landmark sub-problem $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.
2. **NO finite-power trophy chasing** ($\alpha(C_7^{\boxtimes d})$ whose $d$-th root $\le 3.2588407548$). Any primal attack MUST aim strictly at genuine asymptotic breaks above `C23` ($d = 5: 368$, $d = 6: 1{,}198$, $d = 7: 3{,}904$, $d = 8: 12{,}722$, or all-$n$ asymptotic families).
3. **NO incremental grinding** of already-saturated mechanisms (`baseR5`/`H_6`/`G_15` substitution books, 700D patch polishing, `[13,8]_7` finite non-existence).
4. **NO premature Lean 4 formalization:** Keep `ShannonC7/` strictly read-only until an asymptotic corridor bound actually moves (or the user explicitly approves formalizing a landmark theorem).

---

## 2. Stage 41 Four-Move Frontier (Plus Phase-0 Clean-Slate Opening)

1. **Move 1 (`harmonic-physicist` — Flagship `Conj L_\infty` Decision):**
   - Compute the **exact full-block primal + dual of `Las_2(G_{27}^{\boxtimes 4})`** (`658` blocks already constructed in Stage 40 `M1`, $N = 531{,}441$, currently $\ge 2{,}137.4268$, plus Audit B `B40-2`'s `44.3976` signed shell) via certified primal+dual first-order ADMM / dual-checked conic solves to determine the decisive step ratio $n = 3 \to 4$ against `8.46–8.63` and `9`!
   - Compute the **first exact `Las_2(C_7^{\boxtimes 4})` dual** (`35 × 1161` blocks) against $\alpha(C_7^{\boxtimes 4}) \in [108, 112]$ — the first real `Q1` upper-bound data beyond $n = 3$.
   - *Strategic Branch Point:* If `Las_2(G_{27}^{\boxtimes n})` climbs decisively toward `9^n` (ratio $\ge 8.9$), fixed-level `Las_2` is empirically dead as a Shannon-capacity gap detector and we pivot cleanly off fixed-level SOS onto higher-order / genuinely non-`Las_2` duals!
2. **Move 2 (`infdim-geometer` — Spectral-Leverage Primal Design from Empirical `Law M3-D1`):**
   - Leverage Stage 40's `A38-3`-controlled empirical discovery (`Law M3-D1` + exact closed-neighborhood Parseval identity $\sum_{\xi \neq 0}(-\prod c_\xi)|\widehat{\mathbf{1}_C}(\xi)|^2 = 3^d|C|^2 - 7^d|C|$): every optimal $d = 4..7$ code crushes symmetric $(\pm 3, \pm 3, \pm 3)$ `4×–9×` below random-MIS nulls while concentrating stop-band Fourier power on skewed $w_3 = 1$ planes **`(3, ±1, ±1)`** (`+4.0489`) and **`(3, ±2, ±1)`** (`+1.0000`).
   - Turn this spectral-leverage objective into a constructive search + asymptotic theory calibrated strictly on `Gate G1` ($C_5$) and size-matched random-MIS nulls (`A38-3`), aimed **strictly at genuine asymptotic breaks above `C23`** ($d = 5: 368$, $d = 6: 1{,}198$, $d = 7: 3{,}904$, $d = 8: 12{,}722$, or non-periodic $d \to \infty$ families).
3. **Move 3 (`clean-slate-inventor` — Sole Remaining 4-Tensor Non-Submodular Crack & Clean-Slate Invention):**
   - Resolve the **asymptotic Class #1 4-tensor micro-crack** ($m_{01} \ge 2 \wedge m_0 + m_1 + m_{02} + m_{03} \ge 2$, $\operatorname{minrk} \ge 5$) and exact $s = 4$ asymmetric-rectangle crossing-sum `R1` (proving $\operatorname{pr}_{\overline{F}}(T_n) \ge \mathcal{H}_f(G)^n$ or exhibiting an explicit reflexive-closure escape witness!).
   - Also hold Phase-0 open space for any **genuinely new first-principles non-submodular, non-unitarily-invariant upper-bound mechanism** (e.g., proportional-degree `deg = c*n` polynomial/SOS methods or non-1-marginal / algebraic-degeneration functionals) that clears the History Check and Calibration Quartet `(G1)–(G4)` on paper FIRST!
4. **Move 4 (`exact-value-theorist` — `(LANDMARK)` $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ via $U$-Sensitive Asymmetric `GPI`):**
   - Attack `Open Lemma T4-DenseV` (`11.76%` interior $\Delta_2$ island, $s < 0.0993\,r$) using a **$U$-sensitive (non-$U$-erasing) dual**, generalizing Stage 40 Audit B `B40-4`'s `-9.9%..-16.8%` asymmetric `|B_2| = 1` `GPI` drop (`5.086..5.510` below $F_0^4$, keeping all $a$-coordinates!) to arbitrary $r$ to complete unconditional $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.

---

## 3. Seven-Chair Cross-Family Quorum & 4-Phase Discipline

| Chair | Model (Pinned) | Role Across Phases 0–4 |
|---|---|---|
| **`adversarial-repair`** | **`Claude Opus 5.5 (High)`** (`claude-opus-5-5-high`) | Beat-0A Direction Audit (`00_ADVERSARIAL_DIRECTION_AUDIT_S41.md`), Beat-0B red-team verdicts, and **Phase-3 Audit A** independent proof & counterexample audit (`phase3_audit/AUDIT_A_PROOFS_OPUS55.md`). |
| **`theory-integrator`** | **`Gemini 4 Neon (XHigh)`** (`gemini-4-neon-xhigh`) | Beat-0A 40-Stage History Check (`00_HISTORY_CHECK_STAGE41.md`), locking `01_STAGE41_QUORUM_BLUEPRINT.md`, live cross-pollination, and reconciled `STAGE41_REPORT.md`. |
| **`harmonic-physicist`** | **`Gemini 4 Neon (XHigh)`** | Move 1 Lead (`Las_2(G_{27}^4)` primal+dual & `Las_2(C_7^4)` dual). |
| **`infdim-geometer`** | **`Gemini 4 Neon (XHigh)`** | Move 2 Lead (`Law M3-D1` spectral-leverage primal design strictly targeting $> C23$). |
| **`clean-slate-inventor`** | **`Gemini 4 Neon (XHigh)`** | Move 3 Lead (asymptotic Class #1 4-tensor micro-crack, $s=4$ `R1`, & genuinely new non-submodular ideas). |
| **`exact-value-theorist`** | **`Gemini 4 Neon (XHigh)`** | Move 4 Lead (`Open Lemma T4-DenseV` via $U$-sensitive asymmetric `GPI` dual). |
| **`cross-field-synth`** | **`Gemini 4 Neon (XHigh)`** | Beat-0B cross-move red-teamer + **Phase-3 Audit B** 100% zero-shared-code independent numerical/SDP/LP/combinatorial replay & hygiene audit (`phase3_audit/AUDIT_B_REPLAY_NEON.md`). |

### Mandatory Mathematical Calibration Quartet (NOT Time/Compute Gates)
- **`W32.3` Complement-Sacrifice Window:** Any multiplicative $\Phi \in \Delta(\mathcal{G})$ with $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$ MUST place $\Phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5}]$.
- **`Gate G1` ($C_5^{\boxtimes 2m}$):** Any upper-bound or structural claim for $C_7$ MUST NOT over-kill $C_5$ (where $\Theta(C_5) = \vartheta(C_5) = \sqrt{5}$ is tight).
- **`G0` Random-Set Ghost & `A38-3` Random-MIS Null:** Every dual must require exact zero-conflict `{0,1}` integrality; every empirical structural claim on optimal codes must be benchmarked against size-matched random/local-search MIS nulls.
- **Positive Control Compass (`Haemers G_27`):** $\Theta(G_{27}) \le 7 < 9 = \vartheta(G_{27})$ — test new upper-bound engines on $G_{27}$ to verify gap-detection capability.

### Permanently Banned Practices
- **NO arbitrary time limits, compute caps, 1-minute / 5-minute fail-closed kill gates, or shortcuts.**
- **NO single-solver unverified claims:** Never trust a single low-accuracy residual (`SCS` `1e-5` overshoot caught in `B40-1`), proxy eigenvalue (`B39-4`), or vacuous floor below $\alpha$ (`M1-7`).
- **NO conflating finite/single-letter proofs with asymptotic proofs** or empirical design principles with proved theorems.

---

## 4. Strict Hardware & Repository Hygiene
- **GPU Policy:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (ZERO local RTX 4090 usage unless explicitly authorized by the user). `Vast.ai = NO-GO` unless user approves a justification brief.
- **CPU Budget:** Total swarm CPU `<= 24T` (`<= 5T` per Phase-1 chair, `<= 8T` per Phase-3 auditor; export `OMP_NUM_THREADS=... OPENBLAS_NUM_THREADS=... MKL_NUM_THREADS=...`). Compiled C++ (`-O3 -march=native -fopenmp`) with bit-sliced balanced-ternary `(pos_bits, neg_bits)` `XOR + POPCOUNT` (`avx512_vpopcntdq`) mod $\mathbb{Z}/256\mathbb{Z}$ encouraged for exponential discrete searches — delete all compiled binaries before finishing!
- **Python & Scratch:** Always run `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error`. NEVER write to `/tmp`; leave `scratch/` completely empty at checkpoint; never detach `PPID=1` jobs.
- **Strictly Read-Only Paths:** NEVER modify `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, or `research/stage1..40/`.
