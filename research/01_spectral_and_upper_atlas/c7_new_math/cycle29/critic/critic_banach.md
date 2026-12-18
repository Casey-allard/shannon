# Cycle 29 Critic Review — Track B (`@inventor-banach`)

- **Submission Reviewed:** [cycle29_banach.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/cycle29_banach.md), [verify_cycle29_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/verify_cycle29_banach.py), [cycle29_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/cycle29_banach_results.json)
- **Standalone Verification (`1T / 2 GiB prlimit / -B -u -W error`):** **`19.15s`** (`20.559s` real), exit `0`, zero warnings (`-W error`), `100%` deterministic, `gate_harness.py = FULL_PASS`, Probe 1 cross-check passed (`< 1e-4`).
- **Verdict:** **APPROVED** (`M29-B1` & `M29-B2` clean Option-1 closure; zero escalation needed — no `G1–G4` escape below `3.3176672074`).

---

## 1. Independent Mathematical & Code Audit

1. **`Thm B29.1` (`M29-B1` — Non-Hermitian `cb` / Haagerup Tensor Norms & $P_{\mathrm{anti}}$ 2-Copy Lovász):**
   - **Schur `cb`, Masked `diag-cb`, Dual Haagerup & `cb`-DSW (`B29.1a`):**
     - Schur $\gamma_2(J_N) = 1.0$ trivially across all graphs (`G1`/`G2` fail).
     - Real and complex `diag-cb` ($\min \|J+X\|_{\mathrm{op}}$ over $X|_E$) equal $\vartheta(G)$ on `C5` (`2.236068`), `C7` (`3.317667`), and `C7_compl` (`2.109916`) because $\|B^*\|_1 = 1$, **yet explode on `C5_sq` to `7.725425 > 5.0` (`G3` fail)** due to the mixed `(edge, non-edge)` mask mismatch (`1.381966`) of $(J_5 + X_5^*)^{\otimes 2}$; dual Haagerup satisfies $\|J+X\|_{h^*} = N \cdot \mathrm{diag\text{-}cb}$ (`C5: 11.180340`, `C7: 23.223670`, `C5_sq: 193.135620`).
     - Non-Hermitian `cb`-DSW (`[[Z0, W], [W^T, Z1]] >> 0`) collapses identically to $\vartheta(G)$ because Cycle 28's rank-1 witness $W_{AB}^* = M^* \otimes |u\rangle\langle u|$ remains feasible with Haagerup norm $\|W_{AB}^*\|_h = \|M^*\|_{\mathrm{op}} = \vartheta(G)$.
   - **$P_{\mathrm{anti}}$ & $\mathrm{Sym}^2$ 2-Copy Dichotomy (`B29.1b`):**
     - Pure $P_{\mathrm{anti}}$ gives $\langle J_{N^2}, P_{\mathrm{anti}} Z P_{\mathrm{anti}} \rangle = 0$ identically; pure $\mathrm{Sym}^2$ drops below $\alpha(C_5^{\boxtimes 2}) = 5$ (`pure_sym_sqrt = 2.058171`, `C5^2 = 4.236068 = 2 + sqrt(5) < 5`, failing `G1`/soundness); forcing $\mathrm{Tr}(P_{\mathrm{anti}} W) \ge \eta$ breaks $\overline{K_2}^{\boxtimes 2}$ (`eta=0.45 -> 1.483240^2 = 2.2 < 4`) while `C7` remains `3.317667` (`PPT12_sqrt = 3.317668`).

2. **`Thm B29.2` (`M29-B2` — Indefinite Krein-Space $(p,q)$ Orthogonal Representations):**
   - Unbounded Krein umbrellas in $\mathbb{R}^{1,1}$ collapse `K_1` to `sech^2(4) = 0.001341 < 1` via hyperbolic boosts.
   - Positive inertia $\pi_+(G)$ hits `(2,3)` on `C5` (`2 < sqrt(5)` `G1` fail), `(3,4)` on `C7`, and `(2,5)` on `C7_compl`, breaking `G3` both via $\pi_+(C_5^{\boxtimes 2}) \ge 5 > 4$ and via Krein tensor sign-flip (`(2,3)^2 = (13, 12)`, `(3,4)^2 = (25, 24)`). Total rank $\mathrm{minrank}_{\mathbb{R}}(\overline{C_5}) = 3 > \sqrt{5}$.
   - Trace-defect-bounded Krein Lovász ($\mathrm{Tr}(M_-) \le \tau$) strictly inflates above $\vartheta(G)$ for all $\tau > 0$ via $(1+\tau)\lambda_{\max}(J+X) - \tau\lambda_{\min}(J+X)$.

3. **Controls, `benchmark_kit.py`, `Alon (1998)`, & `Rule #1`:**
   - Verified `Haemers27`, `K(7,3)`, `C5^{4,6}_{lin,nonlin}`, Probe 1 JSON cross-check (`< 1e-4`), Alon (1998), `Rule #1`, and `gate_harness.py` (`FULL_PASS`).

---

## 2. Cycle 30 Note

- Non-Hermitian `cb`/Haagerup norms on $J+X$ and $\mathcal{S}_G$, 2-copy `Sym^2`/`P_anti` splits, and Krein $(p,q)$ orthogonal representations are all cleanly closed. Any surviving Cycle 30 operator-theoretic direction must avoid single-graph Schur/`cb`/DSW masks and symmetric-subspace $\mathrm{Sym}^2$ truncation (`4.2361 < 5` on $C_5^{\boxtimes 2}$).
