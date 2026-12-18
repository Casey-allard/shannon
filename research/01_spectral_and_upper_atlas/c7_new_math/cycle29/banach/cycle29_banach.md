# Cycle 29 — Target B Report (`@inventor-banach`, Deep-Theory Sprint 1 of 2)

- **Deliverables:** [verify_cycle29_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/verify_cycle29_banach.py), [cycle29_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/cycle29_banach_results.json)
- **Standalone Execution (`1T / 2 GiB prlimit / -B -u -W error`):** **`28.12s`** (`28.122s`), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `gate_harness.py = FULL_PASS (6.177s)`.
- **Probe 1 Cross-Check:** Verified `cb_haagerup` and `antisymmetric_2copy` baselines against [probe_clifford_phase_cvz_and_cbnorm_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/coder/probe_clifford_phase_cvz_and_cbnorm_results.json) to `< 1e-4`.

---

## 1. `M29-B1` (`Thm B29.1`): Non-Hermitian `cb` / Haagerup Tensor Norms & Antisymmetric 2-Copy Quantum Lovász

1. **`Thm B29.1a` (Non-Hermitian `cb`, Masked Operator, Dual-Haagerup & Diamond-DSW Collapse):**
   - **Schur `cb` Norm $\gamma_2$:** On $M_{ii}=1, M|_{\overline{E}}=1$ (or $M|_E=0$), $M = J_N$ (resp. $I_N$) achieves $\gamma_2(M) = 1.0$ trivially on every graph.
   - **Masked Operator Norm `diag-cb` & Dual Haagerup $\|J+X\|_{h^*}$:** For ANY complex non-Hermitian $X \in M_N(\mathbb{C})$ supported on $E(G)$, taking an optimal Hermitian primal Lovász matrix $B^* \succeq 0$ ($\mathrm{Tr}(B^*)=1, B^*|_E=0, \|B^*\|_1=1$) yields
     $$\vartheta(G) = \langle J_N, B^* \rangle = \mathrm{Tr}(B^*(J_N + X)) \le \|B^*\|_1 \|J_N + X\|_{\mathrm{op}} = \|J_N + X\|_{\mathrm{op}}.$$
     Thus real/complex `diag-cb` equals $\vartheta(G)$ on `C5` (`2.236068`, $\lambda_{\min}=-0.854102$), `C7` (`3.317667`, $\lambda_{\min}=-2.295897$), `C7_compl` (`2.109916`, $\lambda_{\min}=-1.774791$), **but explodes on `C5_sq` to `7.725425 > 5.0` (`G3` FAIL)** because $(J_5 + X_5^*)^{\otimes 2}$ fails the `=1` mask on mixed `(edge, non-edge)` non-edges of $C_5^{\boxtimes 2}$ by `1.381966` (`\lambda_{\min}(J_{25}+X_{25}^*) = -10.450850`). By vertex-transitivity, dual Haagerup obeys $\min \|J_N + X\|_{h^*} = N \cdot \min \|J_N + X\|_{\mathrm{op}}$ (`C5: 11.180340`, `C7: 23.223670`, `C7_compl: 14.769414`, `C5_sq: 193.135620`).
   - **Non-Hermitian Diamond/`cb`-DSW & Operator-Space Haagerup Norm $\|W\|_{M_N \otimes_h M_N}$:** Relaxing $W_{AB} \succeq 0$ in DSW to $\begin{pmatrix} Z_0 & W \\ W^T & Z_1 \end{pmatrix} \succeq 0$ with $(Z_k)_{ii} = \rho_k, \mathrm{Tr}(\rho_k)=1, W|_E=0$ collapses identically to $\vartheta(G)$ (`C5=2.236068, C7=3.317667, C7_compl=2.109916`) because Cycle 28's rank-1 witness $W_{AB}^* = M^* \otimes |u\rangle\langle u|$ remains feasible with $\|W_{AB}^*\|_{M_N \otimes_h M_N} = \|M^*\|_{\mathrm{op}} = \vartheta(G)$.

2. **`Thm B29.1b` (Antisymmetric $P_{\mathrm{anti}}$ & $\mathrm{Sym}^2$ 2-Copy Quantum Lovász Dichotomy):**
   - **Pure $P_{\mathrm{anti}}$:** Because $\mathbf{1}_{N^2} \in \mathrm{Sym}^2$, $\|P_{\mathrm{anti}} \mathbf{1}_{N^2}\|_2 = 0$, giving $\langle J_{N^2}, P_{\mathrm{anti}} Z P_{\mathrm{anti}} \rangle = 0$ identically.
   - **Pure $\mathrm{Sym}^2$ Breaks $\alpha$:** Although $\sqrt{\vartheta_{\mathrm{sym}}}$ drops (`C5: 2.058171`, `C7: 3.234606`, `C7_compl: 2.027293`), $\vartheta_{\mathrm{sym}}(C_5^{\boxtimes 2}) = 2 + \sqrt{5} = 4.236068 < 5 = \alpha(C_5^{\boxtimes 2})$ because non-symmetric optimal independent sets ($S=\{(0,0),(1,2),(2,4),(3,1),(4,3)\}$, where $(1,2)\sim(2,1) \in E$) cannot be symmetrized (`G1`/soundness FAIL).
   - **Forced $\mathrm{Tr}(P_{\mathrm{anti}} W) \ge \eta$ Soundness Catch-22 & 2-Copy PPT:** On $\overline{K_2}^{\boxtimes 2}$, $\mathbf{1}_4/2 \in \mathrm{Sym}^2$ forces $\vartheta_{\mathrm{anti},\eta}(\overline{K_2}^{\boxtimes 2}) = 4(1-\eta) < 4$ for all $\eta > 0$ (`eta=0.45 -> 2.2`, `0.50 -> 2.0`, `0.80 -> 0.8`), while `eta=0.45` ALREADY equals $\vartheta(G)^2$ on `C5` (`5.0`), `C7` (`11.006916`), and `C7_compl` (`4.451747`) (`max_anti@opt = 0.5080, 0.4869, 0.5966`), and `PPT` across $1 \mid 2$ (`W^{\Gamma_2} \succeq 0`) also collapses to $\vartheta(G)^2$ (`5.0, 11.006918, 4.451748`).

---

## 2. `M29-B2` (`Thm B29.2`): Indefinite Krein-Space $(p,q)$ Orthogonal Representations

1. **`Thm B29.2a` (Hyperbolic Boost Collapse of Unbounded Krein Umbrella):** In any $\mathbb{R}^{p,q}$ ($q \ge 1$), $c^\perp \in W^{\perp_{p,q}}$ can carry arbitrarily negative norm, breaking Bessel's inequality. On $K_1 \hookrightarrow \mathbb{R}^{1,1}$, $c(t) = (\cosh t, \sinh t)$ yields $\langle c(t), u_1 \rangle_{1,1}^{-2} = \mathrm{sech}^2 t \to 0$ (`t=4 -> 0.001341 < 1 = \alpha(K_1)`).
2. **`Thm B29.2b` (Krein Positive Inertia $\pi_+(G) = \alpha(G)$ & Tensor Sign-Flip `G3` Break):** For $\pi_+(G) := \min \{ n_+(M) : M=M^T, M_{ii}=1, M|_{\overline{E}}=0 \}$, Cauchy interlacing forces $\pi_+(G) \ge \alpha(G)$, achieved tightly by Krein representations:
   - `C5`: $(p,q) = (2,3)$ via circulant $I_5 - 5 A_{C_5}$ (`pi_+(C5) = 2 < sqrt(5)`, `G1` FAIL);
   - `C7`: $(p,q) = (3,4)$ via circulant $I_7 + 2.25 A_{C_7}$ (`pi_+(C7) = 3`);
   - `C7_compl`: $(p,q) = (2,5)$ non-circulant (`pi_+(C7_compl) = 2`).
   Yet `G3` fails both directly ($\pi_+(C_5^{\boxtimes 2}) \ge \alpha(C_5^{\boxtimes 2}) = 5 > 4 = \pi_+(C_5)^2$) and via Krein tensor sign-flip $(p_1,q_1) \otimes (p_2,q_2) = (p_1 p_2 + q_1 q_2, p_1 q_2 + q_1 p_2)$ (`(2,3)^2 = (13, 12)`, `(3,4)^2 = (25, 24)` from $(-) \otimes (-) = (+)$). Total rank $p+q = \mathrm{minrank}_{\mathbb{R}}(\overline{G})$ restores `G3` (`C5bar = 3 > sqrt(5)`, `G1` FAIL).
3. **`Thm B29.2c` (Trace-Defect-Bounded Krein Lovász Affine Inflation):** Bounding $\mathrm{Tr}(M_-) \le \tau$ in $M = M_+ - M_-$ ($\mathrm{Tr}(M)=1$) dualizes exactly to $\min_{X|_E} \left((1+\tau)\lambda_{\max}(J+X) - \tau\lambda_{\min}(J+X)\right) > \vartheta(G)$ for all $\tau > 0$ (`C5: 2.2361..5.3262`, `C7: 3.3177..8.9312`, `C7_compl: 2.1099..5.8955`, `G4` FAIL).

---

## 3. Controls, Gates (`G1–G4`), `gate_harness.py`, `Alon (1998)` & `Rule #1`

- **Controls:** `Haemers27` (`alpha=6, vartheta=9`), `K(7,3)` (`N=35, alpha=15, theta=15.0, chi_bar=18`), `C5^4_{lin,nonlin} = 25`, `C5^6_{lin,nonlin} = 125`.
- **Gate Harness (`gate_harness.py`):** Anchor Lovász `FULL_PASS` (`6.177s`; `G1=True, G2=True, G3=True, G4=False`).

| Candidate | `G1` ($C_5=\sqrt{5}$) | `G2` (Compl Lock) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.317667$) | Obstruction (`Rule #1`) |
|---|---|---|---|---|---|
| Schur `cb` $\gamma_2$ | False | False | True | False | $\gamma_2(J_N) = 1.0$ trivially |
| Non-Herm `diag-cb` / $\|J+X\|_{h^*}$ | True | True | False | False | $\ge \vartheta(G)$ via $\|B^*\|_1=1$; `C5_sq = 7.7254 > 5` (`G3` fail) |
| Non-Herm `cb`-DSW / $\|\cdot\|_h$ | True | True | True | False | Rank-1 $W_{AB}^*$ feasible with $\|W_{AB}^*\|_h = \vartheta(G)$ |
| 2-Copy $P_{\mathrm{anti}}$ / $\mathrm{Sym}^2$ | False | False | False | False | $\mathrm{Sym}^2$: `4.2361 < 5`; $\eta > 0$ breaks $\overline{K_2}^2$; `PPT12 = \vartheta^2` |
| Krein $(p,q)$ Umbrella / $\pi_+$ | False | False | False | False | Boost collapse `sech^2(t)->0`; $\pi_+(C_5)=2 < \sqrt{5}$, $(-) \otimes (-) = (+)$ |
| Krein Defect-Bounded ($\tau>0$) | False | False | False | False | Strict inflation $(1+\tau)\lambda_{\max} - \tau\lambda_{\min} > \vartheta$ |
