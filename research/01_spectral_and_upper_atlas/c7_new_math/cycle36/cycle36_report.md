# Cycle 36 Report: Anisotropic Linear Closure, Audited CVZ 3-Tensor Functional, Exact $H_7$ Self-Substitution, & Multi-Coset Torus Codes

- **Directory:** [cycle36/](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/)
- **Baseline:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` ([Wave25Lower.lean](file:///home/callard/shannon/ShannonC7/Wave25Lower.lean), [LovaszC7.lean](file:///home/callard/shannon/ShannonC7/LovaszC7.lean))

---

## Summary Table

| Track | Mechanism | Best Value / Outcome | vs Baseline (`3.258839`–`3.317667`) | Gates & Soundness |
| :--- | :--- | :--- | :--- | :--- |
| **1A. Option 1** | Anisotropic Lovász product, priority-ordered deconflicted dual, & cutting-plane oracle | Closed `9/14` (`0/14` aniso, `9/14` priority, `2/2` exact oracle); closed all `4/4` `n=10,m=3` (`3.27135–3.27435`) | Remaining `5` uncovered (`n=12,m=3 d*=7,8` & `n=14 d*=6`); `0` closed via aniso (`max W <= 0.5157 < 1`) | Poisson `err=1.33e-15`; exact `dim<=6` checks pass |
| **1B. Option 1** | Audited CVZ 3-Tensor Quantum Functional $\Phi_{\mathrm{CVZ},3}(G)$ (`C_5, C_7, C_7^c`) | `C_5 = 5.000000`, `C_7 = 6.999994`, `C_7^c = 6.999998` | Does not beat `TH7` (`7.0` vs `3.31767`) on generic Powell/circulant tensors | `<3>,<5>,W,C5_rk3` pass; `alpha_lb` & `G2` (`48.9999 >= 7`) pass |
| **2A. Option 2** | Exact `H_7` weighted capacity ($m=1..4$), $\vartheta(H_7)$ vs $\vartheta(H_6)$, & 2-step self-substitution | `th_H7 == th_H6` for all 5 realizations (`R165_w25`: `m2=3.25883918`, $\vartheta^{1/165}=3.25884365$); 2-step locks onto `[5,5,2,2,0,2,2]` | Does not beat `Wave25 = 3.25883918`; strong powers of `R165_w25` bounded `<= 3.25884365` | Simplicial dominance verified; exact integer / SCS checks |
| **2B. Option 2** | Hybrid quotient-coset codes & multi-coset non-Bravais cyclic torus packings | Quotient `(5,2)`: `343` (`3.214096`); multi-coset `k=3`: `28` (`3.036589`), `k=4`: `90` (`3.080070`) | Below `Wave25 = 3.258839` and 1-coset Bravais (`31`, `105`) | `0`-edge & `d_inf >= 2/7` verified |

---

## Key Findings by Track

1. **Track 1A ([option1_anisotropic_linear_closure.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option1_anisotropic_linear_closure.py) $\to$ [results](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option1_anisotropic_linear_closure_results.json), `2437.41s`):**
   - **Anisotropic Lovász Product Wall (`0/14`):** Analytic sensitivity $W(j^*) \le 0.5157 < 1$ across all 14 tested active-free codes (`n=7..14`), keeping the uniform Lovász point `c = C0 * 1` strictly locked as a local maximum (`rate = TH7`).
   - **Priority Deconflicted Closure (`9/14`):** Reordering dual blocks by smallest support (`wt=3,4`) immediately closed all 4 `n=10, m=3` dense codes (`3.27135–3.27435 < TH7`), leaving only `RandAF_dense_n12_m3_{1..4}` (`dim=9, d*=7,8`) and `RandAF_sparse_n14_m4_1` (`dim=10, d*=6`) open (where dual cutting-plane lower estimates sit at `3.20455–3.28252` before full character certification).

2. **Track 1B ([option1_cvz_3tensor_quantum.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option1_cvz_3tensor_quantum.py) $\to$ [results](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option1_cvz_3tensor_quantum_results.json), `453.26s`):**
   - Fixed the prior $C_7^c$ Sinkhorn cutoff/unbounded-Powell artifact (`cutoff = 1e-15 * max_ev`, box bounds `[-4, 4]`, explicit independent-set projector checks `P_I`, wider `[-18, 18]` L-BFGS-B exponents).
   - Audited values cleanly satisfy `alpha_lb` and `G1`/`G2`: `C_5 = 5.000000`, `C_7 = 6.999994`, `C_7^c = 6.999998`, `G2_product = 48.999942 >= 7.0`.

3. **Track 2A ([option2_h7_asymptotic_capacity.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option2_h7_asymptotic_capacity.py) $\to$ [results](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option2_h7_asymptotic_capacity_results.json), `356.32s`):**
   - Across `baseR5`, `R10A`, `R15_JJ_w2b`, `R60_B_w2b`, and `R165_w25`, $\vartheta(H_7) = \vartheta(H_6)$ identically (vertex `O` carries zero Lovász weight).
   - 2-step self-substitution consistently locks onto `parts = [5,5,2,2,0,2,2]` (`O` empty) with shrinking $\vartheta$-ceiling (`3.25932 -> 3.25918 -> 3.25894 -> 3.25884`), and `R165_w25` has $\vartheta(H_7)^{1/165} = 3.25884365$, sealing all strong powers of `R165_w25` within `+4.47e-6` of `Wave25`.

4. **Track 2B ([option2_multicoset_torus_and_quotient.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option2_multicoset_torus_and_quotient.py) $\to$ [results](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36/option2_multicoset_torus_and_quotient_results.json), `16.22s`):**
   - Linear-quotient coset codes peak at `(5,2)`: `7 * 49 = 343` (`rate = 3.214096`); multi-coset cyclic torus packings reach `28` at `k=3` (`rate = 3.036589`) and `90` at `k=4` (`rate = 3.080070`).
