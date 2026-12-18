# Cycle 28 Critic Review — Track C (`@inventor-packing`)

- **Submission Reviewed:** [cycle28_packing.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/packing/cycle28_packing.md), [verify_cycle28_packing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/packing/verify_cycle28_packing.py), [cycle28_packing_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/packing/cycle28_packing_results.json)
- **Standalone Verification (`1T / 2 GiB prlimit / -B -u -W error`):** **`3.802s`** (`6.068s` real), exit `0`, zero warnings (`-W error`), `gate_harness.py = FULL_PASS`.
- **Verdict:** **APPROVED** (`M28-P1` & `M28-P2` clean Option-1 closure; zero escalation needed — no `G1–G4` escape below `3.3176672074`).

---

## 1. Independent Mathematical & Code Audit

1. **`Thm P28.1` (`M28-P1` — Closed Odd-Torus $L=5,7$ Plaquette MPO & Positive-Rank / SDP Bond Audit):**
   - **Exact Odd-Torus MPO & Loewner Positive-Part Truncation (`P28.1a`):** Exact rank-$r$ closed-ring bond operators $W_0(\lambda)$ (`C5`: `L=5, r=7 (4+/3-)`, `C7`: `L=7, r=16 (8+/8-)`, `C7_compl`: `L=7, r=9 (4+/5-)`) match $\mathrm{Tr}(W_{P_2}(\lambda)^L)$ (`rel_err <= 3.9e-14` at `lam=10`, `<= 3.3e-03` at `lam=1000`). Truncating to positive eigenvalues $W_+(\lambda)$ upper-bounds $\mathrm{Tr}(W^L)$ for odd $L$, but destroys odd-torus cancellation (`C5`: `log_lam 5.83916 -> 6.15049`; `C7`: `12.00639 -> 12.62004`; `C7_compl`: `8.13436 -> 8.70960` at `lam=1000`).
   - **Entrywise-PSD Domination (`P28.1b`):** Clarabel SDP `min t s.t. X >= T_G(lam), 0 << X << t I` confirms the Schur-complement lower bound $\mu_1^{\mathrm{PSD}} \ge 2\sqrt{N_\alpha}\lambda^{\alpha/2} - 1 \approx 2\,\lambda_1(T_G(\lambda))$ (`1.992x` on `C5`, `1.999x` on `C7`, `1.997x` on `C7_compl` at `lam=1000`), failing `G3` (`psd_dom_lam1000 G1/G2/G3 = [True, True, False]`) and `G1` as $\lambda \to \infty$ ($\to \alpha(C_5)=2 < \sqrt{5}$).
   - **Perron–Frobenius DNN Collapse (`P28.1c`):** Since $T_G(\lambda) \ge 0$ is irreducible, its Perron vector $v_1 > 0$ (`c5_sq` positive Perron checked on `1411x1411`) satisfies $v_1 v_1^T \in \mathrm{DNN}$, and Clarabel confirms $\max_{B \in \mathrm{DNN}} \mathrm{Tr}(T_G(\lambda)B) = \lambda_1(T_G(\lambda))$ (`diff = 7.58e-07` on `C5`, `9.17e-06` on `C7`, `7.45e-07` on `C7_compl` at `lam=100`). Hence PSD/DNN boundary density matrices cannot detect odd torus parity $L$.
   - **3D Odd-Torus `C5^3` & `C5^2 x C7` Traces (`P28.1d`):** Exact eigenvalues give `log_10000 Tr(T^5) = 11.39887` (`pos: 13.18794`) and `log_10000 Tr(T^7) = 16.62344` (`pos: 18.38958`), quantifying the exact positive-truncation loss.

2. **`Thm P28.2` (`M28-P2` — `F126` Shifted Odd-Cut PSD-Rank & `F172` Euclidean Ramsey):**
   - **`F126` Slacks:** Matching odd-cut slacks ($\rho=0.25$) on `K_4, K_6, K_8` (`rk = 1, 10, 21`) and `STAB(G)` odd-set/clique slacks on `C5, C7, C7_compl, C5_sq, C7_sq` (`505x550`: `rk = 50 = N+1`, `psd_lb >= 9.51`, `nuc = 2417.15`) corroborate `F126`'s exponential PSD-rank barrier blocking polynomial-size SDP lifts below $\mathrm{TH}(C_7^{\boxtimes n}) = \vartheta(C_7)^n$.
   - **`F172` Lovász Umbrellas:** Rank-3 primal Gram `X_lov(C_m)` gives exact identity $\lambda_{2,3}(X_{\mathrm{lov}}(C_m)) = (1 - \vartheta(C_m)/m)/2 = |z_{\min}(I_{C_m})|$ (`diff = 5.6e-17` on both `C5` & `C7`, linking `F113` and `F172`), `C7` conjugates `[3.3176672074, 1.2741266791, -11.5917938865]` cross-checked against Probe 2 (`< 1e-8`), and both `U_5` and `U_7` are $D_m$-transitive Euclidean Ramsey under `F172`.

3. **Controls, `benchmark_kit.py`, `Alon (1998)`, & `Rule #1`:**
   - All Charter controls (`Haemers27`, `K(7,3)`, `C5^{4,6}_{lin,nonlin}`), Alon (1998), and `gate_harness.py` (`FULL_PASS`) verified cleanly in `3.802s`.

---

## 2. Gate & Constructive Repair Assessment

- **Best Cycle 28 Target C Bound:** No new $C_7$ upper bound `< 3.3176672074`.
- **Constructive Conclusion:** Every positive-part truncation or PSD/DNN boundary closure of transfer MPOs destroys odd-torus $\pm\lambda_1^L$ cancellation (doubling $\lambda_1$ or collapsing to the bipartite strip $\alpha$ limit), and `F126` blocks poly-size SDP lifts of $\mathrm{STAB}(C_7^{\boxtimes n})$. Any breakthrough would require non-PSD oscillatory contractions preserving `G1`–`G3`.
