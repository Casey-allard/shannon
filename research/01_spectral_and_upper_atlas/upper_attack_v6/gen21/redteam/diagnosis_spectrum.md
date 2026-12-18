# Surgical Obstruction Diagnosis — Gen 21 Phase A, Track Spectrum (`#349`)

**Standalone Audit Script:** [`audit_gen21_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/redteam/audit_gen21_spectrum_a.py) (**`17.97s`**, 1T, `RAYON_NUM_THREADS=1`, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero cross-track imports).

**Overall Verdict:** **PASS (`Thm S67`, `Thm S68`, `Thm S69` all mathematically sound and independently verified)**, with one minor notation/precision polish (`S21-1`) for Phase D.

---

## 1. Theorem-by-Theorem Audit Summary

1. **`Thm S67(a)–(c)` (Quantum Mixed-State POVM Collapse, All-Order Single-Party `NPA_k(G) == \vartheta(G)`, & Non-Commutative Auxiliary Traps) — PASS:**
   - **(a)** Independently verified the mixed-state purification inequality on $C_7$ with random rank-3 mixed states $\rho$ and random orthogonal contractions $0 \preceq A_i \preceq I$ (`orth_err = 5.2e-16`, `min_gap = +3.740e-3 >= 0`); the proof via $A_i^{1/2} \succeq A_i$ and $P_i = A_i^{1/2} \rho^{1/2}$ is exact and airtight.
   - **(b)** Independently verified the rank-1 umbrella-projection realization $P_i = |v_i\rangle\langle v_i|$ of `NPA_k(G)` on both $C_5$ and $C_7$ (`< 1e-13`), confirming single-party `NPA_k(G) == \vartheta(G)` for all $k \ge 1$.
   - **(c)** Independently verified the ordered-pair auxiliary graph bound $\vartheta(\widetilde{A}_2(G))^{1/2} = [1, 2, 3, 2]$ on $K_2, C_5, C_7, C_7^c$ — cleanly confirming **Gate `G1` failure** (`2.0 < \sqrt{5}`).

2. **`Thm S68(a)–(c)` (Exact Boolean Möbius Phase Transition of $G_I(0)^2 - (1 - x_0)$ & Localization Catch-22) — PASS (minor polish `S21-1`):**
   - Independently enumerated all independent subsets of $P_3^d \setminus \{0\}$ (`4, 34, 2088` for $d=1,2,3$) and computed exact integer Möbius expansions:
     - $d = 1$: `0` nonzero terms (`G_I(0)^2 == 1 - x_0` identically);
     - $d = 2$: **`33/34` subsets are cyclotomic units ($G_S(0) = \pm 1$) and ONLY the 4-corner set has $G_S(0) = +7$**, yielding $G_I(0)^2 - (1 - x_0) \equiv +48\,x_{(-1,-1)}x_{(-1,1)}x_{(1,-1)}x_{(1,1)}$ (`E_prodLov = +0.272017`) — a 1-line algebraic proof of Oracle `#346` (`W21-P2`)'s exact `0.000000` extra gain from $G_I^2 \ge 1 - \mathbf{1}_I$ on $B_2$;
     - $d = 3$: sharp phase transition to `+1,311 / -612` (`min = -582`, `E_prodLov = +25.663499`); `p_Lov` has `441` negative subsets (`314` with $G^2 > 1$), while all monotone filters `1/(1 + \lambda N_2)^2` remain strictly positive (`\lambda \in [0, 100]`).
   - **Minor Precision Polish (`S21-1`, Phase D):** In `Thm S68(c)`, explicitly state that $p_{\mathrm{Lov}}(S)$ is the Möbius inversion of the *pairwise-product Lovász extension* $y_S^{\mathrm{prod}} = r_7^{|S|d}\prod_{\binom{S}{2}}(1 - a_d)$ (since the Lovász primal only pins 1- and 2-point marginals uniquely, while higher-order completions $y_S$ for $|S| \ge 3$ are non-unique). Any Phase B/D band-pass filter targeting the `314` negative-$p_{\mathrm{Lov}}$ subsets must therefore be verified against ALL feasible Lovász/Schrijver higher-order moment completions (not just $y_S^{\mathrm{prod}}$), and strictly gated on `G1` ($C_5^2 = 5$), `G2` ($C_7 \boxtimes C_7^c = 7$), and `G3` ($\boxtimes$-submultiplicativity).

3. **`Thm S69(a)–(c)` (Signed `Las_2` vs `Las_2^+`, Dual-Block Anatomy, & Parity Hyperplanes) — PASS:**
   - **Box-bound non-binding audit:** Independently solved signed `Las_2(C_7^2)` with widened box `yv in [-2, 2]` and verified `max|yv| < 0.25 << 2.0` (`min(yv) < -1e-5`), proving by SDP convexity that `yv in [-1, 1]` in `verify_gen21_spectrum.py` was strictly inactive at the global optimum: `Las_2(C_7^2) = 10.012772 > Las_2^+(C_7^2) = 10.008713`.
   - **Zero-chi-orbit-trust audit:** Independently solved `Las_2^+(C_7^3[\mathbf{1}^\perp])` across **ALL 25 conjugate pairs** of $\mathbb{Z}_7^2$ without assuming chi-orbit symmetry: **`13.999990 == 14 = \alpha`** (`-7.75%` below $\vartheta' = \vartheta = 15.175877$).
   - Independently confirmed `G21-S1(1)` `Las_3(C_7^2)` exact Cayley row count `1 + K_2(20) + K_3(212) = 233`.

---

## 2. Phase B/D Watchpoints
- **Band-Pass `G21-S2` Gate Discipline:** When testing non-monotone band-pass weights on $P_3^3$, check feasibility against actual `Las_2^+` / joint moment cones (not only $y_S^{\mathrm{prod}}$) and enforce `G1`, `G2`, `G3`.
- **Cross-Pollination Check:** Verify whether `Las_3(C_7^2)` breaks Wild2's `KS_2(C_7^2) = 10.5` & closes `10.008590 -> 10.0`, and whether `Las_2^+(C_7^4[\mathbf{1}^\perp])` beats Fourier's `theta'(C_7^4[\mathbf{1}^\perp]) = 55.1049`.
