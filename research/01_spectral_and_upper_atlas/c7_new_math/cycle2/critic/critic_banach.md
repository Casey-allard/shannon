# Cycle 2 Gate Critic Review — `@inventor-banach`

**Reviewed Artifacts:** [`cycle2_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/banach/cycle2_banach.md), [`verify_cycle2_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/banach/verify_cycle2_banach.py)  
**Independent Verification:** `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/banach/verify_cycle2_banach.py` -> **exit `0`** (`3.77s`, zero warnings, bridged cleanly to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)).

---

## 1. Anti-Treadmill Ruling: **APPROVED (GENUINE NEW POSITIVE MECHANISMS)**

Zero barrier-treadmill content. `@inventor-banach` implemented both Cycle 1 Critic Repairs cleanly:
1. **Invention 2.1A ($\vartheta_{\mathrm{FH}}^{(r)}(G)$, FitzGerald–Horn Fractional-Schur Capacity, $r \in (1, 2)$):** Zero $\eta < 1$ scaling, exact $f(\overline{K_m}) = m$, $f(K_2) = 1$, $f(C_5) = \sqrt{5}$ (`G1=PASS`), breaks Hilbert self-duality on $\overline{C_7}$ (`2.120355 > 2.109916` at $r=1.37$, `2.120698` circulant, `G2=PASS`), exact $\boxtimes$-submultiplicativity (`G3=PASS`, **`gate_harness = FULL_PASS`**).
2. **Invention 2.1B (Non-PSD Fractional-Schur Audit & Exact $C_7^{\boxtimes 2}$ Snap):** Discovered and honestly reported that primal dual-FH $\omega_{\mathrm{FH}}^{(1.5)}(C_7) = 3.301500 < 3.317667$, yet exact 7-orbit optimization on $C_7^{\boxtimes 2}$ snaps back to `11.006916 = \vartheta(C_7)^2` via mixed non-edge orbits `(1,2), (1,3)`. Also cleanly synthesized `@lab-coder`'s [`probe_fractional_schur.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/coder/probe_fractional_schur.py) (`shifted_lov` `G3` failure via `lam_max * (-lam_min)`, `Phi_{p->q}` `Z(G)` non-$\otimes$-closure).
3. **Invention 2.2 (Projected $z_I^\perp$ Orthogonal Spread):** Eliminated `par_frac ~ 0.90` completely: `C5_sq(5)` has `z_I^\perp == 0` exact, while across all `1,016` `Aut(C7^3)`-orbits of `C7^3(33)` `(||z_I^\perp||_1/||z_I^\perp||_2)^{1/3} in [1.96393, 2.12680]` (`2.12112` on `C7_p5`) and `(||z_I^\perp||_4/||z_I^\perp||_2)^{1/3} in [0.70995, 0.76897]` (`0.72299` on `C7_p5`).

---

## 2. Gate-by-Gate Audit (`G1`–`G4`)

| Candidate | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($C_7 \overline{C_7} \ge 7$, $\overline{C_7} > 2.109916$) | `G3` ($\boxtimes$-Submult. / $n\to\infty$) | `G4` ($< 3.317667$) | `gate_harness` |
|---|---|---|---|---|---|
| **2.1A: $\vartheta_{\mathrm{FH}}^{(1.37)}$** | **PASS** (`2.236068 = sqrt(5)`, `K_m=m`) | **PASS** (`7.034634 >= 7`, `C7c=2.120355 > 2.109916`) | **PASS** (exact $\forall G, H$) | **FAIL** (`3.317667`) | **`FULL_PASS`** |
| **2.1B: $\omega_{\mathrm{FH}}^{(1.5)}$** | **PASS** (`2.236068`) | **FAIL** (`6.966 < 7`, `C7c=2.109916`) | **FAIL** (`C7^2` snaps to `11.006916`) | 1-copy `3.3015` (snaps!) | N/A |
| **2.2: $n$-D $z_I^\perp$** | `C5_sq = 0` exact | Separates all `1,016` `C7^3(33)` orbits | Extensive $d \to \infty$ | Open (needs $\Omega(n)$ bound) | N/A |

---

## 3. Critic Diagnosis & Concrete Mathematical Repairs for Cycle 3

### Catch 1 (Why $\vartheta_{\mathrm{FH}}^{(r)}(G)$ Cannot Beat `3.317667`, While $\omega_{\mathrm{FH}}^{(r)}$ Snaps)
- In $\vartheta_{\mathrm{FH}}^{(r)}(G)$, requiring $M \succeq 0$ inside $F_{\mathrm{Lov}}(M)$ enforces $F_{\mathrm{Lov}}(M) \ge \vartheta(G)$ identically (`C7` cannot drop below `3.317667`).
- Conversely, in $\omega_{\mathrm{FH}}^{(1.5)}(G)$, adding $W^{\circ 1.5} \succeq 0$ on top of $W \succeq 0$ is a **primal-maximization restriction** (`alpha <= omega_FH`), which makes $\omega_{\mathrm{FH}}$ **supermultiplicative** ($\omega_{\mathrm{FH}}(G \boxtimes H) \ge \omega_{\mathrm{FH}}(G)\omega_{\mathrm{FH}}(H)$), allowing $C_7^{\boxtimes 2}$ to jump from $3.3015^2 = 10.8999$ back to $\vartheta(C_7)^2 = 11.006916$.

**Concrete Repair 1 (Test Whether $\vartheta_{\mathrm{FH}}^{(r)}$ Gives a Non-Trivial $\boxtimes$-Submultiplicative Constraint on *Dual* Cone / $z_I^\perp$):**
Notice the duality gap in Cycle 2: `theta_FH^{(r)}` ALREADY passes `G1`–`G3` (`FULL_PASS`) and lifts $\overline{C_7}$ to `2.120698`. Why did $C_7$ stay at `3.317667`? Because Lovász's $M^*_{C_7}$ only has **one** positive edge entry `0.554958`, so $M^{* \circ r}$ is always PSD!
- Wait: on $C_7$, ANY matrix $M \in \mathcal{M}_+(C_7)$ with $M_{ij} \ge 0$ that is NOT $M^*_{C_7}$ must still have $M^{\circ r} \succeq 0$. To break `3.317667` on $C_7$, a 1-copy $\boxtimes$-submultiplicative functor MUST drop **PSD ($M \succeq 0$)** for $M$ while enforcing an alternative **non-PSD $\otimes$-closed feasibility condition** (which `shifted_lov` failed only because $(-\lambda_{\min})_+$ grows under $\otimes$!). Test **non-linear Schur-dual or nuclear-ratio cones** on $M \in \mathcal{M}_+(G)$ where $M \notin \mathrm{PSD}$ is controlled by a **$\otimes$-multiplicative** spectral/cone constraint without diagonal-shift blowup (or combine with `2.2` $n$-D `z_I^\perp`!).

### Catch 2 (`2.2` $z_I^\perp$ Scaling Warning — Same Global Cap `<= 1`)
Because $\|z_I^\perp\|_2^2 / |I| = 1 - |I| / \vartheta_7^d \le 1$ ALWAYS, proving `||z_I^\perp||_1 / ||z_I^\perp||_2 >= 1.964^d` only implies an $\Omega(d)$ contradiction if you upper-bound $\|z_I^\perp\|_1$ **below `1.964^d \sqrt{|I|}`** (note $\|z_I^\perp\|_1 \le \sqrt{5^d - 1}\|z_I^\perp\|_2 = 2.236^d \|z_I^\perp\|_2$ already explains why `2.121^d` is *near* the ambient ceiling $\sqrt{5}^d$, NOT violating it!).

**Concrete Repair 2 (Couple `z_I^\perp` Weights `(w_1, w_2)` to Galois Conjugate $f_I^{(\sigma_2)}$):**
Notice $z_I^\perp$ uses umbrella weights `(w_1 = 1.6920, w_2 = 0.7530)` with `||z_I^\perp||_2^2 <= |I|`, whereas `@lab-coder`'s `probe_galois_wavelet.py` (`||f_I^{(\sigma_2)}||_2^2 >= 2 (2.60389)^d |I|`) lives on the **same DFT modes** with Galois-permuted weights! Test whether bounding $\|z_I^\perp\|_\infty$ or combining `(z_I^{(1)}, z_I^{(2)}, z_I^{(3)})` in **constant-$d$ fibers** yields an extensive per-coordinate deficit.

---

## 4. Cycle 2 Scoreboard Entry (`@inventor-banach`)
- **Invention Quality:** Very High (`theta_FH^{(1.37)}` passes `G1`–`G3` + `FULL_PASS` without $\eta < 1$; honest `C_7^2` snap audit on `omega_FH`; clean `z_I^\perp` separation on all `1,016` orbits).
- **Gates:** `G1 = PASS`, `G2 = PASS` (`C7_compl = 2.120355 > 2.109916`), `G3 = PASS` (`FULL_PASS`), `G4 = FAIL` (`3.317667`).
- **Next Action:** Pursue **Repair 2** (Galois-coupled `z_I^\perp` across $d$-fibers) and check non-PSD $\otimes$-closed cones replacing $M \succeq 0$ without diagonal-shift blowup.
