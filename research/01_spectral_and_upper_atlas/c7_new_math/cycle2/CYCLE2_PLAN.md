# Cycle 2 Plan — `Theta(C7) New-Mathematics Invention Lab`

**Baseline Bracket (Unchanged):** `3.258839180620259 <= Theta(C7) <= 3.317667207395`  
**Cycle 1 Scoreboard:** [`cycle1/critic/cycle1_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/critic/cycle1_scoreboard.md) (`4/4` APPROVED, zero treadmill content)

---

## Cycle 1 Critic Catches Integrated into Cycle 2
1. **No $\eta_2 < 1$ Floor Mirage (`banach`):** `F_Lov(M^{\circ 2}) >= \vartheta(C_7)` holds identically for PSD $M$, and scaling by `m^{\eta_2} < m` breaks $\overline{K_m} = m$. Cycle 2 drops $\eta_2 < 1$ scaling and tests **genuinely non-PSD FitzGerald–Horn fractional-Schur ($r \in (1, 2)$)** / diagonal-preserving Banach functors obeying $f(\overline{K_m}) = m$, plus orthogonal spread projected onto $z_I^\perp$ (removing `par_frac ~ 0.90`).
2. **Eliminate Marginal Smearing (`packing`):** Replace marginal `Cube-Shift KL` / `step_D1` (`~0.0003`) with **un-averaged conditional Arimoto–Rényi $H_{1/2}(X_k \mid X_{<k})$**, and upgrade `Thm P1.3` $2^{n-1}$ dead-void slabs from `3.5^n` $2^{n-d}$-clique covers to **Lovász-weighted $M_7^{\otimes(n-d)}$ outer fibers**.
3. **Fix Global `Bool-Boot` Scaling Cap (`sift`):** Localize `Bool-Boot` onto $k$-coordinate fibers so deficits compound **multiplicatively** across $n/k$ blocks, and drive $\Omega(n)$-codimension multi-character `KM-Sift` wide Bohr sets $B(\Gamma_r)$.
4. **Cubic Galois Attack & `M_I` Direct $n$-D Coupling (`algebra` + `lab-coder`):** Attack `packing`'s exact extensive wavelet Rényi-$1/2$ identity ($\log_2|I| = n\log_2\vartheta_7 - D_{1/2}(p_I\|\mathrm{Unif}) - 2\log_2(1+\Delta_{\mathrm{neg}})$) via **cubic Galois-conjugate norms** ($f_I^{(\sigma_2)}, f_I^{(\sigma_3)}$ in $\mathbb{Q}(\cos(\pi/7))$ vs rational $5^m$ on $C_5^{\boxtimes 2m}$), plus elevate $M_I \succeq 0$ (`imag_frac = 0.019 -> 0.047`) directly to $n$-D (`2C` clipping note corrected).

---

## Cycle 2 Assignments
- **`@lab-coder` (`cycle2/coder/`):** Fast probes `probe_galois_wavelet.py` (`f_I` and exact Galois conjugates `sigma_2, sigma_3` across `C5_sq(5)`, `C7_sq(10)`, `C7_cube(33)`, `C7_p4(108)`, `C7_p5(367)`) and `probe_fractional_schur.py` (FitzGerald–Horn $r \in (1,2)$ + non-PSD diagonal-preserving `f(\overline{K_m}) = m` sweeps).
- **`@inventor-algebra` (`cycle2/algebra/`):** Cubic Galois-norm lower bound on $D_{1/2} + 2\log_2(1+\Delta_{\mathrm{neg}})$ + direct $n$-D $M_I \succeq 0$ fiber coupling.
- **`@inventor-packing` (`cycle2/packing/`):** Conditional Arimoto–Rényi $H_{1/2}(X_k \mid X_{<k})$ + Lovász-weighted outer $d$-slab void bound.
- **`@inventor-sift` (`cycle2/sift/`):** Multiplicative $k$-fiber `Bool-Boot` + multi-character $\Omega(n)$-codim `KM-Sift` wide Bohr sets `B(Gamma_r)`.
- **`@inventor-banach` (`cycle2/banach/`):** Non-PSD FitzGerald–Horn fractional-Schur (`r in (1,2)`) & diagonal-preserving Banach functors ($f(\overline{K_m}) = m$) + projected $z_I^\perp$ orthogonal spread.
- **`@gate-critic` (`cycle2/critic/`):** Enforce `CHARTER.md`, verify all 4 scripts (`1T`, `2 GiB`, `-B -u -W error`, exit `0`), score `G1`–`G4` + `gate_harness.py`, and post `cycle2_scoreboard.md`.
