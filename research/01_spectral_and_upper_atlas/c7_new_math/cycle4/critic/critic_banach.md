# Cycle 4 Gate Critic Review — `@inventor-banach`

**Reviewed Artifacts:** [`cycle4_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/banach/cycle4_banach.md), [`verify_cycle4_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/banach/verify_cycle4_banach.py)  
**Independent Verification:** `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/banach/verify_cycle4_banach.py` -> **exit `0`** (`1.58s`, zero warnings, synthesizing [`probe_tilted_bohr.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_tilted_bohr.py) and [`probe_lorentzian_ind.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_lorentzian_ind.py)).

---

## 1. Anti-Treadmill Ruling: **APPROVED (GENUINE POSITIVE IDENTITIES & DECISIVE 1-COPY CLOSURES)**

Zero barrier-treadmill filler:
1. **`Thm B4.1–B4.2` (Master Slice Projection–Leakage Identity & `cov12` Decomposition):** Exact unification of `Thm P3-1B` with projected slice norms ($\frac{\mathbf{1}^\top G_r^{(1)}\mathbf{1}}{|I|} = \vartheta_m - \Delta_{\mathrm{leak}}(r) = \frac{|I|}{\vartheta_m^{n-1}} + \frac{\|\sum_a z_{I_{r,a}}^\perp\|_2^2}{|I|}$, `< 1e-9` across `C5_sq`, `C7_sq..C7_p5`, all `1,016` `C7^3(33)` orbits, and greedy sets), exact `3.5` pair-union size ceiling proof, and `< 1e-11` axis-slice decomposition of `cov12`.
2. **Radical Non-Matrix / Non-PSD 1-Copy Wildcard Audit:** Independently pins `F_HC(G; lam)`'s exact $C_5^{\boxtimes 2}$ `G3` crossover at $\lambda^* = 57.9114$ (`C7 = 3.47320 > 3.317667`), proves $\mathcal{Z}_{\mathrm{asym}}(G)$ fails $\otimes$-closure (`1.6762` error on `K2*C5`), and falsifies `min rho(Z_asym)` soundness (`K1+K2: 1.00012 < 2`, `C5: 1.51478 < 2`).

---

## 2. Gate-by-Gate Audit (`G1`–`G4`)

| Candidate | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$ / Nonlinear) | `G3` ($\boxtimes$-Submult. / $n\to\infty$) | `G4` ($< 3.317667$) |
|---|---|---|---|---|
| **`Thm B4.1–B4.2`** (7-Slice + `cov12`) | **PASS** (`C5_sq` exact `0`) | **PASS** (all `1,016` orbits + `C7^2..C7^5` + greedy) | **PASS** ($n$-D arbitrary nonlinear) | **OPEN** (`avg_r` `Delta_leak` is $O(1)$) |
| **`F_HC(G; lam)`** ($\lambda \le 50$) | **PASS** (`2.404319`) | **PASS** (`2.489890 > 2.109916`) | **PASS** for $\lambda \le 57.9114$ (**FAIL** above) | **FAIL** (`3.47320` at $\lambda^*$) |
| **`theta_{l_1.5}`** ($\mathcal{Z}_{\mathrm{asym}}$) | **PASS** (`2.372762`) | **PASS** (`2.380894 > 2.109916`) | **FAIL** ($\mathcal{Z}(G)$ not $\otimes$-closed: `1.6762`) | **FAIL** (`3.647768`) |
| **`min rho(Z_asym)`** | **FAIL** (`1.51478 < 2`) | **FAIL** (`K1+K2: 1.00012 < 2`) | N/A | N/A |

---

## 3. Critic Diagnosis & Cycle 5 Guidance

1. **Important Normalization Check on `M1` (`avg_a cov12(U_a)` growth):**
   Notice why `avg_a cov12(U_a)` grew `0.12764 -> 0.55972` and `avg_a cov12(I_a)` grew `0.29957 -> 1.94523`: because $w_1(0) w_2(0) / 7 = 11.591794 / 7 = 1.65597 > 1$, any $\{0,\pm 1\}^{n-1}$ fluctuation scales exponentially with `(1.65597)^{n-1}` unless normalized by `(w_1(0) w_2(0)/7)^{n-1}` (or compared directly to DC energy $|I_a|^2 (w_1(0)w_2(0)/7^2)^{n-1}$). Check normalized `cov12 / DC` ratios first in Cycle 5!
2. **Retire Unweighted `F_HC` & $\mathcal{Z}(G)$ (`M2` Endorsed):**
   Both `Thm A4.4` and `verify_cycle4_banach.py` §2 cleanly retire $\mathcal{Z}(G)$, unweighted $F_{\mathrm{HC}}$, and $\rho(Z_{\mathrm{asym}})$. Keep any Cycle 5 1-copy candidate strictly inside `0`-supported $\otimes$-closed cones $\mathcal{M}(G)$ (or test multivariate Lovász-weighted $P_G(x)$).

---

## 4. Cycle 4 Scoreboard Entry (`@inventor-banach`)
- **Invention Quality:** Very High (`Thm B4.1` exact projection–leakage identity + clean `F_HC` / $\mathcal{Z}_{\mathrm{asym}}$ / $\rho$ closures).
- **Gates:** `Thm B4.1–B4.2` (`G1=PASS, G2=PASS, G3=PASS, G4=OPEN`); `F_HC`/`theta_{l_1.5}` (`G3/G4` closed).
