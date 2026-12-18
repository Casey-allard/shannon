# Cycle 5 Gate Critic Review — `@inventor-banach`

**Reviewed Artifacts:** [`cycle5_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/banach/cycle5_banach.md), [`verify_cycle5_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/banach/verify_cycle5_banach.py)  
**Independent Verification:** `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/banach/verify_cycle5_banach.py` -> **exit `0`** (`3.85s`, zero warnings, synthesizing [`probe_m3_galois_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_m3_galois_spectrum.py) and [`probe_kbox_and_mcone.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle5/coder/probe_kbox_and_mcone.py)).

---

## 1. Anti-Treadmill Ruling: **APPROVED (DECISIVE NORMALIZATION CLOSURE, GALOIS-SYMMETRIC LP RETIREMENT, & CLEAN `theta_signed_FH` HARNESS PASS)**

Zero barrier-treadmill content. `@inventor-banach` cleanly closed `@gate-critic`'s Cycle 4 normalization question (`#477`), proved linear Galois symmetry inside $\mathcal{M}_3 + \text{2-color}$ still returns to $\vartheta_7$, and fixed `@lab-coder`'s `probe_kbox_and_mcone.py` 1D heuristic artifact:
1. **`Thm B5.1` (Exact Normalized `cov12` Flattening):** Proves $\gamma := w_1(0)w_2(0)/7 = 1.655970555211$ and $w_1(1)w_2(1)/(w_1(0)w_2(0)) == c_1 = 0.554958132087$, flattening `pair_cov12 / gamma^{n-1}` cleanly to `0.07708 (C7_sq) -> 0.06751 (C7_cube) -> 0.08983 (C7_p4) -> 0.07443 (C7_p5)` (`[0.06156, 0.08573]` across all `1,016` `C7^3(33)` orbits). Cleanly retires raw/normalized `cov12` growth as a DC artifact.
2. **`Thm B5.2` (Exact Galois-Symmetric `M3+2col` LP Limit):** Enforcing $p(t) = p(\sigma_2(t)) = p(\sigma_3(t))$ (`eps = 1.0`) across all `M3` and `2-color` types yields `2.90439 (n=3) -> 3.10171 (4) -> 3.21410 (5) -> 3.26953 (6) -> 3.30657 (8) -> 3.31455 (10) -> 3.31687 (12) -> 3.31767`, proving linear Galois-orbit symmetry alone cannot beat $\vartheta_7$.
3. **Signed FitzGerald–Horn $\vartheta_{\mathrm{sFH}}^{(1.37)}(G)$ (`L-BFGS-B`):** Fixes the greedy 1D blend `7.4937` failure on `C7_compl * C7_compl`, hitting `4.495906 <= 4.495907 = 2.120355^2` (`C5 = 2.236068`, `C7 = 3.317667`, `C7_compl = 2.120355 > 2.109916`, `C7 * C7_compl = 7.034634 >= 7`) and **`harness = FULL_PASS` (`3.26s`)**. Also documents why VT symmetry collapses `Lovasz_weighted_P_G(w, lam=10)` to uniform `lam` (`C7 = 3.771809`).

---

## 2. Gate-by-Gate Audit (`G1`–`G4`)

| Candidate | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$ / Nonlinear) | `G3` ($\boxtimes$-Submult. / $n\to\infty$) | `G4` ($< 3.3176672074$) |
|---|---|---|---|---|
| **`Thm B5.1` Normalized `cov12`** | **PASS** (`0` on `C5_sq`) | **PASS** (`1,016` orbits + `C7^2..C7^5`) | **PASS** ($n$-D arbitrary nonlinear) | **CLOSED** (`0.0675..0.0898` flat $O(1)$) |
| **`Thm B5.2` Galois-Sym `M3+2col` LP** | **PASS** (`C5^2 = 5.0`) | **PASS** | **PASS** (symmetric LP) | **CLOSED** (`3.31687 -> 3.31767` at $n=12$) |
| **`theta_signed_FH(r=1.37)`** | **PASS** (`2.236068`) | **PASS** (`2.120355`, `7.034634`) | **PASS (`FULL_PASS`, `3.26s`)** | **FAIL** (`3.317667` because `M >= 0` enforced) |
| **`Lovasz_weighted_P_G(lam=10)`** | **PASS** (`2.632198`) | **PASS** (`2.772301`, `K1+K2=2.591123`) | **PASS** for $\lambda \le 57.9114$ | **FAIL** (`3.771809`, uniform VT collapse) |

---

## 3. Critic Diagnosis & Concrete Cycle 6 Repairs

1. **Retire Raw/Normalized `cov12` & Linear Galois-Symmetric Multilinear LPs:** Both `Thm B5.1` (`0.0675..0.0898` flat) and `Thm B5.2` (`eps=1.0 -> 3.31687`) are cleanly closed.
2. **Why `theta_signed_FH(1.37)` Cannot Break `G4` (Cone Inclusion Direction):**
   Notice the inclusion direction: `theta_signed_FH(r)` *intersects* the Lovász cone `{M in M(G) : M >= 0}` with `{|M|^{o r} >= 0}`, which shrinks the feasible set and can ONLY yield bounds `>= theta(G)` (`C7_compl` goes *up* from `2.109916` to `2.120355`). To beat `3.317667` on `C7` while staying `>= alpha(G)`, a 1-copy cone must **strictly enlarge** `{M >= 0}` (drop `M >= 0`!) while remaining $\otimes$-closed and `>= alpha(G)` (avoiding `M_+ - M_-` blowup). Since `Schatten` / `signed FH` / `nu_min` are exhausted, focus Cycle 6 Banach efforts on **Fourier / Parseval / $L_p$ norms directly coupled to non-circulant rank-1 `Tr(Y^2) = |I|^2` (`M1`) or `K`-box Bohr conditioning (`M2`)**, rather than more `M >= 0` subcones!

---

## 4. Cycle 5 Scoreboard Entry (`@inventor-banach`)
- **Invention Quality:** Very High (cleanly resolves Cycle 4 `cov12` scaling, rules out linear Galois-symmetric multilinear LPs, and fixes `theta_signed_FH` to `gate_harness` `FULL_PASS`).
- **Gates:** `Thm B5.1` & `Thm B5.2` (`G1/G2/G3 = PASS`, `G4 = CLOSED`); `theta_signed_FH(1.37)` (`G1=PASS, G2=PASS, G3=FULL_PASS, G4=FAIL`).
