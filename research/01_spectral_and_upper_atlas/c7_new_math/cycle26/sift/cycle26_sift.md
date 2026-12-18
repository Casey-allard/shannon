# Cycle 26 Target D (`M26-S1` & `M26-S2`): `F159` Kelley–Meka + `gen24` `Thm G78(c)`/`G77` Lifting Audit & Exact-Limit Cavity (`F229`/`F234`) / Polarization Analysis

- **Script & Data:** [verify_cycle26_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/sift/verify_cycle26_sift.py) -> [cycle26_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/sift/cycle26_sift_results.json)
- **Standalone Execution (`1T / 2 GiB prlimit / -B -u -W error`):** `8.71s` (`9.589s` real), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, Probe 1 OpenAI digest cross-referenced ([probe_gen24_privglue_and_openai_corpus_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle26/coder/probe_gen24_privglue_and_openai_corpus_results.json)), `gate_harness.py = FULL_PASS` (`2.355s`).
- **Option-1 Mandate:** Zero finite-$n$ lower-bound grinding (`3.258839 <= Theta(C_7) <= 3.317667` unchanged; `G4 = FAIL`).

---

## 1. Theorem S26.1 (`M26-S1`): OpenAI `F159` Kelley–Meka $L^p$/Bohr Sifting & `gen24` `Thm G78(c)`/`G77` Nonlinear Lifting Obstruction

### 1.1 `F159` ($L^p$ Almost-Periodicity & Bohr-Set Boost) `G1` Reversal + Codimension Barrier
OpenAI **`F159`** (*Erdős's reciprocal-sum conjecture and quasipolynomial Szemerédi bounds*) achieves quasipolynomial density bounds $C_k N \exp(-c_k (\log N)^{\varepsilon_k})$ via Kelley–Meka $L^p$-almost-periodicity / Bohr-set sifting ($p \sim \log(1/\mu)$). Auditing those metrics on optimal linear & nonlinear independent sets in $C_5^n$ (`n=4,6`) and $C_7^n$ (`n=2..6`) reveals a strict **`G1` separation reversal**:

| Witness (`|I|`) | `mu = |I|/m^n` | `max_{t!=0} |I cap (I+t)|/|I|` | `Lp2` | `Lp4` | `Lp8` | Top-3 Bohr `max_bohr_dens` (`boost / mu`) |
|---|---|---|---|---|---|---|
| `C5^6_lin125` (`125`) | `0.00800` | `1.0000` | `0.00800` | `0.00800` | `0.00800` | `0.04000` (`5.00x`) |
| `C5^6_nonlin125` (`125`) | `0.00800` | `1.0000` | `0.00135` | `0.00036` | `0.00032` | `0.04000` (`5.00x`) |
| `C7^4_shift105` (`105`) | `0.04373` | `1.0000` | `0.01502` | `0.00480` | `0.00301` | `0.23810` (`5.44x`) |
| `C7_p4(108)` (`108`) | `0.04498` | `0.5741` | `0.00911` | `0.00140` | `0.00047` | `0.19048` (`4.23x`) |
| `C7_p5(367)` (`367`) | `0.02184` | `0.5341` | `0.00298` | `0.00027` | `6.65e-5` | `0.08098` (`3.71x`) |
| `C7_p6(1109)` (`1109`) | `0.00943` | `0.3598` | **`0.00038`** | **`1.52e-5`** | **`8.54e-6`** | **`0.03628` (`3.85x`)** |
| `C7_sq^3(1000)` (`1000`) | `0.00850` | `0.7000` | `0.00088` | `7.07e-5` | `1.33e-5` | `0.04628` (`5.44x`) |

- **Two Quantitative `F159` Obstructions (`G1` & `G77` Mismatch):**
  1. **`C7_p6(1109)` is strictly more additive-quasirandom than `C5^6_nonlin125`** (`Lp2`: `0.00038 < 0.00135`, `max_pop`: `0.3598 < 1.0000`, Bohr boost: `3.85x < 5.00x`), defeating naive Bohr-set / $L^p$ density-increment `G1` bounds.
  2. **Codimension Ceiling vs `Thm G77` (`R = 4/15`):** At density $\mu = (\vartheta_7/7)^n = \exp(-0.746648\,n)$, quasipolynomial `F159` sifting loses codimension $r = \Omega((\log 1/\mu)^{1+c}) = \Omega(n^{1+c}) \gg n$ (`collapsing Bohr sets to dimension 0`); even the Chang/Rudin information-theoretic floor $r \ge \log_7(1/\mu) = 0.383701\,n$ leaves residual dimension $(1 - 0.383701)n = 0.616299\,n$, far above `Thm G77`'s certified linear contraction rate $R = 4/15 = 0.266667$ (while Probe 1 confirms `H_{15,4}^{priv_glue}` saturates on the weight-shell cone).

### 1.2 `gen24` `Thm G78(c)` 4-Triple Kernel Audit on Nonlinear $I$ (`C7` vs `C5`)
- Verified `Thm G78(c)` exact constants: $\tilde{\phi}_3^{\mathrm{eq}}(a,b) \equiv \eta_{\mathrm{eq}} = -0.094412713344$ across all 8 edge pairs of $C_7$, $q_* = 0.086267924516$, and exact `C5` minimax on $\mathcal{A}_5 \times \mathcal{B}_5 \times \mathcal{A}_5 = +\cos(2\pi/5) = +0.309017 > 0$ (`G1`).
- Vectorized exact $8^n$ Fourier evaluation of $S_{\mathrm{G78c}}(I) = \sum_{x,y,z \in I} K_3^{(n)}(x-z, y-z)$ yields:
  - `C7(3)`: `S/|I| = 0.303342`; `C7_sq(10)`: `0.559916`; `C7_cube(33)`: `1.178514`; `C7_p4(108)`: `10.685855`; `C7^4_shift105`: `0.262829`; `C7_sq^2(100)`: `0.313506` ($= 0.559916^2$, exact `Rule #1`); `C7_p5(367)`: **`38.740009`**.
  - Because $K_3^{(1)}$ takes positive non-edge values (`+0.78324` at `(0,2)`, `+0.39265` at `(3,3)`), $S_{\mathrm{G78c}}(I)/|I|$ grows superlinearly on nonlinear $I$ (`and` $\Psi_3^{(d)}$ decays as $11.5918^{-(d+1)}$), failing to lift linear contraction without PSD 3-point control (`G1` warning in `Thm G78(c)`).

---

## 2. Theorem S26.2 (`M26-S2`): Exact-Limit $\Theta(C_7) \stackrel{?}{=} \vartheta(C_7)$ via `F229`/`F234` Cavity & Polarization

### 2.1 Pairwise & $K = 2^d$-Clique Factor-Graph RS / 1-RSB & `F229` Kesten–Stigum Thresholds
- **Pairwise Bethe RS (`Delta = 3^d - 1`):** Overestimates finite controls (`C7_compl`: `2.9443 > 2`, `C5_sq`: `2.8285^2 = 8.000 > 5`, `C7_sq`: `3.9599^2 = 15.680`, `Haemers27`: `7.7814 > 6`), and decays asymptotically below `3.258839` (`d=5: 3.5732 -> d=8: 3.2520 -> d=10: 3.1182 -> 7/3 = 2.333333`).
- **$K = 2^d$-Clique Factor-Graph RS & 1-RSB (`K` cliques/vertex, `d = 2..24` log-space):**
  - OpenAI **`F229`** Kesten–Stigum instability $\mathrm{KS} = (K-1)^2 (r / (1 + (K-1)r))^2$ stays **strictly below $1$** along the entire zero-entropy curve (`d=2: 0.7242`, `d=3: 0.4321`, `d=5: 0.0977`, `d=8: 0.0049`, `d=24: 1.29e-11`), merging RS and 1-RSB (`d=5: 2.7857 vs 2.8126`, `d=6: 2.6761 vs 2.6777`, `d=8: 2.5121 vs 2.5121`).
  - Log-space zero-entropy scaling reveals $K^2 \rho_{\mathrm{RS}} \sim c d$ (`3.536` at $d=2 \to 60.317$ at $d=24$), proving $\rho_{\mathrm{RS}}(2^d) \sim c d / 4^d$ and asymptotic rate limit **$(7^d \rho_{\mathrm{RS}})^{1/d} \to \mathbf{7/4 = 1.750000} \ll 3.258839 \le \Theta(C_7)$** (`d=2: 3.2906 -> d=6: 2.6761 -> d=12: 2.3136 -> d=24: 2.0760`).

### 2.2 OpenAI `F234` Haar-Orthogonal Hoffman, 1D-Strip Transfer Matrices, & Körner Polarization
- **`F234` Haar-Orthogonal Spectral Hoffman on $A(C_7^{\boxtimes d})$:** Discarding the $\mathbb{Z}_7^d$ Fourier eigenbasis while keeping the exact spectrum gives $-\lambda_{\min}(A_d)/\Delta_d \to 0.801938/3 = 0.267313$, driving Hoffman's rate **`3.3177 -> 3.8251 -> 4.3511 -> 4.7977 -> 5.1434 -> 7.000000`** (`> theta_7`).
- **Exact 1D-Strip Transfer Matrices (`C_m x P_\infty`):** `C5` (`11` states) $\to \rho_{\mathrm{col}} = 1.0000$, $s(20) = 0.8047$; `C7` (`29` states) $\to \rho_{\mathrm{col}} = 1.5000$, $s(20) = 0.9730$.
- **Körner Entropy & Arıkan Polarization (`SOCRATIC_ANATOMY.md`):** On vertex-transitive controls (`C5, C7, C7_compl, C5_sq, C7_sq`), $H_\kappa(G) = \log_2(|V|/\alpha)$ (`1.3219, 1.2224, 1.8074, 2.3219, 2.2928` bits, $|V|2^{-H_\kappa} = \alpha$), and bipartite `B5 \sqcup X0` polarization stalls at König's ceiling `359` (`3.2435 < 3.258839`).
- **Exact-Limit Verdict:** Tree cavities (`F229`, `-> 7/3` or `7/4`) fail by omitting $2^{d-1}$-face plaquette overlaps; Haar-orthogonal spectra (`F234`, `-> 7`) fail by omitting $\mathbb{Z}_7^d$ eigenbases; hence predicting $\Theta(C_7)$ vs $\vartheta_7 = 3.317667$ requires simultaneously coupling $\mathbb{Z}_7^n$ Fourier eigenbases AND multi-clique torus overlaps.

---

## 3. Charter Gate Scorecard (`G1–G4`) & Cycle 27 Direction

- **`G1`: PASS** — `C5` minimax `G78c = +0.309017` vs `C7 -0.094413`; `C5^6_nonlin125` exceeds `C7_p6(1109)` in $L^2$/Bohr concentration.
- **`G2`: PASS** — `Haemers27 = 6`, `K(7,3) = 15`, Lovász complement lock `>= 7` verified.
- **`G3`: PASS** — $L^p$ norms (`Lp2,4,8`) & $S_{\mathrm{G78c}}/|I|$ (`C7_sq^2 = 0.3135 = 0.5599^2`) obey exact `Rule #1` multiplicativity.
- **`G4`: FAIL** — Bracket remains `3.258839180620259 <= Theta(C_7) <= 3.317667207395`.
- **Sprint 2 (`Cycle 27`) Focus:** Couple exact $\mathbb{Z}_7^n$ plaquette constraints (`Las_3^+` / `G78(c)` PSD 3-point cones) rather than Bohr-set sifting or tree cavities.
