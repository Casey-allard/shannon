# `p3_w17` — Exact `y = 1_{0,1}^d * x` & Hole Autocorrelation (`d = 4..7`)

## Scope & Classification
- **Pod / Role:** `pod3_globald` / `p3_w17`
- **Candidate?** No (`is_candidate: false`, `gate_passed: false` — exact diagnostic measurement on the five staged record codes, not a new upper bound).
- **Run command:**
  ```bash
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
  ```
- **Runtime:** `10.57 s` total on CPU (exact integer shift-sum + numpy `fftn` + Wiener–Khinchin + GF(7) rank).
- **Constants:** $\vartheta(C_7) = 3.3176672073940958$, $2\vartheta(C_7)/7 = 0.9479049163983131$.

---

## What Is Exact (Computer-Assisted Exact Arithmetic)
All five witness files are verified valid `0/1` independent sets ($x = \mathbf{1}_I$, zero duplicates, all coordinates in $\{0,\dots,6\}$). The clique-cover vector $y = \mathbf{1}_{\{0,1\}^d} * x$ was computed by **both** exact integer shift-sum over all $2^d$ shifts in $\{0,1\}^d$ and fast numpy `fftn` circular convolution (`max |y_fft - y_exact| <= 1.55e-15`).

| Code | $d$ | $N=7^d$ | $M$ | $M^{1/d}$ | $\Phi_d$ | $\Psi_d$ | $E_{\text{edge}}$ | $y$-hist `{0, 1}` | $\|U\|/7^d$ | $1-(2\vartheta/7)^d$ | $\|U\|/7^{d-1}$ | All 1D fibers odd |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|:---:|
| `d4_108` | 4 | 2,401 | 108 | 3.223710 | 1 | 1 | 0 | `{'0': 673, '1': 1728}` | 0.280300 | 0.192655 | 1.9621 | Yes (min 1) |
| `d5_367` | 5 | 16,807 | 367 | 3.257866 | 1 | 1 | 0 | `{'0': 5063, '1': 11744}` | 0.301244 | 0.234714 | 2.1087 | Yes (min 1) |
| `d6_1109` | 6 | 117,649 | 1,109 | 3.217278 | 1 | 1 | 0 | `{'0': 46673, '1': 70976}` | 0.396714 | 0.274581 | 2.7770 | Yes (min 1) |
| `d7_3670` | 7 | 823,543 | 3,670 | 3.230264 | 1 | 1 | 0 | `{'0': 353783, '1': 469760}` | 0.429587 | 0.312372 | 3.0071 | Yes (min 1) |
| `d7_3686` | 7 | 823,543 | 3,686 | 3.232272 | 1 | 1 | 0 | `{'0': 351735, '1': 471808}` | 0.427100 | 0.312372 | 2.9897 | Yes (min 1) |

- Every 1D fiber of length 7 has an **odd** number of holes ($\ge 1$) across all $d$ axes (exact consequence of every point $a \in I$ covering 2 consecutive positions in any fiber it meets).
- Fiber hole histograms `{1, 3, 5, 7}` summed over all $d \cdot 7^{d-1}$ fibers:
  - `d4_108`: `{1: 829, 3: 432, 5: 105, 7: 6}` (0.44% empty fibers)
  - `d5_367`: `{1: 6782, 3: 3852, 5: 1310, 7: 61}` (0.51% empty fibers)
  - `d6_1109`: `{1: 41528, 3: 34291, 5: 19762, 7: 5261}` (5.22% empty fibers)
  - `d7_3670`: `{1: 411080, 3: 179518, 5: 51884, 7: 181061}` (**21.98% empty fibers**, strongly bimodal)
  - `d7_3686`: `{1: 384179, 3: 206858, 5: 85075, 7: 147431}` (**17.90% empty fibers**, strongly bimodal)
- Direct edge-overlap verification $\sum_{a\sim b} 2^{-d_H(a,b)} x(a)x(b)/\sum x = \Psi_d - \Phi_d = 0$ holds identically for all five codes.
- Heavy $b=1$ modes ($|\hat{x}/M| \ge 0.20$) have full $\mathbb{F}_7$-rank $d/d$ on all five codes (counts: `48, 78, 122, 102, 80`).

---

## Numerical / Floating-Point Spectral & Spatial Autocorrelation Measurements
All floating-point FFT quantities were verified against exact integer identities (`u_parseval_rel_err <= 1.84e-16`, `x_parseval_rel_err <= 1.18e-16`, `wk_identity_max_rel_err <= 3.60e-17`, `C_U vs C_y max err <= 6.11e-16`, `R_U_fft_max_int_err <= 2.33e-10`, `signflip_identity_rel_err <= 1.73e-16`).

### Spatial Autocorrelation $R_U(h) = |U \cap (U - h)|$ and $C_U(h) = \operatorname{Cov}(1_U(v), 1_U(v+h))/\operatorname{Var}(1_U)$

| Code | $\min_{h\neq 0} C_U$ (shift) | $\max_{h\neq 0} C_U$ (shift) | $\operatorname{std}(C_U)$ | Edge mean ($\ell_\infty=1$) | $R_U=0$ / $R_U=\|U\|$ | 1D axis $C_U(e_j)$ range |
|---|---:|---:|---:|---:|:---:|---|
| `d4_108` | `-0.2615` `[1,1,6,1]` | `+0.5623` `[0,1,5,6]` | `0.1105` | `-0.0381` | `0 / 0` | `0.2196..0.2567` |
| `d5_367` | `-0.2448` `[0,1,1,6,6]` | `+0.5859` `[2,6,0,6,0]` | `0.0925` | `-0.0409` | `0 / 0` | `0.2645..0.2795` |
| `d6_1109` | `-0.1278` `[0,1,0,5,1,6]` | `+0.4377` `[0,0,0,0,1,0]` | `0.0381` | `-0.0152` | `0 / 0` | `0.3679..0.4377` |
| `d7_3670` | `-0.1975` `[0,1,1,6,0,3,6]` | `+0.7092` `[0,0,0,0,2,6,0]` | `0.0849` | `-0.0116` | `0 / 0` | `0.4873..0.5926` |
| `d7_3686` | `-0.1615` `[0,1,0,5,1,1,1]` | `+0.5892` `[0,0,1,6,2,0,0]` | `0.0709` | `-0.0109` | `0 / 0` | `0.4802..0.5226` |

- Positive 1-step axis autocorrelation $C_U(e_j)$ grows monotonically with $d$ (`~0.24 -> ~0.27 -> ~0.37–0.44 -> ~0.48–0.59`), reflecting shared half-cubes under unit axis shifts, while the mean over all $\ell_\infty=1$ graph edges stays weakly negative (`-0.0109` to `-0.0409`).
- `d7_3670` displays sharp anisotropy on axes `(4, 5)` (`C_U(e_4)=C_U(e_5)=0.5926`, `C_U(2e_4)=C_U(2e_5)=0.5344`, vs `~0.28–0.29` on the other 5 axes); `d7_3686` shows milder anisotropy on axes `(5, 6)`; `d6_1109` peaks on axis `4` (`C_U(e_4)=0.4377`).

### Fourier Power Spectrum $|\widehat{1_U}(\chi)|^2 = w(\chi)|\widehat{x}(\chi)|^2$ ($w(\chi)=\prod_j 4\cos^2(\pi\chi_j/7)$)

| Code | $B_0(x)$ | $B_0(U)$ | $B_1(x)$ | $B_1(U)$ | $B_0+B_1$ of $U$ | $\max\|\hat{x}\|/M$ | $\max\|\hat{1}_U\|/\|U\|$ | `eff_U(90%)` / $(N-1)$ | $E_{\text{add}}(I)$ ($\times M/N$) | $E_{\text{add}}(U)$ ($\times U/N$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d4_108` | 7.250% | 36.853% | 63.723% | 61.870% | 98.722% | 0.6824 | 0.3160 | `457 / 2400` | `4.54x` | `1.0832x` |
| `d5_367` | 6.058% | 27.624% | 53.272% | 70.413% | 98.038% | 0.6810 | 0.2571 | `2228 / 16806` | `6.15x` | `1.0463x` |
| `d6_1109` | 4.435% | 37.497% | 38.662% | 59.645% | 97.142% | 0.5274 | 0.1535 | `17621 / 117648` | `2.91x` | `1.0034x` |
| `d7_3670` | 1.749% | 32.018% | 19.675% | 61.841% | 93.859% | 0.7113 | 0.1893 | `5011 / 823542` | `13.69x` | `1.0127x` |
| `d7_3686` | 2.046% | 31.900% | 24.186% | 62.669% | 94.570% | 0.6925 | 0.1862 | `29997 / 823542` | `8.35x` | `1.0091x` |

- **Low-pass amplification:** Because $w(\chi)$ shrinks by $4\cos^2(3\pi/7) \approx 0.1981$ per $\pm 3$ coordinate, clique-cover convolution amplifies $B_0$ from `1.75%–7.25%` (in $x$) to `27.6%–37.5%` (in $U$), and traps `93.86%–98.72%` of all non-DC hole-set variance inside $b(\chi) \in \{0, 1\}$.
- **Extreme spectral spikes in $U$ at $d=7$:** Top mode `[0,0,0,0,1,3,0]` of `d7_3670` carries `2.70%` of all non-DC variance (`22,235.5x` flat; `50%` of variance in just `62` modes; `IPR*(N-1) = 5,933.6`). Top mode `[0,0,0,0,0,1,3]` of `d7_3686` carries `2.59%` (`21,291.9x` flat; `50%` in `180` modes; `IPR*(N-1) = 4,144.7`).
- **$w(\chi) > 2^d$ sign-flip threshold (Bucket / `exp121`):**
  - `d4_108`: `0.0000%` of $p_x$ in $B_{\ge 1}$ crosses $w > 2^4$ (`p_U(w>2^4) = 28.03%`, entirely from $B_0$).
  - `d5_367`: `1.7494%` of $p_x$ in $B_{\ge 1}$ crosses $w > 2^5$ (`p_U(w>2^5) = 28.25%`).
  - `d6_1109`: `6.7692%` of $p_x$ in $B_{\ge 1}$ crosses $w > 2^6$ (`p_U(w>2^6) = 63.84%`).
  - `d7_3670`: `8.2940%` of $p_x$ in $B_{\ge 1}$ crosses $w > 2^7$ (`p_U(w>2^7) = 83.20%`).
  - `d7_3686`: `8.8187%` of $p_x$ in $B_{\ge 1}$ crosses $w > 2^7$ (`p_U(w>2^7) = 81.27%`).

---

## What Was Killed / Confirmed Against Obstruction Map
- **Closest buckets:** `19` (`2^d`-Cube Hole-Counting / Parity Defect), `18` (`Multi-Mode Bohr-Set Dichotomy`), `21` (`Pure g-Parseval Water-Filling`), `22` (`Macroscopic B_0 Leakage`).
- **Confirmed:** Bucket 19's asymptotic kill matches the data directly (`|U|/7^d` rises `0.2803 -> 0.4296` behind `1-(2\vartheta/7)^d \to 1`, and the 1D fiber parity bound `7^{d-1}` sits `1.96x–3.01x` below `|U|`). The `d>=5` `w(\chi)>2^d` sign-flip (`exp121`) is not merely theoretical: on real record codes it already captures `63.8%` (`d=6`) to `83.2%` (`d=7`) of the hole-set power spectrum `p_U` and `6.8%–8.8%` of `p_x` inside $B_{\ge 1}$.
- **Not claimed:** No upper bound on $\Theta(C_7)$, no bound on $\Phi_d$ over $P_d(\vartheta)$, and no exclusion of flat-spectrum independent sets.

## Files Written
- `script.py` — reproducible exact-shift + FFT autocorrelation script
- `output.json` — full structured measurements across all five codes (including per-axis shifts, orbit-type `(n1, n2, n3)` breakdowns, top-10 positive/negative spatial shifts, top-12 Fourier modes, and `b`-slice decompositions)
- `submission.json` — structured submission record
- `README.md` — this summary
