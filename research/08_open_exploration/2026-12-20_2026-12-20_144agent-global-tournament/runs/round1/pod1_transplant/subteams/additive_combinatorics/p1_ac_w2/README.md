# `p1_ac_w2` — Behrend Spherical-Shell, Quadratic-Bohr, and Gowers $U^3 / U^4$ Analysis

**Pod:** `pod1_transplant` / **Subteam:** `additive_combinatorics`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** **12** (Low-Order $U^2$ Additive Energy) and **18** (Multi-Mode Linear Bohr-Set Dichotomy).  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (runtime `125.16s`, writes [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/additive_combinatorics/p1_ac_w2/output.json)).

## Summary of Verdict
We extended Bucket 12 from $U^2$ to Gowers $U^3/U^4$ (plus inverse-$U^3$ derivative peaks and exact 3-AP/4-AP counts) and Bucket 18 from linear Bohr sets to quadratic-Bohr phases $x^T Q x + \ell^T x \pmod p$ and centered integer/modular Behrend spherical shells across:
- $C_5$ controls: `C5_2_lin` ($M=5$), `C5_4_lin` ($M=25$), and **nonlinear keyed-flat** `C5_4_nl_keyed_flat` ($M=25$, quadratic shift $(u,2u,v+u^2,2v)$);
- $C_7$ controls: `C7_1_opt3`, `C7_2_opt10`, `C7_3_opt33`;
- Staged $C_7^{\boxtimes d}$ record codes: `d=4 (108)`, `d=5 (367)`, `d=6 (1109)`, `d=7 (3670, 3686)`;
- Matched-size uniform random baselines `RAND_7_d_M` ($d=4,5,6,7$).

**Honest distinction (empirical vs. certified):** Neither Behrend spherical shells, quadratic-Bohr restriction, nor Gowers $U^3/U^4$ yields a **certified all-$7^d$-coordinate bound** strictly beating $(3/7)^d$ at $d=5,6,7$ against arbitrary independent sets (or flat-spectrum pseudo-moments). Therefore `is_candidate = false` and no `manifest.json` / `gate_result.json` is submitted.

## 1. What Is Proved / Verified Exact (Numerical & Exact Finite Verification)
- **All 11 graph witnesses** pass exact zero-conflict independence verification in $C_p^{\boxtimes d}$ (see `is_independent_set: true` in [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/additive_combinatorics/p1_ac_w2/output.json)).
- **Exact $U^2, U^3, U^4$ on controls and `d=1..4` (and exact $U^3$ on `d=5`):**
  - `C5_2_lin`, `C5_4_lin`: $G_2/M^3 = G_3/M^4 = G_4/M^5 = 1.000000$ (exact).
  - `C5_4_nl_keyed_flat` ($M=25 = \sqrt{5}^4$): $G_2/M^3 = 0.360000$, $G_3/M^4 = 0.104000$, $G_4/M^5 = 0.027200$ (exact) — proving optimal $C_5^{\boxtimes 4}$ codes can already exhibit sharp $U^2 \to U^3 \to U^4$ decay when nonlinearly keyed!
  - `C7_4_rec108`: $G_2/M^3 = 0.204050$, $G_3/M^4 = 0.014826$, $G_4/M^5 = 5.892\times 10^{-4}$ (all exact).
  - `C7_5_rec367`: $G_2/M^3 = 0.134281$, $G_3/M^4 = 4.789\times 10^{-3}$ (both exact); $G_4/M^5 \approx 7.885\times 10^{-5}$ (`stratified_exact_top15_plus_IS40`, relSE `3.03%`).
- **Exact factored Gauss-sum spectrum** of modular isotropic Behrend spheres $S_t = \{x \in \mathbb{F}_7^d : \sum x_j^2 \equiv t \pmod 7\}$ for $d=1..7$: Gauss-sum cancellation decays strictly as $7^{-d/2}$ (`0.377964 -> 0.001102`), size deviation from $1/7$ shrinks to `0.000416` at $d=7$, and $|S_t|^2 / (E_K(S_t)\vartheta(C_7)^d)$ climbs toward `1.0000` (`0.9689` for $t=0$, `0.9691` for $t=1$ at $d=7$).
- **Exact Behrend-shell Lovász $\vartheta$ SDPs** (CLARABEL): modular $S_t$ gives `max/vartheta = 0.602833` ($d=1$, sum `1.8085`), `0.545112` ($d=2$, sum `2.7256`); integer centered $S_R$ gives `0.602833` ($d=1$), `0.363408` ($d=2$).
- **Exact 4-APs with step $s \in \{-2,0,2\}^d \setminus \{0\}$** equal `0` identically across all $C_7^{\boxtimes d}$ codes (since $3s \in \{-1,0,1\}^d$ is an edge), versus `2` on both `RAND_7_4_108` and `RAND_7_7_3686`.

## 2. Numerical Results Table (`d=4..7` Records vs. Matched Random)

| Witness | $G_2/M^3$ (`vs R`) | $G_3/M^4$ (method, relSE) | $G_4/M^5$ (method, relSE) | 4-AP/R | `lin` | `quad` (kind) | `q3sh` | `beh_pkR` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_4_nl_keyed_flat` | `0.36000` (`3.20x`) | `1.040e-1` (exact) | `2.720e-2` (exact) | `127.6x` | `1.0000` | `1.0000` (`diag1_e0_1`) | `1.000` | `1.042` |
| `C7_4_rec108` | `0.20405` (`3.30x`) | `1.483e-2` (exact) | `5.892e-4` (exact) | `3.67x` | `0.6824` | `0.5981` (`diag1_e1_1`) | `0.787` | `1.132` |
| `C7_5_rec367` | `0.13428` (`4.97x`) | `4.789e-3` (exact) | `7.885e-5` (IS, `3.0%`) | `6.01x` | `0.6810` | `0.5753` (`diag1_e1_2`) | `0.771` | `1.946` |
| `C7_6_rec1109` | `0.02739` (`2.45x`) | `1.124e-4` (IS, `2.8%`) | `3.352e-7` (IS, `10.5%`) | `5.56x` | `0.5274` | `0.6971` (`diag1_e4_1`) | `0.875` | `1.421` |
| `C7_7_rec3670` | `0.06100` (`12.21x`) | `6.053e-4` (IS, `1.6%`) | `1.850e-6` (IS, `5.2%`) | `26.83x` | `0.7113` | `0.7891` (`cross_4_5_1`) | `0.999` | `1.025` |
| `C7_7_rec3686` | `0.03737` (`7.45x`) | `2.849e-4` (IS, `1.9%`) | `7.458e-7` (IS, `2.7%`) | `17.88x` | `0.6925` | `0.7704` (`cross_5_6_1`) | `0.984` | `1.068` |
| `RAND_7_4_108` | `0.06170` (`1.00x`) | `1.464e-3` (exact) | `2.563e-5` (exact) | `0.90x` | `0.2422` | `0.5137` (`diag1_e1_3`) | `0.815` | `0.926` |
| `RAND_7_5_367` | `0.02714` (`1.00x`) | `1.999e-4` (exact) | `1.100e-6` (IS, `6.7%`) | `1.27x` | `0.1603` | `0.4537` (`diag1_e4_2`) | `0.752` | `1.145` |
| `RAND_7_6_1109` | `0.01120` (`1.00x`) | `2.788e-5` (exact) | `5.313e-8` (IS, `6.1%`) | `0.96x` | `0.0980` | `0.4177` (`diag1_e0_1`) | `0.753` | `1.137` |
| `RAND_7_7_3686` | `0.00501` (`1.00x`) | `3.858e-6` (IS, `2.4%`) | `1.852e-9` (IS, `4.8%`) | `1.02x` | `0.0640` | `0.3983` (`diag1_e6_2`) | `0.727` | `1.026` |

## 3. What Was Killed vs. Genuine Structural Finding
- **Killed — Behrend spherical-shell bounds:** Centered integer shell variance/peak on `d=4..7` records is indistinguishable from random (`var_ratio` `0.946–1.015`, `shifted_peak_ratio` `1.025–1.068` at $d=7$ vs `RAND 1.026`). By pigeonhole over $9d+1$ shells, $\max_R \alpha(C_7^{\boxtimes d}[S_R]) \ge \alpha(C_7^{\boxtimes d})/(9d+1)$. Isotropic modular $\mathbb{F}_7$ sphere bias `iso1` collapses with random (`0.0753–0.0844` vs `0.0602` at $d=7$), and its exact Lovász-kernel ratio converges to `1.000`.
- **Killed — Naive $U^3 / U^4$ decay bounds:** On `d=4..7` (`3686`), log-fit decay bases of subgroup-normalized ratios are `0.513` ($U^2/M^3$), `0.210` ($U^3/M^4$), and `0.078` ($U^4/M^5$) — the last two decay strictly **faster** than $(3/7)^d = 0.4286^d$. Higher-order excess over `RAND_7_d_M` amplifies strongly (`U2->U3->U4`: `7.45x -> 73.8x -> 403x` on `3686`, `12.21x -> 157x -> 998x` on `3670`), but is non-monotone across constructions (`C7_6_rec1109`: `2.45x -> 4.03x -> 6.31x`) and does not yield a provable all-independent-set upper bound.
- **Genuine empirical finding — Quadratic-Bohr trap & real signal:**
  - *Baseline trap:* Any 1D diagonal quadratic phase $a x_j^2$ has uniform Gauss-sum bias $1/\sqrt{7} \approx 0.3780$ (`RAND_7_7_3686` hits `0.3983`, `q1sh=0.300`, `q3sh=0.727`). Bilinear cross-terms $2 x_j x_k$ have uniform bias only $1/7 \approx 0.1429$ (`RAND_7_7_3686`: `0.1859`).
  - *Real signal:* On `d=6 (1109)`, `x_4` has strongly non-uniform marginal `[43, 167, 195, 96, 267, 21, 320]` while all other coordinates are near-uniform (`153..165`), and `x_4^2 + 4x_4 mod 7` reaches `0.6971` (`+0.2794` over random, `85.6%` in 2 shells). On `d=7 (3670)` and `(3686)`, forensic 2D marginals show both are **product-lifted $I_{10}(C_7^{\boxtimes 2}) \times I_{367}(C_7^{\boxtimes 5})$** codes (with 2 and 16 perturbed vertices): `2x_4 x_5 + 6x_4 + 3x_5 mod 7` hits `0.7891` (`4.24x` random cross-term, `3668/3670 = 99.95%` in 3 shells `{0,5,6}` vs linear `3c=0.900`), and `2x_5 x_6 + 6x_5 + 2x_6 mod 7` hits `0.7704` (`4.14x` random cross-term, `3626/3686 = 98.37%` in `{1,2,3}`).
