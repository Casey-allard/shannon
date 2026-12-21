# p4_w21 — Random-MIS & G0 Null Baselines on $C_7^{\boxtimes d}$ ($d=3,4,5$)

**Status:** `numerical` (diagnostic calibration baseline; `is_candidate: false`, `gate_passed: false`).  
**Closest obstruction-map buckets:** Buckets 12 (`E_add`, `U^3`, random-set `G0`), 18 (`max|xhat|`, `b=1` share), and 22 (`B_0` leakage and zero-phase `(5/7)^d` control). This artifact does **not** propose a $\Theta(C_7)$ upper-bound candidate.

## Reproducibility

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Deterministic NumPy seed `20261220`; total runtime `22.52s` on CPU with zero warnings. Writes `output.json` (contains full `mean`, `std` with `ddof=0`, `min`, `median`, `max` for all 23 metrics across all four regimes and staged read-only record references).

## Regimes & Built-in Verification

- **`rmis`:** Uniform-permutation greedy maximal independent set (`60` trials for $d=3,4$; `15` for $d=5$).
- **`ls_mis`:** `rmis` followed by exhaustive `1 -> 2` swap local search to a `1 -> 2` local maximum (`60, 60, 15` trials).
- **`g0_matched_ls`:** Uniform random subset (`G0` positive-conflict ghost) of size $\mathrm{round}(\overline{|I|}_{\mathrm{ls\_mis}})$ (`29, 89, 271`).
- **`g0_matched_record`:** Uniform random subset (`G0` positive-conflict ghost) of staged record size (`33, 108, 367`).
- **Read-only references:** `witness_REPAIRED_d4_108_from107_108v.json` ($d=4, M=108$) and `witness_W55555_M367v.json` ($d=5, M=367$).

Built-in exact checks (all `PASS`):
1. $C_7^1$ witness $\{0,2,4\}$: $E_{\text{add}}/M^3 = 19/27 = 0.7037037037037037$, $U^3/M^4 = 33/81 = 0.4074074074074074$.
2. Exact integer `compute_u3_exact` vs. brute-force FFT $U^3$ (`probe_additive.py` formula) on a random $d=3$ MIS: `abs_diff = 0.0`.
3. Every `rmis` and `ls_mis` trial verified strictly maximal, `0` conflicts, and satisfies the exact Lovász $B_0$ identity $\frac{1}{NM}\sum_{\chi \in B_0}\lambda(\chi)|\hat f(\chi)|^2 = 1 - |I|/\vartheta(C_7)^d$ to `< 1e-9`.

## Metric Definitions

Let $N=7^d$, $M=|I|$, $\hat f = \operatorname{fftn}(\mathbf{1}_I)$, $\hat x = \hat f/M$, $b(\chi) = \#\{j:\chi_j\in\{3,4\}\}$, $B_0 = \{\chi\neq 0 : b(\chi)=0\}$, and $B_{\ge 1} = \{b(\chi)\ge 1\}$:
- **`max_xhat`:** $\max_{\chi\neq 0}|\hat f(\chi)|/M$ (matches Map §6 E2).
- **`E_add` / `E_add_ratio`:** $\sum_{a+b=c+e\in I} 1$ (exact integer) and $E_{\text{add}}/M^3$.
- **`U3_raw` / `U3_ratio`:** $\sum_{h\in\mathbb{Z}_7^d} E_+(I\cap(I-h))$ (exact integer) and $U^3_{\text{raw}}/M^4$.
- **`b1_share_nz`:** $\sum_{b=1}|\hat f(\chi)|^2 / \sum_{\chi\neq 0}|\hat f(\chi)|^2$.
- **`b0_share_nz`:** direct $B_0$ Parseval share $\sum_{B_0}|\hat f(\chi)|^2 / \sum_{\chi\neq 0}|\hat f(\chi)|^2$.
- **`b0_leak_h2`:** Bucket 22 (`exp123`) self-convolution leakage $\|P_{B_0}(h_{B_{\ge 1}}^2)\|_2^2 / \|h_{B_{\ge 1}}^2\|_{\neq 0, 2}^2$; **`b0_leak_abs2`** replaces $\hat f$ by $|\hat f|$ (zero-phase control $\approx (5/7)^d$); **`b0_phase_suppression`** $= \text{abs2}/\text{h2}$.

## Summary Table (`mean ± std [max]`)

### $d = 3$ ($N = 343$, 60 trials, $\vartheta^3 = 36.5173$, $(5/7)^3 = 0.364431$)

| Regime | $\|I\|$ | `conflicts` | `max\|xhat\|` | $E_{\text{add}}/\|I\|^3$ | $U^3/\|I\|^4$ | `b=1` share | `b0_share_nz` | `b0_leak_h2` | `supp` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `rmis` | `27.07 ± 0.89 [29]` | `0` | `0.4973 ± 0.0531 [0.6402]` | `0.1569 ± 0.0080 [0.1869]` | `0.01361 ± 0.00101 [0.01759]` | `0.6402 ± 0.0322 [0.7229]` | `0.1499 ± 0.0220 [0.2074]` | `0.1709 ± 0.0219 [0.2183]` | `2.29x` |
| `ls_mis` | `28.92 ± 0.86 [31]` | `0` | `0.5070 ± 0.0650 [0.6631]` | `0.1628 ± 0.0099 [0.1881]` | `0.01380 ± 0.00118 [0.01668]` | `0.6729 ± 0.0342 [0.7432]` | `0.1221 ± 0.0183 [0.1936]` | `0.1455 ± 0.0174 [0.1922]` | `2.68x` |
| `g0@29` | `29` | `30.57 ± 4.89 [43]` | `0.4203 ± 0.0431 [0.5623]` | `0.1415 ± 0.0038 [0.1508]` | `0.01124 ± 0.00044 [0.01226]` | `0.4342 ± 0.0426 [0.5220]` | `0.3609 ± 0.0309 [0.4547]` | `0.4117 ± 0.0501 [0.5145]` | `1.01x` |
| `g0@33` | `33` | `40.77 ± 5.81 [58]` | `0.3975 ± 0.0448 [0.5431]` | `0.1446 ± 0.0038 [0.1554]` | `0.01060 ± 0.00039 [0.01164]` | `0.4326 ± 0.0368 [0.4970]` | `0.3698 ± 0.0406 [0.5461]` | `0.4020 ± 0.0483 [0.5355]` | `1.04x` |

### $d = 4$ ($N = 2401$, 60 trials, $\vartheta^4 = 121.1522$, $(5/7)^4 = 0.260308$)

| Regime | $\|I\|$ | `conflicts` | `max\|xhat\|` | $E_{\text{add}}/\|I\|^3$ | $U^3/\|I\|^4$ | `b=1` share | `b0_share_nz` | `b0_leak_h2` | `supp` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `rmis` | `80.95 ± 2.02 [86]` | `0` | `0.3425 ± 0.0288 [0.4213]` | `0.05993 ± 0.00098 [0.06232]` | `0.001772 ± 0.000040 [0.001886]` | `0.5372 ± 0.0123 [0.5608]` | `0.1334 ± 0.0085 [0.1613]` | `0.1359 ± 0.0093 [0.1658]` | `1.98x` |
| `ls_mis` | `88.82 ± 1.43 [92]` | `0` | `0.3381 ± 0.0315 [0.4420]` | `0.06173 ± 0.00110 [0.06426]` | `0.001716 ± 0.000035 [0.001819]` | `0.5585 ± 0.0128 [0.5897]` | `0.1096 ± 0.0067 [0.1260]` | `0.1130 ± 0.0072 [0.1303]` | `2.38x` |
| `g0@89` | `89` | `129.93 ± 11.02 [163]` | `0.2867 ± 0.0216 [0.3524]` | `0.05785 ± 0.00055 [0.05908]` | `0.001578 ± 0.000019 [0.001620]` | `0.4166 ± 0.0142 [0.4426]` | `0.2575 ± 0.0127 [0.2894]` | `0.2764 ± 0.0150 [0.3108]` | `1.01x` |
| `g0@108` | `108` | `189.98 ± 13.05 [231]` | `0.2586 ± 0.0233 [0.3453]` | `0.06187 ± 0.00043 [0.06286]` | `0.001471 ± 0.000013 [0.001501]` | `0.4175 ± 0.0160 [0.4555]` | `0.2603 ± 0.0125 [0.2944]` | `0.2768 ± 0.0144 [0.3096]` | `1.01x` |
| **ref `M=108`** | **`108`** | **`0`** | **`0.6824`** | **`0.20405`** | **`0.014826`** | **`0.6372`** | **`0.0725`** | **`0.0834`** | **`3.19x`** |

### $d = 5$ ($N = 16807$, 15 trials, $\vartheta^5 = 401.9427$, $(5/7)^5 = 0.185934$)

| Regime | $\|I\|$ | `conflicts` | `max\|xhat\|` | $E_{\text{add}}/\|I\|^3$ | $U^3/\|I\|^4$ | `b=1` share | `b0_share_nz` | `b0_leak_h2` | `supp` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `rmis` | `239.27 ± 3.77 [245]` | `0` | `0.2382 ± 0.0282 [0.3132]` | `0.02301 ± 0.00018 [0.02335]` | `0.000236 ± 0.000002 [0.000239]` | `0.4426 ± 0.0050 [0.4524]` | `0.1124 ± 0.0036 [0.1163]` | `0.1118 ± 0.0035 [0.1166]` | `1.69x` |
| `ls_mis` | `270.80 ± 2.34 [275]` | `0` | `0.2385 ± 0.0328 [0.3245]` | `0.02409 ± 0.00013 [0.02433]` | `0.000226 ± 0.000002 [0.000230]` | `0.4555 ± 0.0042 [0.4634]` | `0.0941 ± 0.0024 [0.0998]` | `0.0937 ± 0.0022 [0.0985]` | `2.01x` |
| `g0@271` | `271` | `531.27 ± 19.44 [558]` | `0.1809 ± 0.0111 [0.2031]` | `0.02324 ± 0.00009 [0.02339]` | `0.000217 ± 0.000001 [0.000218]` | `0.3745 ± 0.0049 [0.3859]` | `0.1874 ± 0.0041 [0.1971]` | `0.1947 ± 0.0045 [0.2034]` | `0.99x` |
| `g0@367` | `367` | `974.40 ± 21.64 [1027]` | `0.1568 ± 0.0100 [0.1722]` | `0.02704 ± 0.00007 [0.02713]` | `0.000199 ± 0.000001 [0.000200]` | `0.3724 ± 0.0063 [0.3825]` | `0.1874 ± 0.0037 [0.1932]` | `0.1941 ± 0.0035 [0.1994]` | `0.99x` |
| **ref `M=367`** | **`367`** | **`0`** | **`0.6810`** | **`0.13428`** | **`0.004789`** | **`0.5327`** | **`0.0606`** | **`0.0643`** | **`2.94x`** |

## What Is Proved, Only Numerical, and Killed / Diagnostic

- **Proved / exact arithmetic (within script assertions):** Built-in exact integer formulas for $E_{\text{add}}$, $U^3$ (`k=1,2,3` exact formulas in $\mathbb{Z}_7^d$ cross-checked against brute-force FFT with `diff=0.0`), zero-conflict strict maximality, and the Lovász $B_0$ Parseval balance identity on every generated independent set.
- **Numerical only:** All empirical distributions above (`rmis`, `ls_mis`, `g0_*`) and staged reference comparisons.
- **Key diagnostic findings:**
  1. `rmis` concentrates tightly at rate `~3.00^d` (`3.002, 2.999, 2.991`); `1 -> 2` local search lifts rate to `~3.07^d` (`3.069, 3.070, 3.066`) with `0` heavy `b=1` modes (`|xhat| > 0.5`) at $d=4,5$.
  2. Staged record codes (`M=108, 367`) exceed `ls_mis` by `2.02x / 2.86x` in `max|xhat|`, `3.31x / 5.57x` in $E_{\text{add}}/|I|^3$, and `8.64x / 21.19x` in $U^3/|I|^4$, while depressing `b0_leak_h2` from `0.1130 -> 0.0834` ($d=4$) and `0.0937 -> 0.0643` ($d=5$). *(Caution: per Map §6 R2, flat zero-conflict codes also exist up to 85–95% of record size, so record-vs-RMIS spectral separation is **not** an inverse theorem.)*
  3. **G0 calibration separation:** Positive-conflict `G0` ghosts exhibit `0.99x–1.04x` `B_0` phase suppression (matching $(5/7)^d$ identically), whereas **every** zero-conflict MIS (`rmis`, `ls_mis`) exhibits `1.69x–2.68x` phase suppression even without record-code algebraic structure.
- **Killed:** Nothing new killed; reinforces Bucket 22 / `G0` rule (raw phase suppression below $(5/7)^d$ is a generic zero-conflict property, not unique to near-extremal codes).
