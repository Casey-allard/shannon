# `r2_p3_w25` — Exact Integer-$M$ 2-Point & 3-Point Gibbs Residual Audit ($d=4\dots 7$)

**Pod:** `pod3_globald`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false` — diagnostic residual audit, NOT a $\Theta(C_7)$ upper-bound candidate)  
**Environment:** Python 3.15 (`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`), `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`

---

## 1. Exact Mathematical Checks (Verified on All 8 Codes)

For each $0$-$1$ independent set $I \subseteq C_q^{\boxtimes d}$ of exact integer size $M$ ($N = q^d$), let $\hat{x}(\chi)$ be its unnormalized DFT, $q_{\mathrm{obs}}(\chi) = |\hat{x}(\chi)|^2 / (M(N-M))$ on $\Omega = \mathbb{Z}_q^d \setminus \{0\}$, $y = \mathbf{1}_{\{0,1\}^d} * x \in \{0,1\}^N$, and $z = \mathbf{1}_{\{-1,0,1\}^d} * x$. Every code passed exact verification:

- **Independence & Parseval:** `y_round_err <= 1.7e-15`, `y_max = 1`, `sum(y) = 2^d * M`, `parseval_rel_err = 0.0`.
- **Exact integer-$M$ 2-point equalities:** `max_r |E_q[e_r] - ebar_r(M)| <= 8.9e-16` and `|E_q[K_Lov^d] - (1-M/vartheta^d)/(1-M/N)| <= 6.1e-16`.
- **Dual-certified 2-point Gibbs floor $q_2^*(M)$ on $\Omega$:** `primal_dual_gap <= 1.9e-9`, orbit-vs-full-lattice difference `<= 1.9e-9`, Pythagorean KL identity error `|D_KL(q_obs || q_2*) - (D_KL(q_obs || u) - D_2*)| <= 1.9e-9`.
- **Exact integer-$M$ 3-point Fourier identities:**
  - $S_{3,x}^{\mathrm{nonDC}} = M(N-M)(N-2M)$ (`rel_err <= 1.4e-15`).
  - $S_{3,y}^{\mathrm{nonDC}} = (2^d M)(N-2^d M)(N-2^{d+1} M)$ (`rel_err <= 1.6e-15`).
  - $C_{3,r}^{\mathrm{nonDC}} / S_{3,x}^{\mathrm{nonDC}} = \bar{e}_r(M)$ for all $r = 1,\dots,d$ (`max_err <= 4.4e-15`).

---

## 2. Exact Integer-$M$ 2-Point Gibbs Floor vs. Real Staged Codes

Real staged codes (exact `stage22` files plus true `d=6` record `M=1118` and `C_5` controls) carry **`10.37x` to `75.37x`** more spectral KL than the exact integer-$M$ 2-point Gibbs floor $D_2^*(M)$ on $\Omega$, with the entire gap concentrated inside $B_{\ge 1}$:

| Code | $d$ | $M$ | $D_{\mathrm{obs}}$ | $D_2^*(M)$ | $D_{\mathrm{KL}}(q_{\mathrm{obs}}\|q_2^*)$ | Ratio | $s_0^{\mathrm{obs}}$ | $s_0^{G_2}$ | $q_{\max}^{\mathrm{obs}}/c_M$ | $q_{\max}^{G_2}/c_M$ | $L^4_{\mathrm{obs}}/L^4_{G_2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_d4_M108` | 4 | 108 | 1.91378 | 0.18460 | 1.72918 | 10.37x | 0.0725 | 0.0748 | 0.4657 | 0.0295 | 14.42x |
| `C7_d5_M367` | 5 | 367 | 2.34287 | 0.13936 | 2.20352 | 16.81x | 0.0606 | 0.0506 | 0.4638 | 0.0127 | 34.94x |
| `C7_d6_M1109` | 6 | 1109 | 1.36759 | 0.06770 | 1.29989 | 20.20x | 0.0444 | 0.0581 | 0.2782 | 0.0058 | 18.09x |
| `C7_d6_M1118` | 6 | 1118 | 1.49003 | 0.06956 | 1.42047 | 21.42x | 0.0459 | 0.0567 | 0.4145 | 0.0058 | 30.53x |
| `C7_d7_M3670` | 7 | 3670 | 3.44001 | 0.04564 | 3.39437 | 75.37x | 0.0175 | 0.0444 | 0.5059 | 0.0030 | 192.65x |
| `C7_d7_M3686` | 7 | 3686 | 2.74345 | 0.04632 | 2.69714 | 59.23x | 0.0205 | 0.0439 | 0.4795 | 0.0030 | 112.45x |
| `C5_d2_M5` | 2 | 5 | 1.79176 | 0.41943 | 1.37233 | 4.27x | 0.0000 | 0.0000 | 1.0000 | 0.3047 | 3.89x |
| `C5_d4_keyed_flat_M25` | 4 | 25 | 3.25810 | 0.15262 | 3.10547 | 21.35x | 0.0000 | 0.0000 | 1.0000 | 0.0815 | 21.93x |

- **Chain-rule concentration:** `s1 * D_within_B1` is **`1.6746, 2.1287, 1.2425, 1.3738, 3.3110, 2.6291`** nats on the real codes vs **`0.0368, 0.0332, 0.0206, 0.0210, 0.0152, 0.0154`** nats on $q_2^*(M)$ (**`45.48x` to `217.44x`** higher).
- **Fourier cap is slack on $q_2^*(M)$:** `max q_2*/c_M` falls monotonically `0.0295 -> 0.0127 -> 0.0058 -> 0.0030`, while real codes hit `0.2782..0.5059`.
- **$B_0$-avoidance:** At `d=6,7`, real codes place **less** mass in $B_0\setminus\{0\}$ (`s0_obs = 0.0444/0.0459, 0.0175/0.0205`) than $q_2^*(M)$ (`0.0581/0.0567, 0.0444/0.0439`), though still far above the exact integer-floor values below.

### Exact Integer-Floor $M = \lfloor \vartheta(C_7)^d \rfloor$ vs. Irrational Reference

| $d$ | $\lfloor\vartheta^d\rfloor$ | $D_2^*(\lfloor\vartheta^d\rfloor)$ on $\Omega$ | $s_0$ at floor | $D_2^*(\vartheta^d)$ on $\Omega$ | $D_2^*(\vartheta^d)$ on $B_{\ge 1}$ | $C_5@\sqrt{5}^d$ on $B_{\ge 1}$ | $(3/7)^d$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 121 | 0.339174 | 0.00263 | 0.348649 | 0.047543 | 0.015421 | 0.033736 |
| 5 | 401 | 0.234288 | 0.00395 | 0.246367 | 0.040712 | 0.012019 | 0.014458 |
| 6 | 1333 | 0.171663 | 0.00089 | 0.174582 | 0.032093 | 0.008650 | 0.006196 |
| 7 | 4424 | 0.123168 | 0.00012 | 0.123616 | 0.023947 | 0.005916 | 0.002656 |

---

## 3. Exact Integer-$M$ 3-Point Residuals ($S_{3,x}$, $S_{3,y}$, Weighted $\tilde{e}_1^{(3)}$, Rényi-$3/4$, and Physical $z$)

For any nonnegative amplitude profile $a(\chi)$, let $S_{3,x}^{\mathrm{abs}}(a) = \sum_{\chi_1+\chi_2+\chi_3=0,\ne 0} a_1 a_2 a_3$, $\eta_{3,x} = S_{3,x}^{\mathrm{nonDC}} / S_{3,x}^{\mathrm{abs}}$, similarly for $y = \mathbf{1}_{\{0,1\}^d}*x$, and $\tilde{e}_1^{(3)}(a) = (\sum e_1(\chi_1) a_1 a_2 a_3) / S_{3,x}^{\mathrm{abs}}$:

| Code | $\eta_{3,x}^{\mathrm{obs}}$ | $\eta_{3,x}^{G_2}$ | $\eta_{3,x}^{\mathrm{unif}}$ | $A_x^{\mathrm{obs}}/A_x^{G_2}$ | $\eta_{3,y}^{\mathrm{obs}}$ | $\eta_{3,y}^{G_2}$ | $\tilde{e}_1^{\mathrm{obs}}-\bar{e}_1$ | $\tilde{e}_1^{G_2}-\bar{e}_1$ | $R_{3/4}^{\mathrm{obs}}/R_{3/4}^{G_2}$ | $R_{3/4}^{G_2}/\text{Young}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_d4_M108` | 0.3294 | 0.1088 | 0.0897 | 0.3301 | -0.1028 | -0.0379 | -0.10795 | -0.08027 | 0.7218 | 3.21x |
| `C7_d5_M367` | 0.2236 | 0.0584 | 0.0505 | 0.2611 | -0.0556 | -0.0160 | -0.27216 | -0.13729 | 0.6702 | 4.32x |
| `C7_d6_M1109` | 0.0748 | 0.0316 | 0.0296 | 0.4222 | -0.0084 | -0.0034 | -0.26621 | -0.08505 | 0.7943 | 5.73x |
| `C7_d6_M1118` | 0.0774 | 0.0315 | 0.0295 | 0.4071 | -0.0096 | -0.0036 | -0.32028 | -0.08860 | 0.7826 | 5.74x |
| `C7_d7_M3670` | 0.1554 | 0.0171 | 0.0164 | 0.1102 | -0.0167 | -0.0011 | -0.55305 | -0.07954 | 0.5264 | 7.74x |
| `C7_d7_M3686` | 0.0936 | 0.0171 | 0.0164 | 0.1827 | -0.0083 | -0.0011 | -0.40213 | -0.08109 | 0.6169 | 7.74x |
| `C5_d2_M5` | 1.0000 | 0.6658 | 0.3195 | 0.6658 | -1.0000 | -0.9369 | 0.00000 | -0.08381 | 0.7090 | 1.63x |
| `C5_d4_keyed_flat_M25` | 1.0000 | 0.2349 | 0.1882 | 0.2349 | -0.2308 | -0.0604 | 0.00000 | -0.15492 | 0.4596 | 2.22x |

- **Physical degree & autocorrelation residuals:**
  - `hole_frac_obs = 0.00000` (maximal, zero uncovered vertices) on all 8 codes.
  - `E[z^2]_obs - E[z^2]_G2` flips sign from negative (`-0.164, -0.682` at `d=4,5`) to positive (`+0.791/+0.494` at `d=6`, **`+12.741/+10.061`** at `d=7`).
  - Non-neighbor autocorrelation KL `r_DKL = 1.1177, 1.3370, 0.5936 (1109), 0.9666 (1118), 1.9793 (3670), 1.2607 (3686)` nats; support fraction drops to `0.3592` on `3670` (vs `0.8729` on flatter `1109`).
- **Signed $S_{3,x}$ band share `(0-3)` (`B>=1^3`):** rises monotonically `0.792 -> 0.827 -> 0.873/0.869 -> 0.948/0.940` across `d=4..7` (vs `0.667 -> 0.832` for `S_{3,x}^{abs}(G_2)`).

---

## 4. What Is Proved vs. Numerical vs. Killed

- **Exact identities / dual verification (numerical float64, `<= 1.9e-9`):** All 6 staged `C_7` codes and 2 `C_5` controls satisfy exact independence, Parseval, `e_1..e_d`, `K_Lov`, `S_{3,x}`, `S_{3,y}`, `C_{3,r}/S_3 == ebar_r`, and the Pythagorean KL identity `D_KL(q_obs || q_2*(M)) = D_KL(q_obs || u) - D_2*(M)`.
- **Key negative / diagnostic finding (consistent with Buckets 18, 21, 22, 25):**
  1. Neither the exact integer-$M$ 2-point Gibbs floor $D_2^*(M)$ nor the 3-point `S_3` / `S_{3,y}` / Rényi-$3/4$ Young inequalities obstruct the flat 2-point Gibbs amplitude profile $a_2^*(M)$: `max q_2*/c_M` shrinks to `0.0030`, `eta3_x(G_2)` shrinks to `0.0171` (`58.50x` surplus on `3686`), `eta3_y(G_2)` shrinks to `-0.0011` (`919.40x` surplus on `3670`), and $R_{3/4}(G_2)$ exceeds the Young floor by `3.21x -> 7.74x`.
  2. Tight `C_5` controls (`C5_d2_M5`, `C5_d4_keyed_flat_M25`) show strictly positive $D_2^*$ (`0.41943, 0.15262`), `D_obs/D_2* = 4.27x, 21.35x`, and `eta3_x = 1.0000`, so none of these functionals separates $C_7$ from tight $C_5$.
  3. Thus the huge empirical gap (`10.37x–75.37x` KL, `45.48x–217.44x` inside $B_{\ge 1}$, `2.37x–9.08x` `S_{3,x}` / `2.44x–15.37x` `S_{3,y}` efficiency, `1.35x–6.95x` weighted `e1_tilde_3` residual) quantifies how far extremal finite codes sit above the 2-point Gibbs floor — **without** providing a certified all-code upper bound on $\Theta(C_7)$ (which requires genuinely stronger multi-point/degree-4 PSD or non-SDP coupling beyond Bucket 22 and Bucket 25).

---

## 5. Files & Reproduction

- `script.py` — self-contained full-lattice + orbit-compressed dual residual evaluator
- `output.json` — exact captured JSON output (74 KB)
- `submission.json` — Round-2 tournament record (`is_candidate: false`, `gate_passed: false`)
- `README.md` — this summary

```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w25"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$DIR/script.py" > "$DIR/output.json"
```
