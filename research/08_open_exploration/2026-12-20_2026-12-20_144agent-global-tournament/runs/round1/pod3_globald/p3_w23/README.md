# `p3_w23` — Edge-Shell Gibbs KL Lower Bound (`P3-W23-EDGE-SHELL-GIBBS-KL`)

Species 1 candidate directory for the 144-agent $\Theta(C_7)$ tournament (`pod3_globald`).  
**Gate status:** `PASS` (`checks/verify_candidate.py` version `2026-12-20-v6`, `runtime = 1.271388 s`, `failed_checks = []`).

---

## 1. What Is Proved (Written Proof + Explicit Dual Certificate)

**Metric (`edge_shell_gibbs_kl_b1_nats`, `higher_is_better`):**  
Let $I \subseteq C_7^{\boxtimes d}$ be any $0$-$1$ independent set of size $M = \vartheta(C_7)^d$, with $p = \mathbf{1}_I / M$, normalized non-DC Parseval spectrum $q(\chi) = |\hat{p}(\chi)|^2 / (7^d/M - 1)$ for $\chi \ne 0$, and Lovász-admissible band $B_{\ge 1} = \mathbb{Z}_7^d \setminus \{0, \pm 1, \pm 2\}^d$ ($|B_{\ge 1}| = 7^d - 5^d$).

1. **Lovász band support ($M = \vartheta^d$):** From $x^T K_{\mathrm{Lov}}^{\otimes d} x = M$ with $\hat{K}_{\mathrm{Lov}} > 0$ on $B_0$ and $= 0$ on $B_{\ge 1}$, $\operatorname{supp}(q) \subseteq B_{\ge 1}$.
2. **Exact Hamming edge-zero Fourier equalities (all $7^d$ coordinates):** For every $r \in \{1,\dots,d\}$, let $e_r(\chi) = \sum_{|S|=r} \prod_{j \in S} 2\cos(2\pi\chi_j/7)$ be the eigenvalue of the $r$-coordinate strong-product adjacency orbit $E_r = e_r(A_{C_7})$. Exact independence gives $\sum_{u,v \in I} (E_r)_{uv} = 0$, hence
   $$\mathbb{E}_q[e_r] = \bar{e}_r(d) := -\frac{\binom{d}{r} 2^r}{7^d/M - 1}, \qquad r = 1, \dots, d.$$
   (This has exact rank $d-1$ on $B_{\ge 1}$ and subsumes the disjoint $2^d$-cube Parseval weight $w(\chi) = \prod_j 4\cos^2(\pi\chi_j/7) = 2^d \sum_{r=0}^d e_r(\chi)$.)
3. **Unconditional Donsker–Varadhan lower bound:** For every $\lambda \in \mathbb{R}^d$ (in particular the explicit `lambda_raw` vectors saved in `output.json`),
   $$D_{\mathrm{KL}}\!\left(q \,\middle\|\, u_{B_{\ge 1}}\right) \ge D_d^*(\lambda) := -\log\!\left(\frac{1}{|B_{\ge 1}|} \sum_{\chi \in B_{\ge 1}} \exp\!\bigl(\lambda \cdot (e(\chi) - \bar{e}(d))\bigr)\right).$$
   Evaluated numerically via the exact $D_{14}^d \rtimes S_d$ orbit-type partition function (floating-point arithmetic; primal-dual gap $\le 1.0\times 10^{-9}$ across all $d=2\dots 12$; status of the numerical table is `numerical` pending interval-arithmetic/Lean certification of the `log-sum-exp`).

### Certified `C_7 @ vartheta` Table (`output.json`, `analysis_output.json`)

| $d$ | $D_d^*$ (nats) | $(3/7)^d$ baseline | Ratio $D_d^*/(3/7)^d$ | Pinsker TV LB | Primal–dual gap | $\max q^*/\text{cap}$ | Gibbs $S_1, S_2$ |
|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.035637 | 0.183673 | 0.19x | 0.13349 | `2.6e-10` | 0.1988 | 0.897, 0.103 |
| 3 | 0.048219 | 0.078717 | 0.61x | 0.15527 | `3.7e-11` | 0.0747 | 0.778, 0.194 |
| **4** | **0.047543** | **0.033736** | **1.41x** | 0.15418 | `4.9e-10` | 0.0298 | 0.656, 0.264 |
| **5** | **0.040712** | **0.014458** | **2.82x** | 0.14267 | `7.3e-13` | 0.0128 | 0.540, 0.308 |
| **6** | **0.032093** | **0.006196** | **5.18x** | 0.12667 | `2.3e-10` | 0.0060 | 0.436, 0.327 |
| **7** | **0.023947** | **0.002656** | **9.02x** | 0.10942 | `1.7e-14` | 0.0032 | 0.346, 0.327 |
| 8 | 0.017184 | 0.001138 | 15.10x | 0.09269 | `1.0e-09` | 0.0019 | 0.272, 0.311 |
| 10 | 0.008160 | 0.000209 | 39.03x | 0.06387 | `2.1e-10` | 0.0011 | 0.164, 0.255 |
| 12 | 0.003599 | 0.000038 | 93.74x | 0.04242 | `7.3e-11` | 0.0011 | 0.096, 0.190 |

A weaker $w$-only Gibbs lower bound ($D_w \le D_d^*$) is checked through $d=30$ (`analysis_output.json`): at $d=30$, $D_w = 1.3897\times 10^{-7}$ vs $(3/7)^{30} = 9.1347\times 10^{-12}$ (**15,213.73x**), with per-dimension decay rate softening from `0.853` ($d=4\to 5$) to `0.523` ($d=25\to 30$) under the $4^{d-1}\cdot 0.1981 > 2^d$ upper-tail crossover (Bucket 21 / `exp121`).

---

## 2. What Is NOT Proved (Honest Red-Team Disclosure)

**$D_d^*$ does NOT prove $\Theta(C_7) < \vartheta(C_7)$.** It is a certified **necessary** condition on Boolean independent sets of size $\vartheta(C_7)^d$, not a sufficient obstruction:
1. **`C_5 @ sqrt(5)` control is also positive:** `D_d*(C_5) = 0.015421, 0.012019, 0.008650, 0.005916` at $d=4,5,6,7$ (though $C_7/C_5$ grows from `3.08x` to `4.05x`).
2. **Minimizing Gibbs spectrum is flat:** `max q*(chi) / (1/(7^d/M - 1))` falls from `0.0298` ($d=4$) to `0.0032` ($d=7$) and `0.0011` ($d=12$), so the pointwise Fourier cap is completely slack.
3. **Bucket 25 duality:** $e_1, \dots, e_d$ are the exact Fourier duals of the $S_d$-averaged degree-2 edge-zero equations on $B_{\ge 1}$. Relaxing Booleanity ($y \in \{0,1\}$) to $P_d(\vartheta)$ removes the equalities $e_r = \bar{e}_r$.

---

## 3. Empirical Record-Code Audit (`numerical` — NOT an All-Code Bound)

Full-lattice `np.fft.fftn` audits in `script.py` verify zero-conflict independence via $1_{\{0,1\}^d} * 1_I \le 1$, exact $e_1 \dots e_d$ identities (`max err <= 1.8e-15`), exact Lovász $K_{\mathrm{Lov}}$ identities (`max err <= 9.95e-14`), and compare observed $D_{\mathrm{KL}}(q \| u_{\mathbb{Z}_q^d \setminus \{0\}})$ against the exact full-band $e_1 \dots e_d$ Gibbs floor at each exact $M$:

| Code | $d$ | $M$ | $D_{\mathrm{KL}}^{\mathrm{obs}}$ | $D_{\mathrm{KL}}^{\mathrm{shell}}$ | $D_{\mathrm{KL}}^{\mathrm{within}}$ | $D_{\mathrm{KL}}^{\mathrm{LB}}(e_r)$ | Ratio obs/LB | $E_{\mathrm{add}}/\text{rand}$ | $S_{B_{\ge 1}}$ | $b_1 \to b_2 \to b_3$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `C5_sq_M5` | 2 | 5 | 1.79176 | 0.69315 | 1.09861 | 0.41943 | 4.27x | 2.51 | 1.0000 | `1.000 / 0.000 / 0.000` |
| `C5_4d_keyed_flat_M25` | 4 | 25 | 1.91690 | 0.17816 | 1.73874 | 0.15262 | 12.56x | 3.29 | 1.0000 | `0.467 / 0.400 / 0.133` |
| `C7_d4_M108` | 4 | 108 | 1.91378 | 0.15167 | 1.76211 | 0.18460 | 10.37x | 3.35 | 0.9275 | `0.637 / 0.245 / 0.043` |
| `C7_d5_M367` | 5 | 367 | 2.34287 | 0.10461 | 2.23827 | 0.13936 | 16.81x | 4.99 | 0.9394 | `0.533 / 0.300 / 0.083` |
| `C7_d6_M1109` | 6 | 1109 | 1.36759 | 0.04985 | 1.31773 | 0.06770 | 20.20x | 2.45 | 0.9556 | `0.387 / 0.340 / 0.164` |
| `C7_d7_M3670` | 7 | 3670 | 3.44001 | 0.08458 | 3.35543 | 0.04564 | 75.37x | 12.21 | 0.9825 | `0.197 / 0.438 / 0.250` |
| `C7_d7_M3686` | 7 | 3686 | 2.74345 | 0.06681 | 2.67664 | 0.04632 | 59.23x | 7.46 | 0.9795 | `0.242 / 0.425 / 0.227` |

**Key empirical observation:** Real record codes exhibit `10.4x` to `75.4x` more spectral KL concentration than the certified degree-2 edge-zero Gibbs floor, driven by `D_KL_within` (fine-scale Bohr concentration inside shells, not shell bias alone), while `b=1` mass migrates sharply into `b=2, 3` (`0.637 -> 0.533 -> 0.387 -> 0.242` / `0.197`).

---

## 4. What Was Killed / Rejected

1. **Trap 1 — Lovász $B_0$-support KL (`killed` as Bucket 3 restatement):** `ln((7^d-1)/(7^d-5^d))` gives `0.3011, 0.2057, 0.1425, 0.0997` at $d=4\dots 7$, but depends purely on $|B_0|=5^d$ (Lovász $\vartheta$ vanishing condition) and measures zero structure inside $B_{\ge 1}$.
2. **Trap 2 — Empirical record $D_{\mathrm{KL}}^{\mathrm{obs}}$ (`rejected` as Species 1 bound):** Large on the 5 staged record codes (`1.37..3.44` nats), but purely empirical with no bound over all independent sets or $P_d(\vartheta)$.

---

## 5. Files & Reproduction

- `manifest.json` — tournament manifest with Buckets 1–28 attestation
- `evaluate.py` / `output.json` — Species 1 evaluator & exact captured output
- `gate_result.json` — output of `checks/verify_candidate.py` (`passed: true`, v6)
- `script.py` / `analysis_output.json` — full `d=2..12` scaling, `d=4..30` $w$-only scaling, and all-7-code empirical FFT audit
- `submission.json` — tournament submission record

```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w23"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$DIR/evaluate.py" > "$DIR/output.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$DIR/script.py" > "$DIR/analysis_output.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py --manifest "$DIR/manifest.json" --json-out "$DIR/gate_result.json"
```
