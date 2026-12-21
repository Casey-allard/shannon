# p6_w15 — Deterministic Duplicate/Kill Detector (Buckets 21–24)

**Pod:** `pod6_redteam` | **Candidate:** `false` (red-team detector infrastructure)  
**Runtime:** `1.245 s` under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` (zero warnings).

## Files
- [script.py](script.py) — Deterministic detector (`detect_buckets_21_24`) + `--check <spec.json>` CLI + exact bucket verification + 19-case positive-control suite.
- [output.json](output.json) — Captured full verification and test-suite JSON output.
- [submission.json](submission.json) — Tournament submission metadata.

## Usage
```sh
# Full verification + 19/19 positive-control suite
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json

# Classify a single candidate JSON specification
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --check spec.json
```

## What Is Proved vs. Computer-Assisted vs. Numerical vs. Killed

### Bucket 21 — Pure $g$-Parseval Water-Filling (`killed`)
- **Proved / exact identity:** For odd cycles $C_n$ ($n=5,7$), $(2n/\vartheta - 4)/w_{\min} = n/\vartheta - 1$ verified to `2.22e-16` ($C_5$) and `2.00e-15` ($C_7$). Detector is scale-invariant under $(w, B_{\text{base}}) \mapsto (cw, cB_{\text{base}})$.
- **Numerical (high-precision bisection saddle point):** With $w_1(k) = 4\cos^2(\pi k/n)$ and $B_{\text{base}} = 2n/\vartheta$:
  - $C_7$: asymptotic mode-count rate `6.252579` vs target $7/\vartheta = 2.109916$ (`2.9634x` blowup; map `6.2526` vs `2.1099`).
  - $C_5$: asymptotic mode-count rate `4.742797` vs target $5/\sqrt{5} = 2.236068$ (`2.1210x` blowup; map `4.7428` vs `2.2361`).
- **Honest normalization note:** Finite-$d$ water-filling with $B_d = (2n/\vartheta)^d - 4^d$ on $B_{\ge 1}$ gives `C7` upper bounds `0.526048, 2.102040, 8.279204, 25.594397` (normalized by $(7/\vartheta)^d$) or `1.000000, 2.711019, 9.265667, 26.954495` (normalized by $(7/\vartheta)^d - 1$), differing slightly in finite-$d$ convention from the map's printed `0.506041, 1.5225, 8.3857` while matching the asymptotic saddle rates to 4 decimal places.
- **Assumption breaker (not killed):** Coupling Parseval with physical-space positivity $x \ge 0$ **and** degree $\ge 3/4$ moment constraints (`TN_21`).

### Bucket 22 — Naive 3-Point $S_3$-Efficiency & Macroscopic $B_0$ Leakage (`killed`)
- **Computer-assisted (exact 0-conflict checks + float64 FFT):** All 5 read-only staged $C_7^{\boxtimes d}$ record codes verified 0-conflict independent. With canonical $b(\chi) = |\{j : \chi_j \in \{3,4\}\}|$ and $B_0 = \{b=0\}$:
  - `d4_108`: `b0 = 7.2497%`, `b1 = 63.7228%`, `b1..3 = 92.5109%`, `S3/S3_abs = 0.406211`, $(5/7)^d$ suppression `3.591x`.
  - `d5_367`: `b0 = 6.0585%`, `b1 = 53.2723%`, `b1..3 = 91.5027%`, `S3/S3_abs = 0.255458`, suppression `3.069x`.
  - `d6_1109`: `b0 = 4.4355%`, `b1 = 38.6619%`, `b1..3 = 89.0550%`, `S3/S3_abs = 0.082663`, suppression `2.994x`.
  - `d7_3670`: `b0 = 1.7495%`, `b1 = 19.6750%`, `b1..3 = 88.4381%`, `S3/S3_abs = 0.162825`, suppression `5.422x`.
  - `d7_3686`: `b0 = 2.0461%`, `b1 = 24.1865%`, `b1..3 = 89.3687%`, `S3/S3_abs = 0.100273` (matches map `0.1003`), suppression `4.636x`.
- **Assumption breaker (not killed):** Thresholds below all observed witnesses (`S3_eff <= 0.05`, `b0 <= 0.01`) or explicit $d$-dependent sign-structure theorems with $x \ge 0$ (`TN_22`).

### Bucket 23 — Non-Convex Schatten-$p$ Quasi-Norm ($0 < p < 1$) on Fitting Matrices (`killed`)
- **Explicit verified witnesses (strictly tighter than map values):**
  - $C_5$, $k=2$ fractional clique cover (`sv = [2^5, 0^5]`): $2.5 \cdot 2^{0.20} = 2.871746$ (vs map `3.348`).
  - $C_7$, $k=1$ integer edge cover + singleton (`sv = [2,2,2,1,0,0,0]`): $3 \cdot 2^{0.35} + 1 = 4.823682$ (vs map `5.166`).
  - $C_7$, $k=2$ fractional clique cover (`sv = [2^7, 0^7]`): $3.5 \cdot 2^{0.50} = 4.949747$ (vs map `5.006`), $3.5 \cdot 2^{0.01} = 3.524344$, collapsing as $p \to 0^+$ to $\mathcal{H}_f(C_7) = 3.5$ (Bucket 16).
- **Red-team proof-hygiene caveat:** An abstract spectrum (`k=100, p=0.20, rk=350, sum sv=700, sv_{1..300}=1, 49 tiny, 1 large=400`) satisfies Weyl ($\sum\sigma_j = 7k$), interlacing ($\sigma_{1..3k}\ge 1$), and rank ($\ge 3.5k$) yet achieves `3.035095 < 3.5`. Therefore the universal kill for $p \to 0^+$ rests strictly on $\operatorname{rk}(A)/k \ge \mathcal{H}_f(C_7) = 3.5$ (Bucket 16), not on Weyl alone at fixed $p > 0, k \to \infty$. The detector accordingly does **not** auto-kill a candidate claiming an explicit fixed-$p>0$ sub-3.5 matrix witness (`TN_23`) and verifies any supplied matrix directly (`TP_23d` catches illegal non-edge entries).

### Bucket 24 — Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors (`killed`)
- **Proved (written + exhaustive exact enumeration):** On the 15-element realizable 3-vertex strong-product relation monoid $\mathcal{R} \subset \mathcal{M}^3$, every element is idempotent ($a\cdot a = a$), so every multiplicative homomorphism $f : \mathcal{R} \to D$ into any integral domain takes values strictly in $\{0, 1\}$ (zero signed cancellation). Exhaustive checking of all `2^15 = 32,768` subsets yields **15** non-zero functors, **7** $S_3$-orbits, **0** non-factorizable orbits, and exactly **2** non-trivial `IS_diag`-valid 3-tensor functors: Clique3 `(h2,h2,h2)` and $P_3$ `(h2,h2,h3)` (both verified Kronecker-multiplicative on $C_5 \boxtimes K_2$ with flattening ranks `(7,7,7)` on $C_7$ and $\overline{C_7}$).
- **Numerical ($\mathcal{L}_{3,p}$ Lorentz cone):** Max absolute self-duality gap `0.259921` ($p=1.5$), `0.000000` ($p=2.0$, correctly routed to Bucket 3), `0.206299` ($p=3.0$), `0.292893` ($p=4.0$).
- **Assumption breaker (not killed):** Non-scalar 3-tensor functors valued in a group/matrix algebra (`TN_24a`).

## Positive-Control Suite: `19 / 19` Passed
14 true-positive kills/invalid-witness detections (`TP_21a..c`, `TP_22a..b`, `TP_23a..d`, `TP_24a..e`) + 5 assumption-breaking / cross-bucket routing controls (`TN_21`, `TN_22`, `TN_23`, `TN_24a`, `TN_24b`).
