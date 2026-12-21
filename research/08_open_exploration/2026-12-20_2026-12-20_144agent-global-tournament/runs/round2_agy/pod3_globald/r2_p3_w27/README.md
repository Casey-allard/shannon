# `r2_p3_w27` — Integer-$M$ 3-Point / Delsarte Gibbs Gate v8 Candidate Packager

**Pod:** `pod3_globald` · **Candidate ID:** `R2-P3-W27-INTM-3PT-GIBBS-INCREMENT` · **Species:** `species1`  
**Status:** **`killed`** (`is_candidate: true`, **`gate_passed: false`** under Gate v8 `2026-12-20-v8`, runtime `1.374649 s`, AST `is_hardcoded: false`).

---

## 1. Exact Gate v8 Result (`gate_result.json`)

Evaluated on exact integer sizes $M = \lfloor \vartheta(C_7)^d \rfloor \in \{121, 401, 1333, 4424\}$ and $M = \lfloor \sqrt{5}^d \rfloor \in \{25, 55, 125, 279\}$:
$$\Delta D(q, d, M) := \min_{\substack{p \in \Delta(\mathbb{Z}_q^d \setminus \{0\}) \\ r_I(E)=0,\; r_I \ge 0,\; \mathcal{T}_3(q) \ge \sigma_3}} D_{\mathrm{KL}}(p \| u_{\mathrm{nz}}) \;-\; \min_{\substack{p \in \Delta(\mathbb{Z}_q^d \setminus \{0\}) \\ r_I(E)=0}} D_{\mathrm{KL}}(p \| u_{\mathrm{nz}}).$$

- `is_certified_all_coords`: **`true`** (Donsker–Varadhan dual verified in 100-digit `Decimal` over all $q^d$ coordinates via exact $D_{2q}^d \rtimes S_d$ orbit character matrix + full-grid `fftn` check of $\mathcal{T}_3(q^*) \ge \sigma_3$).
- `assumes_irrational_integer_size`: **`false`** (exact integers $M = \lfloor \theta^d \rfloor$).
- `species1.c5_null_separation`: **`PASS`** (`c5_control = {d4: 0.0, d5: 0.0, d6: 0.0, d7: 0.0}`, all $\le 10^{-9}$).
- `code_audit.not_hardcoded_table`: **`PASS`** (`hardcoded_dict_keys = 0`, `has_compute_construct = true`, `imports_cvxpy = false`).
- **Failed checks (3):** `species1.beats_local_decay.d5`, `species1.beats_local_decay.d6`, `species1.beats_local_decay.d7`.

| $d$ | $M(C_7)$ | $\Delta D_{\mathrm{LB}}(C_7)$ (nats) | $(3/7)^d$ baseline | Ratio | $\min r_I(p_e)$ (active orbit) | $\mathcal{T}_3(q^*)/\sigma_3$ | $\Delta D(C_5)$ | $\mathcal{T}_3/\sigma_3 (C_5)$ |
|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 4 | 121 | `0.000000e+00` | `3.373594e-02` | `0.0000x` | `+2.175` (`[]`) | `7.56x` | `0.0` | `4.26x` |
| 5 | 401 | `0.000000e+00` | `1.445826e-02` | `0.0000x` | `+1.169` (`[]`) | `15.37x` | `0.0` | `6.89x` |
| 6 | 1333 | `8.049543e-05` | `6.196398e-03` | `0.0130x` | `-4.762` (`[5,0,0,1]`) | `29.66x` | `0.0` | `10.47x` |
| 7 | 4424 | `1.802434e-04` | `2.655599e-03` | `0.0679x` | `-22.130` (`[6,0,0,1]`) | `56.97x` | `0.0` | `16.08x` |

---

## 2. Classification: Proved / Exact / Numerical / Killed

### `proved (written proof)`
1. **Universal $C_5 @ \sqrt{5}$ failure of uniform-prior edge-shell Gibbs KL:** For every $q \ge 5$, $d \ge 1$, and integer $M \ge 2$, every $0$-$1$ independent set $I \subseteq C_q^{\boxtimes d}$ of size $M$ satisfies
   $$\mathbb{E}_q[e_1] - \mathbb{E}_{u_{\mathrm{nz}}}[e_1] = -\frac{2d(M-1)q^d}{(q^d - M)(q^d - 1)} < 0,$$
   so strict convexity of $D_{\mathrm{KL}}(\cdot \| u_{\mathrm{nz}})$ forces $D_{\mathrm{KL}}(q^* \| u_{\mathrm{nz}}) > 0$ strictly (including on tight $C_5$ at $d=4, M=25$ and $d=6, M=125$, where real $0$-$1$ independent sets exist).
2. **Lovász redundancy:** $\hat{K}_{\mathrm{Lov}}^{\otimes d}(\chi) = \sum_{r=0}^d e_{\mathrm{Lov}}^r e_r(\chi)$ lies in $\operatorname{span}\{1, e_1, \dots, e_d\}$, so adding the exact integer-$M$ Lovász expectation $\bar{\kappa}_d(M) = \frac{1 - M/\vartheta^d}{1 - M/q^d}$ adds no constraint beyond $e_1, \dots, e_d$. At $M = \lceil \vartheta(C_7)^d \rceil \in \{122, 402, 1334, 4425\}$, $\bar{\kappa}_d < 0$ is trivially killed by Lovász $\vartheta$.

### `computer-assisted (exact arithmetic)` / Dual-Solver Verification
- **100-digit `Decimal` DV log-sum-exp** (on `float64` cosine character matrix — not full interval arithmetic / Lean): primal-dual gaps `2.8e-16` to `8.1e-14` (`C_7`) and `4.6e-16` to `1.0e-12` (`C_5`), equation residuals `1.9e-17` to `2.3e-15`. Bracket widths at $d=6,7$: `inc_lb = 8.0495430243e-05, inc_ub = 8.0495430242e-05` ($d=6$); `1.8024335927e-04` ($d=7$).
- **Brute-force all-coordinate check (`output.json`):** Matches orbit DV dual directly on all `2400` non-DC coordinates of $C_7^4$ (`diff = 1.33e-15`) and all `624` non-DC coordinates of $C_5^4$ (`diff = 2.44e-15`).
- **Independent `CVXPY`/`CLARABEL` cross-check (`output.json`):** All `8/8` solves ($C_7, C_5$ at $d=4..7$) returned `status = optimal`, `max_eq_residual <= 2.2e-10`, agreeing with Newton + `Decimal` DV dual to `<= 6.30e-08`.

### `numerical` (Diagnostics in `output.json`)
- **Raw Variant A (`D_KL(q || u_{nz})` and `within_B1` split — fails `c5_null_separation`):**
  - $C_7$ ($M=121, 401, 1333, 4424$): `full_nz = 0.339174, 0.234288, 0.171663, 0.123168`; `b0 = 0.285621, 0.185688, 0.137017, 0.098719`; `within_B1 = 0.047776, 0.040903, 0.032147, 0.023955`.
  - $C_5$ ($M=25, 55, 125, 279$): `full_nz = 0.152622, 0.082924, 0.056365, 0.033567`; `b0 = 0.137201, 0.069430, 0.047715, 0.027442`; `within_B1 = 0.015421, 0.011562, 0.008650, 0.005889`.
- **Higher-$d$ scaling of $r_I \ge 0$ increment ($C_7$, $M=\lfloor \vartheta^d \rfloor$):** `d=8 (14677): 1.874646e-4 (0.1647x)`, `d=9 (48696): 2.827565e-4 (0.5797x)`, driven by `[d-1,0,0,1], [d-2,0,2,0], [d-2,1,0,1]`.
- **Threshold sensitivity:** At $M=\lceil 3.26^d \rceil$ (`d=4..7`: `113, 369, 1201, 3914`), $\Delta D = 0.0$ everywhere (`min r_I >= +3.302`). At $M=\lceil 3.30^d \rceil$ (`119, 392, 1292, 4262`), $\Delta D = 0.0$ for `d=4..6` and `3.299e-6` at `d=7` (`min r_I = -2.894`).

### `killed`
- **Raw integer-$M$ edge-shell Gibbs KL (incl. `p3_w23` extension):** Killed by Gate v8 `c5_null_separation` (`0.152622..0.033567` full band, `0.015421..0.005889` within $B_{\ge 1}$ on tight $C_5 @ \sqrt{5}$).
- **Pure 3-point $S_3$-coupled Gibbs KL increment ($\mathcal{T}_3(q) \ge \sigma_3$):** Killed by exponential slackness ($\mathcal{T}_3(q^*)/\sigma_3 = 7.56\times \to 56.97\times$ on $C_7$, `0.0` increment at all $d=4..7$, confirming Bucket 22).
- **Combined null-separated increment ($\Delta D$ with $r_I \ge 0$ and $\mathcal{T}_3 \ge \sigma_3$):** Killed by Gate v8 `species1.beats_local_decay.{d5,d6,d7}` (`0.0, 8.05e-5, 1.80e-4` vs `(3/7)^d`), and the nonzero $d=6,7$ residual is purely degree-2 Delsarte/Schrijver (Buckets 10 and 25).

---

## 3. Files & Reproduction

- `manifest.json` — Gate v8 manifest (Buckets `[10, 21, 22, 25, 35]`)
- `evaluate.py` — standalone Species 1 evaluator (pure `numpy`/`scipy`/`decimal`, no `cvxpy`)
- `gate_result.json` — exact Gate v8 output (`passed: false`, exit `2`)
- `script.py` / `output.json` — full diagnostic suite (Variants A/D, brute-force `7^4`/`5^4`, `CLARABEL` cross-checks, `d=4..9` scaling, $\rho$-sensitivity)
- `submission.json` — tournament submission record

```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w27"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$DIR/script.py" > "$DIR/output.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py --manifest "$DIR/manifest.json" --json-out "$DIR/gate_result.json"
```
