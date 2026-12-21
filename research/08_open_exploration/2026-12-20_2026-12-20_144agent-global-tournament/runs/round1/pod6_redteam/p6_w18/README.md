# `p6_w18` — Species 2 Audit Protocol: Haemers `G_27` Positive Control

**Pod:** `pod6_redteam` | **Role:** Audit protocol / adversarial benchmark (`is_candidate: false`)  
**Protocol version:** `p6_w18-g27-audit-v1` (paired with frozen Gate `2026-12-20-v7`)

## Why This Protocol Exists

The frozen tournament gate ([verify_candidate.py](../../../checks/verify_candidate.py), version `2026-12-20-v7`) checks 14 small graphs (`Kbar_2..4`, `P3`, `C4`, `P6`, `C9`, `Pet`, `C5`, `C7`, `Cbar7`, `C5_sq`, `C7_sq`, `C7_x_Cbar7`), and does **not** include Haemers' graph $G_{27} = \overline{\mathrm{Schl\ddot{a}fli}} = \mathrm{SRG}(27, 10, 1, 5)$.  
Any genuine Species 2 upper-bound functional claiming $\phi(C_7) < \vartheta(C_7)$ can be audited here for whether it detects the known strict gap
$$\Theta(G_{27}) \le 7 < 9 = \vartheta(G_{27})$$
(which by complement duality on the 27-vertex diagonal of $G_{27} \boxtimes \overline{G_{27}}$ forces $\phi(\overline{G_{27}}) \ge 27/7 \approx 3.857143 > 3 = \vartheta(\overline{G_{27}})$), without collapsing on validity, strong-product submultiplicativity, complement duality, or co-homomorphism monotonicity.

## Run

```bash
# Full positive-control benchmark & exact certificate verification (~0.6s)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json

# Audit any external Species 2 candidate JSON table (containing G27, Schlafli, G27_x_Schlafli + v7 keys)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --audit-json <candidate_values.json>
```

---

## 1. What Is Proved (Exact Integer / Rational Arithmetic & Exhaustive Search)

All checks below are executed and asserted in [script.py](script.py) with captured records in [output.json](output.json):

- **SRG parameters:** $G_{27} = \mathrm{SRG}(27, 10, 1, 5)$ and $\overline{G_{27}} = \mathrm{Schl\ddot{a}fli} = \mathrm{SRG}(27, 16, 10, 8)$ verified exactly.
- **Exact independence numbers (branch-and-bound + zero-conflict check):**
  - $\alpha(G_{27}) = 6$ (witness `[0, 1, 2, 3, 4, 5]`).
  - $\alpha(\mathrm{Schl\ddot{a}fli}) = \omega(G_{27}) = 3$ (witness `[0, 7, 12]`).
  - Diagonal of $G_{27} \boxtimes \mathrm{Schl\ddot{a}fli}$ is an independent set of size $27$ (verified).
- **Exact $\vartheta = \vartheta' = \vartheta^+$ collapse (Buckets 3 & 10) via rational primal-dual matrix identities:**
  - $G_{27}$: $X^* = \frac{1}{54}(2I + A_{\mathrm{Schl}})$ satisfies $(2I + A_{\mathrm{Schl}})^2 = 6(2I + A_{\mathrm{Schl}}) + 8J$, $\mathbf{1}$-eigenvalue $18$ (so PSD with spectrum $18^1, 6^6, 0^{20}$), $\mathrm{Tr}(X^*) = 1$, $X^*_{ij} = 0$ on edges, $X^* \ge 0$ entrywise, and $\sum X^* = 9$. Dual $B = 9I - J + \frac{9}{5}A_{G_{27}}$ satisfies $(5B)^2 = 54(5B)$ (PSD) with $Y = \frac{9}{5}A_{G_{27}} \ge 0$ on edges. Hence $\vartheta(G_{27}) = \vartheta'(G_{27}) = \vartheta^+(G_{27}) = 9$.
  - $\mathrm{Schl\ddot{a}fli}$: $X_s^* = \frac{1}{135}(5I + A_{G_{27}})$ satisfies $(5I + A_{G_{27}})^2 = 6(5I + A_{G_{27}}) + 5J$, $\mathbf{1}$-eigenvalue $15$, $\mathrm{Tr} = 1$, $X_s^* = 0$ on edges, $X_s^* \ge 0$ entrywise, and $\sum X_s^* = 3$. Dual $B_s = 3I - J + \frac{3}{2}A_{\mathrm{Schl}}$ satisfies $(2B_s)^2 = 18(2B_s)$ (PSD) with $Y_s = \frac{3}{2}A_{\mathrm{Schl}} \ge 0$ on edges. Hence $\vartheta(\mathrm{Schl\ddot{a}fli}) = \vartheta'(\mathrm{Schl\ddot{a}fli}) = \vartheta^+(\mathrm{Schl\ddot{a}fli}) = 3$.
- **Exact Haemers fitting-matrix rank witnesses (Buckets 2 & 16):**
  - $H_{G_{27}} = I - A_{G_{27}}$ fits $G_{27}$, restricts to $I_6$ on the $\alpha=6$ witness, and has exact $\mathrm{rank}_{\mathbb{Q}} = 7$ (Fraction Gaussian elimination).
  - $H_{\mathrm{Schl}} = 2I + A_{\mathrm{Schl}}$ fits $\mathrm{Schl\ddot{a}fli}$ and has exact $\mathrm{rank}_{\mathbb{Q}} = 7$.
  - $H_{G_{27}} \otimes H_{\mathrm{Schl}}$ fits $G_{27} \boxtimes \mathrm{Schl\ddot{a}fli}$ (729 vertices), restricts to $2I_{27}$ on the diagonal independent set, and has exact $\mathrm{rank}_{\mathbb{Q}} = 7 \times 7 = 49$.
  - Finite-field ranks: $I + (p-1)A_{G_{27}}$ fits $G_{27}$ with exact rank $7$ over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{F}_{11}$; $2I + A_{\mathrm{Schl}}$ fits $\mathrm{Schl\ddot{a}fli}$ with exact rank $7$ over $\mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{F}_{11}$. (Over $\mathbb{F}_2$, $2I + A_{\mathrm{Schl}} \equiv A_{\mathrm{Schl}}$ has zero diagonal and does not fit, so the valid fitting matrix $I + A_{\mathrm{Schl}}$ was checked and has full rank $27$.)
- **Exact fractional clique covers (Bucket 1):**
  - $G_{27}$ has $45$ triangles, every vertex in exactly $5$ $\implies \bar{\chi}_f(G_{27}) = 9$ (matching $27/\omega(G_{27}) = 27/3$).
  - $\mathrm{Schl\ddot{a}fli}$ has $72$ copies of $K_6$, every vertex in exactly $16$ $\implies \bar{\chi}_f(\mathrm{Schl\ddot{a}fli}) = 9/2 = 4.5$ (matching $27/\omega(\mathrm{Schl\ddot{a}fli}) = 27/6$).
- **Verified embeddings connecting $G_{27}$ / $\mathrm{Schl\ddot{a}fli}$ to the Gate-v7 poset:**
  - Complement homomorphisms: $C_5 \le G_{27}$, $C_7 \le G_{27}$, $\overline{C_7} \le G_{27}$, $C_9 \le G_{27}$, $\mathrm{Pet} \le G_{27}$, $C_5 \le \mathrm{Schl\ddot{a}fli}$, $\overline{C_7} \le \mathrm{Schl\ddot{a}fli}$.
  - Induced subgraphs: $C_5 \subseteq G_{27}$, $C_5 \subseteq \mathrm{Schl\ddot{a}fli}$, $\mathrm{Pet} \subseteq G_{27}$.

## 2. What Is Only Numerical

- **Dual-solver SDP cross-check** of $\vartheta$:
  - $G_{27}$: CLARABEL `9.000000092366`, SCS `9.000000000001` (`|diff| = 9.24e-08`).
  - $\mathrm{Schl\ddot{a}fli}$: CLARABEL `3.00000000136`, SCS `3.0` (`|diff| = 1.36e-09`).
- **Fractional Haemers upper-witness profile:** `baseline_haemers_frac_upper_witness` uses valid upper bounds $\mathcal{H}_f^{\mathbb{F}}(G_{27}) \le 7$ and $\mathcal{H}_f^{\mathbb{F}}(\mathrm{Schl\ddot{a}fli}) \in [27/7, 9/2]$ (we do not claim the exact interior value of $\mathcal{H}_f^{\mathbb{F}}$ on $G_{27}$ or $\mathrm{Schl\ddot{a}fli}$, only these valid certified bounds).

## 3. Benchmark Results (12/12 Expectations Matched)

| Profile | Category (Buckets) | Gate v7 | `G_27` Audit | Gap `< 9`? | `G_27` | `Schlafli` | Tier / Failure Mode |
| --- | --- | :---: | :---: | :---: | ---: | ---: | --- |
| `baseline_lovasz_theta` | Closed `[3]` | FAIL | FAIL | No | `9.0` | `3.0` | Fails `gate3` & `g27.haemers_gap_detected` |
| `baseline_schrijver_theta_prime` | Closed `[10]` | FAIL | FAIL | No | `9.0` | `3.0` | Fails `gate3` & `g27.haemers_gap_detected` |
| `baseline_szegedy_theta_plus` | Closed `[10]` | FAIL | FAIL | No | `9.0` | `3.0` | Fails `gate3` & `g27.haemers_gap_detected` |
| `baseline_fractional_clique_cover` | Closed `[1]` | FAIL | FAIL | No | `9.0` | `4.5` | Fails `gate3.C7` & `g27.haemers_gap_detected` |
| `baseline_haemers_rank_Q` | Closed `[2, 16]` | FAIL | **PASS** | Yes | `7.0` | `7.0` | `MATCHES_HAEMERS_7`; fails `gate3.C7` (`4.0`) |
| `baseline_haemers_frac_upper_witness` | Closed `[16]` | FAIL | **PASS** | Yes | `7.0` | `4.5` | `MATCHES_HAEMERS_7`; fails `gate3.C7` (`3.5`) |
| `spoof_oracle_g27_only` | Spoof `[3]` | FAIL | FAIL | Yes | `7.0` | `3.0` | Caught: submult, comp-duality (`21 < 27`), dual penalty |
| `spoof_uniform_rescale_7_9` | Spoof `[3]` | FAIL | FAIL | Yes | `7.0` | `2.3333` | Caught: alpha LB, product LB, submult, comp-duality |
| `spoof_submult_cheat` | Spoof `[2]` | FAIL | FAIL | Yes | `7.0` | `4.0` | Caught: `g27.submult.G27_x_Schlafli` (`29 > 28`) |
| `spoof_alpha_violation` | Spoof `[2]` | FAIL | FAIL | Yes | `5.9` | `5.0` | Caught: `g27.validity.alpha_lb` (`5.9 < 6`) |
| `spoof_v7_pass_blind_to_g27` | Spoof `[3]` | **PASS** | FAIL | No | `9.0` | `3.0` | **Proves orthogonality:** passes v7, caught by `G_27` |
| `control_synthetic_satisfiability` | Harness control | **PASS** | **PASS** | Yes | `7.0` | `3.9` | Synthetic only (not a candidate); confirms zero false rejections |

## 4. What Was Killed / Negative Controls

- **0/6 closed baselines** pass both Gate v7 and the `G_27` positive-control audit.
- **5/5 adversarial spoofs** are caught by exact validity, submultiplicativity, complement duality, or gap detection.
- `spoof_v7_pass_blind_to_g27` proves `G_27` catches a genuine blind spot not covered by Gate v7's 14-graph poset.
- `control_synthetic_satisfiability` is strictly a harness-satisfiability check, **not** a mathematical candidate.
