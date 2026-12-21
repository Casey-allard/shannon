# `r2_p4_w26` — Independent Verification of $P_3^{\boxtimes d}$ Local Lovász-Field $\Phi_I(x)$ Variance Collapse

**Status:** `computer-assisted (exact arithmetic)` — **Confirms Round-2 Exclusion 3**  
**Candidate:** `false` (`gate_passed: false`, verification/exclusion task)  
**Target threshold:** $\min |\Phi_I(x) - 1| \le 3.24 \times 10^{-7}$ by $d = 10$

---

## 1. Mathematical Setup

For an independent set $I \subseteq C_7^{\boxtimes d}$, the closed neighborhood of $x = 0$ is $N[0] = \{-1, 0, +1\}^d \cong P_3^{\boxtimes d}$. The single-vertex local Lovász field is
$$\Phi_I(0) = \sum_{u \in I \cap N[0]} \gamma^{w_H(u)} = \sum_{k=1}^d c_k \gamma^k \qquad (0 \notin I),$$
where $\gamma = \frac{1}{2\cos(\pi/7)} \approx 0.5549581320873712$ is the root in $(0, 1)$ of $t^3 - 2t^2 - t + 1 = 0$, $w_H(u) = |\{j : u_j \ne 0\}|$, and $c_k = |\{u \in S : w_H(u) = k\}|$ for $S = I \cap N[0] \subseteq P_3^{\boxtimes d} \setminus \{0\}$.

---

## 2. Results by Epistemic Tier

### Proved (written proof)
1. **Strict algebraic non-vanishing ($\Phi_I(x) \ne 1$ for all $d \ge 1, x \notin I$):** The Galois conjugate $\gamma_1 = \frac{1}{2\cos(3\pi/7)} \approx 2.246979603717467 > 1$ forces $\sigma_2(\Phi_I(0)) = \sum_{k=1}^d c_k \gamma_1^k \ge \gamma_1 > 1$ whenever $c \ne 0$ and $c_k \in \mathbb{Z}_{\ge 0}$, so $\Phi_I(0) - 1$ is a nonzero algebraic integer in $\mathbb{Z}[\gamma]$.
2. **Exact Kraft characterization of $P_3^{\boxtimes d} \setminus \{0\}$ histograms:** A vector $c \in \mathbb{Z}_{\ge 0}^d$ is realized by an independent set $S \subseteq P_3^{\boxtimes d} \setminus \{0\}$ if and only if $\sum_{k=1}^d c_k 2^{-k} \le 1$ (shadows $Q(u) = \{\sigma \in \{-1,+1\}^d : \sigma_j = u_j \text{ when } u_j \ne 0\}$ are disjoint iff $S$ is independent; dyadic subcube splitting realizes every Kraft-valid $c$).
3. **Maximality dichotomy:** $S$ is maximal inside $P_3^{\boxtimes d} \setminus \{0\}$ iff $\sum_{k=1}^d c_k 2^{-k} = 1$, which forces $\Phi_S(0) = \sum_{k=1}^d (c_k 2^{-k})(2\gamma)^k \ge 2\gamma \approx 1.109916264175$. However, inside $C_7^{\boxtimes d}$, any uncovered corner $\sigma \in \{-1,+1\}^d$ is blocked by $2\sigma \in \{-2,+2\}^d \subset \mathbb{Z}_7^d \setminus N[0]$ without altering $I \cap N[0] = S$ or $\Phi_I(0)$. Hence single-vertex $P_3^{\boxtimes d}$ neighborhoods impose no variance floor on $C_7^{\boxtimes d}$.

### Exact arithmetic (`computer-assisted (exact arithmetic)`, zero-float certification)
Pure `Fraction` bisection encloses all three real roots of $t^3 - 2t^2 - t + 1 = 0$ to width $< 3.6 \times 10^{-43}$ (`g0`: `7.17e-44`, `g1 > 1`: `3.59e-43`, `g2 < 0`: `1.79e-43`). Every witness below is verified (a) in exact $\mathbb{Z}[\gamma]$ coordinates with exact integer norm $N_{K/\mathbb{Q}}(\Phi - 1) \in \{\pm 1\}$, (b) via pure `Fraction` interval bounds on $|\Phi - 1|$, (c) as an explicit zero-conflict independent set $S \subseteq P_3^{\boxtimes d} \setminus \{0\}$ (pairwise $O(|S|^2)$ check), and (d) as a zero-conflict $C_7^{\boxtimes d}$ external-blocker extension $I = S \cup \{2\sigma : \sigma \text{ uncovered}\}$ (exact Python big-int bitmask check, $0 \notin I$, $I \cap N[0] = S$, all $2^d$ corners blocked).

| $d$ | Method | Histogram $c$ | $\|S\|$ | Kraft | $\mathbb{Z}[\gamma]$ coeff of $\Phi-1$ | $N_{K/\mathbb{Q}}$ | Sign | $|\Phi-1|$ (exact interval) |
|---:|---|---|---:|---|---|---:|:---:|---|
| 1 | `exact_pruned_dp` | `(2,)` | 2 | 2/2 | `(-1, 2, 0)` | -1 | `+` | `1.0991626417474239e-01` |
| 2 | `exact_pruned_dp` | `(0, 3)` | 3 | 3/4 | `(-1, 0, 3)` | -1 | `-` | `7.6064414890287604e-02` |
| 3 | `exact_pruned_dp` | `(0, 1, 4)` | 5 | 6/8 | `(-5, 4, 9)` | +1 | `-` | `8.3607163213780603e-03` |
| 4 | `exact_pruned_dp` | `(0, 2, 0, 4)` | 6 | 12/16 | `(-9, 4, 22)` | -1 | `-` | `4.6398475126243665e-03` |
| 5 | `exact_pruned_dp` | `(0, 0, 0, 0, 19)` | 19 | 19/32 | `(-96, 57, 209)` | -1 | `+` | `1.2595829012115886e-04` |
| 6 | `exact_pruned_dp` | `(0, 0, 0, 5, 0, 18)` | 23 | 38/64 | `(-209, 113, 475)` | +1 | `+` | `6.9901577406557497e-05` |
| 7 | `exact_pruned_dp` | `(0, 0, 1, 1, 6, 6, 15)` | 29 | 75/128 | `(-475, 266, 1063)` | -1 | `+` | `3.8792448827503935e-05` |
| 8 | `highs_milp_scale_1000` | `(0, 0, 0, 0, 9, 2, 0, 52)` | 63 | 132/256 | `(-2980, 1651, 6701)` | -1 | `-` | `5.3170225853379443e-06` |
| 9 | `highs_milp_scale_1000` | `(0, 0, 1, 1, 0, 2, 16, 3, 78)` | 101 | 260/512 | `(-10422, 5791, 23405)` | +1 | `-` | `5.8442725911307716e-07` |
| **10** | `highs_milp_scale_1` | **`(0, 0, 0, 0, 0, 0, 17, 0, 23, 220)`** | **260** | **402/1024** | **`(-65584, 36388, 147381)`** | **+1** | **`+`** | **`8.0103551853839637e-08`** |
| 10 (lift) | $\gamma(\Phi_9-1)$ | `(0, 0, 0, 0, 0, 0, 0, 73, 41, 50)` | 164 | 424/1024 | `(-23405, 12983, 52601)` | -1 | `-` | `3.2433266005833538e-07` |

- The exact `d = 10` witness beats the `3.24e-7` exclusion threshold by factor `0.2472x` (`8.0103551853839637e-08 <= 3.24e-7`, exact `Fraction` comparison, interval width `1.43e-38`).
- Lifting the `d = 9` witness by $\gamma$ reproduces `3.2433266005833538e-07` (matching the cited `3.24e-7` exclusion figure).
- Exhaustive maximality check on `d = 1` (`1` maximal set) and `d = 2` (`7` maximal sets), plus `2000` random greedy maximal sets on `d = 3`, all have `0` non-Kraft-saturated sets and `min_phi = 1.109916264175 = 2*gamma`.

### Numerical caveats (not overclaimed)
- `d = 1..7` witnesses are globally optimal via `exact_pruned_dp`.
- `d = 8` (`milp_status: {"above": 0, "below": 0}`, `scale=1000`), `d = 9` (`{"above": 1, "below": 0}`, `scale=1000`; `above` hit `time_limit`), and `d = 10` (`{"above": 0, "below": 0}`, `scale=1`) are **exact verified witnesses** proving upper bounds on $\min |\Phi_I(0) - 1|$. Because HiGHS's default primal feasibility tolerance is `1e-7`, the `d = 10` result is **not** claimed as the global minimum over all Kraft-valid histograms — only that the true minimum satisfies $\min |\Phi_I(0) - 1| \le 8.0103551853839637 \times 10^{-8} < 3.24 \times 10^{-7}$.

### Killed / Excluded
- Single-vertex $P_3^{\boxtimes d}$ local Lovász-field $\Phi_I(x)$ variance-floor mechanism (**Round-2 Exclusion 3 confirmed**).

---

## 3. Reproducibility

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w26/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w26/output.json
```

Runtime: `34.89 s`, exit code `0`, zero warnings, zero `__pycache__` artifacts.

## 4. Files
- `script.py` — standalone exact verifier (stdlib + numpy/scipy)
- `output.json` — captured deterministic JSON output
- `submission.json` — schema-matched submission metadata
- `README.md` — this report
