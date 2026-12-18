# Cycle 22 Target D (`@inventor-sift`): Recursive Polymatroid Closure of $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge \frac{89}{8} > \vartheta_7^2$

- **Script:** [verify_cycle22_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/sift/verify_cycle22_sift.py) (`30.36s`, exit `0`, zero warnings, `gate_harness=FULL_PASS (1.839s)`)
- **Results:** [cycle22_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle22/sift/cycle22_sift_results.json) (`max_coder_cross_check_err = 0.0`)
- **Gate Verdict:** `G1=PASS`, `G2=PASS` (`(10.75, 11.006916)` window closed across all $\mathbb{F}, k \ge 1$), `G3=PASS`, `G4=FAIL` (`3.258839 <= Theta(C_7) <= 3.317667`)

---

## 1. Theorem S22.1 — Closed-Form 4-Line Proof that $\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge \frac{89}{8} = 11.125 > \vartheta(C_7)^2$ ($\forall \mathbb{F}, \forall k \ge 1$)

Let $(U_v, W_v)_{v \in V(C_7^{\boxtimes 2})}$ be **any** normalized $k$-blowup matrix representation ($U_v W_v^T = I_k$, $U_u W_v^T = 0$ for non-edges $u \not\sim v$) of total rank $rk$ over **any** field $\mathbb{F}$. On $K_4 = \{0,1\} \times \{0,1\} = \{0, 1, 7, 8\} \subset V(C_7^{\boxtimes 2})$:

1. **Top edge $\{0,1\}$:** $u(\{0\}) + u(\{1\}) - u(\{0,1\}) + w(H_{43}^{(01)}) \le r$, where $H_{43}^{(01)} = B(0) \cup B(1)$ (`43` vtx). Inside $H_{43}^{(01)}$, `Thm A21.2` at `[2, 9]` has verified explicit independent sets of size `9` and `10` (`w >= 10.5`).
2. **Bottom edge $\{7,8\}$:** $u(\{7\}) + u(\{8\}) - u(\{7,8\}) + w(H_{43}^{(78)}) \le r$, where $H_{43}^{(78)} = B(7) \cup B(8)$ (`43` vtx), `[2, 9]` gives `cap=9, cup=10` (`w >= 10.5`).
3. **$K_4$-join $\{0,1\} \cup \{7,8\}$:** $u(\{0,1\}) + u(\{7,8\}) - u(K_4) + w(H_{41}) \le r$, where $H_{41} = B(0,1) \cup B(7,8) = V \setminus (\{0,1\} \times \{6,0,1,2\})$ (`41` vtx). Inside $H_{41}$, `[24, 25]` gives verified explicit independent sets of size `9` and `10` (`w(H_{41}) >= 10.5`).
4. **$K_4$-ortho:** $u(K_4) + w(B(K_4)) \le r$, where $|B(K_4)| = 33$ has $\alpha = 9$ (`w(B(K_4)) >= 9`).

Summing (1)–(4) telescopes $u(\{0,1\}), u(\{7,8\}), u(K_4)$ to zero:
$$4r \ge 4 + w(H_{43}^{(01)}) + w(H_{43}^{(78)}) + w(H_{41}) + w(B(K_4)) \ge 4 + 10.5 + 10.5 + 10.5 + 9 = 44.5 \implies \mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge \frac{89}{8} = \mathbf{11.125} > 11.006916.$$

- **Immediate `k=2` Closure:** $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}[K_2]) \ge \lceil 2 \cdot 89/8 \rceil = \mathbf{23}$ over **every** field $\mathbb{F}$ (`R = 22` UNSAT unconditionally, settling the Cycle 21 open question).
- **All-Orbit Recursive Pair-Polymatroid + Ingleton LP (`solve_recursive_cycle_sq_lp`):**
  - `C7_sq`: base `10.818182` (`7862` rows) $\to$ recursive (`23` orbits) **`11.125000` (`7889` rows, `realization_max_viol = 0.0` on `U7_14`)**. Notice `#688`'s `797/72 = 11.069444 <= 11.125`.
  - `C5_sq`: base `5.250000` (`5679` rows) $\to$ recursive (`19` orbits) **`5.812500 = 93/16 <= 6.25` (`5660` rows, `realization_max_viol = 0.0` on BOTH `U5_8` [$k=1$] and `U5 x U5` [$k=4, r/k=6.25$])**.

---

## 2. Theorem S22.2 — Ironclad Calibrations & Universal Subspace Audit

| Graph / Check | $N$ | LP LB | Realization / Calibration Verification |
|---|---:|---:|---|
| `C5` | 5 | `2.500000` | Exact $2^5$ LP (`420` rows), matches Probe 1 (`2.5`) |
| `C7` | 7 | `3.500000` | Exact $2^7$ LP (`3052` rows), matches Probe 1 (`3.5`) |
| `C7_compl` | 7 | `2.333333` | Exact $2^7$ LP (`7/3`, `2436` rows) |
| `Haemers27` | 27 | `6.000000` ($\le 7.0$) | $\mathbb{F}_2$ rank-7 `(Uh, Wh)` **`realization_max_viol = 0.0`** |
| `H27_b0_16` / `H27_b01_24` | 16 / 24 | `5.0` / `6.0` | Restricted `Uh[vs], Wh[vs]` ranks `6` / `7`, **`realization_max_viol = 0.0`** |
| `K(7,3)` | 35 | `15.000000` | Exact (`= alpha = theta`) |
| Subspace Audit (`120` trials/field) | — | `0.0` viol | Ingleton ($\mathbb{F}_2, \mathbb{F}_3, \mathbb{R}$) & $t=4$ tree cuts ($\mathbb{R}$): **`max_viol = 0.0`** |

---

## 3. Theorem S22.3 — Recursive Disjoint-Fiber + $K_4$-Telescoping on `C7 x Paley(37, 41)`

Combining weighted independent-column $C_7$-fiber lower bounds ($\mathcal{H}_f^{\mathbb{F}}(C_7 \boxtimes I_c) = 3.5c$) with `alpha_lb` inside the symmetric $K_4$-telescoping masks (`B0|B1`, `B2|B3`, `B01|B23`, `B0123`):

| Product | $N$ | $K_4$ | Terms `(fiber, alpha -> best)` | Certified $\mathcal{H}_f^{\mathbb{F}}$ LB |
|---|---:|---|---|---:|
| `C7 x Paley(37)` | 259 | `[25, 26, 29, 36]` | `(14.0, 12 -> 14.0)`, `(14.0, 12 -> 14.0)`, `(14.0, 13 -> 14.0)`, `(12.5, 13 -> 13.0)` | **`14.750000` (`59/4 > 14.0`)** |
| `C7 x Paley(41)` | 287 | `[0, 1, 41, 42]` | `(17.5, 14 -> 17.5)`, `(17.5, 13 -> 17.5)`, `(16.5, 12 -> 16.5)`, `(14.5, 13 -> 14.5)` | **`17.500000` (`35/2 > 15.0` Probe 1)** |

---

## 4. Calibrations & Cross-Pollination Bridge (`M22-S1`)

- **Cross-Check vs `#682`:** `C5`, `C7`, `Haemers27`, `C5_sq_base`, `C7_sq_base` match Probe 1 with **`max_coder_cross_check_err = 0.0`**; calibrations `C5=2, C5_sq=5, C5^4_lin25=25, C5^6_lin125=125, C7=3, C7_compl=2, C7_sq=10`, Alon (1998) single-target soundness, `Rule #1`, and `gate_harness.py = FULL_PASS (1.839s)` verified.
- **Cross-Pollination Bridge (`M22-S1` -> `@inventor-algebra`, `@inventor-banach`, `@inventor-packing`):**
  1. `Thm S22.1` + `Thm A22.1` retire `C7_sq[K_k]` blowup Haemers lower bounds completely (`>= 89/8 > theta_7^2`, `C7_sq[K_2] >= 23`). By `Thm P21.1`, this also boosts `C7_cube` (`343`) to `>= 3 * 89/8 = 267/8 = 33.375` (`> 797/24`), and `Thm S22.3` lifts `H_f^F(C7 x Paley(37))` past `14.0` to `14.75`.
  2. Next frontier for `sift`: apply recursive $K_4$/pair-polymatroid + fiber bounds directly to strong powers $G^{\boxtimes n}$ **non-clique** independence structures (or `C7 x H_{41}^*`, `#686`) and high-power additive/sifting energy on `C7_cube` / `C7^4` rather than 2-copy clique-blowups.
