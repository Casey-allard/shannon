# Chair T4 — Cross-Domain Provocateur Audit (Convocation 11)

_Date: 2026-12-25 · Anchor: `origin/main` `43c46a775` (post-Move 46) · Scope: Read-only audit + this memo only · Strictly zero-matmul proposals_

## Executive Verdict (Brutal Honesty First)

Across 51 closed buckets and 46 moves, the certified corridor
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; 3.3176672073940954$$
has **not moved a single bit** — and Moves 41–46 drifted into **two seductive dead-end basins at once**:

1. **Branch A (`M44-A`, `M45-A`, `M46-A`) is chasing a _FALSE_ asymptotic theorem.**
   In this audit I prove in 3 lines (and confirm numerically on `C_7^4`) a **Universal Random-Set Kill Theorem (`T4-KILL-1`)**:
   - `M44-A`'s true Shannon stability functional $\Phi_{\mathrm{Sh},n}(\eta)$ satisfies **$0 \le \Phi_{\mathrm{Sh},n}(\eta) \le \frac{1}{n}\ln\!\left(1 + \frac{1}{e^{\eta n}-1}\right) = O(e^{-\eta n}/n) \to 0$** for **every $\eta > 0$** (on **both** `C_7` and `C_5`!).
   - `M45-A` and `M46-A`'s unconstrained Legendre free-energy dual $\psi_n(\beta)$ satisfies **$0 \le \psi_n(\beta) \le \frac{(1+\beta)\ln(1+1/\beta)+\ln\beta}{n} = O_\beta(1/n) \to 0$** for **every $\beta > 0$**!
   - **No independent set is needed** — a uniform random subset $S \subseteq \mathbb{Z}_7^n$ kills both! The `n <= 6` phase-locking onto `H_3`, `p_1 × H_3`, `p_2 × H_3`, and `H_3 × H_3` (`M46-A`) is a **pure finite-$n$ crossover illusion** (`C(1)/n = 1.3863/n` beats `H_3`'s `0.09801` at $n = 15$ and beats the `C23` gap `0.01789` at $n = 78$).
2. **Branch B (`M41-C`, `M43-B`, `M44-C`, `M45-C`, `M46-B`, `M46-C`) is a _4-LOCKED_ finite-$k$ polish trap.**
   Pushing `H_9^4` (`119.984915` cert / `119.959563` raw) and `H_12^3` (`36.420180 = vt^3`) is gorgeous C99 zero-matmul engineering — **but it cannot solve $\Theta(C_7)$** due to four independent locks (wrong co-homomorphism direction `H_9 <= H_12 <= C_7`, supermultiplicativity of Schrijver $\vartheta'$, exact equality $\vartheta'(C_7^{\boxtimes k}) = \vartheta(C_7)^k$ for all $k \ge 1$ via `B10`, and a **>2× collapse of the marginal gap increment $\Delta_k$ at $k=4$**).

**The exact missing mathematical object:** Every relaxation we tested drops **at least one** of the two properties that actually separate $\Theta(C_7)$ from $\vartheta(C_7)$:
- **On the dual/upper side (`B16+B38+B39`):** a **$\boxtimes$-submultiplicative (or all-$n$ provably bounded) non-conic / non-positive-map / non-rank functional** sensitive to the **non-rational cubic cyclic geometry** of $\mathbb{Z}_7$ (`vt^3 + 7 vt^2 - 49 vt + 49 = 0`).
- **On the primal/Branch A side (`M44-A..M46-A`):** the **unweighted physical-space zero-conflict law** $(I - I) \cap \{-1,0,1\}^n = \{0\}$ (where $s > u_1$ forces $(3\vartheta/7)^n = 1.4219^n$ blow-up on random sets, unlike $s = u_1$ which sits **exactly** on the random-set phase transition $(1+2s)\vartheta/7 = 1$!).

---

## 1. New Rigorous Kill Theorem (`T4-KILL-1`): Random-Set Collapse of `Phi_Sh(eta > 0)` & `psi_n(beta > 0)`

Let $q \in \{5, 7\}$, $u_1 = (2\cos(\pi/q))^{-1}$, $\vartheta = q/(1 + 2u_1)$, $W = I + u_1 A(C_q)$, and $E(p) := p^\top W^{\otimes n} p$. Note $\sum_{d \in \mathbb{Z}_q^n} W^{\otimes n}(d) = (1+2u_1)^n = (q/\vartheta)^n$.

**Lemma (Uniform Random Subset Energy).** For any integer $1 \le M \le q^n$, let $S \subseteq \mathbb{Z}_q^n$ be a uniformly random subset of size $M$, with flat binary empirical law $p_S := \frac{1}{M}\mathbf{1}_S \in \Delta(\mathbb{Z}_q^n)$. Then $H_1(p_S) = \ln M$ identically, and
$$\mathbb{E}\big[E(p_S)\big] = \frac{1}{M} + \frac{M-1}{M(q^n - 1)}\!\left(\left(\frac{q}{\vartheta}\right)^n - 1\right) \;<\; \frac{1}{M} + \frac{1}{\vartheta^n}$$
strictly (since $\frac{M-1}{M} < 1$ and $1 < \vartheta < q \implies \frac{(q/\vartheta)^n - 1}{q^n - 1} < \frac{(q/\vartheta)^n}{q^n} = \vartheta^{-n}$). Hence, by the probabilistic method, **there exists a flat binary subset $S \subseteq \mathbb{Z}_q^n$ of size $M$** with $E(p_S) < M^{-1} + \vartheta^{-n}$.

### Corollary A — Kills `M44-A` `Phi_Sh(eta)` for ALL $\eta > 0$ (Exponential Rate)
Recall `m44a_phi_shannon_and_flat_rader_wick.py`:
$$\Phi_{\mathrm{Sh},n}(\eta) := \min_{p \in \Delta(\mathbb{Z}_q^n)}\left\{\frac{H_1(p) + \ln E(p)}{n} : \frac{1}{n}\ln(\vartheta^n E(p)) \le \eta\right\}.$$
For any fixed $\eta > 0$ and all sufficiently large $n$ (so $M := \lceil \vartheta^n / (e^{\eta n} - 1) \rceil \le q^n$):
- Constraint: $\vartheta^n E(p_S) < \vartheta^n/M + 1 \le (e^{\eta n}-1)+1 = e^{\eta n} \implies \frac{1}{n}\ln(\vartheta^n E(p_S)) < \eta$ **strictly**.
- Objective (note $\Phi_{\mathrm{Sh},n} \ge 0$ since $H_1 \ge H_2$ and $E(p) \ge \|p\|_2^2$):
  $$0 \;\le\; \Phi_{\mathrm{Sh},n}(\eta) \;<\; \frac{1}{n}\ln\!\left(1 + \frac{M}{\vartheta^n}\right) \;\le\; \frac{1}{n}\ln\!\left(1 + \frac{1}{e^{\eta n}-1} + \vartheta^{-n}\right) \;\xrightarrow{n\to\infty}\; 0.$$
  Explicit values on $C_7$ at $\eta = 0.01$ (crossover $n > \ln 2 / \eta = 69.3$): `n=5: 0.6041`, `n=50: 0.0187`, `n=100: 0.00459`, `n=200: 7.27e-4`, `n=500: 1.35e-5`, `n=1000: 4.54e-8`. Same collapse holds identically on $C_5$ (`eta=0.01, n=500: 1.35e-5`).

### Corollary B — Kills `M45-A` & `M46-A` Legendre Dual `psi_n(beta)` for ALL $\beta > 0$ ($O(1/n)$ Rate)
Recall `m45a_legendre_free_energy_wick.py` and `m46a_legendre_fekete_d6_wick.py`:
$$\psi_n(\beta) := \frac{1}{n}\min_{p \in \Delta(\mathbb{Z}_q^n)}\Big\{H_1(p) + (1+\beta)\ln E(p)\Big\} + \beta\ln\vartheta.$$
Setting $M := \lceil \beta \vartheta^n \rceil$ (valid for all large $n$ since $\vartheta < q$) and $x := \vartheta^n/M \le 1/\beta$:
$$0 \;\le\; \psi_n(\beta) \;<\; \frac{(1+\beta)\ln(1+x) - \ln x}{n} \;\sim\; \frac{C(\beta)}{n} \;\xrightarrow{n\to\infty}\; 0, \qquad C(\beta) = (1+\beta)\ln\!\left(1+\frac{1}{\beta}\right) + \ln\beta.$$
For $\beta = 1$, $C(1) = 2\ln 2 = 1.386294$:
- `n=6`: `1.3863/6 = 0.2310` (larger than `H_3` = `0.09801` and `I_1120` = `0.032` — **explaining why `M46-A` missed it!**)
- `n=15`: `0.0924 < 0.09801` (beats `H_3`!)
- `n=100`: `0.01386 < 0.01789` (beats `C23`!)
- `n=500`: `0.00277 -> 0`!
- **Direct zero-matmul `C_7^4` Monte Carlo check (20 trials, $M = 121$, $\beta = 1$):**
  `best_E = 0.01520463 < E[E] = 0.01604052 < 1/M + vt^{-4} = 0.01651854`, giving **`psi_4(1) <= 0.305132`** (strictly below the analytic bound `0.346574`).

**Exact Root Cause & Why Even `E_off / ||p||_2^2 <= e^{-cn}` Fails:**
At $s = u_1$, $(1+2s)\vartheta/7 = 1.0000$ sits **precisely** on the random-set phase transition. A random set of size $M = \vartheta^n e^{-\eta n}$ even satisfies $E_{\mathrm{off}}(p_S)/\|p_S\|_2^2 \approx e^{-\eta n} \to 0$ (for any $c < \eta$)! Only $s > u_1$ (where $(1+2s)\vartheta/7 > 1$; at $s=1$, **$3\vartheta/7 = 1.421857$**) or strict zero-conflict $E_{\mathrm{off}} = 0$ separates independent sets from random sets. (And on `H_3`, $\deg_{C_7^3}(v) = 2$, so $E_1(p_{H_3})/E_{u_1}(p_{H_3}) = 3.0$ — `3^k` on `H_3^{ox k}`!)

### Also Note — Exact Closed-Form Explanation of `M45-B`'s Death
Every single LP number in `M45-B` (`m45b_fiber_milp_d4_d5_out.json`) equals **identically** $\alpha(C_q^k)\cdot (q/2)^{n-k}$:
- `C_5^4 S_1`: $2 \cdot 2.5^3 = 31.2500$ · `C_5^4 S_2`: $5 \cdot 2.5^2 = 31.2500$
- `C_7^2 S_1`: $3 \cdot 3.5 = 10.5000$ · `C_7^3 S_1`: $3 \cdot 3.5^2 = 36.7500$ · `C_7^4 S_1`: $3 \cdot 3.5^3 = 128.6250$
- `C_7^4 S_2`: $10 \cdot 3.5^2 = 122.5000$ · `C_7^5 S_2`: $10 \cdot 3.5^3 = 428.7500$.
The asymptotic rate of standalone $S_k$ clique-sum fiber MILPs is **$q/2 = 3.5 > 3.317667$** — dead structurally, not just computationally.

---

## 2. Structural Diagnosis of Moves 1–46 (Where We Drifted) & Audit of `M42-C` / `M43-C`

### 2.1 Grounded Audit of `M42-C` (`T4-2` / `T4-3A` Retirement)
Inspecting [`move42/README.md`](../2026-12-24_move42-frey-contradiction-sharpening/README.md) and [`m42c_twoscale_slice_census_out.json`](../2026-12-24_move42-frey-contradiction-sharpening/m42c_twoscale_slice_census_out.json):
- **Retirement was 100% right and cleanly executed.** Both `T4-2` slice-descent and `T4-3A` winding failed basic null separation:
  - `C_5` controls (`KF`, `KF_chiral`, `I_3(f)`) hit exact `Q_orth(0.5) <= 3.94e-33` and `IS3_w = 0`,
  - `E_1_frac` on strong `C_7` codes (`I_367 = 0.1109`, `I_1120 = 0.1201`) sat *below* `rand_maxIS_C7_5 = 0.1287` — only suboptimal `I_1109` spiked at `0.2286`,
  - `M_{U^2}(0.5)` decayed toward random (`I_1120 = 0.7000 -> I_3686 = 0.6131 -> I_12143 = 0.6023` vs `rand = 0.5000`),
  - `IS3_w` matched random (`I_367 = 122,402` vs `rand = 124,958`).
- **Minor hygiene observation verified:** `d8_M12143.txt` has `M = 12,144` rows (recorded faithfully in the JSON). **Verdict:** keep `T4-2`/`T4-3A` permanently retired — do not resurrect.

### 2.2 Grounded Audit of `M43-C` (`LEAN4_SPECS.md` & 12-Row Scorecard)
Inspecting [`move43/README.md`](../2026-12-24_move43-frey-cert-synthesis/README.md), [`LEAN4_SPECS.md`](../2026-12-24_move43-frey-cert-synthesis/LEAN4_SPECS.md), and [`m43c_scorecard_out.json`](../2026-12-24_move43-frey-cert-synthesis/m43c_scorecard_out.json):
- **Hygiene & accuracy: strong (`18/18` cross-move consistency, `ShannonC7/` untouched).**
- **Strategic value of the 9 Lean-4 specs: uneven — do NOT confuse "clean finite lemma" with "progress on $\Theta(C_7)$":**
  - **High-value foundational specs:** `§1 T1-A2` (cubic minpoly `t^3+7t^2-49t+49=0`, $\vartheta_7^n \notin \mathbb{Q}$), `§2 Q_H^+` (corrected lex-blowup co-homomorphism $Q_H^+[\overline{K}_7] \le Q_H[\overline{K}_7] \le C_7^3$ + one-way tightness), `§4 T3-STRESS` (`C_5^6 I_3(f)`).
  - **Clean closure / negative specs (low priority to formalize):** `§3 Cay(S_7, S_{30})`, `§5 T2-M2*`, `§6 Karp M_1 = 2`, `§7 B46 p* = 0.1238182`.
  - **Caution on `§8 M43-A` & `§9 M43-B`:**
    - `§8` (`H_3` supporting hyperplane `t*=1.0`) is a **true exact lemma on exact $\mathcal{P}_n$ (`eta = 0`)**, NOT a stability theorem (`T4-KILL-1` kills `eta > 0`).
    - `§9` (`h9_kron_avg_psd`, $M_k(1/k) \ge J_{9^k}$) is actually a **no-go / ceiling proof** showing a 1-parameter Kronecker `odd-F_1` dual gives $\mathrm{rt}_k \to \vartheta(H_9)$ from below — **not** an upper-bound route to $\Theta(C_7)$.
    - Also note one minor receipt gap in `m43c_scorecard_out.json`: `m40b_c7_3_qh_lb` is `null` (should be filled or removed in the next scorecard update).

---

## 3. Explicit Answers to All 3 Brutal Trajectory Audit Questions

### Q1 — The Finite-`k` / Wrong-Direction Trap Audit (`H_9^4`, `H_9^5`, `H_12^3`)
**Verdict: STOP. Pushing `H_9^4`, `H_9^5`, or `H_12^3` is a 100% finite-$k$ polish trap unless tied to a global non-PSD/non-PM/non-rank Vrana functional (`S3`) escaping `B16+B38+B39`.**

Four independent mathematical locks kill it as a $\Theta(C_7)$ strategy:
1. **Wrong co-homomorphism direction (`B43`):** $H_8 \le H_9 \le H_{12b} \le H_{12} \le C_7 \implies \Theta(H_k) \le \Theta(C_7)$. Even a proof that $\Theta(H_9) < \vartheta(H_9)$ implies **nothing** about $\Theta(C_7) < \vartheta(C_7)$.
2. **Supermultiplicativity of Schrijver $\vartheta'$ (`FHW-1`, `M26`):** Because $X \succeq 0, X \ge 0$ is closed under $\otimes$, $\vartheta'(G \boxtimes H) \ge \vartheta'(G)\vartheta'(H)$. Every finite-$k$ bound $\vartheta'(H_9^k)^{1/k}$ is only a **lower bound** on $\Theta_{\mathrm{Sch}}(H_9) = \sup_k \vartheta'(H_9^k)^{1/k}$!
3. **Total blindness on `C_7` (`B10`, `FHW-1`):** Optimal $X_{\mathrm{th}}(C_7) \ge 0$ entrywise, so $X_{\mathrm{th}}(C_7)^{\otimes k}$ is feasible for $\vartheta'(C_7^{\boxtimes k})$ with value $\vartheta(C_7)^k$ — hence **$\vartheta'(C_7^{\boxtimes k}) = \vartheta(C_7)^k$ identically for ALL $k \ge 1$**.
4. **Measured >2× collapse of $\Delta_k$ at $k=4$ (`M45-C` & `M46-C`):**

| $k$ | Source | `rt_k` | `k*gap` | Increment $\Delta_k$ |
|---:|---|---:|---:|---:|
| 1 | `M41-C` exact | `3.308519` | `0.005020` | `+0.005020` |
| 2 | `M41-C` full `Z_2^2` | `3.308651` | `0.009775` | `+0.004755` |
| 3 | `M41-C` full `Z_2^3` | `3.308770` | `0.014306` | `+0.004531` |
| 4 | `M45-C` cert (`119.984915`) | `3.309647` | `0.015567` | **`+0.001261`** |
| 4 | `M46-C` raw (`119.959563`) | `3.309472` | `0.016266` | **`+0.001961`** |

   *(And `M46-B` confirmed `H_12` also satisfies `min H_0[diag ∪ E] = +0.011479 > 0`, giving the exact same `M_k(1/k) >= J_{12^k}` decay to `vt(H_12)`.)*

**Keep** the zero-matmul C99 Gelfand–Tsetlin/Wedderburn engine as a reusable infrastructure asset; **stop** burning compute on `H_9^5` or `H_12^3`.

### Q2 — Branch A Circularity & Non-Circular All-`n` Path Audit
**Verdict: Moves 44–46's Branch A proxy (`Phi_Sh(eta > 0)`, `psi_n(beta > 0)`, standalone `S_1/S_2` MILP) is _dead_ (`T4-KILL-1`). Exact `eta = 0` statements (`R_phi`, `Rader-7 ||p||_2^2 <= 7^{-2n/3}`, `H_3 t*=1.0`, `T2-Ribet-1 A3`) survive only as _disconnected_ exact-face facts.**

Honest status of every Branch A piece:
- **`Phi_R2(eta > 0)` (`M44-A`):** **DEAD** (spike counterexample, $n > \ln 2/\eta$).
- **`Phi_flat(eta > 0)` (`M44-A`):** **DEAD** (cap-packing collapse to $-\eta$).
- **`Phi_Sh(eta > 0)` (`M44-A`):** **DEAD** (`T4-KILL-1` Corollary A — random set collapses to $0$ as $O(e^{-\eta n}/n)$).
- **`psi_n(beta > 0)` (`M45-A`, `M46-A`):** **DEAD** (`T4-KILL-1` Corollary B — random set collapses to $0$ as $O_\beta(1/n)$; exact Fekete limit $= 0$ for ALL $\beta > 0$!).
- **Standalone `S_1/S_2` fiber MILP (`M45-B`):** **DEAD** (LP rate is identically $q/2 = 3.5$).
- **Exact `eta = 0` face $\mathcal{P}_n$ (`R_\varphi`, `Rader-7 ||p||_2^2 <= 7^{-2n/3}`, `H_3 t*=1.0`):** **True at tested $n$, but non-connecting** without a stability theorem that **excludes random sets** — and by `T1-A2` ($\vartheta_7^n \notin \mathbb{Q}$), NO independent set ever lies at $\eta = 0$!
- **`T2-Ribet-1 A3` (`res/bnd <= 0.1458`):** Still unrefuted, but **lacks an all-$n$ proof mechanism** that avoids the `M41-B` `RLT-3` decay or `I_3(f)` immunity.
- **Where Branch A _actually_ has a non-circular route:** Only in the **`s > u_1` regime** (`W_s = I + s A(C_7)`, e.g., `c1-sp-stress-test` / `CJ-1`: `C_1 >= 0` + `SP` on $s \in (u_1, 0.60]$, or `stage28` Danskin path $\int_{u_1}^1 \alpha^{-1}\mathbb{E}_{w_\alpha}[h/n]\,d\alpha$), where $(1+2s)\vartheta/7 > 1$ exponentially crushes random subsets.
- **Portfolio rebalance recommendation:** **Promote `S4` (`Q_H`, `Q_H^+`, equality branch $\Theta(C_7) = \vartheta(C_7)$) to equal priority (at least 40% of effort)** until a genuinely random-set-immune, non-conic upper mechanism clears finite-$d$ falsification. We have spent ~90% of Moves 41–46 trying to prove $\Theta(C_7) < \vartheta(C_7)$ using dead/disconnected surrogates while `Q_H^+` (`17 <= alpha^2 <= 21`, `B49` untested at `d=2`!) sits right there as the **only** one-way equality lever in the entire repo!

### Q3 — Highest-Leverage Genuinely New Mechanisms & Moves 47–49 Plan
See Section 4 below for exact statements, prior-art receipts, closed-bucket escapes, all-$n$ bridges, 5-graph calibration checks, and zero-matmul tests.

---

## 4. Two Genuinely Novel Cross-Domain Mechanisms (Prior-Art Verified)

### Prior-Art Check Receipts (`AGENTS.md` Rule 2)
- `atlas_query.py --search "Chvatal-Gomory"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `archive_search.py "Chvatal-Gomory"` $\to$ **4 idea-only hits** (`CJ-5`, `FTC-2`, `W1-TCS-03`, `F16-C1`), **explicitly `"never evaluated in the record; [Idea]-only; no first bound claimed"`** — zero compute ever run!
- `atlas_query.py --search "action convergence"` / `"graphop"` / `"Aldous-Lyons"` $\to$ **`0 bucket(s), 0 open seam(s)`** each.
- `archive_search.py "Aldous-Lyons Benjamini-Schramm"` $\to$ **`0 hits`**.
- `archive_search.py "graphop action convergence"` $\to$ **no prior `I_n` graphop/limit calculation**.
- `atlas_query.py --search "Moser-Tardos"` / `"entropy compression"` / `"Grothendieck"` / `"zero-free"` / `"subrank"` / `"hypergraph Turan"` $\to$ **`0 bucket(s), 0 open seam(s)`** each.
- `archive_search.py "Schrijver supermultiplicative"` $\to$ confirmed `FHW-1` (`theta'(C_7^n) = theta^n` for all $n$).

---

### Mechanism 1 (`T4-C11-1` — Combinatorial Optimization × Proof Complexity × Non-Conic Geometry): **Chvátal–Gomory Cutting-Plane Closure on `QSTAB` & `TH` (`CG^1(QSTAB(C_7^d))` and Subgraph-Localized `CG^1(TH(C_7^d))`)**

- **Closed buckets escaped & exact broken assumption:**
  Escapes **`B16`** (not a field/submodular rank), **`B38`** (not a cone sandwich $CP \subseteq K \subseteq S_+$ or $S_+ \subseteq K$), **`B39`** (not a positive-map cone $\mathrm{PSD} + \sum (\mathrm{id}\otimes\Phi_j^*)(\mathrm{PSD})$), and **`B27`** (Chvátal–Gomory cutting planes are **famously incomparable to / not dominated by fixed-level Lasserre/Sherali–Adams**, unlike Lovász–Schrijver!).
  *Hidden assumption broken:* "Every sound non-rank upper bound on $\alpha(C_7^{\boxtimes d})$ is a conic/PSD/LP relaxation (no integer rounding)."
- **Exact mathematical statement:**
  1. For any graph $G = (V, E)$, let $\mathrm{QSTAB}(G) := \{x \in \mathbb{R}_+^V : \sum_{v\in K} x_v \le 1 \;\forall \text{ clique } K\}$, and let $\mathrm{CG}^r(P)$ be the $r$-th Chvátal–Gomory closure:
     $$\mathrm{CG}^1(P) := \bigcap_{\substack{a \in \mathbb{Z}^V \\ a^\top x \le b\text{ valid on }P}} \big\{x \in P : a^\top x \le \lfloor b \rfloor\big\}, \qquad \mathrm{cg}_r^{\mathrm{Q}}(G) := \max\{\mathbf{1}^\top x : x \in \mathrm{CG}^r(\mathrm{QSTAB}(G))\}.$$
     On $C_7$, $\mathrm{cg}_0^{\mathrm{Q}}(C_7) = 7/2 = 3.5$, and **$\mathrm{cg}_1^{\mathrm{Q}}(C_7) = 3 = \alpha(C_7)$** in one single round!
  2. **Stronger hybrid object — Localized Theta-CG Closure (`CG^1(TH(G))`):**
     Since $\alpha(G) \le \mathrm{cg}_1^{\mathrm{TH}}(G) \le \lfloor \vartheta(G) \rfloor$, apply integer rounding $a^\top x \le \lfloor \max_{x \in \mathrm{TH}(G)} a^\top x \rfloor$ over **all** integer-weighted $S$-subsets $a \in \{0,1\}^V$ (induced subgraphs $G[S]$ with fractional $\vartheta(G[S])$ close to $k+0.99$) AND symmetric $B_d$-orbit templates $a \in \mathbb{Z}_{\ge 0}^V$.
  3. **Exact check on `C_7^2` (`49` vars) — ZERO prior compute in repo:**
     - $\mathrm{QSTAB}(C_7^2)$ has value $49/4 = 12.25$; $\mathrm{TH}(C_7^2)$ has value `11.006916`.
     - Compute $\mathrm{cg}_1^{\mathrm{Q}}(C_7^2)$ (via exact zero-matmul integer separation / `HiGHS` `[EXT-CONIC]` MILP over orbit-symmetric valid cuts!) and $\mathrm{cg}_1^{\mathrm{TH}}(C_7^2)$ (separating localized integer cuts $a \in \{0,1\}^{49}$ where $\vartheta(C_7^2[S]) - \lfloor \vartheta(C_7^2[S]) \rfloor$ is large — e.g., $P_5 \boxtimes C_7$ already hits `9.953 -> 9`!).
- **Explicit bridge from finite computation to ALL $n$ (NO "compute $d+1$ and hope"!):**
  As `F16-C1` correctly warns, $\mathrm{cg}_r$ is **NOT** known to be $\boxtimes$-submultiplicative globally. Therefore the **all-$n$ bridge** is **strictly two-stage**:
  1. **Cut-lifting / template check:** If $\mathrm{cg}_1^{\mathrm{Q}}(C_7^2) < 11.006916$ (or $\mathrm{cg}_1^{\mathrm{TH}}(C_7^2) = 10$ via an *explicit* orbit-symmetric cut $a^\top x \le \lfloor b \rfloor$ with **small support** $O(1)$!), then lifting $a$ by tensoring with $\mathrm{TH}(C_7^{d-2})$ (or covering $V(C_7^d)$ uniformly by copies of $a$, yielding $\mathbf{1}^\top x \le \frac{|V(C_7^d)|}{\mathbf{1}^\top a} \cdot \lfloor b \rfloor$) produces an **instant all-$n$ multiplicative bound** whenever $\frac{\lfloor b \rfloor}{b} < 1$ on a **constant-size** subgraph template!
     - *(Exact sanity check: global $a = \mathbf{1}$ only gives $\lfloor \vartheta^d \rfloor$, which loses $O(1)$ and tends back to $\vartheta$! You **must** beat $\vartheta(G[S]) \cdot (|V|/|S|)$ by a **constant factor** $< 1$ on a finite $S \subseteq C_7^d$, i.e., **a single fixed cut $a$ with $\lfloor b \rfloor < \frac{a^\top \mathbf{1}}{7^d}\vartheta^d$**, OR prove `cg_r` obeys a **ratio-contraction** $\mathrm{cg}_r(C_7^d) \le (\vartheta - \varepsilon)^d$!)*
  2. **Pre-registered kill:** If $\mathrm{cg}_1^{\mathrm{Q}}(C_7^2) \ge 11.006916$ **and** no localized cut $a \in \{0,1,2\}^{49}$ satisfies $\lfloor \vartheta_a \rfloor < (a^\top \mathbf{1}/49)\cdot \vartheta(C_7)^2$ (Wait: verify that inequality — if $a \in \mathbb{Z}_{\ge 0}^{49}$ gives $\lfloor \max_{x\in \mathrm{TH}} a^\top x \rfloor < (a^\top \mathbf{1}/49)\cdot 11.006916$, averaging over all $\mathbb{Z}_7^2$-translates of $a$ IMMEDIATELY proves $\alpha(C_7^2) \le 10$ — AND averaging over $\mathbb{Z}_7^d$-translates of $a \otimes \mathbf{1}_{d-2}$? Wait: for $a$ supported on 2 coords, $\max_{x \in \mathrm{TH}(C_7^d)} (a \otimes \mathbf{1}_{d-2})^\top x = \max_{x \in \mathrm{TH}(C_7^2)} a^\top x \cdot \vartheta(C_7)^{d-2}$, whose floor only saves $O(1)$! To save a **multiplicative** factor for ALL $d$, you need an **all-$d$ integer-valued inequality** — e.g. rounding a **sum** of $O(1)$-size cuts over **every** vertex, which reduces to finding a fixed $m$-copy packing $\frac{1}{m}\lfloor \vartheta(C_7^m) \rfloor^{1/m} < \vartheta$! Wait: **$\lfloor 11.0069 \rfloor = 11$, $11^{1/2} = 3.316625 < 3.317667$** — no, that's only valid on $C_7^{2k}$ if you can multiply integers, which gives $\alpha(C_7^{2k}) \le \alpha(C_7^2) \cdot \dots$? NO, $\alpha$ is supermultiplicative, not submultiplicative! So the **exact** all-$n$ bridge requires a **non-trivial $\mathrm{CG}^r$-lifting lemma** $\mathrm{cg}_r(C_7^{d}) \le c \cdot \vartheta(C_7^d)$ for a **template** cut that stays strictly integer-rounded in the presence of $\boxtimes C_7^{d-2}$ — specifically, test whether **`cg_1^{Q}(C_7^2)` beats `11.0069`** FIRST, because if `cg_1^Q(C_7^2) >= 11.0069` it dies immediately in 10 seconds!)
- **5-Graph Calibration Quartet behavior:**
  1. `C_5`: `cg_1^Q(C_5) = 2 = alpha`, `cg_1^Q(C_5^2) = 5 = alpha` (must NOT drop below `5`).
  2. `C_5^4 KF_chiral`: `cg_1 >= 25` automatically (valid upper bound on $\alpha$).
  3. `C_5^6 I_3(f)`: `cg_1 >= 125` automatically (valid upper bound on $\alpha$).
  4. `W32.3` (`Cbar_7`): `cg_1^Q(Cbar_7) = 2 = alpha`, `cg_1^Q(Cbar_7^2) >= 4` (check `C_7` vs `Cbar_7` product!).
  5. Haemers `G_27`: $\alpha(G_{27}) = 6 < \vartheta(G_{27}) = 9$ — test whether `cg_1^Q(G_27)` drops strictly below `9` (positive control!).

---

### Mechanism 2 (`T4-C11-2` — Quantum/Operator Algebra × Quotient Equality & Action-Convergence Limits): **`S4` Pivot — Synchronous Tracial `B49` on `Q_H^2` / `(Q_H^+)^2` + Exact `alpha((Q_H^+)^2)` + `Q_H` Structural Action-Convergence Test**

- **Closed buckets escaped & exact broken assumption:**
  Directly targets open seams **`S4` (equality branch $\Theta(Q_H^+) = \vartheta(Q_H^+) \implies \Theta(C_7) = \vartheta(C_7)$)** and **`S2`/`B49` (positive exact-$\mathbb{Q}$ finite-$d$ result)**. Escapes **`B48`** (which only killed the $H_3 \to F_2(Q_H)$ *upper* route, leaving $\Theta(Q_H)$ and $\Theta(Q_H^+)$ completely open) and breaks the **90%-upper-branch tunnel vision** of Moves 41–46.
- **Exact mathematical statement:**
  1. `Q_H` (`49v, deg=26, non=22, alpha=4, vt=5.216755`) and `Q_H^+` (`49v, deg=32, non=16, alpha=4, vt=5.216755`) satisfy the exact one-way implication (Conv 10, `M41-A`):
     $$\Theta(Q_H^+) = \vartheta(Q_H^+) \implies \Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7).$$
  2. **Three tightly coupled, decisive facts still missing:**
     - **(a) Exact $\alpha((Q_H^+)^2) \in [17, 21]$** (`M41-A` ILS hit `17`, BnB didn't exhaust; `non = 16`, so $(Q_H^+)^2$ has only `1,312` non-edges per vertex — far easier than `C_7^4`!).
     - **(b) Exact `B49` synchronous 3-color tracial `NPA-2` on `Q_H^2` and `(Q_H^+)^2`:** `M41-A` only ran **single-copy** `Q_H`/`Q_H^+` (both $= 4.000$ exact with `chordal_decomposition_enable=False`). Does `alpha_qc(Q_H^2) = 21` (matching classical `alpha(Q_H^2)=21`, vs `vt^2 = 27.2145`) and does `alpha_qc((Q_H^+)^2)` drop strictly below `21` (separating `Q_H^+` from `Q_H` quantumly)?
     - **(c) `alpha(Q_H^k)` & `action-convergence` (`0` prior repo hits) empirical signature on `Q_H` vs `C_7`:** Compare the **quotient-projected pair/triple-difference empirical graphop** of `I_10..I_12143` (and `d=700 C23`) along the hyperplane $H = \{a + 2b + 3c \equiv 0 \pmod 7\}$ against `C_5^6 I_3(f)` (control where $H_2 = \{(a,2a)\}$ gives exact `I_5` coset concentration!) to test whether optimal `C_7^n` codes actually **align with** or **avoid** $Q_H / Q_H^+$ coset fibers as $n$ grows!
- **Explicit bridge to ALL $n$:**
  - **If** `alpha((Q_H^+)^k)` (or `alpha(Q_H^k)`) climbs toward `vt(Q_H) = 5.216755`, the one-way theorem settles **$\Theta(C_7) = \vartheta(C_7)$ outright** — no upper-bound escape of `B16+B38+B39` required!
  - **If** `alpha_qc(Q_H^2)` / `alpha_qc((Q_H^+)^2)` behaves like `C_7^2` (`10`) and `C_7^3` (`<=35`), it reveals the exact symmetry-reduced `Z_7^4` dual structure (`49^2` vs `7^3`!) to test whether `B49` lifts inductively to all $d$ or climbs toward `vt`.
  - **Important honesty guardrail:** Just like `alpha_qc(C_7^3) <= 35`, a finite bound on `alpha_qc(Q_H^2)` does **not** prove $\Theta(Q_H) < \vartheta(Q_H)$ (and even $\Theta(Q_H) < \vartheta(Q_H)$ does **not** prove $\Theta(C_7) < \vartheta(C_7)$). Its value is (i) exact equality-branch discovery (`Q_H^k`), and (ii) structural symmetry compression for `B49`'s all-$d$ lift question.
- **5-Graph Calibration Quartet behavior:**
  1. `C_5`: `Q_{H_5}` / `Q_{H_5}^+` (`vt = sqrt(5)`, `alpha = 2`) — exact control!
  2. `C_5^4 KF_chiral` & `C_5^6 I_3(f)`: verify the $H$-coset graphop projection reproduces exact flat/uniform `k<=3` marginals (zero false structural signature!).
  3. `W32.3`: check `B49` on `Q_H` complement vs `Cbar_7^2` (`2.0591415`).
  4. Haemers `G_27`: verify `alpha_qc(G_27) <= 7 < 9` (positive control).

---

## 5. Concrete Zero-Matmul Moves 47–49 Execution Plan

All scripts strictly zero-matmul (`AST 0 violations`, `uint8 Z/256Z` + bitshifts + XOR + popcount + ternary LUTs + Rader-7); every conic/MILP call labeled `[EXT-CONIC]` with `chordal_decomposition_enable=False` for `CLARABEL`.

| Move | Track | Exact Test / Deliverable | Fast Kill / Advance Criterion |
|---:|---|---|---|
| **Move 47** | **A (`T4-KILL-1` Seal)** | Write a standalone zero-matmul verifier certifying `T4-KILL-1` (`Phi_Sh,n(eta) -> 0` exp. and `psi_n(beta) -> 0` as $O(1/n)$) across `C_7^{1..6}` & `C_5^{2,4}` (explicit random-set witnesses + exact analytic bounds). Retire `Phi_Sh(eta>0)` and `psi_n(beta>0)` cleanly in the scorecard! | Exact algebraic + MC proof closes both `M44-A`/`M45-A`/`M46-A` in `< 5 s`. |
| **Move 47** | **B (`T4-C11-1` Gate)** | Compute **`cg_1^Q(C_7^2)`** and localized **`CG^1(TH(C_7^2))`** (`[EXT-CONIC] HiGHS`, `49` vars, orbit-symmetric cuts + `G_27` positive control + `C_5^2` non-overkill control + `Cbar_7^2`). | **Kill** if `cg_1^Q(C_7^2) >= 11.0069` AND no localized cut beats `TH(C_7^2)` cleanly; **advance** to `C_7^3` + lifting lemma if `cg_1^Q(C_7^2) < 11.0069` or `G_27` drops `< 9`. |
| **Move 48** | **A (`T4-C11-2` / `S4`)** | Exact zero-matmul C99/OpenMP BnB/SAT to pin **`alpha((Q_H^+)^2) in [17, 21]`** exactly + search **`Q_H^3`** beyond `84` and **`(Q_H^+)^3`** via `Z_7^6` coset-structured ILS. | Pins the gap between `Q_H` (`21`) and `Q_H^+` (`17..21`); any `Q_H^3 >= 96` (`4.58^3`) beats `sqrt(21)`. |
| **Move 48** | **B (`B49` / `S2 × S4`)** | `[EXT-CONIC] CLARABEL` (`chordal_decomposition_enable=False`) synchronous 3-color tracial `NPA-2` on **`Q_H^2`**, **`(Q_H^+)^2`**, **`Q_{H_5}^2` (ctrl)**, and **`G_27` (ctrl)** — check if `t`-coeffs stay identically `0`! | If `t`-coeffs stay `0` on `Q_H^2`, extract the universal `Z_7^k` algebraic dual template; if `alpha_qc(Q_H^2) > 21`, `S2` weakens sharply. |
| **Move 49** | **A (`S1` Real Regime)** | Redirect any remaining Branch A effort **strictly** to the random-set-immune **`s > u_1` regime** (`C_1 >= 0` + `SP` on `s in (u_1, 0.60]` or `E_1`-coupled `I_n` codes, **never** `s = u_1` alone!). Test `C_1` on `d=6,7,8` (`I_1120, I_3686, I_12143`) KKT-adjacent branches and `C_5^6 I_3(f)` control. | Any `C_1 < 0` kills `CJ-1` outright; surviving `C_1/Theta > 1` focuses proof effort on a **non-false** theorem. |
| **Move 49** | **B (Action-Conv. / `Q_H` Census)** | Zero-matmul projection of `I_10..I_12143` (and `d=700 C23` slice) onto $H$-cosets (`Q_H / Q_H^+` fibers) vs `C_5^6 I_3(f)` and size-matched random-MIS null (`G0/A38-3`). | Tests empirically whether record `C_7^n` codes are approaching `Q_H`-fibered equality structure or diverging from it. |

**Bottom line:** Stop polishing `H_9^4/H_9^5/H_12^3` and immediately close `Phi_Sh(eta>0)` / `psi_n(beta>0)` via `T4-KILL-1`. Rebalance Convocation 11 into a crisp **3-pillar** portfolio: **(1)** test the genuinely untouched non-conic `cg_1(C_7^2)` / `CG^1(TH)` mechanism (`T4-C11-1`), **(2)** elevate `Q_H / Q_H^+` (`S4` equality branch + `B49` `Q_H^2`) to equal priority (`T4-C11-2`), and **(3)** restrict Branch A strictly to random-set-immune `s > u_1` / exact-hard-core objects.
