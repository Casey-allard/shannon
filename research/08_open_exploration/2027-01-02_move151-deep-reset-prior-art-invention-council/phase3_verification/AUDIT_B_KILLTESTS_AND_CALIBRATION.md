# Move 151 · Phase 3 · Chair 7 (`synthesizer-verifier`) — Audit B: Zero-Shared-Code Exact Receipts (`R1–R7`) and Kill-Tests (`KT-H1..KT-H4`)

**Author:** Chair 7 (`synthesizer-verifier`) · **Date:** 2027-01-02 · **Base:** HEAD `f78da16d7` (post-Move 150)  
**Target:** $\displaystyle \Theta(C_7) := \lim_{n\to\infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n\to\infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$.  
**Certified Corridor (UNCHANGED):**
$$3.258840066218353\;\text{[Lean 4]} \;<\; 3.2588407547461085\;\text{[d=700 C23]} \;<\; 3.258858884021\;\text{[Ocean]} \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = 3.3176672073940954\;\text{[Lean 4]}.$$
Both $\Theta(C_7) < \vartheta(C_7)$ (`Branch B`) and $\Theta(C_7) = \vartheta(C_7)$ (`Branch A`) remain **open**.

**Epistemic Tags (strictly enforced):** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`.  
**Execution Hygiene:** Every script in [`scripts/`](../scripts/) is 100% standalone (zero imports from Phase 1/2 scripts or Opus scratch files) and ran locally single-threaded under:
```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
```
with `highspy` `threads=1`, `CLARABEL` `max_threads=1`, dense `float64` matrices $N \le 500$, zero warnings, zero compiled binaries left on disk, and `scratch/` untouched. All structured JSON receipts live in [`data/`](../data/).

---

## 0. Executive Verdict Summary (`R1–R7` & `KT-H1..KT-H4`)

### 0.1 Exact Receipts `R1–R7` (`scripts/run_receipts_r1_r7.py`, `0.648s`)

| Receipt | Claim Checked | Status | Tag | Key Verified Numbers |
| :--- | :--- | :--- | :--- | :--- |
| **`R1`** | `Thm H1.1` on $F_7 / F_7^-$ + stress | **PASS** | `computer-assisted (exact)` | Exact margins: $\mathbb{F}_2\to\mathbf{-1}$, $\mathbb{F}_3,\mathbb{F}_5,\mathbb{F}_7,\mathbb{Q}\to\mathbf{0}$. `1,200` random/planted multi-dim configs per $p$: `min_margin = -1` (`83` neg) for $p=2$; **`min_margin = 0` (`0` neg)** for $p \in \{3, 5, 7\}$. |
| **`R2`** | `Thm H6.2` `T_MDS` box occupancy | **PASS** | `computer-assisted (exact)` | `(I_3, L=3)` (`dim=3, |C|=9`), `(I_3, L=4)` (`dim=4, |C|=27`), `(I_10, L=2)` (`dim=4, |C|=10`): all 3 zero-conflict independent, exhaustive **`max_box_occ == 1`** ($U_3 = \emptyset$). |
| **`R3`** | `Prop 2.1` Lovász 3D umbrella | **PASS** | `numerical` (exact formula) | $\max|v_x\cdot v_{x\pm 1}| = 5.27\times 10^{-16}$; $\mathrm{eig}(\sum P_x) = (3.3176672074,\, 1.8411663963,\, 1.8411663963)$; $n=1$ (`15×15`): `idem_err = 1.19e-16`, `op/λ_0 = 1.0000000000`; $n=2$ (`225×225`): `idem_err = 1.22e-15`, `op/λ_0^2 = 1.0000000000`. |
| **`R4`** | `Thm H5-2`, $n = 3$ 3-channel lift | **PASS** | `numerical` | $\max|A|$ on $(B_1\cup B_2\cup B_4)\setminus\{0\} = 1.77\times 10^{-14}$; $\|Kf-\mathbf{1}\|_\infty = 2.11\times 10^{-15}$; $\sum f^2 = 36.5172832692 = \vartheta_7^3$ (`err 0.0`); **`1 + D/M = 4.93121854`**, ratio `/(M/33) = 4.456252`. |
| **`R5`** | `Prop H4.1` `S_3` polynomial weight | **PASS** | `computer-assisted (exact)` | `S_3` (`10` words): `0` conflicts in $C_5^{\boxtimes 3}$; exact integer $w(S_3) = (M+1)^3 + 2M$ for $M \in \{1..10, 327, 359\}$; exact integer $w(S_3)^2 > (M^2+2M+2)^3 \iff M \ge 4$. |
| **`R6`** | `Prop H2.1` $K_{42} = C_7^{\boxtimes 2}\setminus\Delta_7$ | **PASS** | `computer-assisted (exact)` + `numerical` (SDP) | Exact `0` residual on all 49 rows in $\mathbb{Q}[u]/(u^3-2u^2-u+1)$; $14\sum p = 49-84u+28u^2 = \vartheta_7^2$; $p(u_1), p(u_2) > 0$; $\det M(u) = -98+56u+224u^2$ (`2.064846`, `1158.788342`); `CLARABEL` $\vartheta(K_{42}) = 11.00691583$ (`diff 1.28e-7`); `highspy` $\bar\chi_f(K_{42}) = 12.0$. |
| **`R7`** | Exact corridor 5th-power thresholds | **PASS** | `computer-assisted (exact)` | `Ocean^5 = 367.5596037686`, `C23^5 = 367.5493800750`, `Lean^5 = 367.5489917960`, `P_R` Ocean target `= 335.5596037686`. |

### 0.2 Phase 3 Kill-Test Verdicts (`KT-H1..KT-H4`)

| Kill-Test | Program | Live Phase 3 Verdict | What Was Decided (Exact vs. Numerical) | Post-Phase-3 Rank & Next Step |
| :--- | :--- | :--- | :--- | :--- |
| **`KT-H1`** | **H1: Crack 2A Lift Audit** | **SURVIVES (DIAGNOSTIC-STRENGTHENED)** | **`computer-assisted (exact)`:** Step 12's `S_21` ($n=4$) and `S_87` ($n=6$) supports have exact $\mathbb{Q}(\zeta_5)$ Farkas obstruction **`gcd N(y(0)) = 16 = 2^4`** — unconditionally **unliftable in EVERY char $\neq 2$**! `0/15,538` 1-freq extensions of `S_87` over $\mathbb{F}_{11}, \mathbb{F}_{31}$; `n=8 (365)` infeasible across $\mathbb{F}_{11,31,41,61}$. **New exact closure of `seat_omega` §1.5:** $\mathrm{minrk}_{\mathrm{circ}}^{\mathbb{F}_7}(\overline{C_7}^{*2}) = \mathbf{6}$ (drops from generic `7`, countering char-7 circulant rise). | **Rank #1 (Upper / Falsification):** Hand off `n=8` over $\mathbb{F}_{81}/\mathbb{F}_{2401}$ and full `2,401v` `n=4, r <= 19` over $\mathbb{F}_7$ & $\mathbb{F}_{29}/\mathbb{Q}$ to **`wick`**. |
| **`KT-H2`** | **H2: Gadget-Pair Fritz Boundary Derivation** | **SURVIVES (CLASS B = 0 HITS; CLASS A `G_43` OPEN FOR `wick`)** | **`computer-assisted (exact)` + `numerical`:** `K_42` block-circulant PSD PASS (`Y43 min_eig = -3.88e-8`); **`0` Class B hits** across 42 certified tight cores (`C_7^2`: 29 cores to `42v`; **`Q_H` is vertex-critical `49v`**; **`MELODY` has 12 tight `48v` cores**); **new Class A core `G_43`** (`13` $D_2$-orbits, `rk_orb = 9/13`, true-SDP `Phi_0.05 = 9.8211 < 10.0024`) escapes `Thm R12-Sym`! Mandatory `C_5` & `G_27` controls PASS. | **Rank #2 (Equality / Branch A):** Run `D_2 × D_2` symmetry-reduced true-SDP-face $\Phi_s(G_{43} \boxtimes G_{43})$ (`1,849v`) on **`wick`** (and test `MELODY_48` / non-proportional pairs). |
| **`KT-H3`** | **H3: Class U 4-Tensor Spectral Point** | **HALTED AT STEP 2 (FAILED `G_27` POSITIVE CONTROL)** | **`computer-assisted (exact)` (Gibbs dual) + `numerical` (KN):** Step 0 PASS (`W_4 = 1.754765`). Step 1 ($\overline{C_7}$): `0/5` $\theta$-slices killed (`best = 3.0000 >> 2.1099`). **Step 2 ($G_{27}$): `best_gibbs = 9.0000` (`g27_9K3_spread`); `Sym^4(U_7)` has `0`-dim clique-fitting space (`min_eig/max_eig = 9.44e-5`)**. Step 3 ($C_5$): PASS (`3.0 >= sqrt(5)`). Per `AUDIT_A §3.2`, **HALTED before Step 4 ($C_7^{\boxtimes 2}$)** as *failed positive control* (NOT impossibility). | **Parked / Conditional Rank #3 (Upper):** Do NOT touch $C_7^{\boxtimes 2}$ until an explicit non-circulant $g \in \mathrm{GL}_{27}^4$ + clique-fitting 4-tensor certifies $\zeta^\theta(g\cdot T) < 9.0$ on $G_{27}$. |
| **`KT-H4`** | **H4: Weighted-Pentagon Lower Prong (`P*/P_R`)** | **CLOSED AS NON-OCEAN ROUTE (STAGE 1 GATE FAILED)** | **`computer-assisted (exact)` + `numerical`:** Full `Thm D2` chain independently verified from raw `g710_verts.txt` (`G_710 = 32 K_1 + G_678`, `2,014` edges in `R -> P_R`). On $C_5[M,1,1,1,M]^{\boxtimes k}$, **`eta(M, k)` decays sharply with $M$** (`k=4`: `0.8256 -> 0.7524 -> 0.6947 -> 0.6357 -> 0.4250`, with certified MILP dual UBs proving **`eta(5,4) <= 0.8458`** and **`eta(10,4) <= 0.5179 << 0.948`**!) and **stalls at `0.8256`** for `M = 2` through `k = 4, 5, 6 >= 2M` (never beating `100` or `1,000`). Stage 2 NOT triggered. | **Closed as Ocean-breaking route** (preserve exact `Thm D2` verification + new `k=4` beats `294, 691, 1398, 15044` as weighted-$C_5$ archive data). |

---

## 1. Detailed Verification Ledger for `R1–R7`

Script: [`scripts/run_receipts_r1_r7.py`](../scripts/run_receipts_r1_r7.py) · Data: [`data/receipts_r1_r7.json`](../data/receipts_r1_r7.json) · Runtime: `0.648s`.

- **`R1` (`Thm H1.1`, `0.295s`):** Exact Gaussian elimination over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ and exact `Fraction` over $\mathbb{Q}$ confirms standard $F_7 / F_7^-$ margins `{-1, 0, 0, 0, 0}`. Across `1,200` multi-dimensional random/planted collinear subspace configurations per prime $p$:
  - $p = 2$: `min_margin = -1` (`83` negative instances out of `1,200`);
  - $p = 3, 5, 7$: **`min_margin = 0` (`0` violations across `3,600` trials)**.
- **`R2` (`Thm H6.2`, `<0.01s`):** Independently constructed `T_MDS(I_3, L=3)` (`dim=3, |C|=9`), `T_MDS(I_3, L=4)` (`dim=4, |C|=27`), and `T_MDS(I_10, L=2)` (`dim=4, |C|=10`). All pairs verified zero-conflict in $C_7^{\boxtimes (nL)}$, and exhaustive box-occupancy enumeration across all $nL$ axes confirms **`max_box_occ == 1`** on all three (`U_3 == empty`), certifying `Thm H6.2`'s permanent burial of `H6` ($\Theta_{\mathrm{lift}}(C_7) \equiv \Theta(C_7)$).
- **`R3` (`Prop 2.1`, `0.025s`):** Rebuilt Lovász's 3D umbrella $v_x \in \mathbb{R}^3$ (`max|v_x · v_{x±1}| = 5.27e-16`), verified $\mathrm{eig}(\sum P_x) = (\vartheta_7, (7-\vartheta_7)/2, (7-\vartheta_7)/2)$ to `< 1.5e-15`, and assembled $\mathbf{T}_P$ directly from $\sum_{x \in \mathbb{Z}_7^n} e^{2\pi i (k-l)\cdot x/7} P_x$ at $n = 1$ (`15×15`) and $n = 2$ (`225×225`):
  - $n = 1$: `herm_err = 1.05e-16`, `idem_err = 1.19e-16`, $\|\mathbf{T}_P \mathbf{D}_\lambda \mathbf{T}_P\|_{\mathrm{op}}/\lambda_0 = 1.0000000000$ (`err 4.4e-16`);
  - $n = 2$: `herm_err = 1.42e-16`, `idem_err = 1.22e-15`, $\|\mathbf{T}_P \mathbf{D}_\lambda \mathbf{T}_P\|_{\mathrm{op}}/\lambda_0^2 = 1.0000000000$ (`err 2.4e-15`).
- **`R4` (`Thm H5-2`, `0.002s`):** Built 3-prefix lift $f_{\mathrm{3ch}}$ on $\mathbb{F}_7^3$ (`343` points): $\max_{k \in (B_1\cup B_2\cup B_4)\setminus\{0\}} |A(k)| = 1.77\times 10^{-14}$, $\|Kf-\mathbf{1}\|_\infty = 2.11\times 10^{-15}$, $\sum f^2 = 36.5172832692 = \vartheta_7^3$ (`err 0.0`), $1 + D/M = 4.9312185430$, ratio `/(M/33) = 4.45625187`.
- **`R5` (`Prop H4.1`, `<0.01s`):** Verified `S_3` (`10` words) has `0` conflicts in $C_5^{\boxtimes 3}$; exact integer weights match $(M+1)^3 + 2M$ across all $M \in \{1..10, 327, 359\}$ (`M=327: 35,288,206 -> 328.002026`; `M=359: 46,656,718 -> 360.001847`), strictly beating $k = 2$ (`(M^2+2M+2)^{1/2}`) iff $M \ge 4$.
- **`R6` (`Prop H2.1`, `0.327s`):** In exact `Fraction` arithmetic over $\mathbb{Q}[u]/(u^3-2u^2-u+1)$, `K_{49}(u) x*(u) == 1` holds with **identically zero** polynomial residual on all `49` rows; $14(p_1+p_2+p_3) = 49 - 84u + 28u^2$ satisfies $(1+4u+4u^2)(49-84u+28u^2) = 49$ identically; $p(u_1) = (0.427016, 0.084576, 0.274616) > 0$, $p(u_2) = (0.040503, 0.062980, 0.012474) > 0$; $\det M_{K_{42}}(u) = -98 + 56u + 224u^2$ evaluates to `2.064846` ($u_1$) and `1158.788342` ($u_2$); independent `CLARABEL` gives $\vartheta(K_{42}) = 11.00691583$ (`diff 1.28e-7`); independent `highspy` gives $\bar\chi_f(K_{42}) = 12.000000$.
- **`R7` (Exact Thresholds, `<0.01s`):** Exact `Fraction` 5th powers: `Ocean^5 = 367.5596037686`, `C23^5 = 367.5493800750`, `Lean^5 = 367.5489917960`, `P_R` Ocean target `= 335.5596037686`.

---

## 2. `KT-H1` (Rank 1) — Decisive Crack 2A Lift Audit (`SURVIVES — DIAGNOSTIC-STRENGTHENED`)

Script: [`scripts/kt_h1_crack2a_lift.py`](../scripts/kt_h1_crack2a_lift.py) · Data: [`data/kt_h1_results.json`](../data/kt_h1_results.json) · Runtime: `64.65s`.

### 2.1 `KT-H1a` — Independent $\mathbb{F}_{16}$ Verification & Cross-Characteristic Lift Audit (`computer-assisted (exact)`)

Rebuilt $\mathbb{F}_{16} = \mathbb{F}_2[x]/(x^4+x+1)$ from scratch, reconstructed `n=4 (21)` and `n=6 (87)` via standalone 5-atom $\mathbb{F}_4$ basis exchange, loaded `c5_star8_f16_witness.json` (`n=8, 365`), and verified all three over $\mathbb{F}_{16}$ on **all $3^n$ points** (`81`, `729`, `6,561`: `F(0) = 1`, `0` off-zero violations).

| Witness (`|S|`) | $\bar\vartheta_7^n$ | $\mathbb{F}_{11}$ | $\mathbb{F}_{31}$ | $\mathbb{F}_{41}$ | $\mathbb{F}_{61}$ | $\mathbb{F}_{81}$ (char 3) | $\mathbb{F}_{2401}$ (char 7) | Exact $\mathbb{Q}(\zeta_5)$ `gcd N(y(0))` |
| :--- | ---: | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`n=4` (`S_21`, 21)** | `19.8180` | INFEAS (`21/22`) | INFEAS (`21/22`) | INFEAS (`21/22`) | INFEAS (`21/22`) | INFEAS (`21/22`) | INFEAS (`21/22`) | **`16 = 2^4`** (`4` exact certs) |
| **`n=6` (`S_87`, 87)** | `88.2249` | INFEAS (`87/88`) | INFEAS (`87/88`) | INFEAS (`87/88`) | INFEAS (`87/88`) | INFEAS (`87/88`) | INFEAS (`87/88`) | **`16 = 2^4`** (`3` exact certs) |
| **`n=8` (`S_365`, 365)** | `392.7550` | INFEAS (`365/366`) | INFEAS (`365/366`) | INFEAS (`365/366`) | INFEAS (`365/366`) | *(`wick`)* | *(`wick`)* | *(`wick`)* |

- **New Exact Obstruction Theorem (`computer-assisted (exact)`):** Multi-prime CRT + rational reconstruction + **100% exact `Fraction` verification in $\mathbb{Q}[\zeta_5]/(\Phi_5)$** (`0` residual on all `21` and `87` columns!) produced primitive $\mathbb{Z}[\zeta_5]$ Farkas certificates $y^\top V(S)_R = 0$ whose norms at $x = 0$ have **`gcd N(y(0)) = 16 = 2^4`** for BOTH `S_21` ($n=4$) and `S_87` ($n=6$). Because $\mathbb{Z}[\zeta_5]$ is a PID, this **unconditionally proves** that Step 12's `S_21` and `S_87` supports have **ZERO solutions $V(S) c = e_0$ over $\mathbb{Q}(\zeta_5)$ or over ANY field of odd characteristic $p \ge 3$** — they are pure characteristic-2 phenomena!
- **Exhaustive 1-Frequency Extension Scan (`n=6`, `S_87 ∪ {a}`, rank `<= 88 < 88.2249`):** Tested **all `15,538` remaining frequencies** of $\mathbb{Z}_5^6$ exhaustively via exact left-kernel membership: **`0 / 15,538` feasible** over $\mathbb{F}_{11}$ and **`0 / 15,538` feasible** over $\mathbb{F}_{31}$.

### 2.2 `KT-H1b` (Diagnostic Only) & `KT-H1c` (Exact Closure of `seat_omega` §1.5)

- **`KT-H1b` (Diagnostic only — zero asymptotic $\Theta(C_7)$ implication):** Restricting scalars $\mathbb{F}_{16} \to \mathbb{F}_2^4$ on Step 12's witness triggers `Thm H1.1` directly on the 2D 5-atom core (`F_4 -> F_2^2`, `F = T_+ + T_- = f_1 + f_2` char-2 collapse, **`margin = -2`**) and inside `S_21`'s 4-fold $\mathbb{F}_2$ rowspace span (**`margin = -4`**, `rk_nz = 80/84`).
- **`KT-H1c` — Exact Closure of `seat_omega` §1.5 (`computer-assisted (exact)`):**
  - On $\overline{C_7}^{*2}$ over $\mathbb{F}_7$ (char 7), transforming into the nilpotent local ring basis $\mathbb{F}_7[u,v]/(u^7, v^7)$ ($u = X-1, v = Y-1$):
    - `r <= 4`: exact necessary degree-bound linear system ($a + b \le r - 1$) is **INFEASIBLE** (`proved rk >= 5`);
    - `r = 5`: **exhaustive** enumeration of all $7^6 = 117{,}649$ solutions in $a + b \le 4$ yields **`min_actual_rank = 6`** (`proved rk >= 6`) and simultaneously produces an explicit 49-entry $\mathbb{Z}_7^2$-circulant vector $f \in \mathbb{F}_7^{49}$ (saved in `data/kt_h1_results.json`) verified directly on the full `49 × 49` matrix over $\mathbb{F}_7$ to have **exact rank `6`** (living in a non-monomial colength-6 ideal, since `0` monomial ideals of size 6 are feasible).
  - **Completed `seat_omega` §1.5 Table:** $\mathbb{F}_{29}, \mathbb{F}_{43}$: `(3, 7)` · $\mathbb{F}_8$ (char 2): `(3, 6)` · **$\mathbb{F}_7$ (char 7): `(3, 6)` [EXACT]**. Thus for circulants at $n = 2$, the ramified prime $p = 7$ causes rank to **drop** (`7 -> 6`), not rise (a sharp negative diagnostic for `seat_omega` Idea A's `p = 7` rise hypothesis at circulant $n=2$, though general non-circulant `n=4` remains open).
- **Explicit `wick` Handoff (`AUDIT_A §3.1`):** (1) Run `S_365` (`n=8`, `6561 × 365`) over $\mathbb{F}_{81}$ and $\mathbb{F}_{2401}$; (2) Run full-graph `2,401v` `n = 4, r <= 19` falsification search on $\overline{C_7}^{*4}$ over $\mathbb{F}_7$ and $\mathbb{F}_{29}/\mathbb{Q}$ (verifying all `2401 × 2401` entries, zero subgraph-only claims).

---

## 3. `KT-H3` (Rank 2) — Class U 4-Tensor Spectral Point (`HALTED AT STEP 2 — FAILED G_27 POSITIVE CONTROL`)

Script: [`scripts/kt_h3_classu_4tensor.py`](../scripts/kt_h3_classu_4tensor.py) · Data: [`data/kt_h3_results.json`](../data/kt_h3_results.json) · Runtime: `15.64s`.

Executed strictly in Opus 5.5 §3.2's halt-on-kill order using **concave max-entropy + exact rational Gibbs-dual upper bounds** (`+1e-11` safety guard on $\log_2$) paired with Riemannian Kempf–Ness lower-bound ascent $F^\theta_{\mathrm{KN}}$:

| Step | Graph / Target | Tested $\theta$-Slices & Families | Certified Gibbs-Dual Result | Kempf–Ness LB | Verdict |
| :--- | :--- | :--- | ---: | ---: | :--- |
| **Step 0** | `<3>_4`, `EPR_12`, `W_4`, `EPR_34` | Self-test (`unif` + `(0.45,0.45,0.05,0.05)`) | `3.000000`, `1.414214`, `1.754765`, `1.071773` | Matches exact to `<1e-6` | **PASS** |
| **Step 1** | **$\overline{C_7}$ (`Gate-1`, kill $\le 2.109916$)** | 5 $\theta$-slices × rank-3 subspaces (`U_lov`, `U_noncirc` $\to$ `0` clique-fitting), Family 1A (`Prop H3.1` rank-1 `d=2`), Family 1B (full 455 clique space + 25-step opt) | **`3.000000`** (`3_clique_cover`, all 5 $\theta$) | `2.998450..3.000000` | **`0/5` killed** (all 5 $\theta$ survive Gate-1) |
| **Step 2** | **$G_{27}$ (`Gate-3`, must beat `< 9.0`)** | `Sym^4(U_7)` (`0`-dim after non-edges + 20 non-triangles, `min_eig/max_eig = 9.44e-5`) + 10 non-circulant families (`9 K_3` spread, `(1,1,2,2)` EPR, `W_4`, rank-7 `ijjj`, signed 45-tri, random) × 5 $\theta$-slices | **`9.000000`** (`g27_9K3_spread`, all 5 $\theta$; all non-spread perturbations rise to `19.27..27.00`) | `9.000000` (`11.20..25.92` w/ non-spread) | **FAILED POSITIVE CONTROL — HALT!** |
| **Step 3** | **$C_5$ (`Gate-2`, BUG if `< 2.236068`)** | 3-clique cover + random clique-fitting × 5 $\theta$-slices | `3.000000` / `5.000000` | `>= 2.236068` | **PASS** (zero soundness bugs) |
| **Step 4** | **$C_7^{\boxtimes 2}$ (`< 11.006916`)** | — | — | — | **HALTED per `AUDIT_A §3.2`** |

- **Why `H3` halted cleanly:** On `G_27` (`SRG(27,10,1,5)`), we proved (`numerical` exact Gram check, `min_eig/max_eig = 9.44e-5`) that `Sym^4(col(I - A_{G27}))` contains **no** nonzero clique-fitting 4-tensor (the 1D nullspace surviving non-edges alone is $\mathrm{Sym}(M \otimes M)$, which fails non-triangle triples `(u,u,v,w)`), and every tested non-spread perturbation of the `9 K_3` spread increased flattening ranks (`9 -> 21..27`) and `F_kn` (`9.0 -> 11.2..25.9`). Per Opus 5.5 §3.2 Step 2, this is reported honestly as **`failed positive control`** (NOT an impossibility proof for `Class U`), halting Step 4 on $C_7^{\boxtimes 2}$ until a genuine `< 9.0` certified witness on $G_{27}$ is constructed.

---

## 4. `KT-H2` (Rank 3) — Gadget-Pair Fritz Boundary Derivation & Class B/A Sieve (`SURVIVES — CLASS B = 0; CLASS A G_43 TO WICK`)

Script: [`scripts/kt_h2_gadget_pair_bd.py`](../scripts/kt_h2_gadget_pair_bd.py) · Data: [`data/kt_h2_results.json`](../data/kt_h2_results.json) · Runtime: `897.84s`.

### 4.1 Stage 1 — Exact `K_42` Block-Circulant PSD & True-SDP-Face `(★x)` Check (`numerical` SDP + exact `R6`)
- Solved the non-redundant `4 × (6×6)` diagonal-shift block-circulant `TH(K_42)` SDP in `CLARABEL` (`max_threads=1`, zero warnings): reconstructed `43 × 43` $Y^*$ achieves `Y43_min_eig = -3.88e-8`, `diag_err = 0.0`, `max_edge_err = 1.17e-18`, `sum_x42 = 11.00691561`, `rk(K42(u_1)) = 25/42`.
- True-SDP-face `(★x)` gaps independently confirmed:
  - $s = 0.02$: `vt(a*) = 10.511882`, `h_face(a*) = 10.494611`, **`gap = +0.017271` (`43.18 s^2`)**;
  - $s = 0.05$: `vt(a*) = 9.854360`, `h_face(a*) = 9.775398`, **`gap = +0.078962` (`31.59 s^2`)**;
  - $s = 0.10$: `vt(a*) = 8.925000`, `h_face(a*) = 8.696677`, **`gap = +0.228324` (`22.83 s^2`)**.

### 4.2 Stage 2 — Class B ($\sigma_2$-Inadmissible Cores) & Class A (True SDP Face `F_G`)

| 49v Host $H$ | Certified $\vartheta(H)$ (`CLARABEL`) | Tight Cores Tested | Min Core Size Found | Class B Inadmissible Hits (`{z >= 0 : K_G(u_2) z = 1}`) | Structural Finding |
| :--- | ---: | ---: | ---: | ---: | :--- |
| **`C_7^{\boxtimes 2}`** (`deg 8`) | `11.00691572` | `29` | **`42v`** | **`0`** | All 29 asymmetric/diagonal cores (`42..48v`, `rk = 25`) stay $\sigma_2$-admissible (`u_2` LP feasible). |
| **`Q_H`** (`deg 26`) | `5.21675476` | `1` | **`49v`** | **`0`** | **NEW (`numerical`):** `Q_H` is **vertex-critical** for $\vartheta = \vartheta_7^3/7$ (every 1-vertex deletion drops $\vartheta$ strictly!). |
| **`MELODY`** (`deg 22`) | `5.21675477` | `12` | **`48v`** | **`0`** | **NEW (`numerical`):** Every 1-vertex deletion `MELODY \ {v}` stays $\vartheta$-tight (`5.21675477`, `rk = 17`), while 2-vertex deletions drop $\vartheta$; all 12 tested `48v` cores stay $\sigma_2$-admissible. |

- **Stage 2 Class A — New Explicit `R12-Sym`-Escaping Core `G_43` (True SDP Face `F_{G_43}`, `numerical`):**
  - Core: **$G_{43} := C_7^{\boxtimes 2} \setminus \{(1,1),(2,2),(3,3),(4,4),(5,5),(6,6)\}$** (`vt = 11.00691571`).
  - Under $D_2 = \langle (x,y)\mapsto(y,x),\ (x,y)\mapsto(-x,-y) \rangle$, $G_{43}$ has **`13` orbits** (`13^2 = 169 <= 400`!) with **`rk_orb_u1 = 9/13`** and **`rk_orb_u2 = 9/13`** (genuinely orbit-rank-deficient, **escaping `Thm R12-Sym`**!).
  - On the **true SDP optimal face $F_{G_{43}}$** (`Y >> 0`, NEVER the proxy `{K x = 1}`!), `CLARABEL` power-cone SDP gives **`Phi_0.05(G_43) = 9.821107 < 10.002386 = Phi_0.05(C_7)^2` (`non_proportional_gap = 0.181279`)**.
  - Computing true-SDP-face $\Phi_s(G_{43} \boxtimes G_{43})$ requires a `43^2 = 1,849`-vertex SDP (`D_2 × D_2` symmetry-reduced) and is cleanly queued for **`wick`**.

### 4.3 Stage 3 — Exact Farkas Derivation LP & Mandatory Controls (`computer-assisted (exact)` cohomomorphisms)
- **`C_5` Positive Control:** Verified $5 K_1 \le_{\mathrm{co}} C_5^{\boxtimes 2}$ (`{(t, 2t mod 5)}`); Farkas LP forces **`D(C_5) >= 0`** (`forced_ge_0 = True`) — **PASS**.
- **`G_27` Negative Control:** Verified $27 K_1 \le_{\mathrm{co}} G_{27} \boxtimes \overline{G_{27}}$ ($\vartheta = 9 \times 3 = 27$); Farkas LP leaves **`D(G_27) = -10.0 < 0` strictly feasible** (`forced_ge_0 = False`) — **PASS**.
- **Exact Cohomomorphism Direction Catch (`proved` + `computer-assisted (exact)`):** Exhaustive verification on all `343 × 342 / 2` pairs confirmed that while `7 * Q_H <=_co C_7^3` is **false** (cross-fiber edges exist when quotient vertices are adjacent), the lexicographic blow-ups **`Q_H[Kbar_7] <=_co C_7^3`** and **`MELODY[Kbar_7] <=_co C_7^3`** are **100% exact** (0 violations).
- **Live $C_7$ System:** With `{7 K_1 <= C_7 x Cbar_7, K_42 <= C_7^2, Q_H[Kbar_7] <= C_7^3, MELODY[Kbar_7] <= C_7^3}`, `min_D(C_7) = -0.30284`, `forced_ge_0 = False` (no finite $\Theta = \vartheta$ closure yet; hinges on `wick` Class A test of $G_{43} \boxtimes G_{43}$ and non-proportional gadget pairs).

---

## 5. `KT-H4` (Rank 4) — Weighted-Pentagon Lower Prong (`CLOSED AS NON-OCEAN ROUTE`)

Script: [`scripts/kt_h4_weighted_pentagon.py`](../scripts/kt_h4_weighted_pentagon.py) · Data: [`data/kt_h4_results.json`](../data/kt_h4_results.json) · Runtime: `259.39s`.

### 5.1 Part 1 — Full Independent Re-Verification of the `Thm D2` Chain (`computer-assisted (exact)`)
Starting strictly from the raw 710 5-tuples in [`g710_verts.txt`](../../../06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt) (and raw partition indices in `g710_ports.json`, re-verified from scratch against $C_7^{\boxtimes 5}$ adjacency):
- **Isolated `+32 K_1` step:** Confirmed **exact `32` isolated vertices** (`deg == 0`) and `678` non-isolated vertices (`G_678`, 1 connected component, `2,014` edges), proving $G_{710} = 32 K_1 \sqcup G_{678} \le_{\mathrm{co}} C_7^{\boxtimes 5}$.
- **Exact `R[w]` & `P_R` homomorphism:** Verified `I` (`335v`) and `X` (`335v`) are zero-conflict independent sets, `B = I \ N_I(ports)` (`327v`) has edges only into `X`, and enumerated the `2^5 = 32` orientations of the 5 bipartite components of $G[N_I(\text{ports}) \cup \text{ports}]$ (`16v`) to recover the exact 6-class partition **`[B:327, A:26, V:8, H:8, D:19, N:290]`** with **all `2,014 / 2,014` edges of $G_{678}$ mapping into $E(R)$**, and merging $N \to A$ maps all `2,014` edges into $E(C_5)$, proving **$P_R = C_5[327, 316, 8, 8, 19] \le_{\mathrm{co}} R[w] \le_{\mathrm{co}} G_{678}$**.
- **Exact `CLARABEL` $\vartheta_w$ & Ocean Gap-Capture Targets:**
  - $\vartheta_w(P_R) = 335.59036159$ (`primal = dual` to `< 1e-8`), `P_R` Ocean target `= 335.55960377` $\implies$ **required $\eta_{\mathrm{Ocean}}(P_R) = \mathbf{0.947900}$** (`max Theta = 3.25891342`).
  - $\vartheta_w(P^*) = 367.58855776$, `P*` Ocean target `= 367.55960377` $\implies$ **required $\eta_{\mathrm{Ocean}}(P^*) = \mathbf{0.950805}$** (`max Theta = 3.25891022`).

### 5.2 Part 2 — Honest Gap-Capture Law $\eta(M, k) := \frac{\alpha_w^{1/k} - (M+1)}{\vartheta_w(M) - (M+1)}$ on $C_5[M, 1, 1, 1, M]^{\boxtimes k}$

| $M$ | $\vartheta_w(M)$ | $k=2$ (`exact`) $\alpha_w$ / $\eta$ | $k=3$ (`exact`) $\alpha_w$ / $\eta$ | $k=4$ (`0-conflict LB` & `certified UB`) | $k=4$ $\eta$ Bracket & $|p_0-p_4|$ | $k=5$ (`num` LNS) $\alpha_w^{\mathrm{lb}}$ / $\eta$ | $k=6$ (`num` LNS) $\alpha_w^{\mathrm{lb}}$ / $\eta$ |
|---:|---:|---:|---:|---|---:|---:|---:|
| **`2`** | `3.196558` | `10` / **`0.8256`** | `31` / `0.7193` | **`[100, 104]`** (`rate = 3.162278`) | **`[0.8256, 0.9841]`** / `0.2000` | `313` / `0.7926` (`|p0-p4|=0.036`) | **`1,000` / `0.8256`** (`|p0-p4|=0.200`) |
| **`3`** | `4.187159` | `17` / `0.6578` | `70` / `0.6480` | **`[294, 307]`** (`rate = 4.140825`, **> M140 `293`**) | **`[0.7524, 0.9931]`** / `0.0459` | `1,201` / `0.6925` (`|p0-p4|=0.013`) | `4,913` / `0.6578` (`|p0-p4|=0.353`) |
| **`4`** | `5.182906` | `26` / `0.5414` | `133` / `0.5712` | **`[691, 720]`** (`rate = 5.127073`, **> M140 `690`**) | **`[0.6947, 0.9843]`** / `0.1331` | `3,474` / `0.5850` (`|p0-p4|=0.031`) | — |
| **`5`** | `6.180479` | `37` / `0.4586` | `226` / `0.5053` | **`[1398, 1433]`** (`rate = 6.114723`, **> M140 `1397`**) | **`[0.6357, 0.8458]`** / `0.1592` | `8,386` / `0.5060` (`|p0-p4|=0.014`) | — |
| **`10`** | `11.175951` | `122` / `0.2579` | `1,351` / `0.3117` | **`[15043, 15132]`** (`15044` in 12s run, **> M140 `15042`**) | **`[0.4250, 0.5179]`** / `0.2662` | — | — |

### 5.3 Clean Gate Decision (`AUDIT_A §3.4`) — **CLOSE `H4` AS NON-OCEAN ROUTE**
1. **Stall deep in $k \ge 2M$ (`M = 2`):** At $M = 2$, Cavity-LNS (45 rounds, exact `highspy` cavities) + 4-case symmetry-split MILP never exceeded `100 = I_2 × I_2` at $k = 4$ (`eta = 0.8256`), reached only `313` at $k = 5$ (`eta = 0.7926`, beating `I_2 × S_3 = 310` yet staying below $k = 2$), and never exceeded `1,000 = I_2^3` at $k = 6$ (`eta = 0.8256`).
2. **Certified decay with $M$:** At $k = 4$, not only do our new verified witnesses (`294, 691, 1398, 15043/15044`, strictly beating Move 140's `21`-IS) decay sharply in $\eta$ (`0.8256 -> 0.7524 -> 0.6947 -> 0.6357 -> 0.4250`), our **certified MILP dual upper bounds** (`r=3` lifted-edge cuts) prove unconditionally that **`eta(5, 4) <= 0.8458 < 0.9479`** and **`eta(10, 4) <= 0.5179 << 0.9479`**!
3. **Verdict:** Gate to Stage 2 (`eta -> >= 0.95` for $M = 2, 3$ with an explicit transferable all-$k$ rule) **FAILS decisively**. **`H4` is CLOSED as an Ocean-breaking route** (Stage 2 `P_R` grinding is NOT triggered); the exact `Thm D2` verification and weighted-$C_5$ `k = 4, 5` scaling data are preserved cleanly for reference.
