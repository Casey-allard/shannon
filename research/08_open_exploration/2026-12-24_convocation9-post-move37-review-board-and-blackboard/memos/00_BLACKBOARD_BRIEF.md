# Convocation 9 — Shared Blackboard Brief (Post-Moves 34–37)

**Campaign:** `research/08_open_exploration/2026-12-24_convocation9-post-move37-review-board-and-blackboard`  
**Date:** 2026-12-24  
**Scope:** Synthesize Moves 34–37, resolve Paradoxes 1–4 from first principles, audit every claim live with **zero-matmul ternary bitwise probes**, and deliver a ranked **Moves 38 / 39 / 40** blueprint for `wick` (32c CPU, `CUDA_VISIBLE_DEVICES=""`).

---

## 1. Certified Ground-Truth Corridor (Unchanged — Both Branches Open)

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`).
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085` (Cycle24A `3.2588407547489267`; ext `3.258840854198368...`, not re-audited).
- **Lovász theta upper:** `3.3176672073940954` (`vt(Cbar_7) = 2.109916264437976...`; `F_0 = 1.5724165...`; `u_1 = 0.554958132`; log-gap `0.0178903522`).
- **Classical `alpha(C_7^d)`:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 10:>=134,753`.
- **Quantum (`B49`):** `alpha_q(C_7^2) = 10`, `alpha_q(C_7^3) <= 35 < vt^3`; `S2` deprioritized (Move 32: `V_d^{1/d}` `r_{3->4} <= 0.00195`).
- **Quotients:** `Q_H` (`49v`, `vt = 5.216755`, `alpha(Q_H^2) = 21`, **one-way**: $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$); `H_8 <= H_9 <= H_12b <= H_12 <= C_7` (`3.301694, 3.313539, 3.314088, 3.314723`).
- **Closed Obstruction Buckets:** **51** (`docs/OBSTRUCTION_MATRIX.json`, `docs/MATHEMATICAL_ATLAS.md`).

---

## 2. Verified Receipts from Moves 34–37 (Plus Convocation 8)

### Convocation 8 (`a8775b9b1`)
- `15 SURVIVES (proved) · 5 SURVIVES · 4 WOUNDED · 0 KILLED` (`a1_conv8_probes.py`, exit `0`, `76.92 s`).
- Key A1 corrections: `Thm T2-M` Part 1 rediscovers Stage 26 `Thm U20-2/U22-2`; `T3-2` §4.3 falsifier double bug (`C_7^5 = 367`, trivial `alpha(C_7^2; Q_Hbar) >= 21`, bench `>= 53`); `Prop BT-DirectSum-Gap` cross-set mass `86.41%/84.00%`; `T4-2` `Track W` uses **`TH(C_5bar)`** (`1.2135175175`, rank `3`), NOT `TH(C_5)` (`2.022588`).
- *Erratum caught in Move 35A:* `Thm T1-1` `k >= 3` leaked `+0.0954` (`k=3`) / `+0.244` (`k=4`) via `D_1 = diag(Y_1)`; repaired as **`Thm T1-1*`** (`W_1 = Y_1 + a(I_{14}+X_{14}) >= 0`).

### Move 34 (`124/124 PASS`, `78a11202e`, `WICK_CLEAN`)
- **`34A`:** Pure-FFT Dykstra PGA `C_7^{4,5,6}` stayed strictly above `H_3` (`max_F_rt = 0.8489 -> 0.8289 -> 0.8122`, `min_H = 0.4735 -> 0.5472 -> 0.6026`, `min_mu = 0.3314 -> 0.3784 -> 0.4205`). Exact 8-cones on pure-kernel Lean sets: `C_7^{2..5}` peak in `C101`, while **`C_7^6 I_1109` peaks in `C001` at weight-1 character `[0,0,0,0,0,3]` (`0.461291 > u_1^2 = 0.307979` via `delta_6 > 0`)**.
- **`34B`:** `T3-1` dual-space `n*(D)`-tight bitset hunt: **ZERO `Delta_break > 0`** across all 8 realizable `C_5/C_7` code families (`C_7 [8,4] = 0.8167x, [9,4] = 1.0000x, [10,4] = 0.8448x`).
- **`34C`:** Track M `tau_{d,k}(eps) > 0` for `eps <= 0.01` (`d=5, k=3: 0.7870 -> 0.5849`, note local min corrected in Move 37B); `Thm T2-M` Part 2 `S_z` entropy verified (`id_err <= 1.11e-15`).
- **`34D`:** `0/64` strict `B_0(3)` non-additive 1-step Markov chains; periodic `P = 3..6 >= 1.7083` (`>> H_3 = 1.2973`).

### Move 35 (`30/30 PASS`, `2c4ea10ea`, `WICK_CLEAN`)
- **`35A`:** Proved **`Thm T1-1*`**, certifying **`H_9^4` `ub_rig = 119.988748` (`rt = 3.309673`, `ne = 1.67e-16`, `505.8×` cut vs M33A)**; `m=3` seed `t_3^{1/3} = 3.9002 > vt(H_9)`.
- **`35B`:** **REFUTED `T4-1` Case A** (full-weight hyperplane decay): `C_7^5 [1,1,2,2,3]` (`S_7 = 1.0`) hits `[0.975182, 1.000375]`, `[1,1,1,2,3]` hits `[0.915912, 0.988193]`, and `(1,...,1)` climbs `0.597 -> 0.651 -> 0.700` across `n = 5, 6, 7`. Twin `G_{(1,1,1,3)}` / `G_{(1,1,2,3)}` share `act_z = 150, vt = 106.23114172`.
- **`35C` (`Theta_lin`):** Exact multiplicative `rt_Dir*(LP)` climbs under `B_4` coupling (`S41 = 0.980132` -> `dense_r8 >= 0.981658`, `diag_r8 >= 0.983074`).

### Move 36 (`16/16 PASS`, `9b2df9cb9`, `WICK_CLEAN`)
- **`36A`:** `Thm T3-2a` 10-template blowups: `C_7^5 = 204` (`T_33` `199`), `C_7^6 = 498` (below `367 / 1,109`).
- **`36B` (`Q_H` one-way):** `alpha(C_7^2; Q_Hbar) >= 41` (lift **`287`** in `C_7^5`, bench `>= 53` / `371`); `alpha(Q_H^3) >= 75` (`rate = 4.217`, bench `>= 121`).
- **`36C` (`Track W`):** Verified `TH(C_5bar)` `P* = [359,19,8,8,348]/742` `lambda = 1.2135175175` (`rank = 3`, `Z_dual ebar_max = 1.78e-13`), `S_{P*}` `D_spec = 0.207379` (`id_err = 0.0`). Unconstrained `5×5` no-edge Markov allowed `T = I`.

### Move 37 (`43/43 PASS`, `211333341`, `WICK_CLEAN`)
- **`37A` (`H_9/H_12`):** Proved **`Thm T1-1*-NoGo`** (`min max_i(Y_1[i,i], W_1[i,i] + sum_j a_ij) >= vt(G)` via 3-line Cauchy–Schwarz pairing on `X_0`): `H_9` (`diff = +3.26e-08`), `H_12b` (**`+6.36e-04`, overshoots to `vt(H_12)`**), `H_12` (`+7.49e-08`), `C_7` (`+2.03e-08`), all `CS_ok = True`. **`H_9` finite-$k$ `Thm T1-1*` locks to exact `O(1/k)`: `k * (root - vt) = -0.0229` at `k = 50, 100, 200`** (`k=200: 3.31342390`). Schrijver `k=2` primals: `H_9 = 3.30865129` (`vtp1 = 3.308519`), `H_12b = 3.31107229`, `H_12 = 3.31108981`. Pair-flip `M_2` valid but `V_raw_ratio <= vt'(G)` (`3.229381` on `H_9`).
- **`37B` (Track M global, `20` `(d,k)` pairs, `d=2..6`):** All 5 Lean `E_{d,k}(I_d) = 0` (`<= 2e-15`), `C_5^4` KF (`<= 8.88e-16`), and `Psi_{d,k} >= alpha_Lean` verified:
  - `k = 1`: `(2,1) = 10.3177` (`7 + vt_7`), **`(3,1) = 34.7749`** (beats Stage 26 `Thm U20-2` `34.2248`), `(4,1) = 115.6847`, `(5,1) = 381.9534` (`log_tot_rt = 0.010202`), **`(6,1) = 1,258.1080`** (`log_tot_rt = 0.009701`, strictly `> I_1109` and `367 × vt_7 = 1,217.5839`).
  - `d = 6` (`log_psi_rt` vs `ln vt_7 = 1.199262`): `k=1: 1.189561`, `k=2: 1.183948` (`1,216.44`), **`k=3: 1.182382` (`1,205.07`)**, `k=4: 1.171665` (`1,130.02`), `k=5: 1.168663` (`1,109.85`), `k=6: 1.168536` (`1,109.00`).
  - Log-rate Pareto `tau_{d,k}^{log}(eta)` drops smoothly (e.g., `(6,3)`: `eta=0.001 -> 0.072655`, `0.005 -> 0.050107`, `0.010 -> 0.025936`, `0.01789 -> 0.016880`).
- **`37C` (`Track W × B49`):** `TH(C_5bar)` `T = I` violates `B_0(2)` (`0.0244`), **`0/48`** stationary `5×5` Markov chains satisfy `B_0(2) = 0` or `B_0(2)+B_0(3) = 0`. `C_7^2` ctrl passed (`k=10` feas, `k=11` refuted, `alpha_qc_cont = 10.317151`). All 4 non-uniform `C_5^n[T_P]` (`(2,2,1,0,0)=5`, `(2,1,1,1,0)=10`, `(2,2,1,1,0)=15`, `(2,1,1,1,1)=45`) satisfy `alpha = vt = vt' = alpha_qc < marton^n`. Uniform **`C_5^5[(1,1,1,1,1)]`** gave `alpha = 25`, **`vt' = 29.001813 < vt = 30.000001`** (`SCS eps=1e-4` feas at `k=26..30`).
- **`37D` (`Theta_lin`):** `T2_S41_B4_diag_r8` tightened to **`[0.985507, 0.987848]`** (`+0.005375` above `S41 = 0.980132`, `+0.002997` above `S41_x2_r8 = [0.980999, 0.982510]`); `T2_S41_anti_1111_r8` `[0.983878, 0.991755]` topped `1,000`-iter `B_4` scan; `T2_R3MIN_B3_rank1_r6` `[0.971135, 0.972833]` topped `B_3` scan; sequential `r = 9` (`N = 40,353,607`) `[0.962727, 1.157434]`.

---

## 3. Four Post-Move-37 Paradoxes to Crack

1. **Paradox 1 (`Thm T1-1*-NoGo` vs Non-Conic / Multi-Body Escape):** Factor-wise pair cancellation collapses at `O(1/k)` (`-0.0229/k` on `H_9`) via Cauchy–Schwarz on `X_0`, yet `vt'(H_9^k)^{1/k}` (`3.308519 -> 3.308651 -> 3.308771`) and `C_5^5[(1,1,1,1,1)]` (`vt' = 29.0018 < vt = 30`) separate Schrijver from Lovász. What genuinely non-pair-cancellation / multi-body / non-conic invariant escapes `Buckets 16+38+39` **and** `Thm T1-1*-NoGo`?
2. **Paradox 2 (`S1` + `S6` Track M Global Jump vs `T4-1` Case A Refutation):** Case A is refuted (`C_7^5 [1,1,2,2,3] >= 0.9752`, `1^n -> 1`) and `C_7^6 I_1109` peaks in `C001`, yet global Track M `(6,1) = 1,258.11 > 367 × vt_7` with `log_tot_rt` shrinking `0.0323 -> 0.0097` and `(6,3) = 1,205.07`. Can an all-$n$ theorem prove $\Theta_{\mathrm{mix}}(\theta) < \vartheta(C_7)$ for some $\theta \in (0, 1)$, or does `Psi_{d,k}^{1/d} -> vt(C_7)`?
3. **Paradox 3 (`Theta_lin(C_7)` `B_4` Climb vs `T3-1` Zero Defect Breaks):** Zero `n*(D)`-tight `Delta_break > 0` across 8 code families, yet exact multiplicative `rt_Dir*(LP)` climbs from `0.980132` (`S41`) to **`[0.985507, 0.987848]`** (`B4_diag_r8`). Does `BT` Toeplitz coupling drive `Theta_lin(C_7) -> vartheta(C_7)`, or is there a universal linear-code ceiling `< 1.0`?
4. **Paradox 4 (`Theta = vartheta` / `Q_H` / `Track W × B49`):** `T3-2a` (`204/498`) and `Q_H` (`hom>=41, lift 287; Q_H^3>=75`) stay below `C23`; all 4 non-uniform `C_5^n[T_P]` have `alpha = vt = alpha_qc < marton^n`, while `TH(C_5bar)` kills `T=I` (`0/48` Markov). What non-periodic / multi-coset constructive mechanism can beat `C23 = 3.25884075`, or what proves `Track W` strictness `C(C_5, P*) < 1.213518`?

---

## 4. MANDATORY COMPUTE LAW — ZERO `matmul`, TERNARY BITWISE `Z/256Z` ONLY

> **DIRECT USER ORDER (ENFORCED ON EVERY CHAIR, `A1` LIVE PROBES, AND ALL MOVES 38–40):**
> - **ZERO `matmul` (`@`, `np.dot`, `np.matmul`, `np.einsum`, dense BLAS GEMM)** in `checks/a1_conv9_probes.py` and in every Move 38–40 engine design!
> - **MUST use ternary bitshift + XOR + popcount + modulo `Z/256Z` (`uint8` / `uint64` bit-sliced integer arithmetic, packed trit/bitplanes, LUTs, bit-parallel adjacency / syndrome / collision / convolution kernels).**
> - On local macOS: strictly single-threaded (`OMP_NUM_THREADS=1`), `-B -W error`, zero multiprocessing, zero `sympy`/`ortools`. On `wick`: 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`).

## 5. Mandatory Protocol for Every Chair

1. Before proposing ANY mechanism, run **both**:
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "<primitives>"`
   - `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "<concepts>"`
2. Cite the **closed bucket(s) and hidden assumption(s)** each new attempt breaks.
3. Explicitly tag scope: `Unrestricted Theta < vartheta`, `Unrestricted Theta = vartheta`, `Theta_lin`, `H_9/H_12`, `Q_H one-way`, or `Track W`.
4. Calibrate every proposed upper/structural bound against `C_5^4` KF / `W32.3` / `G_27` / `H_8`.
5. Include concrete **zero-matmul `uint8 Z/256Z` bitshift/XOR/popcount ternary** algorithms & bit layouts for every computational falsifier and Move 38–40 proposal.
6. Keep `ShannonC7/`, `papers/`, `RESULTS.md`, and read-only campaigns untouched. Never suggest stopping or quitting.
