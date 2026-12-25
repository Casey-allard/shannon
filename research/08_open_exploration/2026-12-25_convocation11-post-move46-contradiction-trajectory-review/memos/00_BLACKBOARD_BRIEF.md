# Convocation 11 — Shared Blackboard Brief: Post-Move 46 Full Repository, History & Contradiction Trajectory Audit

_Date: 2026-12-25 · Repo: `Casey-allard/shannon` · Anchor: `origin/main` `43c46a775` (post-Move 46)_

## 1. User Mandate (Verbatim)

> "bring the councel chairs in for a full review of the repo and the history and the trajectory for these contradiction proofs we are building to make sure we are still on the right track"

This is **not** a rubber-stamp review. Be brutally honest: distinguish **real asymptotic theorems and genuine structural progress** from **finite-`k` polish traps, circular dual reformulations, wrong-direction co-homomorphism pinches, and already-closed dead ends**.

## 2. Certified Ground-Truth Corridor (Both Branches Open)

$$\Theta(C_7) := \lim_{n\to\infty}\alpha(C_7^{\boxtimes n})^{1/n} \in \big[3.258840066218353,\; 3.3176672073940954\big]$$

- **Lean 4 lower bound:** `3.258840066218353` (`ShannonC7/Main.lean`, 74 files, 20,010 thms, `0 sorry`, **read-only**).
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085` (Cycle24A `3.2588407547489267`; ext `3.258840854198368...`, not re-audited).
- **Lovász theta upper bound:** $\vartheta(C_7) = 3.3176672073940954$ (`vt(Cbar_7) = 2.109916264437976...`, `F_0 = 1.5724165...`, `u_1 = 0.554958132`, log-gap `0.0178903522`).
- **Exact small powers:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 10:>=134,753`.
- **5-Graph Calibration Quartet (EVERY new bound, mechanism, or contradiction MUST pass):**
  1. `C_5`: $\Theta(C_5) = \vartheta(C_5) = \sqrt{5} = 2.236068$ (`I_5` linear optimal at `d=2`) — MUST NOT be contradicted.
  2. `C_5^4` nonlinear keyed-flat (`KF_chiral`): exact optimal `alpha=25`, flat support, zero linear subgroup — kills periodicity/linear-code assumptions.
  3. `C_5^6` `I_3(f)` (`125v`, `T3-STRESS` from Conv 10) — nonlinear non-product equality stress test.
  4. `W32.3` (`C_7` vs `Cbar_7` product/duality, strictly restricted by Conv 10 to $\Delta_{C_5}(G)$) and pinch chain `H_8 <= H_9 <= H_12b <= H_12 <= C_7` (`3.301694, 3.313539, 3.314088, 3.314723`).
  5. Haemers `G_27`: `vartheta(G_27) = 9`, `minrk_{F_2} = 7`, `alpha(G_27) = 6`, `Theta(G_27) = 7` (verify exact graph definition in `scripts/calibration_suite.py` / repo!).

## 3. Repository History & Prior-Art Mandate (51 Closed Buckets · 6 Open Seams `S1–S6`)

Before pitching **any** mechanism, theorem, or test, every chair **MUST** run:
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --open-seams`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "<primitives>"`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "<concepts>"`

State explicitly which closed bucket and hidden assumption any proposed idea breaks. Never read giant archive files wholesale (`docs/RESEARCH_CHRONICLE.md`, `docs/archive/*`, `memory/archive/*`).

**Key closed families (51 buckets in `docs/OBSTRUCTION_MATRIX.json`):**
- **B16:** Submodular/Haemers rank bounds fail to beat `3.5` on `C_7`.
- **B20–B22, B25–B26, B41–B42, B45:** Finite $u_1$-face relaxations (`R_2, R_J, R_full`, Gibbs-CE, SDPI, degree-2 LP, fixed-$k$ Sherali-Adams) sealed.
- **B27:** Classical Lasserre/Terwilliger conditioning collapses at fixed $k$.
- **B38 / B39:** Any cone $CP \subseteq K \subseteq S_+$ or $S_+ \subseteq K$, and any finite positive-map cone family, factors as $c \cdot \vartheta$.
- **B43:** $H_8 \le C_7$ co-homomorphism pinch (`3.301694`), extended to `H_8 <= H_9 <= H_12b <= H_12 <= C_7`.
- **B44:** Coupled $\vartheta_3^{S_3}$ `F_del` fails on 2/11 circulants (`d=4: 119.5367`).
- **B48 / B49:** `Q_H` (`49v`, `vt=5.216755`, `alpha(Q_H^2)=21`, one-way: $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$); synchronous 3-color tracial NPA-2 gives `alpha_qc(C_7^2)=10`, `alpha_qc(C_7^3)<=35`, **but** Move 2 proved `r_{2->3}=0.4142 < 3/7` (all `t`-coeffs = 0).
- **B51:** `IDel` unconditionally collapsed; `RLT-3 + off_0=0` (Move 31) survives as a seam.

**6 Open Seams (`S1–S6`):**
- `S1` All-$n$ $u_1$-face entropy gap / surviving `R_phi` positivity (Active, $\Theta < \vartheta$)
- `S2` Coupled localizer $V_d(C_7)^{1/d}$ & `core_NPA2` (Deprioritized after Move 2 & Move 32)
- `S3` Global non-PSD / non-positive-map / non-rank Vrana point escaping `B16+B38+B39` (Upper, $\Theta < \vartheta$)
- `S4` $Q_H$ $\vartheta$-tightness (one-way) & `H_9^k`/`H_12^k` Schrijver limit (Equality / Pinch)
- `S5` Coupled $\vartheta_3^{S_3}$ asymptotics (`B44`) & unrestricted $\alpha^*(C_7^2)\in\{10,11\}$
- `S6` Proportional-rank mixed kernel (Track M) & weighted $C_5$ fixed-type gap (Track W)

## 4. Verified Moves 40–46 & Convocation 10 Ledger

- **Move 40 (`95aa81a9f`, `34/34 PASS`):** `(8,4)=13421.9925/13401.8457` vs `108·vt_7^4=13084.4369` (later explained by `M40A-1`/`T2-M2*`); `C_7^{2,3} ⊠ Q_H >= 48/145`; `C_7^7[(1^7)]` coarse `ub=630.0`; `H_9^3 odd_F1=3.308869`.
- **Convocation 10 (`270b77785`):** `7 SURVIVES (proved) · 3 SURVIVES · 7 WOUNDED · 2 KILLED`. Discovered `Q_H^+` (`32`-reg, `0` prior hits), `T1-A2` cubic `t^3+7t^2-49t+49=0`, `T1-A3` `Cay(S_7, S_{30})` `630 K_8`s, `T3-STRESS` `C_5^6 I_3(f)` (`125v`). Killed `Kbar_7 ⊠ Q_H <= C_7^3` (true map is **`Q_H[Kbar_7] <= C_7^3`**) and `X_0(Cbar_7)[0,3]=-0.07928` (`=0.0`); restricted `W32.3` strictly to $\Delta_{C_5}(G)$.
- **Move 41 (`18458d0c4`, `18/18 PASS`):**
  - `M41-A`: `Q_H^+` (`deg=32, non=16, alpha=4, vt=vt'=5.216755`, `17<=alpha^2<=21`, `Z_7^4 vt=27.214530`, `Q_{H_5}/Q_{H_5}^+ vt=sqrt(5)`); `CLARABEL` fix `chordal_decomposition_enable=False` restores `alpha_qc(Q_H)=alpha_qc(Q_H^+)=4.000` exact.
  - `M41-B`: **`RLT-3 + edge_zero A2` `KILLED`** (`C_7 delta/x0: 0.007544 -> 0.000569 -> 0.000012`); `Rader-7 AltProj ||p||_2^2 <= 7^{-2n/3}` `PASS` (`C_7^4: 0.6330/0.6701x`, `C_7^5: 0.4328/0.5205x`).
  - `M41-C`: **`Cay(S_7, S_{30})` `3.33%` shift-gap universality `KILLED`** (`lp_lb=629.999979 drop=False` vs `629.999999 drop=True`, `res=0.0`; `Cay(S_5)=29.0018/30.0`); `H_9^{2,3} Z_2^k odd-F_1 PASS` (`k*gap: 0.005020 -> 0.009775 -> 0.014306`, `99.0%/98.2%` gap).
- **Move 42 (`919d73ba4`, `13/13 PASS`):**
  - `M42-A`: `B49 W32.3` (`Cbar_7^1=2.0`, `Cbar_7^2=[4.240021,4.240088]`, `root=2.059147<vt`, `C_7^2=10.4507`, `H_9^1=H_8^1=3.0`); `B46` crossing `p*=0.1238182`.
  - `M42-B`: **`Track M` multi-fiber `KILLED`** (`beta=1: [1.0,1.0,1.0]`, `beta=100: [1.000052..3]`); **Karp `M_1` `KILLED` (`w<=2`)** (`Q_H 588` & `Q_H^+ 441`: `lam=2.000000, bf_viol=0.0`).
  - `M42-C`: `T4-2`/`T4-3A` **retired** (`C_5 Q_orth=2.47e-33, IS3_w=0`; `E_1_frac`: `I_367=0.111, I_1120=0.120` vs `rand=0.129`, `I_1109=0.229`; `M_U2 0.700->0.602`; `IS3_w=122,402` vs `rand=124,958`).
- **Move 43 (`e4d03b697`, `23/23 PASS`):**
  - `M43-A`: `B_n` `p(0)=vt_q^{-n}` (`C_7 n=2,3,4: 0.090852, 0.027384, 0.008254`); exact supporting hyperplanes `I_5`/`H_3` (`t*=1.000000`, `H_3 ratio=1.0000`); `T2-Ribet-1 A3` (`C_5 <= 8.33e-17`, `I_10..I_1120 res/bnd in [0.063259, 0.145813]`).
  - `M43-B`: **`H_0[diag ∪ E] in [0.065580, 3.313539] > 0`** proves analytic **`M_k(1/k) >= J_{9^k}`** with `odd-F_1 <= 0` for all `k >= 1` (`k*gap -> 0.005020`; `k=2` `res=2.4e-14`, `k=3` `a1=0 res=2.0e-8`, `k=4` Lanczos unconverged `res=0.257`, `b2=0` optimal); tight `B49` **`Cbar_7^2=[4.2400638, 4.2400639]`** (`width=6.10e-8`, `root=2.0591415 < vt=2.1099163`, `SCS_1e-7`/`CLARABEL_1e-8`).
  - `M43-C`: 12-row scorecard (`18/18` cross-move checks) & 9 Lean-4 theorem specs (`LEAN4_SPECS.md`, `ShannonC7/` untouched).
- **Move 44 (`0c721675e`, `26/26 PASS`):**
  - `M44-A`: **`Phi_R2(eta)` `KILLED`** (`n=500, eta=0.01: H_2/n=1.189275, gap=-0.009986 -> -eta, H_1/n=ln 7`, crossover `n>ln(2)/eta`, `all_eta_n_ge_1_killed=True`); **`Phi_flat(eta>0)` `KILLED`** (`C_7^5: 0.03783 -> -0.00499 -> -0.00988 -> -0.01988`); true `Rader-7` `Phi_Sh(eta)` `n=1..5` (`C_5^2/4<=3.33e-16`, `C_7^1 eta=0.01: 0.16833`, `C_7^3 eta<=0.02: 0.09801`, `C_7^5 eta=0.02: 0.0`).
  - `M44-B`: Exact integer fiber multiplicity `S(x)`: all `C_5` controls `maxS=1, r_1=sqrt(5)`; all 8 `C_7` witnesses `I_10..I_12143` (`12,144` rows) `0` edges, `viol=0, eA2=0, eA3=0`, `0` `k=2` viol (`I_1109 maxS=3, r_3=1.0`, `I_12143 max_S2=6, e_A_ge_6=0`); HiGHS MILP `C_7^2: 10.5->10.0, C_7^3: 36.75->35.0`.
  - `M44-C`: Pure zero-matmul C99 Gelfand–Tsetlin+MGS `B_4` (`20` blks, `max_b=160`, `ortho=6.11e-15`, `0.42s`, `966` `odd-F_1` proj `0.24s`); certified `odd-F_1`-only `H_9^4` **`ub_rig=120.093297`** (`rt=3.31039404, 4*gap=0.012578, max_co=0`).
- **Move 45 (`72fceb721`, `21/21 PASS`):**
  - `M45-A`: Unconstrained Legendre dual `psi_n(beta)` (`C_5^2/4<=1.42e-14`); `C_7^{1..5}` `beta_c=1..2`, `C_7^3` locks onto `H_3 (0.09801)` (`Fekete (1,1)->2, (1,2)->3` exact `0.0`).
  - `M45-B`: **Standalone `S_1/S_2` clique-sum fiber MILP `KILLED` past `d=3`** (`C_5^4 S_1/S_2=30`, `C_7^4 S_1=[119,122]`, `C_7^4 S_2=122`, `C_7^5 S_2=427`).
  - `M45-C`: **Tightest strictly certified `H_9^4` record:** `Z_4^*+E1/E2/D1+966 odd-F_1` **`ub_rig=119.984915` (`rt=3.30964690, 4*gap=0.015567`, `min_eig=-3.39e-3, max_co=0.0`)**, beating Move 35A (`119.988748`) and `k=3` (`0.014306`).
- **Move 46 (`43c46a775`, `21/21 PASS`):**
  - `M46-A`: Product-seeded `C_7^{1..6}` (`117,649v, I_1120`) Legendre dual: **`9/9` Fekete pairs exact `max_viol=1.33e-14`** (`C_7^4->p_1×H_3`, `C_7^5->p_2×H_3`, `C_7^6->H_3×H_3`); peak `entangled_gain` at `beta=2..5`: `0.12895, 0.15181, 0.01653, 0.04164, 0.00285`. At `beta<=1.0`, `u_{I_n}` wins on `n=1,3,4,5,6`.
  - `M46-B`: Discovered **`H_12` also has `min H_0[diag ∪ E] = +0.011479 > 0`** (analytic `M_k(1/k) >= J_{12^k}` holds on `H_12` too, `k*gap->0.003793`!). Zero-matmul `S_2` (`[78,66], ortho=2.22e-16`) certified `H_12^2=10.965155` (`rt=3.31136761, 2*gap=+0.006712, min_eig=+5.58e-7`); `S_3` (`[364,572,220], ortho=2.22e-16`) with `250/30,627` sparse orbs `=36.420180=vt^3`.
  - `M46-C`: `H_9^4` full `1,100`-orbit all-`F_1` (`966` odd + `134` even, `sigma`-symmetrized `spread=8.88e-16`, `1,229` vars): **`raw_lam=119.959563` (`rt_raw=3.309472, 4*gap_raw=+0.016266`)**, `min_eig=-4.10e-3, max_f1=+6.87e-6`, conservative `ub_rig=120.009098` (`rt_rig=3.30981365, 4*gap=+0.014900`). Move 45C's `119.984915` stays tightest strictly certified `ub_rig`.

## 5. Three Brutal Trajectory Audit Questions (Every Chair MUST Answer)

1. **The Finite-`k` / Wrong-Direction Trap Audit:** `H_9 <= H_12 <= C_7` goes the **wrong direction** for upper-bounding `C_7`, and `M_k(1/k) >= J` proves `k*gap` only needs to converge to a *positive constant* (giving `Theta_Sch(H_9) <= vt(H_9)` **with** `k*gap -> +c`, i.e., `rt = vt * exp(-c/k) -> vt`!). **Does pushing `H_9^4`, `H_9^5`, or `H_12^3` help solve $\Theta(C_7)$ AT ALL, or is it a seductive finite-`k` polish trap unless tied to a global non-PSD/non-PM/non-rank Vrana mechanism (`S3`) escaping `B16+B38+B39`?**
2. **Branch A Circularity & Non-Circular All-`n` Path Audit:** `M44-A` killed `Phi_R2(eta)` and `Phi_flat(eta>0)`, `M45-B` killed standalone `S_1/S_2` MILP past `d=3`, and `M46-A` showed `u_{I_n}` dominates Legendre `psi_n(beta)` at `beta <= 1.0` (`n=1,3,4,5,6`). What is the **honest** status of Branch A (`Phi_Sh(eta)`, `Rader-7 ||p||_2^2 <= 7^{-2n/3}`, `H_3 t*=1.0`, `T2-Ribet-1 A3`)? Is there a **non-circular all-`n` mechanism**, OR does the evidence point to `Theta(C_7) == vt(C_7)` (`S4`, `Q_H / Q_H^+`) deserving equal or higher priority — or is Branch A chasing a false theorem?
3. **Highest-Leverage Genuinely New Mechanism:** Given all `51` closed buckets, `S1–S6`, and Moves `1–46`, what **1–2 genuinely new, non-duplicate, falsifiable contradiction mechanisms** (checking `atlas_query.py` & `archive_search.py`!) actually have a plausible bridge from finite certificates to **all `n`** — and what exact **Moves 47–49** build/test plan kills or advances them fastest?

## 6. Mandatory Rules & Engineering Law

- **STRICT ZERO-MATMUL COMPUTE LAW:** Every probe/script proposed or run MUST be strictly zero-matmul (`uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + Rader-7 butterflies — NO `@`, `matmul`, `dot`, `vdot`, `inner`, `outer`, `einsum`, `tensordot`, `kron`, `svd`, `eig`, `eigh`, `eigvals`, `eigvalsh`, `dgemm`/`sgemm`/`cblas_`/`lapack`/`blas`). AST `0` violations! Any conic solver call MUST be labeled `[EXT-CONIC]` (always `chordal_decomposition_enable=False` for `CLARABEL`).
- **Local macOS:** `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, zero multiprocessing, dense `N <= 500`.
- **Read-Only Hygiene:** Never touch `ShannonC7/`, `papers/`, `RESULTS.md`, or read-only campaigns. Write ONLY to your assigned memo (and `checks/` for `A1`).
- **Zero Quit Talk, Zero Arbitrary Limits, Zero Defensiveness:** Name fatal flaws cleanly and replace them with sharper mechanisms.
