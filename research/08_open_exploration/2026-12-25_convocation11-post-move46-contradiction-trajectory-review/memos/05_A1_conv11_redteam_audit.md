# Chair A1 Memo — Adversarial Red-Team Audit & Live Zero-Matmul Verification (Convocation 11)

_Chair: **A1 — Adversarial Red-Team Auditor** · Date: 2026-12-25 · Anchor: `origin/main` `43c46a775` (post-Move 46)_  
_Live Probe Script: [`checks/a1_conv11_probes.py`](../checks/a1_conv11_probes.py) · Results: [`checks/a1_conv11_probes.json`](../checks/a1_conv11_probes.json)_  
_Compute Hygiene: Pure Python stdlib (zero `numpy`/`scipy`/BLAS/LAPACK), single-threaded, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` · **AST check: `0` violations** · **Runtime: `0.0619 s`**._

---

## Executive Summary & Verdict Tally

- **Verdict tally (22 audited claims, forensic catches & mechanisms across `T1–T4`):**
  - **`SURVIVES (proved)`:** **6**
  - **`SURVIVES`:** **4**
  - **`WOUNDED`:** **6**
  - **`KILLED`:** **6**
- **Biggest red-team kill cascade (new in A1!):** Chair `T4`'s Random-Set Kill Theorem (**`T4-KILL-1`**) is **100% rigorous** — **and it kills TWO other chairs' flagship proposals too:**
  1. It **KILLS `T2-1`** (fractional Rényi-$\alpha$ stability $\Phi_{R_\alpha}(\eta)$ for **all** $\alpha \in (1, 2]$ and **all** $\eta > 0$, **including `T2-1`'s own `G_27` positive control** at $\alpha = 1.5, \eta = 0.05$!), because on every flat binary subset law $p_S = \frac{1}{M}\mathbf{1}_S$, $H_\alpha(p_S) \equiv \ln M$ identically for all $\alpha > 0$.
  2. It **KILLS `M-T3-1`** (`Q_H^+` Legendre dual $\psi_k^{Q_H^+}(\beta)$ for **all** $\beta > 0$), because the exact inherited handle $W_{Q_H}$ is entrywise $\ge 0$, vanishes on all `22` non-edges of `Q_H`, all `16` non-edges of `Q_H^+`, and all `6` added edges, with exact row sum `9.392812643580513 == 49 / vt(Q_H^+)` (`err = 5.329e-15`).
- **Second major A1 catch (on `T3`):** `T3`'s claimed Fourier active-mode counts for `Q_H^+` (`27` active, `|B_0(Q_H^+)| = 22`) and `Q_{H_5}` (`19` active, `|B_0| = 6`) are **wrong**: exact DFT of $W_{Q_H}$ gives **`17` active modes and `32` zero modes** on `Q_H / Q_H^+` (`5` active and `20` zero on `Q_{H_5}`). Also `m46a_legendre_fekete_d6_wick.py` did **not** drop `KF_chiral` — it retained the buggy linear-subgroup `KF_chiral` formula (dropping only `I_3(f)`).
- **Third A1 catch (prior-art downgrades):** Neither `T1-2` (`W(y)` void-complement / `Gowers-U^3` hits `Bucket 12`, `S29-A3.1`, and `stage33` `33-C3`) nor `T4-C11-1` (`cg_r` hits `F16-C1` in `pan-math-synthesis/wave1/LEDGER.md`) is a `0`-prior-hit mechanism.

---

## 1. Full Red-Team Verdict Table (Every Claim, Catch & Proposed Mechanism from `T1–T4`)

| ID | Chair | Claim / Catch / Proposed Mechanism | Verdict | Key Live Evidence (`a1_conv11_probes.json`) |
| :--- | :---: | :--- | :---: | :--- |
| `T4-KILL-1A` | T4 | Random-set exponential collapse of `M44-A` `Phi_Sh(eta > 0)` on `C_5` and `C_7` | **`SURVIVES (proved)`** | `C_7 eta=0.01`: `n=50: 0.018655`, `n=100: 0.004587`, `n=200: 0.000727`, `n=500: 1.352e-5`; `C_5` identical to `1e-16`; `eta_exp < eta` strictly everywhere. |
| `T4-KILL-1B` | T4 | Random-set $O(1/n)$ collapse of `M45-A`/`M46-A` `psi_n(beta > 0)` on `C_5` and `C_7` | **`SURVIVES (proved)`** | `C(1)=1.386294`; beats `H_3` at `n>=15` (`14.144`, `psi_15<=0.092419`), `C23` at `n>=78` (`77.488`, `psi_78<=0.017773`); MC `C_7^4 M=121`: `best_E=0.014807 < 0.016041 < 0.016519`, `psi_4(1)<=0.291893`. |
| `M45-B-LAW` | T2/T4 | Standalone `S_k` LP ceiling equals $(q/2)^{d-k}\alpha(C_q^k)$ on all `7` rows | **`SURVIVES (proved)`** | Exact match across all `7` `M45-B` cases, **`max_abs_err = 1.705e-13`**. Asymptotic rate $q/2 = 3.5 > \vartheta_7$. |
| `H9-H12-TRAP` | T1–T4 | `H_9^4 / H_9^5 / H_12^3` Schrijver polish is a finite-$k$/wrong-direction trap | **`SURVIVES (proved)`** | `H_9`: `dc_1_to_2=0.001436`, `dc_2_to_3=0.001368`, **`dc_3_to_4_raw=0.000592`**, **`dc_3_to_4_cert=0.000380`**; `H_12 k=2`: `c_2/(2c_1)=0.884679` vs `H_9` `0.973534`. (`M_k(1/k)` gives constant `c_k=c_1`.) |
| `S29-PRIOR` | T1 | `B49` (`M42-A`/`M43-B`) missed tighter Stage 29 `Thm S29-A1.2` full `Tracial-NPA_2` | **`SURVIVES (proved)`** | `track29a_receipts.json`: `C_7^2: 10.06304553 [UB 10.0670168]`, `Cbar_7^2: 4.05444347 [UB 4.0545145]`, `C_7^3 Tracial_NC: 35.24365683`, `Cbar_7^3: 8.98665912`. Exact **`alpha(Cbar_7^2) = 4`**. |
| `C5-FORENSIC` | T3 | Moves `41B–45A` & `LEAN4_SPECS.md` §4 replaced `KF_chiral`/`I_3(f)` with linear `I_5^{2,3}` | **`SURVIVES (proved)`** | `bug_C5_4_KF`, `bug_C5_4_KF_chiral`: `periods=25, equals_linear_I5_pow=True`; `bug_C5_6_I3f`: `periods=125, equals_linear_I5_pow=True`. Replacement `T3_true_KF_chiral` (`25v, p=1`), `T3_true_I3f` (`125v, p=5`), `T3_true_I3f_chiral` (`125v, p=1`) all verified `0` edges. |
| `C5-M46A-DROP` | T3 | Claim "`M46-A` dropped both `KF_chiral` and `I_3(f)` completely" | **`WOUNDED`** | `m46a_legendre_fekete_d6_wick.py` L274 **retained the buggy `KF_chiral` formula** (`bug_kf_chiral: true, bug_i3f: false`). Only `I_3(f)` was dropped. |
| `M44A-MISS` | T2 | `M44-A` mirror descent missed `H_3` product seeds on `C_7^4, C_7^5` at `eta=0.01` | **`SURVIVES`** | `C_7^4`: `u_{H_3}×p_1(0.04)` gives `eta=0.010000, delta=0.106663` vs `0.161691` (`+51.59%` high); `C_7^5`: `u_{H_3}×p_2(0.02)` gives `eta=0.008000, delta=0.093248` vs `0.166606` (`+78.67%` high). *(Both are superseded asymptotically by `T4-KILL-1A`.)* |
| `RADER7-SIGN` | T2 | `Rader-7 ||p||_2^2 <= 7^{-2n/3}` is valid on exact `eta=0` face `P_n` (no sign bug) | **`SURVIVES`** | `7^{-2n/3} < vt_7^{-n}` for all `n=1..5` (ratio `0.906638 -> 0.612591`), saturated by `H_3` (`1/49 = 7^{-2}`). Non-connecting to `eta > 0` without continuity bridge. |
| `H0-PERP-H3` | T3 | `H_0 = <(1,5,3)>` obeys `H_0^perp == H_3` & unique among the 8 `Q_deg=26` lines | **`SURVIVES`** | `H0_perp_equals_H3: true`. Among `8` `Q_deg=26` lines (`bc=±1`), only `(1,5,3)` lies in `H_3`. *(Among all `12` `bc=±1` lines, `(1,6,6)` [`Q_deg=18`] also lies in `H_3`.)* |
| `QH-B0-MODES` | T3 | Claim `Q_H^+` has `27` active modes / `|B_0|=22` (`Q_{H_5}`: `19` active / `|B_0|=6`) | **`KILLED`** | Exact DFT of inherited $W_{Q_H}$: **`17` active / `32` zero modes** on `Q_H` and `Q_H^+` (`C_7` zero modes `[3,4]`); **`5` active / `20` zero modes** on `Q_{H_5}` (`C_5` zero modes `[2,3]`). |
| `S1-EQUICONT` | T2 | `S1` wording omits $\lim_\beta\lim_n$ vs $\lim_n\lim_\beta$ equicontinuity gap | **`SURVIVES`** | Proved order-of-limits distinction (`Phi_Sh(0) > 0` does not imply `Phi_Sh(eta > 0) > 0`; `T4-KILL-1A` proves `lim_n Phi_Sh(eta > 0) = 0`!). |
| `T2-1-SPIKE` | T2 | 2-level mixture threshold $\eta_{\mathrm{spike}}(\alpha) = (2/\alpha - 1)\eta_n$ | **`WOUNDED`** | Algebra is **exact** (verified at `n=500` for `alpha=1.25..2.00`!), and `G_27` gives `eta_spike(1.5)=0.083771`. **However**, it only excludes 2-level spikes, NOT flat binary random subsets (`T4-KILL-1`). |
| `T1-1` | T1 | Full real-reduced `Tracial-NPA_2` (`S29-A1.2`) on `C_7^3` & `Cbar_7^3` (`r_{2->3}` vs `3/7, 2/7`) | **`WOUNDED`** | Valid **one-shot kill test** (`S2` prior-art distinct from weaker `B49`), **but** fixed-level `Tracial-NPA_2` is proved $\boxtimes$-supermultiplicative (`Thm S29-A1.5`), so it cannot yield an all-$n$ upper bound by itself. |
| `T1-2` | T1 | Non-factorizable void-complement `W(y) = I - F(y)` & deg-4 `Gowers-U^3` commutator | **`WOUNDED`** | **NOT `0` prior hits:** hits **`Bucket 12`** (`Gowers U^3`), `S29-A3.1`, and `stage33` `33-C3`. Surviving diagnostic test only (check if `W(y)`/`U^3` defect decays toward `I_3(f)`). |
| `T2-1` | T2 | Fractional Rényi-$\alpha$ stability `Phi_{R_alpha}(eta)` ($\alpha \in (1,2)$) + `G_27` positive control | **`KILLED`** | **Killed by `T4-KILL-1` cascade:** `H_alpha(p_S) == ln M` identically (`err = 0.0` at `alpha=1.25, 1.50, 1.75, 2.00`). On `C_7 eta=0.002`: `n=500: 9.17e-4`, `n=2000: 9.24e-6`. On **`G_27 eta=0.05`**: `n=14: 0.049024`, `n=50: 0.001713`, `n=100: 6.76e-5 -> 0`! |
| `T2-2` | T2 | Fourier-domain `B49` (`exp206/exp211`) `B_0`-vs-complement split + `G_27 alpha_qc` gate | **`SURVIVES`** | Sharp, non-duplicate diagnostic testing whether `B49`'s exact-$\mathbb{Q}$ power sits inside `B_0` (liftable) or off-$B_0$ ($\pm 3$ non-abelian modes). |
| `M-T3-1` | T3 | `Q_H^+` Legendre dual `psi_k^{Q_H^+}(beta)` (`k=1,2,3`: eff. `C_7^3, C_7^6, C_7^9`) | **`KILLED`** | **Killed by `T4-KILL-1` cascade:** `W_{Q_H}` has `min_entry=0.0`, `0` weight on all `16` `Q_H^+` non-edges & `6` added edges, `row_sum=9.392812643580513 == 49/vt(Q_H^+)` (`err=5.33e-15`), so `psi_k^{Q_H^+}(beta) < C(beta)/k -> 0` (`beta=1`: `k=5: 0.277204`, `k=20: 0.069315`, `k=50: 0.027726`). |
| `M-T3-2` | T3 | `(Q_H^+)^2` `core_NPA2` / $\vartheta_3^{S_3}$ deficit retention + exact `alpha((Q_H^+)^2)` closure | **`SURVIVES`** | Confirmed `Q_H deg=26 (non=22)` vs `Q_H^+ deg=32 (non=16)`, `alpha=4` exact for both; `0` prior hits on `(Q_H^+)^2` `core_NPA2`. Clean `S4 × S5` test. |
| `T4-C11-1` | T4 | `CG^1(QSTAB(C_7^2))` and localized `CG^1(TH(C_7^2))` non-conic cutting planes | **`WOUNDED`** | Prior art: **`F16-C1`** (`pan-math-synthesis/wave1/LEDGER.md`) already noted `cg_r` is **not** $\boxtimes$-submultiplicative (`cg_1(C_7^2)>=10>9`); `T4` itself lacks an all-$n$ lifting lemma (`P_5 ⊠ C_7` = `9.953002 -> 9` saves only `O(1)`). Worth a `<10 s` finite gate only. |
| `T4-C11-2` | T4 | `S4` pivot: `Q_H^2/(Q_H^+)^2` `B49`, `alpha((Q_H^+)^2)`, `H`-coset `graphop` census | **`SURVIVES`** | `0` closed buckets on `action convergence`/`graphop`; overlaps `M-T3-2` (merge into one Move 48 run!). |
| `PHI-SH-PSI` | M44–46 | Branch A `Phi_Sh(eta > 0)` (`M44-A`) and `psi_n(beta > 0)` (`M45-A`, `M46-A`) as asymptotic theorems | **`KILLED`** | Directly killed by `T4-KILL-1A` and `T4-KILL-1B`. Retire from active upper-bound claims (keep `M44-A` / `M46-A` receipts strictly as finite-$n$ logs). |

---

## 2. Exact Numbers from `a1_conv11_probes.json` (Spot-Check Audit)

### 2.1 `T4-KILL-1` Triple-Kill Table (`C_7`, `C_5`, `G_27`, `Q_H^+`)

- **`Phi_Sh(eta=0.01)` & `Phi_{R_alpha}(eta=0.01)` on `C_7` (`alpha in (1, 2]`):**
  - `n=5`: `0.599521` (`T4` simple: `0.604150`) · `n=20`: `0.085389` · `n=50`: `0.018655` · `n=70`: `0.009805` · `n=100`: `0.004587` · `n=200`: `0.000727` · `n=500`: `1.352150e-5` · `n=1000`: `4.540096e-8` · `n=2000`: `1.030685e-12`.
- **`Phi_{R_alpha}(eta=0.002)` on `C_7` (`alpha in (1, 2]`):** `n=100: 0.017078` · `n=500: 0.000917` · `n=1000: 0.000145` · `n=2000: 9.242723e-6`.
- **`Phi_{R_1.5}(eta=0.05)` on `G_27` (`SRG(27,10,1,5)`, `W = I + 0.2 A`, `row_sum = 3.0 == 27/9`, `W_min_eig = 0.0`, `alpha=6` exact):**
  - `n=10`: `0.093274` · `n=14`: `0.049024` · `n=20`: `0.022934` · `n=50`: `0.001713` · `n=100`: `6.760749e-5` (crossover `n >= 14`).
- **`psi_n(beta=1.0)` on `C_7` (`C(1) = 1.3862943611`):**
  - `n=4`: `0.331849` (MC `M=121`: `avg_E=0.016374`, `best_E=0.014807`, `best_psi4=0.291893`) · `n=6`: `0.229031` · `n=15`: `0.092419` (`< H_3 = 0.098012`, crossover `14.144`) · `n=78`: `0.017773` (`< C23 = 0.017890`, crossover `77.488`) · `n=500`: `0.002773`.
- **`M-T3-1` `psi_k^{Q_H^+}(beta=1.0)` (`49^k` verts, `vt(Q_H^+)=5.2167547527`):**
  - `k=1`: `1.116535` · `k=2`: `0.669517` · `k=3`: `0.459348` · `k=5`: `0.277204` (`0.092420`/coord) · `k=10`: `0.138629` (`0.046210`/coord) · `k=20`: `0.069315` (`0.023105`/coord) · `k=50`: `0.027726` (`0.009242`/coord).

### 2.2 Minor Numeric & Textual Discrepancies Caught Across Memos

1. **`T1` `H_9^k` `c_k/(k c_1)` rounding:** Exact values are `k=2 full: 0.973534` (T1 wrote `0.9736`), `k=3 full: 0.949854` (T1 wrote `0.9500`), `k=4 raw: 0.809940` (T1 wrote `0.8104`), `k=4 cert: 0.775095` (T1 wrote `0.7756`). Direction & conclusion unchanged (`dc_3_to_4` collapses `>55%`).
2. **`00_BLACKBOARD_BRIEF.md` vs `m41c` JSON:** Brief lists `H_9^3 odd_F1 = 3.308869` (Move 40C); `m41c_cayley_s7_and_h9_z2_out.json` gives `3.308856562229065`.
3. **`T2` `M44-A` overshoot wording:** `T2` exec summary wrote *"34%–44%"* (that is `(1 - true/reported)`), while body wrote *"+51.6% / +78.7% high"* (exact: `+51.59%` and `+78.67%`).
4. **`T3` `M46-A` claim & `Q_H^+` mode count:** `m46a` kept the buggy `KF_chiral` formula; `Q_H`/`Q_H^+` have `17` active / `32` zero Fourier modes (not `27` / `22`), and `Q_{H_5}` has `5` active / `20` zero (not `19` / `6`).
5. **`T3` `Q_H` vs `Q_H^+` `m41a` check:** Confirmed exact match `m41a_123_match_S_q: true`, `m41a_123_match_S_qp_non: true`, `Q_H deg=26 (non=22)`, `Q_H^+ deg=32 (non=16)`, `alpha=4` exact for both.

---

## 3. Mandatory Overrides for Chair A2 (Before Finalizing Moves 47–49 Blueprint)

**DROP / RETIRE IMMEDIATELY:**
1. **DROP `T2-1` (`Phi_{R_alpha}(eta)` for all $\alpha \in (1,2]$ and all $\eta > 0$)** — completely killed by `T4-KILL-1` (including its `G_27` positive control).
2. **DROP `M-T3-1` (`Q_H^+` Legendre dual `psi_k^{Q_H^+}(beta > 0)`)** — completely killed by `T4-KILL-1` cascade via inherited $W_{Q_H} \ge 0$. *(If `Q_H^+` is explored in `u_1`-face space at all, restrict strictly to exact $\eta = 0$ polytope `P_k(Q_H^+)` with `17` active / `32` zero modes — never `psi_k(beta > 0)`!)*
3. **RETIRE `Phi_Sh(eta > 0)` (`M44-A`) and `psi_n(beta > 0)` (`M45-A`, `M46-A`)** as asymptotic upper-bound tracks; keep them only as finite-$n$ logs. Redirect any surviving Branch A effort strictly to **random-set-immune** regimes (`s > u_1`, where `3*vt_7/7 = 1.421857` crushes random sets exponentially, or strict `E_off = 0`).
4. **HALT `H_9^4 / H_9^5 / H_12^3` finite-$k$ Schrijver dual polishing** (`4`-locked trap, `dc_3_to_4` collapse, wrong co-homomorphism direction, `Theta_Sch(C_7) = vt(C_7)` identically).
5. **CORRECT `T3`'s `Q_H^+` mode counts (`17` active / `32` zero; `Q_{H_5}`: `5` / `20`) and `M46-A` forensic note** before writing the blueprint.
6. **FLAG `T1-2` and `T4-C11-1` as non-zero-prior-art (`WOUNDED`):** `T1-2` overlaps `Bucket 12` / `S29-A3.1` / `33-C3`; `T4-C11-1` overlaps `F16-C1` (treat `cg_1^Q(C_7^2)` as a `<10 s` finite gate only — do not promise an all-$n$ bridge without a lifting lemma).

**KEEP & CONSOLIDATE FOR MOVES 47–49 (Highest Signal, Zero Redundancy):**
1. **Move 47 (Calibration Repair + Fast Gates):**
   - Patch shared calibration suite + `LEAN4_SPECS.md` §4 with true aperiodic `KF_chiral` (`p=1`), `I_3(f)` (`p=5`), and `I_3^{ch}(f)` (`p=1`) + `assert len(periods) == 1` guard (keeping `ShannonC7/` untouched).
   - Run **`T4-KILL-1` formal closure receipt** (certifying retirement of `Phi_Sh(eta>0)`, `psi_n(beta>0)`, `T2-1`, `M-T3-1`).
   - Run **`T4-C11-1` `<10 s` gate** (`cg_1^Q(C_7^2)` + `G_27` positive control `[EXT-CONIC] HiGHS`).
2. **Move 48 (Single Merged `S2 × S4 × S5` Push — Stop Duplicating `B49`!):**
   - **`T1-1` (`wick`, `[EXT-CONIC]`, `chordal_decomposition_enable=False`):** Run Stage 29's *full* real-reduced `Tracial-NPA_2` (`S29-A1.2`) on `C_7^3` and `Cbar_7^3` (`r_{2->3}` vs `3/7, 2/7`) — decides whether fixed-level `S2` is permanently dead.
   - **`T2-2` (Fourier dissection):** Rader-7 `B_0`-vs-complement split of `exp206/exp211` duals + `G_27` `alpha_qc` positive control.
   - **`M-T3-2` merged with `T4-C11-2` (`S4` equal-priority pivot):** `(Q_H^+)^2` and `Q_H^2` `core_NPA2` / $\vartheta_3^{S_3}$ deficit retention (`r_{1->2}` vs `Q_H^2`'s `0.601–0.664`) + Phase-9-style row-fiber MILP closing `alpha((Q_H^+)^2) in [17, 21]`.
3. **Move 49 (Random-Set-Immune All-$n$ Bridge Check):**
   - Branch A strictly in **`s > u_1` (`3*vt_7/7 = 1.421857`)** or `T1-2`'s `W(y)/U^3` interface (`S29-A3.1` kill-or-advance check against true `KF_chiral` & `I_3^{ch}(f)`!), paired with `T4-C11-2`'s zero-matmul `H`-coset `graphop` census of `I_10..I_12143` vs `I_3^{ch}(f)`.
   - Rebalance effort toward **`>= 40%` `S4` (`Q_H / Q_H^+` equality branch)** until a random-set-immune non-conic upper mechanism clears finite-$d$ falsification.
