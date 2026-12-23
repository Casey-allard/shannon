# Convocation 4 — Chair A2 Memo: Post-Move-9 Synthesis & Move 10 / Move 11 Executable Blueprint

**Date:** 2026-12-23 · **Chair:** A2 (Synthesis & Blueprint Architect, Chair 4 of 4)  
**Inputs Reconciled:** [`01_T1_conv4_structural_invention.md`](01_T1_conv4_structural_invention.md) · [`02_T2_conv4_analytic_invention.md`](02_T2_conv4_analytic_invention.md) · [`03_A1_conv4_redteam_audit.md`](03_A1_conv4_redteam_audit.md) · [`checks/pre_conv4_cohom.json`](checks/pre_conv4_cohom.json) · [`checks/a1_conv4_probes.json`](checks/a1_conv4_probes.json)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Lean 4 LB `3.258840066218353`, `ShannonC7/Main.lean`) $\le \Theta(C_7) \le \vartheta(C_7) = \frac{7}{1+2u_1} =$ `3.3176672073940954` (`proved (Lean)`); gap `0.058826` (`1.773%`), log-gap **`0.0178903522`**.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Hygiene:** Only `04_A2_conv4_blueprint.md` and `README.md` were written; `memory/WORKING_STATE.md`, `PLAN.md`, and all protected paths were left untouched.

---

## 1. Honest "How Close Are We?" Distance-to-Proof Scorecard

**Bottom line: Convocation 4 did not close the corridor — it *eliminated our last remaining false hopes on `S1`'s collision relaxations* (`R_lin_avg` dead; `R_phi` hit with a `1.7×–3.3×` arch-loss alarm!) and pinned down the exact landscape on both branches.**

### Scorecard Across Both Branches

| Branch / Front | Current State (Post-Move-9 + Conv 4) | What Is Proved / Verified | Exact Remaining Distance to a Proof |
|---|---|---|---|
| **Upper (`S1`): $\Theta(C_7) < \vartheta(C_7)$ via `R_lin_avg` / `R_phi`** | **Severely wounded / near-closed** | `R_lin_avg` **dead** on zero-gap ternary codes (`minG_lin = 0.0419..0.0608/c`, `2.3×–3.4×` full corridor `0.017890`, T1/T2/A1). A1's Probe 1 triggered T2's own kill bar on **`R_phi`**: `A_phi/c = 0.0594` (`P_2`), `0.0472` (`n3_base`), `0.0382` (`P_3`), **`0.0304` (`I_33, s=0.560`)**, `0.0177` (`s=0.577`) — with **`93%–100%` asymmetric 3-support rows** on bulk/face points! | **No surviving collision relaxation can beat `0.017890` loss near `u_1`.** Any all-`n` `S1` proof MUST drop $\varphi_3(C)$ and attack the **zero-loss** gap `H - n ln vt` (e.g. `L_n^*(s)` envelope or non-polymatroidal `TC(q_X)`). |
| **Upper (`S1`): `L_n^*(s)` Bulk-to-Gas Envelope** | **Cleanest live empirical diagnostic (`T2-C4-2`)** | Move 8a submultiplicativity catch verified (T2/A1): `L_4, L_5, L_6` at `r=1.04` and `L_4, L_6` at `r=1.0812` were local-basin artifacts; **`I_367` genuinely crosses below `0.4 L_2 + 0.6 L_3` inside `(0.5772, 0.6000)`** (`-0.00178` at `0.60`, `-0.00701` at `0.6216`). *(Plus new A2 catch: A1's `L_2(1.04)=0.00767 > Move 8a 0.00690`, while A1's `L_2(1.12)=0.01804 < Move 8a 0.02256` — confirming BOTH sweeps had local-basin trapping!)* | Still **0** all-`n` lower bound on $L_n^*(s)$ or $\Lambda_n^*(u_1^+)$. Move 10 resolves finite-`n` (`d=2..6`) crossing cleanly, separating bulk erosion from a persistent kink `s_cross ≈ 0.58–0.594`. |
| **Upper (`S3`): Global Non-Conic / Non-Rank Vrana** | **Zero live candidates** | Buckets 16 + 38 + 39, `S29-A2`, `M2-1..M2-6`, `CS41-All-s-PR` sealed. **New (`proved (written)`, T1/A1):** Host-Graph Lemma proves **no** $\mathcal{H}_f^{\mathbb{F}}$-certified host $H$ (incl. `G_27`) can beat `3.5` via $C_7^{\boxtimes d} \le H^{\boxtimes m}$ (`ln 3.5 / ln 7 = 0.643793 > 0.616299`). `Step-19 Thm D1` already proved `H_f^F(C_5[q]) = 371 > 367.5886`. | Requires a completely new invariant breaking submodularity, matrix cones, finite positive maps, tensor/partition rank, **and** $\mathcal{H}_f$-host dominance simultaneously. |
| **Equality / Lower (`S4`, `S6`): `Q_H` & Repaired `Thm D2`** | **Sharpest structural bifurcation (`Q_H` twin + `p*_Lov`)** | **Exact co-homomorphism chain verified** (`pre_conv4_cohom.json`, HiGHS MILP, `0` violations): **`H_8 <= C_7 <= Q_H`**, plus quotient lift $\overline{K_7} \boxtimes Q_H \le C_7^{\boxtimes 3}$ ($\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$, **one-way only**; `Q_H` inherits $\sigma(\vartheta(Q_H)) = 0.2955 > 0$). **Move 9:** `Q_H^2` (`core in [22.8, 24.0]`, rigorous `cl < 24.0` vs `alpha=21, vt^2=27.2145`), `r_{1->2} ≈ 0.601/0.664` mirroring `C_7`'s `0.6681`. **Fixed Step 19 `Thm D2`:** `P* = C_5[359,19,8,8,348] <= H_6[w] <= C_7^5` is a **lower-bound sandwich** (`C = lam => Theta(C_7) >= 3.2589102`; `C < lam` seals `H_6` + yields a non-$\vartheta$ Vrana point on `C_5[q]`). | `H_f(Q_H) in [sqrt(21), 49/8] = [4.5826, 6.125]` (`PHASE4_SYNTHESIS.md`); linear `I+cA` hits `>= 30` (`F_2:49, F_3:30, F_7:35, R:43`). Non-linear `minrk(Q_H)` (`<= 5` kills `Q_H` equality one-way) & `C(C_5, p*_Lov)` (`theta_w = 367.5886`) remain open. |

*Honest note on Probe 1 KKT tolerance:* FW on `P_3` and `I_33` (`s = 0.560..0.600`) stopped at `ch_err = 8.7e-5 .. 1.6e-3`, `kkt = 7.0e-5 .. 9.3e-5` — negligible relative to `A_phi/c = 0.0126 .. 0.0594`.

---

## 2. Reconciled Verdict Ledger (Every Convocation 4 Claim & Proposal)

| Claim / Proposal | Origin | Reconciled Verdict | Decisive Basis |
|---|---|---|---|
| **`R_lin_avg` kill table** | T1 | **`SURVIVES`** | Exact (`a = 0.20..0.526048`): `R_lin/n = -0.0309..-0.0508` at zero gap; demands gap `0.0419..0.0608/c` (`2.3×–3.4×` full corridor `0.017890`). |
| **`R_phi` low-$\bar\alpha$ Jensen loss claim** (`16.9%`, `0.0407`) | T1 | **`KILLED`** *(superseded by A1's `A_phi` alarm!)* | T2 caught the Jensen error: on `{0}+a*` mix (`mean a=0.34, w*=0.6463`), `R_phi` loses only `0.64%` (`minG_phi = 0.0013`). **However**, A1 Probe 1 proved real `P_2, P_3, s=0.560` bulk points are **`93%–100%` asymmetric 3-support** — killing `R_phi` empirically via `A_phi/c = 0.0304..0.0594`, NOT marginal Jensen! |
| **Host-Graph Ceiling Lemma** | T1 | **`SURVIVES`** | `proved (written)` & verified: `ln(3.5)/ln(7) = 0.643793 > ln(vt(C_7))/ln(7) = 0.616299` (`+0.027494`). |
| **Move 8a submultiplicativity catch** | T2 | **`SURVIVES`** | Verified directly against `move8a_results.json`: `L_4, L_5, L_6` at `r=1.04` (`+0.00168, +0.00113, +0.00272`) and `L_4, L_6` at `r=1.0812` (`+0.00150, +0.00112`) are local-basin artifacts; **`I_367` genuinely crosses below `0.4L_2 + 0.6L_3` inside `(0.5772, 0.6000)`** (`-0.00178` at `0.60`, `-0.00701` at `0.6216`). |
| **`T1-C4-1`** (`D_KL` / `TC(q_X)` identity) | T1 | **`WOUNDED`** | Algebraically exact (`C_5^2 I_5: TC = 0.0000`), **zero** non-polymatroidal bound on `TC` (any 2-body / Shearer bound collapses to Bucket 07 `3.5`); `TC/c` swings `0.0414` (`P_2`) to `0.4960` (`n3_base`, `89%` of KL deficit). Diagnostic identity only. |
| **`T1-C4-2`** (`p*` `C_5[q]` + `Q_H` `minrk`) | T1 | **`WOUNDED`** | (1) `q/|q|` bug gave `366.8567` vs exact `p*_Lov` `367.5886` (`lam = 0.141752`); (2) `H_f^F(C_5[q]) = 371 > 367.5886` already proved (`Step-19 Thm D1`); (3) `H_f(Q_H)` already bracketed `[sqrt(21), 49/8] = [4.5826, 6.125]` (`PHASE4_SYNTHESIS.md`); linear `I+cA` gives `>= 30`. **Only non-linear `minrk(Q_H)` (`<= 5` kills `Q_H` equality one-way) & `C(C_5, p*_Lov)` gap remain open.** |
| **`T2-C4-1`** (`A_phi` arch-gap decomposition) | T2 | **`WOUNDED`** *(alarm triggered!)* | Exact identity (`C_5^2 I_5: A_phi = 0.0000`), **but** Probe 1 triggered T2's own kill criterion: `A_phi/c = 0.0304..0.0594 >= 0.018` across `P_2, n3_base, P_3`, and `I_33 s=0.560` (`93%–100%` asym3 rows). Diagnostic proof filter — confirms `R_phi` loses more than the entire corridor gap near `u_1`. |
| **`T2-C4-2`** (Multi-seed `L_n^*(s)` crossing) | T2 | **`SURVIVES`** | **#1 cleanest falsifier of Conv 4:** zero prior art, repairs local-basin trapping in **both** Move 8a and A1's quick FW, exact `C_5^2` control (`1.11e-16`), directly maps `s_cross(n)` and `Lam_n^*(r)` across `r = 1.005..1.12`. |

---

## 3. Concrete, Ranked Move 10 / Move 11 Execution Blueprint

### Move 10 (Primary, `< 60 s` Local, Matrix-Free Kronecker, `N <= 343` Dense) — **`T2-C4-2`: Global Multi-Seed `L_n^*(s)` Crossing & `u_1^+` Slope/Curvature Envelope (`d = 2..6`)**

- **Target seam:** `S1` (upper `<`, zero-loss free-energy envelope).
- **Closed assumption broken:** Fixes local-basin trapping in **both** Move 8a (`I_n`-only seeding missed `p_2^k` at `r=1.04, 1.0812`) and A1's quick `d=2` FW (`L_2(1.12)=0.01804 < Move 8a 0.02256`, while `L_2(1.04)=0.00767 > Move 8a 0.00690`)!
- **Exact `r` grid:** `r = s/u_1 in {1.005, 1.01, 1.02, 1.04, 1.06, 1.081163 (s=0.60), 1.12}`.
- **Exact dimensions & memory hygiene (single-threaded, `< 40 MB` RAM):**
  - Dense matrices **only** for `d = 2` (`N=49`) and `d = 3` (`N=343`).
  - **Pure Kronecker matrix-free matvec** (`W_s^{\otimes d} p` via axis-wise `7×7` contraction, zero dense `N×N`!) for **`d = 4` (`2,401`), `d = 5` (`16,807`), `d = 6` (`117,649`)** — note `117,649` `float64` = `0.94 MB` per vector!
- **Mandatory multi-seed bank at EVERY `(d, r)` (solve to tight KKT residual `max(on - off) <= 1e-7`, or `<= 1e-6` at `d=6`):**
  1. **Tensor-product seeds:** exact `p_2^{\otimes k}` (for `d=4, 6`), `p_2 \otimes p_3` (`d=5`), `p_3^{\otimes 2}` (`d=6`), and `p_2 \otimes p_2 \otimes p_3` if extended to `d=7` — **explicitly enforce exact Fekete ceiling** `L_d^* <= min_{a+b=d} (a L_a^* + b L_b^*)/d`!
  2. **Defect-gas / champion IS seeds:** `Unif(I_n)` + small weight on exterior vertices with `h_I(s) < 1` (`I_10, I_33 [orb 0, 467, 503, 928], I_108, I_367, I_1120`).
  3. **Non-`I_n` / unstructured bulk seeds:** uniform `1/7^d`, Dirichlet-perturbed random starts (3 seeds), and `n=3` linear crystal `n3_base` (`d=3, 6`).
- **Exact quantities logged per `(d, r)`:**
  - Global best `L_n^*(r) = (1/n) ln(vt^n m_n^*(s))`, winning seed family (`tensor` / `I_n_gas` / `bulk_rand`), KKT residual `kkt_gap`, support size `|supp(p)|`,
  - Exact tilted edge density `Lam_n^*(r) = (s / (n m_n^*)) p^T (dW_s^d/ds) p` AND finite-difference check vs `dL_n^*/d(ln r)` (**checks consistency of slope & curvature across `r -> u_1^+`!**),
  - Exact Fekete slack `L_n^*(r) - min_{a+b=n} (a L_a^* + b L_b^*)/n` (must be `<= +1e-7` — automatic sanity gate against local-basin trapping!),
  - Exact **crossing point `s_cross(n)`** where `I_n`-gas overtakes `p_2^k / p_2⊗p_3` (plus `r = 1.005..1.04` convexity vs concavity check).
- **Exact Calibration:** `C_5^{\boxtimes 2}` (`N=25`) and `C_5^{\boxtimes 4}` (`N=625` matrix-free, incl. keyed-flat `I_25` seed) across matched `r in {1.005..1.12}` (`s_5 = u_1(C_5) * r`): must return **`L_2^* = L_4^* = 0.000000 (< 1e-12)`** and **`Lam_2^* = Lam_4^* = 0`** everywhere!
- **Zero-shared-code verifier:** Standalone script (`python3 -B -W error`) reloads winning sparse/dense `p` vectors, recomputes `W_s^{\otimes d} p` via an independent loop/einsum contraction, asserts `p >= 0`, `|sum(p) - 1| <= 1e-10`, KKT residual, `Lam_n^*`, `C_5^{2,4} == 0`, and Fekete subadditivity `L_d^* <= min_decomp`.
- **Sharp Decision Rules:**
  - **PROMOTE (to `wick` `d=7` `I_{3686}` + analytic `s -> u_1^+` bulk proof):** `p_2` / `p_2⊗p_3` (or non-`I_n` bulk) wins cleanly for all `r <= 1.04` across `d=4, 5, 6` with a **stable first-order crossing `s_cross(d) in (0.577, 0.600)`** AND non-decaying `Lam_d^*(r=1.005..1.02) >= 0.20` (confirming a real bulk phase protecting `[u_1, s_cross]`!).
  - **CLOSE `p_2`-bulk protection:** `I_367` (`d=5`) or `I_{1120}` (`d=6`) **beats `p_2^{\otimes k}` / `p_2⊗p_3` all the way down to `r = 1.005..1.02`** (meaning `L_n^*(u_1^+)` and `s_cross(n)` are already sliding toward `u_1^+` at `d = 5, 6`!). *(Honest caveat: even a `PROMOTE` is a finite-`n` structural discovery defining the proof target, NOT an all-`n` proof of $\Theta(C_7) < \vartheta(C_7)$.)*

---

### Move 11 (Secondary, `< 60 s` Local; Optional `wick` Follow-Up If Promoted) — Re-Scoped Surviving Sliver of `T1-C4-2`

1. **Move 11a (`S4`, `< 45 s` local, `N = 49`):** **Non-linear `minrk(Q_H)` search over `F_2, F_3, F_7`** (and rank-`<= 5` `Q`/`R` fitting matrices).
   - **Calibration:** Same solver must find **`minrk(G_27) <= 7`** (`< 9 = vt(G_27)`).
   - **What it proves:** `minrk_F(Q_H) <= 5` (`< vt(Q_H) = 5.216755`) **immediately refutes $\Theta(Q_H) = \vartheta(Q_H)$** (strictly **one-way** — kills the `Q_H`-quotient equality route, NOT $\Theta(C_7) = \vartheta(C_7)$!). Note linear `I+cA` already failed (`F_2:49, F_3:30, F_7:35, R:43`), so use genuine non-linear diagonal/off-diagonal optimization (`SAT/CP-SAT` or coordinate flip over `F_2/F_3` on `49×49` non-edges).
   - **Zero-shared-code verifier:** Independently check exact rank over `F_p` (Gaussian elimination in `Z/pZ`), diagonal all-nonzero, and zero on every non-edge of `Q_H`.
2. **Move 11b (`S4 × S6`, `< 60 s` local OR `wick` for large powers):** **Exact fixed-type `C_5[q]` gap at true `p*_Lov = (0.700903, 0.013184, 0.010228, 0.008450, 0.267235)`** (`lambda = 0.141752`, `theta_w = 367.5886`, `367.5886^{1/5} = 3.2589102`).
   - Do **NOT** use `q/|q|` or re-test `H_f^F(C_5[q])` (already `371 > 367.5886`).
   - Test only whether exact `S_n`-symmetrized type-`p*_Lov` independent-set / zero-loss `H - n lam` asymptotics indicate `C(C_5, p*_Lov) = lambda` (`=> Theta(C_7) >= 3.2589102`, beating `C23 d=700`!) vs `< lambda` (sealing `H_6` + yielding a non-$\vartheta$ Vrana point on `C_5[q]`). *(Escalate to `wick` only if small rational approximants near `p*_Lov` show non-trivial growth past `d=5..7`.)*

### Analytic Consequence of A1's `A_phi` Alarm for Seam `S1`
Because `A_phi/c = 0.0304..0.0594 >= 0.017890` on `P_2, n3_base, P_3`, and `I_33 s=0.560` (`93%–100%` asymmetric 3-support rows), **do not spend another minute trying to prove `R_phi >= cn` or `R_lin_avg >= cn`**. Any viable all-`n` `S1` upper-bound proof MUST operate on a **zero-loss** functional of `H(p) - n ln vt`:
- Either (i) an analytic lower bound directly on the **exact `L_n^*(s)` free-energy envelope / `u_1^+` bulk slope** (informed by Move 10), OR
- (ii) a genuinely **non-polymatroidal, non-Bucket-07** upper bound on the exact conditional total correlation $\mathbb{E}_{X\sim p}[\mathrm{TC}(q_X)]/n$ in T1's exact identity $H(p) - n\ln\vartheta = n\ln(7/\vartheta) - \mathbb{E}_X[\sum D_{\mathrm{KL}}(q_{X,i}\|\mu_{u_1}) + \mathrm{TC}(q_X)]$.

---

## 4. Explicit DO NOT RUN List (Zero Compute Wasted)

- **`R_lin_avg` / `w_eff` as a standalone zero-gap `S1` target** (demands `0.0419..0.0608/c`, `2.3×–3.4×` full corridor).
- **`R_phi` as a guaranteed `< 0.01789`-loss bound near `u_1`** (`A_phi/c = 0.0304..0.0594` triggered kill bar).
- **Naive 2-body / polymatroidal / Shearer bounds on `TC(q_X)`** (collapses into Bucket 07 `3.5`).
- **`q/|q| = [359,19,8,8,348]/742`** in place of `p*_Lov = [0.700903, 0.013184, 0.010228, 0.008450, 0.267235]` (misses `theta_w = 367.5886`).
- **`H_f^F(C_5[q])`** (already proved `= 371 > 367.5886`, `Step-19 Thm D1`) or **linear `I+cA` on `Q_H`** (already `>= 30`).
- **Previously closed items:** `T1-C3-L` (Move 7c), `T1-C3-U` (Liouville/`Stage25Records.lean`), `deg1=0` (Move 7b), `T2-C3-1` Voronoi `I_V/E_p`, `exp206`/`exp211` lifts (`S2_COLLAPSE`), `CS41-All-s-PR` exact `pr`, `(\Sigma_7, \sep)` (`3.25884409` cap), and Move 6c near-uniform `P_6/P_7` Track W.
