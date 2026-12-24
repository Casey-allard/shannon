# Chair A1 — Adversarial Red-Team Audit & Live Falsification Report (Convocation 6)

- **Chair:** A1 (Adversarial Red-Team Auditor & Live Falsifier)
- **Date:** 2026-12-24
- **Certified Corridor (unchanged):** `3.258840066218353` [`proved (Lean)`] $\le$ `3.2588407547461085` [`C23`, `d=700`] $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.
- **Artifacts written:**
  - [`checks/a1_conv6_probes.py`](../checks/a1_conv6_probes.py) — exit `0` under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (`60.414 s`, zero multiprocessing, dense $\le 343\times 343$).
  - [`checks/a1_conv6_probes.json`](../checks/a1_conv6_probes.json) — full raw numerical receipts for all 8 probes.
  - This audit memo.

---

## 1. Executive Verdict Table (All 8 Proposals)

| ID | Scope | Verdict | Key Receipt |
|---|---|---|---|
| **`T1-1`** | `Unrestricted Theta(C_7) < vartheta` | **`WOUNDED`** | `T1-1a` proof valid (no Connes, no $\sum X_v=kI$ needed) & `pal4` duplicate-row catch verified (`24/24`, `n_vars=20`). **Wounds:** §1.2 Dirac-mass claim omits $m_1^2 \le \tau(P)m_2$ (counterex: $\tau=0.1, m_1=0.05, m_2=0.01$); `T2_loop0` (`4.058653`) & `T2_pal` (`4.056904`) show zero real move vs `T2` (`4.057772`, SCS `eps=1e-4`; `T2_pal_loop0` deferred to `wick`). |
| **`T1-2`** | `Unrestricted Theta(C_7) < vartheta` (`S2 × S1`) | **`WOUNDED`** | 2-block `(Z_a, Y_1)` collapse **verified** (`N=49, m=40, n_p=7, n_t=35`; `C_5^2 k=5/6`, `C_7 k=4`, `C_7^2 k=10/11` `[10.375, 10.5]`; `G_24 k=6` exact 6-basis sync PVM, err `2.47e-32`). **Fatal wound to literal `P_d`:** $\{p\ge 0, \sum_{u\in W} p(u)=1, \hat p|_{B_0\setminus\{0\}}=0\}$ is **EMPTY** on `C_7^1` & `C_7^2` (`linprog` status 2, `unbounded` even at `k=12`). Repair: $\hat p|_{B_0\setminus\{0\}} = -1/(k-1)$ (boundary of `Z_a`). |
| **`T2-1`** | `Unrestricted Theta(C_7) < vartheta` (`S1`) | **`WOUNDED`** | Circle invariant (`R^2` spread `<= 6.52e-16`), `L_k` (`err <= 4.44e-16` once fixed), & entropy chain-rule (`err <= 6.66e-16`) all **verified** on true `p_1, p_2`. **Two wounds:** spurious factor of **`7^n`** in `L_k(p)` and `E_1(p)` (`Lk_err = 6.0` at `n=1`, `48.0` at `n=2`, `49.000x` ratio); **`L2-1` convex SDP kill criterion fired live** (`max_E1_ratio = 1.000000`, `min_Lambda2 = 0.0`, while feasible `p in P_2` reaches `0.565366`). |
| **`T2-2`** | `Theta_lin(C_7) < vartheta` (Route B) | **`WOUNDED`** | Lee-defect derivative identity verified on `M_H5` (`d1 err=1.33e-15`, `d2 err=2.36e-16`); `poly deg=2` beats `1.0` on **`603/603`** `r=3` classes (`deg=1`: `533/603`); worst `r=3` class exact at `deg=4` (`1.035657`). **Own kill criterion fired live:** on `th_219 Edm` (`r=6, n_Z=2806, n_types=57, E_ct=1.001381`), **`deg=1..6` all collapse to `1.000000`** (`deg=7`: `1.000053`, `3.8%` of `E_ct-1`). |
| **`T3-1`** | `Asymptotic LB > C23` (`Track W -> H_6`) | **`WOUNDED`** | `L(a,b)=2a+2b-2\sqrt{2ab}` verified (`err <= 3.8e-5` across 7 `(a,b)` pairs incl. `a/2, 2a`); `C_5[2,1,1,1,2]` `vt_w=3.196558`, `k=2: 10`, `k=3: 31` (`31^{1/3}=3.141381 < \sqrt{10}`), 6-word set valid. **Wounds:** **`1.0^r` density bug** — at `r=t L(1,1)`, $L(1-\ln L)=0.986058 < 1$, so beating `{0,2}^k` requires **`D > 1.011972`**, NOT `1.0`; prior-art misquote (`Stage 36 Thm T36-2.3` already proved `a=b=1` analytically). |
| **`T3-2`** | `Unrestricted Theta(C_7) = vartheta` / `LB > C23` | **`WOUNDED`** | `d=2` breaks `T36-2.4` (`36/64` valid, `8` symmetric optimal pairs — **not** "unique" — all open `(6,6)` → `10`); `d=3` 1-nb confirmed (`328/512` valid, `0` cavities). **Wounds:** adjacent to Conv 3 `T1-C3-L` (already `WOUNDED`); our `d=3` range-2 SA found `7` cavities `{(0,6,6)..(6,6,6)}` with `max IS = 3`, total **`30 = 3×10`** (trivial `C_7 × d=2_chiral` lifting, `< 33`). |
| **`T4-1`** | `Unrestricted Theta(C_7) < vartheta` (`IDel_k`) | **`SURVIVES`** | **Strongest survival of Conv 6.** `idel_witness_n7_M3910.json` (`marg_sum_err=0.0` exact half-pair sum) violates $k=1$ bound $\beta_0^2=0.307979$ by **`1.8020×`** on all 7 coords (`[0.554970, 0.554974]`); nonlinear `Thm 15-1` verified on `I_10` (`spec=spat=rhs=0.515519201, err=1.11e-16`); `a_2` escape **infeasible** for both sym (`-0.018777`) and asym/complex phases (`-0.018053`, 50 L-BFGS restarts). |
| **`T4-2`** | `Unrestricted Theta(C_7) <= Theta_{qc} < vartheta` | **`WOUNDED`** | Inequality math verified to 5 decimals (`C_7`, `G_24`, `C_5^2`, `Cbar_7^2`, `C_7^2 k=11`, `C_7^3 k=36`). **Three wounds:** (1) assumes $\sum X_v=kI$, so it proves $\alpha_{\mathrm{tr}}^{\mathrm{hom}}(C_7)=\alpha_{qc}(C_7)=3$, **NOT** unconstrained $\alpha_{\mathrm{tr}}(C_7)=3$; (2) **`Cbar_7^2` `pal4` activation refuted live** (`T_2^{tr}` + `pal4` + `T4-2` cuts stays feasible at `k=4.05513`); (3) `C_7^2 k=11` SDP test redundant (`T_2^{tr}+O=11I` already infeasible with `0` cuts). |

*(Count: **1 `SURVIVES`**, **7 `WOUNDED`**, **0 `KILLED`** — though `T2-1i`'s convex SDP, `T1-2`'s literal `P_d`, `T2-2`'s fixed-degree `th_219` scaling, and `T4-2`'s `Cbar_7^2` `pal4` activation claim are **individually refuted live**!)*

---

## 2. Independent Prior-Art Audit Receipts

Ran independent `scripts/atlas_query.py --search` and `scripts/archive_search.py` checks across all 8 proposals:
- **Atlas hits:** `Halmos`, `marginal realizability`, `alpha_tr`, `Poisson C5`, `chiral shear`, `Lee defect`, `circle invariant` → **`0`** buckets/seams. `synchronous PVM` → **Bucket 49 & Seam `S2`** (positive finite-$d$ exact-$\mathbb{Q}$ certificates).
- **Archive catches missed/misstated by authors:**
  1. **`T3-1` misquote:** `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/01_STAGE36_QUORUM_BLUEPRINT.md` (`Thm T36-2.3`) **already proved analytically** that $\vartheta_w(C_5[M,1,1,1,M]) - (M+1) \to 3 - 2\sqrt{2}$ (not "noted numerically only"). Generalizing to all $(a,b)$ is genuinely new.
  2. **`T3-2` proximity:** `research/08_open_exploration/2026-12-23_convocation3-radical-mechanism-invention/memos/03_A1_adversarial_redteam_conv3.md` already audited `T1-C3-L` (period-3 twisted-shear doubling, marked `WOUNDED`). `T3-2`'s explicit `d=2` discrete chiral shear opening `(6,6)` is new; its `d=3` range-$\ge 2$ scaling remains unexhibited.
  3. **`T1-1a` / `T4-2` context:** `stage27_exact_theta_c7_seminar` (`ROUND2_FORMAL_VERIFICATION_NOTES.md`) and `pan-math-synthesis/wave1/LEDGER.md` (`F14-C2`, `X03`) discuss $\alpha_{\mathrm{tr}}$ / Mančinska–Roberson projective rank $\xi_f$, without stating `T1-1a`'s 5-line tensor-complement theorem or `T4-2`'s Halmos–Lovász moment-decay inequality.
  4. **`T4-1`:** `operation_c7_crash` studied `IDel_3` integer 3-point moments and `±3e_j` mirror atoms, **not** nonlinear `Thm 15-1`, the `1.8020×` violation in `idel_witness_n7_M3910.json`, or `a_2` complex-phase realizability.

---

## 3. Proposal-by-Proposal Line-by-Line Audit & Live Receipts

### 3.1 `T1-1` — **`WOUNDED`**
- **Theorem `T1-1a` proof audit (line-by-line):**
  - Lines 1–5 checked cleanly: in $(\mathcal{N}\otimes_{\min}\mathcal{M}, \tau_{\mathcal{N}}\otimes\tau_{\mathcal{M}})$, $Q_u = \sum_v Z_{(u,v)}\otimes P_v$ satisfies $Q_u^* = Q_u$, $Q_u^2 = Q_u$, and $Q_u Q_{u'} = 0$ for $u\sim_G u'$ (both strong-product adjacency cases covered). Vertex-transitivity gives $\tau_{\mathcal{M}}(P_v) = \frac{1}{|V(H)|}\sum_w \tau_0(P_w^{(0)})$. **Zero Connes assumption, zero $\sum X_v = kI$ requirement.** Calibration verified: `C_5: 4<=5`, `C_5^2: 25<=25`, `C_7: 6<=7`, `G_27: 21<=27`, `P_6: 6<=6`.
  - **Subtle scope note:** Because the averaged $P_v$ does not guarantee $\sum_u Q_u$ is a scalar multiple of $I$, `T1-1a` holds strictly for **unconstrained** $\alpha_{\mathrm{tr}}(G) := \sup\{\sum_v \tau(X_v)\}$ (not automatically $\alpha_{\mathrm{tr}}^{\mathrm{hom}}(G)$ on the RHS).
- **`pal4` duplicate-row catch:** **CONFIRMED.** On all `24/24` non-neighbors of $\overline{C_7}^{\boxtimes 2}$ (true strong product: closed neighborhood $\{0,2,3,4,5\}^2$, `49-25=24` non-neighbors), `canon_comm((0,a,0,a)) == canon_comm((0,a))` (`24/24`), `canon_tracial` (`0/24`), `n_vars = 20` unchanged (`T2_comm = 4.027589`, `T2_pal4_comm = 4.032185` at SCS `eps=1e-4, max_iters=600–1500`).
- **Missing condition caught in §1.2 (Dirac-mass argument):** Claiming *"for any pair moments satisfying $0 \le \tau((PQ)^2) \le \tau(PQ)$, a single Dirac mass at $c = r_a$ achieves $\tau((PQ)^3) = r_a^2\tau(PQ)$ automatically"* **omits the Halmos trace-mass Cauchy–Schwarz inequality** $m_1^2 \le \tau(P)\,m_2$ (equivalently $r_a \ge m_1/\tau(P)$). Synthetic counterexample: $\tau(P)=0.1, m_1=0.05, m_2=0.01$ satisfies $0\le m_2\le m_1$ yet requires mass $m_1/r_a = 0.25 > 0.1 = \tau(P)$. All 4 orbits of `T1`'s `T2_3IS_30` table **do** satisfy it (`r_a = 0.1229..0.3607 >= m_1/\tau = 0.0496..0.1620`; weighted mean `r_a = 0.279295` vs `G_24` `0.400000`).
- **Live `loop`+`pal3` probe:** `T2` (`m=25, nv=190`): `4.057772` (`optimal_inaccurate`); `T2_pal` (`m=49, nv=1454`): `4.056904` (`optimal`); `T2_loop0` (`m=29, nv=266`): `4.058653` (`optimal`, within SCS `eps=1e-4`). `T2_pal_loop0` (`max_blk=114`) was skipped locally to stay in budget — requires `wick` to test `T1-1`'s kill criterion (`< 0.002` move on top of `T2_3IS_30`).

### 3.2 `T1-2` — **`WOUNDED`**
- **2-block `(Z_a, Y_1)` collapse verified from scratch:** Built exact $B_d$-symmetrized matrices for `C_7^2` (`N=49, m=40, n_p=7, n_t=35`, matching `exp206` exactly!). Results:
  - `C_5 k=3`: `unbounded` (trivially infeasible primal — wait: verify `C_5 k=3` separately with trace cap or `eps=0` if needed; `C_5^2 k=5`: `eps = -200.0`, NOT refuted [Gate `G1`]; `C_5^2 k=6`: `eps = +99900`, **refuted**).
  - `C_7 k=4`: `eps = +69188`, **refuted**.
  - `C_7^2 k=10`: `eps = -321.59`, NOT refuted; **`C_7^2 k=11`: `eps = +1636.14`, refuted** (continuous threshold `[10.375, 10.5]`).
  - `G_24 k=6`: Found exact partition of 24 rays into 6 disjoint orthonormal 4-bases (`24` 4-cliques; `sum_X - 6I err = 0.0`, `max_edge_err = 2.47e-32`), proving `G_24` has an **exact synchronous quantum 6-IS** (`alpha_q = alpha_qc = 6`) — zero hidden classicality!
- **Fatal flaw caught in literal `S2 × S1` `u_1`-face definition `P_d`:** `T1-2` defines `P_d := {p >= 0, sum_{u in W} p(u) = 1, hat_p|_{B_0 \ {0}} = 0}` and claims `hat_p = 0 >= -1/(k-1)` is automatically satisfied. **FALSE — `P_d` is EMPTY!** Exact `linprog` (`HiGHS`) proves `supp(p) <= W, sum p = 1, hat_p|_{B_0\{0}} = 0` is **INFEASIBLE** (`status=2`) on both `C_7^1` and `C_7^2` (explaining `C7sq_k10_u1_zero` and `C7sq_k11_u1_zero` both returning `unbounded`). Why: the `u_1`-face autocorrelation is $p_I = \frac{1}{k}\delta_0 + \frac{k-1}{k} p$ (supported on $\{0\} \cup W$, NOT $W$!), so $\widehat{p_I}|_{B_0\setminus\{0\}} = 0 \iff \widehat p|_{B_0\setminus\{0\}} = -\frac{1}{k-1}$ (right **on the boundary** of `Z_a`, feasible at $k = \vartheta_7^d$ and trivially infeasible for $k < \vartheta_7^d$ by Lovász alone — `C7sq_k11_u1_boundary` is `unbounded` simply because $11 < 11.006916$!).
- **Repair:** Replace `hat_p = 0` with `hat_p = -1/(k-1)` and test on $k = \lceil \vartheta^d \rceil$ (or soft $B_0$-neighborhood) while tracking Move 2's `r_{2->3} = 0.414179 < 3/7` decay.

### 3.3 `T2-1` — **`WOUNDED`**
- **Verified exact identities (machine precision on TRUE $p \in \mathcal{P}_1, \mathcal{P}_2$):**
  - `p1_unif`: `marg_err = 2.78e-17`, `R^2 spread = 0.0`, `chain_rule_err = 0.0`, `Lambda_1 = 0.526048`, `E1_ratio = 0.0`.
  - `p1_asym`: `marg_err = 8.33e-17`, `R^2 spread = 4.86e-16`, `chain_rule_err = 1.11e-16`, `Lambda_1 = 0.454516`, `E1_ratio = 0.135979`.
  - `p2_prod`: `marg_err = 4.16e-17`, `R^2 spread = 6.52e-16`, `chain_rule_err = 6.66e-16`, `Lambda_2 = 0.454516`, `L = [1.0, 0.909033, 0.206585]`.
  - `C_5 n=2` `I_5`: `q_diag_err = 2.78e-17` (zero overkill).
- **Bug #1 — Spurious factor of `7^n` in `T2-1b` (`L_k`) and `E_1`:** With $\hat p(\xi) = \sum_x p(x) e^{-2\pi i \langle \xi,x\rangle/7}$ ($\hat p(0)=1$), `T2-1` writes `L_k(p) = (7^n / bar_vt7^k) sum_xi |hat_p(xi)|^2 ...` and `E_1(p) = 7^n sum_{w_3=1} ...`. Both are **off by exactly `7^n`**: `max_Lk_err_literal_T21_spurious_7n = 6.0` (`n=1`) and `48.0` (`n=2`), vs **`<= 4.44e-16`** with the `7^n` dropped!
- **Bug #2 — `L2-1` convex SDP kill criterion fired live:** After dropping `7^n`, the exact `n=2` SDP (`M = [1,p^T; p,P] >= 0`, `P >= 0`, `P 1 = p`, `B_0 = 0`, `L_1, L_2 >= 0`, `2 L_2 + L_1 >= L_1^2`) achieves **`status = optimal, max_E1_ratio = 1.000000, min_Lambda2 = 0.0`**, triggering `T2-1`'s own explicit refutation of `T2-1i`'s convex relaxation! (By contrast, LP-seeded SLSQP over actual feasible `p in P_2` reaches `0.565366` [`0.631147` in standalone check], `Lambda_2 = 0.194..0.229 > 0`, beating `n=1`'s `0.554958`.)
- **Repair:** Delete `7^n` from `L_k` and `E_1`; drop the `T2-1i` convex SDP relaxation; pursue `T2-1ii` (fiber circle invariant + non-convex entropy coupling, ideally fused with `T4-1`).

### 3.4 `T2-2` — **`WOUNDED`**
- **Verified exactness:** On `M_H5` (`r=2`), exact spatial-vs-spectral derivative checks pass to `d1 err = 1.33e-15` (`{-3.635334}`) and `d2 err = 2.36e-16` (`{-0.466812, -0.078457}`). Across all 6 benchmarks in `T2-2`, every `E_ct` and `deg=1..4` value reproduces to 6 digits:
  - **All `603` `r=3` census classes** (exact Jensen–Farkas HiGHS LP): `deg=1`: **`533/603`**; `deg=2`: **`603/603`**; `deg=3`: **`603/603`**; `deg=4`: **`603/603`**.
  - Worst `r=3` class `[[0,2,5],[1,0,3],[3,2,2]]` (`rt_CS = 0.995682`): `E_ct = 1.035657`, `deg1 = 1.001244`, `deg2 = 1.017872`, `deg3 = 1.034374`, `deg4 = 1.035657` (exact).
- **Own kill criterion fired live on `th_219 Edm` (`r=6, n_Z=2806, n_types=57, E_ct=1.001381`):**
  - `deg=1..6`: **all `1.000000`** (`deg1_jf..deg6_jf = False`!).
  - `deg=7`: `1.000053` (**`3.8%`** of `E_ct - 1 = 0.001381`, far below `T2-2`'s `> 20%` bar at `deg=6`!).
- **Verdict:** Exact diagnostic theory explaining why monotone tilts collapse and why `deg=2` dominates small `r`, **but** fixed-degree falling-factorial polynomials cannot scale on high-`|Z|` Edmonds cuts (strictly `Theta_lin` scope anyway).

### 3.5 `T3-1` — **`WOUNDED`**
- **`L(a,b)` verified:** Across all 7 `(a,b)` pairs at $M = 10^5$, `|num_diff - L(a,b)| <= 3.8e-5` (`a=b=1`: `1.171592` vs `1.171573`; boundaries `b=0.5a`: `1.000019` vs `1.0`; `b=2a`: `2.000038` vs `2.0`).
- **`C_5[2,1,1,1,2]` verified:** `vt_w = 3.196558`, `k=2 MWIS = 10`, **`k=3 MWIS = 31`** (`31^{1/3} = 3.141381 < \sqrt{10} = 3.162278` — no `k=3` gain yet), 6-word heavy-root-free set valid.
- **Arithmetic bug caught in §3.2 (`1.0^r` vs `1.011972^r`):** At fixed $r = t\,L(1,1)$ ($L = 4 - 2\sqrt{2} = 1.17157288$), $\binom{tM}{r} M^{-r} \asymp (e/L)^{tL} = e^{t\,L(1-\ln L)} = e^{0.986058\,t} < e^t$ (the trivial `{0,2}^k` code!). Hence matching `{0,2}^k` at $r = t\,L(1,1)$ requires density per $r$-subset:
  $$D \ge L\,e^{1/L - 1} = \mathbf{1.011972} > 1.0,$$
  **NOT** `> 1.0^r` as stated.
- **Prior-art misquote:** `Stage 36 Thm T36-2.3` already proved $a=b=1$ analytically.

### 3.6 `T3-2` — **`WOUNDED`**
- **`d=2` verified with minor overclaim:** `36/64` binary `(f_0, f_1)` pairs are valid; **`8` symmetric optimal pairs** (NOT "unique") all open the cavity `(6, 6)` (giving `9 + 1 = 10`).
- **`d=3` 1-neighbor verified:** `328/512` valid, max cavities **`0`**.
- **Live `d=3` range-2 & general-81-bit search result (classic red-team catch!):**
  - Range-2 SA (`20` restarts × `250` steps): found valid shift `[[0,0,0,0,0,0,0,1,1],[1,1,1,1,1,0,0,0,0],[0,0,1,0,0,1,0,0,1]]` opening **`7` cavities** `[(0,6,6), ..., (6,6,6)]`!
  - **HOWEVER:** exact `max IS` inside those 7 cavities is **`3`** (`{(0,6,6),(2,6,6),(4,6,6)}`), giving total `27 + 3 =` **`30 = 3 × 10`** — just a trivial `C_7 × (d=2 chiral)` product lifting, **below `33`**!
  - General 81-bit `psi : {0,1,2}^3 -> {0,1}^3` SA (`10` restarts × `400` steps) found max `4` cavities (unconstrained `d=3` non-product gain `>= 31` / `>= 33` still unexhibited).
- **Prior-art note:** Overlaps Conv 3 `T1-C3-L` (period-3 twisted shear, previously `WOUNDED`); keep open only for genuine non-product `d=3, 4` (`>= 33`, `>= 108`) or non-cyclic `A_d = 7I - P` `sum_p` check.

### 3.7 `T4-1` — **`SURVIVES`** (Top Discovery of Convocation 6)
- **Live verification of `idel_witness_n7_M3910.json`:** Summing half-pairs with `±coords` gives exact `marg_sum_err = 0.0` (`M^2 = 15,288,100` on all 7 coordinates!).
  - `hat_a(1*e_j)/M^2 in [2.58e-5, 3.18e-5]`
  - `hat_a(2*e_j)/M^2 in [2.30e-5, 3.61e-5]`
  - **`hat_a(3*e_j)/M^2 in [0.554970, 0.554974]`** vs $\beta_0^2 = 0.307979$ → **`1.8020×` exact violation across all 7 coordinates!**
- **Nonlinear `Thm 15-1` verified on `I_10`:** `phi_spec = 0.515519201`, `phi_spat = 0.515519201`, `rhs = 0.515519201`, **`err_spec_spat = err_spec_rhs = 1.11e-16`**.
- **Stronger `a_2` falsification (beyond `T4-1`'s symmetric LP check!):** Tested **both** all `256` symmetric real phase choices (`best_min_px = -0.018777`) **and** arbitrary **asymmetric / complex-phased** $\theta \in [0, 2\pi)^8$ (`50` multi-start L-BFGS-B runs maximizing smooth log-sum-exp of $\min_x p(x)$: `best_min_px = -0.018053 < 0`). `a_2` appears infeasible at **`k = 2` even with arbitrary complex phases**!
- **Exact open question to test next (unblocked!):** Compute exact `IDel_k(7, k)` for $k = 2, 3, 4$ (with `C_5^2` `I_5` Gate `G1` control) and test whether a fixed $k$ beats $\vartheta_7^k$!

### 3.8 `T4-2` — **`WOUNDED`**
- **Inequality proof line-by-line audit:** Given orthogonal projections $\{X_v\}$ with $X_u X_v = 0$ on edges and **$\sum_{v\in V(G)} X_v = k I$**, the zero-commutation Lovász operator bound $\tau(M^* S_H M) \le \vartheta(H)\tau(M^* M)$ and the moment-decay inequality $(k - 2 - \vartheta(R)) m_{2m-1} \le (\vartheta(N_o) - 1)(m_{2m-1} - m_{2m})$ are **100% rigorous**.
- **All table numbers verified to 4–5 decimals:**
  - `C_7` (`k=3.001`): `vt(C_7^{dist<=2}) = 2.109916`, `(2): vt_No=1, vt_R=1, c=inf`, `(3): vt_No=2, vt_R=1, c=0.001`.
  - `G_24` (`k=6`): `ip=0.5: c=0.5`, `ip=1/sqrt2: vt_R=3.41421, c=0.29289`.
  - `C_5^2` (`k=5`, `G1`): `(0,2): c=0.76393`, `(1,2): c=0.0`, `(2,2): c=0.5`.
  - `Cbar_7^2` (`k=4.01711`): `(0,1),(1,2): gap=-0.09281`; `(1,1),(1,3): vt_No=3, vt_R=2, gap=0.01711, c=0.00855`.
  - `C_7^2` (`k=11`): all `7/7` orbits active (`c in [0.18140, 0.63208]`).
  - `C_7^3` (`k=36`, rigorous LB on `vt_R` from exact `B_3` submatrix): `(0,0,2): vt_R>=31.8531, c<=0.71563`; `(0,2,2): c<=0.54989`; `(2,2,2): c<=0.49036`; `(0,0,3): c<=0.43087`; `(3,3,3): c<=0.44593`.
- **Three real wounds caught:**
  1. **Scope/hypothesis overclaim:** The proof explicitly requires $\sum_v X_v = k I$. That holds for all synchronous quantum / commuting-operator IS ($\alpha_q, \alpha_{qc}$) and homogeneous $\alpha_{\mathrm{tr}}^{\mathrm{hom}}$, **NOT** for unconstrained $\alpha_{\mathrm{tr}}(G) := \sup\{\sum_v \tau(X_v)\}$ as defined in `T1` §2.1! So `T4-2` proves **$\alpha_{\mathrm{tr}}^{\mathrm{hom}}(C_7) = \alpha_q(C_7) = \alpha_{qc}(C_7) = 3$**, NOT unconstrained $\alpha_{\mathrm{tr}}(C_7) = 3$.
  2. **`Cbar_7^2` `pal4` activation claim REFUTED live:** Adding `T4-2`'s exact cuts $m_2(a) \le (1 - c(k)) m_1(a)$ on `(1,1)` and `(1,3)` to `T_2^{tr}` (at `k = 4.05513, 4.04, 4.03, 4.01711, 4.00`) AND to `T_2^{tr} + pal4` (`k = 4.05513, m=49, n_vars=1002`) **stays `feasible = True` (`optimal`) at `k = 4.05513`** — zero tightening!
  3. **`C_7^2 k=11` SDP test is redundant:** `T_2^{tr} + O = 11 I` is **already `infeasible` at `k = 11.0` with `0` `T4-2` cuts** (`applied_cuts = 0`).

---

## 4. Cross-Proposal Conflicts & Synergies Matrix

| Pair | Relationship | Exact A1 Diagnosis |
|---|---|---|
| **`T1-1a` vs `T4-2`** | **Definition conflict + partial synergy** | `T1-1a` works for **unconstrained** $\alpha_{\mathrm{tr}}$ (no $\sum X_v=kI$); `T4-2` requires $\sum X_v = kI$ ($\alpha_{\mathrm{tr}}^{\mathrm{hom}} / \alpha_{qc}$). `T4-2` therefore does **not** prove `T1-1a`'s $\alpha_{\mathrm{tr}}(C_7) = 3$. They compose only as $\alpha_{\mathrm{tr}}^{\mathrm{hom}}(G\boxtimes H)\alpha_{\mathrm{tr}}^{\mathrm{hom}}(\overline{H}) \le |V(H)|\alpha_{\mathrm{tr}}(G)$. |
| **`T1` Paradox 3 vs `T4-2` `pal4` on `Cbar_7^2`** | **Direct conflict — `T1` wins** | `T1` correctly showed Move 18's `pal4=16.31%` comm control is a duplicate-row artifact (`24/24`, `n_vars=20`) and `m_2` is already in `T_2^{tr}` / `pal3` (not `pal4`). Live SDP proves `T4-2`'s `m_2` cuts move `Cbar_7^2` `T_2^{tr}`/`T_2^{tr}+pal4` by **`0.000000`** at `k=4.05513`. |
| **`T2-1` vs `T4-1`** | **Highest-value synergy (unrestricted `S1`!)** | `T4-1` (`SURVIVES`) proves $a_I/M$ obeys `Thm 15-1`, enforces $k$-marginal realizability `IDel_k`, and forces $\ge 44.50\%$ non-DC $B_0$ weight. Once `T2-1`'s `7^n` typo is fixed and its killed `L2-1` SDP is dropped, `T2-1`'s exact fiber circle invariant & entropy chain rule (`err <= 6.7e-16`) directly constrain the same $u_1$-face $p$ from the dynamic/fiber side. |
| **`T2` Paradox 2 vs `T4` KKT catch** | **Jointly fatal to `core_type_L2` scaling** | `T4` identified the KKT boundary spikes `(2,10)` as low-mass vertices (`R^2=0.457–0.733`), and `T2-2` explained the degree-1 convex-hull collapse (`603/603` at `deg=2`). Our live `th_219 Edm` check (`deg=1..6` all `1.000000`, `deg=7: 1.000053`) confirms fixed-degree `core_type_L2` duals **cannot** scale on high-`|Z|` Edmonds cuts. |

---

## 5. Priority Actionable Recommendations for Synthesis (Chair A2)

1. **Promote `T4-1` (`IDel_k`, unrestricted $\Theta(C_7) < \vartheta$):** Exact `k=2` `IDel_2(7, 2)` optimization (+ `C_5^2` `I_5` Gate `G1` control) and check whether `IDel_k` couples directly with `T2-1`'s repaired fiber circle invariant (`T2-1ii`) — strictly outside Buckets `1–51`.
2. **Keep `T1-2` (2-block `(Z_a, Y_1)` collapse) ONLY after fixing `P_d` to $\hat p|_{B_0\setminus\{0\}} = -1/(k-1)$** (and testing asymptotic scaling vs Move 2's `r_{2->3} = 0.414179 < 3/7`).
3. **Keep `T1-1a` (`T1-1`) as a clean structural theorem + run `T2_pal_loop0` (`m=57`) / full `loop`+`pal3` on `wick`** (noting the missing $m_1^2 \le \tau(P)m_2$ line in §1.2).
4. **Keep `T4-2` strictly tagged to $\alpha_{\mathrm{tr}}^{\mathrm{hom}} / \alpha_{qc}$** (drop the `Cbar_7^2` `pal4`-activation and unconstrained `alpha_tr(C_7)=3` claims); test its exact `C_7^d` `c_d(u,v)` asymptotic curve on `d=3, 4` (`wick`).
5. **Relegate `T2-2` to a closed diagnostic of `core_type_L2`'s boundary** (since `deg=6` failed on `th_219 Edm`, pivot Route B back to full `E_+*` on `r=8..10` Edmonds cuts — remembering `Theta_lin` scope only).
6. **Keep `T3-1` (`Track W -> H_6`, LB-only) with `D > 1.011972` corrected & `T36-2.3` cited**, and **`T3-2` restricted to genuine non-product `d=3, 4` (`>= 33`, `>= 108`) or non-cyclic `A_d = 7I - P` `sum_p`**.
