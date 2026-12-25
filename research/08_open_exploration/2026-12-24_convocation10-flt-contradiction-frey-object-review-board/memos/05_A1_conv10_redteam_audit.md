# Chair A1 — Adversarial Red-Team Audit & Live Falsification Report (Convocation 10)

_Chair: **A1 (Adversarial Red-Team Auditor & Live Falsifier)** · Date: 2026-12-24 · Anchor: `origin/main` `95aa81a9f` (post-Move 40)_  
_Probe Script:_ [`checks/a1_conv10_probes.py`](../checks/a1_conv10_probes.py) · _Receipts:_ [`checks/a1_conv10_probes.json`](../checks/a1_conv10_probes.json)  
_Run Command:_ `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" python3 -B -W error checks/a1_conv10_probes.py`  
_AST Self-Check:_ **`0` zero-matmul violations** · _Runtime:_ **`1.028 s`** · _Exit Code:_ **`0`** (zero warnings; single-threaded; no repo files modified outside `checks/a1_conv10_probes.{py,json}` and this memo).

---

## 1. Executive Verdict Scorecard

| Verdict | Count | Claims |
| :--- | :---: | :--- |
| **`SURVIVES (proved)`** | **7** | `Thm T1-A2` (cubic minimal polys & `C_5^4` KF factorization), `Thm T1-A3` (`Cay(S_5,S_{12})` / `Cay(S_7,S_{30})` exact `K_4`/`K_8` & shift isolation), `Thm T2-M2*` + `M40A-1` (`367·vt_7^{d-5}` audit), `T3-1b` (**`Q_H^+`** 32-regular supergraph — **brand new in archive!**), `T3-3` (`Thm T3-STRESS`: `KF_chiral` & `I_3(f)` kill fixed-$k$ $\mathcal{P}_k^{\mathrm{stat}}$), `T4-1a` (tilted-handle Bessel constants & Taylor expansion), `T2-Ribet-2` (conditional support lower bounds) |
| **`SURVIVES`** | **3** | `Thm T1-A1` (exact Frey state & `C_5^4` KF `m_shift` trap; gap to slow $\varepsilon_n \to 0$ properly disclosed), `Thm T1-B2` (`B16+B38+B39` exclusion -> $\Theta_{\mathrm{tr}}$ & `Track M` $\Theta_{\mathrm{mix}}$; caveat on `M40A-1` & `W32.3`), `Prop T2-Ribet-3` (replica escape `4/9` & $z_3$ Fourier bound; minor $z_3$/$w_3$ notation nit) |
| **`WOUNDED`** | **6** | `Thm T1-B1` (`odd-F_1` uniform `(-1)^r` sign-flip claim **false** at `k=2, r=1`; rest of `H_9` anatomy survives), `Thm T2-Ribet-1` (missing factor $\vartheta_q$ in $k=1$ formula + **undisclosed prior art** in `c7_new_math` Cycles 4/7/10; core descent holds to `4e-16`), `T3-1a` (`Thm T3-1-NoGo` exact $M_T$ verified, pigeonhole unnecessary), `T4-1b` (finite-$n$ `1/n` factor breaks `2.92x` prose on `C_5^4` KF; asymptotic crossover is **`n >= 37`** on $C_7$), `T4-2` (`M_{U^2}=1.0` **breaks** on `KF_chiral`, `I_3(f)`, `I_3_chiral`, and `tau>=0.6`; `Q_slice=1.0` trivially inflated by constant-coord pinning), `T4-3A` (3-point `w_j` nonzero on `C_5^4` KF too — needs *independent-set* restriction), **`W32.3` unconditional overclaim in T1/T2/T4** (`overline{chi}_f(C_5)=2.5`, `overline{chi}_f(Cbar_7)=7/3 > sqrt(5)`) |
| **`KILLED` (as written)** | **2** | **`T3-0` literal co-homomorphism `Kbar_7 ⊠ Q_H <= C_7^3`** (**FALSE** — true map is **lexicographic** `Q_H[Kbar_7] <= C_7^3`, and `7\Phi(Q_H) <= \Phi(C_7)^3` needs blowup-homogeneity!); **`T4-4c` literal `X_0(Cbar_7)[0,3] = -0.07928`** (**FALSE** — `|d|=3` is an **edge** of `Cbar_7`, so `X_0(Cbar_7)[0,3] = 0`, and `X_0(Cbar_7)[0,1] = +u_1/7 = +0.079280` is already nonnegative!) |

*(Note: counting the cross-chair `W32.3` unconditional overclaim under `WOUNDED` above makes 7 `WOUNDED` items across 19 distinct sub-claims audited.)*

---

## 2. Prior-Art & Archive Novelty Audit (`atlas_query.py` + `ARCHIVE_INDEX.sqlite` read-only)

Dual checks executed across `scripts/atlas_query.py --open-seams` / `--search` (`tracial, Vrana, Q_H, Schrijver, Cayley, keyed, U3, Radon, tropical, Bessel`) and read-only SQLite FTS5 (`memory/ARCHIVE_INDEX.sqlite`, `mode=ro`):

| Item | Archive Hit? | Red-Team Finding |
| :--- | :---: | :--- |
| **`Q_H^+`** (`T3-1b`, `32`-reg, `16` non-edges, `2x+4y-z=0`) | **NO** (`0` hits for `"32-regular" AND "Q_H"`, `"2x+4y" AND "Q_H"`, `"16 non-edges" AND "Q_H"`, `"Q_H" AND "supergraph"`) | **GENUINELY NEW.** (`"Q_H+"` only matched punctuation in `cycle18`.) |
| **`T2-Ribet-1` `slice-Gram`** | **YES — prior art omitted by T2!** | Hits `c7_new_math/cycle4/algebra/cycle4_algebra.md`, `cycle7/CYCLE7_PLAN.md`, `cycle10/sift/cycle10_sift.md` (`G_{a,b}^{(k)} = <1_{I_{a_1..a_k}}, L_{u_1} 1_{I_{b_1..b_k}}>`). T2 must cite Cycles 4/7/10; the `k`-subset $\delta_n$-defect form is a clean generalization, not a blank-slate discovery. |
| **`T1-A1/A2`, `T2-A0` (`7 | |I|` / `P_Y` flatness)** | **Partial** | `c7_new_math/cycle17/banach/cycle17_banach.md` already proved the closed-form $P_Y(y)$ identity & non-integrality; T1/T2's explicit cubic minimal poly `t^3+7t^2-49t+49=0` proof is cleanly self-contained. |
| **`T1-B1` (`odd-F_1`)** | **Yes (Conv 7–9)** | Known seam from `convocation7` / Moves 39B–40C; the new contribution here is the explicit `V_+(5) ⊕ V_-(4)` `A_+/A_-` block decomposition and 3-coloring/induced-cycle anatomy. |
| **`T3-1-NoGo` / `KF_chiral` / `M40A-1`** | **NO** (`0` hits) | **GENUINELY NEW.** |
| **`F19-C2`, `P4-W3.4`, `B49`, `B16/B38/B39`** | Confirmed present | No chair silently duplicated `B16/B38/B39` or `P4-W3.4`. `T1-B2` and `T4-4b` converge cleanly on $\Theta_{\mathrm{tr}} / \Theta_{qc}^{\mathrm{NPA}\text{-}\omega}$ (Seam `S2 × S3`). |

---

## 3. Per-Claim Audit & Exact Probe Receipts

### 3.1 Chair T1 (Algebraic & Operator-Algebraic)

- **`Thm T1-A1` — `SURVIVES`:**
  - `C_5^4` KF trap verified exact: `||p_KF||_2^2 = 0.04` (`2.9240x` floor), `mu_pair`: `|supp|=105`, `||mu_pair||_2^2 = 0.0144` (`1.0526x`), `max|hat|_{B_0^4\0} = 1.12e-16`, `H_1/4 = 1.126607`, `H_2/4 = 1.060132`; **`m_shift` of `mu_pair`**: `|supp|=301`, **`||m_shift||_2^2 = 0.006336 < 5^{-8/3} = 0.013680` (`0.4632x`)**, `m_shift^T L_{u_1}^4 m_shift = 0.040000`, `max|hat|_{B_0^4\0} = 8.44e-17`, `H_1/4 = 1.365603`, `H_2/4 = 1.265377`.
  - Lovász-smoothed `q_n(y)` exact flatness: `I_10` (`max_err = 3.47e-18`, `sum_on_I = 0.22463093 = (vt_7/7)^2`), `I_33` (`max_err = 0.0`, `sum_on_I = 0.10646438 = (vt_7/7)^3`).
  - Anti-handwave gap properly disclosed (slow $\varepsilon_n \to 0$ does not imply $\hat\mu_\infty|_{B_0^k\setminus\{0\}} = 0$).
- **`Thm T1-A2` — `SURVIVES (proved)`:**
  - Minimal polys verified to machine zero: `poly_t_err = 0.0`, `poly_tb_err = -3.55e-15`, `poly_u1_err = 0.0`, `poly_s7_err = 0.0`.
  - Galois conjugates of $\vartheta_7$: `[3.317667207394, 1.274126679085, -11.591793886480]` (strictly distinct moduli).
  - Two-scale ratio: `rho_7(1) = 0.8019377358`, `rho_7(2) = 0.3568958679`, `rho_7(1)/rho_7(2) = 2.2469796037 = s_7^2 - 1`. Galois `p_1(2k mod 7)` vs `lambda_k/7`: `err = 3.33e-16`.
- **`Thm T1-A3` — `SURVIVES (proved)`:**
  - `Cay(S_5, S_12)`: `order=120, deg=12`, cycle types `{(2,):5, (2,2):5, (5,):2}`, `N(id)` deg hist `[(0,2),(2,5),(4,5)]`, shifts unique isolated (`deg=0`), `omega_exact=4`, `30` `K_4` cosets, `vt=30.0`.
  - `Cay(S_7, S_30)`: `order=5040, deg=30`, cycle types `{(2,):7, (2,2):14, (2,2,2):7, (7,):2}`, `N(id)` deg hist `[(0,2),(6,14),(10,7),(14,7)]`, shifts unique isolated (`deg=0`), `omega_exact=8`, `630` `K_8` cosets, `vt=630.0`.
- **`Thm T1-B1` — `WOUNDED` (parity sign-flip error; anatomy & blocks verified exact):**
  - **Verified exact:** `H_9\{1,4}` has `8` edges (`C_7` + chord `(0,5)`), `c(i)=i%3` is a valid 3-coloring, `4` triangles, `11` size-3 ISs with `[1,4,7]` unique containing `(1,4)`, `0` induced `C_7`s, `5` induced `C_5`s (incl. `[1,2,3,4,6]` and `[1,2,3,4,8]`), $\sigma=(0\,5)(1\,4)(2\,3)(6\,8)(7)$ automorphism (`cross_block_max = 0.0`), exact `A_+` (`5×5`, `A_+[1,3]=2.0`) and `A_-` (`4×4`, `A_-[1,3]=0.0`).
  - **Verified `odd-F_1` capture:** `k=2`: **`99.016%`** (`k*(vt-rt_k) = 0.009678`), `k=3`: **`98.985%`** (`k*(vt-rt_k) = 0.014010`). (Note minor wording fix: `odd-F_1`-only step `k=2->3` is `+0.000169`, slightly *smaller* than `k=1->2`'s `+0.000180`; only **full Schrijver** grew `+0.000132 -> +0.000170`.)
  - **WOUND (real math error):** Claiming *"any operator $\Delta_k$ supported exclusively on `odd-F_1` pairs flips sign by $(-1)^r$ on $V_+^{\otimes(k-r)} \otimes V_-^{\otimes r}$"* is **FALSE**. Live check: `X_{14}(e_{14}^+) = +1`, `X_{14}(e_{14}^-) = -1`, so $\sigma X_{14} \sigma = X_{14}$ (commutes with $\sigma$!). At `k=2, r=1` ($V_+ \otimes V_-$), the `odd-F_1` operator $X_{14}^{(1)} + X_{14}^{(2)}$ acts as **`+1`** on $e_{14}^+ \otimes v_-$ and **`-1`** on $v_+ \otimes e_{14}^-$ — NOT uniformly $(-1)^1 = -1$.
  - **Fix required before A2:** Replace "flips sign by $(-1)^r$" with "acts diagonally on each `F_1` coordinate with eigenvalue $+1$ on $e_{14}^+ \in V_+$ and $-1$ on $e_{14}^- \in V_-$, so an `odd-F_1` monomial on subset $S$ ($|S|$ odd) has sign $(-1)^{|S \cap \{j:\text{factor }j\in V_-\}|}$."
- **`Thm T1-B2` — `SURVIVES` (with 2 caveats):**
  - Clean `B16+B38+B39` exclusion yielding $\Theta_{\mathrm{tr}}$ (`S2`) and `Track M` $\Theta_{\mathrm{mix}}$ (`S6`).
  - **Caveat 1:** Must restrict `W32.3` ($\Phi(\overline{C}_7) \le \sqrt{5}$) to $\Delta_{C_5}(\mathcal{G})$ (see §4).
  - **Caveat 2:** Under `M40A-1`, Move 40A's `+2.43%` / `+2.58%` gain is pure `I_367 × Unif(Z_7^{d-5})`, not yet multi-fiber coupling.

### 3.2 Chair T2 (Analytic, Fourier & Entropic)

- **`Lemma T2-A0/A1/A2` — `SURVIVES` (with `W32.3` caveat in §4):**
  - `C_5^4` KF entropy inflation confirmed exact: `mu_pair`: `H_1/4=1.126607`, `H_2/4=1.060132`; `mu_q`: `H_1/4=1.137430`, `H_2/4=1.122960` (vs `ln sqrt(5) = 0.804719`).
- **`Thm T2-Ribet-1` — `WOUNDED` (missing $\vartheta_q$ factor + undisclosed prior art):**
  - **Core descent SURVIVES to machine zero** across all **13 live tests** (`C_5^2 I_5`, `C_5^4 KF` on `[0],[2],[0,1],[2,3],[0,2]`, **`C_5^6 I_3(f)`** on `[0],[3],[0,1],[4,5]`, `C_7^2 I_10` on `[0]`, **`C_7^3 I_33`** on `[0],[0,1]`):
    - `edge_zero_max = 0.0`, `diag_err = 0.0`, `min_eig_G >= -1.4e-17`, `min_eig_R >= -1.4e-17`, `defect_err <= 4.0e-16`, `max_res_over_bnd <= 0.161 <= 1.0`, `rho_b0_max <= 1.76e-16` on all $\delta_n = 0$ tests!
  - **WOUND 1 (formula error):** `T2-Ribet-1(4)` writes $\tilde{G}^{(j)}_{a,b} = \frac{1}{q} p_1(b-a)$. Live probe gives **`k1_p1_err = 0.1105572809`** on `C_5^2 I_5`, `C_5^4 KF`, and `C_5^6 I_3(f)` (`= (vt_5/5 - 1/5) p_1(0)` exact!). **Fix:** $\tilde{G}^{(j)}_{a,b} = \frac{\vartheta_q}{q} p_1(b-a) = \frac{1}{\overline{\vartheta}_q} p_1(b-a)$.
  - **WOUND 2 (prior-art omission):** `slice-Gram` already exists in `c7_new_math` Cycles 4, 7, and 10 (must cite explicitly).
- **`Thm T2-Ribet-2` — `SURVIVES` (conditional):**
  - Exact support lower bounds verified: `k=1: 3.6752, k=2: 13.4432, k=3: 49.1213, k=4: 179.5392, k=5: 656.5370`. Honest `2.8019^n` Regime A-III gap confirmed.
- **`Prop T2-Ribet-3` — `SURVIVES`:**
  - Replica escape on `p_KF`: **`max|rhat|_{B_0\setminus\{0\}} = 0.44444444444444453 = 4/9` exact**.
  - $z_3$ Fourier identity on `C_7^2 I_10`: `exact_err <= 3.09e-14` across 4 tested modes `(xi, eta)`, all `4/4` bounds hold (e.g., `(1,0),(0,1)`: `0.04355 <= 1.77569`; `(1,2),(6,5)`: `3.03087 <= 35.18122`). *(Minor notation nit: keep $z_3 = |I_n|^{-1}|\{\cdots\}|$ distinct from $w_3 = |I_n|^{-2}|\{\cdots\}|$.)*
- **`Thm T2-M2*` & `M40A-1` — `SURVIVES (proved)`:**
  - Verified directly against `move40a_i367_d8_patch_out.json`:
    - `beta=100`: `(5,3)=367.000001`, `(5,4)=367.000084`, `(6,3)=1217.583868`, `(6,4)=1217.584152`, `(7,3)=4039.538064`, `(7,4)=4039.538770`, **`(8,4)=13401.845702`** — ALL match **`367·vt_7^{d-5}`** (`13401.842960` at `d=8`) to relative error **`6.5e-10` .. `2.4e-7`**! (`(5,2)=367.010671`, `rel_diff=2.9e-5`, `kkt=9.0e-5`.)
    - `beta=1.0`: `(5,4)..(8,4)` ALL lock identically to ratio **`1.0015034887953`** × `367·vt_7^{d-5}` (`E_{d,k} = 0.00222696`); `(5,3)..(7,3)` lock identically to **`1.0045600`** (`E_{d,k} = 0.007109`).

### 3.3 Chair T3 (Constructive Combinatorics & Equality Rigidity)

- **`Lemma T3-0` — `KILLED` on literal product `Kbar_7 ⊠ Q_H <= C_7^3` (rest `SURVIVES`):**
  - **All 13 `move26_graphs.json` co-homomorphisms verified exact:** `Cbar7<=C5: T`, `Cbar7<=H8<=H9<=H12b<=H12<=C7: T`, `Kbar3<=H9bar<=H8bar<=Kbar3: T` (proving $\Phi(\overline{H}_8)=\Phi(\overline{H}_9)=3$ identically!), `C5<=H9bar: T`, `H9bar<=C7: T`, `C7<=G27bar: F`, `H12bar<=Kbar3: F`.
  - **`W32.3` correction verified:** `overline{chi}_f(C_5) = 2.5`, `overline{chi}_f(Cbar_7) = 7/3 = 2.333333 > sqrt(5) = 2.236068`.
  - **KILL (product-operator error):** Exhaustive check over all `7 × 49^2` pairs proves:
    - **`strong_Kbar7_boxtimes_QH_le_C73 = FALSE`!** In $\overline{K}_7 \boxtimes Q_H$, $(t_1, u)$ and $(t_2, v)$ with $t_1 \neq t_2$ are **always non-adjacent**, yet for $t = 1$, $(a_1-a_2, b_1-b_2) = (2, 3)$, the image difference $(-1, 0, 0)$ **is adjacent** in $C_7^{\boxtimes 3}$!
    - **`lex_QH_bracket_Kbar7_le_C73 = TRUE`!** The true co-homomorphism is the **lexicographic blowup** **$Q_H[\overline{K}_7] \le C_7^{\boxtimes 3}$**.
  - **Fix required before A2 (also affects `T1 Cor T1-B0` and `T4-4a`!):** Replace $\overline{K}_7 \boxtimes Q_H \le C_7^3$ with $Q_H[\overline{K}_7] \le C_7^3$. Note $Q_H[\overline{K}_7] \le \overline{K}_7 \boxtimes Q_H$ (not the reverse!), so deducing $7\Phi(Q_H) \le \Phi(C_7)^3$ for an *arbitrary* $\Phi \in \Delta(\mathcal{G})$ requires **additionally citing/proving blowup-homogeneity $\Phi(G[\overline{K}_m]) = m\Phi(G)$** (true for $\Theta, \vartheta, \overline{\chi}_f, \mathcal{H}_{\mathbb{F}}$, but **must not** be left tacit!).
- **`Thm T3-1-NoGo` (`T3-1a`) — `WOUNDED` (proof simplified; numbers exact):**
  - Exact DP confirms `C_5^5`: `prob_perm = 0.06832816`, `M_T_lb = 3.81966011 <= 29.005`; `C_7^7`: `prob_perm = 0.00912160`, `M_T_lb = 40.35533446 <= 630.0`.
  - **Minor tightening:** $I \times \sigma(I) \times \cdots \times \sigma^{q-1}(I)$ already lies **100% inside $T_{U_q}$** with $m = n$ (every coord cycles through all $q$ symbols!) — no pigeonhole needed.
- **`Q_H^+` (`T3-1b`) — `SURVIVES (proved)` (**brand new discovery!**):**
  - Exact pure-scalar HiGHS LP + backtracking verified: `|S_{Q_H}|=26`, `|S_{Q_H}^c|=22`, `alpha(Q_H)=4`, `omega(Q_H)=8`, `vt(Q_H)=vt'(Q_H)=5.2167547527` (`target=5.2167547527`), `vt(Q_Hbar)=9.3928126436` (`min_ne=+0.00348807`), `X'(Q_H)(a,b)=7 X_0(a) X_0(2b) X_0(2a+b)` (`err_on_E=1.62e-17`, exact 6 zeros `[(0,3),(0,4),(1,5),(3,0),(4,0),(6,2)]`), **`Q_H^+`: `deg=32, non_edges=16, matches S_or = True, alpha=4, vt=vt'=5.2167547527`**, `C_5` analogue `Q_{H_5}`: `deg=20, vt=vt'=sqrt(5)`.
  - *(Minor face-degeneracy note: our HiGHS basis put `X_0(Q_H)`'s negative entries `-0.00259948` at `[(3,6),(4,1)]` rather than T3's `[(0,3),(2,5)]` — same exact value on a degenerate optimal face.)*
- **`Thm T3-STRESS` (`T3-3`) — `SURVIVES (proved)`:**
  - `KF_quad`: `periods=4, b0_raw=1.0e-16, b0_bar=6.9e-17, raw_l2=2.9240x, bar_l2=0.8187x, H_cyl2/2=1.54012, bar_max_phat2=0.13090`.
  - `KF_chiral`: `periods=0, b0_raw=1.0e-16, b0_bar=5.7e-17, raw_l2=2.9240x, bar_l2=0.9064x, H_cyl2/2=1.52665, bar_max_phat2=0.10177`.
  - `KF_no_sub`: `periods=0, b0_raw=1.0e-16, b0_bar=5.7e-17, raw_l2=2.9240x, bar_l2=0.8187x, H_cyl2/2=1.53802, bar_max_phat2=0.10950`.
  - `I3_block` (`C_5^6, M=125`): `b0_raw=1.1e-16, b0_bar=5.7e-17, raw_l2=5.0000x, bar_l2=0.8933x`, **`H_cyl1 = H_cyl2/2 = H_cyl3/3 = 1.60943791243410 = ln 5` exact!**
  - `I3_interl`: `b0_raw=1.0e-16, b0_bar=6.2e-17, bar_l2=0.8667x, H_cyl2/2=1.58110, H_cyl3/3=1.54374`.

### 3.4 Chair T4 (Cross-Domain Provocateur)

- **`Thm T4-1a` — `SURVIVES (proved)`:**
  - Exact Bessel constants verified: `C_7: r_1=0.801938 (1-r=0.198062), r_2=0.356896 (1-r=0.643104)`; `C_5: r_1=0.618034 (1-r=0.381966)`; `G_27: evals={0, 1.2, 3.0}, r_1=0.400000 (1-r=0.600000)`. Taylor expansion error at `delta=1e-4`: `<= 4.79e-13`.
- **`Thm T4-1b` — `WOUNDED` (finite-$n$ `1/n` contradiction in prose):**
  - Inequalities `|supp(mu_n)| <= n|I_n|` and `Lambda_n(mu_n) <= Lambda_n(q_n)` hold **`True` on all 6 tests** (`C_5^2 I_5`, `C_5^4 KF`, `C_5^4 KF_chiral`, `C_5^6 I_3_block`, `C_7^2 I_10`, `C_7^3 I_33`).
  - **WOUND:** T4's calibration prose cites `2.92x` above `5^{-8/3}` on `C_5^4` KF — **that is `q_4(0) = 1/25`, NOT `||\mu_4||_2^2`!** Live receipts:
    - `C_5^4 KF`: `||\mu_4||_2^2 / 5^{-8/3} = 0.8187 < 1.0`, `1/(n|I_n|) / 5^{-8/3} = 0.7310 < 1.0`.
    - `C_5^4 KF_chiral`: `0.9064 < 1.0`.
    - `C_5^6 I_3_block`: `0.8933 < 1.0`, `1/(n|I_n|) / 5^{-4} = 0.8333 < 1.0`.
    - `C_7^2 I_10`: `0.7365 < 1.0` (`lam_raw=0.100692 -> lam_mu=0.063344`).
    - `C_7^3 I_33`: `0.5249 < 1.0` (`lam_raw=0.106584 -> lam_mu=0.031642`).
  - **Asymptotic crossover:** $n^{-1}\vartheta_7^{-n} > 7^{-2n/3} \iff 0.0980115\,n > \ln n$, which first holds at **`n >= 37`**! Move 41 tests on `P_4^stat, P_5^stat` cannot use `1/(n|I_n|) > q^{-2n/3}` as a finite-$n$ calibration check.
- **`T4-2` (`M_{U^2}, Q_slice, E_fib`) — `WOUNDED` (fails on `KF_chiral`, `I_3(f)`, `tau >= 0.6`, and `Q_slice` degeneracy):**

  | Set | `E_glob` | `M_{U^2}(0.5)` (`\|I_h\|`) | `M_{U^2}(0.75)` (`\|I_h\|`) | `Q_slice(0.5)` | `E_fib(k=2)` `[min, max]` |
  | :--- | :---: | :---: | :---: | :---: | :---: |
  | `C_5^4` linear | `1.0000` | `1.0000` (`25`) | `1.0000` (`25`) | `1.0000` | `[1.0000, 1.0000]` |
  | `C_5^4` `KF_quad` | `0.3600` | `1.0000` (`5`) | **`0.3600` (`25`)** | `1.0000` | `[0.8000, 1.0000]` |
  | `C_5^4` `KF_cubic` | `0.4880` | `1.0000` (`5`) | **`0.4880` (`25`)** | `1.0000` | `[1.0000, 1.0000]` |
  | `C_5^4` `KF_rand` | `0.5200` | `1.0000` (`5`) | **`0.5556` (`15`)** | `1.0000` | `[0.8000, 1.0000]` |
  | **`C_5^4` `KF_chiral`** | `0.3280` | **`0.7500` (`10`)** | **`0.5556` (`15`)** | `1.0000` | `[0.8289, 1.0000]` |
  | **`C_5^6` `I_3_block`** | `0.1583` | **`0.7037` (`15`)** | **`0.2734` (`40`)** | `1.0000`* | `[0.8544, 1.0000]` |
  | **`C_5^6` `I_3_chiral`** | `0.0972` | **`0.4028` (`13`)** | **`0.2100` (`50`)** | `1.0000`* | `[0.8527, 1.0000]` |
  | `C_7^2` `I_10` (Lean) | `0.4700` | `0.5625` (`4`) | `0.5278` (`6`) | `1.0000` | `[0.4700, 0.4700]` |
  | `C_7^3` `I_33` (Lean) | `0.2475` | `0.4052` (`7`) | `0.2602` (`14`) | `0.9176` | `[0.4321, 0.4670]` |

  *\*Sparse 1,2-coord lower bound already equals `1.0` — **degenerate!** `Q_slice = 1.0` is triggered **trivially** whenever a slice $I_h$ pins a single coordinate constant (which explains `Q_slice = 1.0` on `C_7^2 I_10` at `|I_h|=4` too!).*
  - **Fix required before A2:** Restrict `Q_slice` to characters $\xi$ **orthogonal to the constant-coordinate subspace** of $I_h$ (and drop the claim that $M_{U^2} = 1.0$ holds for all keyed-flat $C_5$ optimal sets!).
- **`T4-3A` — `WOUNDED` (clarification needed):**
  - `w_j` cocycle identity `delta w_j = 0` verified `True`, **but** `w_j` is nonzero on `5,000` triples of `C_5^4` KF (vs `192` on `I_10`, `10,927` on `I_33`). The `C_5` vs `C_7` distinction requires restricting to *coordinate-level 3-point independent sets* (impossible on `C_5`, possible on `C_7`).
- **`T4-4c` — `KILLED` (literal `X_0(Cbar_7)` claim):**
  - **Live HiGHS LP receipt:** `X_0(Cbar_7)[0, 3] = 0.0` exact (`|d|=3` is an **edge** of `Cbar_7`!), and `X_0(Cbar_7)[0, 1] = +u_1/7 = +0.079279733` is **already nonnegative** (`vt(Cbar_7) = 2.1099162642`).
  - Also normalization mismatch on `X_0(C_7)`: even/odd eigenvalues are `{0.142857, 0.079280, 0}` and `{0.079280, 0}` (multiply by $\vartheta_7 = 3.317667$ to get T4's `{0.473952, 0.263024}`).

---

## 4. Cross-Chair Contradiction Matrix & Exact Resolutions

| Cross-Chair Tension | Conflicting Claims | Exact Resolution |
| :--- | :--- | :--- |
| **`W32.3` ($\Phi(\overline{C}_7) \le \sqrt{5}$)** | `T1 §2`, `T2 §4`, `T4-4a` state $\Phi(\overline{C}_7) \le \sqrt{5}$ & $\Phi(C_5) = \sqrt{5}$ unconditionally on $\Delta(\mathcal{G})$ vs **`T3-0`** restricts to $\Delta_{C_5}(\mathcal{G})$. | **`T3-0` is RIGHT.** $\overline{\chi}_f(C_5)=2.5$ and $\overline{\chi}_f(\overline{C}_7)=7/3>\sqrt{5}$. All Move 41–43 Branch B specs must separate unconditional $\Phi(\overline{C}_7) \le 7/3$ from $\Delta_{C_5}(\mathcal{G})$. |
| **`Q_H` bound for $\Phi \in \Delta(\mathcal{G})$** | `T1 Cor T1-B0`, `T3-0`, `T4-4a` assert $7\Phi(Q_H) \le \Phi(C_7)^3$ via `Kbar_7 ⊠ Q_H <= C_7^3` (`T3-0`). | **FALSE product operator.** Only **`Q_H[Kbar_7] <= C_7^3`** holds (proved live). Gives $7\Theta(Q_H) \le \Theta(C_7)^3$ unconditionally, and $7\Phi(Q_H) \le \Phi(C_7)^3$ only on blowup-homogeneous $\Phi$ (unless $\Phi(G[\overline{K}_m]) = m\Phi(G)$ is proved on all of $\Delta(\mathcal{G})$). |
| **`T3-STRESS` vs `T4-1a` vs `T4-1b` vs `T1-A1`** | `T3-STRESS` kills fixed-$k$ $\mathcal{P}_k^{\mathrm{stat}}$ entropy/correlation bounds via `I_3(f)` (`H_cyl_k/k = ln 5`), while `T4-1a` asserts $\mu_k \in \mathcal{P}_k^{\mathrm{stat}}$ and $h(\mu_\infty,T) \ge \ln\vartheta_7$, and `T4-1b` needs full-$n$ $1/(n|I_n|)$. | **No mathematical contradiction — just a critical scope boundary!** `T4-1a(i)-(ii)` **still hold** on `I_3(f)` (since i.i.d. $\mathrm{Unif}(\mathbb{Z}_5)^{\otimes\mathbb{Z}} \in \mathcal{P}_k^{\mathrm{stat}}$ has $H/k = \ln 5 \ge \ln\sqrt{5}$), **so `T4-1a` has zero power to beat $\ln 5$**. Only **full-$n$** `T4-1b` / `Move 43` survives `I_3(f)` — and because of the `1/n` factor, its Cauchy–Schwarz margin kicks in only at **`n >= 37`**. |
| **`T1-A1` vs `T2-A1` vs `T4-1b` on `C_5^4` KF `L2`** | `T1` (`0.463x` on `m_shift(mu_pair)`), `T2` (`H_1/4=1.137` on `mu_q`), `T3` (`0.819x / 0.906x` on `bar`), vs `T4-1b` prose (`2.92x`). | **`T1, T2, T3` are RIGHT; `T4-1b` prose conflated `q_4(0)` with `||\mu_4||_2^2`.** Never shift-average autocorrelations, and never assert finite-$n$ `||\mu_n||_2^2 > q^{-2n/3}` as a calibration test for `C_5^4` KF. |
| **`T1-B2` (`Track M`) vs `T2-M2*` (`M40A-1`)** | `T1-B2` lists `Track M` $\Theta_{\mathrm{mix}}(\theta)$ as Branch B Candidate 2 citing Move 40A `+2.58%`, while `T2-M2*` proves Move 40A `b=100` IS `367·vt_7^{d-5}`. | **Consistent formally, demote empirically:** Move 40A gives zero evidence of multi-fiber coupling yet; Move 41–43 must benchmark strictly against $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$. |
| **`T1-A3` (`Cay(S_7, S_{30})`) vs `T3-1a` (`NoGo`)** | `T1-A3` tests `vt'(Cay(S_7, S_{30})) < 630` as shift-gap universality, while `T3-1a` proves `lim vt'(C_q^{qm}[T_{U_q}])^{1/(qm)} = vt(C_q)`. | **Complementary, not contradictory:** Finite `m=1` (`Cay(S_7, S_{30})`) can still have `vt' < 630` (like `C_5^5`: `29.005 < 30`), but **cannot** yield an asymptotic Branch B bound beating $\vartheta(C_7)$ via $\vartheta'$ alone. |

---

## 5. Mandatory Fixes Before Chair A2 Writes the Moves 41–43 Plan

1. **Fix `Q_H` co-homomorphism statement:** Replace $\overline{K}_7 \boxtimes Q_H \le C_7^3$ with **$Q_H[\overline{K}_7] \le C_7^3$** (and state blowup-homogeneity explicitly before writing $7\Phi(Q_H) \le \Phi(C_7)^3$).
2. **Scope `W32.3` accurately:** Everywhere write $\Delta_{C_5}(\mathcal{G})$ for $\Phi(\overline{C}_7) \in (2.109916, \sqrt{5}]$, and $(2.109916, 7/3]$ for unrestricted $\Delta(\mathcal{G})$.
3. **Fix `T1-B1` `odd-F_1` grading statement:** Remove "flips sign by $(-1)^r$" (false at `k=2, r=1`); state the exact per-factor eigenvalue $\pm 1$ on $e_{14}^\pm$.
4. **Fix `T2-Ribet-1(4)` & prior art:** Change $\frac{1}{q}p_1$ to $\frac{\vartheta_q}{q}p_1$, and cite `c7_new_math` Cycles 4, 7, and 10.
5. **Fix `T4-1b` calibration rule:** Do not expect `||\mu_n||_2^2 > q^{-2n/3}` on `C_5^4` KF or `I_3(f)` at small $n$ (finite-$n$ `1/n` crossover is `n >= 37` on $C_7$).
6. **Sanitize `T4-2` `Q_slice`:** Project out constant-coordinate characters inside each slice $I_h$ before scoring `Q_slice`, and test `tau = 0.5` AND `0.75` together (no claim that `M_{U^2} = 1.0` holds universally on keyed-flat $C_5$).
7. **Drop `T4-4c`'s false `X_0(Cbar_7)[0,3] = -0.07928` claim** (`|d|=3` is an edge of `Cbar_7`; `X_0(Cbar_7) \ge 0`).
8. **Baseline all Move 41–43 `Track M` tests against $\max_{k\le m\le d}\alpha_m\vartheta_7^{d-m}$** (`M40A-1`), NOT $\alpha_k \vartheta_7^{d-k}$.
9. **Prioritize the 4 genuinely sharp, uncontaminated Move 41–43 zero-matmul kill-tests:**
   - **(1) `Q_H^+` (`T3-1b`):** Exact $\alpha((Q_H^+)^2)$ vs `21`, `C_5` analogue $Q_{H_5}^+$, and `B49` 3-color tracial `alpha_qc(Q_H^+)`.
   - **(2) `H_9^4` $\mathbb{Z}_2^4$-graded `odd-F_1` (`T1-B1` / `T3-2`):** Exact `res < 1e-9` check of whether `k*(vt - rt_k)` keeps growing past `0.0140` (`k=3`) or collapses at $O(1/k)$.
   - **(3) Full-$n$ `u_1`-face `||p_n||_2^2 <= 7^{-2n/3}` & relaxed `RLT-3 + edge_zero` $\delta_n^{\min}$ (`T3-3` / `T2-Ribet-3` / `T4-1`):** Rader-7 Frank-Wolfe on full $\mathcal{P}_4, \mathcal{P}_5, \mathcal{P}_4^{\mathrm{stat}}, \mathcal{P}_5^{\mathrm{stat}}$ (plus $\Lambda_n$-ball) — the *only* surviving Branch A target immune to `I_3(f)`!
   - **(4) Fine-step `Cay(S_7, S_{30})` (`T1-A3` / `T4-5`) + `M40A-1`-corrected `Track M` (`T2-M2*`) + `Q_H` multi-coset Karp DP (`T4-3B`).**
