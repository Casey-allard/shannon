# Move 19 + Move 20 — `IDel_1,2,3` Collapse (`Thm 19-1`), Repaired `T2-1ii`, `T4-2` Halmos–Lovász Curve, Repaired `T1-2`, & `Cbar_7^2` `loop+pal3`

- **Date:** 2026-12-24
- **Status:** `CLOSED — PASS 30/30` (independent zero-shared-code verifier [`checks/verify_move19.py`](checks/verify_move19.py), `-B -W error`, `49 s`)
- **Origin:** Direct execution of Convocation 6's ranked Move 19 + Move 20 blueprint ([`06_A2_conv6_blueprint.md`](../2026-12-24_convocation6-post-move18-review-board-and-blackboard/memos/06_A2_conv6_blueprint.md)). All A1-flagged dead paths were excluded (`L2-1` SDP, `7^n` typo, `a_2` at `n=2`, `Cbar_7^2` `pal4` comm dup-row, `T4-2` `m_2` cuts on `Cbar_7^2`, literal empty `P_d`).

---

## 1. Track 1 (Move 19) — Theorem 19-1: `IDel_1`, `IDel_2`, `IDel_3` All Collapse to $\vartheta(C_7)$

Data: [`move19_idelk_and_t21ii_out.json`](move19_idelk_and_t21ii_out.json), [`move19_dunif_allk_out.json`](move19_dunif_allk_out.json), [`move19_idel1_round_wick_out.json`](move19_idel1_round_wick_out.json).

- **Scope boundary (`n = k`):** `IDel_k(q, k) == alpha(C_q^k)` identically (`a = M^2 (p_k * ~p_k)` vanishes on edges $\implies \operatorname{supp}(p_k)$ is an IS $\implies M = 1/\|p_k\|_2^2 \le \alpha$). The asymptotic test is $n > k$.
- **Exact $B_n$-symmetrized `D_unif(7; n, k)` LP** (maximize $M$ s.t. Delsarte axioms + $\widehat{a}(\xi) = 0$ for **all** $1 \le \|\xi\|_0 \le k$, i.e., **all $k$-marginals identically uniform $7^{-k}$**):

| Graph | `(n, k)` | `M_0` | `M_0 / vt^n` | `supp` | `max_off` | `sqrt(supp)/M_0` | `m_rig_3x` (`3×` sum-adj) | `n_cert` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_7` | `(2, 1)` | `11.006916` | **`1.00000000`** | `33` | `0.4647` | `0.5219` | `10` | `20` |
| `C_7` | `(3, 1)` | `36.517283` | **`1.00000000`** | `311` | — | `0.4829` | — | — |
| `C_7` | `(3, 2)` | INFEAS | — | — | — | — | — | — |
| `C_7` | `(4, 2)` | `121.152193` | **`1.00000000`** | `2,033` | `0.1178` | `0.3722` | `7` | `28` |
| `C_7` | `(4, 3)` | INFEAS | — | — | — | — | — | — |
| `C_7` | `(5, 3)` | `401.942659` | **`1.00000000`** | `15,745` | `0.0639` | `0.3122` | `6` | `30` |
| `C_7` | `(6, 3)` | `1,333.511977` | **`1.00000000`** | `110,161` | `0.0351` | `0.2489` | `5` | `30` |
| `C_7` | `(6, 4)` | INFEAS | — | — | — | — | — | — |
| `C_5` (`G1`) | `(2, 1)` | `5.000000` | **`1.00000000`** | `9` | `0.5000` | `0.6000` | `12` | `24` |
| `C_5` (`G1`) | `(4, 2)` | `25.000000` | **`1.00000000`** | `401` | `0.1125` | `0.8010` | `31` | `124` |

- **Proof of Theorem 19-1 (`proved (written)` + `computer-assisted (exact)` verification):** For each $k \in \{1, 2, 3\}$, let $a_0 = D_{\mathrm{unif}}(7; n_0, k)$ (`n_0 = 2, 4, 5`). By product structure, $\widehat{a_0^{\otimes m}}(\xi) = 0$ for all $1 \le \|\xi\|_0 \le k$. Setting $M_m = \lfloor (1-\varepsilon) M_0^m \rfloor$, $\lambda = M_m(M_m-1)/(M_0^m-1)$, and randomly rounding off-zero half-pairs with exact sum-adjustment (`3×` Hoeffding bound `err <= 3 sqrt(supp^m ln(2*7^{n_0 m})) < eps M_m - 1`, verified starting at `m_rig_3x = 10, 7, 6`) yields an integer autocorrelation $a_{\mathrm{int}}$ satisfying:
  1. All `IDel_0` axioms (`a(0)=M_m`, `0<=a<=M_m-1`, `a=0` on edges, `sum a = M_m^2`, `hat_a > 0`);
  2. For **every** $1 \le \|\xi\|_0 \le k$, $\widehat{a_{\mathrm{int}}}(\xi)/M_m^2 \le (0.05 M_m + \text{err})/M_m^2 \le 0.1/M_m$ with $(7^k - 1)\sqrt{0.1/M_m} < 7^{-k}$, so setting $\widehat{p_S}(\xi_S) := +\sqrt{\widehat{a_{\mathrm{int}}}(\xi_S, 0_{-S})/M_m^2}$ (real, conjugate-symmetric!) defines a **strictly positive** probability distribution $p_S \in \Delta(\mathbb{Z}_7^k)$ realizing **all $\binom{n}{k}$ $k$-marginals simultaneously**.
  3. Letting $\varepsilon_m \to 0$ slowly proves **$D_{\mathrm{int}}^{(k)}(7, n)^{1/n} \to \vartheta(C_7)$ unconditionally for $k = 1, 2, 3$!** *(At finite `n=8`, `a_2^4` / `a_4^2` achieved `k1_max <= 1.8e-5` / `k2_max <= 2.6e-5`, though Bernoulli rounding noise exceeded margin at `n=8`, consistent with `m_rig_3x` thresholds `n = 20..30`.)*
- **Open frontier surviving Theorem 19-1:** **`k` growing with `n` (`k = Omega(n)`)** or **joint multi-marginal consistency** (not independent per-subset `p_S`), and checking whether `D_unif(7; n_0(k), k) = vt_7^{n_0(k)}` holds for ALL fixed `k` (note `n_0(3) = 5 = 2k - 1`, `n_0(4) >= 7`).

---

## 2. Track 1B — Repaired `T2-1ii` Fiber Phase-Quadrature Audit (`P_2, P_3`)

Data: [`move19_idelk_and_t21ii_out.json`](move19_idelk_and_t21ii_out.json) (no `7^n` factor, no killed `L2-1` SDP).
- **`P_2` (`49`v):** `min_Lam = 0.230862`, `E1_rat = 0.561139`, `min_H_gap = 0.517663`, `max_b/l = 1.000000`, `R2_spr = 1.99e-13`, `Lk_err = 7.22e-16`.
- **`P_3` (`343`v):** `min_Lam = 0.234113`, `E1_rat = 0.554958`, `min_H_gap = 0.876303`, `max_b/l = 1.000000`, `R2_spr = 1.05e-15`, `Lk_err = 4.44e-16`.
- **Gate `G1` (`C_5^2` `I_5`):** `edge_viol = 0.0`, `max_hat_core_nz < 1e-12`.
- Chair T2's falsifier (`Lambda_3 < 0.05` with `max |b_i|/lambda_i > 0.95`) was **not triggered** (`Lambda_3 >= 0.2341`).

---

## 3. Track 2A (`T4-2`) — Exact Halmos–Lovász Curve `d = 1 -> 2 -> 3 -> 4` (`wick`)

Data: [`t42_halmos_curve_wick_out.json`](t42_halmos_curve_wick_out.json) (`55.3 s`; exact `CLARABEL`/`SCS` for `d <= 3`, rigorous `eigsh` primal LB on `vt_R` giving `c_ub` for `d = 4`). Scope: **`Theta_tr^{hom} / Theta_{qc}`** (requires $\sum X_v = k I$).

| `d` | `k` tested | Active orbits | `max c_d(u, v)` | Notes |
|---:|---|---|---:|---|
| `1` | `vt_7 = 3.3177` | `2/2` | `inf` | `(2): c=inf` (`X_0 X_2 = 0`); `(3): c=0.3177` |
| `2` | `11.0000` / `vt_7^2 = 11.0069` | `7/7` / `7/7` | `0.6321` / **`0.6390`** | `(0,2)` strongest; `(1,3)` weakest `0.1814` |
| `3` | `36.0000` | **`1/16`** | **`0.03112`** | Only `(0,0,3)` active (`15/16` hit `0.0`!) |
| `3` | `vt_7^3 = 36.5173` | `16/16` | **`0.12015`** | **`-5.3×` drop vs `d=2`!** Range `[0.03983, 0.12015]` |
| `4` | `121.0000` / `vt_7^4 = 121.1522` | UB only | `<= 0.6350` / `<= 0.6568` | Loose UB (`vt_R_lb_eig = 114.555` from `X_7^{otimes 4}` restriction) |

- **`d=3` `|I|=3` meet-vanishing gaps:** ALL `7/7` tested 3-IS triples have strict gaps `0.247..0.879` at `k = 36.0` (`0.764..1.397` at `k = vt_7^3`), unconditionally forcing $X_u \wedge X_v \wedge X_w = 0$.
- **Verdict:** Pairwise `c_d(u, v)` decays sharply with `d` (`0.639 -> 0.120` at `k = vt_7^d`, only `1/16` active at `k = 36`) because `vt(N_o)` grows exponentially (`2^d` at `(0,...,0,2)`), whereas multi-projection meet vanishing (`|I| >= 3`) stays strictly positive and widens!

---

## 4. Track 2B (Repaired `T1-2`) — 2-Block `(Z_a, Y_1)` Boundary Distance `delta*(k)`

Data: [`move20_repaired_t12_local_out.json`](move20_repaired_t12_local_out.json), [`move20_repaired_t12_d3_wick_out.json`](move20_repaired_t12_d3_wick_out.json). Uses the A1-repaired boundary $\widehat{p_{\mathrm{vec}}}|_{B_0\setminus\{0\}} = -1.0$ (`delta* = max |hat_p_vec + 1| / (k - 1)`).
- **`C_5^2` `k = 5.0` (Gate `G1`):** `feas=True`, **`delta* = 7.97e-9`** (`I_5` hits `u_1` boundary exactly); `k >= 5.1` infeasible.
- **`C_7^2`:** `k = 10.0`: `feas=True`, **`delta* = 0.011180`**; `k >= 10.5` infeasible (`exp206`).
- **`C_7^3` (`wick`):** `k = 35.0`: `feas=True`, **`delta* = 0.002317`** (ratio `0.2072` vs `d=2`!); `k >= 35.55` infeasible (`exp211`).

---

## 5. Track 2C (`F14-C1`) — `Cbar_7^2` `loop + pal3` Closure (`wick` 7-Worker `Pool`, `14m45s`)

Data: [`cbar7sq_loop_pal3_wick_out.json`](cbar7sq_loop_pal3_wick_out.json) (`8.69 MB`). All 4 exported Hermitian PSD dual SOS certificates replayed independently (`min_eig >= -9.97e-7`, `max_err <= 1.06e-3`).

| Graph | Basis | `comm` | `m` | `n_vars` | `val` | `const_M` | `d_err` | `d_min` | `loop` / `pal3` trace |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `C_5^2` | `T2_pal_loop_2` (`G1`) | 0 | 41 | 710 | **`5.000124`** | `5.000130` | `2.20e-4` | — | `2.58%` / `12.25%` |
| `Cbar_7^2` | `T2_pal_loop0` | 0 | 53 | 1,639 | `4.054108` | `4.054028` | `2.17e-4` | `19` | `0.28%` / `13.46%` |
| `Cbar_7^2` | `T2_pal_loop_2` | 0 | 57 | 1,818 | `4.054173` | `4.054104` | `1.59e-4` | `19` | `0.51%` / `13.59%` |
| `Cbar_7^2` | **`T2_pal_loop_8`** | 0 | 105 | 6,990 | **`4.051013`** | `4.050912` | `7.30e-4` | `20` | **`11.53%`** / `12.31%` |
| `Cbar_7^2` | `T2_3IS_8_pal3_loop_8_las` | 1 | 169 | 20 | **`4.002078`** | `4.002083` | `6.07e-4` | `481` | **`0.00%`** / `18.08%` |
| `Cbar_7^2` | **`T2_3IS_8_pal3_loop_8`** | 0 | 169 | 13,751 | **`4.033498`** | `4.033443` | `3.11e-4` | `30` | **`8.39%`** / `8.39%` |
| `Cbar_7^2` | **`T2_3IS_16_pal3_loop_2`** | 0 | 185 | 12,712 | **`4.025656`** | `4.025586` | `1.06e-3` | **`39`** | `0.32%` / `7.38%` |

**Verdict:** Unlike Move 18's inert `pal4` (`0.01%–0.20%` trace, `-0.0001`), **Chair T1's `loop` words (`X_0 X_a X_b` with `0 ~ b`, identically `0.00%` classically!) carry `8.39%–11.53%` of the non-commutative dual trace**, dropping `T_2^tr` by **`-0.00454` (`4.0556 -> 4.0510`)**, `T2_3IS_8` by **`-0.00213` (`4.0356 -> 4.0335`)**, and `T2_3IS_16` by **`-0.00091` (`4.0266 -> 4.0257`, `d_min = 39`, with only `2/40` loop orbits)**.

---

## 6. Verification & Cleanup

- **Independent replay:** [`checks/verify_move19.py`](checks/verify_move19.py) passed **`30/30`** checks (zero imports from Move 12–20 scripts, `-B -W error`, `49 s`).
- **Remote cleanup:** `/home/callard/shannon/scratch/move19_work/` deleted on `wick`; `wick` git tree clean.
- **Next high-leverage moves:**
  1. **`IDel_k` scaling boundary (post-Thm 19-1):** Check `D_unif(7; n, 4)` at `n = 7, 8` and investigate whether **joint multi-marginal consistency** (not independent per-subset `p_S`) or growing `k = Omega(n)` escapes `IDel_k` collapse.
  2. **`Cbar_7^2` full `loop` test (`wick`):** `T2_3IS_16_pal3_loop_8` / `T2_3IS_30 + loop_8` — the first non-`3IS` word class to break Move 17–18's plateau (`8.4%–11.5%` trace share!).
  3. **Move 21 (`Route B` + `Track W`):** Full `E_+*(S)` on `r = 8..10` Edmonds cuts; mixed-`{1,2,3}` Poisson hypergraph packing vs **`D > 1.011972`** (`T3-1`).
