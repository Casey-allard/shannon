# Convocation 2 — Chair A2 Memo: Adversarial Synthesis & Move 6/7 Blueprint

**Date:** 2026-12-23 · **Chair:** A2 (Adversarial Synthesis & Blueprint Architect)  
**Inputs Reconciled:** [`01_T1_post_move5_algebraic_invention.md`](01_T1_post_move5_algebraic_invention.md) · [`02_T2_post_move5_analytic_invention.md`](02_T2_post_move5_analytic_invention.md) · [`03_A1_adversarial_redteam_conv2.md`](03_A1_adversarial_redteam_conv2.md) · [`memory/WORKING_STATE.md`](../../../../memory/WORKING_STATE.md) · [`PLAN.md`](../../../../PLAN.md)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Lean 4 pure-kernel LB `3.258840066218353`, `ShannonC7/Main.lean`; Cycle24A local `3.2588407547489267`) $\le \Theta(C_7) \le \vartheta(C_7) = \frac{7}{1+2u_1} =$ `3.3176672073940954` (`proved (Lean)`, `ShannonC7/LovaszC7.lean`), where $u_1 = \frac{1}{2\cos(\pi/7)} = 0.5549581320873712$.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Hygiene:** Only this memo was written; no other repository files were modified. Verified inline scalar checks strictly single-threaded (`N <= 49`, `< 1 s`, `-B -W error`).

---

## (a) Unvarnished Verdict: "How Close Are We?"

**Short honest answer: We are NOT close to a finished proof on either branch — we have precisely mapped the prison walls and identified the exact missing ingredient on both sides.** The corridor gap remains `0.05882645` (`1.773%` of $\vartheta(C_7)$). Every easy, constant-order, conic, or fixed-alphabet shortcut is now dead.

### Side-by-Side Ledger: Proved vs. Numerical vs. Refuted vs. Missing

| Status | Upper Branch: $\Theta(C_7) < \vartheta(C_7)$ | Lower / Equality Branch: $\Theta(C_7) = \vartheta(C_7)$ |
|---|---|---|
| **Proved** (`Lean` / `written`) | `vartheta(C_7) = 3.3176672073940954` (`Lean`). Buckets 16, 38, 39 + Stage 29 `S29-A2` + `Gen2 Thm 10` + **`Stage 41 Thm CS41-Class1-2x` / `CS41-All-s-PR`** (all $\boxtimes$-sound `pr` families of order $s \ge 2$ collapse to $\mathcal{H}_f = 3.5$ up to constant factor). `P_6 = Hbar_8 = 3`, `H_8 = 3.301694` (`0.015973` sliver). `CubicBounds.lean` forbids exact $\vartheta^n$-codes for all finite $n$. Ramification `(7) = (1+2u_1)^3` caps linear hitting-plane subspaces at $r \le \lfloor n/3 \rfloor$ ($H - L_n \ge 0.098012 n$). | Pure-kernel LB `3.258840066218353` (`Lean`). `NonPerronBarrier.lean` (`Lean`) bans single Perron matrices, finite automata, and periodic codes. `R7/R8/R8'` ban finite VT $\vartheta$-tight certificates (unlike Galois-silent $C_3, C_5, C_9$). $Q_H$ is strictly **one-way** ($\Theta(Q_H)=\vartheta(Q_H) \implies \Theta(C_7)=\vartheta(C_7)$) and inherits $\sigma(\vartheta(Q_H)) = 0.2955 > 0$. |
| **Numerically supported** (`computer-assisted` / `numerical`) | `R_lin_avg^{(2 ln 2)} > 0` survives all tested crystals (`n <= 24`), coset mixtures, `I_10/I_33` projections, and off-face $s \in [u_1, 0.90]$ (`C_7^3: rho/crit = 1.270 -> 9.475`; `C_7^2` exact KKT `m_2(s)`: `rho/crit = 4.122 -> 13.444`, `g_2 = 0.01768 -> 0.00312`). On `C_7^2`, `I_10` has exact outside degree profile `{0:0, 1:4, 2:30, 3:4, 4:1}` (4 deg-1 shadow vertices). | `C23 d=700` audited `3.2588407547461085` (Cycle24A local `3.2588407547489267`). Move 5 **`G_{C5} = C_5 ⊠ C_5bar ⊠ C_7` (`k=1`)** broke `stage22`'s `JSR = 3.0` claim with explicit 0-conflict `L=2`: `3.073471` saved / `3.162278 = sqrt(10)` `Aut`-closed (`lyap_ub = 3.268738` on 105 harvested matrices). |
| **Refuted / Closed** (incl. Moves 1–5 & Conv 2) | **Move 2 (`S2_COLLAPSE`):** `exp206`/`exp211` have `core == 6blk` (`d=2, 3`), `Z_b, Y_2, Y_3, Y_4 <= 4.0e-9` at `d=3`, `r_{2->3} = 0.414179 < 3/7`. **Move 4:** 2-pt `Q_n` collapses (`1.39e-17`); pairwise `k=0->1` tangent overshoots S-curves `15.6–25.7%`; crystal `E_1/nonDC` & `B_1/E_1` collapse (`0.059/0.022`). **Conv 2 A1:** **`T1-C2-U` exact `pr` killed by `CS41-Class1-2x`**; pure `a=n` twin pair kills `R_lin` (non-KKT); `T2-C2-2`'s `W^*_{ii}=x_i^{-1}` formula is false. | **Move 5:** `th_w(H_7; R170)^{1/170} = 3.25884409` (`4.02e-6` above `C_2`) caps `(\Sigma_7, \sep)`; `Cycle24A hetGao` is asymptotically capped at $\lambda_J$. **Conv 2 A1:** `T1-C2-L`'s local-clique + `sum(M) <= 11` polytope LP fails the `B=C_5` control (`M_1 = 2e_{0,0}+2e_{0,1}, M_2 = M_1^T` gives `sqrt(8) = 2.8284 > sqrt(5)`). |
| **Genuinely Missing** | **A single uniform-in-$n$ inequality separating $C_7$ from $C_5$** — specifically proving either $g_n(s) = \frac{1}{n}\ln\frac{1}{\alpha_n m_n(s)} \ge c > 0$ or $\Lambda_n(s) \ge c > 0$ on some $[s_1, s_2] \subset (u_1, 1)$ (or border-`pr` Naslund soundness, currently unproved!). | **A non-fixed-alphabet / growing-state switching construction** (or proof that `G_{C5}` / `C_5; Q_H` beats `3.258841` without hitting a 2.32-bit boundary-memory ceiling) approaching `3.317667` from below. |

### The Deepest Unexamined Blind Spot (A1's Core Diagnosis, Adopted in Full)
- **Upper side — Scale-invariance / $C_5$-blindness:** Nearly every attack across Buckets 1–50 operated on a *constant-order summary that holds verbatim on $C_5$* (`O(1)`-point SDPs, `O(1)`-order tensors, generic `B_0 = 0`, `k_3 = 1`, single-row bounds), expecting a $C_5$-blind inequality to exclude $C_7$. On $C_5$, $u_1(C_5) + u_1(C_5)^2 = 1.000000$ allows exact zero-conflict codes saturating $\Delta = \Lambda = R_{\mathrm{lin}}^{\mathrm{avg}} = 0$. On $C_7$, **$u_1(C_7) + u_1(C_7)^2 = 0.862936660457 < 1$** *(notation catch verified below!)* and $(7) = (1+2u_1)^3$ prevent exact codes — yet generic `B_0=0` bounds never use that!
- **Lower side — Fixed finite state alphabets:** Every concrete lower-bound engine (`C23`, `(\Sigma_7, \sep)`, `Cycle24A hetGao`, and potentially `k=1` 5-state `G_{C5}`) locks onto a rigid finite boundary memory (`3.25884409` ceiling on `(\Sigma_7, \sep)`; 2.32 bits/boundary on `G_{C5}`).

*(Verified notation catch: T2 and A1 wrote `c_7 + c_7^2 = 0.862936` — here **`c_7` means `u_1(C_7) = 0.554958132087`**, giving $u_1 + u_1^2 = 0.862936660457 < 1$, **NOT** $\vartheta(C_7)/7 = 0.473952458199$, for which $\vartheta/7 + (\vartheta/7)^2 = 0.698583390832$.)*

---

## (b) Reconciled Verdict Ledger (All Convocation 2 Proposals)

| ID | Seam | Reconciled Verdict | Exact Basis (All Errata & Checks Incorporated) |
|---|---|---|---|
| **`T1-C2-U`** (`Lambda^2`-anchored Class #1 `2+2` `pr` at $d\ge 2$) | `S3` (`<`) | **`KILLED`** | **Fatal prior theorem missed by both T1 & T2:** `Stage 41 Thm CS41-Class1-2x` (superseding `[S41-6]`) proves $\operatorname{minrk}_{\overline{F}}(G) \le 2\,\operatorname{pr}_{\overline{F}}(T)$ in every characteristic; tensoring $T^{\otimes m}$ kills `C_5^2 (pr<=5)`, `Cbar_7^2 (pr<=5)`, and `C_7^2 (pr<=11, 12)` outright (`CS41-All-s-PR` closes all orders $s \ge 2$). Border $\underline{\operatorname{pr}}_{\mathbb{C}}$ escapes only via **unproved** Naslund soundness. **Zero compute on exact Class #1 `pr`.** |
| **`T1-C2-L`** (`G_{C5}` + `C_5; Q_H` + `H_8; C_7` switching) | `S4` (`=` / LB) | **`WOUNDED`** *(LP killed; engines survive)* | Local-clique LP fails `B=C_5` control (`M=0.5 J_5 -> 2.5 > sqrt(5)`), and even with T2's `sum(M)<=11` fix, **`M_1 = 2e_{0,0}+2e_{0,1}, M_2 = M_1^T`** passes every local clique, row/col, diag, and `sum=4<=11` check yet gives **`rho(M_1 M_2)^{1/2} = sqrt(8) = 2.8284 > sqrt(5)`**. **What survives:** valid-matrix `lyap_ub` + `L=3, 4` on `G_{C5}` (`3.20753`, `3.22371`), and **`C_5 ⊠ C_5bar ⊠ Q_H`** (`L=2 > 4.0`, target `4.5826`, record `4.9441`). `H_8 ⊠ Hbar_8 ⊠ C_7` is lower priority (lacks twisted transpose `P_2 M^T P_2^{-1}`). |
| **`T2-C2-1`** (Off-face $s = 1 - \varepsilon$ `R_lin_avg^{(2 ln 2)}` + twin adversary) | `S1` (`<`) | **`SURVIVES`** *(caveat: `0/0` code trap)* | Verified under exact $W_s^{\otimes 2}$: `m_2(s)` global min (`14 = I_10 + 4` deg-1 shadow verts) yields `rho/crit = 4.122 -> 13.444`, `R_lin = +0.09030 -> +0.06521`. Pure `a=n` twin pair gives `rho = 2/(n(1+s^n)) < crit` (kills `R_lin` at `n=50, s=0.90`: `0.0398 < 0.0760`), but is exponentially non-KKT (`m_n = (1+s^n)/2 >> vartheta^{-n}`). Still needs a uniform lower bound on $\Lambda_n(s)$ or $g_n(s)$, not just `rho > crit`. |
| **`T2-C2-2`** (Track W weighted `C_5` Marton–Lovász face + `R_lin_avg`) | `S6×S1` (`<`) | **`WOUNDED`** *(repaired formula & normalization)* | T2's `W^*_{ii} = x_i^{-1}` is **FALSE** for non-uniform `P` (`P_7: 0.7898` vs `0.7600`; `P*: 0.6043` vs `0.1418`; masked on `P_6` by `H(P_6) = 2*lam`). **Repaired by A1:** exact PSD dual **`W^*(P) = D_{1:,1:}/(d d^T)`** (`W^*_{ii} = x_i/P_i`, **all 5 edges strictly `> 0`** even on `P*`, $\sum P_i \ln W^*_{ii} = \lambda(C_5, P)$ exact). Also has severe finite-size trap (`P_6`: `Unif m_6(1) = 1.822`, `108/45 = 2.40` -> must subtract $\frac{1}{n}\ln(e^{n\lambda}/\vartheta(T_P^n))$). |
| **A1 `eta_n^{KKT}(s)`** (Shadow-Defect Normalized Off-Face Ratio) | `S1` (`<`) | **`SURVIVES AS DIAGNOSTIC`** *(needs `g_n`/`Lambda_n` anchor!)* | Verified: $g_n(s) := \frac{1}{n}\ln\frac{1}{\alpha_n m_n(s)} = \int_s^1 \Lambda_n(t)\frac{dt}{t} \ge 0$ (`C_7^2`: `g_2 = 0.017684, 0.007938, 0.003120`; `eta_2 = 5.106, 9.510, 20.903`, tracking `1/(1-s) = 3.33, 5.00, 10.00`). **Key A2 theorem check (§c below):** constant $\eta_n^{\mathrm{KKT}}(s) \ge c$ alone does **NOT** block $g_n(s) = e^{-\beta n} \to 0$ (since $R_{\mathrm{lin}} \le F_s(-s g_n'(s))$); only **$g_n(s) \ge c > 0$** or **$\Lambda_n(s) \ge c > 0$** closes $\Theta(C_7) < \vartheta(C_7)$ directly! |

---

## (c) #1 Best New Synthesized Mechanism & Ranked Move 6 / Move 7 Blueprint

### #1 Best New Synthesized Mechanism — **Shadow-Defect-Anchored Off-Face KKT Inequality (`SD-KKT`, Seam `S1`)**

Combining the strongest verified pieces of `T2-C2-1`, `A1`'s `eta_n^{KKT}(s)`, and the exact Danskin/shadow-defect geometry of $C_7^{\boxtimes n}$ (while fixing the constant-$\eta$ loophole identified above):

1. **Exact Mathematical Identity (`proved (written)`):**  
   For any graph $G$ with $\Theta(G) \le \vartheta(G)$, $s \in (u_1, 1)$, and any global minimizer $p_{n,s} \in \arg\min_{p \in \Delta(V^n)} p^\top W_s^{\otimes n} p$ (with $m_n(s) = p_{n,s}^\top W_s^{\otimes n} p_{n,s}$ and tilted edge density $\Lambda_n(s) = \frac{s}{n}\frac{d\ln m_n}{ds}$), define the **shadow-defect gap**
   $$g_n(s) \;:=\; \frac{1}{n}\ln\!\Big(\frac{1}{\alpha_n m_n(s)}\Big) \;=\; \int_s^1 \Lambda_n(t)\,\frac{dt}{t} \;\ge\; 0.$$
   Then **exact Danskin (`R30-1`)** splits the capacity gap into two nonnegative terms:
   $$\frac{1}{n}\ln\alpha_n \;=\; \ln\vartheta(C_7) \;-\; \underbrace{\int_{u_1}^s \Lambda_n(t)\,\frac{dt}{t}}_{\ge 0} \;-\; \underbrace{g_n(s)}_{\ge 0},$$
   while the $S_n$-averaged single-slope collision bound ties $R_{\mathrm{lin}}^{\mathrm{avg}}$ to the differential inequality on $g_n(s)$:
   $$\eta_n^{\mathrm{KKT}}(s)\cdot g_n(s) \;=\; R_{\mathrm{lin}}^{\mathrm{avg}}(p_{n,s}; s) \;\le\; \Delta_n(s) \;\le\; F_s\big(\Lambda_n(s)\big) \;=\; F_s\big(-s\,g_n'(s)\big).$$
   - **Sufficient theorem (`proved (written)`):** Proving **either** (i) $g_n(s) \ge c > 0$ at any single fixed $s \in (u_1, 1)$ (equivalently: $m_n(s) \le e^{-cn}/\alpha_n$ from degree-1/low-degree shadow vertices of optimal ISs in $C_7^{\boxtimes n}$!) **OR** (ii) $\Lambda_n(s) \ge c > 0$ on any fixed interval $[s_1, s_2] \subset (u_1, 1)$ **unconditionally proves $\Theta(C_7) < \vartheta(C_7)$!**
   - **Why it is explicitly $C_7$-specific (breaks `C_5`-blindness!):** On $C_5^{\boxtimes 2k}$, $u_1(C_5) + u_1(C_5)^2 = 1$ allows exact zero-shadow codes where every off-IS vertex has large degree into $I$, giving $g_{2k}(s) = \Lambda_{2k}(s) = 0$ identically. On $C_7^{\boxtimes n}$, $u_1(C_7) + u_1(C_7)^2 = 0.86293666 < 1$ forces strictly positive low-degree shadow defects on optimal ISs (verified on $C_7^2$: `I_10` has **4 degree-1 outside vertices**, driving `m_2(0.70) = 0.096525 < 0.1000`, `g_2(0.70) = 0.017684 > 0`) — and **completely rejects** the non-KKT `a=n` twin pair!
   - **Why constant $\eta_n^{\mathrm{KKT}}(s)$ alone is NOT enough:** If $\eta_n^{\mathrm{KKT}}(s) = O(1)$, then $g_n(s) = e^{-\beta n}$ still satisfies $c e^{-\beta n} \le F_s(\Theta(e^{-\beta n})) \approx \beta n e^{-\beta n}$. So **`g_n(s)` and `Lambda_n(s)` are the primary targets**, with `eta_n^{KKT}(s)` tracked alongside them as the exact ratio diagnostic.

2. **Closed Bucket(s) & Assumption(s) Broken:**  
   Breaks **Bucket 45** (`R_2, R_J, R_{\mathrm{full}}`, pairwise tangents, and `u_1`-face `0/0` code degeneracy), **Bucket 09** (replaces uniform-mode $T_\rho$ with exact off-face KKT global minimizers $p_{n,s}$), and **breaks A1's `C_5`-blindness barrier** by tying the bound directly to the $C_7$-specific shadow-defect deficit $g_n(s) = \frac{1}{n}\ln\frac{1}{\alpha_n m_n(s)} > 0$.

---

### Move 6 — Local Executable Blueprint (Strictly Single-Threaded, `N <= 343`, `< 40 MB` RAM, `< 60 s` Each)

Execute in exact rank order (**6a $\to$ 6b $\to$ 6c**). Every sub-move must include an independent **zero-shared-code verifier** (`python3 -B -W error`, exact `W_s^{\otimes n}` recomputation or direct conflict check in $B^{\boxtimes L}$).

#### **Move 6a (Priority #1, `< 45 s`, Seam `S1`) — `SD-KKT` Scaling on $C_7^{\boxtimes 2, 3}$ (`N = 49, 343`) + `G_27` & `C_5^2` Controls**
- **Exact computation:** Find exact/multi-start KKT global minimizers $p_{n,s}$ of $W_s^{\otimes n}$ at $s \in \{0.60, 0.70, 0.80, 0.90, 0.95\}$ on:
  - $C_7^{\boxtimes 2}$ (`N = 49`, `alpha = 10`) and **$C_7^{\boxtimes 3}$ (`N = 343`, `alpha = 33`)** — also extract the exact **outside degree histogram** (deg-1, deg-2 shadow counts!) of `I_33` (and compare to `I_10`'s `{0:0, 1:4, 2:30, 3:4, 4:1}`) and the exact **shadow-mass fraction** on $I_n$ vs. deg-1/deg-2 vertices!
  - Controls: $C_5^{\boxtimes 2}$ (`N = 25`, exact `g_2 = Lambda_2 = 0` calibration) and **$G_{27}$** (`N = 27`, `alpha = 7 < 9`, positive control for `g_1(s) > 0`!).
  - Measure on every `(graph, n, s)`: **`g_n(s)`**, **`Lambda_n(s)`**, **`R_lin_avg`**, **`rho_avg / crit(s)`**, **`eta_n^{KKT}(s)`**, **`(1/n) * (# deg-1 shadow verts)`**, and KKT residual `max(off - on)` (`<= 1e-10`).
  - **Zero-shared-code verifier:** Independent script recomputes $W_s^{\otimes n} p_{n,s}$, KKT gap, `g_n(s)`, `Lambda_n(s)`, and `R_lin_avg` (all `n!` permutations for `n=2, 3`) from scratch.
- **Sharp Branching Rule:**
  - **PROMOTE TO ALL-$n$ SHADOW-DEFECT PROOF + MOVE 7 (`wick` `C_7^4`):** `g_3(s)` holds steady or grows vs `g_2(s)` on $s \in [0.65, 0.85]$ (i.e., `g_3(0.70) >= 0.015`, OR low-degree shadow density `(1/n) ln(1 + #deg-1 / alpha_n)` fails to decay — giving a concrete candidate proof: **show every optimal IS $I \subseteq C_7^{\boxtimes n}$ has exponentially many disjoint/sparse deg-1 shadow vertices, which forces $g_n(s) \ge c > 0$ in 5 lines!**).
  - **KILL / REFRAME `SD-KKT`:** `g_3(s) / g_2(s) <= 0.55` uniformly across $s \in [0.65, 0.90]$ (rapid decay matching `m_n(s) -> 1/alpha_n`!), meaning low-degree shadow mass shrinks exponentially and `SD-KKT` loses leverage unless forced by higher-degree neighborhoods (`deg <= k` shadows for $k \propto n$).

#### **Move 6b (Priority #2, `< 60 s`, Seam `S4`) — Repaired `T1-C2-L`: `G_{C5}` `L=3, 4` + Valid-Matrix `lyap_ub`, and `C_5 ⊠ C_5bar ⊠ Q_H` `L=2`**
- **Hard fix:** **NO local-clique / `sum(M)` polytope LP** (double-refuted on `C_5` by `M = 0.5 J_5` and `M_1 = 2e_{0,0}+2e_{0,1}, M_2 = M_1^T`!). Use **only** valid-matrix `lyap_ub` (or direct product trace search on valid 0-conflict matrices).
- **Exact computation:**
  1. **`G_{C5} = C_5 ⊠ C_5bar ⊠ C_7` (`N = 175 <= 343`):** Harvest a twisted-transpose-closed (`P_2 M^T P_2^{-1}`) valid matrix pool emphasizing asymmetric off-diagonal pairs; test `L=3` (target `33^{1/3} = 3.20753`) and `L=4` (target `108^{1/4} = 3.22371`); compute valid-matrix `lyap_ub` across the expanded pool. Control: `B = C_5` must satisfy `JSR <= sqrt(5)`.
  2. **`C_5 ⊠ C_5bar ⊠ Q_H` (sparse bitset, `N = 1,225`, `< 2 MB` RAM):** Test `L=2` switching trace jump strictly above `4.0` (target `sqrt(21) = 4.582576`; `C23` record equivalent `4.944147 = 3.2588408^3/7`).
  - **Zero-shared-code verifier:** Independently expand every claimed switching cycle into explicit vertices of $C_7^{\boxtimes L}$ (or $C_7^{\boxtimes 3L}$ for $Q_H$) and assert `0` conflicts and exact codeword count.
- **Sharp Branching Rule:**
  - **PROMOTE TO MOVE 7 (`wick`):** `G_{C5}` hits `L=3 >= 3.2075` or `L=4 >= 3.2237` (or `lyap_ub` stays `> 3.268`), **OR** `C_5; Q_H` `L=2` jumps strictly above `4.50` (`> 4.5826` beats `alpha(Q_H^2)^{1/2}`!).
  - **DEPRIORITIZE `k=1` 5-state switching:** Valid-matrix `lyap_ub` drops strictly below `3.258841` on the enriched pool (or `C_5; Q_H` stalls near `4.0`), pointing straight to larger catalytic memory (`k=2` or growing alphabet).

#### **Move 6c (Priority #3, `< 45 s`, Seam `S6 × S1`) — Repaired `T2-C2-2`: Exact Dual Marton `W^*(P) = D_{1:,1:}/(dd^T)` on `P_6` & `P_7`**
- **Hard fixes:** (1) Use the **exact PSD dual** $W^*(P) = D_{1:,1:}/(dd^\top)$ (`W^*_{ii} = x_i/P_i`, verified all 5 edges `> 0`), **NOT** `x_i^{-1}`. (2) Compute and **subtract** the exact finite-size Lovász excess $\epsilon_{\mathrm{fs}}(n, P) := \frac{1}{n}\ln(e^{n\lambda(C_5,P)} / \vartheta(T_P^n))$ (`P_6`: `ln(108/45)/6 = 0.14591/coord`!) before interpreting any positive `Delta_n`.
- **Exact computation:** `P_6 = (2,1,1,1,1)/6` (`|T|=360`, slightly over `343` — use sparse/matvec or `P_5 = (2,1,1,1,0)/5` `|T|=60` + `P_6` via `360`-dim matvec with zero dense `360×360` matrix if staying strictly `<= 343` dense, or `P_6` on `wick`). Compare `Delta_6(s) - eps_fs(6, P_6)` and `R_lin_avg / n` across `s in [1.0, 1.618]` against uniform `P = U` (`0.0000`).
- **Sharp Branching Rule:**
  - **PROMOTE:** True excess `Delta_n(1.0..1.4) - eps_fs > 0` strictly (or `m_n(1.0; P_6)` beats the finite-size Lovász floor cleanly with non-vanishing `g_n(s)` scaling).
  - **PARK:** `Delta_n(s) <= eps_fs(n, P)` (pure finite-size illusion — confirms Vrana Prop. 3.4 masks small-`n` Track W).

---

### Optional Move 7 (`wick` Remote Compute — Triggered ONLY by Move 6 Positive Signal)

| Trigger from Move 6 | Exact `wick` Move 7 Escalation | Target Deliverable |
|---|---|---|
| **Move 6a PASS** (`g_3(s)` holds/grows vs `g_2(s)`) | Exact KKT `C_7^{\boxtimes 4}` (`N = 2,401`) + shadow-degree spectrum of optimal `C_7^4` ISs (`alpha >= 108`) across `s in [0.65, 0.90]`. | Empirical scaling law for $g_n(s)$ & deg-$d$ shadow mass to seed an **all-$n$ combinatorial shadow-defect theorem** ($\Theta(C_7) \le \vartheta e^{-c}$). |
| **Move 6b PASS** (`G_{C5}` `L=3/4` strong or `C_5; Q_H` `L=2 > 4.50`) | `k=2` switching **`C_5 ⊠ C_5bar ⊠ C_7^2`** + `L <= 8` / invariant-polytope JSR (and `C_5 ⊠ C_5bar ⊠ Q_H` deeper harvesting). | Certified switching lower bound approaching/beating **`3.258841`** without `(\Sigma_7, \sep)` ceiling. |
| **Move 6c PASS** (`Delta_n > eps_fs` cleanly) | `n = 12` fixed-type Marton–Lovász `S_n`-symmetrized face optimization for `P_6` & `P_7` (plus rational `P*`). | Direct path to $C(C_5, P) < \lambda(C_5, P) \implies \Theta(C_7) < \vartheta(C_7)$ (`Step 19 Thm D2`). |

**Explicit DO NOT RUN list (zero compute wasted):**
- Exact partition rank `pr` under Class #1 (or any order $s \ge 2$ $\boxtimes$-sound family) — **killed by `Stage 41 Thm CS41-Class1-2x` / `CS41-All-s-PR`**.
- Border partition rank $\underline{\operatorname{pr}}_{\mathbb{C}}$ as an upper bound — **blocked until border Naslund soundness $\underline{\operatorname{pr}}_{\mathbb{C}}(\langle m\rangle_4) = m$ is proved**.
- Local-clique / `sum(M)` polytope LP bounds on `G_{C5}` — **killed on `B = C_5` control (`sqrt(8) > sqrt(5)`)**.
- Further `exp206`/`exp211` lifts for all-$d$ $\Theta(C_7) < \vartheta(C_7)$ — **deprioritized after Move 2 `S2_COLLAPSE`**.
