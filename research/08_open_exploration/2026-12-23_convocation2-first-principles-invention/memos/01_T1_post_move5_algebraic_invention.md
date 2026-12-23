# Convocation 2 — Chair T1 Memo: Post-Move-5 Unvarnished Distance Audit & First-Principles Algebraic Inventions

**Date:** 2026-12-23 · **Chair:** T1 (Theoretical Mathematician — Algebraic & Structural)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Cycle24A local `3.2588407547489267`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`).  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.

---

## (a) Unvarnished Distance Audit (Post-Moves 1–5)

**Direct acknowledgment of Convocation 1 error:** Convocation 1 hedged that `Z_b, Y_2, Y_3, Y_4` might remain active at $d=3$ and left Seam `S2` open pending a complement-localizer test on `Alpha-Audit`'s `s_d` lift; Move 2 ([`REPORT_MOVE2.md`](../../2026-12-23_move1-move2-falsifiers/REPORT_MOVE2.md)) proved `Z_b, Y_2, Y_3, Y_4` are **all zero** (`<= 4.0e-9`) at $d=3, k=36$, `core == 6blk` identically at both $d=2$ and $d=3$, and the continuous deficit ratio is `r_{2->3} = 0.414179 < 3/7 = 0.428571`.

### Where Every Major Front Actually Stands Right Now

| Front / Seam | Move 1–5 Verified Reality | Distance to Closing $\Theta(C_7)$ |
|---|---|---|
| **`S2` (`exp206` / `exp211`, Bucket 49)** | `S2_COLLAPSE` (`computer-assisted (exact)` / `numerical`). `core == 6blk` at `d=2` (`10.302820`, `def=6.397%`) and `d=3` (`35.549779`, `def=2.649%`). `Z_b, Y_2, Y_3, Y_4` all `<= 4.0e-9` at `d=3`. `r_{2->3} = 0.414179 < 3/7` (`cl`: `0.440861`). `Q_H` single-power `4.000214` does **not** bound $\Theta(Q_H)$. | **Dead as an all-$d$ upper-bound engine** (finite-power shadow of $\vartheta_3^{S_3}$, whose relaxed core is already floored by `Alpha-Audit`'s `0.591009 * vartheta^d` lift). |
| **`S1` (`u_1`-face $\mathcal{P}_n$)** | Moves 1, 3a–3c, 4 (`computer-assisted (exact)` / `numerical`). Single-slope `R_lin_avg^{(2 ln 2)} > 0` survives all tested crystals (`n<=24`), coset mixtures, `I_10/I_33` projections, and off-face $s \in [u_1, 0.90]$ (`C_7^3: rho/crit 1.270 -> 9.475`). **HOWEVER:** (i) 2-pt `Q_n` collapses identically (`Lambda_min = 0`, `1.39e-17`); (ii) pairwise `k=0->1` tangent is refuted on all $n \ge 6$ S-curves (`15.6–25.7%` overshoot); (iii) crystal `E_1/nonDC` and `B_1/E_1` collapse (`0.059/0.022` at `n=12`). | **No analytic proof mechanism exists yet.** We have a clean target (`rho_avg >= 0.424775 + c`, or `B_1/(2 u_1 n) < 1 - c`, or `w_eff` width bound) and zero all-$n$ inequality that forces it without 2-point collapse. |
| **`S4` (`Sigma_7`, `Cycle24A`, `G_{C5}` JSR)** | Move 5 (`computer-assisted (exact)` / `numerical`, `25/25`). Weighted Lovász ceiling `th_w(H_7; R170)^{1/170} = 3.25884409` (`4.02e-6` above `C_2(R170)`). `Cycle24A` `hetGao` is asymptotically capped at $\lambda_J$. **`G_{C5} = C_5 ⊠ C_5bar ⊠ C_7` (`k=1`)** refuted `stage22`'s `JSR=3.0` claim via explicit 0-conflict `L=2` switching: `3.073471` saved / `3.162278 = sqrt(10)` `Aut`-closed, `lyap_ub = 3.268738` (on 105 harvested mats). | `(\Sigma_7, \sep)` is capped `0.058823` **below** $\vartheta(C_7)$ (`3.258844` vs `3.317667`). `G_{C5}` **is** free of `(\Sigma_7, \sep)`, **but** `L=2 = sqrt(10)` only recovers $\alpha(C_7^2)^{1/2}$, and its true all-matrix `JSR` ceiling is unknown. |
| **`S3` (Global non-PSD / non-rank Vrana)** | Triple lock (Buckets 16, 38, 39) + Stage 29 `Thms S29-A2.1–A2.3` + Stage 40 `Thms M2-1–M2-6` (kills BJ $\ell_p$, pairwise $\ell_p$, all $s=3$ crossing sums, tropical matrix ranks, and all $C_7$ 4-tensor `pr` on single copy $d=1$!) remain unbreached. | **Entirely open — and literally zero candidates have beaten `3.317667` on $C_7$ under `W32.3` + `P_6=3` + `H_8=3.301694`.** |

**Unvarnished bottom line:** After Moves 1–5, **neither `S2` nor `(\Sigma_7, \sep)` can close the gap**. Both branches are bottlenecked by **one algebraic barrier each**:
- **Upper branch (`<`):** Every rank/cone/positive-map/2-point tool collapses to `>= 3.5` or `>= vartheta`. Even `pr(T)` on single-copy $C_7$ (`d=1`) is proved `>= 4` (`Stage 40 Thm M2-4`). Only **non-submodular, non-matrix-cone, multi-copy ($d \ge 2$)** invariants (or genuinely non-2-point $\mathcal{P}_n$ inequalities) survive.
- **Lower/Equality branch (`=`):** Single Perron matrices hit `NonPerronBarrier.lean`; fixed `(\Sigma_7, \sep)` alphabets hit `3.25884409`. Escaping both requires **non-fixed-alphabet switching** (and we must check whether `k=1` 5-state switching hits its own finite-state wall!).

### Quick Algebra Checks Eliminating False-Fresh Leads (Before Proposing)
1. **Why `F13-C1` (skeletal clique persistence barcode, `LEDGER.md` L317) needs repair before running:** It claims `Cl(G ⊠ H) = Cl(G) × Cl(H)` with skeletal endpoints adding — **false** for strong products on the simplicial skeleton: $K_2 \boxtimes K_2 = K_4$ is a 3-simplex (diagonal edge dim `1`), whereas the cellular product $K_2 \times K_2$ is a square (dim `2`). Cliques multiply in **vertex count** ($\omega(G\boxtimes H) = \omega(G)\omega(H)$), not simplicial dimension.
2. **Why `F13-C2` (derived fitting systems) is dead (`refuted/closed`):** Homology $H(-)$ factors every derived/Ext fitting system through variable-block Haemers rank, locked at $7/2 = 3.5$ on $C_7$.
3. **Why $\varepsilon$-approximate rank $\operatorname{rk}_\varepsilon(I_m)$ is dead (`refuted/closed`):** By Johnson–Lindenstrauss, $\operatorname{rk}_\varepsilon(I_m) = \Theta(\varepsilon^{-2} \log m)$, NOT $\Omega(m/\log m)$, so taking $d$-th roots collapses to $1$.
4. **Why `Stage 40 Thm M2-4` kills single-copy `C_7` 4-tensor `pr`, NOT `C_7^2` or `C_5^2`:** Single-copy $C_7$ has `pr >= 4` unconditionally across all 18 maximal 4-tensor families, and single-copy $C_5$ has `pr >= 3`. Multi-copy `C_5^2` (`k=5 < minrk=6`) and `C_7^2` (`k=11 < minrk=13`, **`sqrt(11) = 3.316625 < 3.317667 = vartheta(C_7)`!**) remain completely unsealed!

---

## (b) Two Genuinely Novel, Post-Move-5 Candidate Mechanisms

### Mechanism 1 (`S3` / Upper `<`) — **`T1-C2-U`: Skew-Symmetric $\Lambda^2(\mathbb{C}^{m_{01}+1})$-Anchored Class #1 `2+2` Partition-Rank Bound on $C_5^{\boxtimes 2}$, $\overline{C_7}^{\boxtimes 2}$, and $C_7^{\boxtimes 2}$**

- **Status:** `conjecture` (build-from proposal; targets the exact unsealed algebraic micro-crack of `Stage 34 Thm 34-T2.3(3)` & `Stage 40 Thm M2-5`).
- **Exact mathematical definition:**
  Let $\mathcal{S}_{\max}^{(01; 23)}$ be the Class #1 maximal $\boxtimes$-sound 4-tensor support family on $[4] = \{0,1,2,3\}$ (Stage 34 `Thm 34-T2.1`, `27/64` edge masks):
  - `(C1)` $\{0,1\} \in A$; `(C2)` $0,1$ twins $\implies \{2,3\} \in A$; `(C3)` $0,1$ twins and $2,3$ twins $\implies K_4$; `(C4)` $0,1,2$ twins $\implies K_4$; `(C5)` $0,1,3$ twins $\implies K_4$.

  For any graph $G$ and field $\mathbb{F} \in \{\mathbb{C}, \mathbb{F}_2, \mathbb{F}_7\}$, define the **Class #1 asymptotic partition-rank functional**:
  $$\Phi_{\mathrm{pr}}^{\mathrm{C1},\mathbb{F}}(G) \;:=\; \lim_{d\to\infty} \Big(\inf\big\{\operatorname{pr}_{\mathbb{F}}(T) : T : V(G^{\boxtimes d})^4 \to \mathbb{F} \text{ is } \mathcal{S}_{\max}^{(01;23)}\text{-fitting}\big\}\Big)^{1/d}.$$
  **Soundness & submultiplicativity (`proved (written)`):**
  1. **Soundness:** By Naslund's (2020) 5-line induction on tensor order $s$ (over every field $\mathbb{F}$, independent of support!), restricting any $\mathcal{S}$-fitting 4-tensor to $I^4$ yields a nonzero diagonal 4-tensor $\sum_{x\in I} c_x e_x^{\otimes 4}$ ($c_x \neq 0$), forcing $\operatorname{pr}_{\mathbb{F}}(T) \ge \operatorname{pr}_{\mathbb{F}}(\langle |I| \rangle_4) = |I| \ge \alpha(G)$.
  2. **$\boxtimes$-submultiplicativity:** Class #1 is $\boxtimes$-sound (Stage 34 `Thm 34-T2.1`), and termwise tensoring of partition-rank decompositions gives $\operatorname{pr}_{\mathbb{F}}(T_1 \otimes T_2) \le \operatorname{pr}_{\mathbb{F}}(T_1)\operatorname{pr}_{\mathbb{F}}(T_2)$, so the Fekete limit exists and satisfies **$\Theta(G) \le \Phi_{\mathrm{pr}}^{\mathrm{C1},\mathbb{F}}(G)$ for every graph $G$ and every field $\mathbb{F}$**.
  3. **Why $\mathbb{C}$-analytic/algebraic border ansatz (NOT blind L-BFGS-B!):** `Stage 40 Thm M2-5` proved the **sole** algebraic reason Class #1 escapes Haemers rank collapse (`minrk <= pr + m_{01} <= 2 pr` in Stage 41!) is that in the regime **BOTH $m_{01} \ge 2$ AND $m_{\mathrm{cut}} := m_0 + m_1 + m_{02} + m_{03} \ge 2$**, the generic reflexive closure satisfies
     $$\operatorname{Ref}_{\mathrm{gen}}(\mathcal{Q}) \;\cong\; \Lambda^2(\mathbb{C}^{m_{01}+1}), \qquad \dim \operatorname{Ref}_{\mathrm{gen}} = \binom{m_{01}+1}{2} > m_{01}, \quad \operatorname{sc} = m_{01} + 1 > m_{01}.$$
     Specifically, parameterize the `(01|23)` bilinear summands $Q_1, \dots, Q_{m_{01}} \in \mathbb{C}^{V^2 \times V^2}$ directly with **skew-symmetric star generators** $B_e = e_0 e_e^\top - e_e e_0^\top$ (so $R^{(u)} \in \Lambda^2(\mathbb{C}^{m_{01}+1})$ is automatically annihilated on the main component of $Z = \{(x,y) : \langle y, Q_e^\top x \rangle = 0\}$!), together with the `m_cut` crossing/slice terms, and test **exact rational / high-precision** feasibility (and explicit `epsilon`-border degenerations $T_\varepsilon = T_0 + \varepsilon T_1$ with $\operatorname{pr}(T_\varepsilon) = k$ and $T_0$ Class #1-fitting — since `S34_2`'s unconstrained blowup `4.3e4` is literally the hallmark of a border-rank degeneration!).
  4. **Exact threshold on $C_7^{\boxtimes 2}$:** $\operatorname{minrk}(C_7^2) = 13$, $\mathcal{H}_f(C_7)^2 = 12.25$, $\vartheta(C_7)^2 = 11.006916$, $\alpha(C_7^2) = 10$. If **ANY** Class #1 4-tensor (or border degeneration!) on $C_7^{\boxtimes 2}$ has $\operatorname{pr}_{\mathbb{F}}(T) \le 11$, then in one line:
     $$\Theta(C_7) \;\le\; \sqrt{11} \;=\; 3.31662479 \;<\; 3.31766721 \;=\; \vartheta(C_7)!$$

- **Closed Buckets & Hidden Assumptions Broken (one sentence):**
  Breaks **Bucket 16** (submodular subspace-dimension rank — `2+2` partition rank with $\operatorname{Ref}_{\mathrm{gen}} \cong \Lambda^2(\mathbb{C}^{m_{01}+1})$ strictly violates submodular rank collapse), **Bucket 38** (matrix cones comparable to $S_+^n$ — lives on 4-tensors $V^4$, not $V \times V$), **Bucket 39** (finite positive-map factorization — pure multiplicative rank over $\mathbb{F}$, zero PSD/positive maps), and escapes **Stage 34 `Thm 34-T2.2` / `Stage 40 Thm M2-4`** (which sealed slice rank, Class #2, and single-copy $C_7$ `pr`, leaving $d \ge 2$ with $m_{01} \ge 2$ and $m_{\mathrm{cut}} \ge 2$ completely open).

- **Dual Prior-Art Citations:**
  - `atlas_query.py --search "partition rank"` $\to$ Buckets 2, 28, 31, 46 (0 open seams; Bucket 2 explicitly names "sub-partition-rank border invariant below 3.317667" as escape condition).
  - `archive_search.py "2+2 partition rank Class #1 OR Ref(Q) OR CR_{0,2}" --all` $\to$ 8 hits including `S34_2_DISCONNECTED_4TENSOR_W323.md`, `stage40/M2_NONSUBMODULAR_CLOSURE_AND_CROSSING_R1.md` (`Thm M2-4`, `Thm M2-5`), `stage39/T2_SUPERMODULAR_NONPSD_SPECTRUM.md` (`Crack R2`), and `stage41/01_STAGE41_QUORUM_BLUEPRINT.md` (`minrk <= k + m_{01} <= 2 pr`).
  - `archive_search.py "asymptotic partition rank OR pr_tilde OR 2+2 bipartition" --all` $\to$ 8 hits confirming `CS41-Cross-All-s` sealed crossing sums, NOT $\Lambda^2$-anchored Class #1 `pr` on $C_5^2, \overline{C_7}^2, C_7^2$ or border-$\underline{\operatorname{pr}}$.
  - `archive_search.py "sheaf OR cohomology OR persistent homology OR simplicial" --all` & `"Ext OR Tor OR operad OR persistence barcode OR derived functor" --all` $\to$ confirmed `F13-C2` kills derived fitting systems and `F13-C1` has the strong-product cellular-vs-clique-dimension flaw flagged above.

- **Calibration Quartet Check:**
  - **`C_5` & keyed-flat `C_5^4`:** Soundness guarantees $\Phi_{\mathrm{pr}}^{\mathrm{C1}}(C_5) \ge \sqrt{5}$. **Crucial positive calibration:** on $C_5^{\boxtimes 2}$ (`N=25`, $\alpha=5=\vartheta$, $\operatorname{minrk}=6$, $\mathcal{H}_f^2=6.25$), `pr = 5` is **100% legal** (gives $\sqrt{5} = 2.236068$) and directly tests whether $\Lambda^2$ beats Haemers `6` without overkilling $C_5$! (If `pr = 4`, that would refute Naslund soundness = bug!)
  - **`W32.3`:** If $\Phi_{\mathrm{pr}}^{\mathrm{C1}}(C_5) = \sqrt{5}$ and $\Phi_{\mathrm{pr}}^{\mathrm{C1}}(C_7) \le \sqrt{11} = 3.316625 < \vartheta(C_7)$, then $\boxtimes$-submultiplicativity + $\alpha(C_7\boxtimes\overline{C_7}) = 7$ forces $\Phi_{\mathrm{pr}}^{\mathrm{C1}}(\overline{C_7}) \ge 7/\sqrt{11} = 2.110579 > \vartheta(\overline{C_7})$. On $\overline{C_7}^{\boxtimes 2}$ (`alpha=4, minrk=6`), `pr = 5` gives $\sqrt{5} \le \sqrt{5}$, hitting the exact top of the `W32.3` window `(2.109916, sqrt(5)]`!
  - **`G_27`:** Positive control **PASS** ($\operatorname{pr} \le \operatorname{minrk}_{\mathbb{C}}(G_{27}) = 7 < 9 = \vartheta(G_{27})$, via trivial rank-7 Haemers embedding!).
  - **`P_6 = 3`, `H_8 = 3.301694`:** `P_6` has $\alpha = \operatorname{minrk} = 3 \implies \Phi_{\mathrm{pr}}^{\mathrm{C1}}(P_6) = 3.0$ **exact**! On $H_8$, any valid `pr` satisfies $\ge \alpha(H_8) = 3$ (and $\Phi_{\mathrm{pr}}^{\mathrm{C1}}(H_8) \le \Phi_{\mathrm{pr}}^{\mathrm{C1}}(C_7)$ by co-homomorphism monotonicity!). *(Note: verify $H_8$ explicitly since Class #1's fitting condition is monotone under co-homomorphisms $f : \overline{G} \to \overline{H}$ — pulling back $T_H$ along $f$ preserves `(C1)–(C5)`!)*
  - **`G0` ghost/null separation:** Deterministic algebraic zero-pattern invariant; positive-conflict ghosts fail `(C1)–(C5)`.

- **Exact `< 60 s` Numerical Falsifier:**
  1. **Step 1 (Algebraic `F_2` / `C` skew-basis test on `C_5^{\boxtimes 2}`, `N = 25`, `k = 5`, `m_{01} = 2, m_{\mathrm{cut}} = 3`):** Parameterize the `(01|23)` terms using the exact $\Lambda^2(\mathbb{C}^3)$ basis (`dim = 3` skew matrices!) + `m_cut = 3` crossing/slice terms, and check exact feasibility (plus `eps`-border residual $\min \|T_\varepsilon|_{{\notin \mathrm{C1}}}\|_F / \|T_\varepsilon\|_{\mathrm{diag}}$ as $\|T\|_\infty$ grows from `1` to `10^4`, comparing against the exact control `CLIQUE` on `K_5` vs `K_6`!). Note `N = 25` is tiny, well inside `N <= 343`, `< 40 MB` RAM!
  2. **Step 2 (If Step 1 hits a sub-Haemers signal or border drop on `C_5^2`, immediately run `Cbar_7^2` at `k = 5` vs `minrk = 6`, and `C_7^2` at `k = 11` vs `minrk = 13` on `wick`):** Wait — if **border** `pr_tilde` drops below `6` on `C_5^{\boxtimes 2}` via $\Lambda^2(\mathbb{C}^3)$, **that immediately breaks Bucket 16's `minrk = 6` Haemers floor for the first time in the repo's history!** Conversely, if exact `Lambda^2`-seeded optimization AND algebraic Groebner elimination on a small `m_{01}=2, m_{cut}=2` core (`C_5[\overline{K_2}]` `N=10, k=4`) prove $\Lambda^2$ forces a non-zero residual matching the `K_5` control, that **closes** `Stage 40 Thm M2-5`'s last micro-crack empirically (or points to a short proof closing Class #1 `pr` forever!).

---

### Mechanism 2 (`S4` / Equality `=` & Lower Bound) — **`T1-C2-L`: Self-Complementary Twisted-Transpose Switching Ceiling Audit (`G_{C5}`) & Quotient-Catalytic Switching `C_5 ⊠ C_5bar ⊠ Q_H` / `H_8 ⊠ Hbar_8 ⊠ C_7`**

- **Status:** `conjecture` (build-from engine + structural wall test for Seam `S4`, avoiding `R_5`/`R170`'s `3.25884409` ceiling).

#### Critical First-Principles Diagnosis of Move 5's `G_{C5}` Wall
Move 5 discovered that in $H \boxtimes \overline{H} \boxtimes C_7$ (`k=1`), `P_4, H_6, C_7` all stayed at `3.000000`, while **`H = C_5`** jumped to `L=2`: `3.073471` (saved) / `3.162278 = sqrt(10)` (`Aut`-closed), with `lyap_ub = 3.268738` (on the 105 harvested matrices). **Three exact structural facts explain this:**
1. **Self-complementarity & twisted-transpose symmetry (`proved (written)`):** On $C_5 = \mathrm{Paley}(5)$, $\sigma(u) = 2u \pmod 5$ swaps edges $\{\pm 1\} \leftrightarrow \{\pm 2\}$ ($C_5 \cong \overline{C_5}$). Therefore $(u, v) \mapsto (2v, 2u)$ is an automorphism of $C_5 \boxtimes \overline{C_5}$ implementing the **twisted matrix transpose** $M_S \mapsto P_2 M_S^\top P_2^{-1}$ (where $(P_2)_{u,v} = \delta_{v,2u}$). This cuts search space in half and automatically supplies asymmetric switching pairs `(M, P_2 M^T P_2^{-1})`.
2. **What `sqrt(10)` really is (honest calibration!):** `L=2 = sqrt(10) = 3.162278` equals $\alpha(C_7^{\boxtimes 2})^{1/2}$ — it is a 2-step 5-state cyclic encoding of $I_{10}$ in $C_7^{\boxtimes 2}$. Unlike `(\Sigma_7, \sep)` (capped at `3.25884409`), `M_{\mathrm{all}}(C_5, k=1)` has **NO known ceiling below $\Theta(C_7)$** (its row-sum LP cap is `7.0`!).
3. **The real structural risk (finite-state Markov/treewidth-1 wall):** Every switching sequence $(S_1, \dots, S_L)$ imposes a **1D nearest-neighbor** ($u_t \leftrightarrow u_{t+1} \in \mathbb{Z}_5$) boundary constraint across coordinates: two codewords $(x_t)$ and $(x'_t)$ can conflict in coordinate $t$ **only if** $(u_t, u'_t) \in E(\overline{C_5})$ OR $(u_{t+1}, u'_{t+1}) \in E(C_5)$. Because `u_t` holds only $\log_2 5 = 2.32$ bits of state memory, `M_{\mathrm{all}}(C_5, k=1)` encodes a **non-stationary 5-state subshift** (escaping `NonPerronBarrier.lean`'s Perron ban on *stationary* sofic shifts!). **Whether 2.32 bits/boundary suffices to beat `3.258841` — OR hits a strict `< 3.258841` state-capacity wall — is completely unknown!**

- **Exact mathematical definition of the three-pronged construction:**
  For any base graph $B$ (specifically $B = C_7$ or the 49-vertex $\vartheta$-tight quotient $B = Q_H$) and catalytic state graph $H$ (specifically self-complementary $C_5$, and $H_8 \le C_7$ where `alpha(H_8 ⊠ Hbar_8) = 9 > 8` and `alpha(H_8 ⊠ C_7) = 10 = alpha(C_7^2)`!), define the **full integer transfer matrix polytope** (not just 22 sampled base matrices!):
  $$\mathcal{M}_{\mathrm{all}}(H; B) := \Big\{ M_S \in \mathbb{N}_0^{|V(H)|\times |V(H)|} : (M_S)_{u,v} = |S \cap (\{u,v\} \times V(B))|,\;\; S \in \mathcal{I}(H \boxtimes \overline{H} \boxtimes B) \Big\},$$
  closed under $\operatorname{Aut}(H \boxtimes \overline{H})$ (including the twisted transpose $M \mapsto P_2 M^\top P_2^{-1}$ for $H = C_5$). For every $L \ge 1$ and $S_1, \dots, S_L$:
  $$\operatorname{tr}(M_{S_1}\cdots M_{S_L}) \le \alpha(B^{\boxtimes L}) \implies \operatorname{JSR}(\mathcal{M}_{\mathrm{all}}(H; B)) \le \Theta(B).$$
  **Special `Q_H` leverage:** For $B = Q_H$ (`49` verts, `alpha(Q_H) = 4, alpha(Q_H^2) = 21, vartheta(Q_H) = 5.216755`):
  $$\Theta(C_7) \;\ge\; \big(7 \cdot \operatorname{JSR}(\mathcal{M}_{\mathrm{all}}(C_5; Q_H))\big)^{1/3},$$
  so beating `4.944147` (`= 3.2588408^3/7`) **simultaneously beats the audited `d=700` `C23` record AND advances Seam `S4` on $Q_H$** — completely bypassing `(\Sigma_7, \sep)` and `Cycle24A` `hetGao`!

- **Closed Buckets & Hidden Assumptions Broken (one sentence):**
  Breaks **`NonPerronBarrier.lean`** (stationary single-matrix Perron transfer — a finite switching family's JSR can be non-Perron), **`stage22/cycle1/wedge_d_c1.md`** (`C_5, k=1` `JSR = 3.0` claim, already refuted in Move 5), and **Move 5's `(\Sigma_7, \sep)` `3.25884409` ceiling** (replaces fixed `H_6/H_7` letter alphabets with catalytic graph-level switching, including on $Q_H$ and $H_8$).

- **Dual Prior-Art Citations:**
  - `atlas_query.py --search "JSR"` $\to$ `0` buckets, `0` seams.
  - `archive_search.py "self-complementary AND (transfer matrix OR switching OR JSR OR Q_H)" --all` $\to$ 8 hits (`move5-s4-c23-jsr-switching`, `F04-C2`, `FS-3`).
  - `archive_search.py "C_5 Q_H OR Hbar_8 C_7 OR twisted transpose" --all` $\to$ 8 hits (`chunk23` proves `alpha(H_8 ⊠ Hbar_8) = 9 > 8` and `alpha(H_8 ⊠ C_7) = 10` — **`0` hits for `C_5 ⊠ C_5bar ⊠ Q_H`, `H_8 ⊠ Hbar_8 ⊠ C_7`, or twisted-transpose $P_2 M^\top P_2^{-1}$!**).

- **Calibration Quartet Check (where applicable):**
  - Lower-bound soundness: every switching trace $\operatorname{tr}(M_{S_1}\cdots M_{S_L})$ must be verified 0-conflict directly in $B^{\boxtimes L}$ (or $C_7^{\boxtimes 3L}$ for $Q_H$).
  - On $C_5$: replacing $B = C_7$ by $B = C_5$ must keep $\operatorname{JSR}(\mathcal{M}_{\mathrm{all}}(C_5; C_5)) \le \sqrt{5}$ (exact control: if any switching product beats `5` at $L=2$ or `25` at $L=4$, there is a bug in the adjacency rule!).
  - On $G_{27}$ / `P_6` / `H_8`: `P_6 = 3` and `H_8 = 3.301694` are upper-bound controls (`N/A` for lower-bound switching engines, except checking `H_8 ⊠ Hbar_8 ⊠ C_7` lifts validly to $C_7^{\boxtimes L}$!).
  - `W32.3`: `N/A` (lower-bound engine on $\Theta(C_7)$ / $\Theta(Q_H)$).

- **Exact `< 60 s` Numerical Falsifier:**
  1. **Test A — True `G_{C5}` (`C_5 ⊠ C_5bar ⊠ C_7`, `N = 175 <= 343`) state-capacity wall test:** Enumerate/harvest a **diverse, twisted-transpose-closed** `M(C_5; C_7)` pool (specifically targeting *asymmetric* `(M, P_2 M^T P_2^{-1})` pairs with large off-diagonal entries `2, 3`, and `L=2, 3, 4` products toward `33^{1/3} = 3.20753` and `108^{1/4} = 3.22371`!). Simultaneously compute a **global `lyap_ub`** over the *full* polytope of row/col/distance-2-constrained `5×5` integer matrices (i.e., `M_{u,v} in {0..3}`, `M_{u,v} + M_{u,v+2} <= 3`, `M_{u,v} + M_{u+1,v} <= 3`, plus exact edge-pair inequalities of $C_5 \boxtimes \overline{C_5}$ — wait: verify exact `C_5`-control `JSR <= sqrt(5)` on that LP first!). **Decisive fork:**
     - If `L=3` hits `33^{1/3} = 3.2075` and `L=4` hits `108^{1/4} = 3.2237` (or `lyap_ub > 3.258844`), `G_{C5}` is a genuine live non-Perron engine worth escalating to `wick` (`k=2` `C_5 ⊠ C_5bar ⊠ C_7^2` and `invariant-polytope JSR`).
     - If the exact polytope/global `lyap_ub` drops **strictly below `3.258841`** on `k=1` `C_5`, that **proves** `k=1` 5-state switching hits a finite-state subshift wall and kills `k=1` `G_{C5}` cleanly!
  2. **Test B — `H_8 ⊠ Hbar_8 ⊠ C_7` (`N = 448`, sparse bitset, `< 1 MB` RAM) & `C_5 ⊠ C_5bar ⊠ Q_H` (sparse bitset, `N = 1,225`, `< 2 MB` RAM):** Test whether `L=2` jumps strictly above `3.0` on `H_8` (leveraging `alpha(H_8 ⊠ Hbar_8) = 9 > 8`!) and strictly above `4.0` toward `sqrt(21) = 4.582576` on `C_5 ⊠ C_5bar ⊠ Q_H`!

---

## Summary Table for Chair T2–T4 Handoff

| Mechanism | Seam | Closed Wall(s) Broken | Status | `< 60 s` Decisive Falsifier |
|---|---|---|---|---|
| **`T1-C2-U`** | `S3` (Upper `<`) | Buckets 16 + 38 + 39 + `S34-T2.2` / `S40-M2-4` (targets `Thm M2-5`'s sole unsealed $\Lambda^2$ Class #1 `2+2` `pr` crack at $d \ge 2$) | `conjecture` | Exact $\Lambda^2(\mathbb{C}^3)$-seeded `C_5^2` (`k=5 < minrk=6`) + `eps`-border residual vs `K_5/K_6` control; then `Cbar_7^2 (k=5)` & `C_7^2 (k=11)` |
| **`T1-C2-L`** | `S4` (Lower / `=`) | `NonPerronBarrier.lean` + `stage22` `3.0` + Move 5 `(\Sigma_7,\sep)` `3.25884409` ceiling (twisted-transpose `C_5`, `H_8`, `Q_H` switching) | `conjecture` | `G_{C5}` `L=3,4` vs global polytope `lyap_ub` (`C_5` control `<= sqrt(5)`) + `L=2` jump test on `H_8` (`> 3.0`) and `C_5; Q_H` (`> 4.0`) |
