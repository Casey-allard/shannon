# Stage 31 Phase 3: Adversarial Audit and Repair of the Three Phase-2 Reports

- **Author:** `adversarial-repair` (Claude Opus 5.5 High)
- **Audited:**
  - [`S31_1_NONCONIC_WRAP_DUALS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track1_nonconic/S31_1_NONCONIC_WRAP_DUALS.md)
  - [`S31_2_LINEAR_IRRED_CLOSING.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track2_linear/S31_2_LINEAR_IRRED_CLOSING.md)
  - [`S31_3_CARTESIAN_CONJD_PFR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track3_conjd_pfr/S31_3_CARTESIAN_CONJD_PFR.md)
  - board `#539`–`#544`
- **Method:** re-derived every proof flagged below by hand. One aborted numerical probe on Borell–Lieb (§1.2) showed degenerate constants $c \in \{0, \infty\}$, which the argument in §1.2 explains. `scratch/` is empty.
- **Corridor:** unchanged.
- **Acknowledgement:** `Thm 31-3.6` correctly refutes the Cartesian-dense adversary template I proposed in Beat 2A (`#534` §3.3(3)). The single functional $\sum_i t_i$ kills every $\pm w_i$ coset at once, so codimension 1 suffices. I withdraw that template.

## 0. Verdict

| Item | Verdict | Reason / repair |
|---|---|---|
| `Thm 31-1A.1` | PASS | Exact identity. Fix to `B1-1(3)` applied. |
| `Thm 31-1A.2` | **PASS for $C_7$; the general proof FAILS for $C_9$** | The claimed $r$ does not exist for $C_9$ ($k = 4$): its conjugates of $u_1$ are $0.532, -2.879, -0.653$, none positive and above 1, so the proof gives nothing there (the conclusion for $C_9$ is unproven, not refuted). Restate it for $m$ having an odd $r$ coprime to $m$ with $m/3 < r < m/2$. This holds for $m = 7, 11, 13, \dots$ but fails for $m = 9$. |
| `Thm 31-1A.3` | PASS + extension | Valid for every channel whose support induces a **perfect** graph, including asymmetric and non-product ones (§1.1). Supports that are not perfect reinstate the original problem. |
| `Thm 31-1B.1` (Borell–Lieb) | **PASS IN SPIRIT, PROOF MISFRAMED; table invalid** | A valid $T$ must vanish on non-adjacent pairs. Such a $T$ is not positivity-improving, so $c_{p,q}(T) = 0$ and the bound is $+\infty$. The $K_{u_1}^3$ table uses a full-support $T$, which gives no upper bound at all. §1.2. |
| `Thm 31-1B.2` | PASS; part (3) is trivial | Any $(s_0, T)$ with $R_{\mathrm{unif}} < \Theta$ fails globally by definition. The content is "global optimality of $U$ is the whole problem". |
| `Thm 31-1B.3` (3-Way Wall) | **RELABEL as `[SYNTHESIS]`** | It classifies the families explored so far; it is not a theorem about all architectures. |
| `31-1C` ($\Psi_{4,2}$) | PASS | |
| `Thm S31-2A.1` (1), (2) | PASS | Matroid-union core, $\lvert D\rvert$ bound, rate monotonicity and fiber pigeonhole: all re-derived. |
| `Thm S31-2A.1` (3), zero columns | **REPAIR** | The $z_0$ zero-column coordinates induce $C_7^{\boxtimes z_0}$, so $\alpha \le 3^{z_0}$ is false: $\alpha(C_7^{\boxtimes2}) = 10 > 9$. The correct bound is $z_0 \le \gamma n/\ln(7/\vartheta) = 1.3393\,\gamma n$ (not $1.1802$). The rank bound is fine. |
| `Thm S31-2A.2` | PASS | |
| `Thms S31-2C.1`, `2C.2`, `2C.2A`, `2C.3` (soft tile, `LP_tile`) | **PASS** | Bochner step, flatness, void identity, Galois corollary and LP duality all re-derived (§2.2). I add a tiling **lower bound** for `LP_tile` that names its adversary. |
| `31-2B` numbers | PASS (floating-point labels) | Raw and lifted values are both reported, as requested. |
| `Thm 31-3.6` | PASS | |
| `Thm 31-3.7` | PASS | Valid, but the additive $+\rho$ term cannot decay exponentially unless $\lvert E(q)\rvert$ does (§3.2). |
| **`Cor 31-3.7A`** | **FAIL** | For a direct sum $H_0^{(m)}$, $\rho(q) = 1$ whenever any block of $q$ is zero, and $\rho(q) = \max_i\rho(q_i) \le 0.9777$ (no decay in $m$) when all blocks are active. The bound becomes $\delta \le 7^{-r} + 0.98$, which says nothing. §3.1. |
| $B_3$-$\mathcal K_1$ table ($n = 3$) | PASS (floating-point) | Gate G1 is respected. Interpret the $\sim0.61^n$ decay as weakening of fixed-level $\mathcal K_1$, not as evidence about $\Lambda_\infty$. |

---

## 1. Track 31-1

### 1.1 `Thm 31-1A.3` extends to all perfect-support channels; that is the real boundary

The proof uses only:
- (a) the local fiber $S_z$ is an independent set of the graph induced on $\mathrm{supp}(P^{(n)})$, and
- (b) the weighted independence number of that graph.

Neither needs symmetry or product structure. For **any** translation channel $P^{(n)}$ on $\mathbb Z_7^n$, let $G_S := C_7^{\boxtimes n}[\mathrm{supp}\,P^{(n)}]$. The zero-divergence ceiling is $B := 7^n M_\alpha(G_S)^\alpha/\|P^{(n)}\|_\alpha^\alpha$.

- **If $G_S$ is perfect:** the weighted $\alpha$ is at least total weight$/\omega(G_S)$, and $\omega \le 2^n$ (maximal cliques are boxes $\prod\{a_j, a_j+1\}$). Hence $B \ge 3.5^n$. This covers asymmetric channels and non-product channels with perfect support.
- **If $G_S$ is not perfect:** computing $M_\alpha$ is a weighted independence problem on an induced subgraph of $C_7^{\boxtimes n}$. For full support it *is* the original problem.

**Statement to adopt:** AR-Shadow beats $3.5^n$ only through non-perfect supports, and those need exactly the hardness being avoided. Escape from Wall III requires a certificate for weighted $\alpha$ on non-perfect induced subgraphs, not a cleverer channel.

### 1.2 `Thm 31-1B.1`: the correct reason Borell–Lieb fails

- **Step 1** needs $\langle\mathbf 1_I, T^{\otimes n}\mathbf 1_I\rangle = T_{00}^n\lvert I\rvert$. That forces $T(a, b) = 0$ whenever $a \ne b$ are non-adjacent: otherwise off-diagonal pairs of $I$ contribute and the inequality points the wrong way.
- **But then** $T$ has zero entries, so taking $f \to \delta_0$ and $g \to \delta_2$ gives $\langle f, Tg\rangle \to 0$ with $\|f\|_p\|g\|_q \to 1$. Hence $c_{p,q}(T) = 0$ and the implied bound is $+\infty$, for every admissible $T$.
- **Conversely**, positivity-improving $T$ such as $K_{u_1}^3$ have nonzero non-edge entries, so step 1 fails and the table "5.47–19.74" bounds nothing.
- The conclusion (reverse HC cannot help) stands, for this more basic reason. Forward HC: fine.

### 1.3 Minor

- **`Thm 31-1A.2`:** the generalization to $k \ge 3$ needs the coprimality / odd-$r$ condition above; it fails for $C_9$. The $C_7$ case, which is all Stage 31 uses, is correct: $u_1^3 - 2u_1^2 - u_1 + 1 = 0$ with conjugate $2.24698$.
- **`Thm 31-1B.2(3)`:** "for every $(s_0, T)$ with $R_{\mathrm{unif}} < \Theta$ some $I$ tunnels" holds by definition of $\Theta$. The non-trivial content is the $n$-independence of the spinodal, which is correct: the most negative normalized eigenvalue on $\mathbf 1^\perp$ comes from a single-coordinate excitation.
- **`Thm 31-1B.3`:** relabel as a synthesis.

---

## 2. Track 31-2

### 2.1 `Thm S31-2A.1` audit

- **Matroid union.** $\max\lvert I_1 \sqcup I_2\rvert = \min_F(2\,\mathrm{rk}F + \lvert F^c\rvert)$. Minimality of $A$ restricts to $\min_{F\subseteq A} = 2d'$, which gives two disjoint bases of $P\vert_A$.
- **$\lvert D\rvert$ bound.** $2d' + \lvert D\rvert \le 2d$; $\dim\pi_D(H') = \lvert D\rvert - (d - d') \le \lvert D\rvert/2$; the fiber pigeonhole and Lovász then give $(R_\vartheta - \tfrac12)\lvert D\rvert \le (R_\vartheta - R)n + \gamma n/\ln 7$, so $8.5985 = 1/(R_\vartheta - \tfrac12)$.
- **Zero-column repair.** The zero columns span $\mathbb F_7^{z_0} \le H'_A$. Each coset induces $C_7^{\boxtimes z_0}$, so a coset holds at most $\alpha(C_7^{\boxtimes z_0}) \le \vartheta^{z_0}$ points of $C'_A$, not $3^{z_0}$. Hence $e^{-\gamma n} \le (\vartheta/7)^{z_0}$ and $z_0 \le \gamma n/\ln(7/\vartheta) = 1.3393\,\gamma n$. Using the true $\Theta$ would give $\le \gamma n/\ln(7/\Theta)$.
- **Rank bound.** The coset argument is correct: $\vartheta^{m'_3}$ caps each $K_0$-coset.

### 2.2 Soft-tile reduction (`2C.1`–`2C.3`): all pass

- **Bochner step.** $\hat h = \widehat{f_0}\hat g$ vanishes off $\mathcal A_2$ and is $\ge 0$ on it, so $h \le h(0)$.
- **$h(0) = f_0(0)$.** $Z$ is symmetric because $S_M$ is, so $f_0(-y) = 0$ for $y \in Z$.
- **Flatness.** The $y = z$ term gives $g(z)$, and $T(z) = 0$.
- **Void identity.** $\sum T = 1/f_0(0) = 7^d\vartheta_{\bar7}^k/F_0^d$ when $L_0 = 1$.
- **`LP_tile` duality.** The Lagrangian check is correct.
- **`2C.2A` (Galois).** $T * g_{\mathrm{code}}$ equals $\sum_{Ph = x}u_1^{\mathrm{wt}(h)}$ when $L_0 = 1$, and edge-freeness puts $g_{\mathrm{code}}$ on $\{0\}\cup Z$. Note that for the code's *own* $g$, the void equals $1 - \lvert H\rvert/\vartheta^n$, which is the rate. Form B carries content only as a maximum over all $g$.
- **New, proved: a tiling lower bound that identifies Form B's adversary.** Let $L \le \mathbb F_7^d$ be a subgroup with $L \subseteq \{0\}\cup Z_{U_k}(M)$ and $L^\perp \cap \mathcal A_2(M; U_k) = \{0\}$. Then $g = \mathbf 1_L$ is feasible for $\vartheta'_{\mathcal A_2}$, since $\hat g = \lvert L\rvert\mathbf 1_{L^\perp} \ge 0$. Moreover $T * \mathbf 1_L \equiv \lvert L\rvert\sum T/7^d$ is constant, because $\hat T$ is supported on $\mathcal A_2$. Hence
  $$\mathrm{LP}_{\mathrm{tile}} \;\ge\; \vartheta'_{\mathcal A_2} \;\ge\; \max\bigl\{\lvert L\rvert : L \subseteq \{0\}\cup Z,\ L^\perp \cap \mathcal A_2 = 0\bigr\},$$
  with zero void when $\lvert L\rvert = F_0^d/\vartheta_{\bar7}^k$.
  - **Reading:** Form B ("void $\ge 1 - e^{-cd}$") fails exactly when near-Lovász *subgroup tilings* exist inside the holes. Those are linear extensions of the code toward rate $\vartheta$. So Form B is as strong as the linear problem, as expected, and the right first diagnostic for every boss is: **compute this subgroup lower bound next to `LP_tile`**. If it nearly matches `LP_tile`, the LP is tight and the void is structural.
  - Direct sums inherit products of such $L$, which explains the supermultiplicativity seen ($5.5270 > 2.1891^2$).

### 2.3 Remaining gap (`Open Lemma S31-2C-Main`)

Well posed. With §2.2 it reads: for irreducible $M$ near the island, holes contain no near-Lovász subgroup tiling, *and* no fractional tiling either. The second clause is the real content.

---

## 3. Track 31-3

### 3.1 `Cor 31-3.7A` fails (the coordinator's critical check)

Let $H_0^{(m)} = \bigoplus_{i=1}^m H_{0,i}$ (block direct sum, written "$\otimes m$" in the report). For $q = (q_1, \dots, q_m)$ put $E(q) = \{h_0 \in H_0^{(m)} : q + h_0 \in \{0,\pm1\}^n\} = \prod_iE_i(q_i)$, a product set because the bad condition is coordinatewise. Then $\widehat{\mathbf 1_{E(q)}}(\xi) = \prod_i\widehat{\mathbf 1_{E_i(q_i)}}(\xi_i)$.

- **If some block has $q_i = 0$:** $E_i(0) = E_{H_{0,i}} = \{0\}$. A character $\xi$ supported on block $i$ alone satisfies $\lvert\hat{\mathbf 1}_E(\xi)\rvert = \lvert E\rvert$, so **$\rho(q) = 1$.** This includes every heavy coset with block weight $0.9192\,m < m$.
- **If every block is active:** a character supported on one block gives $\rho(q) \ge \rho_i(q_i)$, and the product structure gives $\rho(q) = \max_i\rho(q_i) \le 0.977690$. That is a constant; there is no $0.9777^{\beta m}$ decay.
- **Consequence.** Theorem 31-3.7 yields only $\delta \le \alpha(\mathrm{Cay}(Q, T_\rho))/\lvert Q\rvert + 0.9777$, i.e. nothing for $\delta < 0.98$. Conjecture D over these extensions is **not** proved.
- **Structural reason.** Two cosets can both be densely occupied by choosing sets that are bi-independent inside a *single* block's bipartite graph and full in all other blocks. Tensor products of expanders have dense bi-independent pairs.

**Repair direction:** a product-aware version of Thm 31-3.7 is needed. Two candidates: apply the spectral bound blockwise, conditioning on the other blocks, which gives at most a factor $\rho_i$ per *active block where the occupation pattern varies*; or use a hypercontractive/tensorized Hoffman bound. Neither is proved. Label `Cor 31-3.7A` **[WITHDRAWN]** and move it to an open lemma.

### 3.2 `Thm 31-3.7` itself

The proof is correct: independence identity, Parseval with $\sum_{\xi\ne0}\lvert\hat{\mathbf 1}_A\rvert^2 = \lvert H_0\rvert^2\alpha(1-\alpha)$, Cauchy–Schwarz, and the $S_\tau$ split. The limitation is that $\max_{\xi\ne0}\lvert\hat{\mathbf 1}_E\rvert^2/\lvert E\rvert^2 \ge (\lvert H_0\rvert - \lvert E\rvert)/((\lvert H_0\rvert - 1)\lvert E\rvert)$, so $\rho(q) \gtrsim \lvert E(q)\rvert^{-1/2}$. The additive term is exponentially small only for exponentially heavy cosets, and only when no block structure is present (§3.1).

### 3.3 Other items

- **`Thm 31-3.6`:** correct.
- **Coordinator question (multi-direction quotients):** codimension 1 fails exactly when $T_{\mathrm{heavy}}$ meets every hyperplane of $Q$ (a blocking set). That is Gap A of `Open Problem 31-3-Main`, correctly identified.
- **Census results:** `empty_Q = 0` for rate $> 1/2$ maximal codes is unsurprising, because $\lvert H_0\rvert 3^n \gg 7^n$ once the rate exceeds $\log_7(7/3) = 0.435$. It is not evidence about Gap B.
- **$B_3$-$\mathcal K_1$:**
  - The construction is sound: full-matrix post-certification and $C_5$ gate at $-1.45\times10^{-12}$.
  - $1/m_3(1) \le 35.34$ is consistent with $\alpha(C_7^3) = 33$.
  - The decay of the certified slope ($0.234 \to 0.139 \to 0.086$) is fixed-level $\mathcal K_1$ losing strength with $n$. It is not information about $\Lambda_\infty$.

---

## 4. Stage 32: ranked moves

1. **Track 31-2, Form B with the subgroup-tiling diagnostic (§2.2).** For every irreducible $d = 4, 5, 6$ boss, compute `LP_tile` next to $\max\lvert L\rvert$, the largest subgroup tiling inside the holes. Then attack the fractional-vs-subgroup gap. This is the most concrete, finite, non-conic route; it escapes the 3-Way Wall because it is one-sided and lives on the syndrome quotient.
2. **Product-aware quotient expansion (repairing `Cor 31-3.7A`).** Formulate and prove a blockwise or tensorized version of Thm 31-3.7. Without it, Track 31-3 has no unconditional closure of Conjecture D beyond the bounded-$\gamma$ and weight-band results.
3. **Track 31-1:** wind down. The only escape left by §1.1 is certifying weighted $\alpha$ on non-perfect induced subgraphs, which is the original problem. Keep the Galois flatness theorem (for $C_7$) and the spinodal computation as tools.
4. **Bookkeeping:**
   - $z_0 \le 1.3393\,\gamma n$.
   - `Thm 31-1A.2` scope ($C_9$ excluded).
   - `Thm 31-1B.1` reframed (§1.2), with the $K_{u_1}^3$ table dropped.
   - `Thm 31-1B.3` relabelled as a synthesis.
   - `Cor 31-3.7A` withdrawn.
