# Stage 31 Beat 2A: Adversarial Red-Team and Repairs for the Three Beat-1 Pitches

- **Author:** `adversarial-repair` (Claude Opus 5.5 High)
- **Inputs:** the three Beat-1 memos, [`BEAT1_T31_1_NONCONIC_TENSOR_DUAL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_1_NONCONIC_TENSOR_DUAL.md), [`BEAT1_T31_2_LINEAR_MULTIBASIS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_2_LINEAR_MULTIBASIS.md) and [`BEAT1_T31_3_CHANG_GREEDY_PFR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_3_CHANG_GREEDY_PFR.md), plus board `#528`–`#533`.
- **Method:** pen-and-paper re-derivation of every `[PROVED]` item that I flag below. I ran no new computations. `scratch/` is empty.
- **Corridor:** unchanged.

## 0. Verdict

| Item | Verdict | One-line reason / repair |
|---|---|---|
| 31-1 `Lemma B1-1` | PASS | Correct, and a useful design rule. |
| 31-1 `Lemma B1-2`: tensorization of the feature inequality | PASS | Re-derived at $n=2$, and the induction is fine. **But it does not touch the actual obstruction:** the minimum of $\|\Psi^{(n)}(p)\|^2$ over $\Delta_{7^n}$ does not tensorize either. |
| 31-1 `Lemma B1-2(3)`: concave AM-GM "escape" | **VACUOUS** | §1.1 proves $\|\Psi^{(n)}(p)\|^2 \le \|p\|_2^2$ for every $n$, so the bound never beats the trivial diagonal bound (rate 7). No hybrid with $W_{u_1}$ is possible either. |
| 31-1 `Thm B1-1(1)` (KL shadow) | PASS | It is a 2-point (Lovász) statement. |
| 31-1 `Thm B1-1(2)` (AR identity) and `Open Lemma 31-1A` | **TAUTOLOGICAL AS POSED** | On $p = U_I$, $H_\alpha(p) = \ln\lvert I\rvert$ for every $\alpha$. So the open lemma *is* the bound on $\frac1n\ln\lvert I\rvert$, with no reduction. The "$I_{367}$ sits below" observation is the identity restated. Repair in §1.2. |
| 31-1 `Thm B1-1(3)` | PASS + fix | $\frac1n H_\infty(p) \ge \frac1n\ln(1/m)$, not "$=$". Equality holds only when $\max p = m$. |
| 31-1 $\Theta_{\mathrm{fiber}}(2m,m)$ and $F_0$ | PASS as an identity, **no traction** | $F_0^m$ is just the average of $\vartheta(S_y)$ needed to reach $\vartheta^{2m}$. Product collections make $\Theta_{\mathrm{fiber}}$ *super*multiplicative. Nothing tensorizes an upper bound. |
| 31-1 weighted $T^{(k)}_{G,s}$ seal | PASS | |
| 31-2 `Thm S31-2.1` (2-block gauge invariance) | PASS | |
| 31-2 `Thm S31-2.2` / Blade numbers | PASS + normalization note | The reported values (4.4517, 7.0000) are $\vartheta(\overline{C_7})^k\cdot\vartheta'_k$. State this, because read literally they contradict the chain $\vartheta'_k \le F_0^d/\vartheta_{\bar7}^k$. |
| 31-2 `Thm S31-2.4` (pushforward bridge) | PASS + hypothesis | Every step checked (§2.2). It needs $H'$ to have a 3-block normal form $[I_d \mid M^\top \mid N^\top]$ with $M \in \mathrm{GL}_d$ and $L_0(M) = 1$. The Stage 26 reduction proving that normal form assumed an edge-free code, so it must be re-derived for $E_{H'} \ne \{0\}$. |
| 31-2 direct-sum climb | PASS (data), **reframed** | True $m_3$ is additive on direct sums, so the climb is an artifact of the bounding method. Apply any bound to the irreducible blocks. The genuine adversary is block-triangular coupling (§2.3). |
| 31-2 proportional-step Blade | **does not escape the core question** | It moves the same question, uniformity of the Schrijver gap on strong-product-like Cayley graphs, onto $G_{M',U_k}$ (§2.4). |
| 31-3 Lemmas 31-3.1, 31-3.2, `Thm 31-3.2` (`C_superboss`) | **PASS** | Line-by-line audit in §3.1. The refutation of pure-$C$ extractors holds. Item (5) is conditional on a hypothetical near-Lovász edge-free code; label it so. |
| 31-3 `Thm 31-3.3` (ψ₂ / active-cone Poisson) | PASS | Re-derived: $\widehat w_{A_2} = (Z_2, Z_2\rho_2, 0, -Z_2u_1)$, the $\times2$ bijection, and the sector ratio $0.692^{c_1}1.939^{c_2}$. |
| 31-3 `Thm 31-3.4` (dichotomy) | PASS, but it is a restatement | Both expectations are Parseval/Poisson identities. "D iff ∃V" restates D. |
| 31-3 `GBEC` | Valid heuristic, **not a proof route as stated** | Greedy is not optimal, and Conjecture D reduces self-similarly to a quotient problem (§3.3). I give the exact adversary template that would defeat it. |

---

## 1. Track 31-1

### 1.1 Concave AM-GM features cannot beat the trivial bound (proof)

- **Single level.** $\sum_k\psi_k(x)\psi_k(y) = \sum_k\prod_{j\in T_k}(x_jy_j)^{1/3} \le \sum_k\frac13\sum_{j\in T_k}x_jy_j = x^\top y$, since each $i$ lies in exactly 3 of the triples $T_k = \{k, k+2, k+4\}$. So $\langle\Psi(x),\Psi(y)\rangle \le x^\top y$, with the identity in place of $M$.
- **Induction.** $\Psi^{(n)}(X)_{\alpha,\beta} = \psi_\alpha(u^\beta)$ with $u^\beta_a = \Psi^{(n-1)}(x_a)_\beta$. Hence $\|\Psi^{(n)}(X)\|^2 \le \sum_\beta\|u^\beta\|^2 = \sum_a\|\Psi^{(n-1)}(x_a)\|^2 \le \sum_a\|x_a\|^2 = \|X\|^2$.
- **Consequence.** The certified lower bound $p^\top W_s^{\otimes n}p \ge \|\Psi^{(n)}(p)\|^2$ is never better than $p^\top W p \ge \|p\|_2^2$, whose minimum over the simplex is $7^{-n}$ (rate 7). The "escape from clique support" buys nothing.
- **No hybrid.** In $W_{s_0} = W_{u_1} + \varepsilon A$ the features would have to sit under $\varepsilon A$, which has zero diagonal. Take $x = y = \mathbf 1_{T_k}$: an independent triple gives $x^\top Ax = 0$ but $\psi_k(x)^2 = 1$. So a feature with $\psi_k \not\equiv 0$ on independent triples can never be dominated by the edge part.
- **Repair (design rule).** A non-conic feature bound is useful only if (a) $\langle\Psi(x),\Psi(y)\rangle \le x^\top My$ uses the off-diagonal of $M$, and (b) one can prove $\min_{\Delta_{7^n}}\|\Psi^{(n)}\|^2 \ge \mu^n$. Requirement (b) is the same non-tensorization problem as the copositive minimum. Lemma B1-2 tensorizes the *inequality*, not the *minimum*.

### 1.2 AR-Shadow: what the identity can and cannot do

1. **The identity is definitional.** $I^{A}_\alpha(X;Z) = H_\alpha(X) - H^{A}_\alpha(X\mid Z)$ is Arimoto's mutual information, and $D_\alpha := C_\alpha - \frac1nI^A_\alpha$. Its content is $I^A_\alpha \le nC_\alpha$, which is the channel-capacity bound.
2. **For $p = U_I$:** $\frac1n\ln\lvert I\rvert = C_\alpha - \frac1nD_\alpha + \frac1nH^A_\alpha(X\mid Z)$ for every $\alpha$. `Open Lemma 31-1A` asks for an upper bound on $\frac1n(H^A_\alpha - D_\alpha) = \frac1n\ln\lvert I\rvert - C_\alpha$, which is exactly the capacity problem. The "deficit $0.01819 = I_5$" on $I_{367}$ is forced by the identity and carries no information.
3. **Gate G1.** On the Lovász-tight $C_5^{\boxtimes2}(I_5)$ one has $D_2 = 0.00971 > 0$, so $D_\alpha > 0$ is not $C_7$-specific. Since $\frac1n\ln\lvert I\rvert = \ln\vartheta(C_5)$ there, $\frac1nH^A_2 = \ln\vartheta - C_2 + D_2$: the conditional entropy *exceeds* the proposed threshold by exactly $D_2$.
4. **Repair: the only non-tautological use.** Bound the two terms *separately*:
   - a **local** upper bound $\frac1nH^A_\alpha(X\mid Z) \le h^*_\alpha$, valid for every independent set (the posterior is supported on $I \cap (z + \{0,\pm1\}^n)$, a radius-1 statistic);
   - a **global** lower bound $\frac1nD_\alpha \ge \delta_\alpha$.

   This proves $\Theta < \vartheta$ iff $C_\alpha + h^*_\alpha - \delta_\alpha < \ln\vartheta$.
   - At $\alpha = 1$ the best local bound is saturated by Lovász-tight local profiles ($h^*_1 = \ln\vartheta - C_1$, the `G_tree` check) and $\delta_1 = 0$, so the route returns $\vartheta$.
   - The live question is whether at some $\alpha > 1$ one can **prove** $\delta_\alpha > h^*_\alpha - (\ln\vartheta - C_\alpha)$ for every code. By item 3, on $C_5$ this inequality must fail or be tight.
   - Phase-2 gate: compute $h^*_2$ exactly. It is a finite optimization over independent subsets of $\{0,\pm1\}^n$, which tensorizes coordinatewise for product posteriors. Then check the C5 calibration.

### 1.3 $\Theta_{\mathrm{fiber}}(2m,m)$

- $\alpha(C_7^{\boxtimes 2m}) \le \Theta_{\mathrm{fiber}}(2m,m)$ holds for each $m$. A product of feasible collections is feasible, so $\Theta_{\mathrm{fiber}}$ is supermultiplicative: the wrong direction for upper bounds.
- An upper bound needs a maximum over $\{S_y\}$, i.e. exponentially many collections, with no recursion. $F_0^m$ is only the averaging requirement.
- **Recommendation:** use $\Theta_{\mathrm{fiber}}$ only as a bridge statement to 31-2: for linear codes all slices are translates of $G_M$. Do not use it as a standalone route.

---

## 2. Track 31-2

### 2.1 Blade normalization

With $k = 1$, the inequality $\vartheta_{\bar7}^{m_3-k} \le \vartheta'_k$ and the reported "$4.4517 = \vartheta_{\bar7}^2$" would give $m_3 \le 3$. That is weaker than the unbladed $m_3 \le 2.205$ and contradicts $\vartheta'_k \le F_0^4/\vartheta_{\bar7} = 2.897$. The numbers are consistent only if the table reports $\vartheta_{\bar7}^k\vartheta'_k$; then $\vartheta'_1 = \vartheta_{\bar7}$, giving $m_3 \le 2$, and for `M5_ut`, $\vartheta'_1 = \vartheta(C_7)$, giving $m_3 \le 2.606$. **Fix:** state the normalization in the table header.

### 2.2 `Thm S31-2.4`: every step checked

- $\widehat g(\xi) = \prod_j(1 + 2u_1\cos\frac{2\pi(N\xi)_j}{7}) \ge 0$ everywhere: the minimum per factor is 0, at $\pm3$.
- $\hat f \ge 0$ gives $\sum\hat f\hat g \ge \hat f(0)\hat g(0) = \vartheta_{\bar7}^{m_3}$, and also $\lvert f\rvert \le f(0)$.
- Holes contribute $f \le 0$ and are dropped.
- Each $z$ with $N^\top z \in S_M$ gives at least one $h = (x, y, -z) \in E_{H'}$, injectively in $z$; $z = 0$ gives $h = 0$.

**Missing hypothesis:** the 3-block form with $M \in \mathrm{GL}_d$ and $L_0(M) = 1$. The Cycles 13–14 reduction was proved for edge-free codes of rate $> 1/2$, so it must be re-proved, or assumed explicitly, for $H'$ with bad edges.

**Q3 answer (budget priority):** D' is unconditional once proved. S31-2.4 needs $c' < 0.3837\,c$, with $c$ the still-unproved 31-2 Schrijver gain, so it is conditional twice over. Also note that `S30-3B.1(1)` controls $u_1^{\mathrm{wt}(h)}$ over all three blocks, not $u_1^{\mathrm{wt}(z)}$ alone. The $(x,y)$ blocks can contribute up to $u_1^{-2d} = 1.571^n$.

### 2.3 Direct sums are an artifact; triangular coupling is the real adversary

- For $H = H_1 \oplus H_2$ (block-diagonal), the code rate is the weighted average of block rates and $m_3$ is additive. So $\vartheta'_{\mathcal A_2}(M\oplus M) > \vartheta'_{\mathcal A_2}(M)^2$ is looseness of the bound, not a structural threat.
- **Repair:** apply the per-$M$ bound after shortening to irreducible blocks (`Thm S26-C14-1A`), and prove the asymptotic bound for irreducible $M$ only.
- The remaining threat is **block-triangular** $M$: `UT`, and `M4_jord` with $m_3(\mathrm{UT}) > m_3(M_1) + m_3(M_2)$. That is the right target for 3-block Edmonds.

**Q1 answer:** I know no general theorem giving $\lim_k\vartheta'(G^{\boxtimes k})^{1/k}$ for these Cayley graphs, and fixed-$d$ LPs cannot settle it. The reframing above makes the question unnecessary for direct sums.

### 2.4 Proportional Blade

Blade with $k = \theta m_3$ bounds $m_3 \le k + \log\vartheta'(G_{M',U_k})/\log\vartheta_{\bar7}$. It beats Lovász only if $\vartheta'(G_{M',U_k}) \le e^{-cd}F_0^d/\vartheta_{\bar7}^k$. That is again the question of a uniform, exponential Schrijver-vs-Lovász gap, now on the reduced Cayley graph $G_{M',U_k}$. For triangular inputs that graph inherits the same staircase structure. Blade is a good finite-$d$ tool, but **the all-$d$ statement still needs a structural lemma**, for example: an irreducible $M$ near the 11.76% island has a Schrijver gap at least $e^{-cd}$. This lemma is not yet formulated.

---

## 3. Track 31-3

### 3.1 `C_superboss` audit: PASS

- **Lemma 31-3.1.**
  - The induced graph on $H_1$ is $C_7^{\square d_1}$ iff $E_{H_1} = \{0, \pm v_i\}$, since adjacency means a difference of $\pm v_i$.
  - The case analysis is correct: for $k = 1$ with $a_i \in \{\pm2,\pm3\}$ we need $v_i = 0$; for $k = 2$ the bound is 7/9; for $k = 3$ it is 19/27; for $k \ge 4$ Fourier inversion gives at most 0.7526.
  - The union bound $7^{d_1}(7/9)^{9d_1} = 0.7297^{d_1}$ is fine. The memo's 0.7318 is a rounding, harmless.
- **Lemma 31-3.2.**
  - The colouring $c_0$ is proper.
  - Density: $\sum_a\zeta^{c_0(a)} = 3 - 2 = 1$, so $\lvert C\rvert = (7^{d_1} + 2)/3$.
  - Fourier uniformity and the pivot-set bound $S_1^r\rho_{\max}^{d_1-r}$ are correct; the threshold 0.3794 checks out.
- **`Thm 31-3.2`.**
  - Independence: both cases correct. The decomposition $H_2 = H_{0,2} \oplus \mathbb F_7c_8^{\otimes m_2}$ is direct because $c_8 \notin \mathrm{EF53}$.
  - $\delta = \delta_1/7$.
  - The Fourier support is $\xi_2 = 0$.
  - The projection identity is correct: the fibre of $t + W$ over a point of $\pi(t+W)$ is a coset of $W_0$.
  - Case 2b union bound: about $7^{0.35d_1^2 + 2d_1}$ tuples against Hoeffding $\exp(-\tfrac12 7^{0.25d_1})$. The doubly-exponential term wins, so the claim is valid asymptotically.
- **Labels:** item (5) assumes a near-Lovász edge-free $H_{0,2}$, so label it `[CONDITIONAL]`. The refutation of pure-$C$ extractors is airtight.

### 3.2 `Thm 31-3.3`: PASS (re-derived)

- $\widehat w_{A_2}(k) = 1 + 2A_2\cos\frac{2\pi k}{7}$ equals $(5.494, 3.802, 0, -3.049)$; dividing by $Z_2$ gives $(1, \rho_2, 0, -u_1)$.
- $V = 2V$, so $w = 2v$ maps $\{0,\pm1,\pm3\}$ onto $\{0,\pm2,\pm1\}$, with the class swap as stated.
- Sector domination: $u_1/\phi_7(1) = 0.692$ and $\rho_2/\phi_7(2) = 1.939$.

### 3.3 GBEC: the adversary template, and the self-similar reduction

1. **Greedy is not the dichotomy.** `Thm 31-3.4` asks for *some* $V$ of dimension $O(\gamma n)$. GBEC picks hyperplanes one at a time, so a case where every single hyperplane removes little while a pair removes almost everything defeats greedy without refuting D. Phase 2 should run GBEC with lookahead, or an exact search for small $r$.
2. **Quotient reduction.**
   - Let $H_0 \le H$ be a maximal edge-free subspace, $Q = H/H_0$, and $T = \{q \in Q : (q + H_0) \cap \{0,\pm1\}^n \ne \emptyset\}$.
   - Then $C_7^{\boxtimes n}[H]$ is a blow-up of the Cayley graph $\mathrm{Cay}(Q, T\setminus0)$: cosets are independent, and cosets $q, q'$ are joined iff $q - q' \in T$.
   - So $\lvert C\rvert/\lvert H\rvert \le \alpha(\mathrm{Cay}(Q,T))/\lvert Q\rvert$. The weighted bad count is $\sum_{q\in T}N_q$, with $N_q$ the bad vectors in coset $q$.
   - **Conjecture D says:** if $\alpha(\mathrm{Cay}(Q,T))/\lvert Q\rvert \ge e^{-\gamma n}$, then some subspace of codimension $O(\gamma n)$ in $Q$ avoids all heavy $q \in T$.
3. **Exact adversary template.** Pick $q$ independent directions $w_1, \dots, w_q$ such that each coset $\pm w_i + H_0$ has exponentially many bad vectors, while **every** combination $\sum t_iw_i$ with at least two nonzero $t_i$ is bad-free (a *Cartesian-dense* family). Then:
   - $\mathrm{Cay}(Q,T) \cong C_7^{\square q}$, so the density is $\ge 1/3$ through $C_{\mathrm{mod}3}$, independent of $q$, and $\gamma n = O(1)$;
   - the bad count is exponential;
   - killing it needs codimension $q$.

   With $q = \omega(1)$ this **refutes Conjecture D**.
4. **Why this is hard to build, and the precise Phase-2 test.**
   - For $c_8$-type cosets on block sets $S_i$, the difference $w_i - w_j$ is bad on $S_i \mathbin{\triangle} S_j$, so $T$ picks up root-system differences $e_i - e_j$ and the density collapses.
   - Exact test for $q = 2$: enumerate all $2850$ two-dimensional subspaces $P$ of $Q = \mathbb F_7^{10}/\mathrm{EF53}^2 \cong \mathbb F_7^4$, compute $T \cap P$, $\alpha(\mathrm{Cay}(P, T\cap P))$, and whether $T \cap P$ spans $P$. This is cheap: $\lvert\{0,\pm1\}^{10}\rvert = 59{,}049$.
   - A Cartesian-dense pair at $n = 10$ or $15$ is the first concrete threat. Its absence across $H_0 = \mathrm{EF53}^m$ and the Cycle 14 bosses would be the first real evidence *for* D in the $\gamma \to 0$ middle band.

---

## 4. Ranking for Beat 2B

1. **31-3 `C_superboss` and `Thm 31-3.3` are solid.** Make Phase 2 of 31-3 the Cartesian-dense search (§3.3(4)), and replace greedy GBEC with exact small-$r$ search. Whether D is true is now a concrete finite question.
2. **31-2:** reframe to irreducible and block-triangular $M$ (§2.3), and formulate the missing structural lemma (§2.4). Re-derive the 3-block normal form for codes with bad edges before using S31-2.4.
3. **31-1:**
   - Drop the AM-GM features (proved vacuous).
   - Re-pose AR-Shadow as "local $h^*_\alpha$ versus global $\delta_\alpha$", computing $h^*_2$ exactly and checking the C5 gate before anything else.
   - $\Theta_{\mathrm{fiber}}$ is only a 31-2 bridge.
   - The central bottleneck, a certificate on $\Delta_{7^n}$ whose *minimum* tensorizes, is still untouched.
