# Stage 30 Phase 3: Adversarial Audit and Repair of the Three Phase-2 Reports

- **Author:** `adversarial-repair` (Claude Opus 5.5 High)
- **Audited:** [`S30_1_COUPLING_LAMBDA.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/S30_1_COUPLING_LAMBDA.md), [`S30_2_INTEGRALITY_SLOPE_BL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track2_integrality/S30_2_INTEGRALITY_SLOPE_BL.md), [`S30_3_LINEAR_CONJD_IA.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md), the two receipts files, and [`LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean#L18-L50) (statement of G13).
- **Own compute (CPU only, 2–4 threads):**
  - an independent KKT-MILP on $C_7^{\boxtimes 2}$ (HiGHS via `scipy.milp`);
  - LP checks of the tensor degenerations;
  - one arithmetic check.

  All scratch files are deleted; `scratch/` is empty.
- **Corridor:** unchanged, $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672074$.

---

## 0. Verdict

| Item | Verdict | Note / repair |
|---|---|---|
| R30-1 identity, $d=1$ exact solution, golden-ratio crossing | PASS | My exact support-enumeration StQP reproduces $1/m_1 = (5-s-s^2)/(1+s-s^2)$ and $2 + 2/(1+s)$. |
| 30-1A: $\mathcal K_1$ lower bounds on $m_2(s)$ | PASS (floating-point certificate) | The construction is a valid Parrilo-type certificate. Values are verified in floating point, not interval arithmetic. |
| 30-1A: **Cor 2.1**, $\Lambda_2(u_1^+) \ge 0.139118$ | **PASS WITH REPAIR** | The step "interval average ⇒ endpoint value" needs monotonicity of $\Lambda_2$, and that was justified only through $\chi_2$ at an uncertified point. **Repair (§1.2):** a second-order Danskin bound with no monotonicity assumption gives a rigorous $\Lambda_2(u_1^+) \ge 0.138620$. |
| 30-1A: KKT-MILP at $s = 0.70, 0.75$ | PASS | Case split is complete; cuts (i)–(iv) are valid (proved in §1.3). |
| 30-1A: KKT-MILP at $s = 0.80$–$0.95$ | **PASS WITH REPAIR** | Cut (v) (no active horizontal/vertical $P_3$) is **unjustified**: the stated reason is false for $s > 1/\sqrt2$. My rerun **without cut (v)** confirms $1/m_2 = 9 + 4/(1+s)^2$ at $s = 0.80, 0.85, 0.90, 0.95$. The B-cases are feasible, not "INF", but strictly worse. |
| `Thm 30-1C-1` | PASS | |
| `Thm 30-1C-2A` (cusp ⇒ linear decay) | RELABEL as `[CONDITIONAL]` | It is a computation under an assumed cusp model, not a theorem about $m_n$. |
| `Thm 30-1C-2B` | PASS | Trivial: both operators are Fourier-diagonal. |
| `Thm 30-1C-2C`, $\chi_2 = 1.862564$ | RELABEL as `[HEURISTIC]` | Exact for the law $p_2^*$, but $p_2^*$ is not certified to be the Danskin minimizer: the bracket is $[0.1386, 0.1940]$. |
| `Thm 30-1C-3` | PASS + wording | "No $O(1)$ bound past 0.61" should read "no bound of size ≈ 0.19". Small uniform bounds are not excluded. |
| 30-2: subadditivity, 2-point blindness, 3-defect identity, $E_{\mathrm{act}}$ identity, retirement of 2A | PASS | All four proofs re-derived. |
| 30-3: Gibbs entropy–slope theorem | PASS | |
| 30-3: **Cor S30-3A.Bridge** (the coordinator's critical check) | **PASS** | $H^\perp$ itself is an independent set of $\overline{C_7}^{\boxtimes n}$ (scaling is irrelevant, §3.1). G13 in Lean is exactly $\alpha_{\mathrm{lin}} = 7^{\lfloor n/3\rfloor}$ for every $n$. The bound $0.01947$ holds, **for linear min-face laws only**. |
| 30-3: `Thm S30-3C.1`, $k = 3$ | PASS | All three listed certificates ($C_7$, $C_5$, $\overline{C_7}$) verified entry by entry. |
| 30-3: `Thm S30-3C.1`, extension to $k \ge 4$ | **FAIL AS WRITTEN → REPAIRED** | Repeating mode 3 with exponent 0 leaves 3 surviving off-diagonal entries at $k=4$ ($C_7$). Repair: split $\gamma$ evenly over the $k-2$ copies (proof in §3.2). LP confirms $k = 4..7$. |
| 30-3: $\langle 8\rangle \le_{\deg} T_{H_{27}}$ | not re-verified, **not needed** | $\Phi(T_{H_{27}}) \ge \alpha(H_{27}) = 6$ already gives $3 \cdot 6 = 18 > 17.50$. |
| 30-3: `Thm S30-3C.2` | PASS | Trivial, but correct. |
| 30-3: `Thm S30-3B.1` (1)–(4) | PASS + scope note | The bounded-$\gamma$ closure has $K(\gamma) \to \infty$, so it is not the uniform-$K$ Conjecture D. The band statement covers only bad vectors in those weight bands. |
| 30-3: `Thm S30-3B.2` | PASS + wording | It refutes **random slicing**, not Conjecture D. The same family satisfies D with codimension 1. Chang's subspace is a candidate, not a proof. |
| 30-3: `Thm S30-3B.3`, `Discovery S30-3A.2`, ψ₂ thresholds | not re-verified (no scripts) | Scope notes in §3.4. |

---

## 1. Track 30-1

### 1.1 What is solid

- **R30-1 and the $d = 1$ phase solution.** Independently confirmed: $1/m_1(0.5995) = 3.25874$, $1/m_1(0.75) = 22/7$ and $1/m_1(1) = 3$.
- **The $\mathcal K_1$ certificate structure.** It uses a translation-covariant PSD family $S_{a-c, b-c}$ and requires every symmetrized cubic coefficient of $\sum_{a,b,c}(M_{ab} - m - S_{a-c,b-c})p_ap_bp_c$ to be nonnegative. That gives $(\sum p)\,p^\top(M - mJ)p \ge 0$ on the simplex, so $m_2(s) \ge m$. The PSD shift is applied before $m$ is recomputed, which is the right order. **Caveat:** all of this is floating point (tolerance about $10^{-9}$, margins of $10^{-4}$ or more), so "certified numeric" means a floating-point certificate, not an interval-arithmetic proof.

### 1.2 Corollary 2.1: the monotonicity gap, and a rigorous repair

The $\mathcal K_1$ value at $s = u_1 + h$ certifies only the **log-average** $\frac{1}{\ln(s/u_1)}\int_{u_1}^{s}\Lambda_2\,\frac{dt}{t} \ge 0.139116$. Passing to the endpoint $\Lambda_2(u_1^+)$ needs $\Lambda_2$ to be nonincreasing on $[u_1, u_1 + h]$. The report justifies that with $\chi_2 > 0$, but $\chi_2$ was evaluated at the uncertified point $p_2^*$, and `Thm 30-1C-1` itself shows that $\Lambda_n$ can increase.

**Repair (second-order Danskin bound, no monotonicity needed).** Let $p^* \in \mathcal M_2$ be the Danskin selection, so that $m_2'(u_1^+) = \partial_s f(p^*, u_1)$. Since $f(p, s) = \sum_{d_H = 0} + s\sum_{d_H=1} + s^2\sum_{d_H=2}$ exactly,
$$m_2(u_1 + h) \le f(p^*, u_1 + h) = \vartheta^{-2} + h\,m_2'(u_1^+) + h^2 c_2(p^*), \qquad c_2(p) = \sum_{d_H(x,y) = 2}p(x)p(y) \le \frac{\vartheta^{-2}}{u_1^2}\ \ \text{on } \mathcal M_2.$$
The last bound holds because $u_1^2 c_2 \le p^\top W_{u_1}p = \vartheta^{-2}$. Hence
$$\Lambda_2(u_1^+) \;\ge\; \frac{u_1\vartheta^2}{2}\cdot\frac{m_{\mathcal K_1}(u_1 + h) - \vartheta^{-2}}{h} \;-\; \frac{h}{2u_1}.$$
With $h = 5\times10^{-4}$ and $1/m_{\mathcal K_1} = 11.0041581$, this gives **$\Lambda_2(u_1^+) \ge 0.138620$**, rigorous up to the floating-point caveat. The other rows of the table give weaker values: 0.1338 ($s = 0.56$), 0.1284 ($0.565$), 0.1119 ($0.58$), 0.0891 ($0.60$). **Corrected bracket: $0.138620 \le \Lambda_2(u_1^+) \le 0.194034$.**

### 1.3 The KKT-MILP

- **Case split (A / B2 / B1a / B1b): complete.**
  - The stabilizer of $(0,0)$ contains $B_2 = \{\pm1\}^2 \rtimes S_2$. With the argmax placed at $(0,0)$, every support pattern of the 8 neighbours falls into exactly one case up to $B_2$:
    - no neighbour in the support (A);
    - diagonal neighbours only (B2);
    - Hamming-1 neighbours along one axis only (B1a, after a swap if needed);
    - Hamming-1 neighbours along both axes (B1b, with both signs normalized by independent reflections).
  - Case A's reduction $1/m = 1 + 1/m(H_{40})$ is the disjoint-union formula.
- **Cuts (i)–(iv): valid.** (i), (iii) and (iv) follow directly from $(Mp)_i \ge m$, with equality on the support.
  - **(ii) needs care** when the $2\times2$ clique is only partly in the support. If $k$ of its vertices are in the support, KKT gives $\sum_{Q \cap \mathrm{supp}} p \le k\,m/c_k$, with $c_1 = 1$, $c_2 \ge 1 + s^2$, $c_3 \ge 1 + s + s^2$.
  - The cut $4m/(1+s)^2$ dominates all of these because $(1+s)^2 \le 4$, $2(1+s^2) \ge (1+s)^2$ and $4(1+s+s^2) \ge 3(1+s)^2$; the last two are $(1-s)^2 \ge 0$. **So cut (ii) is valid for every $s$.**
- **Cut (v), used only for $s > 0.75$, is unjustified.**
  - The stated reason is that the middle entry of $(I + sA_{P_3})^{-1}\mathbf 1$, namely $(1-2s)/(1-2s^2)$, is negative for $s > 1/2$. That is **false for $s > 1/\sqrt2 = 0.7071$**, where numerator and denominator are both negative: at $s = 0.8$ the value is $+2.14$.
  - In any case the argument covers only an *isolated* $P_3$ component, whereas in $C_7^{\boxtimes2}$ a $P_3$ in the support has other neighbours.
- **Repair: rerun with cuts (i)–(iv) only, no $P_3$ cut** (my code, written independently):

| $s$ | Case A | B2 | B1a | B1b | Global $1/m_2$ | Target $9 + 4/(1+s)^2$ |
|---|---|---|---|---|---|---|
| 0.80 | **10.234568** (10.5 s) | 9.468001 | 9.551264 | 8.776033 (168 s) | **10.234568** | 10.23456790 |
| 0.95 | **10.051940** (1.0 s) | 9.049745 | 9.091470 | 8.112469 (117 s) | **10.051940** | 10.05193951 |
| 0.85 | **10.168736** (3.3 s) | 9.286264 | 9.368066 | 8.509637 (98 s) | **10.168736** | 10.16873630 |
| 0.90 | **10.108033** (1.2 s) | 9.146215 | 9.214595 | 8.286868 (124 s) | **10.108033** | 10.10803324 |

  (`cross-field-synth`'s independent rerun also confirms these values. Their direct-tangent $\mathcal K_1$ gives $\Lambda_2(u_1^+) \ge 0.139106$ without a monotonicity assumption, slightly sharper than my $0.138620$ in §1.2. Either repair is enough.) The certified values stand. The B-cases are **feasible, with worse optima**. They are not "infeasible" as the report's table says, unless "INF" there meant "no point better than the incumbent". The report should say which.

### 1.4 Labels and wording

- **`Thm 30-1C-2A`** assumes the cusp form $E_0 - C\sqrt{x} + O(x)$; relabel it `[CONDITIONAL]`.
- **$\chi_2 = 1.862564$** is the susceptibility of the law $p_2^*$; the true $\chi_2$ needs the true argmin, so relabel it `[HEURISTIC]`.
- **Table 3.1** uses `12,111` at $d = 8$ and `1,109` at $d = 6$. The repository's verified $d = 8$ champion is `12,119` (`d8_venn_v2x4_12119.json`, independence re-checked in Beat 2A), so $I_8^{\mathrm{crys}} = 0.024000$, not $0.024026$.
- **Logic of the "two-part open problem."** $\Lambda_\infty > 0$ is **neither necessary nor sufficient** for $\Theta < \vartheta$:
  - Not necessary: a gap can come from the middle of the window even if the initial slope tends to 0.
  - Not sufficient: freezing could move toward $u_1$ (the report's own Mode B).

  It is a useful diagnostic, not a milestone on the proof path.

---

## 2. Track 30-2: all `[PROVED]` items pass

- **Subadditivity.** The block-2 factor equals $7^{n_2}\langle p_2, K^{\otimes n_2}p_2\rangle = 1$ because $K^{\otimes n_2} * p_2 \equiv 7^{-n_2}$. So $nQ$ is additive on products, $n\max Q$ is superadditive, and Fekete applies.
- **3-defect identity.** It sums to $2u_1\sum_x m_x - Q_j = 2u_1 - Q_j$.
  - $D_{\mathrm{incoh}} \ge 0$ since $|A_x| \le m_x$.
  - $D_{\mathrm{subext}} \ge 0$ since the smoothed fiber rescaled by $7^{n-1}$ lies in $\mathcal M_1$. For $q \in \mathcal M_1$, nonnegativity forces $|\hat q(3)| \le 1/(2\cos\frac\pi7) = u_1$: among 7 equally spaced phases, one lies within $\pi/7$ of $\pi$.
  - $D_{\mathrm{phase}} \ge 0$ trivially.
- **2-point blindness:** the witness $r = x_{\mathrm{Lov}}^{\otimes n}/\vartheta^n$ gives $Q \equiv 2u_1$.
- **$E_{\mathrm{act}}(C) = |C|(1 - \rho_n)$:** the DC term of $\langle g, W g\rangle$ is $|C|^2/\vartheta^n$ and $\widehat w$ vanishes on $\mathcal Z_n$.
- **Useful addition:** every $p \in \mathcal M_n$ satisfies $p \le (W_{u_1}p) \equiv \vartheta^{-n}$ pointwise. So $H(p) \ge n\ln\vartheta$, i.e. $\Delta_H \ge 0$ on the whole min-face. Combined with the entropy–slope floor, $\Lambda_n(u_1^+; p) \ge F_{u_1}^{-1}(\Delta_H(p)) \ge 0$, and the slope vanishes only for entropy-saturated laws. This is the cleanest statement of the §2.5 bridge.

---

## 3. Track 30-3

### 3.1 Cor S30-3A.Bridge and the $\overline{C_7}$ edge convention (critical check): PASS

- In $\overline{C_7}$, distinct $a, b$ are **non-adjacent iff $a - b \in \{\pm1\}$**. A set is independent in $\overline{C_7}^{\boxtimes n}$ iff every nonzero difference has some coordinate in $\{\pm1\}$.
- Min-face condition: every $v \in H^\perp\setminus 0$ has a coordinate in $\{\pm3\}$. Given $w \in H^\perp\setminus0$, apply this to $v = 4w \in H^\perp$: some $v_j \in \{3,4\}$, so $w_j = 2v_j \in \{6, 1\} = \{\pm1\}$, because $4 \cdot 2 \equiv 1$.
- **So $H^\perp$ itself is a linear independent set of $\overline{C_7}^{\boxtimes n}$.** The "$2H^\perp$" (30-1) and "$3H^\perp$" (30-3) phrasings are correct, because $kH^\perp = H^\perp$ for any subspace, but they are redundant.
- G13 (Lean, `primeCycleCompl_linearIndepNum_eq`) gives $\alpha_{\mathrm{lin}}(\overline{C_7}^{\boxtimes n}) = 7^{\lfloor 2n/6\rfloor} = 7^{\lfloor n/3\rfloor}$ **for every $n$**. Hence $\dim H^\perp \le \lfloor n/3\rfloor$ and $\Delta_H \ge \tfrac23\ln7 - \ln\vartheta = 0.098012$.
- The floor $F_{u_1}(x) = h_2(x) + x\ln(2u_1)$ then gives $0.019473$. Arithmetic re-checked; the per-coordinate entropy bound $h_2(\lambda) + \lambda\ln2$ for jumps in $\{0, \pm1\}$ is right.
- **Scope:** this is a floor for **linear** min-face laws only. It says nothing about $\Lambda_\infty$, whose best upper bound, 0.194, comes from a nonlinear law already below the linear minimum of 0.2547.

### 3.2 `Thm S30-3C.1`: the $k = 3$ certificates pass, the $k \ge 4$ extension needed repair

- **$k = 3$.** Every diagonal triple is a closed clique with exponent sum 0, and every off-diagonal clique entry has exponent $\ge 1$. Off-diagonal clique counts: 8 for $C_7$, 4 for $C_5$, 3 for $\overline{C_7}$.
- **$k \ge 4$ as written fails.** With tuples $(A, B, C, C)$ and exponents $(\alpha, \beta, \gamma, 0)$, three off-diagonal entries keep exponent 0 for $C_7$. Example: $(3,3,3,2)$ is a closed 4-clique with exponent $0 + 0 + 0 + 0$.
- **Repair (proof for every $k \ge 3$).** Use tuples $(A, B, C, \dots, C)$ with exponents $(k-2)\alpha$, $(k-2)\beta$ and $\gamma$ on each of the $k-2$ copies. For an index $(i, j, l_3, \dots, l_k)$ whose entry is a clique, the exponent equals $\sum_t(\alpha_i + \beta_j + \gamma_{l_t})$, and each 3-subtuple $(a_i, b_j, c_{l_t})$ is a clique. Each summand is therefore $\ge 1$, except the summands with $i = j = l_t$, which equal 0. The total is 0 only on the true diagonal and $\ge 1$ otherwise.
- An LP check finds feasible exponents for $k = 4, 5, 6, 7$ for $C_7$, $C_5$ and $\overline{C_7}$.
- **$H_{27}$:** I could not re-verify $\langle 8\rangle$ because the receipts lack the vertex labelling. It is not needed: restricting to an independent set gives $\Phi(T_{H_{27}}) \ge \alpha(H_{27}) = 6$, so $\Phi(T_{C_5\boxtimes H_{27}}) \ge 18 > 17.50$. **The closure of the $T_G^{(k)}$ route stands.**

### 3.3 `Thm S30-3B.1`–`3B.2`

- **(1) Lovász PSD ceiling:** valid. The restriction of $W_{u_1}^{\otimes n}$ to the subgroup $H$ is a PSD convolution, so its Fourier coefficients are $\ge 0$, and $E_H$ includes $0$.
- **(2) Support-fiber lemma:** valid ($4 \cdot 2\sigma_j \equiv \sigma_j$).
- **(3) Weight bands:** the thresholds 0.5977 and 0.8874 check out ($u_1^{-x} \le B$ and $e^{h_2(x)} \le B$). This proves Conjecture D *for bad vectors in those bands*. The bounded-$\gamma$ statement has $K(\gamma) = 0.0656/\gamma + 0.514$, which is unbounded as $\gamma \to 0$, so it is not the uniform-$K$ conjecture.
- **(4) Lines induce $C_7$:** valid.
- **`3B.2`:** the family $H_m$ satisfies Conjecture D with codimension 1 ($H' = \mathrm{EF}^{\otimes m}$). So "provably failing Conjecture D" should read "random slicing provably fails". That Chang's subspace $(\mathrm{span}\,\Lambda_\eta(C))^\perp$ reduces the bad set in general is a conjecture.

### 3.4 Not re-verified (no scripts shipped)

`Thm S30-3B.3` (coset $U_{c_7} = 0.849936$), the ψ₂ thresholds 0.7473 / 0.6844 / 0.9550, the `[6,2]_7` three-value AP, and `Discovery S30-3A.2`. Two scope notes on the last item:

1. $\vartheta'_{\mathcal A_2}(G_M) \ge \vartheta'(G_M)$, since restricting dual support raises a minimum. So `Open Lemma S30-3A-Main` is a *stronger* target than the full-Schrijver version.
2. Evidence exists only at $d \le 4$. The supremum over $d$ needs control of $\vartheta'_{\mathcal A_2}$ on block-diagonal $M$, and Schrijver $\vartheta'$ is not multiplicative under $\boxtimes$.

---

## 4. Stage 31: what is still viable

1. **The core obstruction, stated plainly.**
   - R30-1 converts $\Theta < \vartheta$ into a uniform lower bound on $\int\Lambda_n$ near $u_1$. That is equivalent to proving $\Theta_{\mathrm{COP}(s_0)} < \vartheta$ at some $s_0 < 0.6$, i.e. a lower bound $m_n(s_0) \ge \mu^n$ with $\mu > \vartheta^{-1}$.
   - Lower bounds on $m_n$ do not tensorize: $m$ is submultiplicative, and copositive certificates are not closed under $\otimes$.
   - The only $\otimes$-closed cones we know (PSD, and the DNN-type cones) are blind to edge mass (Stage 19 Wall 15).
   - **Stage 31 must find a certificate family closed under $\otimes$ that is not a cone condition on $L_s$.** Examples: a nonlinear functional inequality in $p$ (entropy/Gibbs type, as in the bridge theorem) or a family indexed by $n$ with an explicit recursion.
   - The certified $d = 2$ data (§1.2–1.3, plus $\mathcal K_1$) are the calibration target.
2. **$\Theta_{\mathrm{lin}} < \vartheta$ through `Open Lemma S30-3A-Main`.** It is self-contained and finite-dimensional at each $d$, it is the last linear gap, and it is testable now at $d = 5, 6$. First settle how $\vartheta'_{\mathcal A_2}$ behaves on direct sums.
3. **Conjecture D, middle band $w/n \in (0.5977, 0.8874)$ as $\gamma \to 0$.** Make "Chang subspace reduces the bad set" precise and test it on the $n \le 12$ families.
4. **Initial-slope problem (Lemma 2B, $\sup_n \max_{\mathcal M_n} Q < 2u_1$).** Keep it as a diagnostic, not as a step on the proof path (§1.4). It is a clean rank-one positivity question, with an entropy-saturation characterization of the zero-slope case (§2).
5. **Retired in Stage 30, and they stay retired:** $T_G^{(k)}$ and $I + A_G$ functionals, Krein `Tr(PT)`, the `N_4` maximum ceiling, Voronoi OT, Mechanism V moment comparison, deterministic raw hole volume, and bare R29-1 on linear codes.
