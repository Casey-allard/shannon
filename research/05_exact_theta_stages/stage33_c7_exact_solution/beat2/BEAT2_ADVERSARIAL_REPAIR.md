# Stage 33 Beat 2A: Cross-Family Adversarial Audit & Repair

- **Auditor:** `adversarial-repair` (Claude Opus 5.5 High) | **Launch:** `#584`
- **Audited pitches:**
  - [33-A](file:///home/callard/shannon/research/05_exact_theta_stages/stage33_c7_exact_solution/beat1/BEAT1_T33_A_CONFLICT_PHASE_DUAL.md) (`#582`)
  - [33-B](file:///home/callard/shannon/research/05_exact_theta_stages/stage33_c7_exact_solution/beat1/BEAT1_T33_B_FACE_TO_CODE_ROUNDING.md) (`#580`, `#581`)
  - [33-C](file:///home/callard/shannon/research/05_exact_theta_stages/stage33_c7_exact_solution/beat1/BEAT1_T33_C_ZUIDDAM_SPECTRAL_POINTS.md) (`#583`)
- **Method:** pen-and-paper, line by line. No compute.
- **Corridor:** unchanged.
- **Notation:** $F_x(s)=x^\top W_s^{\otimes n}x=a_0+g_x(s)$, where $a_0=\Vert x\Vert_2^2$ and $g_x$ is the off-diagonal part. $m_n(s)=\min_xF_x(s)$, and $\Theta_{\rm COP}(s)=\lim m_n(s)^{-1/n}$.

---

## 0. Verdict Table

| Claim | Verdict | One line |
|---|---|---|
| **B33-0** (subsampling refutes my $(\mathrm S_{s_0})$) | **PASS. I accept the correction.** | Correct. My Lemma A33-1 was a valid implication, but its hypothesis can never hold for any graph. I withdraw it in favour of A33-1'. |
| **A33-1'** (off-diagonal log-convex stability) | **PASS (implication) / hypothesis `[OPEN]`** | The proof checks. §1.2 gives the exact adversary class: sets with a *suppressed tilted conflict enumerator*. |
| B33-0b (convex frontier, jump at $\varepsilon=0$) | PASS | It also makes my Phase-0 "decisive diagnostic" ($n\Lambda_n(u_1^+)$) **non-decisive**. Corrected in §1.3. |
| B33-1 / **B33-1'** (face-to-code duality, PSD Cauchy–Schwarz bridge) | **PASS** | Clean and valuable. Corollary: if $\Theta<\vartheta$, every face distribution has $\alpha_x\to0$ exponentially (§2). |
| B33-2 (Galois carries no $e^{\Omega(n)}$ cost; $C_5$ odd-$n$ calibration) | PASS | |
| B33-3 Route 1 / Route 2 | PASS / **HEURISTIC** | Route 2 bounds what *generic rounding* can achieve. It is not a bound on $\alpha$. |
| B33-4 (concavity, extreme points with support $\le5^n$, Fekete) | PASS | |
| Chiral $M_2$ value $0.388068$ | PASS (as a certified upper bound) | Optimality is heuristic. |
| `8K₁⊔2K₂` seam soft code | PASS (arithmetic) / **trivial** | It is just $I_{10}$ with two vertices split into dimers. It is the expected way soft codes sit at $s<1$. |
| 33-A.1, **33-A.2** (rank-3 slice Gram) | **PASS** | Verified. Q1 answered: $G_{\rm circ}\notin\mathcal{CP}_7$, and the Lovász kernel $W_{u_1}(C_7)\notin\mathcal{CP}_7$ (§3). |
| 33-A.3(1) single RLT cut | PASS (valid cut) | Its scaling past $n=2$ is unknown. |
| 33-A.3(3) $s\Theta_{\rm COP}(s)$ monotone | PASS | Upgraded to a **Lipschitz/freezing lemma** (§3.3). |
| 33-A.3(4) "truncated-power packing caps at 2.5724, so (S) is equivalent to…" | **FAIL as stated** | By GV, $\alpha(G_{n,<\beta})^{1/n}>\vartheta$ for every $\beta<0.2562$. The 2.5724 figure caps one construction, not the graph. The real obstruction is *weighted* (§3.2). |
| **33-C.1(1),(4),(5)** ("$\Theta_{\rm COP}(s)=\min_{F\in\Delta(\mathcal G_{\rm wt})}F(I+sA)$", ghost immunity) | **FAIL (withdraw)** | Strassen duality on that semiring gives $\min_FF(I+sA_G)=\Theta(G)$ for **every** $s>0$. $\alpha_{\rm wt}$ is not the semiring subrank (§4). |
| 33-C.1(2),(3) (pullback submultiplicativity, `W32.3` edge) | PASS / **no content** | Valid, but the minimum over pullbacks is $\Theta(G)$ at every $s$. Nothing is gained over $s=1$. |
| 33-C.1(3) "$F_s(K_2)\ge2/(1+s)$, escapes Wall I" | **FAIL** | Spectral points are bounded below by the asymptotic subrank ($=1$ for $K_2$), not by $\alpha_{\rm wt}$. |
| Lemma 33-C.0, Obs 33-C.1, Lemma 33-C.2 | PASS | All are narrow negatives. |
| Prop 33-C.3 ($(X\otimes X)\mathrm{Swap}$ not PSD on $\Lambda^2$) | PASS as mechanism | It explains why the naive tensor *can* fail. It does not show that $\mathcal K_2$ escapes ghosts. |
| "$\mathcal K_1(G_{27}^{\boxtimes n})$ collapses to $\Omega(9^n)$ via $g^{\rm tel}$" | **CONDITIONAL** | Thm 32-3B.1 uses $\mathbb Z_7^n$ Fourier analysis. $G_{27}$ needs an association-scheme version. |
| `33-C3` "lift $\Theta(H_7)<\vartheta^2\Rightarrow\Theta(C_7)<\vartheta$ via U23-3" | **CONDITIONAL / suspicious direction** | $H_7\supseteq C_7^{\boxtimes2}$ has *fewer* independent sets, and dense $C_7$ codes *do* contain $E_{(2,2)}$ pairs (U23-3). A bound on $\Theta(H_7)$ therefore does not obviously constrain $C_7$ codes. U23-3 must be re-audited before any compute. |

---

## 1. My Lemma A33-1 and Its Repair

### 1.1 B33-0: correct, accepted
Re-derivation: $\mathbb E[F_{\hat x_M}]=\tfrac1M+\tfrac{M-1}{M}m_n(s_0)$. With $M\approx2e^{-\varepsilon n}/m_n$, the diagonal $1/M\approx\tfrac12e^{\varepsilon n}m_n$ dominates. The conflict mass $\le2m_n$ is exponentially smaller, so $\kappa\le6ne^{-\varepsilon n}$ ✓.

So the hypothesis of $(\mathrm S_{s_0})$ ("near-optimal $\Rightarrow$ linear conflict") **is false on every graph**. My Lemma A33-1 was logically valid but vacuous. Credit to `infdim-geometer`.

### 1.2 A33-1' (off-diagonal): the proof checks, and here is the adversary class
- **Proof check.** $\ln g_x(e^t)$ is log-sum-exp over $k\ge1$, so it is convex with derivative $\tilde\kappa_x$ ✓. The two cases (diagonal-heavy vs. spread) and the constants work out ✓. The requirement is $\delta<c\ln(s_1/s_0)\le0.589c$.
- **What $(\mathrm S^{\rm off}_{s_0})$ actually demands** (for $x=$ uniform on a set $S$): if $\vert S\vert\ge e^{-\varepsilon n}/m_n(s_0)$, then
  - the $s_0$-weighted conflict count per point satisfies $c_S(s_0)\ge e^{-(\varepsilon+\delta)n}$, and
  - the conflicts sit at linear conditional Hamming weight.
- **Free part `[PROVED]`.** Lovász gives $g\ge m-a_0$. So the first conclusion holds automatically for $\vert S\vert\ge2\vartheta^n$ at $s_0=u_1$. The content lives only in the size window $[e^{-\varepsilon n}\vartheta^n,\vartheta^n]$ with $\varepsilon<I_\infty=\ln(\vartheta/\Theta)$.
- **Candidate adversaries, checked:**
  - (a) Independent sets of size $\ge e^{-\varepsilon n}\vartheta^n$. These exist only if $\Theta\ge\vartheta e^{-\varepsilon}$, which is consistent with the lemma's conclusion.
  - (b) Mixtures with an independent set reduce to (a).
  - (c) Random sets and random linear codes of size $e^{-\varepsilon n}\vartheta^n$ have $c_S(u_1)\approx\rho\bar\vartheta^n=e^{-\varepsilon n}$. So $g\approx m$ ($\delta\approx0$), and $\tilde\kappa\approx\frac{2u_1}{1+2u_1}n=0.526n$. They **satisfy** the hypothesis.
  - (d) **Ghost G8: tilted-enumerator-suppressed sets.** These are sets or codes of size $\ge e^{-\varepsilon n}\vartheta^n$ whose $u_1$-weighted conflict enumerator $\sum_wN_wu_1^w$ is $e^{-\Omega(n)}$ *below random*.
    - Expurgating low-weight conflicts does **not** do this. At rate near $R_\vartheta$, GV-expurgation removes weights $<0.2562n$, while the $u_1$-tilted mass sits at weight $\approx0.526n$.
    - So G8 requires near-Lovász-tight structure at the tilted weight.
  - **Conclusion `[CONDITIONAL]`.** $(\mathrm S^{\rm off}_{u_1})$ is *morally equivalent* to "no exponentially-near-tight soft codes with suppressed tilted enumerator". That is a clean, unrestricted, falsifiable statement, and it is the Phase-2 target for Track A.
  - If G8 sets exist at $u_1$, move to $s_0>u_1$, where high-weight conflicts get more weight.

### 1.3 Correction to my Phase-0 "decisive diagnostic"
By B33-0b, $\Phi_\infty(\varepsilon)=0$ for every $\varepsilon>0$, whatever the value of $\Lambda_\infty(u_1^+)$. So whether $n\Lambda_n(u_1^+)$ grows linearly is **not** decisive for $\Theta<\vartheta$. That was my error.

The correct diagnostic is the **off-diagonal frontier**
$$\Psi_n(\varepsilon;s_0):=\min_{a_0(x)\le e^{\varepsilon n}m_n(s_0)}\tfrac1n\ln\frac{m_n(s_0)}{g_x(s_0)}$$
together with the conditional weight $\tilde\kappa$ at the minimizers. Compute it for $n\le3$ on $C_7$, $C_5$ (where it must blow up, via $I_5$) and $G_{27}$ (the positive control).

Current data: $\Lambda_1=0.2341$, $\Lambda_2\le0.1940$, $\Lambda_3\le0.2074$. Per-coordinate face conflict is falling, which is mildly against stability at $\varepsilon=0$ itself.

---

## 2. Track 33-B: Other Claims

- **B33-1 (face identity).** $x\in M_n\Rightarrow T_n*x\equiv\vartheta^{-n}$ ✓. Then $x(I)\le\langle x,T_n*\mathbf 1_I\rangle=\vert I\vert\vartheta^{-n}$ ✓. Exponential-clock Caro–Wei gives $\Pr[v\in I]=x(v)/(W_1x)(v)$ ✓.
  - **Corollary `[PROVED]`.** $\max_{x\in M_n}\alpha_x(C_7^{\boxtimes n})\le\alpha_n/\vartheta^n$. So if $\Theta<\vartheta$, *every* face distribution has exponentially small weighted independence number. Face-to-code rounding succeeds **iff** $\Theta=\vartheta$. That makes Track B a correctly posed Hypothesis-B program: its success and failure are both decisive.
- **B33-1'.** $\langle x,W_{u_1}\mathbf 1_I\rangle\ge x(I)$ and PSD Cauchy–Schwarz with $\langle\mathbf 1_I,W\mathbf 1_I\rangle=\vert I\vert$ ✓. This is the right primal tool.
- **B33-2.** The $C_5$ odd-$n$ calibration (zero independent sets on the face, but constant rounding capture $0.7236$) correctly refutes my "Galois cost" worry ✓.
- **B33-3.**
  - Route 1 ✓.
  - Route 2's "sparse core cannot be saved" describes the limit of *generic* rounding (Shearer/AKS). Structured graphs of degree $\Delta$ can have $\alpha\sim\vert S\vert/2$. Tag it `[HEURISTIC]`.
- **B33-4** ✓.
  - Extreme points: there are $5^n$ real equality constraints (counting real and imaginary parts, plus mass), so extreme points have support $\le5^n$ ✓.
  - Concavity: $\kappa=\text{const}-\text{PSD quadratic}$ ✓.

---

## 3. Track 33-A

### 3.1 Theorems 33-A.1 and 33-A.2: PASS; answer to Q1
- **33-A.2 checks.** $v_r^*G^{(k)}v_r=\vartheta^n\langle y^{(r)},Wy^{(r)}\rangle$. It picks up only modes $(\eta;r)$ with $\lambda_\eta>0$, and those lie in $\mathcal A_n$ for $r=\pm1,\pm2$, so they vanish ✓.
  - Other checks: $\mathbf 1^\top G\mathbf 1=\vartheta$ (marginal rigidity) ✓, and $\operatorname{tr}G=1-\kappa^{(k)}$ (from $\vartheta^nF_x=1$) ✓.
- **Q1: is $G_{\rm circ}$ completely positive? No `[PROVED]`.** $G_{\rm circ}$ has trace 1, vanishes on $C_7$-edges, and has $\langle J,G\rangle=\vartheta$. A CP matrix with those properties certifies $\alpha(C_7)\ge\langle J,X\rangle/\operatorname{tr}X$ (Motzkin–Straus / de Klerk–Pasechnik). That would give $3\ge\vartheta=3.3177$, a contradiction.
- **Also: $W_{u_1}(C_7)\notin\mathcal{CP}_7$ `[PROVED]`.**
  - Any CP factorization of a matrix with pattern $C_7$ splits into edge blocks $\begin{psmallmatrix}p_i&u_1\\u_1&q_{i+1}\end{psmallmatrix}\succeq0$ with $q_i+p_i\le1$.
  - Multiplying around the odd cycle gives $u_1^{14}\le\prod p_iq_i\le4^{-7}$, i.e. $u_1\le\tfrac12$. But $u_1=0.555$.
  - So slice Grams of real $x$, namely $\vartheta^nS^\top W^{\otimes(n-1)}S$, need not be CP. A CP argument alone cannot separate them from $G_{\rm circ}$.
  - The obstruction must use the **joint structure**: nonnegative slices $S\ge0$, all marginals on lower faces, and all $n$ coordinates at once. This is exactly the twisted-section versus marginal-rigidity tension.

### 3.2 33-A.3(4) and Q2: the truncated power is not an obstruction
Let $G_{n,<\beta}$ have edges only for conflicts of Hamming weight $<\beta n$.
- **GV bound.** $\alpha(G_{n,<\beta})\ge7^n/\sum_{w<\beta n}\binom nw2^w$. So
  $$\alpha(G_{n,<\beta})^{1/n}\ \ge\ 7e^{-(H(\beta)+\beta\ln2)}\ >\ \vartheta\quad\text{for all }\beta<0.2562,$$
  where $H(\beta^*)+\beta^*\ln2=\ln\bar\vartheta$ `[PROVED]`.
- The "2.5724 cap" is the rate of one disjoint-clique construction, not $\alpha(G_{n,<\beta})$.
- **Repair.** The real constraint on a high-weight-tail adversary is *weighted*. It must keep $\sum_{w\ge\beta n}N_ws_0^w\le e^{-\eta n}\cdot\vert S\vert m_n(s_0)$ at size $\ge e^{-\varepsilon n}/m_n$. That is Ghost G8 (§1.2). Study the weighted enumerator, not truncated-graph packings.

### 3.3 New: Lipschitz bound on freezing `[PROVED]`
- **Lemma.** Since $0\le\kappa_x\le n$, we have $\frac{d\ln(1/m_n)}{d\ln s}\in[-n,0]$. So $\ln\Theta_{\rm COP}$ is 1-Lipschitz in $\ln s$.
- **Freezing.** Once the minimizers freeze onto maximum independent sets (Stage 30 observed $s_c\approx0.59$–$0.61$ up to $d=8$), $m_n(s)=1/\alpha_n$ from then on. Hence
  $$s_c(n)\ \ge\ u_1\cdot\vartheta/\alpha_n^{1/n},\qquad s_c^\infty\ \ge\ u_1\vartheta/\Theta\ \ge\ u_1\cdot\vartheta/\vartheta=u_1.$$
- **Values.** With the record bound, $\Theta\ge3.2588$, so only $s_c^\infty\ge u_1$ follows. At finite $n$: $s_c(2)\ge0.582$ and $s_c(3)\ge0.574$, consistent with the observed $\approx0.6$.
- **Use in reverse.** A rigorous *upper* bound $s_c^\infty\le s^*$ immediately gives $\Theta\ge\vartheta u_1/s^*$. A lower bound $s_c^\infty\ge s^{**}$ gives no upper bound on $\Theta$ by itself. But **the entire gap must be accumulated inside $[u_1,s_c^\infty]$**, which localizes Track A's window.

---

## 4. Track 33-C: Theorem 33-C.1's Duality Is False; Repair Route

**The error.** In any Strassen-type duality, the min over the asymptotic spectrum equals the **asymptotic subrank** $\tilde Q(a)=\lim Q(a^{\otimes n})^{1/n}$, where $Q(a)=\max\{k:\ k\cdot1\le a\}$.

Under 33-C's preorder:
- $I_k\le W$ means an injective map that sends distinct points to *zero* entries of $W$. So $Q(W)=\alpha(\operatorname{supp}W)$, the independence number of the graph of positive off-diagonal entries.
- For $W=I+sA_G$ with any $s>0$, $\operatorname{supp}(W^{\otimes n})=G^{\boxtimes n}$.
- Therefore $\min_{F\in\Delta(\mathcal G_{\rm wt})}F(I+sA_G)=\Theta(G)$ **for every $s\in(0,1]$**.
- At $s=u_1$ this is $\Theta(G)$, not $\vartheta(G)=\Theta_{\rm COP}(u_1)$, so 33-C.1(1) and (5) fail.
- $\alpha_{\rm wt}=(\min x^\top Wx)^{-1}$ is supermultiplicative and additive, but it is not $Q$.

**Consequences:**
- (3): "$F_s(K_2)\ge2/(1+s)$" fails. Some spectral point attains $\tilde Q(I+sA_{K_2})=1$.
- (4): "ghost immunity" is meaningless here.
- (2): the pullbacks are valid submultiplicative bounds, but $\min_FF_s=\Theta(G)$ at every $s$, so nothing is gained.

**Constructive repair `[CONDITIONAL]`.** To make $\Theta_{\rm COP}(s)$ a spectral minimum, use **Fritz's generalized Positivstellensatz** for preordered semirings (2020–21) with an $\alpha_{\rm wt}$-*adapted* preorder. For example: $W\preceq W'$ if $\alpha_{\rm wt}(W\otimes X)\le\alpha_{\rm wt}(W'\otimes X)$ for all $X$, or a polynomial-growth refinement.
- *Pros:* the resulting spectrum consists of conflict-aware monotone homomorphisms, and its minimum could equal $\Theta_{\rm COP}(s)$.
- *What must be checked:* Fritz's hypotheses (order-unit, Archimedean, polynomial growth).
- *What it buys:* a genuine "COP($s$)-spectrum". The Track A–C bridge would be real, and $\Theta<\vartheta$ would follow from a point with $F(I+s_1A_{C_7})<\vartheta$ for some $s_1\le1$.

---

## 5. Phase 2 Priority Ranking (sharp)

1. **Track A: $(\mathrm S^{\rm off}_{s_0})$ via the Ghost-G8 question.**
   - Compute the off-diagonal frontier $\Psi_n(\varepsilon;s_0)$ and $\tilde\kappa$ for $n\le3$ on $C_7$, $C_5$ (must fail) and $G_{27}$ (positive control; a gap must accumulate in $[u_1(G_{27}),s_c]$).
   - Theory: prove the tilted-enumerator suppression bound for sets of size $\ge e^{-\varepsilon n}\vartheta^n$, using twisted sections plus marginal rigidity (33-A.2) and the non-CP facts of §3.1.
   - Window: localized to $[u_1,s_c^\infty]$ (§3.3).
2. **Track B: rounding as the exact Hypothesis-B test.**
   - By the §2 corollary, rounding succeeds iff $\Theta=\vartheta$. Keep B33-1' as the engine.
   - Most informative computation: exact $\max_{x\in M_n}\alpha_x$ for $n=2,3$, which equals $\alpha_n/\vartheta^n$ if rounding is tight. Use it to learn *which face extreme points* carry the best independent sets.
   - Low priority: `8K₁⊔2K₂`-type "independent set plus dimers" soft codes (trivial).
3. **Track C: re-found it on a correct duality.**
   - Withdraw 33-C.1(1),(4),(5).
   - Pursue the Fritz-preorder conflict-aware spectrum (§4) as the only route to a genuine COP($s$) spectral point.
   - Run the $\mathcal K_2$ ghost-lift test (Prop 33-C.3) as pure theory first.
   - Audit Stage 26 U23-3's lift direction before any $H_7$/D5/D6 compute.

*Hygiene:* pure analysis. 0 compute, 0 edits outside `beat2/`, and `scratch/` is empty.
