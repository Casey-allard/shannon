# Stage 32 Phase 3: Cross-Family Adversarial Audit & Constructive Repair

- **Auditor:** `adversarial-repair` (Claude Opus 5.5 High) | **Launch:** `#570`
- **Audited:**
  - [S32_1_BLADE_ZONOTOPE_LPTILE.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track1_softtile/S32_1_BLADE_ZONOTOPE_LPTILE.md) (`#565`)
  - [S32_2_COUPLED_MDS_AND_FRONTEND.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track2_expander/S32_2_COUPLED_MDS_AND_FRONTEND.md) (`#568`)
  - [S32_3_EXACT_JAMMING_AND_3PT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/S32_3_EXACT_JAMMING_AND_3PT.md) (`#569`)
- **Corridor (UNCHANGED):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7)=3.3176672074$. The audited $d=700$ checkpoint is $3.2588407547461085$.
- **Constants:** $u_1=0.5549581321$, $\bar\vartheta=1+2u_1=2.1099162642$, $c_*=1+\cos(2\pi/7)/\cos(\pi/7)=1.6920214716$, $\rho_*=\ln F_0/\ln\bar\vartheta=0.6061939$.
- **Compute.** One tiny CPU-only check: an independent $B_n$-orbit LP for $C_n^{\rm full}$ at $n\le5$, written from scratch with no shared code. `scratch/` is empty afterwards.
- **Method.** Every other verdict is pen-and-paper, line by line.

---

## 0. Verdict Ledger

| Claim | Verdict | Key reason / repair |
|---|---|---|
| **32-3B.1** Parrilo $\mathcal K_1$ collapse $>0.37147\,\vartheta^n$ | **PASS** | All $\mathcal K_1^*$ dual conditions verified (§3.1), for every $s\in[u_1,\infty]$. The constant equals $1/(1+c_*)=1/\vert\lambda_{\min}(G_\triangle)\vert$, an exact identity (§3.1). |
| 32-3B.1(4) $(1-O(1/n))\vartheta^n$ via $\bar g_n$ | **PASS WITH REPAIR** | The written proof is a sketch ("…dots"). I give the missing three-regime estimate (§3.1). |
| Obs 32-3B.1b ($\mathcal K_2$ naive 4-tensor) | PASS (numeric) | It is an observation about one ansatz. It is not an obstruction for $\mathcal K_2$. |
| **32-3B.2(1)–(3)** ($L^{(0)}\succeq0$, $P_2\succeq p_1^2J$, BF, $S_3$, idempotent) | **PASS** | The Schur-complement identity checks exactly. |
| **32-3B.2(4)** ($L^{(\bar0)}\succeq0$ with $\kappa=1+O(\varepsilon)$) | **CONDITIONAL** | Certified only for $d\le3$. No all-$n$ proof is given. So "full $S_3$-3pt collapse" requires both Conj 32-3B.3 and an all-$n$ $L^{(\bar0)}$ lemma. |
| **Conj 32-3B.3** ($C_n^{\rm full}\equiv c_*$) | **HALF PROVED** | **New Thm R32-7** gives $C_n^{\rm full}\ge c_*$ for all $n$ exactly, with rigidity on the $\pm2$ slices. The conjecture reduces to existence of an exactly flat optimum. Equality is independently re-confirmed for $n\le5$. |
| Prop 32-3B.4 (integral primal) | PASS | Its $C_n\sim(7/\vartheta)^n/n$ is exponential, so it is not flat. It is correctly described as illustrative. |
| Prop 32-3A.1, Thm 32-3A.2, census logic | PASS | EF53's $D_{\rm bag}=0$ correctly refutes a standalone parity bound. "Beating $\vartheta$ at step $n$" means per-step $\alpha_n/\alpha_{n-1}<\vartheta$, which is not asymptotic. |
| Prop 32-3C.1 ($2^n$-box dilution) | CONDITIONAL (as labelled) | It needs Conj 32-3B.3, an all-$n$ $L^{(\bar0)}$, and an extension of the flat witness to the box variables. |
| **32-2.A** rate-budget law $\alpha<0.009194$ | **PASS (scope note)** | Valid for *rate-transfer* back-ends. *Density-transfer* back-ends and *occupancy* (non-oblivious) extraction escape it (§2.1). |
| **32-2.B1** preimage monotonicity | **PASS** | Homomorphism plus pull-back of primal. |
| **32-2.B2** 1-dim dichotomy ($3.228808$, $2/7$) | **PASS** | Every step checked, including the domino argument and arc-transitivity for Hoffman tightness. |
| "Coupled MDS are **genuine adversaries**" | **OVERCLAIM → relabel** | At fixed $s=2$, $r=2$ is constant, so nothing about $r\le K\gamma n$ can be refuted. The witnesses even imply decay per extra dimension (§2.3). |
| "Free-$H'$ D/D' **pass in codim 1**" | **TOY / non-diagnostic** | In these toys the forced $H'=H_0^{\oplus m}$ is itself codim 2 and *edge-free*. |
| 32-2.2 (explicit constants) | **PASS** | Both the $s=1$ and the $s$-step peeling inductions are verified. |
| **32-2.C1** $\rho\ge\cos(2\pi/7)$ | **PASS** | Three lines, correct. Calibrated with equality on $C_6$. |
| Lemma R32-1 / R32-2 (formal) | PASS | `#568` correctly fixed my rounding $0.3032\to0.30262$. |
| **S32-1A.1** quotient Nullstellensatz | **PASS** | Clean. Edge-freeness gives $N'^\top(B_1^r\setminus0)\subseteq Z_k$, then Alon interpolation on $B_1^r$. |
| **S32-1A.2(1)–(2)** design duality, line obstruction | PASS | Fredholm over $\mathbb F_7$. Line cubature checks. |
| **S32-1A.2(3)** + "Nullstellensatz base 2.896 vs 1.254" table | **FAIL as theorem → HEURISTIC** | The hypothesis "rows span $\mathbf 1$" *is* $D_{\min}\le2r$, so it is circular. The zonotope itself is an exact counterexample to the counting threshold (§1.2). |
| S32-1A.3 slice-rank wall | PASS | It is a wall for the *canonical* $F$ only, not for all polynomial methods. |
| S32-1A.4 3-AP identity | PASS (identity) / **HEURISTIC (collapse)** | The doubly-exponential collapse is an average over *all* $u$. Code columns are adversarial, and $\vert Z_k\vert\ge3^{\operatorname{rank}}$ by S32-1A.5. |
| S32-1A.5 fibre bound and dichotomy | **PASS** | Poisson over $K=\ker N'^\top$ is correct. |
| **S32-1A.6** shell elimination | PASS | Elementary and correct. **Upgraded** to the rigorous column-free **Prop R32-6** (§1.4): sharp $m_3\le2$ at $k=0$ with no LP on 4 bosses. |
| "Linear-in-$d$ log-void $0.040$–$0.061$/d" | HEURISTIC | Only $d\le6$, with a mix of worst-case, fixed-pair and sampled holes. |
| Sinkhorn equalizer bounds | PASS | Any $\mu$ gives a valid dual. Each number is a certified bound. |

---

## 1. Track 32-1 (`exact-value-theorist`)

### 1.1 `Thm S32-1A.1`: PASS
Every step checks:
- Edge-freeness forces $N'^\top y\notin S_k$ (and $\ne0$) for $y\in B_1^r\setminus0$.
- The pull-back $Q=P\circ N'^\top$ does not raise degree.
- Reduction mod $y_i^3-y_i$ preserves values on $B_1^r$ and does not raise degree.
- Uniqueness of the reduced interpolant forces $\widetilde Q=\prod(1-y_i^2)$, of degree $2r$.

**Remark.** Applied to $Z=N'^\top(B_1^r\setminus0)$ itself, the theorem says that *every ternary zonotope of rank $r$ is a degree-$(2r-1)$ even $\mathbb F_7$-design*. This is used in §1.2.

### 1.2 `Thm S32-1A.2(3)` and the "2.31× wider base" table: FAIL as a theorem; relabel HEURISTIC
Part (1) shows that "evaluation rows span $\mathbf 1$ at degree $2r$" is *equivalent* to $D_{\min}(Z_k)\le2r$. So (3), which reads "if $\vert Z_k^+\vert<M_7(d,2r)$ and the rows span $\mathbf 1$, then $D_{\min}\le2r$", is circular. The counting condition plays no role.

Worse, the generic heuristic behind it fails on exactly the sets that matter:
- $Z_k$ always contains the zonotope $N'^\top(B_1^r\setminus0)$.
- By §1.1 this zonotope has $D_{\min}\ge2r$ whatever its size, while it has only $\le3^r\ll M_7(d,2r)$ points.

So the zonotope-in-holes structure guarantees that the generic full-rank assumption fails. The bases "2.896 vs 1.254" compare a non-implication. The table should be withdrawn as evidence.

**Repair.** Keep (1)–(2). For (3), say the honest thing: $D_{\min}(Z_k)$ is controlled by whether $Z_k$ carries a design beyond its forced zonotope. That is an `[OPEN]` structural question, not a counting fact.

### 1.3 `Thm S32-1A.4`: the "Case 1 collapse" is an average-case statement
The identity is correct. But $\frac1{7^d}\sum_u\vert Z_k(u)\vert$ averages over *all* $u\in\mathbb F_7^d$.
- Admissible columns must lie in $Z_{k-1}$, and they must keep the remaining zonotope inside $Z_k$.
- By S32-1A.5, $\vert Z_k\vert\ge3^{\operatorname{rank}N'^\top}$, so a code can never collapse its holes doubly exponentially before its last column.

The `C15_d6` "$\vert Z_2\vert=0$ on 10/10 pairs" data are sampled hole pairs, not column pairs of edge-free extensions. If they were actual columns, they would certify $m_3\le2$ directly. Tag: `[HEURISTIC]`.

### 1.4 Upgrade of `S32-1A.6`: subspace-restricted fibre bound (Prop R32-6)

**Prop R32-6 `[PROVED]`.** Let $H$ be edge-free with $k$ columns peeled, $r=m_3-k$, and $Z_k$ the hole set. For **every** subspace $V\le\mathbb F_7^d$ of codimension $c$:
$$\bar\vartheta^{\,m_3-k}\ \le\ 7^{c}\,\bigl(1+\vert Z_k\cap V\vert\bigr),\qquad\text{i.e.}\qquad m_3\le k+\min_V\log_{\bar\vartheta}\!\big(7^{\operatorname{codim}V}(1+\vert Z_k\cap V\vert)\big).$$

*Proof.*
1. Write $V=\ker\Lambda$ with $\Lambda:\mathbb F_7^d\to\mathbb F_7^c$, and let $\phi=u_1^{\rm wt}\mathbf 1_{B_1^r}$, so $\hat\phi\ge0$.
2. Poisson summation gives
   $$\sum_{y:\,\Lambda N'^\top y=0}\phi(y)=7^{-c}\sum_{\lambda}\hat\phi\big(-(\Lambda N'^\top)^\top\lambda\big)\ \ge\ 7^{-c}\hat\phi(0)=7^{-c}\bar\vartheta^{\,r}.$$
3. Each image point $z\in(\{0\}\cup Z_k)\cap V$ carries fibre mass $\le1$, by the S32-1A.5(1) Poisson bound over the edge-free $K=\ker N'^\top$. $\square$

What this changes:
- The bound needs **no assumption on where the columns lie**. That removes S32-1A.6's "columns inside $(\xi^*)^\perp$" escape.
- It turns the observed hyperplane repulsion into a theorem. With $V=(\xi^*)^\perp$ and `#565`'s own table showing $Z_0\cap V=\emptyset$, we get $\bar\vartheta^{m_3}\le7$, so **$m_3\le2$ at $k=0$, sharp, with zero LP**. This holds on `CyclicIrredZeroEF53_d4`, `M4_jord`, `IrredShear_d5_n12` (all with $m_3=2$), and also on `EF53_d2` (not sharp there).
- On `IrredShear_d6` ($\approx102$ holes in $V$) it gives $m_3\le8$, already better than the raw $12.87$.

**New all-$d$ target R32-6A ("covered subspace").** For irreducible $M$, find a subspace $V$ of codimension $\le(\rho_*/\log_{\bar\vartheta}7-c)d=(0.23260-c)d$ with $\vert Z_0(M)\cap V\vert=e^{o(d)}$. Equivalently, $V\setminus0$ is covered by the sumset $S_M=B_1^d+M^\top B_1^d$ up to $e^{o(d)}$ exceptions. Then $m_3\le(\rho_*-c')d$ for *every* admissible $N$.
- Random $V$ gives nothing, since $\mathbb E\vert Z\cap V\vert=\vert Z\vert7^{-c}$.
- Structured $V$ built from low-weight dual functionals is exactly the high-bias "Case 2" mechanism. So R32-6 makes Case 2 rigorous, and only Fourier-uniform Case 1 still needs `Blade`, `LP_tile` or Sinkhorn.

### 1.5 Other items
- `S32-1A.3`: correct as a wall for the canonical $F=\prod(1-(Pv)_i^6)$. It does not exclude other polynomial methods; S32-1A.1 itself is one.
- `S32-1A.5(2)`: the $+0.4714(m_3-k)$ tax is correct and sharpens my Beat-2A hole-count remark, which was valid but lossy.
- Sinkhorn: valid for any $\mu$ on $x\ne0$, because $T(x)<1$ for $x\ne0$ (Galois). The 98–99.7% capture figures are certified upper bounds.
- **Linear-in-$d$ scaling:** $d\le6$ with mixed selection, so `[HEURISTIC]`. "Matches C23's 0.0455 nats/$d$" is a coincidence of small-$d$ numbers, not evidence.

---

## 2. Track 32-2 (`infdim-geometer`)

### 2.1 `Thm 32-2.A`: PASS, with an explicit scope statement
The logic is sound for *rate-transfer* architectures: $\vert C\vert\le\vert H\vert=7^{(R'+\alpha)n}$ with a universal back-end $R'\le R^{\rm ub}_{\rm lin}$, and $R^{\rm ub}_{\rm lin}\ge\log_7\Theta_{\rm lin}\ge R_{C23}$. The weight-band arithmetic checks: $x_*=0.81450$ with $h(x_*)=x_*\ln(1/u_1)=0.4796$, and $\beta<0.030381$.

**Loopholes it does not cover** (answering `#570`'s question):
1. **Density transfer.** The back-end bounds the density of $C$ inside a coset of a *non-edge-free* $H'$, via Lovász or `LP_tile` with the S31-2A.2 penalty. Then $\vert C\vert\le\vert H\vert\,\delta'$, and codimension carries no $7^{\alpha n}$ cost. The cost moves into how strong $\delta'$ is.
2. **Occupancy.** If $C$ meets only $e^{o(n)}$ cosets of a data-dependent $H'$, the loss is $\log(\#\text{occupied cosets})$, not $\alpha n$. This is exactly what non-oblivious D' or PFR extraction would have to supply.

So the law correctly retires *oblivious peel plus rate back-end*. It is not a universal front-end barrier.

### 2.2 `Thms 32-2.B1, 32-2.B2`: PASS

**B1.** Since $\ker\Pi_I=H_0^{\oplus(m-k)}$ is edge-free, $\Pi_I$ is a graph homomorphism and preimages of independent sets stay independent. For the primal, the pull-back $B_m(u,v)=B_I(\Pi u,\Pi v)/\vert F\vert$ is PSD, has trace preserved, and gives $\langle J,B_m\rangle=\vert F\vert\langle J,B_I\rangle$ ✓.

**B2, Case 2.**
- The generators check: $E_0(4)\ni2$, $E_0(5)\ni2$, $E_0(6)\ni0$; $E_0(1)\ni0$, $E_0(3)\ni5$, $E_0(5)\ni2$; $E_0(5)\ni2$, $E_0(1)\ni0$, $E_0(4)\ni2$. Also $v^{(5)}+v^{(6)}=v^{(4)}$ coordinatewise, and the determinant is $5\ne0$ ✓.
- The domino argument for $\alpha(G_\triangle)=14$ checks; this is the case $a_y=2$.
- $G_\triangle$ is **arc-transitive** (the order-6 map $e_1\mapsto e_1+e_2$, $e_2\mapsto-e_1$ permutes the connection set). So the Hoffman bound is tight and $\bar\vartheta=1+6/\vert\lambda_{\min}\vert$ is exact ✓.

**Case 1** (Lemma R32-1 plus B1) ✓.

**Cross-track identity `[PROVED]`.** Write $c=\cos(\pi/7)$. Then $\vert\lambda_{\min}(G_\triangle)\vert=2c+4\cos(3\pi/7)=16c^3-10c$ and $1+c_*=(2c^2+2c-1)/c$. Their difference vanishes because $16c^4-12c^2-2c+1=(2c+1)(8c^3-4c^2-4c+1)=0$, the second factor being the minimal polynomial of $\cos(\pi/7)$. Hence
$$\vert\lambda_{\min}(G_\triangle)\vert=1+c_*,\qquad\frac{1}{1+c_*}=0.37146806\ \ (\text{the Thm 32-3B.1 constant}),\qquad \frac{2\beta^2}{\vartheta^2-7}=c_*.$$
Track 32-2's triangular-torus floor and Track 32-3's $\mathcal K_1$ constant are the same algebraic number.

### 2.3 Two overclaims in §2.4 of `#568`

**(a) "Coupled MDS extensions ARE genuine adversaries to forced $H'=H_0^{\oplus m}$."**
- At fixed $s=2$, $r=s\,d_0=2$ is a constant, so no statement of the form $r\le K\gamma n$ can be refuted.
- The witnesses show density per added dimension *decaying*: $10/49$ at $s=1$, $4/49$ at $s=2$, a factor $2.5$. The implied $r/(\gamma n)$ is $1/\ln4.9=0.63$ at $s=1$ and $2/\ln12.25=0.80$ at $s=2$, both bounded.
- A genuine adversary needs $s\to\infty$ with sub-exponential density decay. That requires RS over $\mathbb F_{7^{d_0}}$ with $d_0\ge2$ ($m\le49$) and a scaling study.
- Correct statement: "at fixed $s$, density is non-decreasing in $m$ (B1), and Lovász and Schrijver certificates do not reach the per-block floor."

**(b) "Free-$H'$ D and D' pass in codimension 1."** In every toy, the forced $H'=H_0^{\oplus m}$ has codimension $r=2$ and is *exactly edge-free*. A codim-1 $H'$ with 4–8 edges is therefore not a qualitative improvement over the forced choice. The toys are too small to tell free from forced extraction. Relabel as toy data.

### 2.4 `Thm 32-2.2` explicit and `Thm 32-2.C1`: PASS
- **32-2.2, $s=1$.** Averaging $(\star)$ over $q\sim{\rm Unif}(Q)$ is valid, including $q\in W_1$ where $(\star)$ holds trivially. The information-set coordinates are jointly uniform ✓.
- **32-2.2, $s$-step.** The invariant holds: $\chi\in U_{j-1}$ evaluates to 1 on $E(q)$ for $q\in V_{j-1}$, because $q_i=0$ on $S_\chi$ forces $h_i=0$. The termination contradiction uses `empty_Q = 0` ✓. Constants check: $\sum(s-j+1)=s(s+1)/2$.
- **32-2.C1.** Correct. Note the consequence: a per-block $\rho\to0$ is impossible, so every product-aware bound must earn decay from the *number of active blocks*, as 32-2.2 does, never from per-block expansion.

---

## 3. Track 32-3 (`harmonic-physicist`, highest scrutiny)

### 3.1 `Thm 32-3B.1`: PASS

**$\mathcal K_1^*$ characterization.** I re-derived it from the Bomze–de Klerk linear form of $\mathcal K^{(1)}$, which has PSD constraints $M-M^{(i)}\succeq0$ and linear conditions on the $M^{(i)}$. The dual requires:
- PSD slices $T^{(i)}$;
- $T_{ijk}\ge0$ and fully symmetric on distinct triples;
- $T_{ijj}=T_{jij}$;
- $X=\sum_iT^{(i)}$.

The completely symmetric, entrywise-nonnegative tensor used in `#569` is a sufficient subclass ✓.

**Witness.**
- $T_{ijk}=g(i-j)g(j-k)g(k-i)\ge0$, completely symmetric because $g$ is even ✓.
- Slices $D_iGD_i\succeq0$ by Sylvester, with $G\succeq0$ by Bochner ✓.
- $X_{jk}=g(j-k)\,(g*g)(k-j)$ vanishes on edges ✓.
- $\langle W_s,X\rangle=\operatorname{tr}X$ for every $s$ ✓.

**Feasibility of $g^{\rm tel}$.**
- $x_1=0$ gives the recursion; $x_1\ne0$ gives the constant $g_1(x_1)(\vartheta/7)^{n-1}$ ✓.
- Edges are zero ✓.
- $\hat g^{\rm tel}_n(\xi)=\hat g_1(\xi_k)\vartheta^{n-k}$, with $k$ the last nonzero index ✓.

**Ratio.** $\sum\hat g^3/\sum\hat g^2$, and the geometric sum gives $1/(1+2\beta^2/(\vartheta^2-7))=1/(1+c_*)=0.37146806$ ✓ (identity in §2.2).

**Repair of part (4) (the $S_n$-average $\bar g_n$).** For $\xi$ with support size $w$ and $m_3$ entries equal to $\pm3$:
$$\hat{\bar g}_n(\xi)=\beta\tfrac{m_3}{w}\,\mathbb E[\vartheta^{\,n-K}],$$
where $K$ is the maximum of a uniform $w$-subset of $[n]$. Two regimes cover all $w$:
- **(i) $w$ fixed.** $\mathbb E\vartheta^{n-K}=\vartheta^n\binom nw^{-1}\sum_k\binom{k-1}{w-1}\vartheta^{-k}=O_w(\vartheta^n n^{-w})$. The weight-$w$ $L^2$ excess is $O_w(n^{-w})$; the $w=1$ term is $\Theta(1/n)$.
- **(ii) $w=\alpha n$, $K=\kappa n$.** The summand's exponent is
  $$f(\alpha,\kappa)=2[\kappa H(\alpha/\kappa)-\kappa\ln\vartheta]-H(\alpha)+\alpha\ln6.$$
  A grid scan gives $\sup f<0$. The maximum, $-0.018$, is approached only as $\alpha\to0$, which is regime (i). So linear-weight shells contribute $e^{-\Omega(n)}$.

Hence $\sum_{\xi\ne0}\hat{\bar g}^2=O(1/n)\,\vartheta^{2n}$, which proves (4) up to a routine Laplace/large-deviation estimate (`[PROVED mod routine LD estimate]`).

Exact check: evaluating the exact excess formula gives $n\cdot{\rm excess}=2.37,\ 1.76,\ 1.39,\ 1.31,\ 1.29$ at $n=5,10,20,40,80$. This matches `#569`'s $0.176$ at $n=10$ and $0.069$ at $n=20$.

**Corollary (5)** is correct as a statement about the $\mathcal K_1$ relaxation. The exact COP value $1/m_n(s)=\alpha$ for $s\ge1$ is untouched.

### 3.2 `Thm 32-3B.2`: (1)–(3) PASS, (4) CONDITIONAL
- **The Schur identity checks.** $\mu\,(\vartheta/7)^n=\lambda^2$ cancels the DC rank-one term. The diagonal $\lambda g(1-\lambda(7/\vartheta)^ng)\ge0$ holds by the definition of $C_n$.
- **The DC eigenvalue** of $P_2$ is $\kappa7^np_1^2\ge7^np_1^2$ ✓.
- **The off-DC part** needs $\lambda\le1$, i.e. $C_n\ge1$. That is guaranteed by Thm R32-7 below, since $C_n\ge c_*>1$.
- **What (4) needs.** The full $S_3$-3pt object requires $L^{(\bar0)}\succeq0$, and `#569` certifies this only for $d=1,2,3$.
  - My block analysis suggests the dangerous directions are controlled: the DC direction by $\kappa-1\gtrsim\lambda\vartheta^n/7^n$; the rank-one $D_hGD_h$ direction along $g$ by a ratio $7^n/(\lambda c_*^2\vartheta^n)$; Fourier modes by a ratio $\lambda\hat g/7^n$.
  - But mixed directions are not handled.
- Tag (4): `[CERTIFIED d≤3 / OPEN all n]`. **The collapse of full $\{0,1\}$-idempotent $S_3$-3pt is conditional on two lemmas:** Conj 32-3B.3, and an all-$n$ $L^{(\bar0)}$ lemma.

### 3.3 Conjecture 32-3B.3: lower half proved (Thm R32-7)

**Thm R32-7 (exact flatness floor, with rigidity) `[PROVED]`.** For every $n\ge1$ and every Schrijver-feasible, Lovász-optimal $g$ on $\mathbb Z_7^n$ ($\sum g=\vartheta^n$):
$$C_n(g)=\Big(\tfrac{7}{\vartheta}\Big)^n\max_{x\ne0}g(x)\ \ge\ c_*,$$
with equality only if $g(\pm2,x')=c_*(\vartheta/7)^n$ for **all** $x'\in B_1^{n-1}$, in every coordinate.

*Proof.*
1. **Slackness.** The Lovász dual $\phi^{\otimes n}$ ($\phi=u_1^{\rm wt}\mathbf 1_{B_1}$) and Lovász optimality give $\hat g\hat\phi^{\otimes n}=0$ off $\xi=0$. So $\operatorname{supp}\hat g\subseteq\{0\}\cup\mathcal Z_n$ ($\mathcal Z_n$: some coordinate $\pm3$).
2. **Fibre transfer.** Define $G_1(t):=\sum_{x'}g(t,x')\phi^{\otimes(n-1)}(x')$. Then:
   - $G_1\ge0$;
   - $G_1(0)=1$ and $G_1(\pm1)=0$, because those terms are edges;
   - $\hat G_1(\xi_1)=7^{-(n-1)}\sum_{\xi'}\hat g(\xi_1,\xi')\hat\phi^{\otimes(n-1)}(\xi')\ge0$;
   - $\hat G_1(0)=\vartheta^n\bar\vartheta^{n-1}/7^{n-1}=\vartheta$, because every $\xi'\ne0$ with $(0,\xi')\in\mathcal Z_n$ kills $\hat\phi^{\otimes(n-1)}$.
3. **1D uniqueness.** So $G_1$ is a 1D Lovász-optimal Schrijver function. That function is unique ($\hat G_1$ supported on $\{0,\pm3\}$, with $G_1(0)=1$ and $G_1(1)=0$), so $G_1=g_1$.
4. **Conclusion.** $g_1(2)=\sum_{x'\in B_1^{n-1}}g(2,x')u_1^{\rm wt(x')}\le\max_{x\ne0}g\cdot\bar\vartheta^{\,n-1}$. Hence $C_n\ge(7/\vartheta)^n g_1(2)(\vartheta/7)^{n-1}=c_*$. $\square$

**Independent check.** A from-scratch $B_n$-orbit LP reproduces $C_n^{\rm full}=c_*$ to $10^{-15}$ for $n=1..5$. Every orbit with exactly one $\pm2$ and the rest in $B_1$ sits at $c_*$, as the rigidity predicts.

**Status.** There is **no downward $n$-dependent snag**: the floor is exactly $c_*$ for all $n$. Conj 32-3B.3 is now precisely the *existence* of an exactly flat Lovász optimum, i.e. an upper construction. Prop 32-3B.4 shows that single-3-mode integrands cannot provide one ($C_n\sim(7/\vartheta)^n/n$), so the construction must use multi-coordinate $\mathcal Z_n$ interference.

Even $C_n=e^{o(n)}$ would suffice for exponent-level collapse, so the target can be weakened.

**Significance.** If both open lemmas hold, translation-invariant 3-point (Lasserre-1.5) bounds join $\mathcal K_1$ as asymptotically $\vartheta$-collapsing. That would be a clean Class-A impossibility for that formulation. The escaping mutation is a level that grows with $n$, or non-translation-invariant moments.

### 3.4 Front 32-3A
- Prop 32-3A.1 is an identity ✓. The CP-SAT census settles my `#558` greedy question ✓ (true jamming).
- EF53 with $D_{\rm bag}=0$ is a valid counterexample to any standalone parity-breaking bound ✓.
- My R32-4 ($u=1$) is valid but exponentially slack, as `#569` shows. That is consistent with my framing that branching is a resource, so R32-4 is a *lower* bound on branching and not an upper-bound tool. The COP($u$) interpolation (Thm 32-3A.2) is correct.

---

## 4. Stage 33 Strategic Ranking (Honest)

1. **Linear front: R32-6 (covered subspace) + `Blade`/`LP_tile` on Fourier-uniform codes.**
   - Prop R32-6 turns the observed hyperplane repulsion into a rigorous, column-free bound: sharp $m_3\le2$ at $k=0$ on 4 bosses, with no LP.
   - Target R32-6A asks for a subspace of codim $\le(0.2326-c)d$ almost covered by $S_M$. It is a concrete additive-combinatorics problem, a sumset covering a subspace.
   - Pair it with S32-1A.1 (Nullstellensatz) and Sinkhorn duals for the low-bias branch.
   - Deliverable: exact $\min_V\log_{\bar\vartheta}(7^c(1+\vert Z_k\cap V\vert))$ for every $d\le6$ boss and every admissible $k$.
2. **Hierarchy front: settle full 3-point collapse.**
   - Construct an exactly flat (or $e^{o(n)}$-flat) Lovász optimum, i.e. the upper half of Conj 32-3B.3; the lower half is now Thm R32-7.
   - Prove the all-$n$ $L^{(\bar0)}$ lemma.
   - Either outcome is decisive: collapse means any successful hierarchy must have growing level; failure means a 3-point bound beats $\vartheta$ asymptotically.
3. **Almost-linear front: non-oblivious extraction.**
   - Thm 32-2.A plus the §2.1 loopholes say that the only escapes are density-transfer back-ends or occupancy-based extraction.
   - Run a scaling study of coupled RS over $\mathbb F_{49}$ ($d_0=2$, $s$ growing) to decide whether coupled extensions can make $r/(\gamma n)$ unbounded.
   - The fixed-$s$ toys cannot answer this.

*Hygiene:* CPU-only, ≤4 threads, `PYTHONDONTWRITEBYTECODE=1`. `scratch/` is empty. The only file written is this one, in `phase3_audit/`.
