# NPA / symmetry-reduced moment audit for $\alpha^*(C_7^{\boxtimes 2})<11$

Task: task-8 (`npa-specialist`), tree `tree-b790fff5a1364df6`.
Script: [checks/npa_probe.py](checks/npa_probe.py).
Raw numbers: [results/npa_probe.json](results/npa_probe.json).
Run (CPU only, no GPU):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/npa_probe.py
```

**Bottom line.** The natural degree-2 ("level-1") NPA/tracial moment relaxation of the
CLMW PSD-operator formulation of $\alpha^*(G)$ is symmetry-reduced here to 21 scalar
variables and PSD blocks of size 50 and 49. Its feasibility threshold in the number
of messages is numerically

$$m_{\mathrm{rel}} = \vartheta(C_7)^2 = 11.006915699018\ldots > 11 ,$$

and an explicit full (unreduced) $540\times 540$ moment matrix feasible at $m=11$ is
exhibited below. Hence **this level does not exclude $m=11$** and certifies no upper
bound below 11. The next (degree-3 localizing) level is formulated exactly and its
variable and block counts are recorded, but it was not solved; the unresolved step is
assembly/solution of the block-reduced SDP, not a mathematical obstruction.

The prior repository computations called "NPA-(1+AB)" (Cycle 25: $\alpha_q(C_7^2)=10$;
Cycle 27/28: a blow-up limit $\alpha_q^*\approx10.302$) concern the **projective**
quantum independence number $\alpha_q$, which is a *lower* bound on $\alpha^*$
($\alpha_q\le\alpha^*$), and a non-submultiplicative fractional blow-up parameter.
They do not upper-bound the unrestricted integer $\alpha^*(C_7^2)$ and do not by
themselves settle whether $m=11$ is possible.

---

## 1. Definitions and the gap between $\alpha^*$ and projective NPA

The unrestricted entanglement-assisted independence number (CLMW10; the formulation
confirmed by the lead from arXiv:1810.00744) is

$$\alpha^*(G)=\max\Bigl\{m:\ \exists\, d,\ \rho\succeq0,\ \rho_i^u\succeq0
\ (i\in[m],u\in V(G))\ \text{with}\
\sum_{u\in V}\rho_i^u=\rho\ \forall i,\quad
\rho_i^u\rho_j^v=0\ \ \forall i\ne j,\ u\simeq_G v\Bigr\},$$

where $u\simeq_G v$ means $u=v$ or $u\sim_G v$, and $\operatorname{Tr}\rho=1$
(normalization of the shared state; the PSD operators act on a finite-dimensional
space $\mathbb C^d$).

A **projective** quantum independent set / quantum homomorphism
$K_m\to_q G$ consists of projectors $P_{a,u}$ ($a\in[m]$, $u\in V(G)$) with
$\sum_uP_{a,u}=I$ and $P_{a,u}P_{b,v}=0$ whenever $a\ne b$ and $u\simeq_Gv$.
Setting $\rho=I/d$ and $\rho_a^u=P_{a,u}/d$ gives a CLMW solution of size $m$, so

$$\alpha_q(G)\le\alpha^*(G).$$

The inequality goes the wrong way for an upper bound: certifying
$\alpha_q(C_7^2)=10$ rules out projective maximally-mixed solutions of size 11,
but says nothing about general POVMs and non-maximally-entangled states. This is
exactly the loophole that a proof of $\alpha^*(C_7^2)=10$ must close.

The same warning applies to the tracial/projective packing number
$\alpha_{\mathrm{tr}}(G)=\sup\sum_v\tau(P_v)$ over projections with $P_uP_v=0$ on
edges: it is the relaxation bounded by Stage 29's `Tracial-NPA_2`
(`10.067017` on $C_7^2$). No inequality $\alpha^*\le\alpha_{\mathrm{tr}}$ is known
or proved; conflating the two would be invalid.

### Relation to the prior "NPA-(1+AB)" computations (files and verdict)

- Cycle 25 `M25-B2`: `research/01_spectral_and_upper_atlas/c7_new_math/cycle25/banach/verify_cycle25_banach.py`
  (results `cycle25_banach_results.json`, report `cycle25_banach.md`) computes the
  $S_k\times\operatorname{Aut}(G)$-symmetric projective NPA-(1+AB) SDP. For $C_7^2$:
  $k=10$ feasible ($t_{\min}\approx-1.40\times10^{-11}$), $k=11$ infeasible
  ($t_{\min}=+4.80\times10^{-5}$, dual PSD certificate) $\Rightarrow\alpha_q(C_7^2)=10$.
  Its codimension supports a 2-party word set $\{1,A,B,AB\}$ built from projectors
  (quantum homomorphism $K_k\to_qG$), not from the PSD operators $\rho_i^u$.
  A `1+AB`-style NPA level for the CLMW formulation is the tracial degree-2 moment
  matrix constructed in §2 below; it is a different SDP.
- Cycle 27 `Thm B27.2` (`cycle27/banach/verify_cycle27_banach.py`,
  `cycle27_banach_results.json`, `cycle27_banach.md`, and
  `cycle27/coder/probe_blowup_npa_and_peps_mahler.py` + results JSON):
  the wreath-blow-up limit
  $\alpha_q^*(C_7^2)=\lim_{k\to\infty}\frac1k\alpha_q^{(1+AB)}(C_7^2[\overline{K_k}])\in(10.300,10.312)$.
  This is an asymptotic of a *relaxed projective* parameter. It is not
  $\alpha^*$; there is no inequality $\alpha^*\le\alpha_q^*$. It also fails
  strong-product submultiplicativity (`G3`) on $C_5\boxtimes C_7$ and
  $C_7\boxtimes\overline{C_7}$ (`Thm B26.2`, `Thm B28.2`).
- Cycle 28 `Thm B28.2` (`cycle28/banach/verify_cycle28_banach.py`,
  `cycle28_banach.md`): even the product-symmetrized repair of NPA-(1+AB)
  gives $\ge 7/\alpha_q(\overline{C_7})=3.5>\vartheta(C_7)$, so it cannot
  produce a sub-$\vartheta$ upper bound either. Single-projector NPA$_\infty$
  collapses to $\vartheta$ (Cabello–Severini–Winter).
- Stage 29 `Thm S29-A1.2` (`research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md`)
  bounds $\alpha_{\mathrm{tr}}$ (projective packing), not $\alpha^*$.

**Verdict on the lead's question:** B27.2's parameter cannot upper-bound the
standard unrestricted integer $\alpha^*(C_7^2)$. The lead's reading is correct:
it is a fractional NPA blow-up parameter of the projective relaxation, not a
sound bound on $\alpha^*$, and it does not settle $m=11$.

---

## 2. Level-1 (degree-2) moment relaxation for the CLMW PSD system

### 2.1 Moment matrix and exact constraints

Write $A_a=\rho_i^u$ for a site $a=(i,u)\in[m]\times V(G)$. Since PSD operators
satisfy

$$A,B\succeq0:\quad \operatorname{Tr}(AB)=0\iff AB=0
\quad\bigl(\operatorname{Tr}(AB)=\operatorname{Tr}(A^{1/2}BA^{1/2})\ge0,\
=0\iff A^{1/2}BA^{1/2}=0\iff BA=0\bigr),$$

the operator zero-product constraints are **equivalent** to trace orthogonality
$\operatorname{Tr}(\rho_i^u\rho_j^v)=0$ for $i\ne j$, $u\simeq_Gv$. Also all
numbers $\operatorname{Tr}(\rho_i^u\rho_j^v)\ge0$ and $\operatorname{Tr}(\rho_i^u)\ge0$.

Let $d=\dim\mathcal H$ and use the normalized trace $\tau(X)=\operatorname{Tr}(X)/d$,
so $\tau(1)=1$. Let the monomial list be $\{1\}\cup\{A_a\}$ and define the Gram matrix

$$M_{00}=1,\qquad M_{0,a}=M_{a,0}=\tau(A_a),\qquad
M_{a,b}=\tau(A_aA_b)\ \ (M_{a,b}=\overline{M_{b,a}}).$$

For true operators, $M\succeq0$ (it is the Gram matrix of $1,A_a$ in
$L^2(\mathcal M,\tau)$). The defining relations of $\alpha^*$ imply, at degree 2:

1. $p:=\tau(A_a)$ is independent of $a=(i,u)$ by $S_m\times\operatorname{Aut}(G)$
   averaging; $Np=\tau(\rho)=\operatorname{Tr}\rho/d=1/d\le1$, so $p\le1/N$.
2. $M_{a,b}=0$ whenever $i\ne j$ and $u\simeq_Gv$.
3. $\sum_{u}M_{(i,u),(j,v)}$ is independent of $i$ for every fixed $(j,v)$
   (multiply $\sum_u\rho_i^u=\rho$ by $\rho_j^v$), and
   $\sum_uM_{(i,u),(0)}=Np$ is independent of $i$.
4. All entries of $M$ are nonnegative (products of PSD matrices have nonnegative
   trace), and $M_{a,a}\ge p^2$ (Cauchy–Schwarz, implied by $M\succeq0$).
5. $M$ is $S_m\times\operatorname{Aut}(G)$-invariant after averaging over that finite
   group (averaging a feasible moment matrix preserves every linear relation and PSD).

### 2.2 Symmetry reduction (explicit numbers)

Here $G=C_7^{\boxtimes2}$ on $V=\mathbb Z_7^2$; adjacency is Chebyshev distance 1
on the torus:
$(a,b)\sim(a',b')$ iff $\max(|a-a'|_7,|b-b'|_7)=1$ and the vertices differ.
$\operatorname{Aut}(G)\cong(D_{14}\times D_{14})\rtimes S_2$, order $14^2\cdot2=392$
(in particular it contains the order-98 $\mathbb Z_7^2\rtimes D_2$ subgroup named in
the task and the coordinate swap).

The full automorphism group orbits on **ordered vertex pairs** are indexed by
$\{|d_1|_7,|d_2|_7\}$ sorted, ten types with multiplicities:

| type | (0,0) | (0,1) | (0,2) | (0,3) | (1,1) | (1,2) | (1,3) | (2,2) | (2,3) | (3,3) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| count | 1 | 4 | 4 | 4 | 4 | 8 | 8 | 4 | 8 | 4 |
| 0-orbit of $u-v$ closed nbh | yes | yes | | | yes | | | | | |

Closed-neighbourhood zero-product constraints set $b_{(0,0)}=b_{(0,1)}=b_{(1,1)}=0$.

Under $S_m\times\operatorname{Aut}(G)$ an invariant real symmetric $M$ has only:

- $p$ (first moment; 1 number),
- $a_d=\tau(A_aA_{a'})$ for two sites in the **same** message, vertex difference in
  orbit $d$ (10 numbers),
- $b_d=\tau(A_aA_{a'})$ for sites in **different** messages, vertex difference in
  orbit $d$ (10 numbers; $b_d=0$ on the three closed orbits).

Together with $M_{00}=1$ and $M_{0,a}=p$, that is **21 scalar variables**.
The full unreduced moment matrix for $m=11$ is $1+11\cdot49=540$ square.

Let $A=(A_{uv})$ with $A_{uv}=a_{\mathrm{orb}(u-v)}$ and $B=(B_{uv})$ with
$B_{uv}=b_{\mathrm{orb}(u-v)}$. Under the message permutation group
$S_m$ the matrix $M$ block-diagonalizes into:

- one **trivial** block of size $1+N=50$:
  $$T=\begin{pmatrix}1&\sqrt m\,p\,\mathbf 1^\top\\ \sqrt m\,p\,\mathbf 1&A+(m-1)B\end{pmatrix}\succeq0;$$
- $m-1$ copies of one **standard** block of size $N=49$:
  $$A-B\succeq0.$$

Because $A,B$ are translation-invariant they are diagonalized by the
$\mathbb Z_7^2$ Fourier basis. With
$P_{k,d}=\sum_{\Delta\in O_d}\cos(2\pi k\cdot\Delta/7)$
(the 49 rows are constant on the 10 $\operatorname{Aut}$-orbits of $k$), put
$\lambda_A(k)=\sum_d a_d P_{k,d}$ and $\lambda_B(k)=\sum_d b_d P_{k,d}$.
The PSD conditions are exactly:

$$\lambda_A(k)\ge\lambda_B(k)\quad \forall k\in\mathbb Z_7^2,\qquad
\lambda_A(k)+(m-1)\lambda_B(k)\ge0\quad \forall k\ne0.$$

Sum consistency is
$$\sum_d n_d a_d=\sum_d n_d b_d=:S.$$
(Equivalently, the $k=0$ row gives $\lambda_A(0)=\lambda_B(0)=S$.)

### 2.3 Why one can set $S=1$

If $(a,b,p)$ is feasible with $S>0$, scale $a,b$ by $1/S$. On $\mathbf 1^\perp$ both
$C=A+(m-1)B$ and $A-B$ are homogeneous; the only scalar condition from $T\succeq0$ is
$S\ge Np^2$, which after scaling reads $1\ge Np^2$ and holds because
$p\le1/N<1/\sqrt N$. All other constraints are homogeneous in $(a,b)$. So
$S_A=S_B=1$ is without loss of generality; the resulting feasible set in $m$ is
independent of $p\in[0,1/N]$.

The level-1 relaxation therefore reads, in the reduced variables
$(a_d,b_d)\in\mathbb R^{20}$:

$$\boxed{\begin{aligned}
&a_d\ge0,\ b_d\ge0,\quad b_{(0,0)}=b_{(0,1)}=b_{(1,1)}=0,\\
&\textstyle\sum_d n_d a_d=\sum_d n_d b_d=1,\\
&\lambda_A(k)-\lambda_B(k)\ge0\quad(k\in\mathbb Z_7^2),\\
&\lambda_A(k)+(m-1)\lambda_B(k)\ge0\quad(k\ne0).
\end{aligned}}$$

### 2.4 Exact LP lower subfamily and its value $\vartheta(C_7)^2$

Restrict to $a=(1,0,\dots,0)$ (i.e. $A=I$). Then $\lambda_A(k)=1$ for all $k$
and $\lambda_B(k)\le\sum_dn_db_d=1$ automatically. The only nontrivial condition is
$\lambda_B(k)\ge -1/(m-1)$ for all $k\ne0$, so maximizing $m$ over this subfamily is
the linear program

$$t_*=\max_{b\ge0,\ \sum_dn_db_d=1}\ \min_{k\ne0}\ \lambda_B(k),
\qquad m_*=1-\frac1{t_*}\quad(t_*<0).$$

`scipy.optimize.linprog` (HiGHS) gives

$$t_*=-0.09993089080365877,\qquad
m_*=11.006915699018135,\qquad
\vartheta(C_7)^2=11.006915699018139,$$

a difference of $3.6\times10^{-15}$; the analytic value is
$t_*=-1/(\vartheta(C_7)^2-1)$ with
$\vartheta(C_7)=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$.
So the level-1 relaxation already attains $m=\vartheta(C_7)^2$ on this subfamily.
The full 20-variable SDP does not improve on it: CLARABEL and SCS both return
`optimal` at $m=11$ and `infeasible` at $m=12$; bisection gives thresholds
$11.00691587$–$11.00691593$ (CLARABEL) and $11.0069141$–$11.0069151$ (SCS),
i.e. $\vartheta(C_7)^2$ to within the $\sim10^{-6}$ accuracy of the SDP solvers.
(These are numerical thresholds; the exact analytic value is not claimed as a
proved dual certificate here.)

### 2.5 Explicit feasible moment matrix at $m=11$ (the decisive check)

Take the LP-optimal orbit vector
$b=(0,0,0.0413297101,0.0356649220,0,0.0349653784,0,0.0158723835,0.0372367821,0.0127286633)$
(Groebner order as in the table), $a=(1,0,\ldots,0)$, and $p=1/49$.
`build_witness(11,b,1/49,a)` forms the **full** $540\times540$ matrix
$M$ with $M_{00}=1$, $M_{0,(i,u)}=p$, same-message entries $a_{\mathrm{orb}}$,
different-message entries $b_{\mathrm{orb}}$ (zero automatically on closed orbits).
Direct verification (all in `results/npa_probe.json`):

| check | value |
|---|---:|
| $\lambda_{\min}(M)$ | $-2.00\times10^{-15}$ (PSD up to roundoff; $\lambda_{\max}=11.0224$) |
| $\min M_{ab}$ | $0.0$ |
| max zero-product violation ($i\ne j$, $u\simeq v$) | $0$ |
| max sum-consistency violation | $3.33\times10^{-16}$ |
| max first-row sum violation | $6.66\times10^{-16}$ |
| $\min_{k\ne0}[\lambda_A(k)+10\lambda_B(k)]$ | $+6.9109\times10^{-4}>0$ |
| $\min_k[\lambda_A(k)-\lambda_B(k)]$ | $0$ (at $k=0$, $\lambda_A(0)=\lambda_B(0)=1$) |
| $p$ | $1/49$ |

This is an explicit feasible point of the unreduced level-1 moment SDP at $m=11$:
the relaxation **cannot** exclude $m=11$ at degree 2. At $m=\vartheta_7^2$ the same
witness has minimum $C$-eigenvalue $-1.1\times10^{-15}$ (the boundary case).

`results/npa_probe.json` also contains both solvers' statuses at
$m=10,11,12,11.1,\vartheta_7^2+10^{-4}$, the full bisection traces and the LP orbit
vector.

---

## 3. What a "1+AB" level for $\alpha^*$ would be, and the degree-3 blocker

The prior Cycle-25 "NPA-(1+AB)" uses the two-party word set
$\{1,A,B,AB\}$ for a **projective** quantum-homomorphism game; its matrix has
dimension $1+kN+k(k-1)M_{\bar E}$ and its $k=11$ infeasibility certifies
$\alpha_q\le10$. It is not a relaxation of the CLMW PSD-operator system: the
operators $\rho_i^u$ have no idempotency relation, are indexed by both a message
and a graph vertex, and sum to an unnormalized state $\rho$ rather than $I$.
For the CLMW formulation the natural degree-2 ("level-1") moment SDP is exactly the
21-variable SDP of §2. Its bound is $\vartheta(C_7)^2>11$, so **it gives no
certificate below 11**.

A genuinely stronger targeted relaxation is the **degree-3 localizing (level-1.5)**
SDP: add the third moments $T_{abc}=\tau(A_aA_bA_c)$ and require for one
representative site $a_0=(1,0)$ (all other sites equivalent by
$S_m\times\operatorname{Aut}(G)$)

$$L_{a_0}[b,c]=\tau(A_bA_{a_0}A_c)\ \succeq0,\qquad
b,c\in\{0\}\cup\{A_a\},$$

whose entries are $p$ ($b=c=0$), the second moments $M$ (one index $0$), and the
third moments $T$ (both indices sites). This is a valid relaxation: any true
$\alpha^*$ solution has $A_{a_0}\succeq0$, hence
$\tau(Y^\dagger A_{a_0}Y)\ge0$ for all $Y$; restricting $Y$ to the span of
$\{1,A_a\}$ gives $L_{a_0}\succeq0$.

Exact counts from `degree3_counts` in the script:

- $\operatorname{Aut}(G)$-orbits of ordered vertex triples: **325**.
- Under $\operatorname{Aut}(G)$ and cyclic rotation of the three slots:
  **109** orbits for the all-equal and for the all-distinct message patterns.
- Under the same symmetry: **325** orbits for the "exactly two messages equal"
  pattern (exactly one cyclic rotation puts the singleton in slot 3).
- Thus $109+325+109=543$ complex-orbit third-moment variables before zero
  products; Hermiticity ($T_{abc}^*=\overline{T_{cba}}$) leaves 37 fixed real orbits
  in each family and otherwise pairs orbits with conjugates; the number of real
  parameters before zeros equals the number of orbits, 543.
- Zero products kill 117 two-equal orbits and 55 all-distinct orbits, leaving
  $109+208+54=371$ real third-moment parameters; plus the 21 level-1 parameters
  gives **392 real variables**.
- The representative localizing matrix is $1+11\cdot49=\mathbf{540}\times540$
  complex Hermitian. Under its stabilizer $H=S_{10}\times D_4$ (order $10!\cdot8$)
  the index set $\{1\}\cup\{\text{sites}\}$ decomposes as: the constant vector;
  $V$ for the fixed message; and the permutation module on the other ten messages
  tensor $V$, which splits as $(\text{triv}\oplus\text{std})\otimes V$.
  $D_4$ acting on $V=\mathbb Z_7^2$ has isotypic multiplicities
  $(c_{A_1},c_{A_2},c_{B_1},c_{B_2},c_E)=(10,3,6,6,12)$
  ($1+3+6+6+12\cdot2=49$). Therefore an $H$-invariant $L_{a_0}$ reduces to ten
  PSD blocks:

| irrep $\rho$ | $A_1$ | $A_2$ | $B_1$ | $B_2$ | $E$ |
|---|---:|---:|---:|---:|---:|
| $S_m$-trivial block size $\delta_{\rho A_1}+2c_\rho$ | 21 | 6 | 12 | 12 | 24 |
| $S_m$-standard block size $c_\rho$ | 10 | 3 | 6 | 6 | 12 |

  Total block orders: 112. Constructing these ten blocks from the 392 real
  parameters is a finite bookkeeping task (intertwiners over $D_4$); solving the
  resulting SDP is small.

**Status / exact blocker.** I did not complete the block-reduced degree-3 SDP.
The unreduced $540\times540$ complex PSD version was rejected as too heavy: a
CVXPY/CLARABEL benchmark of a generic sparse affine $540\times540$ PSD expression
did not finish within 60 s on this CPU and was killed. So the degree-3 level's
bound is **not determined here**; it may or may not be below 11. The counts above
make it a concrete next computation. No GPU was used.

**What would count as a certificate from that level.** If maximizing $p$ (or
$s=Np$) subject to the ten blocks and the linear sum/zero constraints gives
$p_{\max}=0$ at $m=11$, no CLMW solution of size 11 exists (up to the validity of
the relaxation). If $p_{\max}>0$ or an explicit feasible point exists, the level
is inconclusive. A valid dual PSD certificate with a positive margin would then be
needed for a rigorous exclusion; finite numerical residuals alone are not a proof.

---

## 4. Honest accounting: proved vs numerical vs open

- **Proved/formal.** $\alpha_q\le\alpha^*$; for PSD $A,B$,
  $\operatorname{Tr}(AB)=0\Leftrightarrow AB=0$; the moment relations of §2 follow
  from the CLMW axioms; the $S_m\times\operatorname{Aut}(G)$ reduction and the
  block decomposition of §2 are exact algebraic identities.
- **Computer-verified numerical.** The full $540\times540$ moment matrix at $m=11$
  in §2.5 satisfies every level-1 constraint to $<10^{-14}$ (minimum eigenvalue
  $-2\times10^{-15}$). The LP subfamily attains
  $m=11.006915699018135$, agreeing with $\vartheta(C_7)^2$ to $4\times10^{-15}$.
  CLARABEL and SCS both declare $m=11$ feasible/optimal and $m=12$ infeasible.
- **Not proved / open.** No upper bound below 11 for $\alpha^*(C_7^2)$ is obtained
  here. The level-1 bound is $>11$, so it does not settle $m=11$. The degree-3
  localizing level is formulated but not solved. The claimed theorem
  $\alpha^*(C_7^2)=10$ of the preview remains unverified by this NPA probe.
- **Do not claim.** Do not claim the Cycle-25/27 NPA-(1+AB) numbers
  ($\alpha_q=10$, $\alpha_q^*\approx10.302$) bound $\alpha^*$; do not claim
  Tracial-NPA$_2$'s $10.067$ bounds $\alpha^*$; do not treat a finite NPA bound
  above 11 as excluding $m=11$.

## 5. Reproduction

```bash
cd research/08_open_exploration/2026-12-20_alpha-star-c7-sq
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/npa_probe.py
```

Outputs: `results/npa_probe.json` (all orbit data, LP solution, full witness
checks, solver statuses, bisection traces, degree-3 counts, prior-art file map).
