# Degree-3 NPA / localizing SDP for $\alpha^*(C_7^{\boxtimes 2})$

Task: `task-12`, tree `tree-2741210b4d3f76c9`.
New campaign: `research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/`.
Baseline: commit `a85f4e8b` and the counts in the old campaign's
[`notes/npa_audit.md`](../2026-12-20_alpha-star-c7-sq/notes/npa_audit.md).

Files:

- [checks/npa2_sdp.py](../checks/npa2_sdp.py) — standalone CPU script (writes only `results/npa2_sdp.json`)
- [results/npa2_sdp.json](../results/npa2_sdp.json) — complete numerical record

```bash
cd research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/npa2_sdp.py     # ~36 s on this CPU, no GPU
```

## Bottom line

- The exact $S_m\times\operatorname{Aut}(C_7^2)$-reduced degree-3 (localizing)
  moment SDP has **392 real parameter slots** (389 free after the three
  closed-orbit `b` zeros) and **ten PSD blocks of orders
  $21,10,6,3,12,6,12,6,24,12$** (sum of orders 112), plus the two reduced
  degree-2 blocks of orders $50$ and $49$. The reduction was verified against an
  explicit full $148\times148$ ($m=3$) and $540\times540$ ($m=11$) reconstruction:
  eigenvalues agree to $1.2\times10^{-13}$ / $4.0\times10^{-13}$, orthogonal
  basis error $\le2.2\times10^{-15}$.
- At $m=10$ the SDP is feasible with $p=\tau(A_a)=1/49$, $S=p$ (saturated), all
  blocks PSD; this is the expected classical calibration.
- At $m=11$ the **unscaled CLARABEL max-$p$ solve fails with a solver numerical
  error after ~9.6 s** — this is *not* an infeasibility certificate. With SCS
  and $p$ fixed to a small positive value, the corrected SDP returns
  `status = optimal`:
  - $p=0.001$: $\min$ block eigenvalue $-1.527\times10^{-8}$ (E_triv), so it
    does not pass the $10^{-8}$ block tolerance; equality residual
    $1.653\times10^{-12}$;
  - $p=0.0005$: $\min$ block eigenvalue $-1.92\times10^{-9}$, equality residual
    $3.8\times10^{-13}$, all blocks PSD within $10^{-8}$ (this is the only
    fixed-$p$ point that passes that tolerance); the full unreduced
    $540\times540$ moment matrices at this point have
    $\lambda_{\min}(L_{a_0})=-1.92\times10^{-9}$ and
    $\lambda_{\min}(M_2)=-1.66\times10^{-12}$.
  A scaled CLARABEL run at fixed $p=0.001$ returns `optimal_inaccurate` with
  $\min$ block eigenvalue $-1.09\times10^{-6}$.
- Therefore there is **no certified exclusion of $m=11$**: SCS finds a
  positive-$p$ near-feasible pseudo-moment witness (small negative eigenvalues
  at solver tolerance, not exact feasibility), and the relaxation provides no
  upper bound below 11. No dual certificate of exclusion exists from these
  runs. A numerical
  pseudo-moment witness (not an actual quantum code) is saved in
  `results/npa2_sdp.json` under `m11.fixed_p_SCS["0.0005"].x_vector`.
- The clique-localizing constraints are **redundant at this level**: localizing
  by $B=A_i(Q)=\sum_{u\in Q}A_i^u$ (a clique $Q$) is the sum of the already
  imposed site localizing matrices $L_{A_i^u}$; localizing by $\rho-B$ is the sum
  over sites outside $Q$; and $A_i(Q)A_j(Q)=0$ is the sum of already imposed
  pair zero products. No new independent PSD constraint is added. A genuinely
  new clique constraint would need degree-4 moments.
- No certified continuous threshold $m^*$ (bisection) was established; see §6.

## 1. Setup and normalization (no invalid partial scaling)

The definition used is the CLMW/unrestricted ensemble form confirmed by the
lead: there exist $d$, PSD $\rho$ and PSD $A_a=\rho_i^u$ ($i\in[m]$, $u\in
V(C_7^{\boxtimes2})$) with

$$\sum_{u\in V}A_{i,u}=\rho\quad\forall i,\qquad
A_{i,u}A_{j,v}=0\quad(i\ne j,\ u\simeq_G v),\qquad \operatorname{Tr}\rho=1.$$

Sites $a=(i,u)$, $N=|V|=49$. Moments with the **normalized trace**
$\tau=\operatorname{Tr}/d$, $\tau(1)=1$:

$$p=\tau(A_a),\qquad M_{ab}=\tau(A_aA_b),\qquad
T_{abc}=\tau(A_aA_bA_c),$$

with $M_{00}=1$, $M_{0,a}=p$. The degree-3 localizing matrix for one site
$a_0=(0,0)$ is $L_{a_0}[b,c]=\tau(A_bA_{a_0}A_c)$ on indices
$\{0\}\cup\{a\}$ ($540\times540$ at $m=11$).

**Normalization.** Because the localizing matrix mixes $p$ (degree 1), $M$
(degree 2) and $T$ (degree 3), we do **not** use the old level-1 scaling
$S=1$ or $p=1/49$. Under $A\to cA$, $p\to cp$, $M\to c^2M$, $T\to c^3T$, while
$M_{00}=1$; a partial rescaling of only $(a,b)$ is not a symmetry of the
degree-3 system. Instead $p$ and $S$ stay free, $M_{00}=1$, and only true
operator consequences are added:

- $p\ge0$; $a_d,b_d\ge0$; $Np=\tau(\rho)=1/d\le1$.
- $b_d=0$ on the three closed-neighbourhood pair orbits
  $(0,0),(0,1),(1,1)$ (equal or adjacent vertices).
- **Level-2 sum consistency:** with $S_a=\sum_d n_d a_d$ and
  $S_b=\sum_d n_d b_d$, one has $S_a=\tau(A_{i,u}\rho)=S_b$ for every
  $i\ne j$; hence $S_a=S_b$.
- **Normalization inequality $S\le p$:** for $\rho$ PSD with
  $\operatorname{Tr}\rho=1$ one has $\rho\preceq I$, hence
  $\rho^2\preceq\rho$. Also $\tau(\rho^2)=N S_a$ (each of the $N$ row sums
  equals $S_a$) and $\tau(\rho)=Np$. Therefore $N S_a\le Np$, i.e.
  $$S:=S_a=S_b\le p.$$
  This is stronger than the $S\le Np$ used in the old level-1 note.
- From $0\preceq A_a\preceq\rho$: $a_{(0,0)}=\tau(A_a^2)\le S$ and
  $M_{ab}\le S$ for every pair entry (i.e. $a_d\le S$, $b_d\le S$), since
  $\tau(A_aA_b)\le\tau(\rho A_b)=S$.

Everything above was included in the final SDP (the missing $S_a=S_b$ equality
and the stronger $S\le p$ bound were caught by the independent verifier and
the lead's smoke test and are fixed; see §4).

## 2. Exact symmetry reduction

$\operatorname{Aut}(G)=(D_{14}\times D_{14})\rtimes S_2$ has order $392$ and
acts transitively on vertices; $\operatorname{Aut}(G)_0\cong D_4$ (sign flips
and coordinate swap, order 8), with $D_4$ isotypic multiplicities on
$V=\mathbb Z_7^2$:

$$(c_{A_1},c_{A_2},c_{B_1},c_{B_2},c_E)=(10,3,6,6,12),\qquad
10+3+6+6+2\cdot12=49.$$

D4-adapted bases were obtained from the permutation representation: 1D
projectors $P_\rho=(1/8)\sum_g\chi_\rho(g)U_g$ give $49\times c_\rho$ bases;
for $E$ the basis is $\operatorname{im}P_E P_+$ (or equivalently the
$r$-eigenvalue $+i$ subspace). Intertwining residual
$\max_g\|U_g V_a-\sum_b\rho(g)_{ba}V_b\|\le6.7\times10^{-16}$.

### 2.1 Third-moment orbit variables

Triples of sites $(a,b,c)$ are ordered, with the trace cyclic rotation
$abc\sim bca\sim cab$ and $T_{abc}^*=\overline{T_{cba}}$. Under
$S_m\times\operatorname{Aut}(G)$:

- all three messages equal: **109** orbits (ordered vertex triples modulo
  $\operatorname{Aut}\times C_3$);
- exactly two messages equal: **325** orbits (the unique cyclic rotation putting
  the singleton in slot 3, then ordered vertex triples modulo $\operatorname{Aut}$);
- all three messages distinct: **109** orbits.

Before zero products this is $109+325+109=543$ complex orbit variables; Hermiticity
pairs non-fixed orbits and leaves 37 fixed real orbits in each family, so the
number of real parameters equals the number of orbits. Zero products kill 117
of the 325 two-equal orbits and 55 of the 109 all-distinct orbits, leaving
$109+208+54=371$ real third-moment parameters. With the 21 level-1 parameters
$(p,\ a_{0..9},\ b_{0..9})$, we obtain exactly

$$\boxed{371+21=392\ \text{real parameter slots}.}$$

The 3 closed $b$ parameters are pinned to zero by linear equalities, leaving
389 free coordinates before the remaining equality rows; the 27 independent
equalities (including those three) leave a 365-dimensional affine space.

### 2.2 The ten localizing blocks

For the representative $a_0=(0,0)$ the index set $\{0\}\cup\{a\}$ is, as a
$H=S_{m-1}\times D_4$-module ($m=11$),

$$\mathbb R^{540}\cong 1\oplus P_V\oplus(P_{10}\otimes P_V),\qquad
P_{10}=\mathrm{triv}_1\oplus\mathrm{std}_9.$$

Decomposing $P_V=\bigoplus_\rho\mathbb C^{c_\rho}\otimes\rho$ and taking one
component $a=0$ of each irrep gives the blocks (the $E$ component has two
identical copies, and the standard S10 block has nine identical copies):

| block | A1 | A2 | B1 | B2 | E |
|---|---:|---:|---:|---:|---:|
| S_m-trivial $\delta_{\rho A_1}+2c_\rho$ | 21 | 6 | 12 | 12 | 24 |
| S_m-standard $c_\rho$ | 10 | 3 | 6 | 6 | 12 |

In code these are `build_localizing_blocks`, named `A1_triv`, `A1_std`, …,
`E_std`. With $K=m-1$ and orthonormal D4 vertex vectors $v_{a,m}\in\mathbb R^{49}$,
the kernel sums are ($a_0$ is the middle slot, vertex 0):

$$\begin{aligned}
T_{\rm same}(i,j)&=\sum_{u,v}v_{0,i}(u)v_{0,j}(v)T((0,u),a_0,(0,v)),\\
T_{01}(i,j)&=\sum_{u,v}v_{0,i}(u)v_{0,j}(v)T((0,u),a_0,(1,v)),\\
T_{\rm diag}(i,j)&=\sum_{u,v}v_{0,i}(u)v_{0,j}(v)T((1,u),a_0,(1,v)),\\
T_{\rm off}(i,j)&=\sum_{u,v}v_{0,i}(u)v_{0,j}(v)T((1,u),a_0,(2,v)).
\end{aligned}$$

The S_m-trivial block (basis $e_0$ if $\rho=A_1$, then $w^{(1)}_i$, $w^{(2)}_i$)
has entries $p$, $\sqrt K$ times the $e_0$–site sums, $T_{\rm same}$,
$\sqrt K\,T_{01}$, and $T_{\rm diag}+(K-1)T_{\rm off}$. The S_m-standard block
has entries $T_{\rm diag}-T_{\rm off}$ (for a sum-zero unit message vector). All
blocks are Hermitian to $4\times10^{-15}$. The code also builds the two
degree-2 blocks: the 50×50 block
$\begin{pmatrix}1&\sqrt m\,p\mathbf1^T\\ \sqrt m\,p\mathbf1&A+(m-1)B\end{pmatrix}$
and the 49×49 block $A-B$.

### 2.3 Equality constraints

`build_sum_constraints` produces **50 rows** (real and imaginary parts) of rank
**24** on the 392 parameters:

- the level-2 identity $S_a-S_b=0$ (one real row);
- degree-3 sum identities $\sum_w T_{(i,w),a,b}$ independent of $i$, for
  representative same-message and distinct-message vertex pair orbits and all
  relative message cases (all 10 vertex-pair orbit representatives).

Thus the final SDP has: 392 real variables; 10 complex Hermitian PSD blocks
(orders as above) + 2 real symmetric PSD blocks (50, 49); 50 linear equality
rows (rank 24); and scalar inequalities $p\ge0$, $Np\le1$, $S_a=S_b$,
$S\le p$, $a_d,b_d\ge0$, $a_d,b_d\le S$, $a_0\le S$, $b_{\rm closed}=0$.

### 2.4 Explicit full-reconstruction validation

`validate_against_full` builds a full symmetry-adapted orthogonal basis $Q$ of
size $1+mN$, builds the full $L$ from all moments and compares the sorted
eigenvalues with the block union using the correct multiplicities:

| $m$ | full dim | $\|Q^TQ-I\|_\infty$ | $\|L-L^\dagger\|_\infty$ | spectrum max error |
|---:|---:|---:|---:|---:|
| 3 | 148 | $1.0\times10^{-15}$ | 0 | $1.2\times10^{-13}$ |
| 11 | 540 | $2.2\times10^{-15}$ | 0 | $4.0\times10^{-13}$ |

The random validation point is projected onto the nullspace of all equality
rows; closed-orbit $b$ coefficients are hard-zeroed in both full and reduced
constructions. This confirms the ten-block reduction and the block sizes
$21,10,6,3,12,6,12,6,24,12$ (not the old ordering without the S_m-standard copy).

## 3. Solver results

All with `CUDA_VISIBLE_DEVICES=""`, `python3 -B -W error`, threads=1.

### 3.1 $m=10$ calibration (expected feasible)

CLARABEL maximizing $p$: `optimal_inaccurate` in ~10.7 s,
$p=0.02040816326787$ ($\approx1/49$), $S=0.02040816334338$,
$S-p=7.6\times10^{-11}$, sum residual $6.3\times10^{-13}$, all blocks PSD
within $10^{-8}$. Full unreduced reconstruction: $\lambda_{\min}(M_2)=7.1\times
10^{-14}$, $\lambda_{\min}(L)=-4.3\times10^{-13}$. This is the expected
classical $d=1$ calibration with $S=p$.

### 3.2 $m=11$ — no certified exclusion

- **Unscaled CLARABEL max-$p$:** `SolverError` after 9.6 s (verbose run:
  `NumericalError` at iteration 15, after reaching $p\approx0.018$). This is a
  solver numerical failure, **not** an infeasibility certificate.
- **SCS fixed $p=0.001$** (`eps_abs=eps_rel=1e-8`, max 100000 it; 0.82 s):
  status `optimal`, $p=0.001$, $S=5.638\times10^{-5}<p$, sum residual
  $1.653\times10^{-12}$; minimum block eigenvalue $-1.527\times10^{-8}$
  (E_triv), so this point does **not** pass the $10^{-8}$ block tolerance.
- **SCS fixed $p=0.0005$** (same settings; 0.81 s): status `optimal`,
  $p=0.0005$, $S=1.4095\times10^{-5}<p$, $\max|E x|=3.8\times10^{-13}$,
  $\min a_d=1.23\times10^{-10}$, $\min b_d=-1.49\times10^{-13}$,
  every block eigenvalue $\ge-1.92\times10^{-9}$ (all 12 blocks PSD within
  $10^{-8}$; this is the only fixed-$p$ point passing that tolerance). Full
  $540\times540$ matrices at this $x$:
  $$\lambda_{\min}(M_2)=-1.66\times10^{-12},\qquad
    \lambda_{\min}(L_{0,0})=-1.92\times10^{-9},$$
  $\|M_2-M_2^\dagger\|=0$, $\|L-L^\dagger\|=0$, $\max|\operatorname{Im}L|=0$.
- **Scaled CLARABEL fixed $p=0.001$** (column-equilibrated variables; 9.0 s):
  `optimal_inaccurate`, residual $\min$ block eigenvalue $-1.09\times10^{-6}$
  and $S=3.69\times10^{-4}$; consistent with feasibility but less accurate than
  SCS.
- **Max-$p$ SCS exploratory runs** (not part of the reproducible default,
  earlier in this session): with the corrected constraints, `eps=1e-5`
  returned `optimal_inaccurate` at $p\approx0.00706$ with minimum eigenvalue
  $-5.9\times10^{-5}$, and `eps=1e-6` returned $p\approx0.00480$ with minimum
  eigenvalue $-2.27\times10^{-5}$. The fact that $p$ decreases as accuracy is
  tightened is consistent with the feasible set approaching a small positive
  $p$, but these runs are not a proof either way.

**Verdict:** there is **no certified exclusion of $m=11$**; SCS finds a
positive-$p$ near-feasible pseudo-moment witness. The $p=0.0005$ point has
minimum block eigenvalue $-1.92\times10^{-9}$ (numerical tolerance only, not
exact PSD), and the $p=0.001$ point has $E_{\rm triv}$ minimum eigenvalue
$-1.527\times10^{-8}$ with sum residual $1.653\times10^{-12}$ (outside the
$10^{-8}$ block tolerance). It is a numerical pseudo-moment vector, not an
actual POVM/operator tuple, and no dual certificate of infeasibility was found.
This is not a proof of $\alpha^*(C_7^2)=11$ either; it only says this
relaxation is too weak to certify $\le10$.

## 4. Corrections made after verifier/lead audit

1. Added the missing **level-2 sum-consistency equality**
   $S_a=S_b$ (`sum_u tau(A_(i,u)A_(i,v))` independent of $i$).
2. Replaced the weaker $S\le Np$ by the valid **$S\le p$**, and added
   $a_0\le S$, $a_d\le S$, $b_d\le S$ from $0\preceq A_a\preceq\rho$.
3. Hard-zeroed closed-orbit $b$ coefficients in both full and reduced blocks,
   and project validation vectors onto the nullspace of the equality rows.
4. `assemble_sdp` callers were checked: the wrapper returns three values
   `(prob, x, cons)`; `assemble_sdp2` returns five; the final driver uses the
   current signatures (the final run completed without exceptions).
5. Added the level-2 row to `build_sum_constraints`: 50 rows, rank 24.

## 5. Clique-localizing audit (no new independent constraint)

Let $Q=\{(0,0),(0,1),(1,0),(1,1)\}$ be the $2\times2$ 4-clique, and
$B=A_i(Q)=\sum_{u\in Q}A_i^u$.

- $Q$ is a clique: every pair $u,v\in Q$ satisfies $u\simeq_Gv$.
- $B\succeq0$ is a sum of PSD site operators. Localizing by $B$ gives
  $$L_B[b,c]=\tau(A_bBA_c)=\sum_{u\in Q}\tau(A_bA_{i,u}A_c)
    =\sum_{u\in Q}L_{A_{i,u}}[b,c].$$
  By symmetry all sites are in the $S_m\times\operatorname{Aut}$-orbit of the
  representative $a_0$; imposing the representative localizing PSD block
  implies every $L_{A_{i,u}}\succeq0$. A sum of PSD matrices is PSD, so
  $L_B\succeq0$ adds **no new** PSD constraint. Similarly
  $\rho-B=\sum_{u\notin Q}A_{i,u}\succeq0$ localizes to a sum over sites outside
  $Q$, again already covered.
- $A_i(Q)A_j(Q)=\sum_{u,v\in Q}A_{i,u}A_{j,v}=0$ for $i\ne j$: every pair
  $u,v\in Q$ is confusable and the site zero-product relations already give
  each term zero. Numerically, the maximum absolute third moment containing a
  clique zero-pair, evaluated on the $p=0.0005$ witness, is **0.0**
  (`max_abs_third_moment_with_clique_pair`).
- On the witness, the four site localizing matrices $L_{A_{0,u}}$ ($u\in Q$)
  have minimum eigenvalues $-1.92\times10^{-9}$ (the same tiny solver-level
  negative value as $L_{a_0}$), and their sum has minimum eigenvalue
  $-2.85\times10^{-9}$; i.e. the clique sum shows exactly the expected
  numerical residual and no new obstruction.
- Localizing by a degree-2 polynomial (or imposing a new clique-product
  moment) requires degree-4/5 moments which are **not** in this degree-3
  moment list. Hence the allowed clique-localizing test is structurally
  redundant at this level.

## 6. Threshold bisection status

No certified continuous threshold $m^*$ was established. $m$ enters the block
sizes through $m$ and the normalization factors; for integer $m$ the reduction
was validated at $m=3$ and $m=11$. We observed $m=10$ feasible and, for
$m=11$, only a positive-$p$ near-feasible pseudo-moment witness (no certified
exclusion; only the $p=0.0005$ point passes the $10^{-8}$ block tolerance,
while $p=0.001$ has $E_{\rm triv}$ minimum eigenvalue $-1.527\times10^{-8}$).
CLARABEL's numerical failure and the slow/inaccurate SCS max-$p$ runs do not
bracket an infeasibility threshold. Any claim of a
threshold between 11 and 12 would require a separate reliable bisection and a
dual certificate; it is not claimed here.

## 7. What is proved vs numerical vs open

- **Exact algebra (proof + numerical check):** D4 multiplicities, 392-parameter
  orbit count, ten-block reduction and block sizes; block diagonalization and
  full-matrix eigenvalue identity; all sum/zero-product identities; the operator
  inequalities $S\le p$, $a_d,b_d\le S$; the clique-localizing redundancy.
- **Numerical:** $m=10$ feasible; $m=11$ positive-$p$ near-feasible pseudo-moment
  witness (SCS; $p=0.0005$ passes the $10^{-8}$ block tolerance with min
  eigenvalue $-1.92\times10^{-9}$, $p=0.001$ has $E_{\rm triv}$ min eigenvalue
  $-1.527\times10^{-8}$ and sum residual $1.653\times10^{-12}$) and a less
  accurate scaled-CLARABEL confirmation; **no certified exclusion**.
- **Open / not proved:** any upper bound on the true $\alpha^*(C_7^2)$ below 11
  from this relaxation; a rigorous rational/interval PSD witness; a dual
  certificate; a degree-4 localizing SDP for clique constraints.
