# SEMANTICS_PROOF.md — What a degree-4 clique-localizer / Farkas certificate for $\alpha^*(C_7^{\boxtimes 2})\le 10$ must mean mathematically

| Field | Value |
| :--- | :--- |
| Agent | `qd-p1-w13` (worker, Pod 1 — quantum upper $\alpha^*(C_7^{\boxtimes 2})\le 10$) |
| Tree / task | `tree-a7e8c2de89848c9d` / `task-35` |
| Campaign | `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/` |
| Write scope | only `runs/round1/pod1_quantum_upper/agents/qd-p1-w13/` |
| Status | mathematical proof note (no solver claim); exact-rational toy and read-only export checks in `scripts/`, outputs in `outputs/` |

**Bottom line.** This note fixes the definitions, the conic primal/dual pair and
its signs, the correct m=11 exclusion statement, the symmetry-reduction
requirements, and the certificate-package checklist. The key semantic points:

1. $\alpha^*(G)$ is the maximum number of messages admitting the CLMW
   ensemble/operator form (E) below; it is **not** the optimum of the site
   moment $p=\tau(A_a)$ used as the SDP objective in prior rounds.
2. The *as-built* (inhomogeneous, $t=\tau(1)=1$) m=11 K-lift SDP always
   contains $x=0$ with $p=0$ (verified exactly on the prior w06 export). Hence
   it is **never infeasible** and no Farkas certificate with
   $A^Tz=0,\ b^Tz<0$ can exist for it. The correct zero/normalization statement
   is: **m=11 is excluded iff no feasible point has $p>0$**, equivalently (in
   the homogeneous cone formulation with $t=\tau(1)$ a variable)
   $C\cap\{p=1\}=\varnothing$.
3. What an exact dual with $Y_k\succeq0$ proves: if
   $A^Tz=e_p$, $z\in K^*$, and $D:=b^Tz\le 0$, then every feasible $x$
   satisfies $p(x)\le D\le0$, so no protocol (every genuine protocol has
   $p=1/(49d)>0$). This is unconditional weak duality; no Slater/strong-duality
   assumption is needed for this direction. Because $x=0$ is feasible, any
   such $D$ automatically satisfies $D\ge0$, so the only possible exclusion is
   **$D=0$ exactly**. $D=1/49$ (the classical $d=1$ scale) proves only
   $p\le1/49$, which is already implied by $Np\le1$ ($N=49$); it excludes
   nothing.
4. The SCS diagnostic on the prior as-built K-lift ($p\approx0.020405\approx
   1/49$, dual $\approx+0.020405$ after 8828 iterations, min PSD eigenvalue
   $-5.3\times10^{-5}$) is **numerical evidence only** that
   $C\cap\{p=1\}$ is feasible, i.e. that this K-lift cannot prove
   $\alpha^*\le10$ via the Farkas route. It is not a proof of feasibility and
   not a construction of an m=11 protocol. No exact certificate (primal or
   dual) exists in either direction.

---

## 0. Conventions

* $C_7$: vertices $\mathbb Z_7$, adjacent if $a-b\in\{\pm1\}\pmod 7$.
* $G:=C_7\boxtimes C_7$ ($C_7$ strong square): vertex set $V=\mathbb Z_7^2$,
  $49$ vertices; $u\simeq_G v$ iff $u=v$ or $u\sim_G v$, i.e.
  $\max(|u_0-v_0|_7,|u_1-v_1|_7)\le1$ (king graph on the $7\times7$ torus).
  Maximal cliques are the $49$ squares $Q=\{a,a+e_1,a+e_2,a+e_1+e_2\}$ of
  size $4$; every vertex lies in exactly $4$ squares.
* Sites: $a=(i,u)$ with message $i\in[m]$ and vertex $u\in V$; $N=|V|=49$.
* For a positive operator $H$ on $\mathbb C^d$ with $\operatorname{Tr}H=1$,
  use normalized trace $\tau(X)=\operatorname{Tr}(X)/d$, so $\tau(1)=1$,
  $\tau(H)=1/d\le1$; $\tau$ is tracial and $\tau(X^*)=\overline{\tau(X)}$.
  Moments: $p=\tau(A_a)$, $M_{ab}=\tau(A_aA_b)$,
  $T_{abc}=\tau(A_aA_bA_c)$, and degree-4 moments $X,E,T$ as in prior notes.
* $A\succ0$/$A\succeq0$ denotes strict/weak positive semidefiniteness.
* `svec` (symmetric vectorization, upper triangle row-major, off-diagonal
  scaling $\sqrt2$): for symmetric $M$,
  $\operatorname{svec}(M)_{ii}=M_{ii}$,
  $\operatorname{svec}(M)_{ij}=\sqrt2\,M_{ij}$ ($i<j$);
  then $\langle\operatorname{svec}(X),\operatorname{svec}(Y)\rangle
  =\operatorname{Tr}(XY)$. If $z=\operatorname{svec}(Z)$, then
  $Z_{ii}=z_{ii}$, $Z_{ij}=z_{ij}/\sqrt2$ ($i<j$). Hermitian complex blocks
  are realified as $\begin{pmatrix}\operatorname{Re}&-\operatorname{Im}\\
  \operatorname{Im}&\operatorname{Re}\end{pmatrix}$ (PSD-preserving); the same
  svec convention is applied to the realified symmetric block. The exact
  certificate must use one fixed convention consistently; see
  `outputs/farkas_conventions_check.json`.

---

## 1. (a) Definition of $\alpha^*(G)$ and the implication chain

### 1.1 Exact definition (CLMW / unrestricted entanglement-assisted independence number)

For a finite simple graph $G=(V,E)$, the **entanglement-assisted independence
number** $\alpha^*(G)$ is the largest integer $m$ for which there exist a
finite-dimensional Hilbert space $\mathbb C^d$ ($d\ge1$) and operators
$H,A_i^u\in M_d(\mathbb C)$ ($i\in[m]$, $u\in V$) such that

$$
\begin{aligned}
&H\succeq0,\qquad \operatorname{Tr}H=1,\\
&A_i^u\succeq0\qquad(\forall i,u),\\
&\sum_{u\in V} A_i^u = H\qquad(\forall i\in[m]),\\
&A_i^u A_j^v = 0\qquad(\forall i\ne j,\ \forall u,v\in V\text{ with }u\simeq_G v).
\end{aligned}\tag{E}
$$

This is the **ensemble/operator form** (CLMW10 operator formulation, as
recorded and used in the prior campaign notes
`2026-12-20_alpha-star-c7-sq/notes/npa_audit.md` §1,
`.../notes/proof_reconstruction.md` §2.2 and
`2026-12-20_alpha-star-c7-sq-close/notes/npa2_sdp.md` §1; the lead confirmed
the formulation from arXiv:1810.00744). The maximum is over all finite $d$
and all general POVMs; **no** assumption of uniform $H$, projectivity,
commutation, bounded dimension, or $H\mapsto I/d$ is made.

### 1.2 Equivalence with the operational POVM protocol

**Operational form.** There exist a finite-dimensional Hilbert space
$\mathcal H_A\otimes\mathcal H_B$, a state $\rho_{AB}\succeq0$ with
$\operatorname{Tr}\rho_{AB}=1$, and for every message $i\in[m]$ a POVM
$\{P_u^i\}_{u\in V}$ on $\mathcal H_A$ ($P_u^i\succeq0$, $\sum_u P_u^i=I$)
such that for all $i\ne j$ and all $u\simeq_G v$ the two subnormalized receiver
states
$\sigma_i^u:=\operatorname{Tr}_A[(P_u^i\otimes I)\rho_{AB}]$ and
$\sigma_j^v:=\operatorname{Tr}_A[(P_v^j\otimes I)\rho_{AB}]$
are perfectly distinguishable (zero error), equivalently their supports are
orthogonal, equivalently $\sigma_i^u\sigma_j^v=0$.

**Lemma 1 (equivalence).** The operational form and (E) define the same
maximum $m$.

*Proof (sketch, the standard purification/HJW argument of the prior notes).*
($\Rightarrow$) Given $(\rho_{AB},\{P_u^i\})$, set
$H:=\operatorname{Tr}_A\rho_{AB}$ and
$A_i^u:=\operatorname{Tr}_A[(P_u^i\otimes I)\rho_{AB}]$. Then $A_i^u\succeq0$,
$\sum_u A_i^u=\operatorname{Tr}_A\rho_{AB}=H$, $\operatorname{Tr}H=1$, and the
zero-error condition is exactly $A_i^uA_j^v=0$ for confusable cross-message
pairs (product of PSD operators is zero iff their supports are orthogonal).
($\Leftarrow$) Given (E), let $|\psi\rangle\in\mathcal H_A\otimes\mathcal H_B$
purify a state whose $B$-marginal is $H$ (take $\dim\mathcal H_A=\operatorname{rank}H$
or larger). By the HJW/Neumark–Kraus theorem there are POVM elements
$P_u^i\succeq0$ on $\mathcal H_A$ with $\sum_uP_u^i=I$ and
$\operatorname{Tr}_A[(P_u^i\otimes I)|\psi\rangle\langle\psi|]=A_i^u$;
then the zero-error condition holds. $\square$

*(The converse direction requires only finite-dimensional standard
purification/POVM theory; the definition (E) quantifies over finite $d$ by
fiat. Projective/Naimark dilation is possible on Alice's side but does not
make the Bob-side operators $A_i^u$ orthogonal projections and does not force
$H=I/d$.)*

### 1.3 Elementary facts and the protocol-to-SDP bridge

Let (E) hold on $\mathbb C^d$, and write $A_a:=A_i^u$ for site $a=(i,u)$.

**F1 (site probability / normalization).** Summing $\sum_uA_i^u=H$ over
$i$ and applying $\tau$ gives $\sum_{i,u}\tau(A_i^u)=m\,\tau(H)=m/d$, i.e.
the average of $\tau(A_a)$ over all $mN$ sites is $1/(49d)>0$. In particular
for every genuine m-message protocol there is at least one site with positive
site moment. After averaging over the symmetry group $S_m\times\operatorname{Aut}(G)$
(§4) the invariant moment vector has
$$
p=\tau(A_i^u)=\frac{\tau(H)}{49}=\frac{1}{49d}>0
$$
for every site, and $1/(49d)\le1/49$.

**F2 (valid constraints).** Every genuine protocol's moment vector (all
moments of words in the $A_i^u$ and $H$ up to degree 4, with
$H=\sum_uA_i^u$ substituted) satisfies:

* (i) **Traciality/Hermiticity**: $\tau$ cyclic, $\tau(w^*)=\overline{\tau(w)}$,
  $M_{ab},a_d,b_d\in\mathbb R_{\ge0}$; $T_{abc}$ cyclic and conjugate-symmetric.
* (ii) **Zero-product moments**: if $A_aA_b=0$ (cross-message confusable
  pair) then $\tau(w_1A_aA_bw_2)=0$ for any words $w_1,w_2$; conjugating also
  $A_bA_a=0$.
* (iii) **Gram/PSD matrices**: for any words $w_1,\dots,w_r$ (products of
  sites), $[\tau(w_p^*w_q)]\succeq0$ (Gram matrix of
  $Bw_p$, where $B$ is any square root). This yields the degree-2 moment
  blocks $M_2$ and every *localizing* block
  $L_P[w,w']=\tau(w^*Pw')\succeq0$ for $P\succeq0$ and $w,w'\in W$,
  $W=\operatorname{span}\{1\}\cup\{A_a\}$ (degree-4 blocks have word degree
  $\le1$). For Hermitian $P$, $P^2\succeq0$, so $L_{P^2}\succeq0$ holds even
  when $P$ itself is indefinite.
* (iv) **Clique master block**: for $B_i(Q):=\sum_{v\in Q}A_i^v$ and any
  real coefficients $c,d$, the operator $cH+dB_i(Q)$ is Hermitian, hence
  $(cH+dB_i(Q))^2\succeq0$, so the block matrix
  $$
  K_i(Q)=\begin{pmatrix}L_{H^2}&L_{HB_i(Q)}\\ L_{B_i(Q)H}&L_{B_i(Q)^2}\end{pmatrix}
  \succeq0 .
  $$
  (Here $L_{UV}[w,w']=\tau(w^*UVw')$.) Equivalently
  $[c,d]K_i(Q)[c,d]^T=L_{(cH+dB_i(Q))^2}$.
* (v) **Linear scalar constraints**: $p=\tau(A_a)\ge0$; $Np=\tau(H)=1/d\le1$
  (after invariance; in general $\sum_u\tau(A_i^u)=1/d$); with
  $S:=\tau(A_aH)$ (site matrix element) one has
  $H\preceq I$ because $\operatorname{Tr}H=1$, $H\succeq0$, so
  $H^2\preceq H$ and $NS=\tau(H^2)\le\tau(H)=Np$, hence $S\le p$;
  $0\preceq A_a\preceq H$ gives $0\le M_{ab}=\tau(A_aA_b)\le\tau(A_bH)=S$
  (for PSD $X,Y$, $\operatorname{Tr}(XY)\ge0$; and
  $A_b^{1/2}A_aA_b^{1/2}\preceq A_b^{1/2}HA_b^{1/2}$); hence
  $0\le a_d,b_d\le S$.
* (vi) **Sum-rule equalities**: substituting $\sum_uA_i^u=H$ into longer
  words gives $\sum_u T_{(i,u),b,c}$ independent of $i$, and analogous
  higher sum rules for $X,E,T$; all are homogeneous linear identities.
* (vii) **Symmetry-specific zero orbits**: $M_{ab}=0$, $X[b,c]$, $E[b,c]$,
  $T[\cdot,b,c,\cdot]=0$ whenever the pair $(b,c)$ is cross-message
  confusable (as in (ii)), including the 552 zero orbit rows identified in the
  prior campaign.

**F3 (avoided invalid constraints).** The following are *not* valid for
general non-uniform $H$/general POVMs and must not be imposed:
$V_Q:=\sum_i B_i(Q)\preceq H$ (explicit m=2 full-protocol counterexample in
prior `w06/notes_DEFINITIONS_R1.md`); $L_{R_Q}$ for
$R_Q=H-V_Q$; $\tau(HX)=\tau(X)$; $H=I/d$; $A_i^uA_i^v=0$ for distinct
same-message sites; $\tau(A_i^u)=1/49$ for every non-symmetrized protocol.
The prior K-lift does not use them (prior w09 audit). Also $L_{R_Q^2}$ **is**
valid since $R_Q^2\succeq0$ for Hermitian $R_Q$.

**F4 (soundness of the degree-4 clique-localizer relaxation).** Define the
relaxation feasible set $P$ (or reduced $P_{\mathrm{red}}$) by a subset of
the constraints in F2 (including the $K_i(Q)$ master blocks and linear
relations, after the symmetry/equality reductions of §4). Then every genuine
m-message protocol yields a point $x\in P$ with $p>0$ (by F1 after
averaging). No converse is asserted: a feasible pseudo-moment is not an
operator tuple/protocol.

### 1.4 Why "m=11 SDP infeasible" implies $\alpha^*(C_7^{\boxtimes 2})\le 10$

Suppose there is a protocol of size $m=11$ (any finite $d$, general POVMs,
(E)). By F2/F4, after symmetrization there is a feasible point $x$ of the
degree-4 clique-localizer relaxation at $m=11$ with $p(x)=1/(49d)>0$.
Therefore:

* if the relaxation has **no feasible point with $p>0$** (equivalently the
  homogeneous normalized cone slice $C\cap\{p=1\}$ of §2.6 is empty), then no
  m=11 protocol exists, i.e. $\alpha^*(G)\le10$;
* in the homogeneous-cone formulation this is a genuine Farkas infeasibility
  certificate for the affine conic system defining $C\cap\{p=1\}$;
* in the inhomogeneous $t=1$ formulation it is a dual-feasible point with
  exact bound $D\le0$ (necessarily $D=0$, §2.5).

Conversely, $\alpha^*(G)\ge\alpha(G)=10$ (Hales classical independent set of
size 10 on $C_7^{\boxtimes2}$; prior notes), so an exclusion of m=11 would
give $\alpha^*(C_7^{\boxtimes2})=10$.

**Important asymmetry.** Feasibility of the relaxation (even at $p=1/49$)
proves **nothing** about $\alpha^*(G)$, and in particular does not construct
an m=11 protocol. Only an explicit operator/POVM construction (e.g. the exact
cyclotomic POVM of Pod 2) could give $\alpha^*\ge11$.

---

## 2. (b) Exact conic primal/dual pair, signs, Farkas, duality assumptions

### 2.1 Constraint families in matrix form

For fixed $m$ (here $m=11$), the relaxation variables are $x\in\mathbb R^n$
(as-built K-lift: $n=4957$; after adding the 552 zero rows and eliminating the
27 equality pivots: $n_{\mathrm{red}}=4378$; see pod-1 lead's
`reduction_summary.json`, read-only). The constraints are:

$$
E x = f,\qquad G x\le h,\qquad
M_k(x):=M_k^0+\sum_{j=1}^n x_j M_k^j\succeq0\quad(k=1,\dots,r).\tag{P}
$$

In the prior as-built K-lift $f=0$ (all 53 equality rows, rank 27), and the 44
inequality rows have rank 21 (23 rank-redundant). $M_k^0$ are the constant
moment-block parts: exactly one nonzero constant block, `old:M2_triv`, whose
constant matrix is $\operatorname{diag}(1,0,\dots,0)$; and exactly one
inequality has a nonzero right-hand side, `Np<=1` (RHS $1$). All other
constants are zero. (Verified from the stored data:
`scripts/check_exported_m11_semantics.py` →
`outputs/exported_m11_semantics_check.json`: `b_eq_nonzero_count=0`,
`b_ineq_positive_count=1`, label `Np<=1`,
`only_constant_PSD_block_is_M2_triv_diag1=true`.)

### 2.2 CLARABEL conic standard form (as in the exported w06 data)

Use the standard primal conic form

$$
\min_{x\in\mathbb R^n}\ q^Tx\quad\text{s.t.}\quad A x+s=b,\quad s\in K,\tag{CP}
$$

with $K=\prod$ of a zero cone $\{0\}^{m_0}$, a nonnegative orthant
$\mathbb R_+^{m_+}$, and PSD triangle cones
$\operatorname{svec}(S_+^{d_k})$ ($k=1,\dots,r$). $K$ is closed, convex, and
self-dual for the Euclidean pairing on svec coordinates. The exported rows
are:

* PSD blocks: $A_{k}x+s_k=\operatorname{svec}(M_k(x))$, i.e. the row block is
  $A_{\mathrm{PSD},k}=-\big[\operatorname{svec}(M_k^1)\cdots
  \operatorname{svec}(M_k^n)\big]$ and $b_{\mathrm{PSD},k}=\operatorname{svec}(M_k^0)$;
  slack $s_k=\operatorname{svec}(M_k(x))\in\operatorname{svec}(S_+^{d_k})$.
* Equalities: $E x=0$ with zero-cone slack.
* Inequalities: rows written as $c_l^Tx+d_l\ge0$ give $A$ row $-c_l$,
  $b$ entry $d_l$, slack $s_l=c_l^Tx+d_l\ge0$; in the $Gx\le h$ notation,
  $G=-c$, $h=d$, $A$ row $G$, $b$ entry $h$.

The dual conic problem is

$$
\max_{z\in K}\ -b^Tz\quad\text{s.t.}\quad A^Tz+q=0,\tag{CD}
$$

where dual cone variables are $z=(z_{\mathrm{PSD}},y,\lambda)$ with
$\lambda\ge0$, $y$ free, and $z_{\mathrm{PSD},k}=\operatorname{svec}(Y_k)$,
$Y_k\succeq0$ (so $K^*=K$ under the svec model). Weak duality: for every
primal-feasible $(x,s)$ and dual-feasible $z$,
$$
q^Tx+b^Tz=(q+A^Tz)^Tx+s^Tz=s^Tz\ge0.\tag{WD}
$$

For the max-$p$ objective $q=-e_p$ (variable index 0 in the export: $q_0=-1$):
$A^Tz=e_p$ and $D:=b^Tz$ is an upper bound on $p(x)$. (In CLARABEL's output
the dual objective is $-b^Tz$; w04's $D=b^Tz$ is the upper bound on $p$.)

### 2.3 Block-matrix form and the exact sign identity

Write $Y_k\succeq0$, $\lambda\ge0$, $y$ free, and define
$\mathcal A_k^*(Y_k):=\big(\operatorname{Tr}(Y_kM_k^j)\big)_{j=1}^n$.
Suppose the dual data satisfy **stationarity**
$$
e_p=E^Ty+G^T\lambda-\sum_{k=1}^r\mathcal A_k^*(Y_k).\tag{S}
$$
Then for every primal-feasible $x$ (with $Ex=f$, $Gx\le h$,
$M_k(x)\succeq0$):
$$
p(x)=e_p^Tx
=y^TE x+\lambda^TGx-\sum_k\operatorname{Tr}\!\big(Y_k(M_k(x)-M_k^0)\big)
$$
and hence
$$
\boxed{\ D-p(x)=\lambda^T(h-Gx)+\sum_{k=1}^r\operatorname{Tr}\!\big(Y_kM_k(x)\big)\ \ge0,\quad
D:=y^Tf+\lambda^Th+\sum_{k=1}^r\operatorname{Tr}(Y_kM_k^0).\ }\tag{ID}
$$

**Sign rules.** The minus sign in front of the PSD term in (S) and the plus
sign in front of $\operatorname{Tr}(Y_kM_k(x))$ in (ID) are tied to writing
$M_k(x)\succeq0$ (not $-M_k(x)\succeq0$). With $Y_k\succeq0$ and this
stationarity, (ID) gives an **upper** bound $p\le D$. Flipping
$Y_k\mapsto-Y_k$ (or choosing the wrong sign in stationarity) destroys dual
cone feasibility: a PSD matrix with the wrong sign gives only a lower-bound
inequality. In svec/CLARABEL coordinates (S) is exactly $A^Tz=e_p$ with
$z_{\mathrm{PSD}}=\operatorname{svec}(Y_k)$,
$z=(\operatorname{svec}(Y_k),y,\lambda)\in K$, and $D=b^Tz$. When
reconstructing $Y_k$ from a raw triangle dual vector $z$, use
$Y_{ii}=z_{ii}$, $Y_{ij}=z_{ij}/\sqrt2$ ($i<j$).

### 2.4 Farkas alternative for bare conic feasibility (and its limitation)

**Lemma 2 (weak Farkas; unconditional).** For the system $b-Ax\in K$ (i.e.
$Ax+s=b,\ s\in K$), if there exists $z\in K^*$ with $A^Tz=0$ and
$b^Tz<0$, then the system has no solution. Indeed for any solution
$0\le\langle s,z\rangle=b^Tz<0$.

The converse ("if infeasible then such $z$ exists with strict $b^Tz<0$") is a
standard conic separation statement; it requires a closedness/regularity
condition on $A(\mathbb R^n)+K$ (equivalently a Slater-type condition for the
associated dual; e.g. in finite dimensions it holds if the image cone is
closed, or after an arbitrarily small perturbation of $b$). If $b$ lies on the
boundary of the closure of $A(\mathbb R^n)+K$ but outside it, only a weak
separator $b^Tz=0$, $z\ne0$ may exist; such a separator does **not** prove
infeasibility. **For a proof of infeasibility only the weak Farkas direction
is needed, and it is assumption-free.** No strict feasibility, Slater
condition, or strong duality is required.

**But in our model bare feasibility is nonempty.** For the as-built K-lift,
$x=0$ satisfies $E0=0=f$; $G0=0\le h$ (all $h\ge0$; the only positive one is
`Np<=1` with $h=1$); and $M_k(0)=M_k^0\succeq0$ (only `old:M2_triv` is
nonzero, equal to $\operatorname{diag}(1,0,\dots,0)\succeq0$). Thus
$x=0\in P$ with $p(0)=0$ (exact check in
`outputs/exported_m11_semantics_check.json`). Consequently **no**
$z\in K^*$ with $A^Tz=0$, $b^Tz<0$ exists (apply Lemma 2 to the feasible
point $x=0$). A literal "the un-normalized m=11 SDP is infeasible" claim is
false for this model. Any m=11 exclusion must rule out $p>0$, not all $x$.

### 2.5 Route A: dual bound on the $t=1$ slice (weak duality only)

**Theorem 3 (assumption-free exclusion certificate on $P$).** Suppose there
exist $y\in\mathbb R^{m_0}$, $\lambda\in\mathbb R_+^{m_+}$,
$Y_k\in S_+^{d_k}$ ($k=1,\dots,r$) satisfying (S) and
$D:=y^Tf+\lambda^Th+\sum_k\operatorname{Tr}(Y_kM_k^0)\le0$. Then every
$x\in P$ has $p(x)\le0$. In particular, if every genuine protocol gives a
point of $P$ with $p>0$ (F4), no genuine protocol exists and
$\alpha^*(G)\le10$ for the corresponding $m=10+1$.

Because $x=0\in P$ gives $0=p(0)\le D$ by (ID), $D<0$ is impossible; the
certificate condition is exactly **$D=0$**. Equivalently, in CLARABEL
coordinates: $z\in K$, $A^Tz=e_p$, and $b^Tz=0$.

*Proved unconditionally:* (S)+(ID)+$D=0$ implies $p\le0$ on $P$. No Slater,
no strong duality, no attainment assumption, no interior-point numerical
tolerance. This is the clean logical core of any Farkas/dual certificate in
this problem.

*What is assumed only for the converse:* "if $P\cap\{p>0\}=\varnothing$ then
such $(y,\lambda,Y)$ exists". That is a conic alternative/strong-duality
statement requiring a constraint qualification (e.g. Slater for the max-$p$
SDP: a primal strictly feasible point with all inequality slacks $>0$ and all
PSD blocks positive definite, or dual strict feasibility). In the as-built
model strict primal feasibility is not automatic (some blocks have forced
zeros), and no Slater claim is made here. The converse is not needed for the
upper bound; it matters only for claiming that a failed search proves
non-existence of a certificate.

**$D\le0$ vs $D=1/49$.** $D=1/49$ only yields $p\le1/49$. But $p\le1/49$ is
already an explicit primal inequality (`Np<=1` with $N=49$ gives
$49p\le1$). A dual bound $D=1/49$ is therefore vacuous for excluding m=11: it
is compatible with pseudo-moments at the classical $d=1$ scale, and it says
nothing about whether any protocol exists. Only $D=0$ (the strongest possible
bound since $x=0$ is feasible) rules out all positive-$p$ pseudo-moments.
A numerical value such as $D\approx0.020405\approx1/49$ must not be
substituted for the threshold "$D\le0$".

### 2.6 Route B: homogeneous cone with $t=\tau(1)$ and normalized Farkas at $p=1$

Introduce the variable $t=\tau(1)$ and homogenize every constraint by
replacing each constant by $t\cdot$constant. In the as-built K-lift there are
exactly two nonzero constants (verified from the stored export): the
`old:M2_triv` top-left $(0,0)$ entry (replace $1\mapsto t$) and the RHS of
`Np<=1` (replace $1\mapsto t$, i.e. $Np\le t$). All other equality and
inequality rows are already homogeneous; all PSD block coefficients except
that entry are linear in moment variables. Equivalently, with the
inhomogeneous data $(A,b)$ of §2.2, define the linear map
$\mathcal B:\mathbb R\times\mathbb R^n\to\mathbb R^M$,
$$
\mathcal B(t,x):=t\,b-Ax,\qquad
C:=\{(t,x):\mathcal B(t,x)\in K\}.\tag{C}
$$
Then $C$ is a convex cone (preimage of the cone $K$ under a linear map), and
its slice $t=1$ is exactly the as-built feasible set $P$:
$\mathcal B(1,x)=b-Ax=s$. Also $(1,0)\in C$ because $b\in K$; and
$(0,0)\in C$.

**Equivalence of normalized feasibility.** A genuine protocol of size 11 has
$t=\tau(1)=1$, $x\in P$, and $p(x)=1/(49d)>0$. Conversely, if
$(t,x)\in C$ has $t>0$ and $p(x)>0$, then scaling by $1/t$ gives
$(1,x/t)\in C$ (since $C$ is a cone) with $p(x/t)>0$, i.e. a point of
$P$ with $p>0$. Therefore
$$
\exists\text{ protocol of size }11
\ \Longrightarrow\ P\cap\{p>0\}\ne\varnothing
\ \Longleftrightarrow\ C\cap\{t>0,\ p>0\}\ne\varnothing
\ \Longleftrightarrow\ C\cap\{p=1\}\ne\varnothing. \tag{CE}
$$
The last equivalence uses that $C$ is a cone: if $(t,x)\in C$ has $p(x)>0$,
scale by $1/p(x)>0$ to get $p=1$; if the original point had $t=0$, add
$(1,0)\in C$ first (which does not change $p$ if we add a point with
$x=0$? adding $(1,0)$ adds $t=1$, $x$ unchanged, so $p(x)$ unchanged and is
still $>0$; more formally $\mathcal B$ is linear so the sum is in $C$). Thus
the exact m=11 exclusion statement in the homogeneous formulation is

$$
\boxed{\ C\cap\{p=1\}=\varnothing\ \Longrightarrow\ \alpha^*(C_7^{\boxtimes2})\le10.\ }
$$

**Farkas certificate for $C\cap\{p=1\}$.**
Write the system as $\mathcal B(t,x)\in K$ and $P(t,x):=p(x)=1$. Adding the
equality $P=1$ as a zero-cone row, a Farkas separator is a pair
$(z,\nu)\in K^*\times\mathbb R$ with
$$
\mathcal B^T z+\nu\,e_p=0\quad(\text{in }(t,x)\text{ coordinates}),\qquad
\nu>0, \tag{F1}
$$
(or equivalently in augmented standard form
$[-\mathcal B;P](t,x)+s=(0;1)$ with $s\in K\times\{0\}$: dual
$(z,\nu)\in K^*\times\mathbb R$ satisfying $-\mathcal B^Tz+\nu e_p=0$ and
$\nu<0$; sign conventions differ by the sign of the equality row, and both
say the same thing, see below). For any feasible $(t,x)$ with
$\mathcal B(t,x)\in K$ and $p(x)=1$, (F1) gives
$0=\langle z,\mathcal B(t,x)\rangle+\nu p(x)\ge\nu>0$, a contradiction.
Expanding $\mathcal B^Tz=t\,b^Tz-(Az)^Tx$ for $z\in K$:
$$
\mathcal B^Tz+\nu e_p=0
\iff
b^Tz=0 \quad\text{and}\quad A^Tz=\nu e_p \quad\Longleftrightarrow\quad
z':=z/\nu\in K,\ A^Tz'=e_p,\ b^Tz'=0. \tag{F2}
$$
Thus Route B is **exactly equivalent** to Route A's dual bound with $D=0$:
a Farkas certificate of $C\cap\{p=1\}$ gives
$(y,\lambda,Y)=z'$ satisfying (S) with $D=0$, and conversely. The "strict
sign" in the Farkas statement is the strict sign of the multiplier
$\nu>0$ (equivalently $b_{\mathrm{aug}}^Tz_{\mathrm{aug}}<0$ in the added
equality row); after dividing by $\nu$ it becomes the exact equality
$A^Tz'=e_p$, $b^Tz'=0$ and the weak-duality identity (ID) with $D=0$.

**Duality assumptions for Route B.** The implication
"$(z,\nu)$ satisfying (F1) ⇒ $C\cap\{p=1\}=\varnothing$" is elementary and
assumption-free. The converse ("if the normalized system is infeasible then
such a separator exists") is the standard conic Farkas alternative for the
affine slice; it holds under the usual closedness regularity of the image
cone (or a Slater-type condition). If only a weak separator with $\nu=0$
exists, it shows the slice meets the boundary, not that it is empty, and
cannot be used as a proof. Again, the proof of the upper bound only needs the
forward direction; no strict feasibility or strong duality is assumed.

**Summary of sign conventions.**

| object | condition | consequence |
|---|---|---|
| primal feasibility | $Ax+s=b$, $s\in K$ | $x\in P$ |
| dual feasibility | $z\in K$, $A^Tz+q=0$ ($q=-e_p\Rightarrow A^Tz=e_p$) | $p(x)\le D=b^Tz$ |
| block form | $Y_k\succeq0$, $\lambda\ge0$, (S) | (ID): $D-p(x)=\lambda^T(h-Gx)+\sum_k\operatorname{Tr}(Y_kM_k(x))\ge0$ |
| Farkas infeasibility | $z\in K$, $A^Tz=0$, $b^Tz<0$ | $P=\varnothing$ (does not exist here because $0\in P$) |
| normalized Farkas | $z\in K$, $\nu>0$, $\mathcal B^Tz+\nu e_p=0$; equiv. $z'\in K$, $A^Tz'=e_p$, $b^Tz'=0$ | $C\cap\{p=1\}=\varnothing$, hence $\alpha^*\le10$ via (E)→F2/F4 |
| exclusion bound | $Y_k\succeq0$, $\lambda\ge0$, (S), $D=b^Tz=0$ | $p(x)\le0$ on $P$; no protocol |

---

## 3. (c) Why the prior max-$p$ objective did not certify $\alpha^*\le10$; how direct feasibility fixes it

### 3.1 What was optimized is not $\alpha^*$

In prior rounds the SDP maximized $p=\tau(A_a)$, a normalized site/moment
quantity with $p=\frac{1}{49d}$ for a symmetrized protocol of local dimension
$d$. It is not $\alpha^*$ or $m$:

* $m$ is the **number of messages**, a fixed parameter of the data (number of
  POVMs); it is not a decision variable of the SDP. Changing $m$ changes the
  block structure and the number of orbit variables.
* $p$ depends on the unknown finite dimension $d$ (unbounded over protocols)
  and lies in $(0,1/49]$ for genuine protocols. An upper bound $p\le D$ with
  any $D>0$ is compatible with protocols (take $d$ large enough that
  $1/(49d)\le D$; if $D\le1/49$, the bound is already implied by $Np\le1$).
* the prior shared verifier's `dual_receipt` margin
  $11-D\ge10^{-6}$ compares the integer threshold 11 with a $p$-scale number
  $D\sim10^{-2}$; it is automatically satisfied and is **bookkeeping only**.
  It has no logical content for $\alpha^*$. (Prior w04/w09 already recorded
  this semantics caveat.)
* prior max-$p$ runs had statuses `MaxTime`, `NumericalError`, `AlmostSolved`
  with non-PSD primal/dual blocks and no exact dual; solver status or a
  floating-point optimum is not a proof in any case.

### 3.2 What would have sufficed even with max-$p$

Mathematically, maximizing $p$ over $P$ is equivalent to the feasibility
question "$P\cap\{p>0\}\ne\varnothing$": since $x=0\in P$ gives $p=0$, the
optimal value is either $>0$ (some positive-$p$ pseudo-moment exists) or $=0$
(none exists). Thus an **exact** dual certificate with $D=0$ for the max-$p$
SDP would prove the exclusion. The failures were: (i) no exact dual with
$D=0$ was obtained (all dual bounds were positive, e.g. $D\approx0.015$
--$0.0204$), (ii) the threshold comparison $11-D$ was semantically wrong,
and (iii) the prior relaxation may simply be feasible at $p\approx1/49$
(numerical SCS evidence, §3.4). The reformulation as "direct feasibility" does
not change the mathematics; it removes the misleading objective/margin and
makes the required certificate unambiguous (Farkas for $C\cap\{p=1\}$, or
dual $D=0$).

### 3.3 How direct feasibility fixes the semantics

The right yes/no question at $m=11$ is:

> Is there a feasible point of the relaxation with $p>0$?

Equivalently, in the homogeneous cone $C$ with $t=\tau(1)$: is
$C\cap\{p=1\}=\varnothing$? This has a genuine Farkas certificate (F1) that is
uniform in all finite dimensions $d$ and all $p>0$ scales. It cannot be
satisfied accidentally by a large threshold margin, and it does not confuse
$p$ with $\alpha^*$.

**Normalization pitfalls to avoid.** Fixing a numerical value
$p=p_0$ (e.g. $p=1/(49d_0)$ for one $d_0$, or $p=1/49$) and proving
infeasibility of that slice excludes only that one $d_0$ (or the $d=1$
classical scale), not general entanglement-assisted protocols. Similarly
imposing $Np=1$ (i.e. $\tau(H)=1/d=1$) forces $d=1$ and is invalid for the
unrestricted problem. The only WLOG normalizations are: (a) work in the
homogeneous cone $C$ and impose $p=1$ (valid because $p>0$ can be scaled);
or (b) prove the dual bound $D=0$ on the $t=1$ slice, which excludes $p>0$
uniformly. Both are equivalent (F2).

### 3.4 Numerical status of the as-built K-lift (honest distinction)

Lead's SCS diagnostic on the **as-built** $t=1$ K-lift (read-only,
`agents/qd-pod1/outputs/scs_probe.json` and `scs_candidate_raw_check.json`):
status `solved (inaccurate - reached time_limit_secs)` after 8828 iterations;
$p\approx0.020405447\approx1/49$ (classical $d=1$ scale); SCS
$q^Tx$ objective $-0.02040545$, dual objective $-0.02040296$ (i.e.
$D\approx+0.020405$); equality residual $0$; inequality violation $0$; min
block eigenvalue $-5.305954\times10^{-5}$.

Interpretation:
* This is **numerical evidence only** that the as-built K-lift admits a
  positive-$p$ pseudo-moment at $p\approx1/49$ (the minimum eigenvalue
  $-5.3\times10^{-5}$ is not exact PSD; it is an approximate point, not a
  proof of feasibility). If confirmed exactly, this would mean
  $P\cap\{p>0\}\ne\varnothing$, hence $C\cap\{p=1\}\ne\varnothing$, so the
  direct Farkas test **fails** for this K-lift: the lift cannot certify
  $\alpha^*\le10$.
* It is **not** a proof of $\alpha^*\ge11$ (no operator/POVM tuple), and it is
  **not** an exact primal witness of the relaxation either (exact PSD fails in
  the numerical point).
* No exact Farkas certificate exists (or can exist) for the as-built lift if
  this numerical indication is true; it is also not verified that the exact
  K-lift is infeasible. The distinction "feasible pseudo-moment at $p=1/49$
  excludes nothing; only a dual $D\le0$ (here $D=0$) or a Farkas certificate
  for $p=1$ would prove $\alpha^*\le10$" is the central semantic point.

---

## 4. (d) Symmetry reduction: averaging, linear surjection, and dual pullback

### 4.1 Averaging

Let $\Gamma$ be a finite symmetry group of the problem. For the full
degree-4 clique-localizer lift one takes at least
$\Gamma=S_m\times\operatorname{Aut}(G)$, where
$\operatorname{Aut}(G)=\operatorname{Aut}(C_7\boxtimes C_7)
=(D_{14}\times D_{14})\rtimes S_2$ (order $14\cdot14\cdot2=392$;
$D_7$-wreath-$S_2$), and $S_m$ permutes the messages. The model applies
only representative constraints (message 0 and square $Q_0$); after averaging
over $\Gamma$ this is WLOG because $S_m\times\operatorname{Aut}(G)$ acts
transitively on message–clique pairs (stabilizer $S_{m-1}\times D_4$, order
$8(m-1)!$; $|D_4|=8$). Sub-blocks use $S_{m-1}$- and $D_4$-isotypic
decompositions (prior notes).

Let $\rho:\Gamma\to GL(\mathbb R^n)$ be the induced linear action on moment
variables. The feasible set $P$ (and the homogeneous cone $C$) is convex and
$\Gamma$-invariant, and the objective $p$ is $\Gamma$-invariant. Then:

**Lemma 4 (symmetrization).** If $x\in P$, then
$\bar x:=\frac1{|\Gamma|}\sum_{g\in\Gamma}\rho(g)x\in P$ and
$p(\bar x)=p(x)$. If $p(x)>0$, then $p(\bar x)>0$; in fact after full
averaging $\bar x$ is invariant and $p(\bar x)=1/(49d)$ (F1). The same holds
in $C$ with $t$ unchanged (since $t$ is fixed/invariant). $\square$

Thus restricting to $\Gamma$-invariant variables loses no feasible point with
$p>0$ and no exclusion.

### 4.2 Exact reduced variables: linear maps and preservation conditions

Let $V:=\mathbb R^n$ and $V^\Gamma:=\operatorname{Fix}(\Gamma)$. Let
$\pi:V\to\mathbb R^r$ be the **orbit-coordinate map** (evaluation on the
chosen invariant orbit sums/basis of $V^\Gamma$). For an "exact" reduction we
require:

* **(R1) Surjectivity / parametrization.** $\pi$ is a linear surjection with
  a linear section $\iota:\mathbb R^r\to V$ such that
  $\pi\circ\iota=\mathrm{id}_{\mathbb R^r}$ and
  $\operatorname{ran}\iota=V^\Gamma$; $\ker\pi$ is the non-invariant part.
  The reduced coordinates are exactly the independent $\Gamma$-orbit
  variables (complex conjugate/Hermiticity pairs accounted for: self-conjugate
  orbits contribute 1 real variable, non-self-conjugate pairs 2; mis-counting
  breaks the equivalence).
* **(R2) Feasible-set preservation.** With $P_{\mathrm{red}}$ defined by the
  reduced constraints (symmetry-adapted blocks and reduced equalities),
  $$
  P\cap V^\Gamma=\iota(P_{\mathrm{red}}).
  $$
  For the *soundness* of an exclusion certificate only the inclusion
  $\pi(P)\subseteq P_{\mathrm{red}}$ (or: $\bar x\in P$ implies
  $\pi(\bar x)\in P_{\mathrm{red}}$) is needed; for *equivalence* of the
  reduced and full relaxations one also needs
  $\iota(x_{\mathrm{red}})\in P$ for every $x_{\mathrm{red}}\in P_{\mathrm{red}}$.
  This is verified by exact construction of the full moment/localizer blocks
  from reduced variables and full-vs-reduced spectrum validation (prior
  campaign used random full $540\times540$ reconstruction with eigenvalue
  error $\sim10^{-13}$; any final exact package must replace this float check
  by exact rational/algebraic identities or interval verification).
* **(R3) Objective.** $p=P_{\mathrm{red}}\circ\pi$ for a reduced linear
  functional $P_{\mathrm{red}}$ (since $p$ is invariant), so
  $p(x)=p_{\mathrm{red}}(\pi(x))$.
* **(R4) Dual nonnegativity and pullback.** A reduced dual certificate is
  data $(\tilde y,\tilde\lambda,\tilde Y_k\succeq0)$ satisfying the reduced
  stationarity and bound. It must **pull back explicitly** to full dual data:
  for each isotypic block the full block is a direct sum of $c_\rho$ copies
  (multiplicities: in the degree-4 K-lift, e.g. $S_{m-1}$-standard copies
  $9$, $E$-copies etc.; prior metadata `block_copies`); the full PSD block
  is obtained by congruence with the symmetry-adapted basis
  $Q$: $Y_{\mathrm{full}}=QY_{\mathrm{red}}Q^T$ (or the direct sum
  $\bigoplus_{\text{copies}}$), which preserves $Y_{\mathrm{full}}\succeq0$.
  The reduced dual objective/constant pairing must carry the multiplicity
  weights $c_\rho$ (if the reduced SDP stores only one copy of a repeated
  block, then $D_{\mathrm{full}}=\sum_\rho c_\rho
  \operatorname{Tr}(Y_{\mathrm{red},\rho}M^0_{\mathrm{red},\rho})+\dots$ and
  the stationarity coefficients must be weighted accordingly; otherwise the
  reduced identity is not the full trace identity). Reduced equality
  multipliers/eliminated pivots must also be reconstructed so that the full
  stationarity $A_{\mathrm{full}}^Tz_{\mathrm{full}}=e_p$ holds for every
  full variable (not only on the invariant subspace). If the reduced dual is
  obtained by averaging a full dual over $\Gamma$, the averaged full dual has
  the same $D$ because $b$ and $e_p$ are $\Gamma$-invariant; but the final
  package should still record the explicit full lift and verify it.

**Equality elimination (pivot substitution).** If equalities $Ex=0$ are
eliminated by exact RREF $x=N\tilde x$ (prior lead reduction: 27 pivots,
$n_{\mathrm{red}}=4378$ after also removing the 552 zero columns), then
$N:\mathbb R^{n_{\mathrm{red}}}\to\ker E$ is a linear isomorphism onto the
equality subspace. Primal feasibility is preserved exactly. For the dual, a
reduced certificate must be pulled back by reconstructing multipliers for the
eliminated equality rows: the full stationarity residual on the eliminated
coordinates is absorbed into $E^Ty$; equivalently verify
$E_{\mathrm{full}}^Ty_{\mathrm{full}}+\dots=e_p$ in full coordinates. Since
$y$ is free this is always possible when reduced stationarity holds, but it
must be done/verified explicitly (a reduced dual identity alone does not
display the full dual certificate).

**Adding/dropping constraints.** Adding the 552 exact zero rows (homogeneous)
or further homogeneous sum-rule equalities preserves soundness and keeps
$x=0$ feasible. Dropping the 23 rank-redundant inequality rows is exact only
if each dropped row is a nonnegative linear combination of retained rows
(or is implied by the PSD/equality constraints) over the exact field; a
numerical rank count is not enough for an exact proof. Moreover, the
averaging argument requires the *full* constraint set to be
$\Gamma$-invariant; if one drops rows, one must verify the retained set still
defines a $\Gamma$-invariant feasible set (or use the full 44-row set for the
averaging proof and the reduced exact system).

**If exactness/pullback is not established**, a reduced certificate proves
only that the reduced (possibly weaker/stronger) relaxation excludes m=11;
it does not by itself prove the full degree-4 clique-localizer bound. The
final package must include the explicit reconstruction map from reduced
variables back to the full degree-4 moment/localizer system and verify the
full dual identity there (CERTIFICATE_FORMAT.md requires this).

---

## 5. (e) Checklist for a final certificate package proving $\alpha^*(C_7^{\boxtimes2})\le10$

A package is a proof of $\alpha^*(C_7^{\boxtimes2})\le10$ only if it contains
all of the following (items marked † are essential for the semantic bridge
the prior `npa_degree4` schema did not check):

**A. Statement and definitions**
1. † Exact definition of $\alpha^*(G)$ in the ensemble form (E), the
   equivalence lemma with the POVM protocol, and the proof that a genuine
   m=11 protocol yields a feasible point with $p=1/(49d)>0$ (after
   symmetrization).
2. † Explicit logical implication: [relaxation has no feasible point with
   $p>0$] ⇒ no m=11 protocol ⇒ $\alpha^*(G)\le10$; and explicit statement
   that relaxation feasibility does NOT imply $\alpha^*\ge11$.
3. Statement of the known lower bound $\alpha^*(G)\ge\alpha(G)=10$ (Hales)
   and the literature bound $\alpha^*\le\vartheta(C_7)^2\approx11.0069\le11$
   (Beigi / prior reports) so that the conclusion is exactly
   $\alpha^*(C_7^{\boxtimes2})=10$.

**B. Exact full SDP data and soundness**
4. † Complete definition of the full degree-4 clique-localizer/NPA
   sub-relaxation at $m=11$: variables (orbits), all PSD blocks (with sizes
   and multiplicities), all equality rows, all inequality rows, objective or
   feasibility/normalization, with exact coefficients in a specified exact
   number field (rational, or e.g. $\mathbb Q(\sqrt2)/\mathbb Q(\zeta_7)$
   with exact arithmetic; if starting from float64 data, give rigorous
   rational rounding/interval error bounds proving the exact statement about
   the intended exact model).
5. † Proof that every constraint is a valid consequence of (E) (F2 list;
   explain the clique master block $K$, the squared localizers, zero-product
   and sum-rule rows); explicitly state that invalid constraints
   ($V_Q\preceq H$, $L_{R_Q}$, $\tau(HX)=\tau(X)$, projective/idempotent or
   $H=I/d$ assumptions) are NOT used; state that the lift is partial (a
   relaxation) so infeasibility is sound but feasibility is not a protocol.
6. Lists/counts and SHA-256 hashes of the equation/block/constant data, the
   variable ordering, and the full matrices; a machine-checkable manifest
   with all row labels; reconciliation of any zero-row/redundant-row
   preprocessing (exact rank over $\mathbb Q$, exact equivalence of
   redundant rows).
7. † Verification that $x=0$ is feasible for the as-built $t=1$ system (and
   that the only inhomogeneous constants are the `M2_triv` top-left 1 and
   `Np<=1` RHS 1), so the package chooses either Route A ($D=0$ dual bound
   on the $t=1$ slice) or Route B (Farkas for $C\cap\{p=1\}$), and states
   explicitly that a bare Farkas infeasibility of $P$ is impossible and that
   no single fixed $p_0$ or $Np=1$ normalization is used.

**C. Symmetry and reductions**
8. † Explicit group $\Gamma$, its action on variables, the orbit map $\pi$
   and section $\iota$ (with ranks, $\pi\circ\iota=\mathrm{id}$,
   $\operatorname{ran}\iota=V^\Gamma$), orbit counts including Hermiticity
   pairing; proof of the averaging lemma and invariance of objective and
   constraints.
9. † Exact block-diagonalization/reconstruction data (symmetry-adapted
   bases, multiplicities/copies, full-vs-reduced validation in exact
   arithmetic or interval bounds); verification that
   $\pi(P)\subseteq P_{\mathrm{red}}$ and (if equivalence is claimed)
   $\iota(P_{\mathrm{red}})\subseteq P$; exact equality-elimination map
   (RREF/pivot relations) and verification that eliminated equalities hold.
10. † Explicit dual pullback: reduced $(\tilde y,\tilde\lambda,\tilde Y_k)$
    → full $(y,\lambda,Y_k)$ including multiplicity weights $c_\rho$ and
    equality multipliers; exact verification of full stationarity $A^Tz=e_p$
    and $D=0$ in the full model (with hashes of the full data).

**D. Exact dual certificate**
11. † Explicit rational/algebraic objects $y$ (equality multipliers),
    $\lambda\ge0$ (inequality multipliers), and symmetric matrices
    $Y_k\succeq0$ for every PSD block (assembled into block-diagonal $Y\succeq0$),
    with exact numerators/denominators (or exact field elements).
12. † Exact proof of $Y_k\succeq0$ for each block: rational
    Cholesky/LDL^T factorization with nonnegative pivots, or an exact SOS /
    sum-of-principal-minors certificate, verified in exact arithmetic (not a
    float64 eigenvalue). Exact proof $\lambda\ge0$ (and free equality
    multipliers).
13. † Exact stationarity identity (S) for every variable (or exact
    $A^Tz=e_p$ in svec coordinates), and exact bound $D=b^Tz=0$ (Route A), or
    the equivalent normalized Farkas data with strict multiplier $\nu>0$
    (Route B); state the sign conventions, svec scaling ($\sqrt2$
    off-diagonal), realification/conjugation, and the exact identity (ID):
    $D-p(x)=\lambda^T(h-Gx)+\sum_k\operatorname{Tr}(Y_kM_k(x))\ge0$.
    A certificate with $D<0$ should be rejected as inconsistent with
    $x=0\in P$; a certificate with $D>0$ (e.g. $1/49$) is not an exclusion.
14. If constructed from a floating-point solver: an exact rationalization
    plus interval/perturbation accounting showing the exact certificate
    applies to the exact constraints (or the exact rational model itself is
    the stated proof object); CLARABEL logs may be attached only as locators.

**E. Independent verification and provenance**
15. A standalone deterministic verification script (pure exact arithmetic)
    that recomputes all identities, PSD factorizations, stationarity, bound,
    svec/multiplicity factors and the full-model pullback from the packaged
    data and exits nonzero on any failure; include tamper/negative tests
    (sign-flipped $Y$, wrong multiplicity, perturbed stationarity must fail).
16. Independent second implementation / verifier (Pod 5/6 exact rational
    PSD/Farkas verifier; or a Lean kernel check of the rational identity if
    available); no shared code with the producer; do not rely on SCS or
    solver status; Pod-6 manifest format fields must be met in addition to
    this semantic checklist.
17. Complete provenance: file list with SHA-256, exact command lines,
    environment (`CUDA_VISIBLE_DEVICES=""`, needed packages, pinned Python),
    captured stdout/exit codes, and an honest ledger of what is proved
    (conditional on exact data) vs numerically suggested vs assumed.
18. Explicit "does not prove" list: feasibility at $p>0$ (including
    $p\approx1/49$) does not prove $\alpha^*\ge11$; a numerical dual with
    $D>0$ or $D\approx1/49$ does not prove $\alpha^*\le10$; absence of a
    certificate does not prove either outcome; the Gap Lemma/strip route is
    separate and remains open.

---

## 6. Literature cross-check (from the repository's prior reports only)

The following is a conceptual cross-check using only the prior campaign
reports (no new web/literature search was performed by this worker):

* **Definition / hierarchy.** Prior notes (`npa_audit.md` §1;
  `proof_reconstruction.md` §2.2–2.3; `prior_art.md` (round 1 w09) and
  `prior_art_r2.md` (round 2 w09)) record the CLMW operator/ensemble
  formulation of $\alpha^*(G)$ (formulation confirmed by the lead from
  arXiv:1810.00744) and the standard inequalities
  $\alpha(G)\le\alpha_q(G)\le\alpha^*(G)\le\Theta^*(G)\le\vartheta(G)$,
  with $\alpha^*(G)\le\vartheta^-(G)$ (Schrijver variant). For
  $C_7^{\boxtimes2}$: $\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))\approx
  3.3176672073940954$, $\vartheta(C_7)^2\approx11.0069156990181$ (Beigi 2010,
  arXiv:1002.2488v2; Duan–Severini–Winter; Cubitt et al.), giving
  $10\le\alpha^*(C_7^{\boxtimes2})\le11$.
* **Classical/projective values.** Hales (1973) classical construction gives
  $\alpha(C_7^{\boxtimes2})=10$; Roberson / Mančinska–Roberson give the
  projective value $\alpha_q(C_7^{\boxtimes2})=10$. Prior notes emphasize
  $\alpha_q\le\alpha^*$ goes the wrong way for an upper bound: projective
  maximally-mixed results do not decide the general POVM/non-uniform-$H$
  problem.
* **NPA hierarchy.** Navascués–Pironio–Acín (2008, arXiv:0803.4290) standard
  tracial moment/localizing SDPs; the prior degree-2 relaxation collapses to
  $\vartheta(C_7)^2\approx11.0069$ (does not exclude m=11), degree-3 reaches
  392 parameters and no exclusion (SCS near-feasible positive-$p$ witness at
  $p=0.0005$, min block eigenvalue $-1.92\times10^{-9}$; no dual
  certificate), and degree-4 is the first level with genuinely new squared
  clique localizers $L_{A_i(Q)^2},L_{(H-A_i(Q))^2},L_{H^2}$ and $K_i(Q)$.
  Prior w09 reports no published degree-4 NPA calculation deciding
  $\alpha^*(C_7^{\boxtimes2})$ was located; the K-lift is a valid but
  partial degree-4 localizer subcone, not the full degree-4 moment matrix
  (full $k=4,m=11$ cyclic orbits 33,784, nonzero; w03/w01).
* **Prior-round semantics warnings.** Round-1/2 reports (w04, w09, ROUPER
  report §3.3) already state that the SDP maximizes $p$, that the
  `dual_receipt.threshold=11` margin is bookkeeping, that $x=0$ is feasible,
  and that a genuine exclusion requires $D\le0$ exactly (not $D<11$). This
  note derives those facts rigorously from the conic primal/dual pair and
  adds the homogeneous-cone $\Leftrightarrow$ normalized Farkas equivalence
  and the explicit $x=0$ verification on the w06 export.
* **Mergen claims.** The repository prior reports record an unreviewed
  author-site preprint claiming $\alpha^*(C_n^{\boxtimes2})\le(n^2-9)/4$
  (hence 10 for $n=7$) with no publicly accessible proof/definitions/code;
  it is treated as unverified conjecture, not as a proof or input here.

---

## 7. Ledger: proved vs assumed vs numerically supported

| Item | Status |
|---|---|
| Equivalence of operational POVM protocol and ensemble form (E) (Lemma 1) | proved (standard, recalled from prior notes) |
| F1: genuine protocol ⇒ averaged feasible point with $p=1/(49d)>0$ | proved |
| F2/F4: listed degree-4 clique-localizer constraints are valid consequences of (E); relaxation soundness one-way | proved (using prior constraint definitions; no invalid constraints) |
| $x=0$ feasible in the as-built w06 m=11 export; only two inhomogeneous constants | verified from stored data (`outputs/exported_m11_semantics_check.json`), exact arithmetic on stored 0/1 entries |
| Conic weak-duality identity (ID), sign rules, Lemma 2 (weak Farkas), Theorem 3 ($D=0$ dual ⇒ no protocol) | proved unconditionally |
| Homogeneous cone $C$ and equivalence $P\cap\{p>0\}\ne\varnothing\Leftrightarrow C\cap\{p=1\}\ne\varnothing$; Route A $\Leftrightarrow$ Route B | proved (elementary linear algebra/conic duality) |
| Converse: infeasible normalized system ⇒ separator/dual certificate exists | standard conic Farkas under closedness/Slater-type regularity; **not assumed** for the upper-bound implication |
| Symmetrization lemma (Lemma 4) and reduction requirements R1–R4 | proved (requirements are what the final package must verify) |
| Existence of an exact m=11 exclusion certificate for any degree-4 K-lift | **open**; none exists in Round-1 artifacts to date |
| SCS diagnostic $p\approx0.020405$, dual $\approx0.020405$, min eig $-5.3\times10^{-5}$ after 8828 iters | numerical only: suggests the as-built K-lift is feasible at $p\approx1/49$ (i.e. $C\cap\{p=1\}$ likely nonempty, Farkas test likely fails for this lift). Not a proof of feasibility (PSD violation), not a protocol, not a proof about $\alpha^*$ |
| $\alpha^*(C_7^{\boxtimes2})\in\{10,11\}$ | remains open; no bound movement from this note |

---

## 8. Files / reproduction

All paths relative to this agent directory
`runs/round1/pod1_quantum_upper/agents/qd-p1-w13/`.

* `SEMANTICS_PROOF.md` — this note.
* `scripts/farkas_conventions_check.py` — exact-rational (Fraction, plus
  Q(√2) only for the svec pairing identity) checks of the four sign
  conventions: nonnegative-cone Farkas infeasibility, PSD max-$p$ dual with
  $Y\succeq0$ ($A^Tz=e_p$, $D=b^Tz$), the $D=0$ exclusion toy with $x=0$
  feasible, and the svec identity $\operatorname{svec}(Z)^T
  \operatorname{svec}(M)=\operatorname{Tr}(ZM)$. Output:
  `outputs/farkas_conventions_check.json` (all passed).
* `scripts/check_exported_m11_semantics.py` — read-only check of the prior
  w06 m=11 full-K export: $b_{\mathrm{eq}}=0$, $b_{\mathrm{ineq}}\ge0$ with
  exactly one positive entry (`Np<=1`, value 1), constant PSD data nonzero
  only in `old:M2_triv` (single 1 at svec coordinate 0), $q=-e_p$, hence
  $x=0$ feasible and homogenization constants are exactly those two entries.
  Output: `outputs/exported_m11_semantics_check.json`.

Reproduce:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w13
"$PY" -B -W error scripts/farkas_conventions_check.py
"$PY" -B -W error scripts/check_exported_m11_semantics.py
```

No git, no installs, no protected paths; writes only under this agent
directory; no `__pycache__`/`.pyc` or binaries left.
