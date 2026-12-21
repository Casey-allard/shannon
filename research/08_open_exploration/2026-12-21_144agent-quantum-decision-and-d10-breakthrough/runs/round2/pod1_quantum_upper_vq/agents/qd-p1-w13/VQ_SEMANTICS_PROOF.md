# VQ_SEMANTICS_PROOF.md — Semantics of the $V_Q$-strengthened degree-4 clique-localizer SDP for $\alpha^*(C_7^{\boxtimes 2})\le 10$

| Field | Value |
| :--- | :--- |
| Agent | `qd-p1-w13` (Pod 1, Round 2 — $V_Q$-strengthened exact model) |
| Tree / task | `tree-a7e8c2de89848c9d` / `task-41` (Round-2 GO) |
| Campaign | `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/` |
| Round-2 write scope | only `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w13/` |
| Predecessor | `runs/round1/pod1_quantum_upper/agents/qd-p1-w13/SEMANTICS_PROOF.md` (definitions, conic pair, signs, max-$p$, symmetry, checklist) |
| Model interface | `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` (read-only input) |
| Status | mathematical proof note + exact read-only hash/semantics check of the VQ model; **no exact certificate, no solver claim** |

**Bottom line.**

1. **(i) $K_V$ is valid for every CLMW protocol.** For $H\succeq0$ (density) and
   $V_Q:=\sum_{i=0}^{m-1}B_i(Q_0)$, $B_i(Q_0)=\sum_{u\in Q_0}A_i^u$, both $H$
   and $V_Q$ are self-adjoint, and $K_V$ is the Gram matrix of the vectors
   $\{Hw\}\cup\{V_Qw\}$ ($w\in W=\operatorname{span}\{1\}\cup\{A_{j,x}\}$,
   $\dim W=540$ at $m=11$) under $\langle U,V\rangle_\tau=\tau(U^\dagger V)$;
   hence $K_V\succeq0$, equivalently $L_{(cH+dV_Q)^2}\succeq0$ for all real
   $c,d$. This uses no assumption on $\operatorname{rank}H$, commutativity,
   uniformity, or projectivity.
2. **(ii) $K_V$ is not implied by the prior message localizers $K_i(Q_0)$.**
   Summing the $m$ message blocks gives
   $\sum_i K_i=\begin{pmatrix}m L_{H^2}&L_{HV_Q}\\L_{V_QH}&L_{V_Q^2}\end{pmatrix}\succeq0$,
   whose Schur complement bounds $L_{V_Q^2}$ below by
   $\frac1m L_{V_QH}L_{H^2}^{-1}L_{HV_Q}$, while $K_V\succeq0$ gives the
   $m$-fold stronger bound $L_{V_Q^2}\succeq L_{V_QH}L_{H^2}^{-1}L_{HV_Q}$.
   A scalar $(1\times1)$ PSD-block family $L_{H^2}=1$, $L_{HB_i}=1$,
   $L_{B_i^2}=1$ satisfies every $K_i\succeq0$ (and the aggregation identities
   $L_{V_Q^2}=\sum_i L_{B_i^2}=m$, $L_{HV_Q}=m$) but has
   $K_V=\begin{pmatrix}1&m\\m&m\end{pmatrix}\not\succeq0$ for $m>1$; so the
   implication fails already at the level of $(2\!\times\!2)$-block PSD
   constraints. On the $S_m$-invariant slice the prior 10 exported
   `clique_K` blocks are the isotypic blocks of the representative
   $K_0(Q_0)$ (equivalently of $\frac1m\sum_iK_i$); $K_V$ is a genuinely new
   $S_m$-invariant block.
3. **(iii) $L_{V_Q^2}$ and $L_{(H-V_Q)^2}$ are compressions of $K_V$:**
   $L_{V_Q^2}=[0,I]K_V[0;I]^T$ and
   $L_{(H-V_Q)^2}=[I,-I]K_V[I;-I]^T$. Once $K_V\succeq0$ is imposed they add
   nothing. Conversely $L_{H^2}$, $L_{V_Q^2}$ and $L_{(H-V_Q)^2}$ do not
   imply $K_V$ (e.g. $A=D=1$, cross term $C=-2$ gives all three nonnegative
   while $K_V$ has negative determinant).
4. **(iv) Exclusion theorem.** Because every genuine m=11 protocol satisfies
   the VQ-strengthened exact system and has $p=1/(49d)>0$, an exact rational
   Farkas certificate for the homogeneous cone
   $C_{VQ}=\{(t,x):\mathcal B_{VQ}(t,x)\in K_{VQ}\}$ intersected with
   $\{p=1\}$ (equivalently an exact dual-feasible point for the $t=1$ slice
   with $A^Tz=e_p$ and $D=b^Tz=0$, since $x=0$ is feasible and forces
   $D\ge0$) proves $P_{VQ}\cap\{p>0\}=\varnothing$, hence no m=11 protocol and
   $\alpha^*(C_7^{\boxtimes2})\le10$ (with $\alpha^*\ge10$ classically, so
   equality 10). This remains unconditional weak duality / conic Farkas; no
   Slater or strong-duality assumption is needed for the implication.
   **As in Round 1, the as-built inhomogeneous $t=1$ VQ system still has
   $x=0$ feasible** (verified from the current model files:
   `outputs/vq_model_semantics_check.json`), so a bare Farkas certificate
   $A^Tz=0,b^Tz<0$ cannot exist; the Pod-6 rational Farkas system must encode
   the **homogenized** system with $t=\tau(1)$ a free variable and the
   normalization $p=1$ (then the Farkas multiplier $\nu$ on $p=1$ is strictly
   negative and the $t$-stationarity equation is exactly $D=0$).
5. **(v) Binding checklist.** §5 gives the exact dictionary between the Pod-6
   `rational_farkas` system and the full degree-4 $C_7^{\boxtimes2}$ model
   (variables/blocks/equations, $svec$ row-major vs column-major, realification,
   $C$-basis factors, orbit ordering, exact rational isotypic basis vs the
   float $\sqrt2,\sqrt{10}$ basis, the $T$ parameterization, and the
   homogenization/normalization), plus the list of what must be independently
   audited. Two concrete audit findings: (a) the initial VQ export had a
   **critical conic sign erratum** (`+R` rows instead of `-R`, enforcing the
   invalid constraint $K_V(x)\preceq0$); it was fixed at ~11:23 ET. The
   corrected interface SHA-256 is
   `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`, the
   corrected manifest `model/VQ_MODEL_SHA256.json` SHA-256 is
   `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`, and
   all 22 listed model file hashes were verified OK in
   `outputs/vq_model_semantics_check.json`. **The exported PSD rows must be
   $A=-R$ with slack $b-Ax=+R x=\operatorname{svec}(K_V(x))\succeq0$**; a
   loader with $A=+R$ and $b-Ax$ enforces the invalid $-K_V\succeq0$;
   (b) the exported arrays are float64 images of algebraic coefficients
   (factors $\sqrt2,\sqrt{10}$ in the D4/$S_m$-adapted basis), so an **exact
   rational basis rebuild** (Round-1 w03 Gaussian-integer isotypic basis) and
   its congruence relation must be exported, hash-bound and audited before
   any exact rational certificate can bind to the intended model.
6. **(vi) Honest numerical status.** All pre-erratum $+R$ runs are
   **WITHDRAWN** (they enforced the invalid $K_V\preceq0$): this includes
   the old $p\approx1.6974\times10^{-4}$ report, the reduced
   `scs_long1.json` ($p\approx3.888\times10^{-4}$) and the full
   `scs_longF1.json` ($p\approx1.846\times10^{-4}$) — the latter two were
   moved to `agents/qd-pod1/outputs/WITHDRAWN_prerratum/`. The **only valid
   corrected-sign run** at wrap-up is `scs_corrF1.json` (full
   4957 variables + 749 eq, 2,001 iterations / 944 s, status
   `solved (inaccurate - reached time_limit_secs)`): $p\approx0.02040740$
   ($\approx1/49$, the classical $d=1$ scale), dual upper bound
   $\approx+0.02040739$, equality residual $1.54\times10^{-8}$, inequality
   violation $5.29\times10^{-9}$, min PSD eigenvalue
   $-6.72\times10^{-5}$ (negative mostly in old blocks; VQ block spectra are
   near nonnegative in this trajectory). It is **diagnostic only** (not
   converged, PSD violation nonzero, no exact prime/dual witness); it does
   **not** show any numerical tightening from $K_V$ in the valid model and
   does not prove infeasibility or feasibility. No exact certificate exists;
   whether the valid VQ-strengthened relaxation excludes m=11 is **open**,
   and $\alpha^*(C_7^{\boxtimes2})\in\{10,11\}$ is unchanged.

---

## 0. Recap of the Round-1 semantics (unchanged)

The CLMW entanglement-assisted independence number $\alpha^*(G)$ is the
largest $m$ such that there exist a finite dimension $d$ and operators
$H,A_i^u\in M_d(\mathbb C)$ with $H\succeq0$, $\operatorname{Tr}H=1$,
$A_i^u\succeq0$, $\sum_{u\in V}A_i^u=H$ for all $i$, and
$A_i^uA_j^v=0$ for all $i\ne j$ and $u\simeq_G v$ (ensemble form (E),
equivalent to the operational POVM protocol). With $\tau(X)=\operatorname{Tr}(X)/d$,
a genuine $m$-protocol has, after $S_m\times\operatorname{Aut}(C_7^{\boxtimes2})$
averaging, $p:=\tau(A_i^u)=1/(49d)>0$.

Round 1 proved (see `SEMANTICS_PROOF.md`):
* Every genuine protocol satisfies the degree-4 tracial moment/localizer
  constraints (Gram PSD, zero-product, sum-rule equalities, scalar
  inequalities, and the master blocks
  $K_i(Q)=\begin{pmatrix}L_{H^2}&L_{HB_i}\\L_{B_iH}&L_{B_i^2}\end{pmatrix}=L_{(cH+dB_i)^2}\succeq0$).
* Write the primal in conic form $\min q^Tx$ s.t. $Ax+s=b,\ s\in K$
  ($K=\{0\}^{m_0}\times\mathbb R_+^{m_+}\times\prod_k\operatorname{svec}(S_+^{d_k})$),
  dual $\max -b^Tz$ s.t. $A^Tz+q=0$, $z\in K$; for $q=-e_p$ (max $p$) and
  dual data $(y,\lambda,Y_k\succeq0)$ with stationarity (S) below, one has
  the exact identity (ID):
  $$
  e_p=E^Ty+G^T\lambda-\sum_k\mathcal A_k^*(Y_k),\qquad
  D:=y^Tf+\lambda^Th+\sum_k\operatorname{Tr}(Y_kM_k^0),\qquad
  D-p(x)=\lambda^T(h-Gx)+\sum_k\operatorname{Tr}(Y_kM_k(x))\ge0.
  $$
* Since $x=0$ is feasible in the as-built $t=1$ slice ($b_{\mathrm{eq}}=0$,
  $b_{\mathrm{ineq}}\ge0$, constant PSD block only $\operatorname{diag}(1,0,\dots,0)$
  in `old:M2_triv`, $q=-e_p$), any $D$ satisfies $D\ge0$; an exclusion
  certificate must have **$D=0$ exactly** (not $D>0$, not $D=1/49$).
* Homogenizing with $t=\tau(1)$ (replace the only two inhomogeneous constants
  by $t$) gives the cone $C=\{(t,x):\mathcal B(t,x)=t\,b-Ax\in K\}$; its
  $t=1$ slice is the as-built feasible set $P$, and
  $P\cap\{p>0\}\ne\varnothing\iff C\cap\{p=1\}\ne\varnothing$. A Farkas
  separator $(z,\nu)$ with $z\in K$, $\nu>0$, $\mathcal B^Tz+\nu e_p=0$
  divides to $z'=z/\nu$ with $A^Tz'=e_p$, $b^Tz'=0$, i.e. the $D=0$ dual
  bound.
* Symmetry reduction: finite-group averaging, exact linear surjection $\pi$
  with section $\iota$, feasible-set preservation, and explicit dual pullback
  with multiplicity/copy weights.

The present note extends this to the $V_Q$-strengthened model.

---

## 1. (i) $K_V$ is a valid Gram localizer for every CLMW protocol

### 1.1 Definition

Fix the representative $2\times2$ clique
$Q_0=\{(0,0),(0,1),(1,0),(1,1)\}\subset\mathbb Z_7^2$ (a maximal
$4$-clique of $G=C_7^{\boxtimes2}$). For message $i\in\{0,\dots,m-1\}$ put
$$
B_i(Q_0):=\sum_{u\in Q_0}A_i^u,\qquad V_Q:=V_{Q_0}:=\sum_{i=0}^{m-1}B_i(Q_0).
$$
Both $B_i(Q_0)\succeq0$ and $V_Q\succeq0$ are self-adjoint; $H$ is
self-adjoint ($H\succeq0$). Let
$W:=\operatorname{span}\{1\}\cup\{A_{j,x}:j\in[m],\ x\in\mathbb Z_7^2\}$,
$\dim W=1+49m=540$ at $m=11$. Define the $2|W|\times2|W|$ Hermitian block
matrix
$$
K_V:=\begin{pmatrix}
L_{H^2} & L_{H V_Q}\\
L_{V_Q H} & L_{V_Q^2}
\end{pmatrix},\qquad
L_{XY}[w,w']:=\tau(w^\dagger X Y w')\quad(w,w'\in W).
$$

### 1.2 Theorem (validity)

**Theorem 1.** For every CLMW protocol (E) (any finite $d$, general POVMs,
non-uniform $H$), $K_V\succeq0$. Equivalently,
$L_{(cH+dV_Q)^2}\succeq0$ for all real $c,d$.

*Proof.* Consider the vector space $M_d(\mathbb C)$ with the positive
semidefinite inner product $\langle U,V\rangle_\tau:=\tau(U^\dagger V)
=\operatorname{Tr}(U^\dagger V)/d$. For each $w\in W$ define the two vectors
$\xi_w:=Hw$ and $\eta_w:=V_Qw$ in $M_d(\mathbb C)$. Then
$$
\langle \xi_w,\xi_{w'}\rangle_\tau
=\tau((Hw)^\dagger(Hw'))=\tau(w^\dagger H^\dagger H w')
=\tau(w^\dagger H^2 w')=(L_{H^2})_{w,w'},
$$
because $H^\dagger=H$;
$$
\langle \xi_w,\eta_{w'}\rangle_\tau
=\tau(w^\dagger H^\dagger V_Q w')=\tau(w^\dagger H V_Q w')
=(L_{HV_Q})_{w,w'},
$$
and
$$
\langle \eta_w,\eta_{w'}\rangle_\tau
=\tau(w^\dagger V_Q^\dagger V_Q w')=\tau(w^\dagger V_Q^2 w')
=(L_{V_Q^2})_{w,w'}.
$$
The block matrix of all pairwise inner products of the $2|W|$ vectors
$\{\xi_w\}_{w\in W}\cup\{\eta_w\}_{w\in W}$ is therefore exactly $K_V$.
For any complex coefficient vector $(c_w,d_w)_{w\in W}$,
$$
\sum_{w,w'}\big(c_w^*c_{w'}\langle\xi_w,\xi_{w'}\rangle
+c_w^*d_{w'}\langle\xi_w,\eta_{w'}\rangle
+d_w^*c_{w'}\langle\eta_w,\xi_{w'}\rangle
+d_w^*d_{w'}\langle\eta_w,\eta_{w'}\rangle\big)
=\Big\langle\sum_w(c_w\xi_w+d_w\eta_w),\ \sum_w(c_w\xi_w+d_w\eta_w)\Big\rangle_\tau\ge0.
$$
(The inner product is positive semidefinite: $\tau(U^\dagger U)=\operatorname{Tr}(U^\dagger U)/d\ge0$;
note the matrix of the inner product is Hermitian because
$\langle\eta_w,\xi_{w'}\rangle=\overline{\langle\xi_{w'},\eta_w\rangle}$.)
Hence $K_V\succeq0$. Note this uses only $H^\dagger=H$ and
$V_Q^\dagger=V_Q$; it does **not** require $H$ and $V_Q$ to commute, nor
$HV_Q$ to be self-adjoint, nor $V_Q\preceq H$.

For the equivalent form, let $c,d\in\mathbb R$. The operator
$P:=cH+dV_Q$ is Hermitian, hence $P^2=P^\dagger P\succeq0$. Therefore
$L_{P^2}\succeq0$ (it is the Gram matrix of $\{Pw\}$), and by linearity of
$L_{XY}$ in $(X,Y)$,
$$
L_{P^2}=c^2L_{H^2}+cd\,L_{HV_Q}+dc\,L_{V_QH}+d^2L_{V_Q^2}
=\begin{pmatrix}cI&dI\end{pmatrix}K_V\begin{pmatrix}cI\\dI\end{pmatrix}.
$$
Hence $K_V\succeq0\iff L_{(cH+dV_Q)^2}\succeq0\ \forall c,d\in\mathbb R$.
$\square$

### 1.3 Elementary consequences and the concrete block realization

* **Orthogonality of $B_i(Q_0)$.** For $u,v\in Q_0$, every pair is
  confusable ($u\simeq_G v$: the $2\times2$ square is a clique), so for
  $i\ne j$ and all $u,v\in Q_0$, $A_i^uA_j^v=0$. Summing,
  $B_i(Q_0)B_j(Q_0)=0$ for $i\ne j$. Since the $B_i(Q_0)$ are Hermitian PSD
  with pairwise orthogonal ranges,
  $$
  V_Q^2=\sum_{i=0}^{m-1}B_i(Q_0)^2 .
  $$
  (Thus $L_{V_Q^2}=\sum_i L_{B_i(Q_0)^2}$; this identity is used in §2.)
* **Degree of the moments.** With $w,w'\in W$ of degree $\le1$ and
  $H=\sum_uA_i^u$, the entries of $L_{H^2}$, $L_{HV_Q}$, $L_{V_QH}$,
  $L_{V_Q^2}$ are at most degree-4 moments. Concretely (matching
  `VQ_MODEL_INTERFACE.md` §3):
  * $HH=L_{H^2}$: identical to the K-block $HH$ (old 392 + $X$ 20);
  * $HA=L_{H V_Q}$: old part uses $\tau(HV_Q)=m\,c_{HA}$ and
    $\tau(HV_QA_{j,v})=c_{HA1}^{\rm rel}[0,v]+(m-1)c_{HA1}^{\rm rel}[1,v]$
    (independent of message $j$), $\tau(A_{j,v}HV_Q)
    =c_{AH1}^{\rm rel}[0,v]+(m-1)c_{AH1}^{\rm rel}[1,v]$; the new part is
    the $T$-moment matrix
    $T_V[s,t]=\sum_i\tau(A_s H B_i(Q_0)A_t)$;
  * $AA=L_{V_Q^2}$: old part uses $\tau(V_Q^2)=m\,c_{A2}$ and
    $\tau(V_Q^2A_{j,v})=c_{AA1}^{\rm rel}[0,v]+(m-1)c_{AA1}^{\rm rel}[1,v]$;
    the new part is $E_V[s,t]=\sum_i\tau(A_sB_i(Q_0)^2A_t)$;
  * message counting for $T_V,E_V$ (site pair $s,t$, vertex-pair orbit
    $vp$): if $\operatorname{msg}(s)=\operatorname{msg}(t)$ the value is
    $\mathrm{val}[0,vp]+(m-1)\mathrm{val}[3,vp]$; otherwise
    $\mathrm{val}[1,vp]+\mathrm{val}[2,vp]+(m-2)\mathrm{val}[4,vp]$, with
    categories 0 = both centre, 1 = (centre,other), 2 = (other,centre),
    3 = (other,other same message), 4 = (other,other different message).
* **Symmetry and sizes.** $V_Q$ is invariant under $S_m$ (all messages,
  since $V_Q=\sum_iB_i$) and under the stabilizer $D_4(Q_0)$ of the square
  setwise; $K_V$ commutes with $H_0=S_{m-1}\times D_4(Q_0)$ (the
  representative message is 0 and the others are permuted by $S_{m-1}$).
  Restricted to the same D4-adapted $H_0$-isotypic bases as the $K_i$
  blocks, $K_V$ block-diagonalizes into 10 realified blocks of dimensions
  ```
  VQ:A1_triv 84, VQ:A1_std 40, VQ:A2_triv 24, VQ:A2_std 12,
  VQ:B1_triv 48, VQ:B1_std 24, VQ:B2_triv 48, VQ:B2_std 24,
  VQ:E_triv 96, VQ:E_std 48
  ```
  (sum of svec rows $13{,}552$). Multiplicities (from the prior K metadata,
  same stabilizer): $[1,9,1,9,1,9,1,9,2,18]$; the weighted real dimension
  $\sum c_\rho n_{\mathrm{real},\rho}=84+9\cdot40+24+9\cdot12+48+9\cdot24
  +48+9\cdot24+2\cdot96+18\cdot48=2160=2\cdot1080$, matching the full
  realified $K_V$ size $2\cdot(2\cdot540)=2160$ in the earlier convention.
* **Not used anywhere:** $V_Q\preceq H$, $L_{R_Q}$ for $R_Q=H-V_Q$,
  $H=I/d$, projectivity, commutation of $H,V_Q$, $\tau(HX)=\tau(X)$.
  ($V_Q\preceq H$ is false in general: prior `w06` m=2 full-protocol
  counterexample. $H-V_Q$ is Hermitian but indefinite; only its square
  localizer is valid, §3.)
* **Soundness of adding $K_V$.** Every genuine protocol satisfies all prior
  constraints plus $K_V\succeq0$; hence the strengthened relaxation is still
  a valid outer relaxation: infeasibility (no $p>0$ point) remains sound for
  $\alpha^*\le10$.

### 1.4 Critical conic sign convention for the exported VQ blocks (erratum)

The valid mathematical constraint is
$$
K_V(x)\succeq0\qquad\text{(i.e. }s_k:=\operatorname{svec}(K_V(x))\in
\operatorname{svec}(S_+^{d_k})\text{ for each of the 10 VQ blocks).}
$$
In the conic standard form $Ax+s=b$, $s\in K$ (zero cone, nonnegative
orthant, PSD triangle cones), the exported PSD rows store
$$
A_{\mathrm{PSD}}=-R,\qquad R\,x=\operatorname{svec}(K_V(x)),\qquad
b_{\mathrm{PSD}}=\operatorname{svec}(K_V^0),
$$
so that the slack is
$$
s=b-Ax=(b_{\mathrm{PSD}})-(-R)x=b_{\mathrm{PSD}}+Rx
=\operatorname{svec}(K_V(x))\succeq0.
$$
For the 10 VQ blocks $K_V^0=0$ (verified: all 13,552 VQ entries of the
constant vector `VQ_full_bpsd.npy` are zero), so
$s_{\mathrm{VQ}}=R_{\mathrm{VQ}}x=\operatorname{svec}(K_V(x))$; for the
whole model, $b_{\mathrm{PSD}}$ is nonzero only at index 3444
(`old:M2_triv` top-left $=1$).

**Erratum.** The first VQ export (≈11:11 ET) stored $A=+R$ for the VQ rows.
Under $Ax+s=b$ that gives slack $s=b-Ax=-R x=-\operatorname{svec}(K_V(x))$,
which enforces the **invalid** constraint $-K_V(x)\succeq0$ (equivalently
$K_V(x)\preceq0$). This was found independently by qd-pod4/qd-pod2 and fixed
at ≈11:23 ET: all four VQ-containing `Apsd` exports now store $-R$ for the
13,552 VQ rows, verified by the interface as
`b-Ax = +svec(K_V(x))` (maxdiff 0). The superseded pre-erratum hashes are
rowmajor `d31132f7…`, colmajor `e856cdd3…`, red4208 colmajor `ff7e1246…`;
the corrected hashes are rowmajor
`51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`,
colmajor `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9`,
red4208 rowmajor `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`,
red4208 colmajor `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724`
(authoritative list: `model/VQ_MODEL_SHA256.json`, SHA-256
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`; all
verified by our `scripts/check_vq_model_semantics.py`).

**Consequence for certificates/audits.** Any run or dual certificate
computed from a $+R$ export is not a certificate for the valid model; in
particular the Round-1 `scs_vq_probe.py` run on the invalid
$K_V(x)\preceq0$ model (reported $p\approx1.70\times10^{-4}$) is
**WITHDRAWN** and is not evidence for the valid strengthened model. A
loader using `A=+R, s=b+Ax` may equivalently flip the VQ rows (or adapt the
convention consistently), but the same convention must be used in every
block, equality, inequality and dual sign; do not mix. The audit must verify
on disk that the VQ tail rows of the relevant array equal $-R$ (not $+R$)
and that `b_psd - A_psd x = +svec(K_V(x))` for a random rational test
vector $x$ (for instance compare with a direct small-$m$ Gram build).

---

## 2. (ii) $K_V$ is not implied by the prior message localizers $K_i$

### 2.1 The Schur-complement factor $m$

For a message $i$, the prior master block is
$$
K_i(Q_0)=\begin{pmatrix}L_{H^2}&L_{HB_i}\\L_{B_iH}&L_{B_i^2}\end{pmatrix}\succeq0,
\qquad B_i:=B_i(Q_0).
$$
Summing over $i$ and using $L$ linearity in the second operator,
$$
\sum_{i=0}^{m-1}K_i(Q_0)
=\begin{pmatrix}
m\,L_{H^2} & \sum_iL_{HB_i}\\
\sum_iL_{B_iH} & \sum_iL_{B_i^2}
\end{pmatrix}
=\begin{pmatrix}
m\,L_{H^2} & L_{HV_Q}\\
L_{V_QH} & L_{V_Q^2}
\end{pmatrix}=:S_m\succeq0,
$$
where the bottom-right equality uses $V_Q^2=\sum_iB_i^2$ (§1.3). Suppose
$L_{H^2}\succ0$. The Schur complement of $S_m$ yields
$$
L_{V_Q^2}-\frac1m L_{V_QH}L_{H^2}^{-1}L_{HV_Q}\succeq0
\quad\Longleftrightarrow\quad
L_{V_Q^2}\succeq\frac1m L_{V_QH}L_{H^2}^{-1}L_{HV_Q}. \tag{SC-old}
$$
The Schur complement of $K_V\succeq0$ (with the same top-left $L_{H^2}$)
yields
$$
L_{V_Q^2}-\,L_{V_QH}L_{H^2}^{-1}L_{HV_Q}\succeq0
\quad\Longleftrightarrow\quad
L_{V_Q^2}\succeq L_{V_QH}L_{H^2}^{-1}L_{HV_Q}. \tag{SC-VQ}
$$
For $m>1$ and $L_{HV_Q}\ne0$, (SC-VQ) is strictly stronger than (SC-old) by
the factor $m$ (the RHS matrix is $m$ times larger in Loewner order). Also
note the difference between $K_V$ and $S_m$: $K_V$ has top-left $L_{H^2}$
(not $m L_{H^2}$), whereas $S_m$ has top-left $m L_{H^2}$; they are not
congruent for $m>1$ (a congruence rescaling the first block by $\sqrt m$
would turn $K_V$ into $\begin{pmatrix}mL_{H^2}&\sqrt m L_{HV_Q}\\
\sqrt m L_{V_QH}&L_{V_Q^2}\end{pmatrix}$, not $S_m$). So the Schur
comparison is the correct and sharp way to see the factor $m$.

### 2.2 Strict non-implication: a scalar block counterexample

The implication "$K_i\succeq0\ \forall i$ (plus the aggregation identities
used to define $V_Q$) $\Rightarrow K_V\succeq0$" is false. Work with $1\times1$
matrices (a single isotypic/word direction; this is a legitimate scalar
instance of the $(2\times2)$-block inequalities). Let $m\ge2$ and set
$$
L_{H^2}=1,\qquad L_{HB_i}=L_{B_iH}=1\quad(0\le i<m),\qquad L_{B_i^2}=1.
$$
Then every $K_i=\begin{pmatrix}1&1\\1&1\end{pmatrix}\succeq0$ (rank 1,
determinant $0$), and the aggregation identities hold:
$L_{HV_Q}=\sum_iL_{HB_i}=m$,
$L_{V_Q^2}=\sum_iL_{B_i^2}=m$. The summed block is
$S_m=\begin{pmatrix}m&m\\m&m\end{pmatrix}\succeq0$, and (SC-old) is tight:
$m\ge\frac1m m^2=m$. But
$$
K_V=\begin{pmatrix}1&m\\m&m\end{pmatrix},
\qquad
\det K_V=m-m^2=m(1-m)<0\quad\text{for }m>1,
$$
so $K_V\not\succeq0$. This family is $S_m$-invariant ($C_i=1$, $D_i=1$ for
all $i$), so even imposing full message symmetry and all $m$ blocks $K_i$
does not imply $K_V$. Therefore the VQ constraint is a genuine new
semidefinite inequality on the block data, not a consequence of the prior
$K_i$ family.

**Remark on "ten $K_i$ blocks".** The prior exported model has 10
`clique_K:*` blocks, which are the $H_0$-isotypic blocks of the single
representative $K_0(Q_0)$ (message 0), not ten separate message blocks.
On the $S_m$-invariant slice all message blocks $K_i(Q_0)$ are unitarily
equivalent (by message permutations); the $S_m$-invariant combination is
$\sum_iK_i$ above. Hence both statements are covered:
* all $m$ message blocks $K_i(Q_0)\succeq0$ $\;\Leftrightarrow\;$ the
  representative $K_0(Q_0)\succeq0$ on the $S_m$-invariant slice, and imply
  only (SC-old)*;
* the 10 exported `clique_K` blocks are the isotypic blocks of
  $K_0(Q_0)$, i.e. the same prior constraint;
* the new 10 `VQ` blocks are the isotypic blocks of the *different*
  $S_m$-invariant block $K_V$, which is not implied.

**Numerical corroboration (not proof of the non-implication, which is
algebraic above).** The interface reports that at the Round-1 SCS candidate
the prior representative block has min eigenvalue
$-1.6186\times10^{-17}$ (numerically PSD) while the full $1080\times1080$
$K_V(x)$ has min eigenvalue $-0.042622297525739636$, matching the union of
the 10 reduced VQ blocks to machine precision. Thus adding $K_V$ removes a
direction that was numerically feasible for the prior relaxation.

---

## 3. (iii) $L_{V_Q^2}$ and $L_{(H-V_Q)^2}$ are compressions of $K_V$

Let $K_V=\begin{pmatrix}A&C\\C^\dagger&D\end{pmatrix}$ with
$A=L_{H^2}$, $C=L_{HV_Q}$, $C^\dagger=L_{V_QH}$, $D=L_{V_Q^2}$.

* **Bottom-right compression.** With $E_2=\begin{pmatrix}0\\I\end{pmatrix}$,
  $E_2^\dagger K_VE_2=D=L_{V_Q^2}$. Hence $K_V\succeq0\Rightarrow
  L_{V_Q^2}\succeq0$. (Also $L_{V_Q^2}=\sum_iL_{B_i(Q_0)^2}$ by §1.3; in
  the invariant basis it is $m$ times the old block $AA=L_{B_0(Q_0)^2}$.)
* **Squared-remainder compression.** With
  $E_1=\begin{pmatrix}I\\-I\end{pmatrix}$,
  $$
  E_1^\dagger K_VE_1=A-C-C^\dagger+D
  =L_{H^2}-L_{HV_Q}-L_{V_QH}+L_{V_Q^2}
  =L_{(H-V_Q)^2}\succeq0,
  $$
  because $H-V_Q$ is Hermitian and $L_{XY}$ is bilinear in $(X,Y)$.
  (Note $H-V_Q$ need not be PSD; its square is PSD since it is Hermitian.)
* **Top-left compression.** $L_{H^2}=[I,0]K_V[I;0]^T$.
* **They add nothing once $K_V$ is imposed**, since compressions of a PSD
  matrix are PSD. Conversely, the three scalar compressions
  $L_{H^2}$, $L_{V_Q^2}$, $L_{(H-V_Q)^2}$ do **not** imply $K_V$: for
  scalars $A=D=1$, $C=\bar C=-2$ (so $K_V=\begin{pmatrix}1&-2\\-2&1\end{pmatrix}$)
  one has $A=1\ge0$, $D=1\ge0$, $A-C-\bar C+D=1+4+1=6\ge0$, but
  $\det K_V=1-4=-3<0$. Thus $K_V$ is the full two-sided localizer; the
  individual squared localizers are only its extreme direction/compression
  consequences.

---

## 4. (iv) Exclusion theorem for the strengthened exact system

### 4.1 The VQ-strengthened exact system

At $m=11$ write the full VQ model in variables $x\in\mathbb R^{n}$,
$n=4957$ (ordering `old 0..391`, `X 392..411`, `E 412..1874`,
`T 1875..4956`; see `VQ_MODEL_INTERFACE.md` §4):
$$
E x=0,\qquad Gx\le h,\qquad
M_k^{\mathrm{VQ}}(x):=M_k^0+\sum_{j=1}^n x_jM_k^j\succeq0
\quad(k=1,\dots,32), \tag{P$_{\rm VQ}$}
$$
where the 32 PSD blocks are the 22 prior blocks (`old:*` 12 +
`clique_K:*` 10) followed by the 10 new `VQ:*` blocks; total svec rows
$19{,}496+13{,}552=33{,}048$; $E$ is 749 independent equality rows (selected
from 793 valid rows = 53 old + 552 zero-variable + 188 sum rules; exact rank
749), with all RHS zero; the 44 inequalities have $h$ nonzero only at
`Np<=1` ($h=1$); the only nonzero constant PSD part is
`old:M2_triv`$=\operatorname{diag}(1,0,\dots,0)$; $q=-e_p$ (max $p$).
Equivalently, using the exact equality-eliminated parameterization
$x=Nz$, $N\in\mathbb Q^{4957\times4208}$ (current float image
`VQ_T_4208_float.npz`, common denominators 1,2,4,8; $A_{\rm eq793}N=0$
exactly, verified), one obtains the reduced system in $z\in\mathbb R^{4208}$
with 32 reduced PSD blocks and 44 reduced inequalities.

### 4.2 Theorem (VQ exclusion)

**Theorem 2.** Suppose there exist exact rational (or exact algebraic)
multipliers
$y\in\mathbb Q^{m_0}$ (equality rows), $\lambda\in\mathbb Q_+^{m_+}$
(inequality rows), and symmetric matrices $Y_k\in\mathbb Q^{d_k\times d_k}$
for $k=1,\dots,32$ satisfying:
1. $Y_k\succeq0$ for all $k$ (exactly, e.g. rational LDL$^T$/Cholesky/SOS),
   $\lambda\ge0$;
2. stationarity
   $$
   e_p=E^Ty+G^T\lambda-\sum_{k=1}^{32}\mathcal A_k^*(Y_k)
   \qquad(\mathcal A_k^*(Y_k)_j=\operatorname{Tr}(Y_kM_k^j)); \tag{S$_{\rm VQ}$}
   $$
3. the exact bound
   $$
   D:=y^Tf+\lambda^Th+\sum_{k=1}^{32}\operatorname{Tr}(Y_kM_k^0)=0. \tag{D$_{\rm VQ}$}
   $$
Then every $x\in P_{\mathrm{VQ}}$ satisfies $p(x)\le0$. In particular no
genuine m=11 CLMW protocol exists and $\alpha^*(C_7^{\boxtimes2})\le10$.

Equivalently, in homogeneous-cone language: with
$\mathcal B_{\mathrm{VQ}}(t,x):=t\,b-A_{\mathrm{VQ}}x$,
$C_{\mathrm{VQ}}:=\{(t,x):\mathcal B_{\mathrm{VQ}}(t,x)\in K_{\mathrm{VQ}}\}$,
the same data (with $z=(y,\lambda,\operatorname{svec}(Y))$) is a Farkas
certificate for $C_{\mathrm{VQ}}\cap\{p=1\}=\varnothing$: the pair
$(z,\nu)$ with $\nu>0$ (or $\nu<0$ depending on the sign of the
normalization row) satisfies the augmented stationarity; dividing by the
strict multiplier gives (S$_{\rm VQ}$), (D$_{\rm VQ}$). Conversely any
Route-A certificate (S$_{\rm VQ}$)+(D$_{\rm VQ}$) gives such a Farkas
certificate.

*Proof.* The exact identity (ID) of Round 1, now with the sum over all 32
blocks, gives for every $x\in P_{\mathrm{VQ}}$
$$
D-p(x)=\lambda^T(h-Gx)+\sum_{k=1}^{32}\operatorname{Tr}\!\big(Y_kM_k^{\mathrm{VQ}}(x)\big)\ge0.
$$
With $D=0$ this gives $p(x)\le0$. Every genuine m=11 protocol yields, after
symmetrization, a point $x\in P_{\mathrm{VQ}}$ (soundness of the prior
constraints + Theorem 1 for the 10 new blocks) with $p(x)=1/(49d)>0$, a
contradiction. Hence no m=11 protocol exists. Since
$\alpha^*(G)\ge\alpha(G)=10$ (Hales), $\alpha^*(G)=10$. $\square$

**Unconditional vs assumed.** The implication
"(S$_{\rm VQ}$)+(D$_{\rm VQ}$)+$Y_k\succeq0$+$\lambda\ge0$ ⇒ no m=11
protocol" uses only weak duality and the validity of every constraint; it
requires no Slater condition, no strict feasibility, no strong duality and
no solver trust. The converse ("if no $p>0$ point exists then such an exact
certificate exists") is a conic alternative under the usual regularity
(closedness of the image cone or a Slater-type condition); it is not
assumed for the upper-bound implication. Note again that because $x=0$ is
feasible in the $t=1$ slice, $D<0$ is impossible there ($0=p(0)\le D$), so
the $t=1$ form of the certificate is exactly $D=0$ (i.e. $D\le0$ with
equality forced); $D=1/49$ excludes nothing.

**Why the exact rational requirement is substantive.** The exclusion
theorem is a statement about the exact model. A float SDP solution or a
float-rounded dual is not a proof; the final certificate must be exact over
$\mathbb Q$ (or a specified exact algebraic field with exact arithmetic)
for the exact rational rebuild of the model in the rational isotypic basis
(§5), with the congruence to the full degree-4 model proven. If a float
model is used as the target, exact rational rounding error/interval bounds
must be given, as in Round 1.

**Reduced certificate.** A certificate for the reduced $4208$-variable
system ($z$, reduced blocks/inequalities) is sufficient **only after**
explicit pullback to the full $4957$-variable system: x=Nz with the exact
rational $N$, the dual multipliers for the eliminated equalities
reconstructed, and the full stationarity (S$_{\rm VQ}$) and $D=0$ verified
in full coordinates (including multiplicity weights of the symmetry
reduction). The Pod-6 format's `reconstruction.map` is precisely meant to
provide this full multiplier vector; the verifier checks the full system,
not the reduced derivation.

---

## 5. (v) Binding checklist: Pod-6 `rational_farkas` system ↔ full degree-4 $C_7^{\boxtimes2}$ model

The Pod-6 verifier (`checks/verify_rational_farkas.py` v1.0.1,
`RATIONAL_FARKAS_FORMAT.md`) certifies a manifest-supplied exact rational
system. It does **not** know that the supplied system is the
$C_7^{\boxtimes2}$ degree-4 moment/localizer model. The following is the
required binding.

### 5.1 What the Pod-6 format checks

A Pod-6 system has PSD block variables $X_b$ ($b$ in blocks, size $n_b$),
free scalar variables $z_v$ ($v$ in `free_variables`), and $L$ equations
$$
\sum_b\langle C_{b,k},X_b\rangle+\sum_v F_{v,k}z_v=\mathrm{rhs}_k,
\qquad k=0,\dots,L-1,
$$
with $\langle C,X\rangle=\sum_{i,j}C_{ij}X_{ij}$ (full Frobenius sum,
$C$ symmetric rational). Mode A (`certificate.kind="infeasibility_farkas"`,
`claim_type="exclusion_certificate"`) accepts exactly if for $y\in\mathbb Q^L$:
* $S_b:=\sum_k y_kC_{b,k}\succeq0$ exactly for every block $b$;
* $\sum_k y_kF_{v,k}=0$ for every free variable $v$;
* $\mathrm{obj}:=\sum_k y_k\mathrm{rhs}_k<0$ strictly.
(With optional `reconstruction.map`, `y_full = map @ reduced_y` and all
checks run on the full system; `map=I`, `reduced_y=y` for unreduced.)

### 5.2 Encoding the VQ-strengthened exact model into a Pod-6 system

Use the **homogenized normalized system** (Route B), not the feasible
$t=1$ slice — otherwise no infeasibility certificate exists.

* **Free scalar variables:** $t=\tau(1)$ and all moment variables
  $x_0,\dots,x_{4956}$ (order as in `VQ_MODEL_INTERFACE.md`: old, $X$, $E$,
  $T$). Equivalently, the reduced $z\in\mathbb R^{4208}$ plus $t$ with the
  linear map $x=Nz$ (see below). Total full free scalars: $4957+1=4958$.
* **PSD block variables:**
  * one symmetric PSD variable $X_b$ per VQ model PSD block: 32 blocks of
    sizes $d_k$ = the realified svec dimensions
    `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,`
    `84,40,24,12,48,24,48,24,96,48]` (blocks `old:*`, `clique_K:*`, `VQ:*`
    in the exact label order of `VQ_psd_labels.json`);
  * one $1\times1$ PSD variable $X_{\mathrm{sl},l}$ for each of the 44 scalar
    inequalities (Pod-6 has no separate inequality syntax; the $1\times1$
    PSD slack encodes $\lambda_l\ge0$).
* **Equations ($L=33{,}048+749+44+1=33{,}842$ for the independent-equality
  full system; or $33{,}886$ if all 793 equality rows are included):**
  1. **32 PSD block-entry equations** (33,048 total, one per symmetric
     svec coordinate; use the block labels/dims above):
     $$
     \langle C_{b,a},\,X_b\rangle
     -t\,(M_b^0)_a-\sum_{j=0}^{4956}x_j\,(R_b^j)_a=0,
     $$
     where $M_b(x)=M_b^0+\sum_jx_jM_b^j$ in the model's row-major svec
     convention and $R_b^j$ is the corresponding coefficient row, so the
     homogenous slack is
     $X_b=\operatorname{svec}(tM_b^0+R_bx)$. Here $\{C_{b,a}\}$ is the
     rational dual basis to the chosen linear coordinates: for symmetric
     entries use $C_{ii}=e_ie_i^T$ for diagonal entries and
     $C_{ij}=\tfrac12(e_ie_j^T+e_je_i^T)$ for off-diagonal entries if the
     coordinate is $X_{ij}$; or, if the coordinate is the $\sqrt2$-scaled
     svec entry, the coefficients must carry $\sqrt2$ — **avoid this** in
     the rational Pod-6 system by using the full symmetric matrix entries
     (Frobenius) for the block variables. Either way, state the basis and
     verify $\langle C_{b,a}, X_b\rangle=(M_b(t,x))_a$ on random rational
     test points before use.
  2. **749 independent equality rows** $E_{\mathrm{row}}x=0$: for each row
     $r$, free-variable coefficients $E_{r,j}$ on $x_j$, zero on $t$,
     RHS $0$ (include the 552 zero-variable identities / 188 sum rules
     through the 749 independent subset; or all 793 rows, with
     rank/equivalence verified).
  3. **44 inequality slack equations** (in the $c_l^Tx+d_l\ge0$ convention,
     $Gx\le h$, equivalently $h-Gx\ge0$):
     $$
     \langle 1, X_{\mathrm{sl},l}\rangle + (Gx)_l - t\,h_l=0,
     $$
     i.e. $X_{\mathrm{sl},l}=h_l t-(Gx)_l\ge0$. (Only `Np<=1` has $h_l=1$;
     all other $h_l=0$. In the exported `Aineq` sign convention
     $A_{\mathrm{ineq}}=-c$; check that the equation is
     $X_{\mathrm{sl},l}=c_l^Tx+d_l t$ with $d_l=h_l$ and $c_l=-G_l$.)
  4. **Normalization equation** $x_{p}=x_0=1$: free-variable coefficient 1
     on $x_0$, zero on $t$ and other $x_j$, RHS $1$. (This is the equation
     whose multiplier $\nu$ is a strictly negative dual objective, see
     §5.3.)
* **All other RHS are zero.** In particular the only nonzero constants in
  the original $t=1$ system (`old:M2_triv` (0,0) entry and `Np<=1` RHS)
  are replaced by $t$ coefficients, so block RHS and inequality RHS are
  zero in the homogenized equations. The normalization RHS is the unique
  nonzero RHS ($=1$). The full model's $b_{\mathrm{psd}}$ has a single
  nonzero row 3444 $=1$ and $b_{\mathrm{ineq}}$ row 1 $=1$, $q$ row 0
  $=-1$; these facts are verified from the current files
  (`outputs/vq_model_semantics_check.json`).

**Reduced encoding option.** Build a reduced system in free variables
$z\in\mathbb R^{4208}$ (and $t$), with the 32 reduced PSD blocks (sizes
from `VQ_psd_labels.json`, reduced coefficient arrays
`VQ_red4208_Apsd_*`), 44 reduced inequalities, no equality rows (they are
identically satisfied after $x=Nz$), and normalization $x_0=(Nz)_0=1$.
Because $N$ is exact rational, the reduced system is a linear pullback of
the full one; its Farkas certificate can be mapped to the full multiplier
vector via `reconstruction.map`. **The Pod-6 manifest must still supply the
full system object** (or a hash-bound system whose $L$ equations are the
full equations) and `map`, since the verifier runs its checks on the full
system; the reduced system is an optional hash-checked auxiliary object
whose equivalence to the full system must be audited separately. For a
full unreduced certificate use the identity map.

### 5.3 Dictionary: Pod-6 multipliers → $(\lambda,y_{\mathrm{eq}},Y_k,\nu)$

Let $y$ be the Pod-6 Farkas vector on the $L$ equations above.

| Pod-6 equation block | multiplicity | maps to |
|---|---|---|
| PSD block-entry equations for block $b$ (size $d_b$) | one per symmetric entry | symmetric PSD slack $S_b=\sum_a y_{b,a}C_{b,a}=:Y_b\succeq0$ (the verifier's exact PSD condition is $Y_b\succeq0$) |
| 44 inequality slack equations ($1\times1$ blocks) | 1 each | $\lambda_l:=y_{\mathrm{sl},l}\ge0$ (from PSD of $1\times1$ slack) |
| 749 (or 793) equality rows | 1 each | free equality multipliers $y_{\mathrm{eq}}$ |
| normalization $x_p=1$ | 1 | multiplier $\nu$ |

Then the Pod-6 free-variable stationarity conditions become:

* for each moment variable $x_j$:
  $$
  E^Ty_{\mathrm{eq}}+G^T\lambda
  -\sum_{b}\operatorname{Tr}\!\big(Y_bR_b^j\big)+\nu\,\delta_{j,p}=0,
  $$
  where the sign of the $R_b^j$ term is the minus sign of (S$_{\rm VQ}$)
  (verify against the chosen $C$-basis; the raw svec basis has the
  $\sqrt2$/factor-2 convention described in §5.4);
* for $t$:
  $$
  -\sum_b\operatorname{Tr}(Y_bM_b^0)-\lambda^Th=0
  \quad\Longleftrightarrow\quad
  D:=\lambda^Th+\sum_b\operatorname{Tr}(Y_bM_b^0)=0;
  $$
* objective:
  $$
  \mathrm{obj}=\nu\cdot1=\nu<0
  \quad(\text{margin }-\nu>0).
  $$
Dividing by $-\nu>0$, $\tilde z:=(\operatorname{svec}(Y),y_{\mathrm{eq}},\lambda)/(-\nu)$
satisfies $A^T\tilde z=e_p$ and $D=0$ in the $t=1$ slice. Thus the Pod-6
`infeasibility_farkas` acceptance is **exactly** the Route-B Farkas
certificate of Theorem 2 (with the $t$ equation encoding $D=0$ and the
normalization multiplier giving the strict negative objective). If one
omits $t$ or the $p=1$ row, the system is the feasible $x=0$ slice and
`infeasibility_farkas` can never accept; if one uses $x=0$ with $p=0$ as
the normalization, it proves nothing.

### 5.4 $svec$, realification, and row/column ordering

* **Two svec orderings in the exported model.** `VQ_full_Apsd_rowmajor.npz`
  / `VQ_red4208_Apsd_rowmajor.npz` use the upper-triangle, $\sqrt2$
  off-diagonal, realified convention (`[[Re,-Im],[Im,Re]]`) expected by SCS;
  `*_colmajor.npz` use the same rows reordered blockwise to column-major
  upper triangle expected by CLARABEL `PSDTriangleConeT`. The permutation is
  `VQ_svec_col_row_perm.npy` (`colmajor_row[k] = rowmajor_row[perm[k]]`).
  Pod-6 uses full symmetric matrices (Frobenius inner product), so a
  mapping must be fixed once and tested:
  - to reconstruct the Hermitian/real PSD matrix $Y$ from a row-major svec
    dual vector $z$: $Y_{ii}=z_{ii}$, $Y_{ij}=z_{ij}/\sqrt2$ ($i<j$) —
    i.e. $z=\operatorname{svec}(Y)$;
  - in a Pod-6 equation $\langle C,X\rangle=\mathrm{rhs}$ with full
    symmetric $C,X$, the coefficient of the off-diagonal matrix entry
    $Y_{ij}$ (symmetric pair) counts twice: for $X_b=\operatorname{svec}(M_b)$
    use $C_{ii}=e_ie_i^T$, $C_{ij}=\frac12(e_ie_j^T+e_je_i^T)$ for the
    coordinate $X_{ij}=M_{ij}$; or $C_{ij}=\frac1{\sqrt2}(e_ie_j^T+e_je_i^T)$
    for the $\sqrt2$-scaled coordinate (non-rational, avoid in the rational
    system). Equivalently the Pod-6 slack $Y_b$ and the raw CLARABEL dual
    svec vector differ by $Y_{ij}=z_{ij}/\sqrt2$, a factor $\sqrt2$ on every
    off-diagonal coordinate. This factor is a common source of silent
    failure: verify $\langle C_{b,a},X_b\rangle=(M_b)_a$ and
    $\sum_a y_{b,a}C_{b,a}=Y_b$ on a small exact test block (e.g. the 2×2
    toy in Round-1 `scripts/farkas_conventions_check.py`).
* **Realification factor 2.** For a complex Hermitian block, the realified
  block $\begin{pmatrix}\operatorname{Re}M&-\operatorname{Im}M\\
  \operatorname{Im}M&\operatorname{Re}M\end{pmatrix}$ has real trace inner
  product $\operatorname{Tr}_{\mathbb R}(Y_{\mathbb R}M_{\mathbb R})
  =2\operatorname{Re}\operatorname{Tr}_{\mathbb C}(YM)
  =2\operatorname{Tr}_{\mathbb C}(YM)$ for Hermitian $Y,M$. Any conversion
  from complex Gaussian-integer blocks (Round-1 w03 stores complex
  coefficients) to Pod-6 real symmetric blocks must account for this factor
  2 consistently in coefficients and in $D$; alternatively use only the
  realified blocks and their rational coefficients from the start. Verify
  the identity on a test Hermitian matrix before running the full system.
* **Block ordering/labels.** Exactly 32 blocks in the order of
  `VQ_psd_labels.json`: 12 `old:*`, 10 `clique_K:*`, 10 `VQ:*`. Total
  svec rows 33,048 = 19,496 prior + 13,552 VQ. Do not mix row-major and
  column-major permutations between the full and reduced arrays; the same
  convention must be used for coefficient rows and for the free-variable
  stationarity.

### 5.5 Exact rational basis, orbit ordering, and the float-to-exact bridge

* **Float basis caveat.** The current `VQ_*` arrays are float64/float32
  images of exact algebraic coefficients: the Round-1 w06 D4/$S_m$-adapted
  basis introduces factors $\sqrt2$ and $\sqrt{m-1}=\sqrt{10}$, so the
  exported blocks are not exact rational matrices. A rational Farkas
  certificate is only a proof for the exact arithmetic model; the exact
  model must be rebuilt in an exact rational (Gaussian-integer) isotypic
  basis. Round-1 `qd-p1-w03/outputs/reduced_model.npz` (and its `SHA256SUMS`)
  provides such a rational non-orthonormal symmetry-adapted basis for the
  22 prior blocks (Gaussian-integer coefficients, exact intertwining,
  $Q^TM_{\rm full}Q=R_{\rm reduced}$ pass at $m=2$). The VQ-strengthened
  blocks must be built in the same rational basis and exported (the
  interface §6 promises `VQ_exact_rational_*` with hashes) — until this
  exists and is verified, no Pod-6 rational certificate can bind to the
  intended VQ model; float data can only locate a candidate.
* **Congruence and PSD.** A congruence $Y_{\mathrm{reduced}}\mapsto
  Y_{\mathrm{full}}=QY_{\mathrm{reduced}}Q^T$ (or direct sums over
  multiplicity copies) preserves PSD exactly. The rational basis is
  non-orthonormal, so dual objectives must include the correct
  multiplicity/copy weights and the reconstruction map must be verified in
  full coordinates (not only on the invariant subspace). At a minimum,
  verify $Q^\dagger Y_{\mathrm{full}}Q$ etc. and trace identities
  $\operatorname{Tr}(Y_{\mathrm{full}}M_{\mathrm{full}})=
  \operatorname{Tr}(Y_{\mathrm{red}}M_{\mathrm{red}})$ for the blocks at a
  small $m$ (e.g. m=2) and for all 10 VQ blocks.
* **Orbit/variable ordering.** Full variable order `old 0..391`,
  `X 392..411`, `E 412..1874`, `T 1875..4956`; 552 exact zero variables
  (`X` 3, `E` 177, `T` 372) and 3 closed-old `b` zeros; active order in
  w03 is `old` 389, `X` 17, `E` 1286, `T` 2710 = 4402 active. The reduced
  $T$ (`VQ_T_4208_float.npz`, shape 4957×4208) is the Round-1 w04 pivot
  parameterization with common denominators $[1,2,4,8]$; $A_{\rm eq793}T=0$
  exactly in float64 was re-verified (max residual $0.0$,
  `outputs/vq_model_semantics_check.json`). The exact rational reconstruction
  map $N$ (integer/common-denominator, not the float image) must be exported
  and hash-bound; the exact system must use $N$ with exact rational
  arithmetic, and its reduction to the 4208 free coordinates must be
  verified by exact linear algebra (not only via float $T$).
* **Equality system.** The interface reports `VQ_full_Aeq749` = 749
  independent rows selected from `VQ_full_Aeq793_all` = all 793 valid rows
  (53 old + 552 zero-variable + 188 sum rules; exact rank 749). The exact
  system must declare which rows are used and prove (exact rank/RREF over
  $\mathbb Q$) that the 749 rows imply all 793 or that the omitted rows are
  exact linear combinations; including all 793 rows is also valid (more
  equations, rank 749; the verifier handles redundant equations).
* **Inequalities.** 44 rows, exact rational; only `Np<=1` has RHS 1; the
  others are homogeneous. The exact model should either include all 44 or
  use the 19 exact nonnegative-redundant rows identified by Round-1 w03
  (if dropped rows are proven nonnegative combinations, RHS handling must
  be exact); every 19/44 choice must be stated and audited.
* **Erratum / hash binding.** The initial VQ export had `A=+R` for the
  13,552 VQ rows, which in $Ax+s=b$ enforces the invalid
  $K_V(x)\preceq0$; it was fixed at ≈11:23 ET so that all four VQ-containing
  `Apsd` arrays store `-R` (slack $b-Ax=+\operatorname{svec}(K_V(x))$; see
  §1.4). The corrected interface file SHA-256 is
  `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`; the
  corrected `model/VQ_MODEL_SHA256.json` (exported 2026-12-21T16:23:35Z)
  SHA-256 is
  `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`, and
  it is the authoritative post-erratum manifest. Our check verified all 22
  listed file hashes/bytes (`all_listed_hashes_ok=true`) and the model
  semantics (32 blocks/33,048 rows, constants at 3444/1, $q=-e_p$, $x=0$
  feasible, $A_{\rm eq793}T=0$). A final package must bind to this manifest
  (or a later documented one) and record the erratum and withdrawn results.

### 5.6 What must be independently audited (checklist)

1. **Provenance of the exact system**: exact rational rebuild in the w03
   Gaussian-integer basis (or another proven-congruent rational basis);
   hashes of every VQ exact-rational file; no floats anywhere in the
   `system`/`certificate` (Pod-6 parser rejects floats/bypass; metadata not
   validated); reconcile with the float VQ model as a numerical image of
   the same constraints within documented rounding, and record the sign
   erratum + post-erratum hashes.
2. **Correctness of all 32 blocks**: verify the 10 new VQ blocks are exactly
   $K_V$ in the 10 isotypic sectors: $HH$ identical to prior K's $HH$;
   $HA$/$AA$ old parts use the stated message-counting formulas and
   $T_V$/$E_V$ sums; check message categories 0–4, $S_{m-1}\times D_4$
   block ordering, Hermiticity, and exact matching of full ($1080\times1080$)
   $K_V$ vs reduced blocks at small $m$ (m=2/3) and at a random point.
3. **Validity proof**: $K_V$ Gram localizer proof (Theorem 1), exact
   identities $B_iB_j=0$/$V_Q^2=\sum_iB_i^2$; confirm no invalid constraint
   ($V_Q\preceq H$, $L_{R_Q}$, $\tau(HX)=\tau(X)$, etc.) is used and that
   $L_{(H-V_Q)^2}$/$L_{V_Q^2}$ are only compressions.
4. **Non-implication**: check the $m$-factor Schur comparison and that the
   new blocks are actually included (10 VQ blocks present with correct
   multiplicities/rows 13,552); a certificate that silently omits VQ or
   uses $1/m$-weakened blocks is not the strengthened model.
5. **Variable/orbit ordering**: variable offsets, zero columns, active
   reconstruction $T$/$N$, exact rational pivot map; verify
   $E_{\rm full}N=0$ and that the reduced blocks equal full blocks
   right-multiplied by $N$ (exact); verify the equality row subset/rank and
   inequality reduction exactness.
6. **svec/realification conventions**: row-major vs column-major
   permutation, $\sqrt2$ off-diagonal scaling, realification factor 2,
   Pod-6 full-Frobenius $C$-basis factors; test pairing identities on small
   matrices and compare coefficient rows with svec rows (e.g. `svec`
   reconstruction $Y_{ij}=z_{ij}/\sqrt2$ and $\langle C,X\rangle$).
7. **Homogenization/normalization audit**: confirm $t$ appears exactly in
   the `M2_triv` top-left and `Np<=1` RHS constants (no other nonzero
   constants), normalization is $p=x_0=1$ not $Np=1$, and the Pod-6 system
   is infeasible only in this normalized homogeneous form (the $t=1$ slice
   has $x=0$ feasible; a literal $A^Tz=0,b^Tz<0$ certificate cannot exist).
8. **Farkas algebra audit**: Pod-6 `S_b=Σ y C ⪰0` exactly via rational
   elimination; free-variable stationarity for every $x_j$ **and $t$**
   (the $t$-equation $D=0$ is essential); strict `obj=ν<0`; claimed
   margin/objective match; `reconstruction.map @ reduced_y = y_full` exactly;
   no sign flip between `A=-R` and `A=+R` (the erratum!); verify the
   dictionary in §5.3 on a toy identity and on the final system.
9. **Exact PSD evidence**: independent exact rational Schur/LDL$^T$ or
   supplied rational SOS/factorization for every one of the 32 block
   slacks $S_b$ (and the 44 $1\times1$ inequality slacks); no float
   eigenvalues, SCS residuals, or solver statuses used as proof. Require
   `ok=true, accepted=true` from a fresh independent Pod-6 run and retain
   its JSON report; audit that no `diagnostic`/feasibility manifest is
   being presented as exclusion.
10. **Hash chain and determinism**: `system_sha256`, `blocks_sha256`,
    `equations_sha256`, reconstruction hashes, file SHA-256s; regenerate
    the exact system from its generating scripts and compare canonical
    hashes; rerun verifier deterministically; ensure no stale
    pre-erratum file is referenced.
11. **Full-vs-reduced dual pullback**: if a reduced certificate is used,
    explicitly reconstruct all full multipliers and verify the full
    stationarity + $D=0$ on the full 4957-variable system (or with all 32
    full blocks), including multiplicity weights; a reduced-only check is
    not sufficient for the full degree-4 model.
12. **Ledger honesty**: state precisely what is proved (conditional on the
    exact system binding) vs numerically suggested; verify no claim of m=11
    protocol from pseudo-moments, no claim of $\alpha^*=10$ without an
    exact dual/Farkas certificate, and no SCS-only claim.

### 5.7 Pod-6 Form B (dual-feasibility encoded as `feasibility_primal`) and toy crosscheck

Besides Form A (the homogenized primal feasibility system with
`infeasibility_farkas`), the same exact certificate can be encoded as a
Pod-6 `feasibility_primal` system whose variables are the dual objects
(agreed with `qd-p1-w06`; crosschecked below against verifier v1.1.0):

* **PSD block variables:** $Y_k$ (32 blocks, sizes $d_k$ = the realified
  block dimensions $[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,$
  $84,40,24,12,48,24,48,24,96,48]$) and $\lambda_l$ (44 blocks of size 1).
* **Free scalar variables:** $y_{\mathrm{eq}}\in\mathbb Q^{749}$ (equality
  multipliers).
* **Equations ($L=4958$ = 4957 moment-stationarity rows + 1 $t$/bound row):**
  in full symmetric (Frobenius) matrix form, with the sum over all 32
  blocks, for each moment variable $x_j$ ($j=0,\dots,4956$):
  $$
  \sum_{r=0}^{748} E_{r,j}\,(y_{\mathrm{eq}})_r
  +\sum_{l=0}^{43} G_{l,j}\,\lambda_l
  -\sum_{k=1}^{32}\operatorname{Tr}\!\big(Y_kM_k^j\big)
  =\delta_{j,p}
  $$
  (i.e. coefficient matrix of $Y_k$ in row $j$ is $-M_k^j$, coefficient of
  the $1\times1$ block $\lambda_l$ is $G_{l,j}$, coefficient of
  $(y_{\mathrm{eq}})_r$ is $E_{r,j}$; RHS is $1$ at the $p=x_0$ row and $0$
  otherwise), and the $t$-row:
  $$
  -\sum_{k=1}^{32}\operatorname{Tr}\!\big(Y_kM_k^0\big)
  -\sum_{l=0}^{43} h_l\,\lambda_l=0
  $$
  (coefficient matrices $-M_k^0$ and scalars $-h_l$; RHS $0$).
  Multiplying an entire equation row by $-1$ (including its RHS) is an
  equivalent convention; the two equations above are the canonical sign
  convention. They are exactly (S$_{\rm VQ}$) with the normalization
  multiplier fixed to $\nu=-1$ (the "$y_N=-1$ on RHS" convention of w06),
  and the $t$-row is $D=0$.
* **`feasibility_primal` certificate:** `blocks` gives each $Y_k$ and
  each $\lambda_l$ (1×1) as a symmetric rational PSD matrix, and
  `free_values` gives $y_{\mathrm{eq}}$. Exact acceptance of this
  feasibility system is **equivalent** to the Form-A `infeasibility_farkas`
  acceptance: given a Form-A Farkas vector $(y_{\mathrm{eq}},\lambda,Y,\nu<0)$,
  scaling by $-1/\nu$ gives a Form-B feasible point; conversely a Form-B
  point scaled by $-1$ (or directly the above equations) yields the dual
  certificate with $\nu=-1$ and $D=0$.
* **Reconstruction fields:** for Form B, `claim_type` is
  `feasibility_certificate`; the manifest still needs the reconstruction
  hash fields. Verifier v1.1.0 accepts the empty-column map (`map` of shape
  $L\times0$, `reduced_y=[]`) for this mode (sparse-aware update at 11:47;
  see `checks/verify_rational_farkas.py` v1.1.0, SHA-256
  `51f6f137dc1974f7063f11b9d2bbcaa864644b29245717156ae4b99860cd6886`);
  alternatively the identity map with a zero vector also satisfies the
  format.

**Small rational VQ-like fixture (produced and verified).**
`scripts/make_pod6_toy_fixtures.py` builds a minimal homogeneous infeasible
model $M(t,x)=\operatorname{diag}(t+x,t-x)\succeq0$, inequality $x\le0$,
normalization $p=x=1$ (infeasible since $x=1$ violates $x\le0$):

* Form A: PSD variables `M_slack`(2×2), `ineq_slack`(1×1), free `t`,`x`,
  $L=4$ equations, Farkas `reduced_y=[0,0,1,-1]` (Y=0 PSD, λ=1≥0,
  ν=−1<0, objective −1<0). Verifier v1.1.0:
  `accepted=true, ok=true, failed=[]`.
* Form B: PSD variables `Y`(2×2), `lambda`(1×1), no free variables,
  $L=2$ equations, certificate `blocks={"Y":[[0,0],[0,0]],"lambda":[[1]]}`,
  `map=[[],[]]` ($2\times0$), `reduced_y=[]`. Verifier v1.1.0:
  `accepted=true, ok=true, failed=[]`.

Files: `outputs/pod6_toy_fixture/toy_formA_manifest.json`,
`toy_formB_manifest.json`, `formA_verifier_report.json`,
`formB_verifier_report.json`; summary
`outputs/pod6_toy_fixture_results.json` (both accepted). These fixtures
exercise the exact sign/ordering conventions (block-entry dual basis,
inequality slack, $t$/normalization RHS, scaling ν=−1, empty-column map)
and can be used by w06 to crosscheck the full encoder.

---

## 6. (vi) Honest status of the numerical SCS evidence

* **Withdrawn pre-erratum result.** `VQ_MODEL_INTERFACE.md` §5 cites a
  bounded SCS run at primal $p\approx1.6974\times10^{-4}$ (tightened
  746-equation variant, 3,875 iters / 158 s, dual bound
  $+8.49\times10^{-5}$, min PSD eigenvalue $-1.28\times10^{-5}$, not
  converged). The interface's erratum states — and the conic sign analysis
  in §1.4 confirms — that this run came from the **invalid $+R$ export**
  enforcing $K_V(x)\preceq0$. It is **WITHDRAWN** and is **not** evidence
  for the valid strengthened model. Any pre-11:24 ET run must be discarded
  and rerun on the corrected hashes.
* **Withdrawn runs (pre-erratum, +R / invalid $K_V\preceq0$).** The
  interface's old §5 report $p\approx1.6974\times10^{-4}$ is withdrawn. Also
  withdrawn are `scs_long1.json` (reduced 4208: $p\approx3.888\times10^{-4}$,
  dual upper bound $\approx1.945\times10^{-4}$, min eig
  $-1.444\times10^{-4}$, 1,761 iters / 944 s) and `scs_longF1.json` (full:
  $p\approx1.846\times10^{-4}$, dual upper bound $\approx9.231\times10^{-5}$,
  min eig $-1.503\times10^{-5}$, 2,201 iters / 942 s), both of which are
  **pre-erratum runs on the invalid $+R$ files** and are moved to
  `agents/qd-pod1/outputs/WITHDRAWN_prerratum/`. They must not be quoted as
  corrected-model evidence.
* **Valid corrected-sign run (still a non-certificate).** The only valid
  corrected-sign run at wrap-up is `scs_corrF1.json` (full 4957 variables +
  749 eq + 44 ineq + 32 PSD blocks, row-major corrected arrays): 2,001
  iterations / 944.24 s, status `solved (inaccurate - reached
  time_limit_secs)`, **$p\approx0.0204074026$** ($\approx1/49=0.020408163$,
  the classical $d=1$ scale), SCS dual objective $\approx-0.0204073920$
  (dual upper bound on $p$ $\approx+0.0204073920$), primal residual
  $4.19\times10^{-5}$, dual residual $1.25\times10^{-5}$, equality residual
  $1.54\times10^{-8}$, inequality violation $5.29\times10^{-9}$,
  **min PSD eigenvalue $-6.72\times10^{-5}$** (negative mostly in the old
  blocks: `old:A1_triv` $-6.72\times10^{-5}$, `old:A2_triv`
  $-5.32\times10^{-5}$, `old:B1_triv` $-6.11\times10^{-5}$, `old:B2_triv`
  $-4.02\times10^{-5}$, `old:E_triv` $-6.37\times10^{-5}$,
  `old:M2_std` $-6.13\times10^{-8}$; the VQ reduced blocks are near
  nonnegative or positive in this trajectory: `VQ:A1_triv`
  $-1.20\times10^{-10}$, `VQ:A1_std` $-2.78\times10^{-10}$,
  `VQ:A2_triv` $+1.496\times10^{-4}$, `VQ:A2_std` $+1.496\times10^{-4}$,
  `VQ:B1_triv` $+5.14\times10^{-5}$, `VQ:B1_std` $+3.27\times10^{-4}$,
  `VQ:B2_triv` $+4.94\times10^{-6}$, `VQ:B2_std` $+4.90\times10^{-4}$,
  `VQ:E_triv` $+8.78\times10^{-5}$, `VQ:E_std` $+8.78\times10^{-5}$;
  check exact JSON for all blocks).
  Thus the corrected-sign diagnostic gives a positive-$p$ point near the
  classical scale with small but nonzero PSD/duality errors — it does
  **not** exhibit the dramatic drop to $p\sim10^{-4}$ seen in the invalid
  runs.
* **What this is:** a numerical non-converged trajectory with
  $p\approx0.02040740$, i.e. **no demonstrated numerical tightening** of
  the valid VQ model relative to the un-strengthened model in this run; at
  most it is weak evidence that a positive-$p$ pseudo-moment near $1/49$
  may persist. It is **not** a proof: nonzero residuals, nonzero negative
  min PSD eigenvalue $-6.72\times10^{-5}$, no exact primal feasible
  pseudo-moment, no exact dual certificate, no converged status, no
  CLARABEL/high-precision confirmation.
* **Important:** the old narrative "strong numerical evidence the
  strengthened model is near-infeasible at $m=11$" belonged to the
  withdrawn invalid $+R$ runs and must be discarded. Whether the valid
  $K_V(x)\succeq0$ strengthened relaxation is actually infeasible at
  $p>0$ is **open**; the corrected SCS trajectory currently points the
  other way (toward a feasible classical-scale pseudo-moment), but is far
  from conclusive.
* **What it is not:** it does not construct an m=11 operator/POVM protocol
  (so does not prove $\alpha^*\ge11$), does not prove the exact VQ SDP is
  infeasible (so does not prove $\alpha^*\le10$), and does not move the
  certified corridor / $\alpha^*(C_7^{\boxtimes2})\in\{10,11\}$ status.
* **What would settle the relaxation:** either an exact rational primal
  feasible point of the VQ system with $p>0$ (which would show this
  strengthened relaxation is too weak to prove $\alpha^*\le10$), or an
  exact rational dual/Farkas certificate of the form (S$_{\rm VQ}$)+
  (D$_{\rm VQ}$) (which would prove $\alpha^*\le10$). Neither exists in
  the Round-2 artifacts at the time of writing.

---

## 7. Ledger: proved vs assumed vs numerically supported

| Item | Status |
|---|---|
| (i) $K_V\succeq0$ for every CLMW protocol; equivalence with $L_{(cH+dV_Q)^2}\succeq0$ | **proved** (Theorem 1, Gram/inner-product argument; no hidden assumptions) |
| Elementary identities $B_i(Q_0)B_j(Q_0)=0$ ($i\ne j$), $V_Q^2=\sum_iB_i^2$, $V_Q$/$H$ self-adjoint | **proved** from (E) and $u\simeq v$ for all $u,v\in Q_0$ |
| (ii) Prior $K_i$ blocks imply only the $1/m$ Schur bound (SC-old); $K_V$ gives (SC-VQ); scalar $1\times1$ counterexample shows non-implication; symmetry-slice interpretation of the 10 exported `clique_K` blocks | **proved** (algebraic; counterexample explicit) |
| (iii) $L_{V_Q^2}$, $L_{(H-V_Q)^2}$, $L_{H^2}$ are compressions of $K_V$; they add nothing once $K_V$ imposed; three scalar compressions do not imply $K_V$ | **proved** |
| (iv) Exclusion theorem: exact $(y,\lambda,Y_k\succeq0)$ with (S$_{\rm VQ}$), (D$_{\rm VQ}$) (or homogeneous $C_{\rm VQ}\cap\{p=1\}$ Farkas) ⇒ no m=11 protocol ⇒ $\alpha^*(C_7^{\boxtimes2})\le10$ | **proved** (weak duality / conic Farkas; unconditional for the implication; converse needs regularity not assumed) |
| $x=0$ feasible in the as-built $t=1$ VQ system; only constants $b_{\rm psd}[3444]=1$ (`old:M2_triv`), $b_{\rm ineq}[1]=1$ (`Np<=1`); $q=-e_p$; VQ blocks have zero constant; 32 blocks/33,048 rows; $A_{\rm eq793}T=0$ | **verified exactly from current files** (`outputs/vq_model_semantics_check.json`; all 22 listed post-erratum SHA-256 hashes match `VQ_MODEL_SHA256.json`) |
| Binding dictionary Pod-6 `rational_farkas` ↔ VQ model (including homogenization/$t$/normalization $p=1$, svec $\sqrt2$/realification factors, orbit ordering, exact rational basis) | **required package specification**; must be verified by producer + independent audit |
| Existence of an exact VQ Farkas certificate | **open** — none exists; model exported and hashed only |
| Conic sign convention: valid $K_V(x)\succeq0$; exported rows $A=-R$, slack $b-Ax=+R x=\operatorname{svec}(K_V(x))$ | **verified in corrected manifest** (interface SHA `6b2f83ff…`, manifest SHA `ab7f1a54…`, all 22 model file hashes OK); initial $+R$ export was invalid ($K_V\preceq0$) and its SCS result is withdrawn |
| SCS evidence | **numerical only** — all pre-erratum $+R$ runs are **withdrawn** (invalid $K_V\preceq0$ model): old $p\approx1.70\times10^{-4}$, `scs_long1` $p\approx3.888\times10^{-4}$, `scs_longF1` $p\approx1.846\times10^{-4}$ (moved to `WITHDRAWN_prerratum/`). The **only valid corrected-sign run** is `scs_corrF1.json` (full 4957+749eq, 2001 iters/944 s, non-converged): $p\approx0.02040740\approx1/49$, dual upper bound $\approx0.02040739$, eq $1.54\times10^{-8}$, ineq $5.29\times10^{-9}$, min PSD eig $-6.72\times10^{-5}$ (VQ blocks near nonneg/positive). NOT a proof; does **not** demonstrate numerical tightening; suggests a positive-$p$ classical-scale pseudo-moment may persist; do not change $\alpha^*\in\{10,11\}$ or the certified $\Theta(C_7)$ corridor |
| $\alpha^*(C_7^{\boxtimes2})\in\{10,11\}$ | **unchanged / open** |

---

## 8. Files and reproduction

All paths relative to this agent directory
`runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w13/`:

* `VQ_SEMANTICS_PROOF.md` — this note.
* `scripts/check_vq_model_semantics.py` — read-only hash/semantics check of
  `../../model/`: verifies all SHA-256s in `VQ_MODEL_SHA256.json`, 32 blocks,
  dims/labels, 33,048 svec rows, `b_psd` nonzero only row 3444 (=1),
  `b_ineq` only row 1 (=1), `q` only index 0 (=-1), VQ blocks constant zero,
  $x=0$ feasible on the $t=1$ slice, shapes, and $A_{\rm eq793}T=0$.
  Output: `outputs/vq_model_semantics_check.json`.
* `outputs/vq_model_semantics_check.json` — captured result (all checks pass).
* `scripts/make_pod6_toy_fixtures.py` + `outputs/pod6_toy_fixture/` —
  small rational VQ-like Form A (`infeasibility_farkas`) and Form B
  (`feasibility_primal`, `R=0` map) fixtures, both run through
  `checks/verify_rational_farkas.py` v1.1.0 and accepted
  (`outputs/pod6_toy_fixture_results.json`).
* `README.md`, `submission.json` — summary and machine-readable ledger.

Reproduce (pinned Python, CPU only):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w13
"$PY" -B -W error scripts/check_vq_model_semantics.py
"$PY" -B -W error scripts/make_pod6_toy_fixtures.py
```

Read-only inputs: `runs/round2/pod1_quantum_upper_vq/model/*`,
corrected `VQ_MODEL_INTERFACE.md` (SHA-256 `6b2f83ff…`) and
`model/VQ_MODEL_SHA256.json` (SHA-256 `ab7f1a54…`; note the interface
carries the explicit erratum and all corrected file hashes), Round-1
`SEMANTICS_PROOF.md`, Round-1 w03 `outputs/reduced_model.npz/.json`,
`checks/verify_rational_farkas.py`,
`runs/round1/pod6_audit/RATIONAL_FARKAS_FORMAT.md`, and lead SCS logs
(valid corrected-sign `agents/qd-pod1/outputs/scs_corrF1.json`,
2001 iters/944 s, $p\approx0.02040740$; all pre-erratum runs such as
`scs_long1.json`/`scs_longF1.json` are withdrawn and moved to
`agents/qd-pod1/outputs/WITHDRAWN_prerratum/`).
No git, no installs, no protected paths, no modifications outside this agent
directory; no `__pycache__`/`.pyc`/binaries left.
