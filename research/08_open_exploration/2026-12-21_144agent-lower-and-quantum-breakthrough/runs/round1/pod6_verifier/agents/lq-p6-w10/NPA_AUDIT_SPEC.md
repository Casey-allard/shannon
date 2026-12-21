# NPA audit specification — degree-4 claim for $\alpha^*(C_7\boxtimes C_7)$

**Task:** w10 (Pod 6 verifier, 2026-12-21 campaign)  
**Scope:** read-only review of the existing alpha-star NPA structures, followed by the
requirements the final verifier (`checks/verify_lower_and_quantum.py`) must enforce on a
Pod-4 degree-4 NPA claim and on a claimed 11-message POVM code.  
**This file is a specification, not a certificate and not a proof of any bound.**

Sources read (all read-only):

- `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/{COMMON_BRIEF.md,TARGETS.md,WITNESS_FORMAT.md,checks/README.md}`
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–37)
- `research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/{npa2_sdp.py,npa2_verify.py}`,
  `notes/{npa2_sdp.md,npa2_verify.md}`, `README.md`, `results/*.json` (read-only)
- `research/08_open_exploration/2026-12-20_alpha-star-c7-sq/checks/{npa_probe.py,povm_search.py}`,
  `notes/{npa_audit.md,povm_search.md}`, `README.md`, `results/*.json` (read-only)

Machine-readable companion: `NPA_AUDIT_SPEC.json` (same directory).
Independent structural probe run for this audit: `audit_probe.py` /
`probe_output.json` / `probe_run.log` (21/21 PASS; see §10).

---

## 1. Bottom line

1. The repository currently has a verified **degree-2** (level-1) and a verified
   **degree-3** (called "NPA-2" in the 2026-12-20 close campaign) tracial moment
   relaxation of the unrestricted CLMW ensemble. Neither contains a dual certificate.
   The degree-3 run at $m=11$ ended with CLARABEL `NumericalError`; SCS produced only a
   **near-feasible** positive-$p$ pseudo-moment with negative smallest eigenvalue
   ($-1.92\times10^{-9}$ at $p=0.0005$). It is neither a code nor a proof.
2. A degree-4 NPA claim is only useful for an **upper bound $\alpha^*(C_7\boxtimes C_7)\le 10$**
   if it comes with a machine-checkable certificate that the $m=11$ relaxation has
   **$p_{\max}=0$** (no positive-$p$ feasible point), and with a proof/verification that
   every true CLMW protocol maps into the relaxation. CLARABEL status, small residuals,
   and solver-reported duals are necessary checks only — **not proofs**.
3. A claim $\alpha^*(C_7\boxtimes C_7)=11$ is a **lower-bound** statement and must be
   backed by an explicit 11-message zero-error POVM/operator witness, checked with exact
   arithmetic if it is to be probative. A feasible degree-4 NPA primal point at $m=11$
   is **not** a code and proves nothing about $\alpha^*\ge 11$.
4. A linear "clique localizer" $L_{\sum_{u\in Q}A_i^u}=\sum_{u\in Q}L_{A_i^u}$ is already
   a sum of site localizers at every level. "Explicit $2\times2$ clique localizers" at
   degree 4 are only new if they are genuinely degree-2 localizer polynomials (or use a
   larger monomial basis); the producer must prove/verify non-redundancy.
5. **Dual-sign warning (verified empirically, §10):** with the block convention used in
   the existing code, $B_k(x)=C_k+\sum_i x_iA_{k,i}\succeq0$, a valid upper-bound dual for
   $\max c^\top x$ must satisfy $\sum_k\langle Y_k,A_{k,i}\rangle+\cdots=-c_i$ (minus
   sign), and the upper bound is $\sum_k\langle Y_k,C_k\rangle$. CVXPY's
   `con_psd.dual_value` on `expr >> 0` follows this minus-sign convention. Using $+c_i$
   silently reverses the bound direction. See §4.

---

## 2. Existing alpha-star NPA structures (read-only review)

### 2.1 Definition (unrestricted CLMW ensemble)

For a graph $G$ with vertex set $V$ ($|V|=N$) and confusability relation
$u\simeq v\iff u=v$ or $u\sim v$, the ensemble is: finite dimension $d$,
$H\succeq0$, $\operatorname{Tr}H=1$, $A_{i,u}\succeq0$ for $i\in[m]$, $u\in V$, with

$$\sum_{u\in V}A_{i,u}=H\quad(\forall i),\qquad
  A_{i,u}A_{j,v}=0\quad(i\ne j,\ u\simeq v).$$

**No** idempotence, no commutation with $H$ or among $A$'s, and **no** $H=I/d$ are
assumed. This is the definition the earlier campaigns verified from CLMW / Li–Zuiddam.
The projective quantum-homomorphism problem ($\alpha_q$) is a *different* relaxation
with $\alpha_q\le\alpha^*$; projective NPA-(1+AB) numbers cannot upper-bound $\alpha^*$.

Here $G=C_7\boxtimes C_7$ and sites are pairs $a=(i,u)$, $u=(x,y)\in\mathbb Z_7^2$;
confusable means cyclic Chebyshev distance $\le1$ (closed $3\times3$ neighbourhood).
$N=49$, ordered confusable pairs $=49\cdot9=441$, unordered edges $=196$,
$|\operatorname{Aut}G|=49\cdot8=392$, point stabilizer $D_4$ of order 8.

### 2.2 Normalized trace and moments

Use $\tau(X)=\operatorname{Tr}(X)/d$, so $\tau(1)=1$ and
$Np=\tau(H)=1/d\le1$. Site moments:

- $p=\tau(A_a)$ (all sites one orbit under $S_m\times\operatorname{Aut}G$);
- $a_r=\tau(A_{i,u}A_{i,v})$ (same message, vertex difference in $D_4$-orbit $r$);
- $b_r=\tau(A_{i,u}A_{j,v})$, $i\ne j$ (different message; $b_r=0$ on closed orbits);
- third moments $T_{abc}=\tau(A_aA_bA_c)$ with $T_{abc}^*=\overline{T_{cba}}$ and
  $T_{abc}=T_{bca}=T_{cab}$;
- a degree-4 level adds fourth moments $\tau(A_aA_bA_cA_d)$ with tracial cyclic
  invariance and Hermitian conjugation (they are not all real or nonnegative).

### 2.3 Degree-2 ("level-1") structure

- Monomial basis $\{1\}\cup\{A_a\}$; full moment matrix dimension $1+mN=540$ at $m=11$.
- After $S_m\times\operatorname{Aut}G$: **21 scalar variables**
  $(p,a_0,\dots,a_9,b_0,\dots,b_9)$; ten pair orbits with counts
  $[1,4,4,4,4,8,8,4,8,4]$ in the order
  $(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)$; closed orbits
  $(0,0),(0,1),(1,1)$ force $b_r=0$.
- $S_m$ blocks: one trivial block of size $50$ and $m-1$ copies of a standard block of
  size $49$; equivalently $\lambda_A(k)\ge\lambda_B(k)$ and
  $\lambda_A(k)+(m-1)\lambda_B(k)\ge0$ on the 49 Fourier modes.
- Level-1 can set $S=\sum_r n_ra_r=1$ by homogeneity; threshold
  $m_{\rm rel}=\vartheta(C_7)^2=11.0069156990\ldots>11$ (LP subfamily matches to
  $3.6\times10^{-15}$), and an explicit full $540\times540$ moment matrix is feasible at
  $m=11$. Therefore **degree 2 does not exclude $m=11$**.

### 2.4 Degree-3 ("NPA-2") structure as implemented and independently checked

- Parameters: 21 level-1 slots plus **371** nonzero real third-moment parameters
  (109 same-message + 208 two-equal messages + 54 all-distinct messages), total
  **392 slots**; the three closed-orbit $b$ coefficients are pinned to zero, leaving
  **389 free** slots; after 27 independent linear equalities the affine dimension is 365.
- Pair/triple counts: 325 ordered vertex-triple orbits under $\operatorname{Aut}G$;
  109 cyclic orbits under $\operatorname{Aut}G\times C_3$; reversal fixes 37 orbits in
  each family; zero products kill 117 of the 325 two-equal orbits and 55 of the 109
  all-distinct orbits, leaving $109+208+54=371$.
- Localizing matrix for representative $a_0$:
  $L_{a_0}[b,c]=\tau(A_bA_{a_0}A_c)$ on $\{1\}\cup\{A_a\}$, full size $540\times540$
  complex Hermitian.
- Symmetry reduction by $H=S_{m-1}\times D_4$ gives ten localizing PSD blocks; orders
  (paired trivial/standard by irrep): $A_1:21,10$; $A_2:6,3$; $B_1:12,6$;
  $B_2:12,6$; $E:24,12$ (multiset $21,10,6,3,12,6,12,6,24,12$, total 112), plus the two
  degree-2 blocks of orders $50$ and $49$.
- $D_4$ multiplicities on $V=\mathbb Z_7^2$: $(c_{A_1},c_{A_2},c_{B_1},c_{B_2},c_E)
  =(10,3,6,6,12)$, $10+3+6+6+2\cdot12=49$. The $E$ block can be handled by one complex
  $+i$ eigenspace copy. **Caution:** different implementations may interchange the
  $B_1,B_2$ labels; compare spectra under the declared basis, not by label alone.
- Normalization used at degree 3 (and required at degree 4 unless derived):
  $M_{00}=\tau(1)=1$; $p$ and $S$ are **free**; constraints include
  $p\ge0$, $Np\le1$, $a_r,b_r\ge0$, $b_r=0$ on closed orbits,
  $S_a=S_b=:S$, $S\le p$, $a_0\le S$, $a_r\le S$, $b_r\le S$, the moment/localizing
  PSD blocks, and the sum/zero-product equalities. The partial rescaling $S=1$ or
  $p=1/49$ is **not** WLOG at degree 3 (the localizing block mixes degrees 1, 2, 3).
- Correction history (already fixed in the final close-campaign scripts): $S_a=S_b$ was
  initially missing; $S\le Np$ was replaced by the stronger valid $S\le p$; validation
  must project random points onto the equality nullspace / hard-zero closed $b$'s.
- Numerical outcome: $m=10$ feasible with CLARABEL `optimal_inaccurate`
  ($p\approx1/49$, $S\approx p$); $m=11$ **not excluded**:
  CLARABEL unscaled max-$p$ raised `SolverError`/`NumericalError`; scaled CLARABEL and
  SCS fixed-$p$ only gave near-feasible pseudo-moments (best SCS $p=0.0005$:
  min block eig $-1.92\times10^{-9}$, sum residual $3.82\times10^{-13}$; at $p=0.001$
  min eig $-1.53\times10^{-8}$ and sum residual $1.65\times10^{-12}$).
- **No dual certificate exists in the existing JSON or scripts.** `npa2_sdp.py` and
  `npa2_verify.py` store primal values/residuals only; `dual_value` is never extracted
  or checked. `npa2_verify.py` reports 38 PASS, 0 FAIL on structural + primal-witness
  audits (all numerical witness claims are explicitly non-probative).
- **Clique localizers are redundant at degree 3.** For a clique $Q$ and
  $B=A_i(Q)=\sum_{u\in Q}A_i^u$: $L_B=\sum_{u\in Q}L_{A_i^u}$ is a sum of site
  localizers; $L_{H-B}$ is the complementary sum; and $A_i(Q)A_j(Q)=0$ is a sum of
  already imposed zero products. A genuinely new clique constraint needs degree-4
  moments / a quadratic localizer. The degree-3 witness confirms the clique-zero third
  moments are exactly zero and the clique localizer's min eig is the expected sum of
  tiny negative site residuals ($-2.85\times10^{-9}$).

---

## 3. What a "degree-4 NPA claim" must declare

Because "degree-4 NPA" admits several equivalent/inequivalent truncations (fourth
moments, second-order localizers, level-2 moment matrix, squares of clique sums, ...),
the producer manifest must **fix the exact SDP** and the verifier must reconstruct from
that declaration rather than trust names. Required fields (also in JSON schema):

1. **Hierarchy definition:** degree cap ($=4$), moment coordinates/words kept, monomial
   basis for every PSD block, exact localizer polynomials, and whether the moment matrix
   is extended (e.g. words of length $\le2$) or only localizing matrices are added.
2. **Site/message/graph data:** $G$ explicitly as $C_7\boxtimes C_7$ on
   $\mathbb Z_7^2$; $m=11$ for exclusion, $m=10$ for calibration; vertex ordering and
   confusability mask; message set.
3. **Every PSD block as exact affine data:** block name, size, Hermitian coefficient
   matrices $A_{k,i}$ (complex; real+imag parts), constant $C_k$, and the formula
   $B_k(x)=C_k+\sum_ix_iA_{k,i}$ with a stated trace $\tau$ and basis ordering.
   Include all reduced symmetry blocks with basis matrices/multiplicities or a full
   unreduced construction for small $m$ and for $m=11$ where feasible.
4. **Every linear equality and inequality:** coefficient rows, right-hand sides, and
   derivation from the CLMW axioms. Block PSD is the only nonlinear/conic constraint.
5. **Validity argument:** for every PSD block, the localizer/moment object is PSD for
   every true protocol; for every equality/inequality, a derivation from
   $H=\sum_uA_{i,u}$, zero products, traciality, Hermiticity, and $0\le A_{i,u}\le H$,
   $H\le I$. **No invalid strengthening** may be silently included (see §5.3).
6. **Symmetry reduction proof:** the finite group (at least $S_m\times\operatorname{Aut}G$,
   plus any extra e.g. $D_4^m$ or message-vertex stabilizers), its action on monomials,
   orbit counts, irrep multiplicities, block decomposition, and reconstruction tests.
   Averaging over a finite group preserves feasibility and PSD, so there is no loss of
   generality *provided* the block decomposition is complete. Any further quotient not
   justified by a group averaging argument must be flagged and checked.
7. **Normalization/scaling:** state $\tau=\operatorname{Tr}/d$, $\tau(1)=1$,
   $M_{00}=1$, and keep $p,S$ free unless a scaling is proved to preserve the
   degree-4 system; list every scalar bound used. Record whether variables were
   column-scaled and give both scaled and unscaled residuals.
8. **Calibration on true protocols:** the relaxation must accept moment data of known
   valid protocols (e.g. classical Hales 10-code / explicit m=10 strategies, and
   projective/maximally-entangled states) in the sense that all linear constraints and
   scalar inequalities are satisfied by their exact moments, and any PSD block is PSD
   on them. Failure is a decisive invalidity witness against the relaxation.
   The $m=10$ SDP itself must be numerically feasible as a sanity check.
9. **Non-redundancy statement for clique localizers:** identify whether each new block
   is a genuine degree-4 constraint. Any localizer of the form $\sum_{u\in Q}L_{A_i^u}$
   is a sum of site localizers and adds nothing; a quadratic localizer must be a PSD
   polynomial (e.g. $S^\dagger S$ for a degree-1 Hermitian/sum operator $S$, such as
   $B_Q^2$ or $(H-B_Q)^2$ with $B_Q=\sum_{u\in Q}A_i^u$) and must actually involve
   fourth moments. State the exact monomial basis and degree of each entry.
10. **Solver report:** solver name/version, CLARABEL required, settings/tolerances,
    scaled/unscaled statuses, iterations, primal/dual objectives, raw residual norms,
    per-block minimum eigenvalues, wall time, and the full raw solver output/log.
11. **Dual certificate data (upper claim):** explicit dual block matrices, equality and
    inequality multipliers, exact rational/interval representation or reconstruction
    rule, stationarity and objective receipts (see §4–§5).
12. **Reproducibility:** runnable producer script under the mandated interpreter and
    environment (`CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3
    -B -W error`, no installs, CPU only), deterministic seeds, output JSON, hashes of
    big arrays, no `__pycache__` or stray binaries, all files under the Pod-4 directory.

---

## 4. Dual certificate direction and primal/dual conventions

Write the degree-4 relaxation in the **plus convention** used by the existing code:

```
primal (fixed m=11):   max_{x} c^T x
  s.t.  B_k(x) := C_k + sum_i x_i A_{k,i}  >= 0   (k=1..K, complex Hermitian)
        E x = 0                                  (equalities: sum identities, zero products, b_closed=0, ...)
        G x >= 0                                 (inequalities: p>=0, 1-Np>=0, p-S>=0, S-a_r>=0, S-b_r>=0, ...)
```

Take inequalities in the form $Gx\ge0$ (so $p\ge0$, $1-Np\ge0$, $S-p\le0$ is
$p-S\ge0$, $a_r\le S$ is $S-a_r\ge0$, etc.). For $c=e_p$:

```
dual:  find Y_k >= 0, lambda free, mu >= 0
   stationarity:  sum_k <Y_k, A_{k,i}> + (lambda^T E)_i + (mu^T G)_i = -c_i   for every i
   dual upper bound:  h(Y,lambda,mu) := sum_k <Y_k, C_k>
```

Proof of direction: for primal-feasible $x$,
$0\le\sum_k\langle Y_k,B_k(x)\rangle+\lambda^TE x+\mu^TG x
 =\sum_k\langle Y_k,C_k\rangle-c^Tx$,
hence $c^Tx\le h$. Thus $h$ is an **upper bound** on $p$. Equivalently, if the block is
written $C_k-\sum_i x_i A_{k,i}\succeq0$, the stationarity sign is $+c_i$; do not mix
conventions. Empirically (tiny CLARABEL SDP, §10) CVXPY's `dual_value` for `expr >> 0`
with `expr = C + xA` returns $Y\succeq0$ with $\langle Y,A\rangle=-1=-c$ and
$\langle Y,C\rangle=1\ge p^*$, confirming the minus sign above.

Consequences and required receipt:

- **For exclusion of $m=11$** one wants the relaxation to force $p=0$. Note $x=0$
  (all moments zero, $M_{00}=1$) is always feasible: $B_k(0)=C_k$ with the vacuum
  moment block diag$(1,0,\dots,0)$ and zero localizers; all homogeneous equalities
  hold; $p=0$ satisfies the scalar inequalities. Hence $p_{\max}\ge0$ and any valid
  dual satisfies $h\ge0$. An exact certificate of $p_{\max}=0$ is a dual-feasible
  $(Y,\lambda,\mu)$ with $h=0$ **exactly** (in exact rational/algebraic arithmetic, or
  a rigorous interval enclosure whose upper endpoint is $\le0$). A claimed exact dual
  with $h<0$ is impossible (it would contradict the trivial feasible point) and must
  be flagged as a sign/feasibility error.
- **Floating CLARABEL duals** can verify numerically that $h\approx0$, residuals are
  small and eigenvalues are $\ge-\varepsilon$; this is necessary evidence but does not
  prove $p_{\max}=0$. Since the optimum sits on the boundary, dual blocks may have zero
  exact eigenvalues; a floating minimum eigenvalue $-1.9\times10^{-9}$ cannot certify
  PSDness. The producer must supply an exact rational Gram/LDL certificate or a
  rigorous interval enclosure with an error bound strictly smaller than the margin.
- **"Exact dual-eigenvalue receipt":** for each dual block store (i) the exact rational
  or algebraic matrix, (ii) a PSD proof: rational $L$ with $Y=L^*L$ exactly, or exact
  symmetric/skew congruence/LDL$^T$ with nonnegative diagonal pivots, or exact
  characteristic polynomial + Sturm/isolating intervals giving all eigenvalues $\ge0$;
  (iii) its minimum eigenvalue as an exact algebraic/interval quantity; (iv) stationarity
  row residuals and the objective identity in exact arithmetic. A float eigenvalue from
  `numpy.linalg.eigvalsh` or CLARABEL is a *numerical* receipt only.
- **If instead the producer wants a strict Farkas contradiction** at a normalized
  slice $p\ge\varepsilon$, then include the slice explicitly: find
  $\nu\ge0,Y_k\succeq0,\lambda,\mu\ge0$ with
  $\sum_k\langle Y_k,A_{k,i}\rangle+\lambda^TE+\mu^TG=\nu\delta_{i,p}$ and
  $\sum_k\langle Y_k,C_k\rangle<\nu\varepsilon$; equivalently
  $h/\nu<\varepsilon$. This only proves $p_{\max}<\varepsilon$; because a true
  protocol can have $p=1/(49d)$ for arbitrarily large integer $d$, **no fixed
  positive $\varepsilon$ excludes all protocols**. Only an exact $p_{\max}=0$ (or an
  independent theorem bounding $d$) proves the upper bound. A Farkas certificate for
  an infeasible slice is not by itself an $\alpha^*\le10$ proof.
- Store primal and dual objectives and check the sign of the gap:
  $h-p^*\ge0$ for max (within rigorous error bounds). A negative gap beyond error is a
  bug, not a stronger bound.

---

## 5. Upper claim: $\alpha^*(C_7\boxtimes C_7)=10$ (requires $\alpha^*\le10$)

An upper claim must establish **no 11-message entanglement-assisted code exists**.
(Excluding $m=11$ excludes all $m\ge11$ by restricting a protocol to 11 messages.)

### 5.1 Required proof-grade ingredients

- **U1 — validity of the relaxation (mathematical lemma, not just code):** written
  derivation that every true CLMW tuple yields a feasible point of the declared
  degree-4 SDP, with special attention to: $\tau=\operatorname{Tr}/d$, trace cyclicity,
  Hermiticity/conjugation for complex moments, zero-product equalities in all cyclic
  positions, sum identities $H_i=H$, and PSD localizers. Independently test the
  constraints on known exact protocols (§3.8). If the derivation is in Lean or a
  checked symbolic proof, record it; otherwise prose + independent audit.
- **U2 — exact $m=11$ exclusion certificate:** an exact rational/algebraic (or rigorous
  interval) dual-feasible certificate with $h=0$ for the declared SDP, verified
  independently from the producer's blocks; or a checked exact infeasibility proof of
  the $p>0$ feasible set (which implies the same). CLARABEL must have been run and its
  primal/dual residual log supplied, but CLARABEL alone is not the proof.
- **U3 — dual PSD + stationarity + sign receipts:** per §4, with explicit matrices and
  exact PSD proof, correct minus-sign stationarity for plus-convention blocks,
  multipliers' cone signs, objective $h=0$, and an independent reconstruction of the
  blocks from the manifest.
- **U4 — reduction soundness:** independent check of the symmetry group, orbit counts,
  block sizes/multiplicities, and (at least at $m=2,3$ where full matrices are small)
  that block spectra equal the full unreduced moment/localizing spectra; at $m=11$
  compare reduced blocks with reconstructed full blocks at a random feasible point
  within declared tolerance and check Hermiticity/off-block leakage. No restriction to
  symmetric protocols beyond finite-group averaging is allowed.
- **U5 — calibration:** $m=10$ SDP feasible numerically (expected classical Hales;
  CLARABEL status recorded) and the declared relaxation accepts moments of at least
  one genuine 10-message protocol (classical and/or explicit quantum) and one random
  projective quantum-homomorphism state; failure invalidates the relaxation.
- **U6 — negative controls:** self-tests with a wrongly signed dual (should fail
  bound), a dual with one negative eigenvalue (should fail PSD), a perturbed
  stationarity row (should fail), and a brute invalid constraint that rejects a known
  valid protocol (should fail validity).
- **U7 — logic:** combine $\alpha^*\ge10$ (classical 10-code, exact independent set) and
  $\alpha^*\le10$ to claim $\alpha^*=10$. The upper certificate is the hard part;
  record status as `computer-assisted (exact arithmetic)` only if U1–U4 are checked,
  otherwise `numerical`.

### 5.2 What is *not* acceptable for the upper claim

- `CLARABEL status = infeasible` / `NumericalError` / `optimal_inaccurate` without a
  verified certificate.
- SCS-only results, or SCS confirming a CLARABEL failure; any solver's reported
  minimum eigenvalue without exact PSD verification of the boundary dual.
- A numerical **primal** near-feasible point with negative eigenvalue
  ($-1.92\times10^{-9}$ at degree 3) treated as "does not exclude $m=11$" proof or as
  an exact witness.
- A bound $m_{\rm rel}<11$ obtained only by a float bisection or by dropping/adding
  normalization constraints inconsistently; such a threshold is numerical unless
  accompanied by exact dual certificates.
- Restricting to $\vartheta\le...$, projective $\alpha_q=10$, tracial-projective
  bounds, or the Gap Lemma left unproved. (A repaired Gap Lemma proof is a separate
  written-proof possibility and must be exact for indefinite $R_Q$; not an NPA claim.)
- Calling degree-3 constraints degree-4; or claiming clique sums add power at degree 3.

### 5.3 Valid vs invalid constraints at degree 4 (verifier checklist)

Valid and expected (same conventions as degree 3; derive, don't assume):

- $M_{00}=1$, $p\ge0$, $Np\le1$, $a_r,b_r\ge0$, $b_r=0$ on the three closed orbits;
- $S_a=S_b=:S$, $S\le p$ from $N S=\tau(H^2)\le\tau(H)=Np$ using $0\le H\le I$;
- $a_r\le S$, $b_r\le S$ from $\tau(A_aA_b)\le\tau(HA_b)=S$;
- zero products: $b_r=0$ closed; third/fourth moments vanish when a zero-product pair
  appears in a trace-adjacent cyclic position (and products of zero products);
- trace cyclicity, $T_{abc}=T_{bca}=T_{cab}$, $T_{abc}^*=\overline{T_{cba}}$,
  fourth-moment cyclic invariance and Hermitian conjugation;
- PSD moment matrix and every declared localizer matrix for a genuinely PSD localizer.

Not valid unless separately proved (audit flags these as potential over-strengthening):

- $S=1$, $p=1/49$ or any partial rescaling at degree $\ge3$;
- $H=I/d$ (i.e. $H$ scalar), $A_{i,u}^2=A_{i,u}$ projectivity, commutation, or
  $A_{i,u}A_{i,v}=0$ on non-confusable pairs;
- $T_{abc}=0$ merely because a non-adjacent pair is zero (only cyclic adjacent zero
  pairs kill the trace); treating complex moments as real;
- assuming all pair entries nonnegative for products that are not PSD (for PSD $A,B$,
  $\operatorname{Tr}(AB)\ge0$ is fine, but arbitrary products of $>2$ PSD matrices are
  not necessarily real/nonnegative);
- "localizing by clique sum" as a new constraint when it is a sum of site localizers.

---

## 6. Lower claim: $\alpha^*(C_7\boxtimes C_7)=11$ (explicit code witness)

A lower bound requires an explicit 11-message zero-error entanglement-assisted code.
Recommended exact-witness forms (all mathematically equivalent to CLMW):

- **CLMW operator form:** finite $d$, PSD $H=\rho$, $\operatorname{Tr}H=1$,
  PSD $\rho_i^u$ ($i=1..11$, $u\in\mathbb Z_7^2$) with
  $\sum_u\rho_i^u=H$ and $\rho_i^u\rho_j^v=0$ for $i\ne j$, $u\simeq v$
  (closed neighbourhood: $u=v$ or cyclic Chebyshev distance $1$).
- **Frame/rank-one form (preferred exact form):** rank $r$, vectors
  $w_i^u\in\mathbb C^r$ (or rational vectors after clearing denominators),
  $\sum_u w_i^u(w_i^u)^\dagger=\rho$ (same for every $i$), and
  $(w_i^u)^\dagger w_j^v=0$ for $i\ne j$, $u\simeq v$. Then
  $\beta_i^u=w_i^u(w_i^u)^\dagger$ gives a CLMW witness; $\rho\succeq0$ and
  $\operatorname{Tr}\rho=1$ after normalization. Rank-one WLOG is proved: decompose
  PSD $\beta$'s into rank-one summands; all conditions are preserved.
- **Schmidt/POVM form:** integer rank $r\ge1$, positive weights $\lambda$ with
  $\sum_k\lambda_k=1$, $\rho=\operatorname{diag}(\lambda)$, PSD POVM effects
  $A_i^u\succeq0$ with $\sum_uA_i^u=I_r$, and state-weighted orthogonality
  $A_i^u\rho A_j^v=0$ (equivalently $\beta_i^u\beta_j^v=0$) for $i\ne j$,
  $u\simeq v$. Be careful with transposes; prefer the $\beta$ form.

Required manifest and checks:

- **L1:** exact $m=11$, explicit vertex list/order (49 vertices in $\mathbb Z_7^2$),
  confusability mask (441 ordered pairs, 196 edges), all message labels $0..10$.
- **L2:** matrix/vector data stored as explicit rationals/integers (JSON strings
  `"p/q"` or integers), or `.npy/.npz` with dtype, shape and SHA-256; exact
  reconstruction from the listed data, no float-only coordinates.
- **L3:** dimensions/ranks and normalization: $d$ or $r$, $\operatorname{Tr}\rho=1$,
  PSD $\rho$; for each message $i$, $\sum_u\beta_i^u=\rho$ exactly.
- **L4:** PSD of every $\beta_i^u$ (for rank-one form automatic if written
  $w w^\dagger$; otherwise exact rational Gram/LDL or rigorous interval).
- **L5:** zero products $\beta_i^u\beta_j^v=0$ for every $i\ne j$ and every
  $u\simeq v$ (closed neighbourhood). Equivalently all inner products
  $(w_i^u)^\dagger w_j^v=0$ in frame form. Do not confuse with the single-POVM
  condition $(P)$ or with non-confusable orthogonality.
- **L6:** all arithmetic exact (rational/algebraic) for a proof-grade claim; a
  floating-point solution with orthogonality residual $<10^{-12}$ is **numerical only**
  (necessary check, not probative). A numerical solution can be promoted only by an
  exact algebraic/rational lift checked with exact arithmetic.
- **L7:** separate independent verifier script + deterministic run log; no reliance on
  producer's residual declarations; recompute from raw arrays.
- **L8:** combine with upper bound $\alpha^*\le11$ (Beigi: $\alpha^*(G)\le\vartheta(G)$
  and $\vartheta(C_7)^2=11.006915699\ldots<12$; prove/verify the strict inequality in
  exact/algebraic or rigorous interval arithmetic) to conclude $\alpha^*=11$.
  Note $\alpha^*\in\{10,11\}$ is already known; an exact 11-code settles it.

What does **not** prove $\alpha^*=11$: a feasible degree-4 NPA primal pseudo-moment at
$m=11$, a positive-$p$ point, a numerical POVM search minimum with nonzero residual, or
a projective/maximally-entangled code with $m=11$ (projective $\alpha_q$ is known 10).

---

## 7. Necessary-but-non-probative vs probative evidence

| Evidence | Status |
|---|---|
| CLARABEL `optimal` / `optimal_inaccurate` / `infeasible` status, iterations, gap | necessary numerical check; **not a proof** |
| Unscaled and column-scaled primal residuals, equality residuals, per-block min eigenvalues | necessary numerical; **not a proof** |
| SCS fixed-$p$ near-feasible witness with min eig $-1.92\times10^{-9}$ | numerical evidence only; not feasible, not a code |
| Numeric dual objective $h\approx0$, dual min eig $\ge-\varepsilon$, gap small | necessary numerical; **not exact dual certificate** |
| CLARABEL-generated dual matrices + exact rational arithmetic PSD/stationarity/objective proof | probative (with relaxation-validity proof) |
| Rational dual Gram factor $Y=L^*L$ and exact stationarity/objective identity ($h=0$) | probative exact certificate |
| Rigorous interval enclosure with error bound strictly below margins | probative if interval library/algorithm audited; boundary $h=0$ needs exact rationalization |
| Floating POVM code with orthogonality residual $<10^{-12}$ | numerical witness; not probative |
| Exact rational/algebraic POVM code with exact inner products, sums, PSD | probative |
| Written/Lean derivation that every CLMW protocol satisfies the relaxation | probative for validity |
| Gaps/inequalities with Indefinite $R_Q$ (Gap Lemma) | only exact written proof; not inferred from numerics |
| Projective NPA-(1+AB), $\alpha_q$ bounds, $\vartheta$ bounds, closed buckets 1–37 | different objects / not upper bounds for $\alpha^*$ |

---

## 8. Traps the verifier must explicitly reject

1. **SCS-only / residual overshoot.** SCS status `optimal` does not mean feasible:
   the degree-3 $p=0.0005$ point has min block eigenvalue $-1.92\times10^{-9}$ (passing
   a chosen $10^{-8}$ tolerance is not PSD). The earlier campaign (`p6_w03`) recorded
   SCS reporting `optimal` on 12 infeasible fixed-$t$ duals and both CLARABEL and SCS
   returning `optimal` on infeasible LMIs under $10^{-3..}10^{-6}$ scale disparity.
   Do not turn a tolerance into an exact inequality.
2. **Solver failure ≠ infeasibility.** CLARABEL `NumericalError`/`SolverError` at
   degree-3 $m=11$ is neither an exclusion nor a feasibility proof; likewise
   `optimal_inaccurate` at $m=10$.
3. **Dual sign/objective direction.** With $C_k+\sum x_iA_{k,i}\succeq0$, valid upper
   dual uses $-c_i$ in stationarity and $h=\sum\langle Y_k,C_k\rangle$; a positive
   dual objective is an upper bound; a negative dual objective contradicts the trivial
   $p=0$ feasible point and signals a bug. CVXPY `dual_value` already returns the
   minus-sign convention (empirically $\langle Y,A\rangle=-1$, $\langle Y,C\rangle=1$
   for a toy max-$p$ SDP with $p^*=1$).
4. **Normalization/scaling.** No partial rescaling at degree $\ge3$; $\tau(1)=1$ and
   $M_{00}=1$ fixed; keep $p,S$ free; do not silently drop valid bounds such as
   $S_a=S_b$, $S\le p$, $a_r,b_r\le S$ (dropping valid bounds weakens the relaxation
   and can blur exclusion); do not impose invalid scalar $H$ relations ($S=Np^2$) or
   projectivity. A true code has $p=1/(49d)$ with $d$ unbounded, so excluding only
   $p\ge\varepsilon$ for one positive $\varepsilon$ does not exclude all codes.
5. **Tolerances and conditioning.** Record raw absolute/relative residuals and
   scales; compare reduced blocks against full unreduced matrices at small $m$ and at
   $m=11$; check Hermiticity, imaginary-part, off-block leakage, and symmetric/
   Hermitian eigenvalue convention; beware column equilibration hiding a bad block.
6. **Symmetry-reduction completeness and labels.** $D_4$ $B_1/B_2$ labels may be
   swapped across implementations; the $E$ irrep is 2-dimensional (Complex +i basis or
   real pair); multiplicities must sum to $10+3+6+6+2\cdot12=49$; the ten localizing
   block sizes at degree 3 are $21,10,6,3,12,6,12,6,24,12$, sum 112. Verify orbit
   counts / reconstruction, don't trust the producer's basis naming.
7. **Clique localizers.** Linear clique sums are sums of site localizers at degree 3
   (and any level); they add no PSD constraint. At degree 4 they only matter via
   genuinely quadratic PSD localizers (squares/sums of squares of degree-1 sums such
   as $B_Q^2$, $(H-B_Q)^2$) or an extended monomial basis; verify they involve fourth
   moments and are not implied by the lower-level constraints. Check $Q$ is actually a
   clique under cyclic Chebyshev confusability.
8. **Moment reality/conjugation.** Third/fourth moments are complex in general; only
   reversal-fixed orbits are real; cyclic trace rotation and conjugate-transpose
   Hermiticity must be imposed correctly. Do not kill moments with a non-adjacent zero
   pair (only cyclic-adjacent zero products force a trace to vanish).
9. **Zero-product operator vs trace equivalence.** For PSD $A,B$,
   $\operatorname{Tr}(AB)=0\iff AB=0$; at higher degree the operator zero product
   $A_i^uA_j^v=0$ implies all moments where that pair is cyclically adjacent vanish,
   but does not imply arbitrary other orderings vanish. In the POVM/Schmidt lower
   witness, the state-weighted condition is $\beta_i^u\beta_j^v=0$ (or
   $A_i^u\rho A_j^v=0$), not merely $\operatorname{Tr}(\rho A_i^uA_j^v)=0$? note PSD
   equivalence holds for $\rho^{1/2}A_i...$, use the exact definition; and do not
   impose orthogonality within one message or on non-confusable different messages.
10. **Projective vs unrestricted confusion.** $\alpha_q\le\alpha^*$, so projective
    NPA-(1+AB) / $\alpha_q=10$ does not upper-bound $\alpha^*$; likewise tracial
    projective numbers are not $\alpha^*$. The degree-3 SCS point is not an operator
    tuple and not a code.
11. **Level confusion.** Degree-2 threshold is $\vartheta(C_7)^2=11.0069\ldots>11$;
    degree-3 is numerically near-feasible at $m=11$ and cannot certify 10; a claim
    called "degree-4" must actually contain fourth-moment coordinates and new PSD
    blocks/constraints not present at degree 3.
12. **Provenance/artifacts.** Require runnable producer script and captured output,
    hashes for `.npy/.npz`, no float-only rational witnesses, no solutions copied from
    another pod (Round-1 isolation), no edits to `checks/verify_lower_and_quantum.py`,
    no `__pycache__`/stray binaries, and mandatory interpreter/environment string.
13. **Status inflation.** A manifest field `status: proved` without exact certificate
    must be downgraded to `numerical`; prose-only claims are discarded at sync. The
    verifier must output per-check PASS/FAIL and a `probative` flag, not just a single
    solver-status field.

---

## 9. Verifier interface and self-tests (recommendation for the lead's verifier)

Suggested CLI (final authority is `checks/README.md`):

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --selftest
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --quantum <pod4_manifest_dir> --json <out.json>
```

Acceptance logic for a quantum manifest (all `probative` gates required for a proof):

1. Parse + validate manifest schema; locate producer scripts/outputs; verify hashes;
   detect `SCS`-only claims (reject for upper proof), require CLARABEL log.
2. Independently rebuild the declared graph, sites, confusability mask, symmetry
   action/orbits/blocks; verify calibration/validity tests and structural checks.
3. For an upper claim: verify exact/interval dual certificate (PSD via rational
   Gram/LDL or exact eigenvalues; stationarity sign; multipliers; objective $h\le0$;
   exact $p_{\max}=0$); verify the declared relaxation's validity derivation and
   m=10 sanity; output `alpha_star_upper = 10` only if all probative checks pass;
   otherwise mark `numerical only`.
4. For a lower claim: verify exact/interval POVM operator witness (dimensions,
   Hermiticity/PSD, sums, zero products for all confusable pairs); output
   `alpha_star_lower = 11` only if exact; numeric residual $<10^{-12}$ is reported as
   `numerical_witness`, not proof.
5. Self-tests must include intentional failures: wrong dual sign, one negative
   eigenvalue in a dual block, perturbed stationarity row, SCS-only manifest, float
   POVM with residual $>10^{-12}$ / wrong graph mask / missing zero product, and an
   invalid extra constraint that rejects a known good protocol.

Suggested per-check output fields: `id`, `name`, `pass`, `probative` (bool),
`kind` (`structural|numerical|exact|interval|logic`), `detail`, `tolerances`,
`residuals`, `hashes`.

---

## 10. Evidence from the read-only structural probe (`audit_probe.py`)

Command (from the agent directory):

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_probe.py
```

Result: **21 checks, 21 PASS, 0 FAIL** (`probe_output.json`). Main independent values:

- prior close verifier summary: 38 PASS / 0 FAIL; degree-3 `npar=392` (21 level-1 +
  371 third), ten block sizes `[21,10,6,3,12,6,12,6,24,12]` summing 112;
- degree-3 $m=10$ CLARABEL `optimal_inaccurate`, $p=0.02040816326787014\approx1/49$;
- degree-3 $m=11$ CLARABEL `SolverError`; SCS $p=0.0005$ min block eig
  $-1.9203529896092504\times10^{-9}$ (not exact feasible); level-1 full dimension
  540; $m_*=11.006915699018135$;
- graph: 49 vertices, closed neighbourhood size 9 (ordered confusable pairs 441),
  unordered edges 196;
- $D_4$ closed group of order 8; fixed-point counts `[49,1,1,1,7,7,7,7]`;
  character orthonormality PASS; multiplicities exactly
  $(10,3,6,6,12)$ with $10+3+6+6+2\cdot12=49$;
- pair orbits: 10 orbits with counts `[1,4,4,4,4,8,8,4,8,4]`; closed orbits exactly
  `(0,0),(0,1),(1,1)`;
- ordered vertex-triple orbits 325; cyclic orbits 109; reversal-fixed 37 in each
  family; zero-product orbit kills 117 (two-equal) and 55 (all-distinct); nonzero
  third-moment counts $(109,208,54)$, total 371, plus 21 = 392;
- tiny CLARABEL SDP (`max p` s.t. `[[1,p],[p,1]] >> 0, p>=0`, optimum $p^*=1$):
  CVXPY `dual_value` $Y=\begin{pmatrix}0.5&-0.5\\-0.5&0.5\end{pmatrix}$ (PSD,
  min eig $+1.25\times10^{-11}$), $\operatorname{Tr}(YC)=1.000000000011$,
  $\operatorname{Tr}(YA)=-0.999999999986=-1$. This empirically confirms the minus-sign
  plus-convention dual rule in §4.

No `__pycache__` or `.pyc` created (`-B`), no writes outside this agent directory.

---

## 11. Verdict on the current state and remaining blockers

- **Current state:** `10 <= alpha*(C7⊠²) <= 11` remains open. The existing degree-3
  NPA-2 run gives no certificate of exclusion and no code; its SCS near-feasible point
  is numerical only. There is **no dual certificate code or stored dual** in either
  previous campaign.
- **For Pod 4 upper:** the burden is a **degree-4 exact/interval dual certificate for
  $p_{\max}(m=11)=0$**, plus a validity proof of the degree-4 relaxation including
  truthful treatment of clique localizers, plus a CLARABEL run and $m=10$ calibration.
  Floating residuals, solver statuses, SCS confirmations, and named "clique localizers"
  that are sums of site localizers are rejected as proofs.
- **For Pod 4 lower:** the burden is an **explicit exact 11-message code** (rational/
  algebraic POVM or frame vectors) verified by exact inner products/sums/PSD; a
  floating residual $<10^{-12}$ is only numerical evidence.
- **Blockers/limitations of this audited review:** the exact degree-4 moment basis and
  block sizes are not yet fixed by Pod 4, so the verifier must key checks to the
  declared manifest and independently reconstruct; no degree-4 script was read (none
  existed in the read-only prior sources). The exact-rational/interval PSD machinery
  is a requirement to be implemented in the final verifier; this task only specifies
  it. The existing `checks/verify_lower_and_quantum.py` was not edited.
