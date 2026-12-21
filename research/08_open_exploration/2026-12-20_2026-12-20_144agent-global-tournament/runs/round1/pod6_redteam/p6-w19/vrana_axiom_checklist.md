# Vrana five-axiom certification checklist (Target (b), map §5)

**Worker:** p6-w19 (Pod 6 adversarial red-team)  
**Purpose:** at sync, decide whether a Species-2 candidate is a *real* functional / convex-corner family \(G \mapsto C(G)\) or merely nine numbers that happen to pass the 60-second gate.

**Authoritative sources used**
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` §5 Target (b), lines 102–114 (the five axioms below); §4 lines 79–89 (Vrana affine-cone signature / squeeze); header line 4 (certified sandwich).
- Preceding repository audit `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_audit.md` lines 34–80 (Vrana S1–S4, P1–P4, C1–C4 equivalence) and `notes/literature.md` §1.1 (Vrana arXiv:1903.01857v1 exact axiom text).
- `COMMON_BRIEF.md` §A.2 (Species-2 gate) and `checks/verify_candidate.py`.

> **Two-level warning.** Passing `checks/verify_candidate.py` Species 2 only shows nine numbers satisfy the gate's numerical inequalities. It does **not** define a function on graphs other than the nine gate graphs and does **not** check any of the five axioms below. The checklist therefore has two parts: (0) definition/computability evidence, then (1)–(5) the five axioms.

---

## 0. Preconditions before any axiom can even be audited

A candidate must supply, in the manifest `definitions` and/or an attached document:

- [ ] **Domain and well-definedness.** A rule defining \(\phi(G)\) (equivalently \(C(G)\), or \(F(G,P)\)) for *all finite simple graphs* \(G\) up to isomorphism (or a stated domain closed under the operations below: disjoint union, strong product, complement of homomorphic images used in axiom 3). A table of nine values alone is **not** a definition.  
  *Evidence required:* explicit formula/algorithm/minimax/linear-program/SDP/corner description; proof it is isomorphism-invariant (orientation-dependent rules fail; `theory_audit.md` §4.3).
- [ ] **Meaning of the product keys.** State explicitly that `C5_sq` \(=\phi(C_5\boxtimes C_5)\), `C7_sq` \(=\phi(C_7\boxtimes C_7)\), `C7_x_Cbar7` \(=\phi(C_7\boxtimes\overline{C_7})\), and define \(\overline{C_7}\), \(\overline{K_m}\) (empty graph on \(m\) vertices). `axiom_panel.py`'s manifest text lint flags absence of strong-product language.
- [ ] **Normalization / disjoint-union behaviour.** State whether the object is a Zuiddam/Vrana spectral point (additive on disjoint union, multiplicative on strong product, \(\phi(K_1)=1\), contravariant monotone) or a convex-corner family \(C(G)\) (axioms C1–C4 of `theory_audit.md` lines 58–63, equivalent to Vrana Thm 5.10).  
  *Known anchors for any genuine spectral point* (`theory_audit.md` lines 65–75): \(\phi(G)\ge\alpha(G)\), \(\phi(K_n)=1\), \(\phi(\overline{K_m})=m\) **exactly** (not just \(\ge m\)), and \(\phi(G)\le\overline{\chi}_f(G)\), hence \(\phi(C_5)\le5/2\), \(\phi(C_7)\le7/2\), \(\phi(\overline{C_7})\le7/3\).
- [ ] **Certificate/derivation of the nine numbers.** Exact rational/algebraic values, or a reproducible computation with residuals; no "because it passes the gate". Values asserted by hand are a red flag even if all nine pass.

A Species-2 gate pass is only **provisional eligibility** for this audit. A candidate that supplies only nine numbers should be judged **not a functional** regardless of gate status.

---

## 1. Validity — \(C(G)\subseteq \operatorname{STAB}(G)^\circ\)

**Map §5 Target (b) axiom 1 (line 104):**
\[
 C(G)\subseteq \operatorname{STAB}(G)^\circ=\{b\ge0:\textstyle\sum_{v\in I}b_v\le1\ \forall I\in\mathcal I(G)\}.
\]

**What it means.** Every vector in the corner body is dominated by a fractional stable-set packing; equivalently the entropy/minimax bound \(F_C(G,P)=\min_{b\in C(G)}\sum_v P_v\log_2(1/b_v)\) is an upper bound on \(\Theta(G)\) (and on \(\alpha(G)\)). For a graph functional this is the \(\phi\ge\alpha\) direction together with the anti-blocking/downward-closed structure of \(C(G)\).

**Evidence required to certify**
- [ ] Explicit definition of \(C(G)\) for every graph in the domain (or a proof that the candidate's rule yields a nonempty anti-blocking subset of \(\operatorname{STAB}(G)^\circ\)).
- [ ] Proof of containment \(C(G)\subseteq\operatorname{STAB}(G)^\circ\) for **all** graphs, not just finite checks. For a polyhedral/inequality description, a certificate per independent set family (or a proof that each defining inequality is implied by the facet inequalities \(\sum_{v\in I}b_v\le1\)).
- [ ] Non-vacuity: exhibit a nonzero \(b\in C(G)\) (otherwise the minimax bound is \(+\infty\) and the nine values are meaningless).
- [ ] Downward closure / anti-blocking: \(0\le b'\le b\in C(G)\Rightarrow b'\in C(G)\). If \(C(G)\) is given only by finitely many test vectors, say so.
- [ ] For the nine gate graphs: verify the numerical shadows are compatible with validity, i.e. \(\phi(H)\ge\alpha(H)\) for the tabulated \(H\): \(\phi(C_5)\ge\sqrt5\) (gate), \(\phi(C_5^{\boxtimes2})\ge5\), \(\phi(C_7^{\boxtimes2})\ge10\), \(\phi(C_7\boxtimes\overline{C_7})\ge7\), \(\phi(C_7)\ge3.258840066218353\) (Lean lower bound; audited \(d=700\): \(3.2588407547461085\)). The shared gate checks none of these except \(C_5\ge\sqrt5\) and the \(K_m\) cases. *A gate-passing table can violate them (p6-w19 W4, W5, W7).*

**Red flags / failure modes**
- Nine values only, no body/family defined on any other graph.
- Using \(\alpha(C_5)=2\) as an *upper* bound on \(\phi(C_5)\): that would contradict Gate 2 \(\phi(C_5)\ge\sqrt5\approx2.236\); \(\alpha\) is a lower anchor, not an upper bound.
- Validity only checked at \(n=1\) while claiming all powers (the gate's product entries are merely \(\le\) checks; lower validity bounds at \(n=2\) must be argued separately).
- Claiming \(C(\overline G)=C(G)^\circ\) (self-polarity) as a substitute for validity or as an obstruction: map line 108 notes self-polarity is *not* the blocker; \(\ell_2\)-Bessel symmetry is.

**Verdict template**
`PASS` only if all boxes above are checked with an all-graph proof or exact certificate; `MISSING` otherwise. A gate pass does not earn this box.

---

## 2. Kronecker Closure — \(C(G)\otimes C(H)\subseteq C(G\boxtimes H)\)

**Map §5 Target (b) axiom 2 (line 105):**
\[
 C(G)\otimes C(H)\subseteq C(G\boxtimes H).
\]
(Here \(C(G)\otimes C(H)\) is the tensor product of convex anti-blocking bodies; Vrana's (C2) in `theory_audit.md` line 61 adds the dual inclusion \(C_f(G\boxtimes H)\subseteq(C_f(G)^*\otimes C_f(H)^*)^*\), and Kronecker closure must hold for **all pairs** and all powers.)

**What it means.** The corner family is compatible with the strong product; for graph functionals it becomes submultiplicativity/exact multiplicativity under \(\boxtimes\) and underpins \(\phi(G\boxtimes H)\le\phi(G)\phi(H)\). The base value bound at \(n=1\) is not enough: the axiom is an all-pairs tensor inclusion.

**Evidence required to certify**
- [ ] Precise definition of the tensor product \(K\otimes L\) used, and of the dual/antiblocker if invoking (C2).
- [ ] Proof of inclusion for **all** graphs \(G,H\) (or all in the stated domain), not just the three products in the gate. If \(C(G)\) has a finite inequality description, verify tensor inclusion by bilinear/PSD/exact-arithmetic certificate or a general theorem.
- [ ] Check the three tabulated products directly as necessary shadows: \(\phi(C_5^{\boxtimes2})\le\phi(C_5)^2\), \(\phi(C_7^{\boxtimes2})\le\phi(C_7)^2\), \(\phi(C_7\boxtimes\overline{C_7})\le\phi(C_7)\phi(\overline{C_7})\). The gate checks these.
- [ ] Check **higher powers / cross-graph products** beyond the nine keys: \(C_5^{\boxtimes4}, C_7^{\boxtimes3}, C_7^{\boxtimes2}\boxtimes\overline{C_7}^{\boxtimes2}, C_5\boxtimes C_7,\dots\). The gate does not. For an exact spectral point (S2) equality \(\phi(G\boxtimes H)=\phi(G)\phi(H)\) is required; the gate's \(\le\) allows strict slack (p6-w19 W6 passes the gate and all proved/map checks with strict product slack).
- [ ] Complement lock at \(n=2\): \(\phi(C_7^{\boxtimes2})\phi(\overline{C_7}^{\boxtimes2})\ge49\) and \(\phi(C_5^{\boxtimes2})\phi(\overline{C_5}^{\boxtimes2})\ge25\); untabled complement-square values must be defined/computed. Note the gate only checks complement duality at \(n=1\).
- [ ] Show closure is not just a finite-level fit: prior audits warn that finite-\(n\) compatibility does not imply the all-\(n\) tensor inclusion (map §5 lines 112, 114; `theory_audit.md` §4.2 item 3).

**Red flags / failure modes**
- Only nine values, no statement for other graphs or higher powers.
- Proposing \(C(G)\) separately at each graph with no tensor product definition.
- Confusing the gate's three inequalities with a proof of C2; they are necessary shadows at three pairs only.
- Allowing strict slack in all three product entries while calling the object "multiplicative": gate-allowed, but not exact Vrana S2.
- Known closed families that fail Kronecker/tensor closure are listed across Buckets 1–28 (e.g. Bucket 5 Krein blow-up at signature (2,2), Bucket 10 non-self-dual cones, Bucket 24 conic Bessel); a candidate must state concretely how it breaks the closed assumption.

**Verdict template**
`PASS` only with an all-pairs proof/certificate plus the tabulated product consistency; `GATE-ONLY` if only the three inequalities are checked; `FAIL` on any strict violation or untabled closure claim.

---

## 3. Co-homomorphism Contravariance — \(f:G\le H\Rightarrow b\circ f\in C(G)\)

**Map §5 Target (b) axiom 3 (line 106):**
\[
 f:G\le H\ \Longrightarrow\ b\circ f\in C(G)\quad\text{for all }b\in C(H).
\]
Equivalently, Vrana's (P4)/(S3) contravariant monotonicity: if \(\varphi:\overline H\to\overline G\) is a graph homomorphism and \(P\in\mathcal P(V(H))\), then \(F(H,P)\le F(G,\varphi_*P)\); at uniform points \(f:G\le H\Rightarrow\phi(G)\le\phi(H)\) for the co-order.

**Critical direction (verified in prior audit).** There is an ordinary homomorphism \(C_7\to C_5\) (closed walk of length 7 in \(C_5\), e.g. \(0,1,0,1,2,3,4\)); using ordinary homomorphisms in the wrong direction would demand \(\phi(C_7)\le\phi(C_5)\), contradicting known values \(\Theta(C_7)>2.5\ge\phi(C_5)\). The correct co-order (`theory_audit.md` lines 43–48) is:
\[
 \overline{C_7}\le C_5\iff C_7\to\overline{C_5}\cong C_5,\qquad
 C_5\le C_7\iff C_5\to\overline{C_7},
\]
both true (e.g. \(C_5\to\overline{C_7}\) via the 5-cycle \(0,2,5,1,4\)). Hence every spectral point satisfies
\[
 \phi(\overline{C_7})\le\phi(C_5)\le\phi(C_7),
\]
and with the map line 83 squeeze \(\phi(\overline{C_7})\le\phi(C_5)\le2.5\), plus the Vrana maximum-point bound \(\phi(\overline{C_7})\le\overline{\chi}_f(\overline{C_7})=7/3\).

**Evidence required to certify**
- [ ] A precise definition of the order \(\le\) used (co-homomorphism of complements \(f:\overline H\to\overline G\), not ordinary homomorphism) and a proof that the body family transforms by pullback: \(f^*C(H)\subseteq C(G)\).
- [ ] Proof for **all** co-homomorphisms in the domain (or a general pullback argument from the definition), not only the chain \(\overline{C_7}\le C_5\le C_7\).
- [ ] Explicit verification of the known co-homomorphisms used: \(C_7\to C_5\), \(C_5\to\overline{C_7}\); and the resulting numerical ordering of the nine values: \(\phi(\overline{C_7})\le\phi(C_5)\le\phi(C_7)\).
- [ ] Other universal co-order checks: \(\phi(K_n)=1\), \(\phi(\overline{K_m})=m\), \(\phi(P_6)=3\), \(\phi(\overline{P_6})=2\), \(\phi(G)\ge\alpha(G)\) via \(\overline{K_{\alpha(G)}}\le G\). If the candidate's nine values fail any of these where defined, it is not a spectral point. The gate checks only \(Kbar_m\ge m\) (allows \(>m\); p6-w19 W6).
- [ ] Consistency of the manifest with the direction: any claim of ordinary homomorphism monotonicity in the wrong direction is a red flag.
- [ ] For a probabilistic refinement: verify concavity in \(P\) and the P1/P2/P3/P4 package (`theory_audit.md` lines 50–58), since a spectral point is equivalent to a Vrana refinement; the corner axioms alone at \(n=1\) are weaker.

**Red flags / failure modes**
- Only checking the three-order chain numerically; ignoring pullback for arbitrary \(f\).
- Wrong order direction (ordinary \(C_7\to C_5\) used to infer \(\phi(C_7)\le\phi(C_5)\)).
- Gate-passing tables violating the ordering exist: p6-w19 W1 (\(C_5=2.24<\overline{C_7}=2.30\)), W2 (\(C_5=2.6>2.5\)), W7 (\(C_5=3.1>C_7=3.0\)); the gate does not check ordering.
- \(Kbar_m>m\) (W6): gate-allowed, incompatible with exact normalization \(\phi(K_1)=1\) + additivity S1.

**Verdict template**
`PASS` only with all-graph pullback/monotonicity proof and all known co-order values; `GATE-ONLY` if only the nine numbers satisfy the gate; `FAIL` on wrong-direction claims or ordering violations.

---

## 4. \(C_7\) Bulge — \(c\mathbf 1\in C(C_7)\) for some \(c\in(0.301417,\ 0.306858]\)

**Map §5 Target (b) axiom 4 (line 107):**
\[
 c\mathbf 1\in C(C_7)\quad\text{for some }c\in(0.301417,\ 0.306858].
\]
Numerically \(0.301417\approx1/\vartheta(C_7)\) and \(0.306858\approx1/3.25884\); the bulge is the statement that the uniform corner on \(C_7\) extends beyond the Lovász corner \(C_\vartheta(C_7)=\operatorname{TH}(\overline{C_7})\) (which has uniform radius \(1/\vartheta(C_7)\approx0.3014166\)), forcing some spectral point with \(\phi(C_7)<\vartheta(C_7)\).

**Evidence required to certify**
- [ ] Explicit \(c\) (exact rational or algebraic number) and a proof/certificate that \(c\mathbf 1\in C(C_7)\). If \(C(G)\) is defined by an inequality list, verify all defining inequalities; at minimum validity requires \(3c\le1\) since \(\alpha(C_7)=3\), which the interval satisfies \((0.306858<1/3\approx0.333333)\).
- [ ] A proof that this \(C(C_7)\) is strictly larger than the Lovász theta corner on the uniform ray: \(c>1/\vartheta(C_7)\approx0.30141661\). Simply restating the interval is not evidence.
- [ ] A derivation of the dual/minimax value: \(F_C(C_7,u_7)\ge\log_2(1/c)\) (or \(\phi(C_7)\le1/c<3.317667\)), with exact arithmetic or an exact certificate; identify the dual optimizer/certificate showing the bulge survives all validity inequalities.
- [ ] Cross-check that the corner family definition actually realizes this \(C(C_7)\) (not a separate number wired only at this graph), and that the nine values are consistent: \(\phi(C_7)\) must be in \([3.258840066218353,\vartheta(C_7))\approx[3.25884,3.317667)\) (and below the audited d=700 ceiling \(3.2588407547461085\) only if the stronger lower checkpoint is accepted).
- [ ] All-graph definition of the family from axiom 0; otherwise the bulge on \(C_7\) is an isolated assertion.
- [ ] If the candidate claims the bulge is produced by a new mechanism, state the closed bucket among Buckets 1–28 it most resembles and which closed assumption it breaks (COMMON_BRIEF §A.1); fixed-level SDP, \(\ell_2\)/Hilbert norm, field/submodular Haemers, degree-2 RLT/Shor LP, and scalar 3-tensor functor routes are auto-rejected.

**Red flags / failure modes**
- Just quoting \(c\) in the interval with no body/certificate: nine numbers dressed up.
- Claiming \(\phi(C_5)\le\alpha(C_5)=2\) to squeeze \(C_5\): contradicts Gate 2; the correct upper anchor is \(\overline{\chi}_f(C_5)=5/2\) (map line 83 / `theory_audit.md` lines 69–71).
- Setting \(\phi(C_7)=3.31\) without accounting for complement duality \(7/\phi(C_7)\le\phi(\overline{C_7})\) (with \(C_7=3.31\), \(\phi(\overline{C_7})\ge2.1148036253776437\)).
- Bulk of the map §5 Target (b) work: \(C_7\) bulge must coexist with Kronecker closure at all powers; cross-graph pinches (map lines 110–112) leave the bulge unobstructed only until the \(C_7\boxtimes\overline{C_7}\) diagonal if \(C(\overline{C_7})=\operatorname{TH}(C_7)\) pins \(3.317667\).

**Verdict template**
`PASS` only with an explicit \(c\), an all-graph corner definition, and a proof/certificate of \(c\mathbf1\in C(C_7)\) (plus consistency with the nine values); `ASSERTED-ONLY` if the interval is just quoted from the map; `FAIL` if \(c\le1/\vartheta(C_7)\) or the corner is only the theta corner.

---

## 5. \(\overline{C_7}\) Shrink — uniform radius \(c(\overline{C_7})\le\frac1{7c(C_7)}<0.473952\) (down to \(0.46555\))

**Map §5 Target (b) axiom 5 (line 108):**
\[
 c(\overline{C_7})\le\frac1{7c(C_7)}<0.473952\quad(\text{down to }0.46555).
\]
Numerically \(1/(7\cdot0.301417)\approx0.4739518\) (theta corner radius \(1/(7\vartheta(C_7))=1/\vartheta(\overline{C_7})\approx0.4739525\)); \(1/(7\cdot0.306858)\approx0.4655480\). Map note: self-polarity \(C(\overline G)=C(G)^\circ\) is **not** itself the blocker—a bulge on \(C_7\) automatically polars to a dent on \(\overline{C_7}\); \(\ell_2\)-Bessel symmetry between \(E\) and \(\overline E\) is the true blocker.

**Evidence required to certify**
- [ ] Definition of the uniform radius \(c(G):=\max\{c\ge0:c\mathbf1\in C(G)\}\) (or the map's exact convention) and a proof that \(c(\overline{C_7})>0\) so the quantity is meaningful.
- [ ] Explicit upper bound \(c(\overline{C_7})\le1/(7c(C_7))\) from complement duality/Prop. 4.2 or from the body definition; exact arithmetic verification for the candidate's \(c(C_7)\). Note the lower bound of the squeeze \(7/\phi(C_7)\le\phi(\overline{C_7})\) is the gate's complement-duality check; the shrink statement is about the corner radius / upper side, not just \(\phi(\overline{C_7})\ge7/\phi(C_7)\).
- [ ] A separating/dual certificate that no larger uniform vector lies in \(C(\overline{C_7})\): exhibit a dual functional (validity inequality, blocking vector, or minimax dual) violated by \((c(\overline{C_7})+\varepsilon)\mathbf1\) for every \(\varepsilon>0\), or prove \(c(\overline{C_7})\le\) the claimed number exactly.
- [ ] Show the bound is strictly below the theta/Lovász value \(1/\vartheta(\overline{C_7})\approx0.4739525\) (or below \(0.473952\) as stated), i.e. the candidate actually breaks the \(\ell_2\)-Bessel/self-polar symmetry; a corner saturating \(C(\overline{C_7})=\operatorname{TH}(C_7)\) does not.
- [ ] Consistency of the nine values: \(\phi(\overline{C_7})\in(2.109916264174742,\,7/3]\approx(2.109916,2.333333]\), and ordering \(\phi(\overline{C_7})\le\phi(C_5)\le2.5\). Gate-passing tables can violate these: p6-w19 W1 (\(C_5<\overline{C_7}\)), W3 (\(\overline{C_7}=2.45>7/3\) while still satisfying map squeeze), W4, W7.
- [ ] Cross-graph pinch evidence (map lines 110–112): the shrink must survive \(C_7\boxtimes\overline{C_7}\) and all powers; checking only \(n=1\) is insufficient. Note map line 112: only the diagonal \(\Delta\) of \(C_7\boxtimes\overline{C_7}\) pins \(3.317667\) if \(C(\overline{C_7})=\operatorname{TH}(C_7)\).
- [ ] All-graph definition and Kronecker closure evidence from axioms 0 and 2.

**Red flags / failure modes**
- Treating \(C(\overline G)=C(G)^\circ\) as an obstruction or as automatic; the true blocker is \(\ell_2\)-Bessel symmetry between \(E\) and \(\overline E\) (map line 108).
- Quoting only the numerical shrink without the body/radius definition or dual certificate.
- Confusing the gate's \(n=1\) product check \(\phi(C_7)\phi(\overline{C_7})\ge7\) with the shrink bound; the gate never checks any uniform radius and can pass with \(\overline{C_7}\) values that violate the squeeze/ordering.
- Candidates in the closed cones (Hilbert/PSD \(\to\vartheta\), fractional Haemers/submodular \(\to 2/7\) or \(7/2\), etc.) collapse to the symmetric boundary; identify which closed assumption is broken.

**Verdict template**
`PASS` only with a definition of \(c(\cdot)\), a proof/certificate of the upper bound and strict improvement over theta/self-dual corner, and all-power compatibility; `ASSERTED-ONLY` if only the inequality is quoted; `FAIL` if the corner remains the theta corner or the bound is wrong.

---

## 6. Crosswalk: five map axioms vs Vrana P1–P4 / S1–S4 / C1–C4

The five map Target-(b) axioms are the convex-corner (body) form. Prior audit `theory_audit.md` lines 34–63 and `literature.md` §1.1 establish:
- Spectral point (graph functional): (S1) \(\phi(G\sqcup H)=\phi(G)+\phi(H)\), (S2) \(\phi(G\boxtimes H)=\phi(G)\phi(H)\), (S3) \(\varphi:\overline H\to\overline G\Rightarrow\phi(H)\le\phi(G)\), (S4) \(\phi(K_1)=1\).
- Probabilistic refinement \(F=\log_2\phi(G,P)\): (P1) concavity in \(P\); (P2) product/mutual-information sandwich; (P3) disjoint-union splitting with entropy \(h(p)\); (P4) contravariant monotonicity under \(\overline H\to\overline G\). Vrana Thm 1.1/1.2: these four are equivalent to spectral points; they are affine in \(F\).
- Convex-corner form: (C1) \(C(K_1)=[0,1]\); (C2) \(C(G)\otimes C(H)\subseteq C(G\boxtimes H)\subseteq(C(G)^*\otimes C(H)^*)^*\); (C3) \(C(G\sqcup H)=C(G)\oplus C(H)\); (C4) \(\varphi:\overline H\to\overline G\Rightarrow\varphi^*C(G)\subseteq C(H)\). Vrana Thm 5.10/Prop. 5.4: spectral points \(\leftrightarrow\) convex-corner families, \(F(G,P)=H_{C(G)}(P)\).

| Map Target (b) axiom | Vrana graph-functional shadow | Vrana corner/refinement form |
|---|---|---|
| 1 Validity \(C(G)\subseteq\operatorname{STAB}(G)^\circ\) | \(\phi(G)\ge\Theta(G)\ge\alpha(G)\) | \(C\subseteq\operatorname{STAB}(G)^\circ\); P1 concavity/P2 bound |
| 2 Kronecker closure | \(\phi(G\boxtimes H)\le\phi(G)\phi(H)\) (equality for S2) | C2 tensor inclusion; P2 |
| 3 Co-homomorphism contravariance | \(\phi(G)\le\phi(H)\) for \(G\le H\) co-order (P4/S3) | C4 pullback |
| 4 \(C_7\) bulge | \(\phi(C_7)<\vartheta(C_7)\) (some new point) | uniform radius \(c(C_7)>1/\vartheta(C_7)\); body larger than theta corner |
| 5 \(\overline{C_7}\) shrink | \(\phi(\overline{C_7})>7/\phi(C_7)>\vartheta(\overline{C_7})\); ordering \(\phi(\overline{C_7})\le\phi(C_5)\le2.5\) | uniform radius \(c(\overline{C_7})<1/\vartheta(\overline{C_7})\), breaking \(\ell_2\)-Bessel symmetry |

---

## 7. Sync-audit decision table (how to judge a Species-2 candidate)

Run `python3 -B -W error .../p6-w19/axiom_panel.py --output <candidate>/output.json --manifest <candidate>/manifest.json` (or `--values`). Then apply:

| Observation | Judgement |
|---|---|
| Any GATE check fails (including complement duality) | **Gate fail** — not in pool. |
| Gate passes; any PROVED_NECESSARY check fails (e.g. \(C_7<3.25884\), product entries below \(5,10,7\)) | **Not a valid upper bound on \(\Theta\)** — retain as gate-loophole record; do not call spectral point. |
| Gate passes; MAP_STATED ordering/squeeze fails (\(C_5<\overline{C_7}\), \(C_5>2.5\), \(C_5>C_7\)) | **Violates map §4 line 80/83** — needs Vrana audit; not a genuine spectral point unless the map-stated constraints are shown not to apply to the candidate's object (they apply to every spectral point). |
| Gate passes; VRANA_CONDITIONAL fails (\(\overline{C_7}>7/3\), \(Kbar_m>m\), strict product slack) | **Not an exact Vrana spectral point** — gate-allowed slack only; reject unless candidate proves its object is explicitly a non-normalized/submultiplicative relaxation, in which case it is not a Target-(b) spectral point. |
| All above pass, manifest lint warns (no all-graph definition, no strong-product semantics, no co-homomorphism statement, etc.) | **Nine numbers, not a functional** — ask for axiom evidence; do not count as candidate. |
| All above pass and all five axioms/checklist boxes have all-graph proofs/certificates | **Candidate for adversarial verification**; still not a proof of \(\Theta(C_7)<\vartheta(C_7)\) until all-power Kronecker closure and the full corner family are verified. |

**Bottom line for p6-w19:** the shared Species-2 gate is a useful numerical filter but cannot distinguish a real functional from a clever nine-number table. The five-axiom checklist above is the minimum evidence package; without it, a species-2 gate pass is `gate_pass_consistent_with_all_checked_relations` at best, not a spectral point.
