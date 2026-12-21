# p1e-w2 — Vrana spectrum feasibility region on $(C_5,C_7,\overline{C_7},\overline{C_5},P_6)$ and the flat-vs-contracting analogue

| Field | Value |
| :--- | :--- |
| Agent | `p1e-w2` |
| Pod / subteam | `pod1_transplant` / `quantum_information` |
| Assignment | Vrana asymptotic spectrum $\Delta(G,\le)$ analogue of the claimed Nov 2026 VP≠VNP flat-vs-contracting spectral-point dichotomy, on $C_7$ vs $\overline{C_7}$ |
| Main status | `computer-assisted (exact arithmetic)` + `proved (written proof)` for the region derivation; the flat-vs-contracting literal analogue is **not well-posed** |
| Script | [`script.py`](script.py) (runs in ~6.6 s) |
| Captured output | [`output.json`](output.json) (valid JSON, includes embedded gate summaries) |
| Candidate gate verdict | **FAIL** under final gate v5 (retained as kill): `candidate/gate_result.json` fails `gate1.validity.Kbar_2/3/4`, `gate0.known_lower_bound.P6`, `gate0.known_lower_bound.Pet` |

## 0. Bottom line

1. **The literal tensor-spectrum Flat/Contracting dichotomy has no counterpart in Vrana's graph spectrum.** The verified Nov 2026 source is Szeider's Zenodo technical note DOI `10.5281/zenodo.24630109` (2026-11-28) combining Anthropic's VP≠VNP proof with OpenAI's spectral-flats theorem. It is about **Strassen's asymptotic spectrum of tensors**. Its `Flat` hypothesis concerns metrics $d_F(a,b)=\log_2 F(\text{binary wire }ab)$ on finite subsets of Euclidean spaces; its `Contracting` hypothesis is the matrix-rank inequality $D(\mu)\le s\,D(1)$ on $\mathrm{Mat}_\mu(\mathbb F_2)$. Vrana points live on finite simple graphs with the strong product $\boxtimes$ and co-homomorphism order; there is no graph analogue of Euclidean site metrics, binary wires, $\mathrm{Mat}_\mu(\mathbb F_2)$, rank-$r$ matrices $W$, or constants $\mu,s$. The logical direction also reverses: the known "flat/above" graph points give upper bounds on $\Theta(C_7)$, and a contracting point $\phi(C_7)<\vartheta(C_7)$ would improve an **upper** bound on $\Theta(C_7)$, whereas the tensor flat case yields a **lower** bound on circuit size.
2. **The exact five-tuple region is derived and verified** (variables $a=\phi(C_5)=\phi(\overline{C_5})$, $b=\phi(C_7)$, $c=\phi(\overline{C_7})$, $p=\phi(P_6)$):
   $$p=3,\qquad \sqrt5\le a\le \tfrac52,\qquad b_{\min}\le b<\vartheta(C_7),\qquad \frac7b\le c\le\min\!\left(a,\frac73\right),$$
   where $b_{\min}=3.2588407547461085$ is the audited $d=700$ lower checkpoint. Projecting onto $(b,c)$: $b\in[b_{\min},\vartheta(C_7))$, $c\in[7/b,7/3]$. The region is **nonempty and connected**; it forces the curvature asymmetry $j(b)<j(\vartheta)$ and $\bar j(c)>\bar j(\vartheta)$ for every $b<\vartheta(C_7)$, but no assignment in it is impossible.
3. **Every spectral point is strictly asymmetric on the pair:** $3=\alpha(C_7)\le\phi(C_7)$ while $\phi(\overline{C_7})\le\overline{\chi}_f(\overline{C_7})=7/3<3$. Hence $\phi(C_7)>\phi(\overline{C_7})$ is forced; a complement-symmetric ansatz is impossible.
4. **No-gap theorem:** if any spectral point $f$ had $f(C_7)<\vartheta(C_7)$, then $f_t(G)=f(G)^t\vartheta(G)^{1-t}$ would be spectral for all $t\in[0,1]$ and sweep the whole interval $[f(C_7),\vartheta(C_7)]$. Thus any "flat-vs-contracting dichotomy" of the graph-spectrum form (every spectral point is flat/above on $C_7$) is equivalent to the open equality $\Theta(C_7)=\vartheta(C_7)$; it is not an extra consequence of the five-tuple axioms.
5. **All four tested affine/log-affine candidate families are killed by the shared 60-second Species-2 gate.** The only multiplicative family that passes the scalar window is the theta complement-reflection family, and it fails normalization on $\overline K_2,\overline K_3,\overline K_4$ ($m^{1-t}<m$).

## 1. Exact feasibility region (what is proved from the axioms)

Let $\phi\in\Delta(\mathcal G,\le)$ be any Vrana spectral point (or any $\boxtimes$-submultiplicative, co-homomorphism-monotone upper bound with the same normalization). Put
$a=\phi(C_5)$, $b=\phi(C_7)$, $c=\phi(\overline{C_7})$, $p=\phi(P_6)$.

**Derivation.**

- $p=3$: $P_6$ is perfect, and every spectral point equals $\alpha$ on perfect graphs, so $3=\alpha(P_6)\le\phi(P_6)\le\overline{\chi}_f(P_6)=3$.
- $a=\phi(\overline{C_5})$ because $\overline{C_5}\cong C_5$.
- $a\ge\sqrt5$: $\alpha(C_5^{\boxtimes2})=5$ and multiplicativity give $\phi(C_5)^2\ge5$.
- $a\le5/2$: $\overline{\chi}_f$ is the pointwise maximum spectral point (Vrana 2019), and $\overline{\chi}_f(C_5)=5/2$.
- $c\le a$: $\overline{C_7}\le C_5$ is a verified co-homomorphism (a homomorphism $C_7\to C_5$, e.g. the walk $0,1,2,3,4,3,4$).
- $c\le7/3$: $\overline{\chi}_f(\overline{C_7})=7/3$.
- $b<\vartheta(C_7)$: the strict gate target.
- $b\ge b_{\min}$: $\phi(C_7)^{\boxtimes 700}=\phi(C_7^{\boxtimes700})\ge\alpha(C_7^{\boxtimes700})\ge b_{\min}^{700}$ (audited $d=700$ record). The weaker elementary bound $b\ge\sqrt{10}$ follows from $\alpha(C_7^{\boxtimes2})=10$; $b_{\min}>\sqrt{10}$.
- $bc\ge7$: the diagonal is independent in $C_7\boxtimes\overline{C_7}$, so $7=\alpha(C_7\boxtimes\overline{C_7})\le\phi(C_7\boxtimes\overline{C_7})\le bc$ (complement duality).
- $c\ge7/b>\vartheta(\overline{C_7})=7/\vartheta(C_7)$: this is the forced excess of the map on the complement, $+0.038087$ at $b=b_{\min}$.
- $b\ge a$ is automatic since $b\ge b_{\min}>5/2\ge a$; $c\ge2$ is automatic since $c\ge7/b>7/\vartheta(C_7)=2.1099\ldots>2$.

**Exact witness of nonemptiness** (checked by rational/algebraic comparisons in `script.py`):
$(a,b,c,p)=(\sqrt5,\;3.29,\;700/329,\;3)$ and the bottom point
$(a,b,c,p)=(\sqrt5,\;b_{\min},\;7/b_{\min},\;3)$ both satisfy every inequality; at the bottom point $c=2.1480030866\ldots$, $c^2<5$, $bc=7$, and $c-\vartheta(\overline{C_7})=+0.0380868224\ldots>0$.

The region in radius coordinates ($r(G)=1/\phi(G)$ for vertex-transitive $G$) is:
$r(C_7)=1/b\in(1/\vartheta(C_7),\,1/b_{\min}]=(0.3014166092,\,0.3068575838]$;
$r(\overline{C_7})=1/c\in[\max(1/a,3/7),\,b/7]$, with $b/7\le0.4655486792$ at $b_{\min}$ and lower endpoint $1/\sqrt5=0.4472135955$ when $a=\sqrt5$; $r(C_5)\in[2/5,\,1/\sqrt5]$. This is the exact five-axiom "C7 bulge / $\overline{C_7}$ shrink" bracket.

**What is NOT excluded:** the region contains both the "flat/above" values $b\ge\vartheta(C_7)$ (e.g. $\vartheta$ itself with $(a,b,c)=(\sqrt5,\vartheta(C_7),\vartheta(\overline{C_7}))$, and $\overline{\chi}_f$ with $(5/2,7/2,7/3)$) and the entire open contracting branch $b\in[b_{\min},\vartheta(C_7))$. Scalar/co-homomorphism/submultiplicativity constraints alone cannot decide the branch.

## 2. Representative squeezes (exact vs numerical)

For each rational $b<\vartheta(C_7)$, the exact sign checks are
$\operatorname{sign}(7/b-\vartheta(\overline{C_7}))=+1$ (verified in $\mathbb Q(\rho)$) and $7/b<\sqrt5<7/3$.
The table's bits are numerical (high-precision decimal $\log_2$); all bracketing inequalities are exact.

| $b=\phi(C_7)$ | $c_{\min}=7/b$ | forced excess $c_{\min}-\vartheta(\overline{C_7})$ | $c_{\max}$ if $a=\sqrt5$ | $c_{\max}$ if $a=5/2$ | $j=\log_2(b/3)$ bits | $\bar j_{\min}=\log_2(c_{\min}/2)$ bits |
|---:|---:|---:|---:|---:|---:|---:|
| $3.2588407547461085$ | $2.1480030866$ | $+0.0380868224$ | $2.2360679775$ | $2.3333333333$ | $0.119396$ | $0.102996$ |
| $3.27$ | $2.1406727829$ | $+0.0307565187$ | $2.2360679775$ | $2.3333333333$ | $0.124328$ | $0.098064$ |
| $3.28$ | $2.1341463415$ | $+0.0242300773$ | $2.2360679775$ | $2.3333333333$ | $0.128733$ | $0.093659$ |
| $3.29$ | $2.1276595745$ | $+0.0177433103$ | $2.2360679775$ | $2.3333333333$ | $0.133125$ | $0.089267$ |
| $3.30$ | $2.1212121212$ | $+0.0112958570$ | $2.2360679775$ | $2.3333333333$ | $0.137504$ | $0.084889$ |
| $3.31$ | $2.1148036254$ | $+0.0048873612$ | $2.2360679775$ | $2.3333333333$ | $0.141869$ | $0.080524$ |
| $3.315$ | $2.1116138763$ | $+0.0016976121$ | $2.2360679775$ | $2.3333333333$ | $0.144046$ | $0.078346$ |
| $3.317$ | $2.1103406693$ | $+0.0004244051$ | $2.2360679775$ | $2.3333333333$ | $0.144917$ | $0.077476$ |

Reference values at $\vartheta$: $j(\vartheta)=\log_2(\vartheta(C_7)/3)=0.1452066772\ldots$ bits and
$\bar j(\vartheta)=\log_2(\vartheta(\overline{C_7})/2)=0.0771857441\ldots$ bits; $j+\bar j\ge\log_2(7/6)=0.2223924213\ldots$ bits with equality iff $bc=7$. Every window point has $j<j(\vartheta)$ and $\bar j>\bar j(\vartheta)$: **the curvature asymmetry is forced by the axioms**, not an optional extra.

## 3. Exact-arithmetic certificate

- Ring: $\mathbb Q(\rho)$ with $\rho=2\cos(\pi/7)$, minimal polynomial $\rho^3-\rho^2-2\rho+1=0$; elements are exact triples of `Fraction`s. Comparisons use verified rational brackets $p(\text{lo})<0<p(\text{hi})$ refined by bisection.
- Exact identifications (all asserted in `script.py`):
  $\vartheta(C_7)=7\rho/(2+\rho)=-1+6\rho-2\rho^2=3.3176672073940953927\ldots$;
  $\vartheta(\overline{C_7})=(2+\rho)/\rho=5+2\rho-2\rho^2=2.1099162641747423828\ldots$;
  $\vartheta(C_7)\vartheta(\overline{C_7})=7$ exactly; $\sqrt5=2.2360679774997896964\ldots$ via integer-square-root brackets.
- 19 exact algebra checks pass, including $\vartheta(C_7)<7/2$, $\vartheta(C_7)^2>11$, $b_{\min}<\vartheta(C_7)$, $\vartheta(\overline{C_7})<\sqrt5<7/3<5/2$, and $\sqrt5$ enclosure.
- Exhaustive homomorphism preorder on $\{C_5,C_7,\overline{C_7},\overline{C_5},P_6,\overline{P_6}\}$ (backtracking on complements) gives the forced monotonicities; besides the chain $\overline{C_7}\le C_5\le C_7$ and $\overline{C_7}\le C_7$ it finds $P_6\le C_7$, $C_5\le P_6$, $\overline{P_6}\le\overline{C_7}$, and **not** $P_6\le\overline{C_7}$ nor $C_5\le\overline{C_7}$. Only $c\le a$ is non-redundant for the five-tuple.
- Pairwise strong-product independence numbers were computed exactly by 0-1 ILP with verified primal sets: $C_5^2:5$, $C_5C_7:7$, $C_5\overline{C_7}:4$, $C_7^2:10$, $C_7\overline{C_7}:7$, $\overline{C_7}^2:4$, $C_7P_6:9$, $\overline{C_7}P_6:6$, $C_5P_6:6$, $P_6^2:9$, etc. **None tightens the region beyond** $\phi(C_5)^2\ge5$, $\phi(C_7)^2\ge10$, $\phi(C_7)\phi(\overline{C_7})\ge7$; e.g. $ab\ge7$ is automatic since $ab\ge\sqrt5\,b_{\min}>7$.

## 4. Known points and affine-family kills

On $(C_5,C_7,\overline{C_7},\overline{C_5},P_6)$ the known spectral points collapse to **two distinct value vectors**:

- $P_\vartheta=(\sqrt5,\vartheta(C_7),\vartheta(\overline{C_7}),\sqrt5,3)$ for $\vartheta$ and also for Schrijver $\vartheta'$ and Szegedy $\vartheta^+$ (the latter equalities are prior exact audits, Bucket 10; not recomputed here).
- $P_{\overline\chi}=(5/2,7/2,7/3,5/2,3)$ for fractional clique cover $\overline\chi_f$ and fractional Haemers $\mathcal H_f^{\mathbb F}$.
- $\alpha=(2,3,2,2,3)$ is **not** a spectral point: $\alpha(C_5^2)=5>4=\alpha(C_5)^2$.

Consequently:

- **All log-convex/geometric combinations of known spectral refinements** have the form $P_\vartheta^{1-t}P_{\overline\chi}^t$ and satisfy $\phi(C_7)\ge\vartheta(C_7)$ (strict for $t>0$): Gate 3 fails. This is also immediate from Vrana's affine (P1–P4) axioms: the set of admissible $F$ is convex, so convex combinations of known refinements stay at $b\ge\vartheta(C_7)$.
- **Arithmetic value interpolation** $(1-t)\vartheta+t\overline\chi_f$ is not multiplicative. Exact identity proved in `script.py`:
  $\phi_t(C_5^{\boxtimes2})-\phi_t(C_5)^2=(\tfrac{45}{4}-5\sqrt5)\,t(1-t)>0$ for every $t\in(0,1)$ (since $81/16>5$).
- **Theta complement-reflection** $\phi_t(G)=\vartheta(G)^{1-t}\vartheta(\overline G)^t$ is multiplicative and for $t>0$ passes the C5 calibration, the strict $C_7/\overline{C_7}$ window and complement duality, but $\phi_t(\overline K_m)=m^{1-t}<m$: Gate 1 normalization fails for $m=2,3,4$, and the same reflection falls below the known lower bounds at $P_6$ ($2.98786<3$) and Petersen ($3.98124<4$).
- **$\alpha$-log contraction** $\phi_t=\vartheta^{1-t}\alpha^t$: $\phi_t(C_5)<\sqrt5$ (Gate 2), $\phi_t(\overline{C_7})<\vartheta(\overline{C_7})$, $\phi_t(C_7)\phi_t(\overline{C_7})=7^{1-t}6^t<7$, and $C_5^2/C_7^2$ submultiplicativity fail.
- **Power ansatz** $\phi^\alpha$: normalization forces $\alpha\ge1$ and the target at $\vartheta$ then fails for $\alpha>1$; $\alpha<1$ fails $\phi(\overline K_m)=m$. Only $\alpha=1$ survives, i.e. the flat boundary point $\vartheta$.
- **Constant/complement-symmetric/probability-flat ansätze** are killed exactly (see `output.json`, section `affine_and_power_family_kills`); in particular complement symmetry contradicts $3\le\phi(C_7)=\phi(\overline{C_7})\le7/3$.

### Shared-gate kill ledger (all four evaluated by `checks/verify_candidate.py`)

| Directory | Candidate | Gate verdict | Exact failed checks |
|---|---|---|---|
| [`candidate/`](candidate/) | $\phi_t=\vartheta^{1-t}\vartheta(\overline\cdot)^t$, $t=0.01$ | **FAIL** (gate v5) | `gate0.known_lower_bound.P6`, `gate0.known_lower_bound.Pet`, `gate1.validity.Kbar_2`, `Kbar_3`, `Kbar_4` |
| [`kills/geom_interp/`](kills/geom_interp/) | $\vartheta^{1-t}\overline\chi_f^{\,t}$, $t=0.01$ (log-affine/geometric) | **FAIL** | `gate3.C7_below_vartheta` |
| [`kills/value_affine/`](kills/value_affine/) | $(1-t)\vartheta+t\overline\chi_f$, $t=0.5$ | **FAIL** | `gate1.submultiplicative.C5_sq`, `C7_sq`, `C7_x_Cbar7`; `gate3.C7_below_vartheta` |
| [`kills/alpha_log/`](kills/alpha_log/) | $\vartheta^{1-t}\alpha^t$, $t=0.01$ | **FAIL** | `gate1.submultiplicative.C5_sq`, `C7_sq`, `C7_x_Cbar7`; `gate2.C5`; `gate3.Cbar7_above_vartheta`; `complement_duality.C7_Cbar7` |

Each directory contains `manifest.json`, `evaluate.py`, captured `output.json` and `gate_result.json`.
All four were re-run after the final gate v5 schema extension (added `P3,C4,P6,C9,Pet` and Gate-0 alpha anchors); the recorded `gate_result.json` files are gate version `2026-12-20-v5`.

## 5. Flat-vs-contracting: precise verdict

**External source verified (metadata/abstract level).** "Combining Anthropic's proof of VP ≠ VNP with OpenAI's spectral flats: the flat case holds, and the lower bound is quantified", Stefan Szeider, TU Wien, Zenodo record [24630109](https://zenodo.org/records/24630109), DOI [10.5281/zenodo.24630109](https://doi.org/10.5281/zenodo.24630109), published 2026-11-28. The landing page was fetched on 2026-12-20 and its description confirms: Anthropic's proof distinguishes flat and contracting cases and leaves open which occurs; OpenAI's theorem on spectral flats shows the flat case occurs over every field; a Lean development removes the contracting hypothesis. The note is about the asymptotic spectrum of **tensors**. The exact `Flat`/`Contracting` definitions quoted below are from the pod lead's reading of the Anthropic paper (`anthropics/formal-math`, `vp-vnp` branch); the full Anthropic proof/Lean was not independently re-verified here.

**Definitions (tensor side, as supplied).** `Flat` := all finite subsets of all Euclidean spaces with their metrics are prices (limits of $c\,d_F$, $c\ge0$, $d_F(a,b)=\log_2 F(\text{binary wire }ab)$ from tensor spectral points). `Contracting` := $\exists\mu\ge2,s\ge1,s^2<\mu$ such that $D(\mu)\le s\,D(1)$ for all prices $w$ on $\mathrm{Mat}_\mu(\mathbb F_2)$, where $D(r)^2$ is the mean of $|a,a+W|^2$ over all matrices $a$ and rank-$r$ matrices $W$.

**Why it is not well-posed on $\Delta(G,\le)$:**

1. *Objects differ.* Tensor spectral points act on $s$-tensors (additive under direct sum, multiplicative under tensor product, monotone under local linear maps). Vrana points act on finite simple graphs (additive under disjoint union, multiplicative under strong product, monotone under co-homomorphisms of complements, $f(K_1)=1$).
2. *`Flat` has no graph counterpart.* It is a hypothesis about a family of **metrics** induced by tensor prices on Euclidean subsets; there is no binary wire, Euclidean site configuration, or set of metrics in the definition of $\Delta(G,\le)$.
3. *`Contracting` has no graph counterpart.* It is a matrix-rank inequality on $\mathrm{Mat}_\mu(\mathbb F_2)$; the strong-product cube $C_7^{\boxtimes d}$ is not a matrix algebra, and $\mu,s,W$ have no graph-spectrum meaning.
4. *The five-axiom corner family has no metric-flat analogue.* Validity, Kronecker closure, contravariance, the $C_7$ bulge and the $\overline{C_7}$ shrink form a convex anti-blocking body family; none of them corresponds to "all Euclidean metrics are prices".
5. *Inequality direction reverses.* The tensor flat case yields a lower bound on circuit size. The graph "flat/above" known points yield upper bounds $\phi(C_7)\ge\vartheta(C_7)$; a contracting point $\phi(C_7)<\vartheta(C_7)$ would improve the **upper** bound on $\Theta(C_7)$.

**Strongest exact statement that does transplant.**

- The exact feasible region and forced curvature asymmetry of §§1–2.
- **No-gap theorem (proved):** if some spectral point $f$ has $f(C_7)<\vartheta(C_7)$, then $f_t(G)=f(G)^t\vartheta(G)^{1-t}$ lies in $\Delta(G,\le)$ for every $t\in[0,1]$ (convexity of the affine axioms / log-convexity of the spectrum) and its $C_7$ value sweeps $[f(C_7),\vartheta(C_7)]$. Therefore there cannot be a strict gap between a "flat" value and a "contracting" value.
- **Equivalence (proved from Strassen/Vrana duality $\Theta(G)=\min_{\phi\in\Delta}\phi(G)$):** "every spectral point is flat/above on $C_7$" $\iff$ $\Theta(C_7)=\vartheta(C_7)$. Thus any graph-spectrum dichotomy of this shape is exactly the open equality, not an independently accessible finite-axiom statement.
- **Geometric picture:** in the $(\log_2\phi(C_7),\log_2\phi(\overline{C_7}))$ plane the achievable closure is convex, lies in $\{x+y\ge\log_27\}$, contains $P_\vartheta$ on the boundary and $P_{\overline\chi}$ above it. A contracting point $Q$ with $x<\log_2\vartheta(C_7)$ must have $y>\log_2\vartheta(\overline{C_7})$. The scalar constraints leave $Q$ and its segment to $P_{\overline\chi}$ entirely feasible; nothing short of the full all-graph axioms can rule it out.
- **Flat vs contracting ansätze in the graph language:** flat/log-affine $=$ convex combinations of known refinements; all stay at $b\ge\vartheta(C_7)$ (Gate 3 kill). Contracting-by-power or by mixing with $\alpha$ breaks normalization/validity/calibration (exact kills above). The only multiplicative family that enters the window is complement-reflection, and it is killed by $\phi(\overline K_m)=m^{1-t}<m$.

**Verdict.** The literal Szeider/Anthropic flat-vs-contracting dichotomy is **not applicable** to Vrana's asymptotic spectrum; the only faithful abstract analogue is the tautological-equals-open-problem statement "all points flat/above on $C_7$ vs. existence of a contracting point below $\vartheta(C_7)$". The scalar, co-homomorphism, submultiplicativity and duality axioms are consistent with both branches, and every simple affine family either stays above $\vartheta(C_7)$ or fails a defining axiom/gate.

## 6. Status ledger: proved vs exact arithmetic vs numerical vs unverified

| Item | Status |
|---|---|
| Five-tuple feasible region formula, forced squeeze $bc\ge7$, curvature asymmetry conclusions | `proved (written proof)` conditional on the cited standard theorems (Vrana axioms, $\overline\chi_f$ maximum, perfection of $P_6$, audited $d=700$ lower record) |
| Strict asymmetry $\phi(C_7)>\phi(\overline{C_7})$ for every spectral point | `proved (written proof)` from $3=\alpha(C_7)\le\phi(C_7)$ and $\phi(\overline{C_7})\le7/3$ |
| No-gap theorem and equivalence of the flat-branch dichotomy with $\Theta(C_7)=\vartheta(C_7)$ | `proved (written proof)` |
| $\mathbb Q(\rho)$ identities, $\vartheta(C_7)\vartheta(\overline{C_7})=7$, exact order comparisons, representative squeezes, witness verification | `computer-assisted (exact arithmetic)` (exact Fractions + verified rational interval brackets; 19/19 checks pass) |
| Exhaustive co-homomorphism preorder on six 5–7 vertex graphs | `computer-assisted (exact arithmetic)` (backtracking search, exhaustive) |
| Pairwise $\alpha(G\boxtimes H)$ values | `computer-assisted` (HiGHS 0-1 ILP; primal independent sets verified exactly; solver optimality relied on) |
| Jump values in bits, decimal excesses at 30–50 digits | `numerical` (high-precision Decimal; bracketing signs are exact) |
| Gate verdicts of the four affine/log-affine families | `killed` (shared verifier; all `passed:false`; retained) |
| `Flat`/`Contracting` definitions from the Anthropic paper | supplied by pod lead; Zenodo metadata/abstract fetched and confirmed; full Anthropic proof/Lean not independently re-verified (`unverified` in this directory) |
| Existence of a contracting spectral point below $\vartheta(C_7)$ | open; equivalent to $\Theta(C_7)<\vartheta(C_7)$ |

## 7. Reproduction

From the agent directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

From the campaign root `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/` (one example per candidate directory):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round1/pod1_transplant/subteams/quantum_information/agents/p1e-w2/candidate/manifest.json \
  --json-out runs/round1/pod1_transplant/subteams/quantum_information/agents/p1e-w2/candidate/gate_result.json
```

The same command with `kills/geom_interp`, `kills/value_affine`, `kills/alpha_log` reproduces the other three gate results.

## 8. Files

- [`script.py`](script.py) — exact-arithmetic derivation and all checks.
- [`output.json`](output.json) — captured stdout of `script.py` (all tables/checks and embedded gate summaries).
- [`candidate/`](candidate/) — multiplicative theta-reflection candidate (`manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`); gate FAIL, kill record.
- [`kills/geom_interp/`](kills/geom_interp/), [`kills/value_affine/`](kills/value_affine/), [`kills/alpha_log/`](kills/alpha_log/) — three further gate-FAIL kill records.
- [`submission.json`](submission.json) — machine-readable submission.

## 9. Prior art / closed-bucket check

Searched local `research/` with grep for `Vrana`, `asymptotic spectrum`, `co-homomorphism`, `flat-vs-contracting`, `VP.*VNP`, and read the relevant prior analyses: `2026-12-20_curvature-asymmetry` (complement-reflection mixture $F_t$, scalar gates, $P_6/\overline K_2$ kills), `MASTER_OBSTRUCTION_MAP` §§4–5 (W32.3 window, five-axiom corner, exp99/exp104–105), `stage25_theta_c7/synth/cross_field_playbook.md` (complement-sacrifice geometry), and `EXTERNAL_FRONTIER_AUDIT.md`/`OAI_EVIDENCE_CARDS.md` (VP≠VNP at abstract level). The exact $\mathbb Q(\rho)$ five-tuple region, the exhaustive six-graph preorder, the pairwise-$\alpha$ check, the $c\le7/3$ refinement, the no-gap theorem and the four shared-gate kill records are new in this directory; the scalar window itself was already known and is re-derived/verified rather than claimed as new. Closest Buckets are **3** (Hilbert/PSD/theta corners) and **10** (non-self-dual matrix cones); no closed engine is re-proposed — this is a feasibility/obstruction characterization and a set of gate-recorded kills.
