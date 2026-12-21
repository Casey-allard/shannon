# c7-a-w3 — Q-valuations, conflict hypergraphs, and polynomial/analytic-rank screens for Θ(C₇)

**Worker:** `c7-a-w3` (Pod A, algebraic) · **Parent:** `c7-pod-a` · **Timeline:** tree-6be26c8968d658d3, shared task-50.
**Topic:** hypergraph / Q-valuations, polynomial method, analytic rank, and slice/partition/support-rank descendants.

**Status (checkpoint 1, 2026-12-21 12:54 EST):** definitions, proofs and first exact computations in place;
analytic-rank and tropical screens still running (will be appended below). No Θ(C₇) improvement is claimed.

All commands are run from this agent directory as
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<file>.py`.
Outputs land in `outputs/`.

---

## 0. Known anchors (used only as calibration, never re-derived as new)

α(C5)=2, α(C5²)=5, α(C5³)=10; α(C7)=3, α(C7²)=10, α(C7³)=33, α(C7⁴)=108;
ϑ(C5)=√5=2.2360679775, ϑ(C7)=7cos(π/7)/(1+cos(π/7))=3.3176672073940954;
G27 = SRG(27,10,1,5) (27 lines), ϑ(G27)=9, Θ(G27)≤7.
Certified corridor: 3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954.

---

## 1. Object O1 — Q-valuation translate-rank invariant τ (rational weighted-order
Hilbert/translate bound on the polynomial method).

### 1.1 Exact definition

Let q be prime (q=7 main, q=5 calibration), d ≥ 1. Identify V(C_q^⊠d) with
G_d=(Z/q)^d = F_q^d. Put B={0,±1}⊂F_q and D_d=B^d, N_d=F_q^d\D_d.
Let R_d = F_q[y_1,…,y_d]/(y_1^q,…,y_d^q) ≅ F_q[X_1,…,X_d]/(X_1^q−1,…,X_d^q−1) via
y_i=X_i−1 (the group algebra of (Z/q)^d over F_q).

A *feasible fitting polynomial* is P=Σ_{h∈D_d} c_h X^h ∈ R_d with c_0≠0.
Put W_d = span{X^h : h∈D_d} = V^{⊗d}, V=span{1,X,X^{q−1}} (all fitting support,
feasible or not).

**Translate rank** τ(P) := dim_{F_q}( G_P·R_d ) = rank of the convolution matrix
(P(x−a))_{a,x∈G_d}, where G_P=Σ_h P(h)X^h. Then

  τ_d := min{ τ(P) : P feasible },  and  α(C_q^⊠d) ≤ τ_d.

**Q-valuation.** A weight w∈Q_{>0}^d (rational, represented by an integer vector)
defines the monomial valuation ν_w on R_d by
ν_w(v)=min{w·α : [y^α]v ≠ 0}, and the w-initial form in_w(v)=Σ_{α: w·α=ν_w(v)} v_α y^α.
The **w-initial translate rank** is τ_w(P)=dim_{F_q}(in_w(G_P)·R_d). The Q-valuation
profile is M_d(w)=min_{0≠P∈W_d} τ_w(P).

### 1.2 Laws

| law | statement | status |
|---|---|---|
| normalization | α(C_q^⊠d) ≤ τ(P) for every feasible P, hence α(C_q^⊠d) ≤ τ_d | **proved** (translate-independence lemma below) |
| valuation monotonicity (filtered) | τ(P) ≥ τ_w(P) = dim(in_w(P)·R_d) for every w∈Q_{>0}^d | **proved** (associated-graded / initial-form comparison + `dim gr(I)≥dim(initial ideal)`) |
| sharp Q-valuation floor (all d) | every w∈Q_{>0}^d and every 0≠P∈W_d satisfy τ_w(P) ≥ (q−2)^d; hence τ_d ≥ (q−2)^d and M_d(w) ≥ (q−2)^d | **proved** (see §1.3) |
| sharpness / attainment | P*=∏_i q_0(x_i), q_0(t)=∏_{a∈N_1}(t−a): for q=7, q_0=t^4+t^2+1; τ(P*)=(q−2)^d; τ_d=(q−2)^d | **proved** for rank (product tensor), **computer-assisted** d≤3 |
| submultiplicativity of the rate | τ_{d+e} ≤ τ_d τ_e (product of polynomials); hence Θ(C_q) ≤ q−2 | **proved** (product family) |
| C5 calibration | floor (5−2)^d=3^d; d=1 exhaustive min 3 (q_0=t^2+1), d=2 product 9; 3 > √5 so no overkill | **computer-assisted** (d=1,2) |
| C7 values | floor 5^d; d=1 min 5, d=2=25, d=3=125 (limits are ≥ current Θ) | **computer-assisted** (d=1,2,3) |

### 1.3 Proof of the Q-valuation floor (new weighted form; adapts p1b-w3's 5^d proof)

*Translate normalization.* For a∈A independent and b∈A, (τ_aP)(b)=P(b−a)=0 unless
b=a, and =P(0)≠0 when b=a. Hence the vectors {τ_aP}_{a∈A} are linearly independent
on A, so |A| ≤ dim span{τ_aP : a∈A} ≤ dim span{τ_aP : a∈G_d} = τ(P).

*Initial-form floor.* W_d=V^{⊗d} with V=span{1,X,X^{q−1}}=span{1,y,y^2u(y)}
where y=X−1, (1+y)^{q−1}=1−y+y^2−…+y^{q−1}, and
X^{q−1}−1+y = y^2u(y) with u(y)=1−y+y^2−…+y^{q−3} a unit (q prime; u(0)=1). Therefore every element of W_d is a linear combination of
products ∏_i y_i^{α_i}·(unit_i) with α∈{0,1,2}^d. For w∈Q_{>0}^d the w-lowest
weight non-zero piece of any 0≠P∈W_d is

  h(y)=Σ_{α∈{0,1,2}^d : w·α=m} c_α y^α ≠ 0   (some single weight level m).

Pick any monomial order on F_q[y]; let y^β (β∈{0,1,2}^d) be the leading monomial
of h. For every γ∈{0,…,q−3}^d the product y^γ h has leading monomial y^{β+γ}
with all exponents ≤ (q−1), so no relation y_i^q=0 occurs, and the (q−2)^d monomials
y^{β+γ} are distinct. Hence (h) contains (q−2)^d linearly independent elements:
τ_w(P)=dim(h·R_d) ≥ (q−2)^d.

For arbitrary (not necessarily homogeneous) P, the initial form with respect to the
w-filtration gives a degeneration of the principal ideal; the associated graded
ideal contains (in_w P) (in fact equals it at the lowest filtered degree), so
dim(P·R_d) ≥ dim(in_w(P)·R_d) ≥ (q−2)^d.

*Attainment.* For q=7, q_0=t^4+t^2+1 vanishes on {2,3,4,5} and takes values
[1,3,0,0,0,0,3] on F_7. The group-algebra element of q_0 is
v=1+3X+3X^6=3y^2(1−y+y^2−y^3+y^4), so (v)=(y^2) in F_7[y]/(y^7) has dimension 5.
Tensoring, P*=q_0^{⊗d} has group-algebra element v^{⊗d}, whose ideal has dimension
5^d. For q=5, q_0=t^2+1 values [1,2,0,0,2], v=1+2X+2X^4=2y^2(1−y+y^2), dimension 3.
This proves τ_d=(q−2)^d for all d (written proof; d=1,2,3 checked exactly below).

### 1.4 Exact computations (outputs/q_valuation_translate.json)

Run `scripts/q_valuation_translate.py` (13.2 s, deterministic seed 20261221).
Values (all exact F_p arithmetic, no floats in rank decisions):

| item | value |
|---|---|
| C5, d=1 feasible P (49 total; c0=1) | rank histogram {3:1, 4:4, 5:20}; min **3**, unique minimiser (c1,c−1)=(2,2)=q_0 |
| C7, d=1 feasible P (49 total) | rank histogram {5:1, 6:6, 7:42}; min **5**, unique minimiser (3,3)=q_0 |
| C5, d=2 | product rank **9**; 120 random feasible min 20, all ≥9 |
| C7, d=2 | product rank **25**; 60 random feasible min 42, 30 random pure W2 min 42, all ≥25 |
| C7, d=3 | product rank **125**; 8 random feasible all 343, 4 random pure W3 min 294, all ≥125 |
| weighted initial forms, C7 d=2 | 6 weights w∈{(1,1),(5,6),(3,4),(3,6),(5,4),(2,4)}; min initial-form rank over samples 42 ≥25 |
| weighted initial forms, C7 d=3 | 4 weights incl. (2,4,1),(6,3,2); min 294 ≥125 |
| weighted initial forms, C5 d=2 | 6 weights incl. (5,1); min 15 ≥9 |

The k=1,d=1 histogram {5:1,6:6,7:42} and the q_0,t^4+t^2+1 identification reproduce the
prior p1b-w3/polynomial-lane values (a consistency check, not new).

### 1.5 Verdict and barrier

- O1 is a valid submultiplicative all-d upper bound but its value is **5** for C7 and
  **3** for C5, i.e. strictly worse than ϑ(C7)=3.3177 and ϑ(C5)=√5 (no overkill, no
  improvement). The **new weighted/valuation theorem** shows *every* Q-valuation
  (any rational positive weight) of the translate method is trapped at ≥5^d:
  **Q-valuations cannot break the 5^d polynomial/circulant-minrank wall.**
- Relation to prior art: the unweighted 5^d result is p1b-w3 / the known
  d-dimensional circulant minrank floor ≥5^d (Buckets 2/16, cycles 8/9/17). O1's new
  content is the valuation form (rational weights + initial forms) and the exact
  weight-table certificates; it is a **barrier**, not a new sub-θ invariant.
- First falsifier: any feasible P with τ(P)<5^d for C7 (none in exhaustive d=1, random
  d=2,3), or any w with an initial form of rank <5^d (none found).

---

## 2. Object O2 — conflict-hypergraph Q-valuations (fractional covers over
maximal cliques and over α-bounded induced subgraphs).

### 2.1 Definitions

For a finite graph G on n vertices:

**(A) Clique-conflict Q-valuation.** Let K(G) be the set of maximal cliques of G.
For y:K(G)→Q_{≥0} with Σ_{C∋v} y_C ≥ 1 for all v, set

  χ̄_f(G) := min_y Σ_C y_C.

Any independent set A meets every clique C in ≤1 vertex, so |A| ≤ Σ_C y_C |A∩C| ≤ Σ_C y_C;
χ̄_f is monotone and submultiplicative under strong product
(χ̄_f(G⊠H) ≤ χ̄_f(G)χ̄_f(H)), giving Θ(G) ≤ χ̄_f(G). This is the classical fractional
clique cover; computed here only as a calibration/reference for what hypergraph
fractional covers can and cannot give.

**(B) α-weighted conflict-hypergraph Q-valuation.** Let S range over all non-empty
vertex subsets. For y_S≥0 with Σ_{S∋v} y_S ≥ 1 for all v, set

  κ(G) := min_y Σ_S y_S α(G[S]).

### 2.2 Laws and exact collapse theorem

| law | statement | status |
|---|---|---|
| normalization | α(G) ≤ κ(G) | **proved** (cover inequality: A independent ⇒ |A∩S| ≤ α(G[S]) for every S) |
| exact collapse | κ(G)=α(G) for every finite graph G | **proved** (LP duality; see below) |
| non-submultiplicativity | κ is NOT submultiplicative under ⊠ | **proved by counterexample** C7: κ(C7)=3, κ(C7⊠C7)≥α(C7²)=10>9=κ(C7)² |
| clique cover closure | Θ(G) ≤ χ̄_f(G), χ̄_f(C7^d)=(7/2)^d, χ̄_f(C5^d)=(5/2)^d | **proved** (vertex/clique transitivity) + **computer-assisted** LP at d=1,2 and G27 |
| C5 / C7 / G27 calibration | χ̄_f(C5)=2.5, χ̄_f(C7)=3.5, χ̄_f(G27)=27/ω(G27); κ(C5)=2, κ(C7)=3 | **computer-assisted** (exact rational LP) |

*Collapse proof.* The LP dual of κ(G) is
max{Σ_v z_v : z_v≥0, Σ_{v∈S} z_v ≤ α(G[S]) for all S}.
- Upper bound: S=V gives Σ_v z_v ≤ α(G), so κ(G)≤α(G).
- Lower bound: for a maximum independent set A, z=1_A is feasible: z(S)=|S∩A| and
  S∩A is an independent set in G[S], hence z(S)≤α(G[S]). Thus κ(G)≥|A|=α(G). ∎

Consequence: **no Q-valuation of the fractional α-cover type can give an
all-n multiplicative bound below α itself**; the asymptotics of κ is Θ by definition.
The natural submultiplicative sub-family is the clique cover (A), which is stuck at
χ̄_f(C7)=3.5 > ϑ(C7)=3.3177 (and χ̄_f(C5)=2.5 > √5).

### 2.3 Exact computation (outputs/hypergraph_conflict_valuations.json)

Run `scripts/hypergraph_conflict_valuations.py` (3.6 s; MILP/LP via HiGHS with exact
integer re-verification; output printed in `hypergraph_conflict_valuations.run.log`).

| quantity | value |
|---|---|
| α(C5) (MILP exact) | 2 |
| α(C7) (MILP exact) | 3 |
| α(C5²) (MILP exact) | 5 |
| explicit C7² independent code | size **10** (verified 0 conflicts), vertices flat `[0,2,12,15,17,26,29,31,41,46]` |
| G27 | SRG(27,10,1,5) re-verified; ω(G27)=**3**, α(G27)=**6**, 45 maximal cliques |
| χ̄_f(C5) (LP) | 2.5 = 5/2 |
| χ̄_f(C7) (LP) | 3.5 = 7/2 |
| χ̄_f(C5²) (LP) | 6.25 = 25/4 |
| χ̄_f(C7²) (LP) | 12.25 = 49/4 |
| χ̄_f(G27) (LP) | **9.0** = 27/ω(G27) = ϑ(G27) (Haemers Θ(G27)≤7 < 9 not seen by clique cover) |
| κ(C5) (LP over all 31 subsets) | **2.0 = α(C5)** |
| κ(C7) (LP over all 127 subsets) | **3.0 = α(C7)** |
| non-submultiplicativity witness | κ(C7)² = 9 < α(C7²) = 10 ≤ κ(C7²) |

So the clique-conflict Q-valuation is stuck at χ̄_f(C7)=3.5 > ϑ(C7)=3.3177 and
χ̄_f(C5)=2.5 > √5, and even its G27 value (9) cannot see the Haemers improvement
(Θ≤7). The α-weighted conflict-hypergraph Q-valuation κ collapses exactly to α.

---

## 3. Object O3 — Gowers / analytic-rank box screen (defined; computations pending)

### 3.1 Definitions

For a finite abelian group Γ (here (Z/q)^d) and symmetric connection set S⊂Γ∖{0},
G=Cay(Γ,S). For f:Γ→C and k≥2 the Gowers norms are

  ‖f‖_{U^k}^{2^k} = E_{x,h_1,…,h_k∈Γ} ∏_{ω∈{0,1}^k} C^{|ω|} f(x+ω·h).

A candidate analytic-rank functional is any function A_k(G) built from ‖·‖_{U^k}
which is (i) ≥α(G) after normalization and (ii) multiplicative/submultiplicative
under ⊠. We screen:
- k=2: for a Cayley graph, ‖1_A‖_{U^2}^4 = (1/|Γ|)Σ_ξ |\hat 1_A(ξ)|^4; the
  independent-set constraint (1_A*1_A)(h)=0 for h∈S∖{0} is exactly a condition on
  |\hat 1_A|^2 ≥0, i.e. the Delsarte LP whose optimum for C_q^d is ϑ(C_q)^d.
  Hence the U^2/analytic-rank level collapses to the Lovász/Delsarte θ wall (no gain).
- k≥3: independence does not force vanishing of higher-order additive correlations:
  independent sets contain 3-APs (e.g. {0,2,4}⊂C7 is independent and a 3-AP with
  step 2), and explicit maximum codes have large U^3 statistics. Thus no
  inverse-theorem-style implication "independent ⇒ small U^k norm" exists; an
  analytic-rank bound cannot be normalized from the independence constraint alone.
- As a rank invariant of a *fitting tensor*, analytic rank fails the strong-product
  spectral axiom G3 (already recorded P4-10 / W2-13); the screen reproduces the
  reason: analytic rank is not multiplicative/subadditive in the needed direction.

### 3.2 Exact computation (outputs/gowers_analytic_screen.json)

Run `scripts/gowers_analytic_screen.py` (64 s; all exact except the marked C7
analytic-rank Monte-Carlo estimate, seed 20261221, 200000 samples).

**(a) Delsarte / U² LP equals ϑ(C_q)^d exactly (HiGHS):**

| graph | Delsarte/U² LP value | reference |
|---|---:|---|
| C5 | 2.2360679774997894 | √5 |
| C7 | 3.317667207394096 | 7cos(π/7)/(1+cos(π/7)) |
| C5² | 5.0 | (√5)² |
| C7² | 11.006915699018132 | ϑ(C7)² = 11.006915699018139 |

Hence level-2 (U²/analytic-rank) spectral information is *exactly* the Lovász θ
wall, with the same value. No improvement possible.

**(b) Higher-order Gowers statistics of maximum independent sets** (MILP-found
maximum codes; random control of the same size):

| graph | α | density | U²(1_A) | U³(1_A) | #ordered 3-APs in A | random U³ | random 3-APs |
|---|---:|---:|---:|---:|---:|---:|---:|
| C5 | 2 | 0.400 | 1.04664 | 0.57996 | 2 | 0.57996 | 2 |
| C7 | 3 | 0.429 | 1.28355 | 0.58515 | 5 | 0.58515 | 5 |
| C5² | 5 | 0.200 | 1.35791 | 0.44721 | **25** | 0.35051 | 9 |
| C7² | 10 | 0.204 | 1.66657 | 0.34938 | **26** | 0.32235 | 26 |

For the squares the maximum independent codes have strictly larger U³ than a
random set of the same size (C5²: 0.447 vs 0.351; 25 vs 9 ordered 3-APs), and
all codes have nonzero 3-AP counts. Independence allows (indeed favours)
additive structure at order 3: there is no implication "independent ⇒ small
U^k norm" for k≥3, so no inverse-theorem normalization to an α upper bound.

**(c) Analytic rank of the natural closed-clique fitting tensor**
`T_1(i,j,k)=1` iff i,j,k are pairwise equal or adjacent (weakly fitting for C_q;
diagonal 1, zero on independent non-diagonal triples). Using
`bias(T_1)=E_{y,z}[v(y,z)=0]` with `v_i(y,z)=Σ_{j,k}T_1(i,j,k)y_j z_k`, exact
enumeration over y∈F_5^5 gives:

- q=5: bias = 0.0010003456, **AR(T₁)=4.2918**; AR(I₁)=0.63479;
  Lovett bound AR/AR(I₁)=**6.76** ≥ α(C5)=2 (loose).
- q=7: Monte-Carlo over 200000 y∈F_7^7 (seed 20261221):
  E[7^{nullity M(y)}]=4.0075±0.0821, bias estimate 4.866e−6,
  **AR(T₁)≈6.287±0.011**; AR(I₁)=0.68188; Lovett bound ≈**9.22** ≥ α(C7)=3.
  (Numerical estimate only; rank histogram of M(y): rank 7: 156316, 6: 39691,
  5: 3689, 4: 264, 3: 40 out of 200000.)

The level-1 analytic-rank bound is loose (9.22 > ϑ(C7)) and, as recorded in prior
P4-10/W2-13, analytic rank is not a strong-product spectral point (no all-n
multiplicative law); at best it is a finite-level bound.

---

## 4. Object O4 — tropical (non-Archimedean Q-valuation) rank screen

### 4.1 Definition

A fitting tropical matrix for C_q is a q×q matrix over (R∪{∞}, min, +) with
finite diagonal, ∞ on non-edges, arbitrary finite entries on edges. Its tropical
rank r_tr(M) is the largest k for which some k×k minor has a unique minimising
permutation in the tropical determinant. For an independent set A, M[A,A] is
diagonal-finite with ∞ off-diagonal, so the identity is the unique finite
permutation and r_tr(M) ≥ |A|. If tropical rank is submultiplicative under
Kronecker product, then Θ(C_q) ≤ min_M r_tr(M).

### 4.2 Exact computation (outputs/tropical_valuation_rank.json)

`scripts/tropical_valuation_rank.py` (0.5 s; exact rational/integer enumeration):

| matrix | tropical rank | α | ϑ |
|---|---:|---:|---:|
| C5 closed-neighbourhood 0/∞ | **3** | 2 | 2.2361 |
| C7 closed-neighbourhood 0/∞ | **5** | 3 | 3.3177 |
| C5 random integer edge weightings (100 trials) | min **4** (hist {4:32,5:68}) | | |
| C7 random integer edge weightings (100 trials) | min **5** (hist {5:1,6:51,7:48}) | | |

Submultiplicativity of tropical rank was checked on 400 random 2×2 tropical
matrices (entries in {0,1,2,∞}, Kronecker products 4×4): no violation
(max excess 0). Even granting submultiplicativity, the tropical-Haemers bound is
an integer ≥3 for C5 (above √5) and ≥5 for C7 (above ϑ), so this Q-valuation
descendant is far too coarse.

---

## 5. What is genuinely new, what collapsed, what is missing

| object | new? | verdict | missing lemma / falsifier |
|---|---|---|---|
| O1 Q-valuation translate invariant τ | new weighted/valuation form; kernel = prior 5^d proof | **valid, all-n, sharp; value 5 > ϑ(C7)** | none for the floor (proved all d, all w∈Q_{>0}^d); falsifier would be a feasible P or weight with rank <5^d (none) |
| O2A clique-conflict fractional cover | classical reference, not new | collapses to 3.5 (C7), 2.5 (C5), 9 (G27), (7/2)^d | cannot improve: LP dual fractional packing |
| O2B α-weighted conflict Q-valuation κ | new formulation | **collapse theorem κ≡α; not submultiplicative** (C7² witness) | none: exact |
| O3 Gowers / analytic rank | new exact screen | U² LP = ϑ(C_q)^d exactly; U³ does not vanish; analytic-rank level-1 bound ≈9.22 for C7; not a spectral point | missing: a higher-order independence constraint or a sub-ϑ analytic-rank functional |
| O4 tropical rank Q-valuation | new screen | integer ≥5 for C7, ≥3 for C5; tested submultiplicative, far above ϑ | general submultiplicativity proof still to write; value cannot beat ϑ |

**Sharp missing lemma for the whole topic.** Any strict sub-ϑ upper bound must
come from an invariant outside the polynomial/translate ideal (5^d), fractional
clique covers (3.5), U² analytic rank (=ϑ), α-cover valuations (≡α) and tropical
rank (≥5). The one open shape recorded in DIAGNOSIS/prior P4-11 is a
**non-fitting / non-polynomial tensor or hypergraph invariant Q** with
Q(C7)<3.3176672073940954, normalization α≤Q, restriction-monotonicity, and
submultiplicative/additive closure under ⊠ (the sub-partition-rank Q̃<pr̃
direction). No candidate with those laws was found here; the present work
sharpens the barriers around all adjacent algebraic/combinatorial valuations.

## 6. Reproduce

```
cd <this dir>/scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error q_valuation_translate.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error hypergraph_conflict_valuations.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gowers_analytic_screen.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error tropical_valuation_rank.py
```

Artifacts: `outputs/q_valuation_translate.json`,
`outputs/q_valuation_translate.run.log`,
`outputs/hypergraph_conflict_valuations.json`,
`outputs/hypergraph_conflict_valuations.run.log`,
`outputs/gowers_analytic_screen.json`, `outputs/tropical_valuation_rank.json`,
`submission.json`.
