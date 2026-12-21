# p1a-w2 — Vrana asymptotic spectrum Δ(G,≤): flat-vs-contracting analogue and additive-combinatorics spectral points on C₇ vs C̄₇

**Agent:** `p1a-w2` (Pod 1a, subteam `additive_combinatorics`, parent `pod1-addcomb`)
**Status vocabulary:** proved (written proof) · computer-assisted (exact arithmetic) · numerical · killed / refuted.
**Gate:** current shared gate is **2026-12-20-v5**; all three `gate_result.json` files were rerun against v5 and carry `gate_version: "2026-12-20-v5"` with 35 checks each. Species-2 keys emitted: `Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`.

**Bottom line:** No new Vrana spectral point below ϑ(C₇) was constructed; **corridor unchanged**. All arithmetic checks on the known points are consistent and exact. The graph-spectrum “flat vs contracting” analogue is analysed from first principles: a uniform flat/PSD corner deformation can *never* give φ(C₇)<ϑ(C₇) with φ(C̄₇)>ϑ(C̄₇); the target is a **crossed** point (enlarge the theta corner on C₇, shrink it on C̄₇), which is neither the flat/Hilbert class nor any known contraction class. One additive-combinatorics candidate (independent-3-AP-density radial corner) **passes the current v5 Species-2 gate 35/35 checks** (including `P3=2,C4=2,P6=3,C9=4.1722898196≥4,Pet=4≥4` and all `gate0` α lower bounds) but is **exactly refuted** by Vrana S2 multiplicativity (φ(C₇²)=10.1548277 ≠ φ(C₇)²=10.6284595; φ(C₅²)=5 ≠ 5.6468525; φ(C₇⊠C̄₇)=7 ≠ 7.0729636) and by an explicit C2 upper-inclusion witness (inner product `1.0466410415 > 1`). A second additive candidate (AP/Bohr relaxation of STAB°) collapses to α(G) and is killed by the gate. **A gate pass is provisional and is not a proof of spectrality; the radial candidate is not proposed as a true spectral point.**

---

## 0. Deliverables and files

| Path | Contents |
|---|---|
| `script.py` | reproducible exact/numerical computation, ~5 s; prints one JSON object |
| `output.json` | captured stdout of `script.py` |
| `candidates/ap_density_radial/` | `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` — gate-passing provisional candidate + exact kill record |
| `candidates/ap_bohr_stab/` | `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` — killed additive candidate |
| `calibration/chi_f_componentwise/` | gate-sensitivity calibration counterexample (not a candidate) |
| `kill_record.json` | machine-readable exact kills, witnesses, gate results |
| `submission.json` | submission metadata |

Run environment: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`; no `__pycache__` or compiled binaries left.

---

## 1. Source conventions, and one correction to the task/lead normalisation

From Vrana, *Probabilistic refinement of the asymptotic spectrum of graphs*, arXiv:1903.01857 (Combinatorica 41 (2021) 873–904), §1 and §5 (extracted text inspected at `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/refs/1903.01857.txt`, lines 45–80, 1245–1265, 1392–1418):

A spectral point f : 𝒢 → ℝ≥0 satisfies
- **(S1)** f(G ⊔ H) = f(G) + f(H) (disjoint union);
- **(S2)** f(G ⊠ H) = f(G) f(H) (**equality**, strong product);
- **(S3)** if there is a homomorphism H̄ → Ḡ between complements then f(H) ≤ f(G) (co-homomorphism monotonicity);
- **(S4)** f(K₁) = 1.

**Correction (verified from the axioms and from the paper):** (S1)+(S4) force f(K̄_m) = m, where K̄_m is the *edgeless* m-vertex graph. They do **not** force f(K_n)=n. In fact all listed classical spectral points — Lovász ϑ, fractional clique cover χ_f, fractional Haemers H_f^F — satisfy f(K_n)=1. The lead/task phrase “φ(K_n)=n” is a mis-normalisation (it should be φ(K̄_n)=n). The gate uses the correct forced values `Kbar_m`, so this does not affect gate arithmetic, only the header convention.

**α is not a spectral point.** It is monotone and additive, but supermultiplicative: α(C₅²)=5 > α(C₅)²=4. It is the universal lower bound α(G) ≤ f(G) for every spectral point, and every spectral point equals α on perfect graphs (hence f(P₃)=2, f(C₄)=2, f(P₆)=3). The classical list in Vrana §1 is: Lovász ϑ, fractional clique cover χ_f (the maximum spectral point), complement of projective rank ξ_f, fractional Haemers H_f^F. Schrijver ϑ′ and Szegedy ϑ⁺ are further spectral points (Buckets 3, 10); on the gate graphs they equal ϑ (Schrijver numerically checked here on C₅,C₇,C̄₇,C₅²,C₉,Pet; Szegedy from map/exp99).

Convex-corner form (Vrana Theorem 5.10): F(G,P)=H_{C_f(G)}(P), f(G)=max_P 2^{H_{C_f(G)}(P)}, with corners C_f(G) satisfying
- **(C1)** C_f(K₁)=[0,1];
- **(C2)** C_f(G)⊗C_f(H) ⊆ C_f(G⊠H) ⊆ (C_f(G)*⊗C_f(H)*)*;
- **(C3)** C_f(G⊔H)=C_f(G)⊕C_f(H) (Minkowski sum);
- **(C4)** hom(φ:H→G) ⇒ φ*C_f(G) ⊆ C_f(H).

For vertex-transitive G with Aut-invariant corner, f(G)=1/c(G), c(G)=max{c : c𝟏 ∈ C_f(G)} (prior campaign `2026-12-20_2026-12-20_curvature-asymmetry`, `notes/theory_convex_corner.md`).

---

## 2. Known values on the fourteen v5 gate graphs (exact / exact-algebraic)

Graph keys: `Kbar_m` = edgeless m-vertex graph; P3,P6 paths; C4,C9 cycles; Pet = Petersen graph; products are strong products.

| Point | K̄₂ | K̄₃ | K̄₄ | P₃ | C₄ | P₆ | C₉ | Pet | C₅ | C₇ | C̄₇ | C₅² | C₇² | C₇⊠C̄₇ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| α (not spectral) | 2 | 3 | 4 | 2 | 2 | 3 | 4 | 4 | 2 | 3 | 2 | 5 | 10 | 7 |
| χ_f (frac. clique cover; max point) | 2 | 3 | 4 | 2 | 2 | 3 | 9/2 | 5 | 5/2 | 7/2 | 7/3 | 25/4 | 49/4 | 49/6 |
| fractional chromatic (not spectral) | 1 | 1 | 1 | 2 | 2 | 2 | 9/4 | 5/2 | 5/2 | 7/3 | 7/2 | 5 | 49/10 | 7 |
| additive-over-components χ_f (calibration only) | 2 | 3 | 4 | 2 | 2 | 2 | 9/4 | 5/2 | 5/2 | 7/3 | 7/2 | 5 | 49/10 | 7 |
| Lovász ϑ (flat/PSD point) | 2 | 3 | 4 | 2 | 2 | 3 | ϑ₉ | 4 | √5 | ϑ₇ | 7/ϑ₇ | 5 | ϑ₇² | 7 |
| Schrijver ϑ′ | 2 | 3 | 4 | 2 | 2 | 3 | ϑ₉ | 4 | √5 | ϑ₇ | 7/ϑ₇ | 5 | ϑ₇² | 7 |
| Szegedy ϑ⁺ | 2 | 3 | 4 | 2 | 2 | 3 | ϑ₉ | 4 | √5 | ϑ₇ | 7/ϑ₇ | 5 | ϑ₇² | 7 |
| fractional Haemers H_f^F | 2 | 3 | 4 | 2 | 2 | 3 | 9/2 | ∈[4,5] | 5/2 | 7/2 | ∈[7/3,5/2] | 25/4 | 49/4 | ∈[49/6,35/4] |

with ϑ₇ = 3.3176672073940953927…, 7/ϑ₇ = 1+sec(π/7) = 2.1099162641747423828…, ϑ₉ = 4.3600895814….
Notes on non-vertex-transitive graphs: P3 is perfect so χ_f(P3)=α(P3)=2 (not n/ω=3/2 and not n/α=3/2; fractional chromatic χ_f(P3)=2 because P3 is bipartite with an edge); P6 bipartite so χ_f(P6)=2; C4 χ_f=2; C9 vertex-transitive χ_f=9/α=9/4; Pet vertex-transitive χ_f=10/4=5/2.

**Exact Z[ρ] arithmetic (computer-assisted, exact).** With ρ=2cos(π/7), ρ³=ρ²+2ρ−1:
- ϑ(C₇) = 7ρ/(2+ρ) = −1 + 6ρ − 2ρ²;
- ϑ(C̄₇) = 7/ϑ(C₇) = 5 + 2ρ − 2ρ²;
- the product in Z[ρ] is exactly (7,0,0), i.e. **ϑ(C₇)ϑ(C̄₇)=7 exactly**. 85-digit decimal values in `output.json → exact_algebra_Zrho`.

**SDP cross-checks (numerical, cvxpy CLARABEL).** `max ⟨J,X⟩ s.t. X≽0, Tr X=1, X_ij=0 on edges` reproduces ϑ on C₅,C₇,C̄₇,C₅²,C₉,Pet with absolute residuals `1.8e-9, 3.0e-9, 3.4e-9, 1.8e-9, 1.4e-8, 1.1e-8`. Adding entrywise `X≥0` (Schrijver ϑ′) gives residuals `7.9e-9, 6.1e-10, 2.3e-10, 7.1e-10, 8.9e-10, 9.6e-9` — **ϑ′=ϑ on all six**. Szegedy ϑ⁺ equality from map/exp99, not recomputed.

**Exact graph invariants (computer-assisted).** α, ω computed by integer MILP (scipy HiGHS) and small-n bitmask enumeration; all values verified as independent sets/cliques and match anchors (α(P3)=2, α(C4)=2, α(P6)=3, α(C9)=4, α(Pet)=4, α(C₅²)=5, α(C₇²)=10, α(C₇⊠C̄₇)=7, ω(C₇⊠C̄₇)=6).

**Gate screen of known points (current v5 gate, mirrored in `script.py`):**
- ϑ, ϑ′, ϑ⁺: pass Gate 1, Gate 2, complement duality; **fail** only the two strict Gate-3 inequalities by *equality* (v5's 1e-9 margin correctly rejects float replicas).
- χ_f (fractional clique cover): passes everything except **Gate 3 C₇ < ϑ(C₇)** (7/2 > ϑ₇).
- fractional Haemers: same failure at C₇ (7/2 > ϑ₇); C̄₇ ≥7/3 > ϑ(C̄₇); product ≥49/6 > 7.
- fractional chromatic: fails Gate-1 validity on K̄_m (value 1<m) and gate0 lower bounds C₇,C₇²,P₆,C₉,Pet.
- additive-over-components χ_f: passes v1 Gate-1–3 checks but **fails v5 gate0 at C₇ (7/3<3.25884), C₇² (4.9<10), P₆ (2<3), C₉ (9/4<4), Pet (5/2<4)**; also violates α≤φ at C₇ and S2 at C₅² (5<25/4).
- α: passes the new perfect/odd-cycle gate0 bounds P3,C4,P6,C9,Pet trivially but fails gate0 C₇ (3<3.25884), submultiplicativity (5>4, 10>9, 7>6), Gate 2 (2<√5), Gate 3 C̄₇ (2<2.109916), complement duality (6<7).

---

## 3. Co-homomorphism preorder, complement squeeze, curvature asymmetry, finite-poset LP

**Co-homomorphism preorder (exact backtracking, computer-assisted)** on `{K2,P6,C5,C7,Cbar7,C9,Pet}`: H≤G iff there is a homomorphism H̄→Ḡ. Non-trivial pairs: `C5≤C7, C5≤C9, C5≤P6, C5≤Pet, C7≤C9, C7≤Pet, Cbar7≤C5, Cbar7≤C7, Cbar7≤C9, Cbar7≤P6, Cbar7≤Pet, K2≤C5, K2≤C7, K2≤C9, K2≤Cbar7, K2≤P6, K2≤Pet, P6≤C7, P6≤C9, P6≤Pet`. Explicit pinches verified: `C̄₇≤C₅` via C₇→C₅, i↦i mod 5; `C₅≤C₇` via the 5-cycle (0,2,4,1,3) inside C̄₇.

Consequences (written proof): complement squeeze 7/φ(C₇) ≤ φ(C̄₇) ≤ φ(C₅) ≤ 5/2 (last because χ_f is the maximum spectral point and χ_f(C₅)=5/2); constant value F(C₇,u_S)=log₂3 on any 6-vertex induced P₆ and F(C̄₇,u_S)=log₂2 for every spectral point (perfect induced subgraphs).

**Curvature asymmetry (recomputed; exact identity checked to ~1e-16).** j=log₂(f(C₇)/3), j̄=log₂(f(C̄₇)/2):
j + j̄ = log₂(7/6) + log₂(f(C₇)f(C̄₇)/7) ≥ log₂(7/6) = 0.2223924213… (Vrana Prop. 4.2 + perfect anchors).

| Point | f(C₇) | f(C̄₇) | j (bits) | j̄ (bits) | j+j̄−log₂(7/6) | spectral? |
|---|---:|---:|---:|---:|---:|---|
| ϑ (=ϑ′=ϑ⁺) | 3.317667 | 2.109916 | 0.1452066772 | 0.0771857441 | 0.0 | yes (xy=7 boundary) |
| χ_f (max point) | 3.5 | 7/3 | 0.2223924213 | 0.2223924213 | 0.2223924213 | yes |
| fractional Haemers (upper endpoint) | 3.5 | 2.5 | 0.2223924213 | 0.3219280949 | 0.3219280949 | yes |
| fractional chromatic additive | 7/3 | 7/2 | −0.3625700794 | 0.8073549221 | 0.2223924213 | **no** (v1 calibration only) |
| α | 3 | 2 | 0 | 0 | −0.2223924213 | no (product 6<7) |
| reflection F_t, t=0.005 | 3.310168 | 2.114697 | 0.1419417600 | 0.0804506613 | 0 | **no** (fails P3 at K̄₂, f(P₆)<3) |
| reflection F_t, t=0.01 | 3.302685 | 2.119488 | 0.1386768429 | 0.0837155785 | 0 | no |
| reflection F_t, t=0.02 | 3.287770 | 2.129103 | 0.1321470085 | 0.0902454128 | 0 | no |
| reflection F_t, t=0.03 | 3.272923 | 2.138761 | 0.1256171742 | 0.0967752471 | 0 | no |

**Any beating point must have j<0.1452066772 and j̄>0.0771857441** (if f(C₇)<ϑ(C₇), complement duality gives f(C̄₇)≥7/f(C₇)>7/ϑ(C₇)=ϑ(C̄₇)). The reflection family shows scalar window + exact jump asymmetry are *not sufficient*.

**Finite-poset log-LP relaxation (numerical; HiGHS).** Variables y_G=log φ(G) for G∈{C₅,C₇,C̄₇,C₅²,C₇²,C₇⊠C̄₇,P₆,Pet,C₉,K₂}; constraints: S2 equality on the three strong products; S3 monotonicity for the computed co-hom preorder; P₆=3, K₂=1 (perfect anchors); α lower bounds; χ_f upper bounds (maximum point); complement duality logφ(C₇)+logφ(C̄₇)≥log7 (and 2logφ(C₅)≥log5). No finite-power data beyond α(C₇²)=10 and no corner axioms beyond S2-on-products.
- **min φ(C₇)=√10=3.1622776602**, max φ(C₇)=3.5 (χ_f). (√10 from φ(C₇²)=φ(C₇)²≥α(C₇²)=10.)
- Target window feasible: with 3.26≤φ(C₇)≤3.31 and φ(C̄₇)≥2.12 the LP is feasible (example: φ(C₇)=3.26, φ(C̄₇)=7/3, φ(C₅)=5/2, φ(C₅²)=25/4, φ(C₇²)=10.6276, φ(C₇⊠C̄₇)=7.6067=3.26·7/3).
- Interpretation: scalar axioms + multiplicativity + poset monotonicity + lower/upper bounds neither obstruct nor force a beating tuple; the region is underdetermined without deep finite-power input.

---

## 4. “Flat vs contracting” for the graph spectrum: what it could and could not be

The claimed Nov-2026 VP≠VNP “flat-vs-contracting spectral-point dichotomy” is **not verified here** (source audit is another worker's job; per parent checkpoint, Vrana–Zuiddam arXiv:2611.34664 (25 Nov 2026) proves path-connectedness of the tensor asymptotic spectrum and states its interpolation method also covers graphs/Shannon capacity matching Vrana 2019 — a connectedness statement, not a flat-vs-contracting dichotomy). We make no source claim about the Nov-2026 dichotomy; the following are first-principles consequences in Vrana's graph spectrum.

**Definition (proposed graph analogue).** ϑ is the natural “flat” (Euclidean/Hilbert/PSD) point, corner C_ϑ(G)=TH(Ḡ). Call f
- *θ-flat-dominated* if C_f(G) ⊆ TH(Ḡ) for all G;
- *θ-flat-dominating* if C_f(G) ⊇ TH(Ḡ) for all G;
- *known-contracting* if it is a rank/contraction-type point (fractional clique cover χ_f, fractional Haemers H_f^F), whose corners are smaller than TH(Ḡ) on the relevant graphs.

**Proved (written proof, using Vrana Lemma 5.3: A⊆B ⇒ H_A≥H_B).**
1. If C_f(G)⊆TH(Ḡ) for all G then H_{C_f}≥H_{TH}, hence **f(G)≥ϑ(G) for every G**. A flat/PSD-dominated point can never satisfy f(C₇)<ϑ(C₇). (Equality C_f=TH gives f=ϑ.)
2. If C_f(G)⊇TH(Ḡ) for all G then f(G)≤ϑ(G) for every G. With complement duality f(C₇)f(C̄₇)≥7=ϑ(C₇)ϑ(C̄₇) and f≤ϑ on both, equality is forced on C₇ and C̄₇: **no strict beating in this uniform direction either.**
3. Known contraction points shrink the corner on **both** C₇ and C̄₇: χ_f(C₇)=7/2>ϑ(C₇), χ_f(C̄₇)=7/3>ϑ(C̄₇); H_f^F(C₇)=7/2>ϑ(C₇), H_f^F(C̄₇)∈[7/3,5/2]>ϑ(C̄₇). Their jumps are j=log₂(7/6)=0.222392 on C₇ and j̄≥0.222392 on C̄₇ — maximally concave on both, the wrong direction at C₇.
4. **Target is a crossed point:** any beating f must **enlarge** the theta corner at C₇ while **shrinking** it at C̄₇; equivalently j<0.145207 and j̄>0.077186. It is neither flat/PSD-dominated nor any known contraction point.

**Conclusion.** A “flat-vs-contracting” dichotomy that only names the two known classes (flat/Hilbert and rank-contraction) **cannot force** a point below ϑ(C₇): flat points are ≥ϑ everywhere, known contraction points are ≥ϑ on both C₇ and C̄₇, and the target lies in a third crossed region. A useful graph dichotomy would leave room for (or separately exclude) this crossed class by a new inequality. Scalar/curvature constraints alone are insufficient: reflection F_t meets them and is non-spectral, and the finite-poset LP permits φ(C₇) down to √10 and up to 3.5 with the beating window feasible.

---

## 5. Additive-combinatorics candidates and exact kills

### 5.1 Additive invariants computed (computer-assisted, exact rational counts)
Ordered 3-term arithmetic progressions (y−δ, y, y+δ), δ≠0, in the Cayley group, whose three vertices are independent:

| G | total ordered 3-APs | independent ordered 3-APs | R(G) |
|---|---:|---:|---:|
| C₅ | 20 | 0 | 0 |
| C₇ | 42 | 14 | 1/3 |
| C̄₇ | 42 | 0 | 0 |
| C₅⊠C₅ | 600 | 200 | 1/3 |
| C₇⊠C₇ | 2352 | 1568 | 2/3 |
| C₇⊠C̄₇ | 2352 | 1078 | 11/24 |
| C₉ | 72 | 36 | 1/2 |

Maximal independent sets of C₇ are exactly 3-APs with difference ±2; C₅ and C̄₇ have zero independent 3-APs; C̄₇ max independent sets are edges of C₇ = 2-APs. Max-independent-set additive energies: C₇ {0,2,4}: E=19, E/k³=19/27; C̄₇ {0,1}: E=6, E/k³=0.75. Connection-set additive energies (normalised): C₅ 0.75, C₇ 0.75, C̄₇ 0.6875, C₅² 0.421875, C₇² 0.421875, C₇⊠C̄₇ 0.481778.

### 5.2 Candidate `P1A-W2-AP-RADIAL-01` — **passes v5 gate 35/35, exactly refuted as a spectral point**

**Definition.** For a vertex-transitive Cayley gate graph set λ(G)=κ(R(G)−1/4), κ=2; c(G)=1/ϑ(G)+λ(G)(1/α(G)−1/ϑ(G)); propose corner C(G)=s(G)·TH(Ḡ) with s(G)=ϑ(G)c(G), so φ(G)=1/c(G). Perfect graphs P3,C4,P6 take the forced perfect value φ=α (2,2,3); Pet has α(Pet)=ϑ(Pet)=4 so the radial deformation has zero room, φ(Pet)=4; C₉ is a Cayley odd cycle using the same formula with R(C₉)=1/2, giving λ=0.5, c=0.2396765429, φ(C₉)=4.172289819589371; K̄_m uses φ(K̄_m)=m.

**Values (v5):** K̄₂=2, K̄₃=3, K̄₄=4, P₃=2, C₄=2, P₆=3, C₉=4.172289819589371, Pet=4.0, C₅=2.376310692257902, C₇=3.2601318201145175, C̄₇=2.1695330049003543, C₅²=5.0, C₇²=10.154827742766741, C₇⊠C̄₇=7.0.

**Shared gate (current v5): `passed: true`, 35/35 checks, runtime ~2.0 s** (`candidates/ap_density_radial/gate_result.json`). Margins: φ(C₇) 0.057535 below ϑ(C₇), 0.001291 above certified lower bound 3.2588400662; φ(C̄₇) 0.059617 above ϑ(C̄₇); φ(C₅) 0.140243 above √5; product 7.0729636≥7. Gate passes for every κ with 0<κ≤2.0456891278 (all members fail S2 as below).

**Exact kills (why it is NOT a spectral point):**
1. **S2 fails at C₇²:** φ(C₇²)=10.1548277428 but φ(C₇)²=10.6284594845 (ratio 0.9554374). Also below certified Θ(C₇)² lower (3.2588407547)²=10.6200430648. Vrana S2 requires equality; the gate only checks ≤.
2. **S2 fails at C₅²:** φ(C₅²)=5.0=α(C₅²)=Θ(C₅²) while φ(C₅)²=5.6468525061>5 (ratio 0.8854490). C₅² is tight and the candidate pushed φ(C₅) above √5=Θ(C₅), so equality is impossible.
3. **S2 fails at C₇⊠C̄₇:** φ(C₇⊠C̄₇)=7.0 but φ(C₇)φ(C̄₇)=7.0729635841 (ratio 0.9896842).
4. **C2 upper-inclusion explicit witness.** C(G)=s(G)TH(Ḡ) has C(G)*=(1/s(G))TH(G). Take a₁=a₂=(1/s(C₇))·(ϑ(C₇)/7)·𝟏₇ ∈ C(C₇)* and b=c_rad(C₇²)𝟏₄₉ ∈ C(C₇²). Then
   ⟨a₁⊗a₂, b⟩ = 49·((ϑ(C₇)/7)/s(C₇))²·c_rad(C₇²) = **1.0466410415 > 1**, violating the upper half of C2: C(C₇²) ⊄ (C(C₇)*⊗C(C₇)*)*. (s(C₇)=1.0176481782, s(C₇²)=1.0839096416, c_rad(C₇²)=0.0984753287.)
5. Corner family also fails C3 (Minkowski additivity: radial scalings s(G) differ) and C4 generally; clean exact refutations are items 1–4.

**Verdict:** gate pass is provisional only; **refuted as a spectral point** by S2 and C2-upper. Retained as gate-sensitivity + kill record. The current v5 Species-2 gate still does not test Vrana's equality (only submultiplicativity ≤), and its gate0 lower bounds stop at α(C₇²)=10 rather than Θ(C₇)²≈10.62.

**Closed-bucket check:** closest Buckets [3,12,17,18]; not a fixed-level Lasserre/Terwilliger SDP, not an ℓ₂/Hilbert PSD relaxation (it deliberately enlarges the theta corner on C₇ and shrinks it on C̄₇), not a U²-Cauchy–Schwarz additive-energy bound, not a single/multi-mode Bohr SDP. New radial convex-corner deformation driven by independent-3-AP density; killed by exact multiplicativity/C2, not by any closed SDP relaxation.

### 5.3 Candidate `P1A-W2-AP-BOHR-02` — additive/progression relaxation of STAB°, killed by the gate

**Definition.** C_AP(G)={b≥0 : ∑_{v∈I} b_v≤1 for every independent set I that is an arithmetic progression in the Cayley labelling}. On C₅,C₇,C̄₇ every maximal independent set is an AP, so C_AP(G)=STAB(G)° and φ(G)=α(G). On perfect graphs P3,C4,P6 the relaxation gives α=(2,2,3); on C9,Pet α=(4,4).

**Values (v5):** K̄₂=2, K̄₃=3, K̄₄=4, P₃=2, C₄=2, P₆=3, C₉=4, Pet=4, C₅=2, C₇=3, C̄₇=2, C₅²=5, C₇²=10, C₇⊠C̄₇=7.
**Shared gate (v5): `passed: false`** (it passes the new P3,C4,P6,C9,Pet α bounds); failed: `gate0.known_lower_bound.C7` (3<3.25884), `gate1.submultiplicative.C5_sq` (5>4), `gate1.submultiplicative.C7_sq` (10>9), `gate1.submultiplicative.C7_x_Cbar7` (7>6), `gate2.C5` (2<√5), `gate3.Cbar7_above_vartheta` (2<2.109916), `complement_duality.C7_Cbar7` (6<7).
**Exact C2-lower witness:** x=½𝟏₅ ∈ C_AP(C₅); x⊗x=¼𝟏₂₅ ∈ C_AP(C₅)⊗C_AP(C₅); but every independent 5-set in C₅² induces K̄₅ and forces ∑b_v≤1, while 5·(¼)=5/4>1, so x⊗x∉C_AP(C₅²). C2 lower inclusion fails exactly.
**Verdict:** killed; it is the α point (not S2-multiplicative). Closest Buckets [1,12].

### 5.4 Gate-sensitivity calibration (not a candidate)

Componentwise additive fractional chromatic number: values (K̄₂,K̄₃,K̄₄,P₃,C₄,P₆,C₉,Pet,C₅,C₇,C̄₇,C₅²,C₇²,C₇⊠C̄₇) = (2,3,4,2,2,2,9/4,5/2,5/2,7/3,7/2,5,49/10,7). It **passed every numeric Gate 1–3 check of gate v1**; the current **v5 gate catches it** at `gate0.known_lower_bound.C7` (7/3<3.25884), `C7_sq` (4.9<10), `P6` (2<3), `C9` (9/4<4), `Pet` (5/2<4). It is definitely not spectral: φ(C₇)=7/3<α(C₇)=3, φ(P₆)=2<α(P₆)=3 and φ(C₅²)=5<25/4=φ(C₅)² (S2 fails). Recorded only as a gate-sensitivity datum; not a candidate.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Vrana S1–S4 force φ(K̄_m)=m; φ(K_n) not fixed; α not spectral; known list = ϑ, χ_f, ξ_f*, H_f^F (+ϑ′,ϑ⁺) | proved (written proof, source-checked) | §1; Vrana extraction lines 45–80; α(C₅²)>α(C₅)² |
| ϑ(C₇)=−1+6ρ−2ρ², ϑ(C̄₇)=5+2ρ−2ρ², exact product 7 in Z[ρ] | computer-assisted (exact arithmetic) | `output.json → exact_algebra_Zrho` |
| Known values on 14 v5 gate graphs; χ_f=n/ω (vertex-transitive) and χ_f=α (perfect); products multiplicative; complement squeeze | computer-assisted (exact rationals + MILP) | §2 table; `known_points` |
| ϑ′=ϑ on C₅,C₇,C̄₇,C₅²,C₉,Pet | numerical SDP (residuals ≤1.4e-8) | `sdp_cross_checks` |
| Co-hom preorder on minimal poset; pinch maps | computer-assisted (exact backtracking) | `cohomomorphism_preorder` |
| Curvature identity and beating-point necessity j<j_θ, j̄>j̄_θ | proved (written proof; numerical identity check) | §3; `curvature_asymmetry_*` |
| Finite-poset LP: φ(C₇)∈[√10,3.5]; beating window feasible | numerical LP (HiGHS, status Optimal) | `poset_log_LP_relaxation` |
| Flat/PSD-dominated or flat-dominating corner families cannot strictly beat ϑ | proved (written proof via Vrana Lemma 5.3 + complement duality) | §4 items 1–2 |
| Known contraction points ≥ϑ on both C₇ and C̄₇; target is a crossed point | proved (values from map/Vrana + log jumps) | §4 items 3–4 |
| AP-RADIAL-01 passes v5 gate 35/35 but fails S2 at C₇²,C₅²,C₇⊠C̄₇ and C2-upper witness 1.046641>1 | computer-assisted (evaluator + shared gate); **refuted** | `candidates/ap_density_radial/*` |
| AP-BOHR-02 collapses to α and fails v5 gate; C2-lower witness 5/4>1 | computer-assisted (evaluator + shared gate); **killed** | `candidates/ap_bohr_stab/*` |
| New genuine Vrana spectral point below ϑ(C₇) | **none constructed** | corridor unchanged |

**What is written proof vs numerical:** flat/PSD no-go statements, normalization correction, curvature necessity, S2/C2 refutations are algebraic/written proofs; values use exact rational/algebraic arithmetic or integer MILP. SDP cross-checks and finite-poset LP are numerical only. The shared gate pass of AP-RADIAL-01 is provisional and explicitly **not** a proof of spectrality — it is in fact refuted.

---

## 7. Prior art and novelty

Searched `research/` (outside Round-1 other-pod outputs) for `Vrana`, `asymptotic spectrum`, `anti-blocking`, `Bohr set`, `additive energy`, `3-AP`. Relevant prior work: Vrana arXiv:1903.01857 extraction; prior campaign `2026-12-20_2026-12-20_curvature-asymmetry` (`notes/theory_convex_corner.md`, `notes/literature.md`, `notes/literature_sources.json`: convex-corner axioms, reflection F_t, local-saturation corner, scalar Vrana cone); `2026-12-20_classical-spectral-point-vs-entanglement`; map Buckets 1–28 (especially 3, 10, 12, 16, 17, 18, 24, 27). Bucket 12 (U² Cauchy–Schwarz additive energy) and Bucket 18 (multi-mode Bohr SDP) are not re-run. New contributions: (i) exact Z[ρ] + SDP verification of the minimal-poset values including the v5 perfect/odd-cycle anchors; (ii) the finite-poset LP bound [√10,3.5] and target-window feasibility; (iii) first-principles flat-vs-contracting no-go and crossed-region characterization; (iv) the independent-3-AP-density radial corner, which passes the v5 gate but is exactly refuted, and the AP/Bohr relaxation kill. No duplicate of a closed Bucket 1–28 engine is proposed as a live mechanism.

## 8. Smallest falsifiers

- Refute the radial candidate as a spectral point: `φ(C₇²)=10.1548277428 ≠ 10.6284594845=φ(C₇)²` (Vrana S2 equality); or `φ(C₅²)=5 ≠ 5.6468525061`; or the C2 upper witness `<a1⊗a2,b>=1.0466410415>1`.
- Refute AP/Bohr: `5·(1/4)=5/4>1` on an independent 5-set of C₅².
- Flat/PSD no-go: a spectral point with C_f(G)⊆TH(Ḡ) for all G has H_{C_f}≥H_{TH} ⇒ f≥ϑ everywhere, so cannot beat ϑ(C₇).
- LP bound √10: any spectral point with φ(C₇)<√10 would contradict α(C₇²)≤φ(C₇²)=φ(C₇)².
