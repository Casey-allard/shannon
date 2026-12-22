# c7-e-w3 — Phase 38: M≥3 convex-hull geometry of n9 crystals; L/intersections, coset classes, row law, Carathéodory obstruction

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-182`) |
| Phase-38 target | theory of M≥3 convex hulls of n9 crystals: intersection L dimensions/coset-class counts/row law; Carathéodory/local minima; convexity/lower-envelope arguments; obstruction to drop below vertices |
| Status | `partial` — exact hull geometry for the 12 Phase37 w2 crystals computed. Pair sums: 58 generic pairs `rank(K_i+K_j)=6` (`H_i∩H_j` size343), 8 special rank5 pairs (size2401). Triples (220): ranks `r_S∈{7,8,9}` hist `{7:9,8:91,9:120}`; quotient `G/L` coset classes in union range **7057–351919** (min triple `n9best,n9Rphimin,n9scan_greedy_100`, rS7,dimL2,Lsize49; max triple rS9,dimL0). Quadruples (495): rS hist `{8:4,9:491}`; coset classes range **65197–468595**. General inclusion-exclusion formula for coset classes and exact row law derived. **No general convexity/quasiconcavity/minimum-at-vertex theorem for R2/Rphi on M≥3 hulls**; Carathéodory does not imply vertex minimum for non-quasiconcave objectives; edge tests (Phase37 all pairs interiors above endpoints) do not prove full-hull quasiconcavity. No theoretical obstruction to an M≥3 interior point beating vertices; no M≥3 continuous optimization in this theory member (w1/w2/w4); no claim/negative. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Hull geometry (`scripts/01_hull_geometry.py` → `outputs/01_hull_geometry.json`)

Crystal set = 12 Phase37 w2 crystals `p_j=uniform(H_j)/N`, `H_j=K_j⊥`, `N=117649`. For `S⊆[M]`, `L_S=∩_{k∈S}H_k=(Σ_{k∈S}K_k)^⊥`, dimension `9−r_S`, `r_S=rank(stacked K rows)`, size `7^{9−r_S}`.

- **Pairs:** 66 pairs; `r_ij=6` for58 (intersection size `7^3=343`), `r_ij=5` for8 (size `7^4=2401`, special shared-line pairs incl. n9best/Rphi-min and some greedy).
- **Triples:** 220; `r_S` hist `7:9, 8:91, 9:120` (dimL `2,1,0`). In quotient `Q=G/L_S` (dimension `r_S`), each `H_k/L_S` has dimension `r_S−3`; pairwise intersection `H_i∩H_j/L_S` size `7^{r_S−r_ij}`; triple intersection is `{0}`. Inclusion-exclusion:
  `#coset classes in ∪_k H_k/L_S = Σ_{∅≠T⊆S}(−1)^{|T|+1}7^{r_S−rank(K_T)}`.
  Computed triple union-size hist: `{7057:4, 7099:3, 7141:1, 7183:1, 49981:61, 50275:30, 351919:120}`. Min `7057` (triple `n9best,n9Rphimin,n9scan_greedy_100`: rS7,dimL2,Lsize49,all three pair ranks5); max `351919` (rS9,dimL0,generic).
- **Quadruples:** 495; `r_S` hist `{8:4,9:491}`; inclusion-exclusion coset-class counts range **65197–468595**; min at `{n9best,n9Rphimin,n9scan_greedy_100,p35_n9Rphimin_R2_R2}` (rS8, dimL1); max at four generic rS9 crystals. These counts are the exact number of x-cosets/L classes needed to evaluate a mixture of that subset; they grow quickly (no 97-class pair simplification for generic M≥3).

---

## 2. M≥3 row law and exact evaluation reduction

For weights `λ∈Δ_M`, `p_x=Σ_{k:x∈H_k}λ_k/N`. From Phase37,
`μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0` is a probability on box offsets for every x and crystal (because `Wp_k=θ^{-9}1`), `Z0=Nθ^{-9}=2.4159773526`. Mixture row:
```
K_x(x+d)=Σ_k λ_k μ_{k,x}(d)= W_d/Z0 · Σ_k λ_k 1_{x+d∈H_k}.
```
All `p_i^TWp_j=θ^{-9}`, so `m=θ^{-9}` constant; `p` is P9 face; `H−L≥.882103906111` concave entropy. Membership `x+d∈H_k` is `L_S`-invariant: for `x∈H_k/L_S` class and offset d, `x+d∈H_k` depends only on the class. Thus exact evaluation averages the sequential trie over `#∪H_k/L_S` coset classes (not over union size M·N); cost per class ~|box|=19683. This is the exact M≥3 evaluator reduction (w1/w2/w4 implementation); no Monte Carlo needed if class count manageable.

---

## 3. Convexity/concavity, Carathéodory, local minima, obstruction

- **Carathéodory:** the mixture weight simplex has dimension M−1; points p_j are distinct vertices. Carathéodory in the ambient affine space says any hull point is a combo of ≤D+1 vertices, but here M≤D+1 already, so it gives no reduction to fewer thanM vertices and no vertex-minimum theorem for a non-quasiconcave objective.
- **Lower-envelope/convexity:** `R2=ΣE[−lnC_i]−target`, `Rphi=ΣEφ(C_i)−target`, `R_J=Σ−ln(EC_i)−target`, `Rfull=−ln E[C_full]−target`. At M≥3 each `C_i` is a nonlinear collision of convex-combined rows over x cosets; `φ` concave but C nonlinear; target rational. **No general convexity, concavity, or quasiconcavity theorem on the M≥3 hull** is known. Actual entropy `H(p)` is concave and `H−L` concave, so its minimum over the hull is at a vertex of the crystal set; R2/Rphi are lower bounds, not the actual gap, so this does not transfer.
- **Edge evidence vs interior:** Phase37 all10 pair edges among five crystals and 3 pair edges had every interior point strongly above both endpoints; Phase31 same-H coset mixtures had interior above vertex. If R2/Rphi were quasiconcave on the full hull, this would imply minimum at an extreme point (iterate `f(Σλ_jp_j)≥min_j f(p_j)`), but pairwise curvature/edge tests do not prove quasiconcavity on M≥3 interiors; a joint triple interior could in principle dip below all pairwise/vertices if the function is not quasiconcave.
- **Local minima:** an interior local minimum under simplex weights would satisfy projected stationarity/KKT; no stationarity/convexity proof or candidate from theory. M≥3 continuous optimization (Dirichlet/SLSQP/projected/hillclimb) is w1/w2/w4; not computed in this theory member.
- **Obstruction to drop below vertices:** none proved; only empirical pairwise evidence. No negative/drop found in this member; no claim mixtures cannot beat vertices; no counterexample. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase38/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_hull_geometry.py` → `outputs/01_hull_geometry.json`, `outputs/01_run.log` | 12-crystal pair ranks/intersections, all220 triple ranks/L dims/coset-class hist + min/max, all495 quadruple ranks/coset hist, row-law/Carathéodory/obstruction theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase37 w2 `01_mix_search.json`, phase37 synthesis, phase38 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| 12-crystal pair geometry:58 rank6 intersections343,8 rank5 intersections2401 | exact rank enumeration | §1; `01_hull_geometry.json` |
| Triple geometry:220 triples rS hist7:9,8:91,9:120; L dims2,1,0; coset-class union range7057–351919 via inclusion-exclusion | exact | §1; JSON |
| Quadruple geometry:495, rS hist8:4,9:491; coset classes range65197–468595 | exact inclusion-exclusion | §1; JSON |
| M≥3 row law `K_x(x+d)=W_d/Z0 Σλ1_{x+d∈H_k}`, p_x=Σλ1/N, m=θ^{-9}; exact evaluation over L-coset classes; Z0=2.4159773526 | derivation | §2 |
| Carathéodory does not force vertex min; no general convexity/quasiconcavity for R2/Rphi on M≥3 hull; H−L concave only actual gap; edge evidence not proof | theory/obstruction | §3 |
| M≥3 continuous optimization/minima; proof mixtures cannot beat vertices; counterexample | **OPEN**, no claim | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
