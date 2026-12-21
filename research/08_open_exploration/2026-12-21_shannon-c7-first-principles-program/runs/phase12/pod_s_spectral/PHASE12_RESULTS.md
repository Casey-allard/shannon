# Pod S — PHASE 12 RESULTS (task-105, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase12/pod_s_spectral/`. **Status:** Phase-12 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..11 and `WILDCARD_IDEAS_2026-12-21.md` read-only.

**Task:** independently verify the m=4 theta-tight quotient graphs
`Q_H=C7^{⊠4}/H` (343 vertices, θ=θ(C7)^4/7) and the equality implication;
analyze structure, α/θ-tightness.

**Headline correction:** the memo's "**five** theta-tight" is not correct for
Lovász theta. There are **SIX θ-tight line orbits**; there are **FIVE
θ′-tight** (Schrijver) orbits (same list excluding `(0,1,1,2)`). Two of eight
orbits are genuinely θ-non-tight: `(0,0,1,2)` and `(0,1,1,3)`. The earlier
lead LP values `17.180196128`/`15.367024989` are exactly the **θ′** values for
`(0,1,1,2)`/`(0,1,1,3)` (theta/theta′ mix-up plus an asymmetric LP missing
sin constraints). w1, w2, w5 independently agree on six θ-tight.

---

## 1. Independent lines and quotient graphs (lead,w1,w2,w5)

`D4={0,±1}^4`; a line `H=span(v)≤F7^4` is admissible if `H∩D4={0}` (no
nonzero multiple of v in D4). Enumerating 400 projective lines gives **360
admissible lines**. Under coordinate permutations and sign changes (order
`2^4·4!=384`) they form **8 orbits**:

| rep H | orbit size | degree | edges | inertia (n+,n−,n0) | distinct eigs | θ | θ′ | θ-tight | θ′-tight |
|---|---:|---:|---:|---|---:|---:|---:|---|---|
| (0,0,1,2) | 24 | 62 | 10633 | (29,314,0) | 11 | **11.006915699** | 11.006915699 | no | no |
| (0,1,1,2) | 48 | 68 | 11662 | (115,228,0) | 47 | **17.307456172** | 17.180196128 | **yes** | no |
| (0,1,1,3) | 48 | 74 | 12691 | (125,218,0) | 47 | **16.576864043** | 15.367024989 | no | no |
| (0,1,2,3) | 32 | 80 | 13720 | (117,226,0) | 32 | **17.307456172** | 17.307456172 | **yes** | yes |
| (1,1,1,2) | 32 | 72 | 12348 | (123,220,0) | 35 | **17.307456172** | 17.307456172 | **yes** | yes |
| (1,1,1,3) | 32 | 78 | 13377 | (129,214,0) | 41 | **17.307456172** | 17.307456172 | **yes** | yes |
| (1,1,2,2) | 48 | 76 | 13034 | (119,224,0) | 50 | **17.307456172** | 17.307456172 | **yes** | yes |
| (1,1,2,3) | 96 | 80 | 13720 | (113,230,0) | 32 | **17.307456172** | 17.307456172 | **yes** | yes |

- `Q_H=Cay(F7^4/H,S)`, `S=π(D4\{0})` as a **set of distinct cosets** is a
  simple symmetric connected Cayley graph on 343 vertices. **π is not
  injective on D4 generally** (e.g. for H=(0,0,1,2), `(0,0,1,1)−(0,1? )`
  collides; explicit difference of D4 elements equal to H exists), so degree
  `|S|` varies (62,68,74,80,72,78,76,80) — NOT always80. All 360 lines satisfy
  H∩D4={0}, so no loops; edges counts above.
- **Spectrum:** `λ_k=Σ_{s∈S}ω^{k·s}` over distinct S, `k∈H^⊥` (343 characters);
  matches numpy `eigvalsh` to ≤2e-13 for all eight. Inertia signatures are all
  pairwise distinct, so **no two reps are isomorphic** (in particular 0123 and
  1123, both degree80).
- **B4 check:** using the stronger `H∩B4={0}` with `B4={0,±1,±2}^4` gives only
  128 lines / 2 orbits [(0,1,2,3),(1,1,2,3)]; not the intended family.
  Memo's "D4={0,±1}^4" is the 360-line family.

## 2. θ and θ′ values (w1,w2,w5; numerical LP, not exact algebraic)

Target `θ(C7)^4/7 = 17.307456172184565` (θ(C7)=3.3176672073940954; θ^4=
121.15219320529182). Delsarte/Lovász theta LP on the 343-vertex normal abelian
Cayley graph (translation averaging; primal/dual cross-checked, HiGHS
optimal, gaps ≤3.2e-13; explicit primal X certificates `TrX=1`, edge/X
residuals ≤2.3e-17, min eig ≥−4.7e-17). Schrijver θ′ LP adds `f≥0`.

**Six θ-tight reps:** `(0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)`
all θ=17.3074561721845. **Five θ′-tight:** same excluding `(0,1,1,2)`
(θ′=17.180196128 for it). Non-tight both: `(0,0,1,2)` θ=θ′=11.006915699
(=θ(C7)²); `(0,1,1,3)` θ=16.576864043, θ′=15.367024989. θ values are
numerical LP (matching θ^4/7 to ~1e-13), not exact rational/algebraic
certificates. θ(Q_H²)=θ(Q_H)²=299.548039152 (vertex-transitive theta
multiplicativity); no 117649-vertex LP attempted.

## 3. Equality implication — verified (w1,w2,w4,w5)

For H∩D4={0} and Q_H=Cay(F7^4/H,S), **even though π is not injective**:
- preimage of an independent set in `Q_H^n` is independent in `C7^{4n}`
  (adjacent x,y ⇒ coset difference ∈S^n ⇒ adjacent cosets);
- an `H^n`-invariant independent set descends (adjacent cosets have
  representatives differing by `D4^n\{0}`; translating by H gives an edge
  between selected reps).
Hence **`α^H(C7^{4n})=7^n α(Q_H^n)`**, `Θ(C7)^4 ≥ 7 Θ(Q_H)`, so
`Θ(Q_H)≤Θ(C7)^4/7≤θ(C7)^4/7=θ(Q_H)` for the six θ-tight H. Therefore for
**any one** of the six θ-tight quotients:
`Θ(Q_H)=θ(Q_H) ⇒ 7θ(Q_H)=Θ(C7)^4=θ(C7)^4 ⇒ Θ(C7)=θ(C7)`.
Contrapositive: `Θ(C7)<θ(C7)` ⇒ all six `Θ(Q_H)<θ(Q_H)`. This is a sufficient
one-way equality route, not necessary; θ(Q_H) already tight (six graphs) but
`Θ(Q_H)=θ(Q_H)` is OPEN. Non-tight reps cannot force equality. No finite
C7 bound claimed.

## 4. α(Q_H) and structure (w3, w4)

Explicit verified independent sets (greedy/ILS; saved npy):
- `(0,1,1,2)`: α≥**14**; `(0,1,2,3)`: ≥**14**; `(1,1,1,2)`: ≥**15**;
  `(1,1,1,3)`: ≥**15**; `(1,1,2,2)`: ≥**14**; `(1,1,2,3)`: ≥**15**.
- Upper for all six: **α≤⌊θ⌋=17** (θ=17.307456). Thus α∈[14,17] for 0112,0123,1122
  and [15,17] for 1112,1113,1123. **Exact α not certified.**
- HiGHS MILP 60s/repl: A_0123 time-limit status1 incumbent14 dual bound19
  gap.3571; B_1112 time-limit incumbent15 dual bound19 gap.2667; both supports
  verified independent. C,D,E not completed; F not run. No optimal-status
  α certificate; no independent set ≥16 found.
- Inertia/Cvetković bounds far above: 53–129 vs θ17; Hoffman 53.19–75.69; not
  useful. Clique number/chromatic number/independence of complement not
  computed exactly; fractional clique cover `343/α∈[343/17=20.18, 343/L]`
  (e.g. L14→≤24.5, L15→≤22.87); χ≥21. Exact open.
- Structure: all six are normal Cayley on F7^4/H≅F7^3, vertex-transitive,
  343 vertices, full rank (n0=0), 32–50 distinct eigenvalues; degrees/edges
  as table. No two reps isomorphic. m=3 comparison: H=span(1,2,3), 49
  vertices, degree26 (π injective), θ=θ^3/7=5.21675475274, α=4; m=4 loses
  injectivity/product formula and has 343 vertices.

## 5. α(Q_H²) / theta-tightness status (w4)

- `θ(Q_H²)=θ(Q_H)²=299.548039152089`, so `α(Q_H²)≤299`; memo's `≥300` would
  contradict θ (serious signal only if θ wrong). Product baseline from α
  lower bounds: `14²=196` (or `15²=225`); no new Q_H² construction beyond
  products; no independent set in Q_H² computed (117649 vertices).
- Thresholds: `α(Q_H²)≥260` would beat the certified C7 lower bound via the
  quotient (`(B^4/7)²≈259.603`); `≥290` gives sqrt≥17.0294, close to
  θ(Q_H)=17.307456; `≥300` impossible if θ correct. No obstruction to
  theta-tightness found; `Θ(Q_H)=θ(Q_H)` remains OPEN for all six. No
  finite-only Θ(C7) claim.

## 6. Verdict and open problems

- **VERIFIED:** 400 lines/360 admissible/8 orbits; correct degrees,
  edges, spectra/inertia, nonisomorphism; **SIX θ-tight** (θ^4/7) and FIVE
  θ′-tight reps; non-tight values; equality implication via coset lift even
  without injectivity; α lower bounds 14/15 and upper17; explicit independent
  witnesses; α(Q²)≤299; m=3 comparison.
- **Corrections:** memo "five theta-tight" = θ′ count; actual θ-tight SIX
  (0112 additionally tight for θ, θ′=17.180196128); lead initial theta LP
  values wrong due theta/theta′ mix and asymmetric LP missing sin constraints;
  earlier degree80 assumption wrong (π not injective).
- **OPEN:** exact α(Q_H) (in [14,17]/[15,17]); α(Q_H²) lower bounds;
  Θ(Q_H)=θ(Q_H) theta-tightness for any of six (would imply Θ(C7)=θ);
  clique/chromatic/association rank; exact algebraic θ certificate. Corridor
  unchanged; no finite-only C7 claim.

## 7. Files

`PHASE12_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (line orbits, initial LP output
flagged superseded), `w1_lines_graphs/`, `w2_theta_quotients/`,
`w3_alpha_quotients/`, `w4_tightness/`, `w5_phase12_audit/`. Each worker dir:
README, submission, scripts, outputs.
