# Pod S — PHASE 13 RESULTS (task-110, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase13/pod_s_spectral/`. **Status:** Phase-13 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..12 inputs and `WILDCARD_IDEAS_2026-12-21.md` read-only.

**Task:** screen higher θ-tight quotient families: m=5 independent-line
quotients `Q_H=C7^{⊠5}/H` (2401 vertices) and perhaps 2D quotients; verify lift
equality implication; identify candidates where α/θ close to1; compute
certified α bounds where feasible.

**Verdict:** **12 of 14 m=5 line orbits are θ-tight** with
θ(Q_H)=θ(C7)^5/7=57.42037978586719; two are non-tight: (0,0,0,1,2)
θ=36.517283269=θ(C7)³ and (0,0,1,1,3) θ=54.996518237. Explicit independent
sets give α≥28–38 (upper floor θ: 36/54/57); α/θ certified lower ratios only
.627–.767 (best R00 .7668), far from1; exact α open. 2D structured m=6
quotient H3⊕H3 alone hits θ target 27.214530150, with α=21 exact, ratio .7716;
a close-ratio structured quotient K49⊠C7² (α/θ=.9085) has θ=11.0069 far below
the required target27.2145, so not promising. Lift equality implication proved
general dim d: α^H(C7^{mn})=|H|^n α(Q_H^n), Θ(C7)^m≥|H|Θ(Q_H); if
θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ(Q_H) then Θ(C7)=θ. **No theta-tightness proof,
no candidate with certified α/θ close to1; screening negative.**

---

## 1. m=5 independent-line quotients

`D5={0,±1}^5`, |D5|=243. F7^5 projective lines: 2801; **2680 admissible**
`H∩D5={0}`; under signed coordinate permutations (order2^5·5!=3840) exactly
**14 orbits**. `Q_H=Cay(F7^5/H,S)` with `S=π(D5\{0})` distinct cosets (simple,
loopless; π not injective generally), **2401 vertices**, degrees 188–242.
Representatives and data (θ from w2 LP; α lower from w3 ILS witnesses,
verified; upper=floorθ):

| idx | rep H | orbit | deg | edges | inertia (n+,n−,n0) | distinct eigs | θ | θ-tight | α lower | α upper | α/θ lower |
|---|---:|---:|---:|---:|---|---:|---:|---|---:|---:|---:|
| R00 | (0,0,0,1,2) | 40 | 188 | 225694 | (185,2216,0) | 21 | **36.517283269** | no | **28** | 36 | **.7668** |
| R01 | (0,0,1,2,3) | 80 | 242 | 290521 | (819,1582,0) | 56 | 57.420379786 | yes | 37 | 57 | .6444 |
| R02 | (1,1,1,1,2) | 80 | 226 | 271313 | (787,1614,0) | 86 | 57.420379786 | yes | 37 | 57 | .6444 |
| R03 | (1,1,1,1,3) | 80 | 240 | 288120 | (845,1556,0) | 86 | 57.420379786 | yes | 36 | 57 | .6269 |
| R04 | (0,0,1,1,2) | 120 | 206 | 247303 | (827,1574,0) | 107 | 57.420379786 | yes | **38** | 57 | .6618 |
| R05 | (0,0,1,1,3) | 120 | 224 | 268912 | (833,1472,96) | 108 | **54.996518237** | no | 36 | 54 | .6546 |
| R06 | (0,1,1,1,2) | 160 | 218 | 261709 | (925,1476,0) | 118 | 57.420379786 | yes | 37 | 57 | .6444 |
| R07 | (0,1,1,1,3) | 160 | 236 | 283318 | (867,1534,0) | 133 | 57.420379786 | yes | 36 | 57 | .6269 |
| R08 | (1,1,1,2,2) | 160 | 234 | 280917 | (899,1502,0) | 116 | 57.420379786 | yes | **38** | 57 | .6618 |
| R09 | (1,1,1,3,3) | 160 | 238 | 285719 | (865,1392,144) | 114 | 57.420379786 | yes | 36 | 57 | .6269 |
| R10 | (0,1,1,2,2) | 240 | 230 | 276115 | (803,1598,0) | 174 | 57.420379786 | yes | 36 | 57 | .6269 |
| R11 | (1,1,1,2,3) | 320 | 242 | 290521 | (831,1570,0) | 53 | 57.420379786 | yes | 37 | 57 | .6444 |
| R12 | (0,1,1,2,3) | 480 | 242 | 290521 | (827,1574,0) | 56 | 57.420379786 | yes | 37 | 57 | .6444 |
| R13 | (1,1,2,2,3) | 480 | 242 | 290521 | (837,1564,0) | 53 | 57.420379786 | yes | 37 | 57 | .6444 |

- Target `θ(C7)^5/7 = 57.42037978586719` (θ^5=401.94265850107035).
  **12 θ-tight reps:** all except R00 and R05. Non-tight R00=36.517283269
  (=θ³ numerically), R05=54.996518237. Delsarte/Lovász theta LP via 1201
  variables (y0+1200 character pairs) and edge cosine constraints; HiGHS
  optimal all14, primal/dual gaps ≤7.92e-10 (~1e-12 typical); calibration
  matched m=3/m=4. **Numerical only**, not exact algebraic; tight rep deviation
  up to1.5e-9 classified tight at tolerance1e-8.
- θ′ (Schrijver) values for m=5 **not obtained** (dense/cut LP too heavy at
  wrap); θ′ tight count OPEN (Phase12 showed θ′ can be strictly below θ even
  for θ-tight reps).
- Spectrum via characters k∈H^⊥: λ_k=Σ_{s∈S}ω^{k·s} matching adjacency; all
  simple/symmetric/connected; R05 has n0=96, R09 n0=144 (not full rank);
  others full rank. Inertia signatures distinct across reps? R01/R12 both
  (819? vs827,1574) distinct; degrees/spectra differentiate, likely no two
  isomorphic among14 (w1 intended; inertia list alone distinct except?).
- θ(Q_H²)=θ(Q_H)² by vertex-transitive theta multiplicativity; no Q² LP
  attempted. No exact α/MILP; lower witnesses implicit verified independent
  (sizes list R00..R13 =28,37,37,36,38,36,37,36,38,36,36,37,37,37).

## 2. Lift equality implication (general; w4 + w1/w2/w5)

For any `H≤F7^m` dim d, |H|=7^d, with H∩D_m={0}, `Q_H=Cay(F7^m/H,S)` where
S is the set of distinct nonzero D_m cosets:
- adjacent quotient cosets have representatives differing in D_m; preimage of
  an independent set in `Q_H^n` is independent in `C7^{mn}`;
- an `H^n`-invariant independent set descends (adjacent cosets have reps
  differing in `D_m^n`; translating by `H^n` gives an edge between selected
  reps).
Hence **`α^H(C7^{mn})=|H|^n α(Q_H^n)`**, **`Θ(C7)^m ≥ |H| Θ(Q_H)`**, without
injectivity of π. If `θ(Q_H)=θ(C7)^m/|H|` and `Θ(Q_H)=θ(Q_H)`, then
`θ^m = |H|θ(Q_H) = |H|Θ(Q_H) ≤ Θ(C7)^m ≤ θ^m`, so **`Θ(C7)=θ(C7)`**.
Contrapositive: `Θ(C7)<θ` ⇒ every such target quotient has
`Θ(Q_H)<θ(Q_H)`. **Necessary target condition** `θ(Q_H)=θ^m/|H|`: a quotient
with smaller theta cannot trigger equality even if tight for its own theta.
For m=5,d=1 target θ^5/7; for m=6,d=2 target θ^6/49=27.21453015024091
(=θ(Q3)², sqrt=5.21675475274).

## 3. 2D structured quotients (w4)

- **H3⊕H3** in F7^6, basis (1,2,3,0,0,0),(0,0,0,1,2,3): H∩D6={0}, 2401
  vertices, |S|=729, degree728=(26+1)²−1; **Q_H=Q3⊠Q3**, θ=27.214530150=target.
  Known exact α(Q3²)=21 (verified 21-set, Phase12 synthesis exact) ⇒
  **α(Q_H)=21**, α/θ=.7716 (22 would give .8084). Only found structured 2D
  family with correct theta target; gap remains large; theta-tightness open.
- **H2⊕H4**: H2=<1,2> gives Q2=K7 (degree6, θ=α=1); H4=<0,1,2,3> θ=17.30745617
  α≥14; H∩D6=0, 2401v, |S|=567, degree566; Q=K7⊠Q4; θ=17.307<target27.2145,
  α≥14; not target-tight.
- **H4dim2⊕0²** with H4dim2 basis (1,0,0,2),(1,1,2,0): H∩D4=0, quotient F7⁴
  on49v, |S|=49, degree48 ⇒ K49 (θ=α=1). Embedded F7^6: H∩D6=0, 2401v,
  |S|=441, degree440; Q=K49⊠C7²; θ=θ(C7²)=11.0069<target, α=α(C7²)=10,
  **α/θ=.9085 close to1, but theta far below required target** ⇒ not promising
  for equality consequence.
- m=4 dim2 example: basis (1,0,0,2),(1,1,2,0), 49v, |S|=49, degree48 ⇒ K49
  (θ=α=1); m=2 line K7.
- **Assessment:** only H3⊕H3 hits theta target but α/θ .77–.81; the closest
  ratio K49⊠C7² fails theta target; no promising 2D quotient.
- m5 sample line H=(1,0,0,0,2) avoids D5; quotient2401v, |S|=189, degree188
  (non-tight R00 type); no α/θ computed beyond.

## 4. Candidate quality / screening conclusion

- m=5: **no rep has certified α/θ close to1**: lower ratios .627–.767 (best
  R00 non-tight θ36.5, α≥28 ratio.7668; next R04/R08 .6618; tight reps
  .627–.662). Upper floor ratios are trivially .982–.993 (floor/θ), but no
  actual α near floor found; gaps to floor 8–21. Exact α open for all14.
- 2D structured: H3⊕H3 α/θ=.7716 (α=21 exact); H2⊕H4 not target; K49⊠C7²
  α/θ=.9085 near1 but theta11.0069 far below target27.2145. No target-tight
  quotient with high α/θ found.
- Theta-tightness Θ(Q_H)=θ(Q_H) remains OPEN for all 12 m=5 θ-tight quotients
  and H3⊕H3. α far below θ and no α(Q²) constructions; no finite-only Θ claim.

## 5. Verdict / open

- **VERIFIED:** 2801 lines/2680 admissible/14 orbits; 2401-vertex quotients,
  degrees188–242, edges/inertia/spectra; 12 θ-tight reps
  (θ=57.4203797859), non-tight R00=36.517283269, R05=54.996518237; α lower
  witnesses28–38, α upper floorθ36/54/57; α/θ lower≤.767; general lift
  equality; 2D H3⊕H3 θ target, α=21, .7716; K49⊠C7² α/θ=.9085 but theta not
  target.
- **OPEN:** exact α m=5; θ′ m=5; Θ(Q_H)=θ(Q_H) any; α(Q²) lower; stronger
  upper than floorθ (lift α(C7^5)/7 not applied—no authoritative bound used);
  non-structured 2D plane enumeration not done; exact algebraic θ; corridor
  unchanged, no finite-only C7 claim.

## 6. Files

`PHASE13_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (m5 line orbits), `w1_m5_graphs/`,
`w2_m5_theta/`, `w3_m5_alpha/`, `w4_lift_2d/`, `w5_phase13_audit/`.
