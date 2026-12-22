# c7-e-w1 — Phase 54: accurate φ/g margins, known-crystal Rphi vs G, LP αβ/richer bases

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 54 (`task-230`) |
| Target | High-accuracy φ(C) and g=α(−lnC)+β(1−C); dense-grid/breakpoint/endpoint margins for candidate α≈−.8025,β≈2.4934; check violations; evaluate known Rphi crystals Rphi,G,margins; optimize αβ and richer bases; report negative if no valid lower bound yields G>Rphi |
| Status | **Candidate g(α=−.8025,β=2.4934) numerically feasible on dense grid incl breakpoints and near endpoints: no negative margin; min margin0 at C=1 (inf approached as C→1⁺), max margin1.370303 at C=1/7. Evaluated 15 known crystals exactly: all G>0, G<Rphi; min G `.151265960332` at n3 line (Rphi `.152490662954`), min margin `.001224702622`; n9C1 G **`.409825940`** vs Rphi `.429682791` (margin `.019856851`), above R2 `.261451`. Lead correction verified: G is below Rphi, not above; lead's `.409867` differs due rounded αβ. Two-basis LP max-sumG α−.933705,β2.665418; max-minG numerical α−.961840,β2.701770,t `.152490725766` slightly above n3 Rphi by6e−8=grid artifact/violation; richer deg2 unbounded, deg3 coefficients [−.821512,2.582216,−.157452,.020939], t `.152490663104`≈n3 Rphi but worse G on other crystals. **No valid pointwise lower bound can give G>Rphi: G≤Rphi identically**; no richer basis can beat Rphi across known crystals without violating g≤φ. No unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase53.md](README_phase53.md), [README_phase52.md](README_phase52.md).
Natural logs; `Elog=ΣE[−lnC_i]=R2+target`; `G=α·Elog+β·(n−ΣEC)−target`;

---

## 0. φ(C), candidate g and dense margin check

`φ(C)=min Shannon entropy H(q)` over distributions with collision C on ≤7
symbols; implemented as two-level minimum over support m=1..7,
k=1..m−1, with `a=(1−kΔ)/m`, `b=a+Δ`,
`Δ=sqrt((mC−1)/(k(m−k)))`, `H=−k b ln b−(m−k)a ln a`; accurate double
evaluation, endpoints C=1→0, C=1/7→ln7, all (m,k) evaluated.

Candidate `g(C)=α(−lnC)+β(1−C)` with α=−.8025, β=2.4934.

- **Dense grid:** 300,029 points: uniform [1/7,1] plus log-spaced near
  both endpoints plus breakpoints1/m. **Min margin φ−g = 0.0 at C=1**;
  **no negative margins** (`<−1e−13`:0). Max margin **1.370303043672** at
  C=1/7. Infimum0 is approached as C→1⁺; near1 margins positive:
  `C=.9→.041851`, `.99→.014744`, `.999→.002612`, `.9999→.0003761`,
  `.99999→4.912e−5`, `.999999→6.063e−6`, `.9999999→7.215e−7`.
- **Breakpoints 1/m margins:** `1/2: .002697793`, `1/3: .317981984`,
  `1/4: .628745586`, `1/5: .906291837`, `1/6: 1.151813110`,
  `1/7: 1.370303044`, `1:0`.
- Endpoint values: g(1/7)=`.575607105` ≤ ln7 `1.945910149`; at C=1 both0.
- **Status:** high-confidence numerical feasibility/high-accuracy grid
  evidence; **not a fully rigorous interval/analytic proof**. No violation
  found; equality only at C=1. Near1 asymptotics: with ε=1−C,
  g≈(α+β)ε=1.6909ε while φ≈(ε/2)(1−ln(ε/2))>g for small ε, consistent
  with inf margin0 at1. Candidate is interior-feasible, not at the
  max-worst-margin boundary (which is δ=0 at endpoints; e.g. pure
  −lnC bound α=1,β=0 also has margin≥0).

---

## 1. Known crystal evaluations (exact trie EC arrays)

All EC arrays/targets recomputed by `trie21.trie_eval`; `G=αElog+β(n−ΣEC)−target`,
margin=Rphi−G. Candidate α−.8025,β2.4934.

| crystal | n | D | Rphi | Elog=R2+target | n−ΣEC | **G** | margin |
|---|---:|---:|---:|---:|---:|---:|---:|
| n3 line L123 | 3 | 3 | .152490663 | .531288258 | .412152817 | **.151265960** | .001224703 |
| n6 Rphi-min | 6 | 11 | .296847404 | 1.214472176 | .926652107 | .293383056 | .003464348 |
| n6 R2-min orbit | 6 | 11 | .327422050 | 1.064472818 | .876237422 | .288053567 | .039368484 |
| n6 K* | 6 | 11 | .328194578 | 1.073264494 | .876510883 | .281680095 | .046514484 |
| n6 lead K | 6 | 13 | .328820051 | 1.375214151 | 1.026178469 | .270103362 | .058716689 |
| **n9 C1 Rphi-min** | 9 | 41 | **.429682791** | **1.969911416** | **1.483572543** | **.409825940** | **.019856851** |
| n9 bestR2 | 9 | 39 | .516431575 | 1.655838574 | 1.364521558 | .423939782 | .092491793 |
| n9 local Rphi | 9 | 39 | .464076115 | 1.827078383 | 1.429982962 | .408972852 | .055103263 |
| n12 D141 record | 12 | 141 | .569253308 | 2.586499213 | 1.946185426 | .532043144 | .037210164 |
| n12 D171 R2neg | 12 | 171 | .631184167 | 2.339236166 | 1.910706059 | .456026973 | .175157194 |
| n12 D149 R2neg | 12 | 149 | .658238108 | 2.302808384 | 1.881585411 | .528418049 | .129820059 |
| n15 record D141⊕line | 15 | 423 | .721743971 | 3.117787471 | 2.358338243 | .683309104 | .038434867 |
| n18 record K9C1² | 18 | 1681 | .859365582 | 3.939822832 | 2.967145087 | .819651880 | .039713702 |
| **n21 new record D141×K9** | 21 | 5781 | **.998936099** | 4.556410629 | 3.429757969 | **.941869084** | .057067015 |
| n21 old record K9²⊕L | 21 | 5043 | 1.011856245 | 4.471111090 | 3.379297904 | .970917840 | .040938405 |

Key facts:
- **All G>0**; min G **`.151265960332`** (n3 line), max G `.970917840`.
- **G<Rphi for all15**, min margin `.001224703` (n3), max `.175157194`
  (D171). All margins positive; no violation of Rphi−G≥0 expected from
  pointwise candidate inequality.
- **n9C1:** G **`.409825940`** < Rphi **`.429682791`**, margin
  `.019856851`; G is **above R2 `.261451`** (still a positive lower bound
  but weaker than Rphi). Lead's G `.409867` was computed with rounded
  α≈−.803,β≈2.494; exact candidate α−.8025,β2.4934 gives `.40982594`.
  Direction of correction is confirmed: G **not above** Rphi.
- n21 new record G `.941869084` (Rphi `.998936099`); n18 G `.819651880`;
  n15 G `.683309104`; n12 G `.532043144`; n6Rphimin G `.293383056`;
  n3 G `.151265960`.

---

## 2. LP optimization of αβ and richer bases

LP constraints: g(C_j)≤φ(C_j) over grid (20,001 uniform + near endpoints +
breakpoints); variables free. Numerical LP on grid, not rigorous interval
certificate. `Elog_k`, `Ny_k=n−ΣEC_k`, `target_k` from table.

- **Two-basis max-sumG over known crystals:**
  α **−.933705029759**, β **2.665418150655**; sumG **7.513895875942**
  (candidate sumG lower; see JSON). Crystal Gs: n3 `.152456034`, n6Rphi
  `.293439180`, n9C1 `.406565059` (below candidate `.40982594`), n12
  `.527460655`, n15 `.679916689`, n18 `.813130119`, n21new `.934025715`,
  etc. No G≥Rphi (max G−Rphi negative; n3 margin `3.46e−5`).
- **Two-basis max-minG:** α **−.961840160394**, β **2.701770095038**,
  t=minG **`.152490725766`**; this numerically exceeds n3 Rphi
  `.152490662954` by **`6.28e−8`** — a grid-discretization artifact
  (feasibility not enforced at crystal EC states / between grid nodes);
  **not a valid pointwise bound**. Its n9C1 G `.405072091`; other Gs in
  JSON. Treat as numerical LP approximation only.
- **Richer features** `[−lnC, (1−C), (1−C)², (1−C)³]`:
  - degree2 LP (`−lnC, y, y²`) **unbounded** (degenerate due missing
    higher-order constraints/collinearity in grid; no valid optimum).
  - degree3 max-minG feasible: coefficients
    `[−.8215116521, 2.5822159011, −.1574517486, .0209386723]`;
    t=minG **`.152490663104`** ≈ n3 Rphi `.152490662954` (difference
    `1.5e−10`, again numerical grid residual). Its G on other crystals is
    worse: n6Rphi `.234055`, n9C1 `.225962`, n12 `.213700`, n15 `.232426`,
    n18 `.169054`, n21new `.152490663` — because optimizing minG focuses
    entirely on n3/1D line. It does not raise G above Rphi anywhere
    (within numerical tolerance); margins ≤0 relative to Rphi by
    construction.
- **No valid pointwise lower bound can yield G>Rphi across known
  crystals:** if g(C)≤φ(C) for all C, taking expectations gives
  G=ΣE[g(C_i)]−target ≤ ΣE[φ(C_i)]−target=Rphi for every crystal. Thus
  G>Rphi is impossible for a valid bound; numerical LP values exceeding
  Rphi by ~1e−10 are discretization errors. Richer bases can only aim to
  make G closer to Rphi (tighter), not exceed it. The two-basis candidate
  already gives positive G across all known crystals, but still strictly
  below Rphi (especially n3/n6/n9 margins small ~.001–.02).
- **No route to Rphi≤0 from this inequality**: G positive for candidate;
  G≤Rphi only gives lower bound on Rphi (G>0), not a counterexample.
  No unconditional Θ(C7) claim; corridor unchanged.

---

## 3. Artifacts / timing

- `scripts/phi_g_eval.py`: accurate φ, grid margins/breakpoints, crystal
  EC/trie evaluations, G/margins, two-basis and richer LP runs.
- `outputs/phi_g_eval.json`: candidate grid margins, breakpoint margins,
  all15 crystal records (EC,R2,Rphi,target,Elog,sumEC,G,margin), LP
  solutions and crystal G vectors.
- Uses copied `trie21.py`, `phi_collision.py`, `entropy_lib.py`.
  Script wall **4.11 s** (including n21 D5781 eval and LP).
  No pycache/network/installs/git; writes only this member directory.

**Limits:** dense-grid numerical evidence, not interval-certified proof of
g≤φ on all [1/7,1]; LP grid approximate; no richer basis achieves G>Rphi
(impossible pointwise); no claim Rphi≤0/proof; no unconditional Theta
claim; EOH out of scope.

---

## 4. Handoff to lead

- Candidate α−.8025,β2.4934: dense grid300029 points, margins **min0 at
  C=1, max1.370303**, no negatives; inf0 approached C→1; breakpoints and
  near-endpoint positive; high-confidence feasible but not interval proof.
- Exact crystal table: all G>0, G<Rphi as logically required. **n9C1
  G `.409825940` < Rphi `.429682791`** (margin.01985685), above R2
  `.261451`; lead correction confirmed (their `.409867` from rounded
  αβ). Min G `.151265960` n3; n21new G `.941869084`; n18 `.819651880`;
  n15 `.683309104`; n12 `.532043144`; n6Rphi `.293383056`; D171 G
  `.456026973`; D149 G `.528418049`.
- LP two basis: max-sumG α−.933705,β2.665418,sumG7.513896; max-minG
  α−.961840,β2.701770,t `.152490725766` (above n3 Rphi by grid artifact,
  invalid pointwise). Richer deg2 unbounded; deg3 coefficients
  [−.821512,2.582216,−.157452,.020939], t `.152490663104`; worsens G on
  most crystals. **No valid lower bound yields G>Rphi anywhere; G≤Rphi
  identically.** No proof; no unconditional Theta claim.
