# BLOCKER (Phase 37) — convex mixtures of n9 crystals: partial search only; 2/66 pair scans interiors above endpoints, no drop/≤0; full simplex/SLSQP not completed

**Task:** `task-179` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. What was completed — no drop/≤0 in limited data

- **w2:** assembled **12 n9 crystals**; scanned only **2 of 66 pairs** on dense
  t-grid (0→1 step.1) with exact mixture row law:
  - **n9best–n9Rphi-min:** interiors strongly above endpoints. Best R2 at
    t=0 n9best `.006290758767`; best Rphi at t=1 n9Rphi-min
    `.429682791149`. Sample R2/Rphi: t=.1 `.304424/.774439`; t=.2
    `.549099/.960169`; t=.5 `.939978/1.256520`; t=.9 `.577470/.793072`;
    t=0 `.006291/.516432`; t=1 `.261451/.429683`.
  - **n9best–n9scan_greedy_1 (R2 .424640/Rphi .680415):** interiors above;
    best R2 and Rphi both at t=0 n9best. Sample t=.1 `.303102/.776831`;
    t=.5 `.988372/1.299495`; t=.9 `.688088/1.002556`; t=1 `.424640/.680415`.
  - `any_pair_R2_le_0=False`, `any_pair_Rphi_le_0=False`,
    `any_below_n9_R2=False`, `any_below_n9_Rphi=False`.
- **w4 partial endpoints only (4 crystals):** n9best `.006290758767/.516431574789`;
  n9 Rphi-min `.261451487651/.429682791149`; Phase35 local Rphi `.444148282`
  (R2 `.266929029979`); Phase35 R2-improved `.118952243392`/Rphi
  `.529604242087`). Exact mixture evaluator/search not completed in w4; no
  mixture minima claims.
- **w1 now complete docs present:** exact 2-crystal mixture evaluator via combined-syndrome classes (3 crystals: n9best,n9Rphimin,n9localRphi; all pairs rank5,mult2401,97 support classes,Z0=2.415977352616); pair grids21/11/11 points all minima at endpoints, interiors higher, no pair below global minima/negative; primary n9best↔n9Rphimin R2 range `.006290759–.954053671`, Rphi `.429682791–1.256931243`, mid `.939978/1.256520`; M≥3 not in w1. w2 README/submission present; w5 PTC **PASS 2/2** docs present: independent coset-reduced evaluator audited K1/K2 rank5/intersection dim4 size2401/union97 cosets/cweight1/49/Z0=2.415977352616; grid t.25 R2 .650018827861/Rphi1.035452667144,t.5 .939978155608/1.256519525908,t.75 .850674145693/1.107898941649 far above endpoints; audited w2/w3/w4; no drop/≤0.

## 2. Theory (w3) — no general monotonicity

Convex p=Σλ_j p_j of uniform H_j=K_j⊥ stays in P9; all face points satisfy
Wp=θ^-9 1 ⇒ m=θ^-9 constant, p_i^TWp_j=θ^-9 all pairs, Z0=Nθ^-9=
2.415977352616. Exact row law: μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0 is a probability
on box offsets for every x; mixture row K_x(x+d)=Σ_kλ_kμ_{k,x}(d),
p_x=Σ_kλ_k1_{x∈H_k}/N. H−L entropy concavity ≥`.882103906111` (equality only
same H/coset). K1(n9best) and K2(n9Rphi-min) share line row: rank(K1+K2)=5,
intersection dim4 size2401. **No general convexity/concavity theorem** for
R2/Rphi along distinct-crystal mixtures; C_i nonlinear collision of convex-
combined rows, φ concave but C nonlinear, target rational; R_J
Jensen-before-log and R_full can be negative at endpoints; mixing could in
principle reduce Jensen gaps or shift target; no monotonicity proof either
way. Phase31 same-H coset mixtures had interiors above vertices; not proof
for distinct H_j. Theory does not rule out a mixture drop.

## 3. Missing / audit

**Missing the requested weight optimization:** w1 additionally scanned all3 pairs among3 crystals (rank5/mult2401) with grids21/11/11; w2 scanned2/66 among12;  other
10 crystals incl local Rphi improvements not pair-scanned; no multi-weight
simplex/SLSQP/projected optimization; w1 complete for2-crystal/3 crystals but M≥3 not done; w2 docs/w5 audit present; no proof mixtures cannot beat vertices; no all-n proof; no R2/Rphi
counterexample. Results are partial and not negative evidence. No invalid
support-E L; R_J/R_full already refuted; H−L positive; no H−L/TRMI
refutation. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒
TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification unchanged:
K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.
