# c7-pod-v — Phase 58 lead submission

**Answer: NO new lower Rφ value, NO interior dip below n9 C1 vertex `.429682791149131`, NO Rφ≤0, NO new negative R2, NO Θ(C₇) proof or counterexample; corridor unchanged `3.2588407547461085≤Θ(C₇)≤ϑ(C₇)=3.3176672073940954`.**

## Negative curvature is real but boundary-nonanalytic — not a finite Hessian

At q=δ0 exact baseline **Rφ `.429682791149131`**, R2 `.26145148765148174`, RJ `.20262957313767194`, Rfull `−.047144442520557606`, Ea `2.901287858253707`, target `1.708459928276`, D41. All342 pure coset rays `q(t)=(1−t)δ0+t e_g` have **positive first slope** and **negative raw symmetric D2** at every tested h. Own PodV w1 one-sided FD h `.01,.001,.0001,1e−5`: D1 ranges `[4.6665,6.2970]→[5.9941,8.7305]→[7.4835,11.0400]→[8.9645,13.3188]` (positive all342/growing); D2 ranges `[−157.42,−53.29]→[−1461.64,−911.74]→[−13939.59,−89133.73]→[−138710.78,−89133.73]` (negative all342/doubling ~1/h); R(h)>R0 all342 every h (min `.4763479`→`.4297724364`). PodE w2 g7 ladder D2 `−13900.197(h1e−4)→−2860.910(5e−4)→−1462.172(1e−3)→−749.778(2e−3)→−384.259(4e−3)`; hD2 `−1.39..−1.54` nonconvergent. PodE w4 g7 `−679.33(h2e−3),−1459.14(h1e−3),−2846.96(h5e−4)`.

Mechanism: deterministic leakage gives C_i=1−a t and `φ(1−δ)=.5δ ln(2e/δ)(1+O(1/ln))`, `φ'→−∞`, so `R(t)=R0+A t+C_log t log(1/t)+.5B t²`. PodS w1 fits all342 at t∈[1e−7,3e−4]: **C_log `.642822048188–1.000026313605` all positive, A `.596769106296–2.648237285708`, slope residual≤`.0006045717`**; slopes t1e−7 `11.924919–17.733634`, t3e−4 `6.774781–9.715937`. Thus slope→+∞ and second derivative `~−C_log/t→−∞`. **No finite classical C² Hessian/second derivative at the vertex; standard second-order KKT inapplicable.** Negative raw D2 is boundary log-cusp singular curvature, not a finite negative Hessian eigenvalue/local-max/descent witness. δ0 is a strict first-order boundary local minimum along all rays (positive diverging slope dominates). Finite fitted “curvatures” are effective secants, method/step/range dependent, not converged Hessian eigenvalues: PodS w2 `−351.396..−137.825`; PodS w4 rays `−103.757..−55.474`; PodS w3 quartic `−597.55..−719.99` on only 10 sampled rays; PodV w4 150 sparse tangents `vHv−316.101..−240.298`. Only negative signs robust; do not quote a single curvature as exact.

## No lower value/interior dip

- PodE w1 profiles t∈(0,1) all342 above baseline: min `.476347903519` at g182,t=.01 margin `.04666511237`; g1 at t.5 `1.374201`,t.6 `1.396795`. Some rays rise ~1.35–1.48 then return.
- **w1 t=1 endpoint anomaly:** values g1 `.8685375843`,g2 `.8242933780` etc are NOT baseline though q(1)=δ_g must equal vertex; PodS w2 and PodE w5 correctly return baseline. This is an upward evaluator error, not lower; correct statement t∈(0,1) above baseline, t=1 baseline. Root wording “every .01..1 > baseline” should be corrected.
- PodS w2 SLSQP+random 2401 evals/11 supports best remains vertex q={0:1} `.42968279113892316`, delta0; min ray seen `.440754565318>vertex`.
- PodS w4 150/150 random sparse tangent directions negative vHv (`−316.101..−240.298`) but line searches all above vertex, best `.438469007856`; best overall vertex, `below_base False`, `Rphi_le0 False`.
- PodE w2 best_dip identity `.4296827911491468`, below_vertex False. No ray/interior dip below baseline; no lower Rφ/no Rφ≤0.

## Interior negative curvature genuine but high-state humps/no descent

PodV w1 centered FD h1e−4: D2<0 for338/342 rays at t=.01,330/342 at.05,342/342 at.1,340/342 at.25,320/342 at.5; t=.1 range−172.35..−10.67; t.25 min−328.51; t.5 min−90.05; positive spikes near φ kinks. PodE w2 32/64 interior directions negative, min−258.557 at rand5_3 base Rφ1.806811; two_g1_t.25 base1.064884 D2−8.57065,t.5 base1.233801−.40706,t.75 base1.064884−1.40848; max+4.53e6 tiny-h artifact. PodE w4 random directions at bases .93–1.29 negative D2 −47..−511 but line moves reduce only .001–.012 remain .84–1.68 above vertex; random6-coset best `.840141>vertex`. PodE w5 100 random sum-zero dirs per support all negative at high bases1.37–3.10 (uniform5 base2.404 min−31.38; uniform10 base3.102 min−76.31). These confirm nonconvexity but produce local humps, not values below vertex.

## Theory/status

Row law linear in q; Ea/target quadratic; prefix/conditional laws rational; Rφ nonconvex/nonanalytic at boundary and C=1/k kinks; smooth inside away kinks. Boundary KKT: g_c>0 all342 ⇒ g·v>0 every nonzero feasible direction ⇒ strict first-order local min independent of Hessian; second-order necessary condition at vertex vacuous (only feasible v≥0 with g·v=0 is v=0). Interior critical point with negative curvature on critical cone would refute local minimum; negative curvature along nonzero gradient is compatible. No convexity/global no-dip proof; multiple local minima possible.

PodE w5 PTC PASS4/4 report exists (baseline,rays.all342,hessian.interior_directions,inventory) and flags w1 endpoint; member docs pending at final honest gap. PodS w5 final pass true flags log-singularity/w1 endpoint. RootS final accurate main; rootE accurate main/grid/D2 artifact/no lower, fix only w1 t1 strict> wording. PodV w2 snapshot says PodE w5 docs pending correct member gap not negative evidence.

Ledger **33 entries, 0 solution claims** = 5 lead-curated + w2 10 + w3 6 + w4 5 + w5 7 (w1 final audits in P58-W1-REPRO); classes VALID_FRAGMENT=20,OPEN=3,PROVED_FRAGMENT=2,CONDITIONAL=3,PRIOR_ART=2,OTHER=1,REFUTED=1,OVERCLAIM=1. w1 final222 files manifest `177ca801926895c22024b29408ecf8c897bbbf86908501f91f83e245bb9248f9` (217 hashed files); all five docs present. Pods E/S/V only,no A/L/T; no Pod V pycache; no npy from us.

**NO new lower Rφ/interior dip/no Rφ≤0/no new negative R2/no counterexample/no proof/no Θ.** Rφ actual positive all tested, sole live positive relaxation unproved uniformly; R2 positivity dead finite n12/n15; H−L positive; corridor unchanged; **NO complete proof.** Carried: Phase54 scalar bounds below Rφ and finite only, earlier inflated bounds retracted; Phases55/56 entropy-budget/SDPI fail; Phase53 n21 new absolute best `.998936099358` positive above n18 `.859365582298`/n9, full117649 n21 shear scan not completed; Phase52 full n18 shear scan negative; α(C₇⁴)=108 never upper authority108–112 Lean114.

