# PHASE5_LEDGER.md — Pod A Round 5

## A. New proved results

| id | statement | status | evidence |
|---|---|---|---|
| P5-1 | Rotfel'd–Thompson subadditivity `‖A+B‖_p^p≤‖A‖_p^p+‖B‖_p^p` (0<p≤1), re-verified | **prior/classical + verified** | Phase-4 w4; w4/w5 tests 0 violations |
| P5-2 | **Pinching for arbitrary orthogonal projections** `P_1..P_k` summing I (unequal ranks): `‖ΣP_iMP_i‖_p^p ≤ k^{1−p}‖M‖_p^p` | **proved** | w4 README proof; w5/w2 numeric (thresholded) 0 violations |
| P5-3 | Sharpness of `k^{1−p}` even for unequal ranks; rank-sharpened candidate `(Σm_i^p/N^p)` is FALSE (ranks[1,2],p=.5 ratio √2) | **proved/refuted** | w4 unequal_pinching_test; w2 pinching_dp_verify |
| P5-4 | Component additivity `G_p(G⊔H)=G_p(G)+G_p(H)`; `G_p(independent_m)=m`; `G_p(K2)=2^p`; block identity `G_p(H)≥|V|^p` | **proved** | w4; w1; w3 |
| P5-5 | Partition DP over all induced subgraphs of C7 gives `G_p(C7)≥B(p)=2^{p−1}(5+2^p)`; optimal partition `{0,2,4,5}|{1,3,6}`; both parts exact and 2^{1−p} sharp ⇒ no vertex-aligned refinement/alternative partition improves p* (w2) | **proved** (analytic closed form + 80-digit Decimal DP) | w4 partition_dp/threshold_formula; w2; lead gp_pinching_dp2/gp_partition_bound_closed |
| P5-6 | `B(p)=θ` threshold `p*=log₂((√(25+8θ)−5)/2)=0.12381820485186351…`; **`G_p(C7)≥θ` for all p≥p*** (supersedes p≥0.6162986961) | **proved** | lead/w4; bisection bracket (0.12381820485184107,0.12381820485188655) |
| P5-7 | For `0<p<p*`: `max(B(p),Θ_lo=3.2588407547461085) ≤ G_p(C7) ≤ 3.5·2^p`; no closure | **proved window / open** | lead; w1/w3 |
| P5-8 | `limsup_{p→0+}G_p(C7)≤7/2` (N7); fixed-M limit rank(M)/d≥7/2; uniformity in d open | **proved/partial** | w3 phase5_smallp |
| P5-9 | Concave-tangent variational formula yields upper bounds on Σσ^p for fixed tangents, no lower closure; monotonicity of G_p not proved; fixed-matrix nonmonotone t=1.1 example | **proved/observation** | w3 |
| P5-10 | Even paths exact: `G_p(P_{2m})=m·2^p` (bipartition pinching + matching clique partition); P3∈[2,2^p+1], P5∈[3,2·2^p+1]; `α(P_k^m)=ceil(k/2)^m` k=3..6,m≤3; adding path bases leaves DP threshold unchanged; numeric path values = clique-partition formula | **proved (even paths) / numerical (odd)** | w2 README; w1 02/04 |

## B. Open / conjectures

| id | statement | status | evidence |
|---|---|---|---|
| P5-11 | **Top-k product conjecture:** `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for every d-rep of C7; would imply `G_p(C7)≥7/2` all p>0 (`>θ`), `G_p≥H_f`, `lim=7/2` | **open, numerically supported** | w3 phase5_product_topk.json |
| P5-12 | `G_p(C7)≥θ` for `0<p<p*` | **open** | — |
| P5-13 | `G_p(G)≥H_f(G)` all G,p | **open** | — |
| P5-14 | Rank≥8 d=2 lower bound `Σσ_i^p/2≥θ` or `≥(7/2)2^p` | **open** | w1: no proof/counterexample |
| P5-15 | Explicit certified d-rep with `Σσ_i^p/d<θ(C7)`, p<p* | **not found** | w1 small-p complex d2 best=N7; w5 searches negative |
| P5-16 | Monotonicity/log-convex interpolation of G_p(C7) | **not proved** | w3 |

## C. Candidate / search evidence

| id | finding | status | evidence |
|---|---|---|---|
| P5-17 | w1 small-p general complex d=2 multistart (12 starts) global best = N7 exactly: p=.005 3.51215112, .05 3.62342723, .08 3.69956314, .12 3.80357202; medians ≈6.5 | **numerical** | w1 03_general_d2_smallp |
| P5-18 | Phase-2 rank8/10/12/14 d=2 values 4.01072/5.0074/6.0045/6.9877 all >N7; rank7 stratum N7-similar exact value (7/2)2^p | **numerical + proved prior** | w1; Phase 2 |
| P5-19 | No rational/integer sub-θ d=2/d=3 presentation at small p; d3 structured values 6.879/6.5185/6.0048 at p=.02/.1/.5 | **numerical** | w1 |
| P5-20 | w5 independent verification: DP reproduces lead threshold to 1e-5 (p*=0.12381820485186334 vs closed form0.12381820485186351); block-identity verified; pinching test corrected with zero-singular threshold (initial false violations from (6.6e−16)^p) | **verification PASS (corrected)** | w5 outputs |
| P5-21 | w2 pinching random tests 270 violations0; sharp examples ranks [1,3] p=.5 ratio√2=k^{1−p} | **verification PASS** | w2 pinching_dp_verify |
| P5-22 | w4 80-digit Decimal DP matches lead table; bisection bracket p*; no sharper bound from unequal-rank/weighted/two-step pinching | **verification PASS** | w4 partition_dp, threshold_formula |
| P5-23 | Numerical caution: zero singular values^p matter at small p; threshold s<1e−9 | **artifact note** | w5 correction |

## D. Conclusion

G_p(C7)≥θ proved for all p≥p*=0.12381820485186351. Only 0<p<p* remains
open; top-k singular-product conjecture is the sharpest route to close all p.
No certified sub-θ block representation found. No strict Θ(C7) bound.
