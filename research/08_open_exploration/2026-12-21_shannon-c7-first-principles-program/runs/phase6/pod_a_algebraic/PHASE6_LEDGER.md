# PHASE6_LEDGER.md — Pod A Round 6

## A. Top-k singular-product conjecture (w3 Phase 5)

| id | statement | status | evidence |
|---|---|---|---|
| P6-1 | `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for every C7 d-representation; implies `G_p(C7)≥7/2=H_f` for all p>0, `G_p>θ` all p, `lim G_p=7/2` | **open; no counterexample** | w3 README/phase6_topk_push; w1 01/03; w2 topk_general; w4 topk_product_search; lead topk_product_search_d2 |
| P6-2 | All numeric tests d=1,2,3,4 and structured families give top-k product ≥1; minimum 1.0 at identity (d=2 real/complex 50+ starts; d=3 252 params; families dense/sparse/unitary/tI/translation-invariant/N7-similarity) | **numerical evidence** | see P6-1 sources |
| P6-3 | d=1 minor test: max |4×4 minor| ≥1.00004/.1/1.24/7.81 over scales | **numerical support for minor form** | w3 phase6_topk_push |
| P6-4 | Product of ALL nonzero σ≥1 is FALSE (t=1.1 gadget product 0.0441; top7 product 4.41) | **refuted** | w4 topk_product_search; w3 |
| P6-5 | Weaker sufficient target: `∏ top k σ ≥ e^{−d}` ⇒ `G_p(C7)≥(7/2)e^{−2p/7} ≥θ` for p≤0.18725 ⇒ closes p<p* | **proved implication / open bound** | w3 message/README |
| P6-6 | Standard inequalities (rank/H_f, trace, Frobenius, Fan, block-identity, pinching) insufficient to imply top-k product; abstract profiles violate | **proved/obstruction** | w3; Phase-2 profiles |
| P6-7 | Minor/exterior route: `∏ top k σ=max_{k×k minors}|det|`; independent set gives only 3d identity minors; no fixed k-minor=1; Hadamard upper | **obstruction analysis** | w3/w4 |

## B. G_p small-p lower bounds and searches

| id | statement | status | evidence |
|---|---|---|---|
| P6-7b | **Partial proof:** d=2 rank-7 representations (N7-similar) have top-7 singular product ≥∏|eigenvalues|=2^7=128 by Weyl multiplicative majorization; sample min245.30; covers rank7 d=2 only | **proved (stratum)** | w4 topk_rank7_similarity.json |
| P6-7c | Single k-minor |det|≥1 is false in general (edge-block minor 1−ab can be <1); exterior-power route incomplete | **refuted/obstruction** | w4 |
| P6-8 | Proved window: `max(B(p),3.2588407547461085) ≤ G_p(C7) ≤ 3.5·2^p`; `B(p)=2^{p−1}(5+2^p)`, `G_p≥θ` for p≥p*=0.12381820485186351 (Phase 5) | **proved** | Phase-5 results; carried |
| P6-9 | No certified sub-θ d-representation found for p<p*; general complex d=2 multistart small-p global best=N7 exactly (w1 Phase 5; rechecked Phase 6) | **negative/numerical** | w1; w5 |
| P6-10 | `G_p≥H_f`; `liminf_{p→0}G_p≥7/2` | **open** | w3 Phase 5; carried |
| P6-11 | Rank≥8 d=2 lower bound `Σσ^p/2≥θ` or `≥(7/2)2^p` | **open** | w1 rank strata top7 products >1 and G_p>N7 numerically |
| P6-12 | `G_p(C7)≥θ` for 0<p<p* | **open** | — |

## C. Search details (Phase 6)

| id | result | evidence |
|---|---|---|
| P6-13 | Lead real d=2 (56 params) and complex d=2 (112 params) L-BFGS minimizing log top-7 product: min P=1.0 at identity (all σ=1); no P<1 | `outputs/topk_product_search_d2.json` |
| P6-14 | w1 d=2 112 params, d=3 252 params: best P=1 identity; no P<1; rank8 sample top7=71.59 (G_p .005..5 =4.011..5.281), rank10 top7=31.61 (G_p .02=5.03) | w1 01/03 outputs |
| P6-15 | w2 d=1,2,3 L-BFGS min product 1.0; w4 d=1,2,3 starts 71/41/14 best 1.0; one-edge t=1.1 top7=4.41 | w2/w4 outputs |
| P6-16 | w3 families d=2,3,4: dense min 1.0439/1.0958/1.1531; sparse≈1; unitary 15.45/73.66/303.30; tI₂ 1.21/1.331/1.4641; translation-invariant 368.17/609638/5.25e8; N7 similarity 127.99999999999997; d=4 N7⊗I2 16384 | w3 phase6_topk_push |
| P6-17 | No proof/counterexample of G_p(C7)≥θ for p<p*; no new non-partition inequality beyond Phase-5 pinching DP | w1..w5 |

## D. Conclusion

Top-k product conjecture remains the sharpest open route: it (or the weaker
`e^{−d}` product bound) would close the entire G_p(C7) question. No
counterexample found; no proof. G_p(C7)≥θ proved only for p≥p*.
No strict Θ(C7) bound; no finite-level Θ claim.
