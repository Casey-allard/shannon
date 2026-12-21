# c7-a-w5 — Phase 6: top-k singular-product conjecture and small-p G_p search

**Worker:** c7-a-w5 (Pod A; lead c7-pod-a). **Timeline:** tree-6be26c8968d658d3; **Phase-6 task:** task-81.
**Write scope:** `runs/phase6/pod_a_algebraic/agents/c7-a-w5/` only.
**Scope:** G_p(C7) for 0<p<p*=0.1238182048518635 and w3 top-k singular-product conjecture.
**Status:** FINAL. No top-k product<1 counterexample and no certified sub-theta G_p candidate found.

## 0. One-screen results

- **Conjecture (w3 Phase-5):** for every d-representation M of C7,
  `P_k(M)=prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1`. Verified on all tested
  structured/extreme/random cases; **no violation found**.
  By AM-GM, if true it implies `G_p(C7)>=H_f(C7)=7/2` for all p>0 (for even d,
  `k/d=7/2`), hence `G_p(C7)>=theta` everywhere. Proof remains open.
- **Exact rational/Sturm certifier built for top-k product**
  (`scripts/topk_certifier.py`, using exact rank factorization, charpoly,
  squarefree/Sturm singular-value intervals, Fraction arithmetic):
  * identity `M=I_{7d}` d=1,2,3: singular values all 1, top-k product exactly
    1; interval contains1 (endpoints [0.99999999999994,1.00000000000005] at
    bits30-45; equality handled by exact observation).
  * N7 d=2: rank7, singular values 2(x7),0(x7), top7 product **128**
    (certified ≥1 interval [127.9999998,128.0000002]).
  * split-clique rank strata d=2 k=0..7: singular values `2^(7-k),1^(2k),0^(...)`,
    exact top7 products `2^(7-k)` = 128,64,32,16,8,4,2,1; all certified ≥1 for
    k<7 and exact1 for k=7 (identity). These are rank-deficient valid d-reps.
  * tI edge family `M=I+t A(C7)⊗I_d`: exact rational samples t=±1/5,1/10,1/2,2
    for d=1..3 all certified ≥1; real-t grid (-3,3) d=1..5 min product =1 at t=0.
  * rational similarity `D N7 D^{-1}` (unimodular integer blocks, rank7 d=2):
    top7 products ~1704 and ~19035, certified ≥1 (consistent ≥2^7).
  * random d=2 0/1 reps 3000: min product **1.0** (identity), 0 below1;
    random small-integer/scaled 3000: min 1.298, 0 below1.
- **Independent optimization of top-k product** (`scripts/search_topk_and_gp.py`):
  real L-BFGS (`sum log top-k sigma`, analytic SVD gradient, starts identity,
  tI, random scales) for d=1,2,3 and complex L-BFGS for d=1,2. Global minimum
  found at identity `x=0`, `log P=0` (`P=1.0`) in every dimension; no negative
  log product / no `P<1`; second-best starts gave P>2.5.
- **Independent small-p G_p search**: d=2 0/1 greedy local search from N7 at
  p=.02,.05,.1,.1238 always returns N7 (14 ones), values **3.548858, 3.623427,
  3.751207, 3.813604** all > theta; no `G_p<theta`. Phase-5 d=1 real fitting
  best 4.106-4.269, rank-8..14 split strata, and general multistart d=2 searches
  (w1/lead) also no sub-theta candidate. G_p(C7)<theta remains open only for
  p<0.1238182048519.
- **Read-only peer recheck** (`scripts/recheck_phase6_peers.py`):
  w1 d2/d3/d4 product searches no below1 (identity landscape, rank strata);
  w2 general d1/d2/d3 min product1 violates False, blockcirculant d2..6 product1
  violates False; w3 phase6_topk_push families no counterexample; w4
  `topk_product_search` best_product1 for d1/d2/d3 and all `below_one=false`;
  lead real/complex d2 minP_top7=1.0 below1=false. All consistent; no known
  matrix violates the conjecture.

## 1. Exact certifier

`scripts/topk_certifier.py`: for rational M, verifies `M_vv=I_d`, non-edge blocks
zero; computes exact rational rank factorization; exact charpoly/Sturm
singular-value intervals; `k=ceil(7d/2)`; lower product = product of k largest
lower endpoints (0 if rank<k), upper product = product of k largest upper
endpoints; certifies `P_k>=1` (lower≥1) or `<1` (upper<1), reports interval
containing1 (equality cases identity and split k=7).
`outputs/search_topk_and_gp.json` structured_topk_certificates; `outputs/verify_conjecture_edges.json`.
Note: for strict products >1 the intervals certify ≥1; for exact1 cases
(identity-like) the interval contains1 and the exact singular values are 1 by
inspection (all off-diagonal blocks zero, diagonal I_d).

## 2. Search families and negatives

- Top-k objective `f=Σ_{i<=k} log σ_i`; analytic gradient
  `U diag(1/σ_i for i<=k, else 0) V^H`; real parameters: 14*d^2; complex:
  28*d^2.
- Real d=1,2,3 and complex d=1,2 multistart L-BFGS: min f=0 at identity,
  `P=1`; no `<1`.
- Edge/extreme cases: identity product exactly1; N7 product128; split-clique
  rank-deficient strata products 2^{7-k}; tI family min1 at t=0; rational
  similarity products ≥128; random 0/1 min1; random small-integer min1.298.
  No known matrix violates.
- G_p small p: d=2 0/1 local search best=N7 all above theta; d=1 fitting
  gradient from Phase 5 values 4.106-4.269; no certified rational/integer
  sub-theta candidate; rank7 classification exact `G_p>=3.5*2^p>theta`.

## 3. Missing lemmas / blockers

- Prove top-k product conjecture `P_k(M)>=1` for all d-representations of C7
  (then G_p>=H_f=3.5>theta all p>0), or exhibit explicit rational/integer
  counterexample with `P_k<1`.
- G_p(C7)<theta remains open only for p<0.1238182048519: explicit d=2 rank≥8
  or d≥3 rational representation with sharp interval certificate, or stronger
  lower-bound inequality.
- No Theta(C7) or finite-level bound is claimed from these results.

## 4. Artifacts / reproduction

From this directory:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py --out outputs/<name>.json`.
- `scripts/topk_certifier.py` — exact top-k product interval certifier (also run directly for identity/N7 checks).
- `scripts/search_topk_and_gp.py` -> `outputs/search_topk_and_gp.json/.log` — structured certs, real/complex top-k L-BFGS, d=2 0/1 small-p G_p local search.
- `scripts/verify_conjecture_edges.py` -> `outputs/verify_conjecture_edges.json/.log` — identity/rank-deficient/tI/similarity/random scans exact+numeric.
- `scripts/recheck_phase6_peers.py` -> `outputs/recheck_phase6_peers.json/.log` — read-only Phase-6 peer check.
