# PHASE6_RESULTS.md — Pod A Round 6: G_p for p<p* and top-k singular-product conjecture

**Pod:** `pod_a_algebraic` (`c7-pod-a`); same 6 roster.
**Timeline / task:** tree-6be26c8968d658d3 · shared `task-81` (`solve-p6-a`).
**Scope:** `G_p(C7)` for `0<p<p*=0.12381820485186351` OR the top-k
singular-product conjecture (and `G_p≥H_f`).
**Directories:** `runs/phase6/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/`.

## 0. Verdict

- **Top-k product conjecture survives all Phase-6 tests; still unproved, no
  counterexample.** Conjecture (w3 Phase 5): for every d-representation `M`
  of C7, `∏_{i=1}^{⌈7d/2⌉} σ_i(M) ≥ 1`. If proved, AM–GM gives
  `G_p(C7) ≥ ⌈7d/2⌉/d → 7/2 = H_f(C7)` for all p>0, so `G_p(C7)>θ(C7)`
  for every p, `G_p≥H_f`, `lim_{p→0}G_p=7/2` — closing the whole G_p lead.
- **Partial proof of the conjecture (w4):** on the d=2 rank-7 stratum every
  representation is block-diagonal similar to N7 (eigenvalues 2×7,0×7), so
  Weyl multiplicative majorization gives `∏_{i=1}^7σ_i(M) ≥ ∏|λ_i(M)| = 2^7 =
  128 ≥1` (top-7 product; random block-similarity sample min 245.30≥128).
  This covers rank-7 d=2 only, not rank≥8 or d≥3. Also single-minor
  `|det|≥1` is false in general (edge-block minor 1−ab can be <1).
- **No certified sub-θ block representation** was found for any
  `0<p<p*`; **no proof** of `G_p(C7)≥θ` for `p<p*` was obtained. The proved
  window remains `max(B(p),3.2588407547461085) ≤ G_p(C7) ≤ 3.5·2^p`
  (`B(p)=2^{p−1}(5+2^p)`, `p*=0.12381820485186351`).
- **New weaker sufficient target (w3):** if
  `∏_{i=1}^{⌈7d/2⌉} σ_i(M) ≥ e^{−d}` for every d-representation of C7, then
  by AM–GM `G_p(C7) ≥ (7/2)e^{−2p/7}` (since `⌈7d/2⌉/d≥7/2` and
  `d/⌈7d/2⌉≤2/7`), which is `≥θ(C7)` for all `p ≤ 0.18725`. This much weaker
  exponential product bound would close the ENTIRE remaining window
  `p<p*=0.1238182` (and beyond). Unproved; recorded as the sharpened
  missing lemma.
- `G_p≥H_f`, rank≥8 d=2 bounds, exact `G_p` small-p remain open. No strict
  Θ(C7) bound; no finite-level Θ claim.

## 1. Numerical evidence for the top-k product conjecture (all P≥1)

| source | domain | min product found |
|---|---|---|
| lead | general **real** d=2 (56 params), 50+ starts L-BFGS on log top-7 product | **1.0** at identity; no P<1 |
| lead | general **complex** d=2 (112 params), 50+ starts | **1.0** at identity; no P<1 |
| w1 | d=2 (112 real params, real+complex) | **1.0** at identity; no P<1 |
| w1 | d=3 (252 real params) | **1.0** at identity; next nonidentity 4.2196; tI 9.9966; no P<1 |
| w1 | d=4 (28×28, k=14) | **1.0** at identity; next random 51.95; tI_0.1 4.847; N7pad 16384; no P<1 |
| w1 | identity landscape (200 random complex perturbations/ε): min P_7 = 1.0000457 (ε=1e−5), 1.000456 (1e−4), 1.00444 (1e−3), 1.0441 (.01), 1.598 (.1), 4.164 (.3), 98.77 (1.0) — all >1; scalar tI family M(t)=I+tA(C7)⊗I_d t∈[−2,2] min P=1 at t=0 (d=2,3 grid) | identity is sharp local/empirical minimum |
| w2 | d=1,2,3 general L-BFGS | **1.0** each; no P<1 |
| w4 | d=1,2,3 (71/41/14 starts) | **1.0** each; no P<1 |
| w3 | d=2 (400/scale, dense complex scales .005–10), sparse, unitary, tI₂, translation-invariant, N7 similarities | dense min 1.0439; sparse→1.000000; unitary min 15.45; tI₂ min 1.21; translation-invariant 368.17; N7 similarity min 127.99999999999997; 5-start L-BFGS min log 4.65e−14 (P=1.00000000000005) |
| w3 | d=3 (dense min 1.0958; sparse 1.000000; unitary 73.66; tI min 1.331; translation-invariant 609638) | all ≥1 |
| w3 | d=4 (dense min 1.1531; sparse 1.0; unitary 303.30; tI min 1.4641; translation-invariant 5.25e8; N7⊗I₂ min 16384) | all ≥1 |
| w1 | rank strata d=2: rank8 sample P_top7=71.59 (σ=[2.0809,2.0453,2.0144,2.0052,2.0025,2.0005,1.0395,...]), G_p(.005..0.5)=4.011..5.281; rank10 sample P_top7=31.61, G_p(.02)=5.03; all >N7 | all ≥1 |
| w4 | one-edge t=1.1 gadget: top7 product **4.41** (σ=2.1,2.1,1×10,0.1,0.1) | ≥1; shows all-nonzero product 0.0441<1, so top cutoff essential |
| w3 | d=1 minor test: max |4×4 minor| over 1225 pairs ×15 samples: min 1.00004 (scale .01), 1.011 (.1), 1.240 (.5), 7.81 (1.0) | supports "some k-minor |det|≥1" |

All minimizations converge to the **identity** `M=I_{7d}` (all σ=1, P=1),
which is the conjectured global minimum; random dense matrices approach 1
from above as scale→0. Identity `P=1` is a local minimum of `log P_top-k`.

## 2. Weaker sufficient exponential-product bound (w3)

If `∏_{i=1}^{k} σ_i(M) ≥ e^{−d}` with `k=⌈7d/2⌉` for every d-representation,
then for every p>0:
```
Σ_{i=1}^k σ_i^p ≥ k (∏_{i=1}^k σ_i)^{p/k} ≥ k e^{−dp/k}
⇒ G_p(C7) ≥ (k/d) e^{−dp/k} ≥ (7/2) e^{−2p/7}
```
(using `k/d ≥7/2`, `d/k ≤ 2/7`). Since
`(7/2)e^{−2p/7} ≥ θ(C7)` for `p ≤ 0.18725…`, this would close all
`p<p*` and more. No proof/counterexample. (Even weaker than product≥1 but
still sufficient; a natural target for a quantitative H_f/rank argument.)

## 3. Proof attempts and obstructions (w3, w2, w4)

- Standard inequalities (rank/H_f `r≥3.5d` from subspace intersection,
  trace, Frobenius, Fan `σ_1..3d≥1`, block-identity, pinching) are all
  satisfied by Phase-2 abstract singular-value profiles with
  `(1/d)Σσ^p<3.5` at small p; none implies top-k product≥1.
- Subspace-intersection H_f proof gives dimensions only, not singular-value
  magnitudes; exterior-power/volume strengthening not completed.
- Minor/compound route: `∏_{i=1}^kσ_i(M)=max_{k×k minors}|det|` (Ky Fan);
  independent set size3 gives only `3d` identity minors (`M_SS=I_{3d}`);
  no fixed `k`-minor is identically1; Hadamard/Fischer bounds go the upper
  direction; no proof found.
- Product of all nonzero σ≥1 is **false** (t=1.1 example 0.0441), so any
  proof must use the top-k cutoff (exactly k=⌈7d/2⌉ singular values).
- No new non-partition lower bound for G_p below p* was found beyond the
  Phase-5 pinching DP; weighted/unequal-rank/Fourier/two-step screens gave
  no threshold improvement (Phase 5, carried).
- Small-p `G_p≥H_f` and `liminf_{p→0}G_p≥7/2` remain open; `limsup≤7/2`
  proved via N7; variational dual gives upper bounds only; no monotonicity.

## 4. Open / blockers

1. **Top-k singular-product conjecture** `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for all
   d-representations of C7 (or the weaker `≥e^{−d}` bound, sufficient for
   all `p<p*`). No proof; no counterexample.
2. **`G_p(C7)≥θ` for `0<p<p*=0.12381820485186351`** (equivalently close the
   upper/lower gap in `max(B(p),3.2588407547461085) ≤ G_p(C7) ≤ 3.5·2^p`).
3. **`G_p(G)≥H_f(G)`** all G,p (would give ≥7/2>θ).
4. **Rank≥8 d=2 lower bound** `Σσ_i^p/2≥θ` or `≥(7/2)2^p`.
5. **Explicit certified d-representation with `Σσ_i^p/d<θ`** for p<p* —
   none found; any would refute both the G_p lead and the product
   conjecture at small p.
6. Exact rational rank-7 (`minrank_R(Q_H)`) and Q_H sub-θ bounds (other pods;
   not Phase-6 scope).

## 5. Artifacts

Root: `PHASE6_RESULTS.md`, `PHASE6_BLOCKER.md`, `PHASE6_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`.
Lead: `scripts/topk_product_search_d2.py` → `outputs/topk_product_search_d2.json`.
Members: `agents/{c7-a-w1..w5}/` (README/submission/scripts/outputs).
