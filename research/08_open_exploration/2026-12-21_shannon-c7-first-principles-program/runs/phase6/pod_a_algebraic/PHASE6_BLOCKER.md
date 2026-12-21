# PHASE6_BLOCKER.md — Pod A Round 6

## Single sharpest missing lemma: top-k singular-product bound

For every `d≥1` and every `d`-representation `M` of C7 (blocks `M_vv=I_d`,
`M_uv=0` on all 14 unordered non-edges), with `k=⌈7d/2⌉`:
```
∏_{i=1}^{k} σ_i(M) ≥ 1 .
```
Equivalently `‖∧^k M‖ ≥ 1`, or some `k×k` minor `|det|≥1` (Ky Fan:
product of top k singular values = max over k×k minors |det|).

**Consequences if proved:** AM–GM gives
`Σ_{i=1}^k σ_i(M)^p ≥ k` for all p>0, hence
`G_p(C7) ≥ k/d ≥ 7/2 = H_f(C7) > θ(C7)` for every `p∈(0,1]`, so
`G_p(C7)≥H_f`, `lim_{p→0}G_p=7/2`, and the whole `G_p(C7)` lower-bound
program closes (all p, no sub-θ representation possible since any such
representation would violate the lemma at small p).

**Weaker sufficient target (w3):** `∏_{i=1}^{k}σ_i(M) ≥ e^{−d}` for all
d-representations ⇒ `G_p(C7) ≥ (7/2)e^{−2p/7} ≥ θ(C7)` for all
`p ≤ 0.18725…` ⇒ closes the entire open window `p<p*=0.1238182` (and more).
Even a weaker quantitative H_f/volume bound of this shape suffices.

**Falsifier:** an explicit d-representation (d=2,3,4,...) with top-k product
`<1` (or `<e^{−d}` for the weaker). Numerically none found: d=1,2,3,4
optimizations/families all minimize at identity with product 1; rank strata
d=2 P≥31; one-edge t=1.1 top7=4.41; N7 similarity P=128. Note the product
of ALL nonzero singular values can be <1 (t=1.1 gadget: 0.0441), so a proof
must use the top-⌈7d/2⌉ cutoff.

**Where proof attempts stall (w3/w2/w4):**
- rank/H_f `r≥3.5d` (subspace intersection) gives count only, no magnitude;
- standard trace/Frobenius/Fan/block-identity/pinching inequalities are all
  satisfied by abstract profiles with small-p `G_p<3.5`;
- minor/exterior route: independent 3-set gives only `3d` identity minors;
  no fixed k-minor identically1; Hadamard/Fischer are upper bounds;
- product of all nonzero singular values ≥1 is false.

## Other open obligations (carried)

1. **`G_p(C7) ≥ θ(C7)` for `0<p<p* = 0.12381820485186351`.**
   Proved: `G_p(C7) ≥ B(p)=2^{p−1}(5+2^p)` and `G_p(C7)≥3.2588407547461085`.
   Upper: `3.5·2^p`. No certified sub-θ representation.
   The Phase-5 pinching DP saturates at p*; further improvement needs a
   genuinely non-partition inequality (e.g. top-k product or a quantitative
   rank/H_f volume bound).
2. **`G_p(G)≥H_f(G)` for all G,p∈(0,1).** Open; no proof/counterexample.
   `limsup_{p→0}G_p(C7)≤7/2` proved; `liminf≥7/2` ⇔ this.
3. **Rank≥8 d=2 lower bound** `Σσ_i^p/2≥θ` or `≥(7/2)2^p`. Open. Rank-7
   d=2 stratum classified N7-similar with value `(7/2)2^p`.
4. **Explicit certified d-representation with `Σσ_i^p/d<θ(C7)`** for p<p*.
   None found; small-p general complex d=2 multistart global best=N7.
5. Exact rational `minrank_R(Q_H)` certificate and Q_H sub-θ bounds are
   other-pod/Phase-4 items, not Phase-6 scope.

## Falsifiers / settled facts (do not retry)

- Top-k product conjecture no counterexample in d=1..4 and rank strata;
  identity is a local/global numeric minimizer P=1.
- Product of all nonzero σ ≥1 FALSE (tI gadget).
- `G_p(C7)` closed for p≥p*=0.12381820485186351 via `B(p)`; closed for
  p≥0.6162986961 via `7^p`; both superseded by `B(p)`.
- Pinching/argument: `‖ΣP_iMP_i‖_p^p≤k^{1−p}‖M‖_p^p`, constant sharp.
- Numerical zero-singular values raised to p can inflate sums; threshold.
