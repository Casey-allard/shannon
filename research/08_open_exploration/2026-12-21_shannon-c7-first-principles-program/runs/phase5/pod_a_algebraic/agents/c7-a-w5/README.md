# c7-a-w5 — Phase 5: pinching/DP verification, block-identity check, small-p search

**Worker:** c7-a-w5 (Pod A; lead c7-pod-a). **Timeline:** tree-6be26c8968d658d3; **Phase-5 task:** task-75.
**Write scope:** `runs/phase5/pod_a_algebraic/agents/c7-a-w5/` only. **Scope:** G_p(C7), p<0.6162986961.
**Status:** FINAL. No sub-theta G_p candidate found; DP/pinching and block-identity independently verified.

## 0. One-screen results

1. **Partition-pinching inequality verified (analytic proof + tests):** For orthogonal
   projections `P_1..P_k` with `sum P_i=I` (arbitrary/unequal ranks) and `0<p<=1`,
   `||E(M)||_p^p <= k^{1-p}||M||_p^p` where `E(M)=sum P_i M P_i`.
   Proof: `Z=sum omega^i P_i` unitary; average `Z^m M Z^{-m}` = E(M); Rotfel'd–Thompson
   subadditivity for concave `x^p` gives the bound. Consequently for any partition
   `V(G)=⊔V_i` of size k, `G_p(G) >= k^{p-1} sum_i G_p(G[V_i])`.
   Adversarial numerical tests (unequal projection ranks, 600 per p, p=.01..1,
   zero singular values thresholded at 1e-9 relative): **all valid**, max ratio ≤1
   (+~1e-15). **Important artifact note:** an initial unthresholded test reported
   false violations because `np.linalg.svd` returns ~1e-16 "zero" singular values and
   `(1e-16)^0.01≈0.70` each. After thresholding zeros (mathematically 0^p=0) all
   tests pass. Subadditivity tests 8,400 random/adversarial pairs: all valid.
2. **Recursive DP reproduced:** independent DP over all subsets of C7 with exact bases
   (independent set `G_p(E_m)=m`, α, block identity `|S|^p`, K2=`2^p`), exact component
   additivity (`G_p(G⊔H)=G_p(G)+G_p(H)`), and all set-partition pinching `k^{p-1}`.
   Matches lead `gp_pinching_dp2.json` to **0.0** at all p. Threshold:
   **p* = 0.12381820485186334** (60-iter bisection; lead's 10-iter 0.123818359375
   agrees within 1.5e-7). DP values equal closed form `B(p)=2^{p-1}(5+2^p)` from
   partition `{0,2,4,5}|{1,3,6}` (K2+2 isolated | independent3). Threshold solves
   `u^2+5u-2theta=0`, `u=2^p`; `p*=log2((-5+sqrt(25+8theta))/2)`.
   Lead's older dp1 differs only because it lacked component additivity; our
   no-component-additivity ablation reproduces dp1 values exactly.
3. **w4 block-identity proof statement/numerics checked (read-only):** proof chain
   Rotfel'd–Thompson subadditivity (cited Thompson 1976, not reproved here) +
   phase-averaging pinching is valid for all `0<p<=1`, complex matrices, arbitrary
   diagonal d-blocks I_d, giving `||M||_p^p >= d n^p`, `G_p(G)>=n^p`, C7 `>=7^p`,
   hence `G_p(C7)>=theta` for `p>=log_7 theta=0.6162986960946103` (≥1 excluded).
   Block-identity random/adversarial tests (n=2,3,4,7; d=1,2,3; p=.01..0.9) all ratios
   ≥1; equality case `M=J_n⊗I_d` gives ratio 1 and pinching ratio 1 (deviation2e-16).
   w4 `phase4_bounds.json` table verified: `lower_best=max(7^p,3.2588407547461085)`,
   `upper_clique=3.5·2^p`, p*=log_7 theta (diff 1.1e-16), zero mismatches. w4 saved
   subadditivity/pinching txt report 0 violations. Gaps noted: reliance on external
   Rotfel'd–Thompson; w4 subadditivity test does not threshold zero singular values
   (we do); w4 pinching test only equal-rank block projections (we test unequal ranks).
4. **Independent small-p search (p<0.1238): no sub-theta candidate.** Exact rank
   strata from clique/independent constructions all above theta; d=1 real fitting
   gradient best 4.106/4.215/4.260 at p=.05/.1/.12; d=2 0/1 greedy/local search best
   is N7 at every p (3.548858 at .02, 3.623427 at .05, 3.751207 at .1, 3.813604 at
   .1238); integer {-2..2} local search same N7; split-clique rank-8..14 strata values
   exceed theta; Phase-2 rank-7 classification proven and Phase-5 peer searches
   (w1 general complex d=2 best=N7, w3 no candidate) no sub-theta candidate.
5. **Peer recheck (read-only):** lead closed-form/DP consistent; w1 outputs consistent
   (no sub-theta; path DP gain0); w3 smallp/product outputs consistent (no candidate);
   w4 partition DP agrees with lead/our DP; w4 unequal-pinching txt: general inequality
   `viol_gen=False` all lines, while its separate candidate `sum m^p/N^p` has
   viol_cand=True (that candidate is refuted, not the pinching theorem). w2 had no
   Phase-5 outputs at close-out.

## 1. Proofs (concise, independent)

**Rotfel'd–Thompson** (cited): for `A,B∈M_m(C)`, concave `f>=0`, `f(0)=0`,
`Σ f(σ_i(A+B)) ≤ Σf(σ_i(A))+Σf(σ_i(B))`; `f(t)=t^p` gives `||A+B||_p^p≤||A||_p^p+||B||_p^p`
for `0<p≤1`.
**Pinching:** Let `P_i` be orthogonal projections summing I (ranks arbitrary,
`k` projections). `Z=Σ_{i=0}^{k-1}ω^iP_i` with `ω=e^{2πi/k}` is unitary. For
`X_m=Z^m M Z^{-m}`, block `(i,j)` is `ω^{m(i-j)}P_iMP_j`, so
`E(M)=Σ_iP_iMP_i=(1/k)Σ_{m=0}^{k-1}X_m`. Subadditivity + unitary invariance:
`||E(M)||_p^p = k^{-p}||Σ X_m||_p^p ≤ k^{-p}Σ||X_m||_p^p = k^{1-p}||M||_p^p`.
**Graph partition corollary:** For a d-representation M of G partitioned into k parts,
`E(M)=⊕_i M_i`; each M_i is a d-representation of G[V_i], so
`Σ_i ||M_i||_p^p ≥ dΣ_i G_p(G[V_i])`; combining and dividing by d:
`G_p(G) ≥ k^{p-1}Σ_i G_p(G[V_i])`.
**Bases:** `G_p(E_m)=m` (all off-diagonal blocks forced 0, M=I_{md}, norm^p=md, /d=m);
`G_p(K2)=2^p` (block identity ≥2^p; block matrix with all four dxd blocks I_d has
singular values 2 (d times), value 2^p); `G_p(G⊔H)=G_p(G)+G_p(H)` (block diagonal
lower bound; upper by tensoring representations to common d=lcm(d1,d2), norm scales
with multiplicity); `G_p(G)≥α(G)` (principal submatrix on independent set is I_{md},
singular-value interlacing gives `||M||_p^p≥md`).
**Closed form:** partition {0,2,4,5} = K2 + 2 isolated (`G_p=2+2^p`), {1,3,6} independent
(`G_p=3`); k=2 pinching gives `G_p(C7)≥2^{p-1}(2+2^p+3)=2^{p-1}(5+2^p)=B(p)`. Setting
`u=2^p`: `u(5+u)/2=theta ⇒ u=(-5+√(25+8theta))/2`, `p*=log2 u=0.1238182048518635...`.

## 2. Receipts / reproduction

Run from this dir with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py --out outputs/<name>.json`.
- `scripts/pinching_dp_verify.py` -> `outputs/pinching_dp_verify.json/.log`:
  thresholded subadditivity (8400 tests) + unequal-rank pinching (4200 tests) all valid;
  DP values / ablations / threshold / lead comparison. **Corrected artifact:**
  threshold s>1e-9*max(s) (or 1e-10 absolute); unthresholded run gave false violations
  due to ~1e-16 singular values raised to p<1.
- `scripts/verify_block_identity.py` -> `outputs/verify_block_identity.json/.log`:
  block-identity tests, equality cases, w4 table/saved tests checks, gaps notes.
- `scripts/search_smallp.py` -> `outputs/search_smallp.json/.log`: d=1 real fitting
  gradient, d=2 0/1 local search (N7 best), rank-8..14 split-clique strata profiles;
  min all tested 3.548858 at p=.02, any_below_theta=false.
- `scripts/recheck_phase5_peers.py` -> `outputs/recheck_phase5_peers.json/.log`:
  read-only lead/w1/w3/w4/w2 summary and consistency checks.
- `outputs/` also contains all JSON/log receipts.

## 3. Missing lemmas / blockers

- `G_p(C7)<theta` remains open only for `p<p*=0.1238182048519` (for
  `0.6162986961≤p≤1` closed by `7^p≥theta`; for `p*≤p<0.6163` closed by DP pinching).
  Need explicit rational/integer d-representation (d=2 rank≥8 or d≥3) with sharp
  interval certificate `Σσ_i^p/d<theta`, or a stronger lower-bound inequality.
- Rank-7 d=2 classification handles rank7 exactly (`G_p≥(7/2)2^p`); rank≥8 d=2 and
  all d≥3 remain open. Block-circulant/Fourier and 0/1/integer local searches find
  only N7.
- w4 block-identity proof relies on cited Rotfel'd–Thompson; no internal gap found.
