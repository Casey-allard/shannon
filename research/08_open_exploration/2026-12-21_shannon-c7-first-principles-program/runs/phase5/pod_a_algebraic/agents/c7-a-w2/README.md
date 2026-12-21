# c7-a-w2 — Phase 5: pinching / partition lower-bound machinery for `G_p(C7)`

| Field | Value |
| :--- | :--- |
| Agent | `c7-a-w2` (Pod A, lead `c7-pod-a`), Phase 5 / task-75 |
| Timeline | tree `tree-6be26c8968d658d3` |
| Write dir | `runs/phase5/pod_a_algebraic/agents/c7-a-w2/` |
| Scope | `G_p(C7)` for `p < 0.6162986961` only (Q_H not revisited) |
| Status | pinching inequality proved/verified for arbitrary projections & unequal ranks; vertex-partition DP threshold independently reproduced as `p*=0.1238182049...`; proved no vertex-partition refinement / added exact path bases can move it; no sub-threshold extension found |

All computations deterministic; evidence in `outputs/`. Run with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

---

## 0. Verdict

- **Pinching/partition theorem (all orthogonal projections, any ranks):**
  for orthogonal projections `P_1,...,P_k` with `sum P_i=I` (ranks `r_i` arbitrary,
  including unequal), and `0<p<=1`, `E(M)=sum_i P_i M P_i` satisfies
  `||E(M)||_p^p <= k^{1-p} ||M||_p^p`. Applying it to a `d`-representation `M` of a graph `G`
  with a vertex partition `V_1,...,V_k` (`P_i=I_{V_i}\otimes I_d`) gives
  `G_p(G) >= k^{p-1} sum_i G_p(G[V_i])`. Constant is sharp (rank-one uniform example below).
- **Recursive DP** over all induced subgraphs of `C7` (all proper connected induced subgraphs are
  paths `P_s`; disconnected ones are disjoint unions, `G_p` additive on disjoint unions) was
  implemented from scratch. With bases `alpha=4`, block-identity `|S|^p`, exact `K2=2^p`, exact
  independent-set `G_p(E_m)=m`, and component additivity, the threshold is
  `p* = 0.1238182049...` (matches lead's `0.123818...`).
- **No vertex-partition refinement can move it.** At `p=p*` the active decomposition is exactly the
  two-part partition `{0,2,4,5} | {1,3,6}`:
  `G_p >= 2^{p-1}( G_p(2K1 + K2) + G_p(E_3) ) = 2^{p-1}( (1+1+2^p) + 3 ) = 2^{p-1}(5+2^p)`.
  Both parts are already counted exactly (two isolated vertices + edge `K2=2^p`; independent
  3-set `=3`), and the pinching constant `2^{1-p}` is sharp. Root of `2^{p-1}(5+2^p)=theta(C7)`
  is `0.12381820485...`, equal to the DP threshold. Therefore any alternative vertex-aligned
  pinching partition, any recursive refinement, and any added exact path bases `P3,P5` cannot
  improve the threshold.
- **Added base bounds for paths:** proved **exact** `G_p(P_{2m})=(m)2^p` (`k/2 * 2^p`) for even
  paths (bipartition pinching lower = edge-matching/padded clique partition upper). `P1=1`,
  `P2=2^p`, `P4=2*2^p`, `P6=3*2^p`; `P3` lower `max(2, part)=2`, upper `2^p+1` (clique partition),
  numerical d=1 matches upper; `P5` lower `3`, upper `2*2^p+1`; exact P3/P5 values remain open.
  `alpha(P_k^m)=ceil(k/2)^m` computed for `k=3..6`, `m<=3`, so `alpha` tensor powers give no
  improvement for paths.
- **Non-vertex-aligned / Fourier / mixed screens:** any pure pinching decomposition has the same
  sharp constant `k^{1-p}` independent of ranks; Fourier-shift pinching produces only a trivial
  constant (`G_p >= 7^{2p-1} d^{p-1}` from trace, weaker than `7^p`). No weighted/alternative
  decomposition pushed the threshold below `0.123818`.
- **Direct all-p proof:** NOT obtained. Remaining open range is `p < 0.1238182049`; rigorous
  lower bound there is `G_p(C7) >= Theta(C7) >= Theta_lo = 3.2588407547461085` and the DP bound
  (`~3.049..3.317` for p .02-.1238), with upper `(7/2)2^p`.

---

## 1. Pinching inequality (rigorous statement and proof ingredients)

**Theorem.** Let `P_1,...,P_k` be orthogonal projections on `C^N` with `sum_i P_i=I` and arbitrary
ranks `r_i>=0` (unequal allowed). For any `M in M_N(C)` and `0<p<=1`, with
`E(M)=sum_i P_i M P_i` and `||A||_p^p=sum_j sigma_j(A)^p`:

`||E(M)||_p^p <= k^{1-p} ||M||_p^p.`

**Proof.** Let `omega=e^{2pi i/k}`, `Z=sum_i omega^i P_i` (unitary since `P_i` orthogonal
summing to `I`). Then
`(1/k) sum_{r=0}^{k-1} Z^r M Z^{-r} = sum_{i,j} ((1/k)sum_r omega^{r(i-j)}) P_i M P_j = sum_i P_i M P_i = E(M)`.
Each `Z^r M Z^{-r}` is unitarily similar to `M`, so `||Z^r M Z^{-r}||_p^p=||M||_p^p`.
Use Rotfel'd–Thompson subadditivity of `A -> ||A||_p^p` for `0<p<=1`
(`||sum_r A_r||_p^p <= sum_r ||A_r||_p^p`; Rotfel'd 1969, Thompson 1976). Then
`||E(M)||_p^p = k^{-p} ||sum_r Z^r M Z^{-r}||_p^p <= k^{-p} * k * ||M||_p^p = k^{1-p}||M||_p^p`.
∎ (rank-independent).

**Sharpness for unequal ranks.** Take rank-one `M=u u^*` with `||P_i u||^2 = 1/k` for every i
(possible for any nonzero ranks: choose `u` with equal-norm components in each `P_i` subspace).
Then `E(M)=sum_i (P_i u)(P_i u)^*` has `k` singular values `1/k`, so
`||E(M)||_p^p = k^{1-p}`; `||M||_p^p=1`. Ratio `=k^{1-p}`. Verified numerically:
`p=.5`: `k=2,ranks[1,3]` ratio `1.4142135624=k^.5`; `k=3,[1,2,3]` ratio `1.7320508076`;
`k=4,[1,1,2,3]` ratio `2.0`. Random tests: 270 cases (k=2,3,4; unequal ranks; p in
{.01,.05,.123818,.3,.5,.9}), **0 violations**, max ratio seen `1.0817 <= k^{1-p}`
(`outputs/pinching_dp_verify.json`).

**Consequences for `G_p`.**
For a `d`-representation `M` of `G` and a vertex partition `V=disjoint union V_i`, put
`P_i=I_{V_i} otimes I_d`. Then `E(M)=diag(M[V_i,V_i])` (since nonedges between distinct parts
have zero blocks), each `M[V_i,V_i]` is a `d`-representation of `G[V_i]`, and
`||E(M)||_p^p=sum_i ||M[V_i]||_p^p >= d sum_i G_p(G[V_i])`, while `||M||_p^p >= d G_p(G)`.
Hence `G_p(G) >= k^{p-1} sum_i G_p(G[V_i])`. Also `G_p` is **exactly additive on disjoint
unions**: a d-representation of `G1 disjoint G2` is block diagonal (all cross blocks are
nonedge blocks forced to zero), so `G_p(G1 disjoint G2)=G_p(G1)+G_p(G2)`.

---

## 2. DP over induced subgraphs of C7 and threshold

`scripts/pinching_dp_verify.py` implements all set partitions recursively for all 127 nonempty
induced subgraphs of `C7`, with bases: independent-set exact `G_p(E_m)=m`; `K2` exact `2^p`;
`alpha(S)`; block-identity `|S|^p`; component additivity; all partition pinching inequalities.
Results (`outputs/pinching_dp_verify.json`):

- baseline threshold `p* = 0.12381820489559323`, bound at threshold `3.3176672075126525`;
- adding conjectured/exact-looking `P3=2^p+1` and `P5=2*2^p+1` bases changes **nothing**
  (`p*=0.12381820489559323`, same bound);
- active partition at threshold: `{0,2,4,5}` + `{1,3,6}`. Part `{1,3,6}` is independent of
  size 3 → `G_p=3`; part `{0,2,4,5}` is `2K1 + K2` → `G_p=1+1+2^p=2+2^p` (additivity + K2).
  Pinching with `k=2`: bound `2^{p-1}(5+2^p)`. Root of `2^{p-1}(5+2^p)=theta(C7)` is
  `0.12381820485186...`, matching the DP threshold.

**Optimality inside vertex-partition pinching.** Since the two parts of the active partition are
already evaluated exactly and `2^{1-p}` is the sharp pinching constant, no recursive refinement
inside them and no alternative vertex partition can yield a larger value at `p <= p*` using only
pinching inequalities of this form and exact bases. In particular the DP is not a limitation of
the search recursion: the threshold is a *structural ceiling of vertex-aligned pinching*.

---

## 3. Exact / improved path base bounds (task b)

Let `P_k` be the path on `k` vertices (`P_1=K_1`, `P_2=K_2`). All proper connected induced
subgraphs of `C7` are paths `P_k`, `k=1..6`.

| path | lower bound | upper bound | status |
|---|---|---|---|
| `P1` | 1 | 1 | exact |
| `P2=K2` | `2^p` (block-identity/rank1 J2) | `2^p` (J2) | **exact `2^p`** |
| `P4` | `2^{p-1}(2+2)=2*2^p` (partition into two independent 2-sets: `{1,3}`, `{2,4}`) | `2*2^p` (clique partition into two edges / padded) | **exact `2*2^p`** |
| `P6` | `2^{p-1}(3+3)=3*2^p` (bipartition into two independent 3-sets) | `3*2^p` (matching of 3 edges) | **exact `3*2^p`** |
| `P3` | 2 (`alpha`; also DP partitions <2) | `2^p+1` (edge+singleton clique partition; d=1 numeric matches) | exact open |
| `P5` | 3 (`alpha`; DP bipartition bound `5*2^{p-1}` <3 for p<.44) | `2*2^p+1` (2 edges + singleton; d=1 numeric matches) | exact open |

Even paths exact proof: `P_{2m}` bipartition into two independent sets of size m gives
`G_p >= 2^{p-1}(m+m)=m 2^p`; a perfect matching of m edges gives a `d=1` clique-partition
representation with `m` blocks `J_2` (singular values 2), so `G_p <= m 2^p`. ∎
For odd paths the upper is the obvious clique partition `m*2^p+1`; `alpha=m+1` is the strongest
DP base. Numerically, d=1 optimisation of `P3` returns exactly `2^p+1` at p=.02,.05,.1,.2,.5
(2.014..2.414), and d=2,3,4 random multistart did **not** find anything lower; `P5` d=1 numeric
matches `2*2^p+1` (3.07..4.07). No exact d>=2 certificate below the clique partition was found.
Also `alpha(P_k^m)=ceil(k/2)^m` for `k=3..6`, `m<=3` (MILP), so tensor-power `alpha` bounds give
no improvement over `alpha(P_k)` for paths. None of these bases changes the `C7` threshold (see §2).

---

## 4. Alternative / weighted / non-vertex-aligned decompositions (task c)

- **Unequal ranks / weighted projections:** pinching constant `k^{1-p}` is independent of ranks
  and sharp (rank-one equal-mass example). No partition weight choice can improve it.
- **Fourier / cycle-shift averaging:** averaging over the 7 cyclic shifts gives the block-circulant
  projection `E(M)` with `||E(M)||_p^p <= 7^{1-p}||M||_p^p`. `E(M)` is a block-circulant
  d-representation; lower-bounding its norm by the trace of its 7 Fourier-symbols
  (`sum_chi tr S_chi=7d`) gives only `||E(M)||_p^p >= (7d)^p`, hence
  `G_p(C7) >= 7^{p-1}(7d)^p/d = 7^{2p-1} d^{p-1}` (at d=1: `7^{2p-1}`, tiny: at p=.1238
  `0.23`). No useful bound; the Fourier pinching is far weaker than vertex-partition DP.
- **Mixed/overlapping partitions:** pinching is applied to a single orthogonal decomposition;
  applying it at a finer/coarser vertex-aligned partition is exactly what the DP already
  maximises. Non-vertex-aligned projections were not found to produce a computable closed
  lower bound for compressed blocks (the compressed blocks lose the `I_d` diagonal structure),
  so no improvement over §2 was obtained.
- **Threshold result:** best threshold remains `p* = 0.1238182049...`; the open range is
  `0 < p < p*`.

---

## 5. Direct all-p lower-bound attempt (task d)

Not proved. What is rigorously known for `0<p<1`:
- `G_p(C7) >= max(alpha=3? actually G_p>=alpha(C7)=3; Theta_lo=3.2588407547461085, DP(p), 7^p)`;
  `G_p(C7)=7` for `p>=1`; block-identity lemma gives `G_p(C7)>=7^p` (w4 Phase 4).
- Upper bound `G_p(C7) <= (7/2)2^p` (clique witness `N_7`, d=2; finite-level upper only).
- No proof of `G_p(C7) >= theta(C7)` for all p and no proof of `G_p(C7) >= (7/2)2^p`.
- **Exact remaining gap:** for `0<p<p*≈0.1238182049`, all vertex-partition pinching bounds are
  `< theta(C7)`. At `p=p*` the binding inequality is
  `G_p(C7) >= 2^{p-1}(5+2^p)` from the partition `{0,2,4,5}|{1,3,6}`; proving `G_p >= theta`
  for all smaller p requires a genuinely non-partition inequality (e.g. a direct
  trace/Fan/rank or representation-theoretic bound exploiting the cycle, or a fractional-Haemers
  quantitative bound), not a better DP.
- Note: `G_p(C7) -> H_f(C7)=3.5 > theta(C7)` as `p->0+` (prior; fractional Haemers exact), while
  all pinching bases used here degrade to partition/clique-cover-type limits `<3.5`; this is where
  the missing small-p strength lies.

---

## 6. Files / reproduce

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pinching_dp_verify.py
```

- `scripts/pinching_dp_verify.py` — pinching verification (random orthogonal projections,
  unequal ranks, sharpness), DP over all 127 induced subgraphs of C7, thresholds with/without
  path bases, active decomposition and formula root, path table.
- `outputs/pinching_dp_verify.json` (+ `.log`) — all captured evidence.
- `submission.json` — machine-readable ledger.

**Reproduction of numeric checks:** pinching random tests 270, violations 0; baseline threshold
0.12381820489559323; path-added threshold identical; formula root 0.12381820485186336.
