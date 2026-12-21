# lq-p3-w14 — Bohman–Holzman / Zhu good-box machinery for C̄7, and exact C7 kill record

## Status
**Killed for C7** (the transfer does not lift `Θ(C7)`); complement-side machinery validated.
Everything in this directory is a finite exact/computer-assisted result; no C7 lower-bound record above the baseline is claimed.

## 1. Source read (arXiv:2402.10025)
Fetched the public e-print to `/tmp` (`/tmp/zhu_src/shannoncoc.tex`; PDF `/tmp/zhu_2402.10025.pdf`). Paper: Daniel G. Zhu, *An improved lower bound on the Shannon capacities of complements of odd cycles*, arXiv:2402.10025.

Definitions (Section 2), reproduced verbatim in meaning:
- Box `B(n1,…,nk) = [2n1] × … × [2nk]`, where `[n]={1,…,n}`.
- Boundary `∂B`: points with `x_i ∈ {1, 2n_i}` for some `i`.
- Relation `x ~ y` iff `x=y` or `|x_i−y_i|=1` for some `i`.
- A box is **good** iff there is a **skeleton** `S ⊆ ∂B` of size `2^k` with `x~y` for all `x,y ∈ S`.
- An **`(a;b,c)`-expansion** is an injective `ψ: B(a)×[2] → B(b,c)` mapping `∂B(a)×[2]` into `∂B(b,c)` and satisfying `x~y ⇒ ψ(x,i)~ψ(y,j)` for all `i,j∈[2]`.
- Key graph fact: the construction is for **strong powers of the complement** `C̄_{2n+1}` (for `n=3`, `C̄_7`, **4-regular** on 7 vertices), **not** for the 2-regular cycle `C7`. With `n=3`, a good box `B(3^k)` gives the independent set `S∪{0}` of size `2^k+1` in `C̄_7^{⊠k}` (Zhu Prop. 2.3); it does not give an independent set in `C7^{⊠k}`.
- Zhu Prop. 2.6: `(n; n+1, 2n)`-expansion `ψ(x,1)=(x,2x)`, `ψ(x,2)=(x+2,2x−1)`; hence `(3;4,6)` for `n=3`.
- Zhu Remark 4.2 (Bohman–Holzman family): `(n; n+1, n+1)`-expansion; for `n=3` this is the requested **`(3;4,4)`-expansion**. A second BH path starts from `B(1)` and applies `(1;2,2)`, `(2;3,3)`, `(2;3,3)` to reach `B(3^4)` good.

## 2. Exact implementation and complement-side verification
Scripts use only integer arithmetic in `goodbox_lib.py`; SciPy/HiGHS is used for MILP tables in `run_c7_checks.py`.

Run (pinned environment):

```bash
cd runs/round1/pod3_blowup/agents/lq-p3-w14
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_complement_checks.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_c7_checks.py
```

Verified (`complement_check_log.json`, `complement_stdout.log`):
- `B(1)={1,2}` is good (skeleton `{1,2}`, size 2).
- All 8 formula checks pass exhaustively (BH `n=1..4`, Zhu `n=1..4`), including **`(3;4,4)` valid** and `(3;4,6)` valid. Exact counts: for each formula map every domain point is in the target box, images are injective, boundary maps to boundary, and all required relation pairs are checked (e.g. `(3;4,4)` checks all 6×6=36 domain relation pairs ×4 index pairs = 144 image relations; detailed per-n counts in the log).
- Full box table for `k≤3`, `n_i≤4`: 34 boxes, **21 good**, exactly matching Zhu's §3 listing restricted to `n≤4` (`B(1)`, `B(1,∞)`, `B(2,2)`, `B(2,3,4)` and downward boxes; `B(3,3,3)` has max skeleton 7<8).
- Built `B(3^4)` skeleton from Zhu expansions: `B(1) --(1;2,2)--> B(2,2) --(2;3,4)--> B(3,4,2) --(2;3,4)--> B(3,4,3,4) ≡ B(3,3,4,4)`, then Prop. 2.2 down-closure on both `4` coordinates to `B(3^4)`. Skeleton size 16, verified in `∂B(3^4)`, giving `I = S∪{0}` of size **17** in `C̄_7^{⊠4}`, verified by direct cyclic check and by big-integer closed-neighbourhood bitmask. Saved as `witness_cbar7_d4_M17.json` (`sha256 030894698519bd0564750246a675e4cb0176d27a4be6d316e1f7bbb5f272b88f`). It certifies only `Θ(C̄_7) ≥ 17^{1/4}`; it is **not** a C7 witness.
- Independent BH-only path also reaches `B(3^4)` good and `I` size 17; verified (`BH_only_path` in log).

## 3. C7 analogue: definitions and exhaustive kill
For C7 the genuine embedded boxes need `2n_i≤6`, i.e. `n_i∈{1,2,3}` (then `B(n_i)⊆[6]⊂Z_7`; `n_i=4` gives length 8>7 and is only a formal mod-7 degenerate check). The natural independent-set relation is: `x,y` are **non-confusable** in `C7^{⊠k}` iff `x=y` or some coordinate has cyclic distance `≥2`. A C7 boundary skeleton is a subset of `∂B` pairwise non-confusable. Let `r_max(ns)` be the largest such boundary subset; the paper's `2^k` threshold becomes `r_max(ns)≥2^k`. (The paper's local relation `x~y` is equal-or-adjacent in the cycle in some coordinate, which is non-adjacency in the complement; for C7 the lift relation is the complementary non-confusability relation.)

Exhaustive results (`box_results.json`, `c7_kill_record.json`):
- **All 34 boxes** `k≤3`, `n_i∈{1,2,3,4}` have `r_max < 3^k`. Genuine `n_i≤3` exact branch-and-bound: max values by `k` are **2, 8, 26** (against trivial product `3^k = 3,9,27`). `k=1`: only `r_max≤2`; `k=2`: max 8 at `B(3,3)`; `k=3`: max 26 at `B(3,3,3)`. All `n_i=4` formal MILP values are also `<3^k` (max 26). All 19 genuine MILP cross-checks agree exactly with the bitset branch-and-bound.
- **Seed failure at `B(1)`**: boundary `{1,2}`; cyclic distance `=1`, so `1` and `2` are **adjacent/confusable in C7**. Thus `r_max(B(1))=1<2`; the base box is not C7-good. This is the exact step that fails relative to the complement, where `1~2` is a non-edge of `C̄_7`.
- **Expansions (genuine `a,b,c∈{1,2,3}`, 18 cases)**: 10 positive, 8 negative, all MILP-decided and every positive map independently verified by exhaustive `verify_expansion_c7`. Positives include `(2;2,2)`, `(2;2,3)`, `(3;2,3)`, `(3;3,3)`; negatives include `(3;1,3)`, `(3;2,2)`, `(2;1,2)`, `(2;1,3)`. Exact criterion matching all 18 cases: expansion exists iff `r_max(b,c) ≥ 2·α(C7[B(a)])`, where local `α = 1,2,3` for `a=1,2,3`. For example `(3;1,3)` fails because target `B(1,3)` has `r_max=3<2·3=6`: the domain contains an independent triple `{1,3,5}`, so its two copies require a `K_6` of pairwise non-confusable target points, impossible in `B(1,3)`.
- **Materialized expansion lifts (valid exact C7 independent sets, but tiny)**:
  - From seed `B(2)` skeleton `{1,4}` (size 2), applying `(2;2,2)` gives 4 points in `C7^{⊠2}`: `witness_c7_d2_M4_expansion.json`, verified direct and bitmask (`d2 trivial product 9, seed α=10`).
  - One more `(2;2,2)` step gives 8 points in `C7^{⊠3}`: `witness_c7_d3_M8_expansion.json` (`trivial product 27, seed α=33`).
  - No expansion reaches trivial product or seed sizes.
- **Uniform asymptotic obstruction**: every `(a;b,c)`-expansion replaces one coordinate by two and doubles a skeleton `r → 2r`, `k → k+1`. If `r<3^k` then `2r<3^{k+1}`; since all small C7 boxes have `r<3^k`, any expansion chain stays below `3^D` for every reachable `D`, and any pure expansion chain from a fixed seed has rate `≤2` per dimension (`2^t r_0` in `k_0+t` dimensions `→2`), whereas `3≤Θ(C7)≤3.317667` and the d=5 improvement threshold is `M≥368>3^5=243`. Hence no C7 lift from this machinery can beat trivial product/seed sets or the certified baseline.
- Finite bounds: boxes `k≤3, n_i≤4` (34 boxes); genuine expansions `a,b,c≤3` (18 cases). Higher-k not enumerated; the doubling/less-than-`3^k` induction is uniform in k for any expansion chain from a seed below `3^k`.

## 4. Homomorphism transfer test
`Hom(C7,C7)=14` (dihedral automorphisms, exact enumeration); `Hom(C7,C̄7)` is nonempty: `i↦2i mod 7` is a **bijective homomorphism** `C7→C̄7` (edges of C7 map to difference ±2, edges of C̄7), with inverse `i↦4i`. `Hom(C̄7,C7)=∅` (exact check; also structural: `C̄7` contains a triangle `0,2,4` and has `χ≥4`, while `C7` is triangle-free with `χ=3`). The graphs are not isomorphic: degrees `2` vs `4`, `α(C7)=3` vs `α(C̄7)=2`, `ω(C7)=2` vs `ω(C̄7)=3`.
- Pulling back the validated `C̄7^4` good-box set `I` (size 17) along the bijective `C7→C̄7` homomorphism gives a **valid exact C7^4 independent set of size 17**: `witness_c7_d4_M17_hom_pullback.json` (`sha256 9da409007c93c20982c8ae400a0fe5ea379bcff93f29045405a47f483ae15846`), direct and bitmask verified. It is far below `d4` seed `108` and threshold `113`; it only certifies rate `17^{1/4}≈2.0305`, again `≤2`-type.
- Conversely there is no homomorphism `C̄7→C7`, so no transfer of C7 witnesses to the complement side; and C7 vs C̄7 goodness are different relations (above), so no homomorphic transfer lifts C7 above the baseline.

## 5. Files, hashes, commands
All paths relative to this directory. SHA-256:
- `box_results.json` `89abcc7ddf46d88e16ff27067b579ed59b261fcab99bd077801f988a9e856465`
- `c7_kill_record.json` `39a0e676b1dbac8308a017611c8dccc28dfa7223db40bc3337f1633e4d90678f`
- `complement_check_log.json` `357f3817603803f36637c9df100e0d11fbbc7798f6cb1e208d6ca74d1438de56`
- `witness_c7_d2_M4_expansion.json` `13a80911944282acea8a3911dc9d9d636579d050475295fcc300bc4be146908f`
- `witness_c7_d3_M8_expansion.json` `f0aa2d0f97b98bd5cc9e0d6a4cf243ec2b565e388c12cd4d2aef109edd12571a`
- `witness_c7_d4_M17_hom_pullback.json` `9da409007c93c20982c8ae400a0fe5ea379bcff93f29045405a47f483ae15846`
- `witness_cbar7_d4_M17.json` `030894698519bd0564750246a675e4cb0176d27a4be6d316e1f7bbb5f272b88f`
- `goodbox_lib.py` `8cb2cdf128a46977ff847a2fca0b4809e2f521fecf6fea64292d9ea720163fbc`
- `run_c7_checks.py` `f79b67688edd274e6267e7a3e23e526fed15818e5bb977d4e3d0fb0a5df167cf`
- `run_complement_checks.py` `be8a191c4ff05b56b5b3b60db82c2f93bfc8b6df589bc4b78d603a7edfc3a5d3`

Captured logs: `complement_stdout.log`, `complement_stderr.log` (empty), `c7_stdout.log`, `c7_stderr.log` (empty).

## 6. Limitations / verdict
- This is a precise **kill** of the good-box/skeleton/expansion transfer to C7, not a new C7 lower bound. No C7 witness above the baseline is claimed.
- `n_i=4` boxes for C7 are degenerate mod-7 objects (length 8 wraps around 7 vertices and identifies 1 and 8); they are labeled as such in `box_results.json` and never used for a record claim.
- The complement-side `C̄7^4 M=17` set is valid but only a validation of the machinery; it does not move the C7 corridor.
