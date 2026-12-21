# c7-l-w5 — Gauge/quotient codes, circular-orbit rounding, and Delsarte/Fourier analysis

Worker `c7-l-w5` in Pod L of the first-principles Θ(C7) program. Everything here
lives under this member directory only; no git, no installs, no subagents.
Python used as `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` with
`CUDA_VISIBLE_DEVICES=""`.

## 0. Ground facts used (read-only)

- `Θ(C7) = sup_d α(C7^⊠d)^{1/d}`, codes `S ⊂ (Z/7Z)^d` avoiding differences in
  `B = {−1,0,1}^d \ {0}` (strong product = Cayley graph on `Z7^d` with connection `B`).
- Certified corridor: `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7) = 3.3176672073940954`.
- Retained small exact/record values (pod brief): `α(C7)=3, α(C7²)=10,
  α(C7³)=33, α(C7⁴)=108, α(C7⁵) ≥ 367` (367 is a record witness, not an exact value).
- C5 calibration: `Θ(C5)=√5=θ(C5)=2.2360679775`, `α(C5)=2`, `α(C5²)=5`.

## 1. Homomorphism transfer — correction and valid replacement laws

**The brief's monotonicity "G→H ⇒ Θ(G)≤Θ(H)" is FALSE** (lead correction).
Examples: `C5→C3` (proper 3-colouring) with `Θ(C5)=√5>1=Θ(C3)`; `K2→C5` with
`Θ(K2)=1<√5=Θ(C5)`; `θ` is not homomorphism-monotone either. There is no
order-monotonicity under arbitrary (non-surjective) homomorphisms.

Valid transfer laws used instead:

1. **Subgraph (not necessarily induced):** `H ⊆ G ⇒ H^⊠m ⊆ G^⊠m` for all `m`, so
   `α(H^⊠m) ≤ α(G^⊠m)` and `Θ(H) ≤ Θ(G)`.
2. **Surjective homomorphism / quotient:** if `φ:G ↠ H` is a surjective graph
   homomorphism, then for every independent set `I ⊆ H^⊠m`, `(φ^⊠m)^{-1}(I)` is
   independent in `G^⊠m` of the same size; hence `Θ(H) ≤ Θ(G)`. (Surjectivity is
   essential: without it the preimage can miss most of `I`.)
3. **Strong product:** `α(G^⊠m ⊠ H^⊠m) ≥ α(G^⊠m)α(H^⊠m)`, so
   `Θ(G⊠H) ≥ Θ(G)Θ(H)`.
4. For a subgroup `H ≤ Z7^d` the coset projection `C7^d ↠ Q_H` onto the quotient
   Cayley graph is a surjective homomorphism (adjacency in `Q_H` is defined by
   existence of adjacent representatives), so `Θ(Q_H) ≤ Θ(C7)^d`, and codes in
   `Q_H` lift to `H`-invariant codes in `C7^d` of the same size. The same
   statement holds for any group of automorphisms of `C7^d`: the orbit quotient
   receives a surjective homomorphism and independent sets lift to invariant
   ones.

**Consequence (transfer no-go, proved).** A lower bound obtained from `H` via
subgraph or quotient transfer is *literally* the rate of a lifted code in
`C7^{dm}`; it can never exceed `Θ(C7)`. Conversely, an upper-bound transfer
needs a graph `H` with `H ↠ C7^d` or `C7^d ⊆ H` (so `Θ(C7)^d ≤ Θ(H)`), and for
any homomorphism-monotone multiplicative bound `F` one has
`F(H) ≥ F(C7^d) = F(C7)^d`, so such transfer cannot improve on evaluating `F`
directly at `C7`. There is no free asymptotic rate in the homomorphism
direction; the only possible content is structured finite codes
(quotients/subgraphs) or genuinely new non-monotone bounds.

### Linear symmetries of the connection set

`GL(d,7)` maps `B∪{0}=[−1,1]^d` to itself only by signed permutation matrices
(extreme points of the cube), so the linear symmetry group of `C7^d` is
`(C2)^d ⋊ S_d`; adding translations gives the full affine symmetry group of the
Cayley graph. The two exhaustive gauge families tested below are exactly the
translation-invariant codes (unions of cosets of `H ≤ Z7^d`) and the
signed-permutation-invariant ones.

## 2. Gauge / quotient codes (`scripts/quotient_codes.py`, `outputs/quotient_codes.json`)

### Translation quotients
A code that is a union of cosets of a subgroup `H ≤ Z7^d` exists only if
`H ∩ B = {0}` (H itself must be a code). Then independent sets of
`Q_H = Cay(Z7^d/H, B mod H)` lift; size `= |H| · α(Q_H)`.

| d | what was enumerated | result |
|---|---|---|
| 2 | all 8 lines in F7² | 4 independent lines; best coset-union size **7** (< α=10) |
| 3 | all 114 subspaces, dims 1–2 | 44 independent; best lift **28** (< α=33) |
| 4 | all 3651 subspaces, dims 1–3 | dim1: 360 independent, dim2: 1112, dim3: 0 |
| 4, dim2 | quotient on Z7² (49 vertices) | 448 of 1112 have a non-edge → α(Q)=2, lift **98** |
| 4, dim1 | quotient on Z7³ (343 vertices) | greedy found α(Q)=14 (lift 98) for several; exact MILP on `H=⟨(1,2,6,1)⟩` found an independent 15-set (verified), lift **105** |
| 5, dim3 | explicit `[5,3]` code kernel of `(1,0,1,1,3),(0,1,2,4,1)` | 343-word independent linear code verified; its quotient `Z7²` is complete (`|S_H|=48/48`), so α(Q)=1 and lift is exactly **343** |

**Verified witness:** `outputs/union_cosets_n4_105.json` contains a 105-word
union-of-cosets code in `C7^4`: `H = ⟨(1,2,6,1)⟩` plus an independent 15-set in
the 343-vertex quotient; both the quotient independence and the lifted
105-word code independence were checked pairwise exactly.
Since `7·α(Q) ≤ α(C7^4)=108` for dim1 and dim2 gives at most 98, this shows the
maximum translation-invariant code in `C7^4` is **105** (given α(C7^4)=108).
For `d=5` the best explicit coset-union found is the 343-word linear code;
300 random independent dim2 subgroups gave quotient greedy α≤6 (lift ≤294),
and 40 random dim1 subgroups gave greedy α≤38 (lift ≤266). These are heuristic
samples, not exhaustive (≈70k independent dim2 subspaces exist).

### Signed-permutation invariant codes
Orbits of `(C2)^d ⋊ S_d` are the count types `(n0,n1,n2,n3)`. Solving the
weighted independent-set problem on the orbit graph (MILP) and verifying the
union exactly gives for `d=2,3,4,5` the same optimum:
`|code| = 3^d`, realized by `{0,±2}^d` (chosen types `(n0,0,n2,0)` only,
`n0+n2=d`). Individually verified for all `d≤5`:
`9, 27, 81, 243`, rate exactly **3**.
Sign-flip-invariant codes (`C2^d` only) also have optimum `3^d` for `d=2,3,4`
(same `{0,±2}^d`; verified). Thus these gauge sectors are far below the
known lower bound `3.25884`.

## 3. Circular-orbit phase rounding (`scripts/circular_rounding.py`, `scripts/averaging_scan.py`)

### Appendix A reproduction
For `N=382, d=5, slopes (7,49,343,2401,16807)` and phases
`(0,14,83,220,379)`:
- the 382 labels have 382 distinct images;
- the conflict graph on the 382 images has **31 edges** (min/max degree `0/3`,
  mean `0.1623`) and is **not** circulant (carries depend on the label);
- the 20 listed deleted labels form a vertex cover; the remaining **362**
  words are pairwise independent (exact check, zero conflicts);
- exact MILP maximum independent set of the conflict graph = **362**
  (HiGHS optimal); so 362 is sharp for these phases.
The 362-word code is saved in `outputs/appendix_A_362_code.txt`.
Its rate is `362^{1/5} = 3.2489401724`, below both `367^{1/5}=3.2578659668`
and the certified lower bound `3.2588407547`. (The theorem that *every* choice
of phases at d=5 gives ≤362 is quoted from `scratch/rowdep.txt` Appendix A; we
did not re-run its all-`h` matching proof.)

### Phase-averaged rounding theorem (new, exact arithmetic)
Fix `d,N` and slopes `a_i = 7^{i+1}`; choose phases `h_i` uniformly in `Z_N`.
For a pair of labels differing by `t`, writing `a_i t = k_i N + s_i`, the
probability over `h_i` that coordinate `i` conflicts is
`p_i(t) = ((N−s_i)·1_{k_i mod 7∈{0,1,6}} + s_i·1_{(k_i+1) mod 7∈{0,1,6}})/N`.
Hence the expected number of conflicting unordered pairs among all `N` labels is
`E(d,N)=Σ_{t=1}^{N−1}(N−t)∏_i p_i(t)`.
By averaging there exist phases with at most `⌊E⌋` conflicts; deleting one
endpoint per conflict gives a code in the image of size at least `N−E`, hence a
rigorous lower bound `Θ(C7) ≥ (N−E)^{1/d}` (products of `k` independent
roundings give the same rate). Exact scan (`outputs/averaging_scan.json`):

| d | best N | E | N−E | rate lower bound |
|---:|---:|---:|---:|---:|
| 3 | 39 | 12.0480 | 26.9520 | 2.998221 |
| 4 | 73 | 1.4591 | 71.5409 | 2.908296 |
| 5 | 382 | 32.9400 | 349.0600 | **3.225373** |
| 6 | 905 | 111.0630 | 793.9370 | 3.042970 |
| 7 | 3154 | 1287.7180 | 1866.2820 | 2.932800 |
| 8 | 6337 | 1028.1264 | 5308.8736 | 2.921631 |

Max over the scanned `d≤8` is `3.225373 < 3.25884075`: this averaging scheme
does **not** approach θ or even the certified lower bound. (At `N=382,d=5`,
`N−E=349.06 < 362`, consistent with the explicit phases beating the average.)
A small simulated-annealing search over arbitrary slopes at `N=382,d=5` stayed
at the power-7 value `E=32.94`; at other `N` it did worse (e.g. `N=370` best
`E≈132`), so the power-7 alignment appears special. This is numerical evidence,
not an all-slopes theorem.

### Circular-graph / fractional-chromatic remark
`C7 = K_{7/3}` has fractional chromatic number `χ_f(C7)=7/3 = 2.3333 < θ(C7)`,
and circular chromatic number `7/3`; these "circular" colouring/LP quantities
give the standard `7/3` (and ratio bound `7/3` on α) but do not tend to θ.
The LP that *does* equal θ is the full Delsarte LP of §4.

**Rate obstruction (proved conditional statement).** Any product of rounding
images at dimensions `d_1,...,d_k` gives a code in `C7^{Σd_i}` whose rate is
the geometric mean of the single-image rates, and each single image is
contained in `C7^{d_i}`, so its rate is at most `α(C7^{d_i})^{1/d_i} ≤ θ`.
To reach θ by such products one would need single-level rounded images whose
rates approach θ; at `d=5` the best explicit rounded image is 362 (3.24894) and
the entire prescribed family is bounded by 362 per block (Appendix A). No
all-`d` phase-rounding rate theorem beyond this is proved here.

## 4. Fourier / Delsarte LP (`scripts/lp_delsarte.py`, `scripts/delsarte_analysis.py`)

### Eigenstructure
`C7^⊠d = Cay(Z7^d, B)` has adjacency eigenvalues
`λ_a = ∏_{i=1}^d (1+2cos(2πa_i/7)) − 1`, `a ∈ Z7^d`, degree `3^d−1`.
Single-coordinate multipliers are `3, 2.2469796, 0.5549581, −0.8019377` for
classes `0,±1,±2,±3`; hence
`λ_min = −0.8019377·3^{d−1} − 1`. At `d=1` the Hoffman ratio bound equals
`θ(C7)=7cos(π/7)/(1+cos(π/7))` exactly. (For d≥2 the ratio bound degrades.)

### Delsarte LP over the signed-permutation orbit scheme
For each count type `t=(n0,n1,n2,n3)` let `a_t` be the inner distribution
(avg. number of ordered pairs with difference of type `t`). For each dual type
`s`, `P_t(s) = avg_{z∈O_t} cos(2π ⟨a_s,z⟩/7)`. The LP:
`max 1+Σ_t a_t` subject to `a_t≥0`, `a_t=0` for types with `n2=n3=0,n1>0`
(the forbidden box `B`), and `1+Σ_t a_t P_t(s) ≥ 0` for all dual `s`.
This is the LP reduction of the Lovász theta SDP on the abelian Cayley graph
(after translation and signed-permutation averaging), so its optimum equals
`θ(C7^d)=θ(C7)^d` for every `d`.

Computed values (HiGHS LP, primal/dual agree to `<1e-12`):

| n | LP_n | LP_n^{1/n} | θ(C7)^n | recorded α(C7^n) |
|---:|---:|---:|---:|---:|
| 1 | 3.317667207394 | 3.317667207 | 3.317667207 | 3 |
| 2 | 11.006915699018 | 3.317667207 | 11.006915699 | 10 |
| 3 | 36.51728298 | 3.317667207 | 36.51728298 | 33 |
| 4 | 121.152193 | 3.317667207 | 121.152193 | 108 |
| 5 | 401.942659 | 3.317667207 | 401.942659 | ≥367 |

C5 calibration (same LP over signed-permutation orbits on Z5^n):
`LP_1=√5, LP_2=5, LP_3=5^{3/2}=11.18034, LP_4=25`, exactly `θ(C5)^n`.
For C5, `α(C5²)=5=θ(C5)²`: the LP bound is attained at a finite power.

**What fails for C7.** For every computed `n≥1`, `LP_n > α(C7^n)` strictly
(n=1: 3.3177 vs 3; n=2: 11.0069 vs 10; n=3: 36.517 vs 33; n=4: 121.152 vs
108; n=5: 401.943 vs ≥367), so no explicit design achieves the Delsarte/theta
bound. Complementary slackness at the LP optimum shows why a tight design
cannot exist from this scheme: at `n=1` the unique optimal primal support is
`a_{±2}=1.603875, a_{±3}=0.713792` with dual support on characters `±1,±2`
(`outputs/delsarte_support.txt`); at `n=2` the optimal inner distribution is a
strictly fractional combination on six orbit types
`(0,0,0,2),(0,0,1,1),(0,0,2,0),(0,1,1,0),(1,0,0,1),(1,0,1,0)` with positive dual
weight on five dual types. Any `{0,1}` independent set attaining the LP bound
would need all its pair differences confined to the tight orbit types and its
inner distribution equal to an optimal fractional solution; actual codes have
pair-difference support outside these types. The LP is tight to θ only by
using fractional mass over orbit types, not an integral design. In particular,
`Θ(C7)=θ` would require an asymptotic family of codes whose pair-difference
distributions converge to these fractional optima; Delsarte duality supplies
no such family and the finite-level gap is strict. (This is the C5-vs-C7
calibration: C5's LP optimum is integral on `C5²`; C7's is not at any tested
power.)

## 5. Claim status ledger

| # | Claim | Status |
|---|---|---|
| 1 | Homomorphism non-monotonicity counterexamples; valid laws (subgraph, surjective, strong product) and transfer no-go | proved (elementary) |
| 2 | C7^d eigenstructure and θ(C7)=ratio bound at d=1 | proved / computed exact |
| 3 | Delsarte LP over signed-permutation orbit scheme = θ(C7)^n (n≤5 computed; theta-SDP reduction argument for all n) | proved reduction + computer-checked values |
| 4 | Appendix A phases give 382 distinct images, 31 conflict edges, max code 362; 362-word code independent | computer-assisted exact (HiGHS + integer checks) |
| 5 | Phase-averaged rounding bound `(N−E)^{1/d}`; table max 3.22537 at d=5,N=382; below 3.25884 | theorem + exact computation (power-7 slopes) |
| 6 | Translation quotient exact results d=2..4; 105-word coset-union code in C7^4 | computer-assisted exact; upper for d=4 uses α(C7^4)=108 |
| 7 | Signed-permutation invariant max = 3^d = `{0,±2}^d` for d≤5; sign-flip invariant same for d≤4 | computer-assisted exact (MILP + verification) |
| 8 | C5 Delsarte LP = θ^n, attained at n=2; C7 strict gap at n≤5 | computed exact/float |

## 6. Blockers / next steps

- **Blocker:** every explored route is bounded by `θ(C7)`; none produces a
  multi-level rate above `3.2588407547`. The Delsarte dual is exactly θ (not
  stronger), circular rounding at d=5 is capped at 362 (3.24894), averaging
  gives ≤3.22537, gauge-invariant codes give 3, and quotient lifts in small d
  are ≤ finite α.
- **Blocker:** no proof yet that *all* slopes/phases/N in circular rounding
  fail to approach θ; only the power-7 family (d≤8) and heuristic slopes at
  d=5 were scanned. A full all-`N,d` obstruction would need a rate theorem for
  digitized cyclic orbits.
- **Blocker:** n=5 quotient search (r=1,2) is sampled, not exhaustive; the
  ~70k independent dim2 subspaces were not all classified.
- **Next steps:** (i) classify quotient graphs `Q_H` under GL(d,7) and compute
  exact α via symmetry-reduced MILP; (ii) test whether the Delsarte LP's tight
  orbit support can be turned into an integrality obstruction lemma at n=2;
  (iii) prove an upper bound for arbitrary-slope phase roundings, or find a
  non-power-7 slope family with smaller `E`.

## 7. Files / reproduce

- `scripts/lp_delsarte.py`, `scripts/delsarte_analysis.py` → `outputs/lp_delsarte.json`, `outputs/delsarte_support.{json,txt}`
- `scripts/quotient_codes.py` → `outputs/quotient_codes.json`, `outputs/quotient_codes.log`, `outputs/union_cosets_n4_105.json`
- `scripts/circular_rounding.py` → `outputs/circular_rounding.json`, `outputs/appendix_A_362_code.txt`
- `scripts/averaging_scan.py` → `outputs/averaging_scan.json`

Run from this directory with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
