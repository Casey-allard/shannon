# c7-l-w3 — Phase 3: upper/lower bounds for alpha(Q^2), the 1672-vertex reduced graph, and theta-tightness of Q

Worker `c7-l-w3` (Pod L, task-64), Phase 3. Target: `Q=Q_(1,2,3)`, the
49-vertex normal Cayley quotient of Phase 2 (`theta(Q)=theta(C7)^3/7=
5.216754752740535`, `alpha(Q)=4`, `theta(Q^2)=27.214530150240957`).
Deliverables: this README, `submission.json`, `scripts/`, `outputs/`.

Run scripts from this member dir with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

---

## Post-hoc correction (lead / Pod V, after this phase-3 note)

1. **Only the one-way implication is established:**
   `Theta(Q) = theta(Q)  ==>  Theta(C7) = theta(C7)` (via the coset
   inequality `Theta(C7) >= (7 Theta(Q))^{1/3}`). Equivalently the
   contrapositive `Theta(C7) < theta(C7)  ==>  Theta(Q) < theta(Q)` is valid.
   The converse `Theta(C7)=theta(C7) ==> Theta(Q)=theta(Q)` is **NOT**
   established. The wording below has been changed to "implies / if ... then"
   (one-way) everywhere.
2. **Later verified finite bounds supersede this note's interval.**
   `alpha(Q^2) >= 21` (verified 21-set, w1) and Pod V's integer row-fibre
   relaxation give `alpha(Q^2) <= 23`, so the current interval is
   **`21 <= alpha(Q^2) <= 23`**, superseding the `[20,24]` proved in this
   note. Consequently `alpha(G') = alpha(Q^2)-1` is currently in `[20,22]`,
   and the level-2 defect lower bound improves to
   `delta_2 >= 1 - 23/theta(Q)^2 = 0.1548622...`
   (`phi_2 >= theta(Q)^2 delta_2 / mu_max2 = 0.0034035...`).
   The phase-3 argument and files in this directory remain as originally
   delivered; the `<=24` certificate is a valid earlier (weaker) bound.

---

## 0. Headline new bounds

1. **Proved (computer-assisted certificate): `alpha(Q^2) <= 24`.**
   Phase-2 interval was `[20,27]`; now `20 <= alpha(Q^2) <= 24`.
   The proof is an explicit row-fibre / fractional-clique-cover certificate
   (Section 1): for every maximum clique `C` of `Q` (size 8) and any
   independent `S⊂Q^2`, `sum_{x∈C}|S_x| <= alpha(Q)=4`; averaging all
   `294=|Aut(Q)|` automorphic images of `C` gives a fractional clique cover
   of total weight `49/8` covering every vertex equally; hence
   `|S| <= 4*(49/8)=24.5`, and integrality gives `<=24`.
   Consequently `alpha(G') <= 23` for `G'=Q^2[Nbar(0)]`, and the level-2
   umbrella/Fourier defect is **uniformly bounded below by
   `delta_2 >= 1 - 24/theta(Q)^2 = 0.1181181572 > 0`** for every independent
   set in `Q^2` (Section 2).
2. **`G'=Q^2[Nbar(0)]` structural data** (Section 1): `1672` vertices,
   `444588` edges, order-72 stabilizer `K=(H×H)⋊S2`, **45 orbits** on
   vertices with sizes `[4^4,8^3,12^3,24^17?,36^3,72^15]` (exact list in
   `gprime_structure.json`), non-regular with degrees `215..648`.
   Spectrum (1672 adjacency): min `-117.335884`, max `543.406799`; inertia
   `(n_+,n_-,n_0)=(557,1115,0)`; inertia bound `557` (useless).
   `K` has **42,816** orbits on ordered pairs (Burnside), so the full
   symmetry-reduced theta SDP is not tractable; `omega(G')=64` exactly
   (product `C_out×C` of an 8-clique outside `S0` and an 8-clique witness;
   upper `omega(Q^2)=8·8=64`), hence `chi(G')>=64`.
   Bounds: `alpha(G')∈[19,23]`; `theta(G')∈[19,27.21453015]` (induced
   subgraph monotonicity upper; lower `>=alpha>=19`); independence ratio
   `alpha(G')/1672 ∈ [0.0113636,0.0137560]`. No exact theta(G') was
   computed (orbit SDP 42,816 variables); the strict finite bound is already
   `alpha(Q^2)<=24<theta(Q^2)=27.21453`.
3. **Equality/tightness test.** The phase-2 umbrella/Fourier-defect
   machinery applies unchanged to every independent `S⊂Q^N`:
   `1-|S|/theta(Q)^N = ||C^{⊗N}-proj C^{⊗N}||^2` and
   `(1/49^N)Σ_{μ̂_N>0} μ̂_N(a)|hat 1_S(a)|^2=|S|(theta^N-|S|)`.
   The new bound gives at `N=2` a quantitative obstruction
   `delta_2>=0.118118` for **all** independent sets (not only the sampled
   ones), and hence `phi_2(S) >= theta(Q)^2 delta_2 / μ_max2 =
   0.00259599` for every independent `S⊂Q^2` using our optimal dual
   (`μ_max2=49*25.270744108=1238.266...`). The verified 20-set has
   `delta_2=0.2650984643`, `phi_2=0.04218104731` (inside its bounds
   `[0.0058263,1.4540079]`, weighted defect error `4.3e-13`).
   This is a genuine finite-level strict gap `alpha(Q^2)<=24<theta(Q^2)`;
   it does **not** prove `Theta(Q)<theta(Q)` because independent sets may
   delocalize at larger `N` (alpha is not submultiplicative).
4. **Association-scheme / all-n search (Section 3).** `Q` is a rank-11
   translation association scheme Cayley graph (Phase 2); Delsarte LP and
   Schrijver theta' equal theta on `Q` and all powers (Phase 2), so no
   scheme-LP gap is available. Our `alpha(Q^2)<=24` rules out any 27-set
   (or 25/26/27-set) in `Q^2`; the all-n product family still gives
   `Theta(Q) >= sqrt(20)=4.472135955`. No larger all-n construction was
   found. The established one-way implication remains: if
   `Theta(Q)=theta(Q)` then `Theta(C7)=theta(C7)` via the coset lift
   (converse NOT established; contrapositive `Theta(C7)<theta` implies
   `Theta(Q)<theta(Q)`).

---

## 1. Row-fibre upper bound `alpha(Q^2)<=24` and `G'` data

### 1.1 The certificate (`scripts/fiber_bound_and_20set.py`)

Let `S⊂V(Q)×V(Q)` be independent in `Q^2=Q⊠Q` and put
`S_x={y:(x,y)∈S}` for `x∈V(Q)`.

* `S_x` is independent in `Q`.
* If `C` is a clique of `Q` and `x,x'∈C` are distinct, then `x~x'`; for
  `y∈S_x,y'∈S_x'`, `y=y'` or `y~y'` would make `(x,y),(x',y')` adjacent in
  `Q^2`. Hence `y≠y'` and `y` not related `y'`. Also `S_x∩S_x'=∅`.
  Therefore `U_C=∪_{x∈C}S_x` is an independent set of `Q`, so
  `sum_{x∈C}|S_x|<=alpha(Q)=4`.

Take the explicit 8-clique witness
`C=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]` (verified pairwise
related; `omega(Q)=8` is exact from Phase 2, though the upper bound below
only needs this clique and `alpha(Q)=4`). The automorphism group
`Aut(Q)=Z7^2⋊C6` has order 294. For all 294 affine images `A(C)` (with
multiplicity), each vertex of `Q` lies in exactly `48=294*8/49` images
(verified). Assigning weight `1/48` to each image gives a fractional clique
cover with total weight `294/48=49/8=6.125` and coverage 1 at every vertex.
Summing the clique inequalities with these weights:

```
|S| = sum_x |S_x| <= sum_C (1/48) sum_{x∈C}|S_x| <= (49/8)*4 = 24.5.
```

Since `|S|` is an integer, **`alpha(Q^2)<=24`**. (Equivalently the uniform
row allocation `a_x=1/2` is feasible for the fibre LP
`sum_{x∈C}a_x<=4`, giving total `49/2=24.5`.) Together with the verified
20-set: **`20 <= alpha(Q^2) <= 24`**.

### 1.2 `G'=Q^2[Nbar(0)]` (`scripts/gprime_structure.py`, `outputs/gprime_structure.json`)

`Q^2` has 2401 vertices, degree `27^2−1=728`; the closed neighbourhood of
`(0,0)` has `729` vertices; `G'` has `2401−729=1672` vertices and (verified)
`444588` edges.

* **Symmetry.** Stabilizer `K` of `(0,0)` in `Aut(Q^2)` has order 72
  (`(H×H)⋊S2`, `H=C6`). It has **45 orbits** on `V(G')`; orbit sizes
  include `4,8,12,24,36,72` (full list `orbit_sizes_sorted` in JSON).
  `G'` is **not regular**: degrees range `215..648` (orbit-wise degree
  distribution in JSON).
* **Spectrum / inertia.** Adjacency eigenvalues range
  `[-117.335884,543.406799]`; `(n_+,n_-,n_0)=(557,1115,0)`; Cvetkovic
  inertia bound `n_0+min(n_+,n_-)=557`, too weak.
* **Ordered-pair orbits.** Burnside: fixed-point counts of `K` on `V(G')`
  are `{0,4,22,40,262,1672}` (with multiplicities), giving
  `(1/72)Σ_g fix(g)^2 = 42816` orbits on ordered pairs. A direct
  symmetry-reduced theta SDP would have 42,816 variables, beyond simple
  tooling; no exact `theta(G')` is claimed.
* **Clique/chromatic.** `omega(G')=64`: `C_out=[(2,5),(2,6),(3,5),(3,6),
  (4,1),(4,2),(5,1),(5,2)]` is an 8-clique of `Q` contained in the
  non-neighbourhood of 0; `C_out×C` (64 vertices) is a clique of `G'`
  (verified); `omega(G')<=omega(Q^2)=omega(Q)^2=64`. Hence
  `chi(G')>=64` (a greedy coloring upper was not pursued).
* **Independence.** Any independent set in `Q^2` can be translated to
  contain `(0,0)`, so `alpha(Q^2)=1+alpha(G')`; the verified 20-set
  translates to 19 vertices of `G'` and `alpha(G')>=19`. The fibre bound
  gives `alpha(G')<=alpha(Q^2)-1<=23`. Thus `alpha(G')∈[19,23]` and
  `alpha(G')/1672∈[0.0113636,0.0137560]`.
* **Theta bounds.** `theta(G')<=theta(Q^2)=27.214530150240957` (induced
  subgraph monotonicity) and `theta(G')>=alpha(G')>=19`; exact `theta(G')`
  not computed. The strict finite bound for the target is
  `alpha(Q^2)<=24<theta(Q^2)`.

---

## 2. Tightness / equality architecture on Q

From Phase 2, `Q` has an optimal invariant dual with Fourier values
`w={49^1,25.270744108^2,14.024204947^6,11.246539161^6,2.227515011^2,0^32}`,
positive dual eigenvalues `μ_min=2.227515011`, `μ_max=25.270744108`; for
every `N` the product dual gives
`μ̂_N(a_1,...,a_N)=∏w(a_i)-49^N δ_{a,0}` and for every independent
`S⊂Q^N`:

```
(1/49^N) Σ_{μ̂_N>0} μ̂_N(a) |hat 1_S(a)|^2 = |S|(theta(Q)^N-|S|),
1-|S|/theta(Q)^N = || C^{⊗N} - proj_{span{U_w:w∈S}} C^{⊗N} ||^2.
```

Now the fibre bound improves the level-2 defect:

* for every independent `S⊂Q^2`: `|S|<=24`, hence
  `δ_2(S)=1-|S|/theta(Q)^2 >= 1-24/27.214530150240957 =
  0.1181181571937775 > 0`;
* using `μ̂_2` positive maximum
  `μ_max2=49*25.270744108=1238.266...`, every independent `S⊂Q^2` satisfies
  `φ_2(S)=Σ_{μ̂_2>0}|hat 1_S|^2/(49^2|S|) >= theta(Q)^2 δ_2/μ_max2 >=
  0.00259599226`.

The verified 20-set translated to contain 0 has
`δ_2=1-20/theta(Q)^2=0.2650984643`, `φ_2=0.04218104731`,
bounds `[0.0058263148,1.4540079265]`, weighted defect error `4.3e-13`.
For `N=1`, `alpha(Q)=4` gives `δ_1>=1-4/theta(Q)=0.2332397842`.

**Interpretation.** The umbrella/Fourier-defect criterion for
`Theta(Q)=theta(Q)` requires independent sets with `δ_N→0`. Our bound gives
a uniform positive obstruction at `N=2` (`δ_2>=0.118118`, stronger than the
sample value `0.265`), so Q is strictly non-tight at level 2. It does not
extend to `N→∞`: the fibre argument uses `α(Q)=4` and does not bound
`α(Q^{2k})` by `24^k` (α is not submultiplicative). Hence
`Theta(Q)=theta(Q)` remains open; the uniform all-`n` umbrella/defect lower
bound (Phase-0 C1) is still the missing step.

---

## 3. Association scheme / all-n constructions

* `Q` is a normal Cayley graph from a rank-11 translation association
  scheme (`Aut=Z7^2⋊C6`, order294; spectrum in Phase 2). Delsarte LP and
  Schrijver `theta'` equal `theta(Q)` and `theta(Q)^n` for all powers
  (Phase-2), so the association-scheme LP/SDP gives no gap below theta.
* Our bound `alpha(Q^2)<=24` rules out any independent set of size 25,26,27
  (in particular the would-be `27`-set / `theta(Q)^2`-scale set) in `Q^2`.
  The verified lower bound is still 20 (Phase 2; independently re-verified
  here), so the best all-`n` family remains the product family `W_2^k` of
  rate `sqrt(20)=4.472135955` (strictly below `theta(Q)=5.216754753`).
* No new linear/projective/Delsarte-design all-n construction was found;
  Phase-2 linear-line counts (`112/400` in `F7^4`, `10808/19608` in `F7^6`)
  remain far below; the conditional equality theorem
  `Theta(Q)=theta(Q)` implies `Theta(C7)=theta(C7)` is unchanged (converse NOT established).

---

## 4. Files

* `scripts/fiber_bound_and_20set.py` → `outputs/fiber_bound_and_20set.json`:
  clique witness, 294-image fractional clique cover (coverage 48 each,
  weight 49/8), row-fibre proof of `alpha(Q^2)<=24`, verified 20-set,
  `alpha(Q^2)∈[20,24]`, `alpha(G')∈[19,23]`, 20-set δ/φ and weighted defect.
* `scripts/gprime_structure.py` → `outputs/gprime_structure.json`:
  1672 vertices, 444588 edges, order-72 K orbits (45) and sizes, degree
  distribution, spectrum/inertia, ordered-pair orbit count 42816,
  `omega(G')=64` witness, α/θ/independence-ratio intervals.

**Honest status.** New proved bound: `20 <= alpha(Q^2) <= 24`
(computer-assisted certificate; the row-fibre argument is elementary and
the clique/automorphism coverage was verified exactly in integer
arithmetic). `Theta(Q)=theta(Q)` and `alpha(Q^2)` exact remain open;
`theta(G')` was not computed; the strict finite gap at `N=2` does not imply
an asymptotic gap.
