# Phase 1 / W4 — alternative closures from locally defined relaxations

**Worker:** `c7-pod-s/c7-s-w4` (task-55, tree-6be26c8968d658d3)
**Date:** 2026-12-21
**Phase 0 input (read-only):** `runs/phase0/pod_s_spectral/w4_beyond_closed/` and the rest of `runs/phase0/pod_s_spectral/`.
**Write scope:** `runs/phase1/pod_s_spectral/w4_alternative_closure/` only.

## 0. Bottom line

The focus was: *if the phase-0 Lasserre closure `F_2` is invalid or theta-tight, find a
different concrete closure/spectral point from a locally defined relaxation, and develop
the structural theory of which locally defined relaxations can have a useful closure.*

Results:

1. **General theory.** For any locally defined `rho >= alpha`,
   `F_liminf(G)=liminf_n rho(G^{⊠n})^{1/n} >= Theta(G)` is a valid all-`n` upper bound
   *without* H2/H3. If `rho <= f` pointwise for a multiplicative bound `f` with
   `f(C7)=theta(C7)`, then `F_liminf(C7) = theta * liminf_n r_n^{1/n}` with
   `r_n = rho(C7^{⊠n})/theta^n`. A strict improvement requires an **exponential absolute
   deficit**: `rho(C7^{⊠n}) <= (c theta)^n` for infinitely many `n` with some `c<1`.
   In particular `r_n -> 1` (even with `1-r_n` decaying only polynomially) gives
   `F_liminf(C7)=theta`. This is the exact obstruction behind all finite-level numbers.
2. **New concrete relaxation `rho_OC` (odd-cycle-closed theta body).**
   `rho_OC(G) = max{ sum_v x_v : x in TH(G), x(C) <= (|C|-1)/2 for every odd cycle C }`.
   Exact: `rho_OC(C5)=2`, `rho_OC(C7)=3`, and `rho_OC(C7^{⊠n})=theta(C7)^n` for **every
   `n>=2`**; hence its closure rate is exactly `theta(C7)` (not below). `rho_OC(G27)=9 > 7`,
   failing the G27 quality gate. The clique-closed theta body `rho_clq` is just `theta`
   on C5, C7, their powers, and G27. Proofs use a rational certificate `theta(C7)<10/3`
   and the fact that the uniform theta point on `C_n^{⊠n}` has density `(theta/n)^n < 1/3`
   for `n>=2`; hence all odd-cycle and clique inequalities are satisfied already.
3. **Local redundancy theorem.** For `C7^{⊠n}` with `n>=2`, any permutation-invariant
   convex relaxation `R` with `STAB <= R` and `value <= theta^n` has uniform optimizer of
   density `<= (theta/7)^n <= (theta/7)^2 < 1/3`; therefore *all* odd-cycle inequalities
   (`RHS/|C| >= 1/3`) and *all* clique inequalities (clique size `<=2^n`,
   `(2theta/7)^n<1`) are automatically satisfied and add nothing. The same holds on
   `C5^{⊠2}` (`(sqrt5/5)^2=1/5<1/3`). Thus any attempt to get a strict closure by
   adjoining local clique/odd-cycle cuts to a theta-type relaxation is provably dead
   (it can bite only at `n=1`).
4. **Fixed-level closures are theta-tight.** Prior Bucket-27 fixed-level
   Lasserre/Terwilliger theta-tightness gives
   `rho_k(C7^{⊠n})/theta^n >= 1-O(k(3/7)^n) -> 1`, hence
   `liminf_n rho_k(C7^{⊠n})^{1/n}=theta` for every fixed level `k`. Thus the phase-0
   `F_2` and all fixed-level closures are theta-tight in rate regardless of H2/H3.
5. **Pointwise-min trick is dead.** If finitely many `rho_i <= theta^n` each have
   `liminf_n rho_i(C7^{⊠n})^{1/n}=theta`, then `rho=min_i rho_i` also has closure rate
   exactly `theta`. Proof: for every `eps>0`, eventually every `rho_i(C7^n) >
   (theta(1-eps))^n`; the finite intersection gives the same for the min. A min can only
   inherit a strict drop from a component that already has one.
6. **VSC closure (recomputed and analyzed).**
   `F_VSC(C7)` is certified to lie in `[3.3175138406988007, theta(C7)]` using the recorded
   `VSC(C7^2)=10.936722073` (CLARABEL, also reproduced here) and `VSC(C7^3)=36.51221922`
   (SCS only, prior). Roots: `3, 3.3070715252, 3.3175138407 < theta`. Relative gaps to
   `theta^n` are `0.09575, 0.00637723, 0.000138675` — shrinking by a factor 46 from
   `n=2` to `n=3`. The data are consistent with `VSC(C7^n)/theta^n -> 1` (theta-tight
   closure), and the required exponential absolute deficit is nowhere in evidence.
   VSC is the *least bad* finite-level object but gives no usable closure bound.
7. **No candidate gives a strict closure below theta.** The single most important
   falsifier for the only finite-level survivor is: prove or refute
   `VSC(C7^n)/theta^n -> 1`; already proving `liminf_n VSC(C7^n)^{1/n}<theta` requires
   `VSC(C7^n)<=(c theta)^n` for infinitely many `n` with `c<1`, which fails at the
   recorded powers for every attempted `c` (`c=3.30`: fails n=2,3; `c=sqrt(11)` passes
   n=2 but fails n=3; the n=3 root as `c` passes n=2 by construction and has equality at
   n=3).

## 1. Closure theory: exact statements

All graphs finite simple; `alpha(G)` independence number; `theta(G)` Lovasz theta
(`theta(G⊠H)=theta(G)theta(H)` is a spectral point, so `theta(C7^n)=theta(C7)^n`).
Let `rho: graphs -> R` satisfy `rho(G)>=alpha(G)`. Define

```
F_liminf_rho(G) := liminf_{n->infty} rho(G^{⊠n})^{1/n}.
```

**Theorem 1 (validity without H2/H3).** `F_liminf_rho(G) >= Theta(G)` for every graph G.
*Proof.* For every n, `rho(G^n) >= alpha(G^n)`, so
`rho(G^n)^{1/n} >= alpha(G^n)^{1/n}`. Taking liminf and using
`lim_n alpha(G^n)^{1/n}=Theta(G)` (Fekete for the supermultiplicative sequence
`alpha(G^n)`) gives the claim. QED.

Consequently, if one can prove an upper bound `F_liminf_rho(C7)<theta(C7)` (not
necessarily a spectral-point law), then `Theta(C7)<theta(C7)`. H2 (cohomomorphism
monotonicity) and H3 (bounded submultiplicativity) are only needed to promote the closure
to a spectral point / ensure the Fekete limit exists and is multiplicative; they are not
needed for this implication.

**Theorem 2 (Fekete closure, recalled from phase 0).** If `rho` is normalized
(`rho(K1)=1`), cohomomorphism-monotone (H2), satisfies `rho(G)>=alpha(G)` (H4) and
`rho(G⊠H)<=C rho(G)rho(H)` for a constant C (H3), then
`F_rho(G)=lim_n rho(G^n)^{1/n}` exists, is monotone, submultiplicative `<=`, and
`F_rho(G)<=C^{1/n}rho(G^n)^{1/n}` for every n. (Phase-0 Closure Theorem; also standard
Fekete.)

**Theorem 3 (relative-gap criterion).** Suppose `rho(G) <= f(G)` for all G, where `f` is
multiplicative under `⊠` and `f(C7)=theta(C7)` (for example `f=theta`). Put
`r_n = rho(C7^n)/theta^n in (0,1]`. Then

```
F_liminf_rho(C7) = theta * liminf_{n->infty} r_n^{1/n}  <= theta,
```

and the inequality `F_liminf_rho(C7) < theta` holds iff there exist `c<1` and infinitely
many `n` with `rho(C7^n) <= (c theta)^n`. In particular, if `r_n -> 1` then
`F_liminf_rho(C7)=theta`.
*Proof.* `rho(C7^n)^{1/n} = theta r_n^{1/n}`; taking liminf is immediate. The liminf is
`<1` iff some `epsilon>0` has `r_n^{1/n} <= 1-epsilon`, i.e. `r_n <= (1-epsilon)^n`,
for infinitely many n; set `c=1-epsilon`. Conversely an exponential bound gives
`r_n^{1/n}<=c` along the subsequence. If `r_n->1` then `r_n^{1/n}->1` because
`(1/n)log r_n -> 0`. QED.

**Corollary 3.1 (fixed-level Lasserre/Terwilliger).** For every fixed level `k`,
prior Bucket-27 gives `rho_k(C7^n)/theta^n >= 1-O(k(3/7)^n) -> 1`; together with
`rho_k(C7^n)<=theta^n` (level 1 is theta; higher levels tighten) this yields
`rho_k(C7^n)/theta^n -> 1` and hence `F_liminf_{rho_k}(C7)=theta`. So `F_2` and every
fixed-level closure are theta-tight, independently of H2/H3. (Sources: phase 0
`w2_graphlimit_corner/README.md`; prior screening ledger of the 2026-12-21 quantum/d10
campaign, Bucket 27.)

**Theorem 4 (finite pointwise min).** Let `rho_1,...,rho_m` each satisfy
`rho_i(G)>=alpha(G)`, `rho_i(C7^n)<=theta^n`, and
`liminf_n rho_i(C7^n)^{1/n}=theta`. Then
`rho_min = min_i rho_i` is still valid and
`liminf_n rho_min(C7^n)^{1/n}=theta`.
*Proof.* Fix `eps>0`. For each i, since `rho_i(C7^n)^{1/n}/theta <=1` and the liminf is
1, there is `N_i` with `rho_i(C7^n)^{1/n} > theta(1-eps)` for all `n>=N_i`. Taking
`N=max_i N_i` (finite), the same holds for every i and all `n>=N`; hence
`rho_min(C7^n)^{1/n} >= theta(1-eps)`. Thus the liminf is `>=theta(1-eps)` for all eps,
so equals theta. QED.

**Theorem 5 (local redundancy of clique/odd-cycle cuts on powers).** Let `R` be a
permutation-invariant convex relaxation with `STAB(G) <= R(G)` for every graph and
`R(G) >= alpha(G)`, and suppose `R(C7^n)<=theta(C7)^n` for all n. Then for every
`n>=2`, the uniform point `x = (R(C7^n)/7^n) 1` is an optimizer of `R(C7^n)` and
satisfies every clique inequality and every odd-cycle inequality; consequently
intersecting `R(C7^n)` with those inequalities does not change its value.

*Proof.* By permutation invariance and convexity, averaging an optimizer gives a uniform
optimizer; its density is `c=R(C7^n)/7^n <= (theta(C7)/7)^n <= (theta/7)^2`. The exact
cubic `t^3+7t^2-49t+49` has `p(3)=-8<0`, `p(10/3)=13/27>0`, `p'>0` on `[3,10/3]`, so
`theta(C7)<10/3`; hence `(theta/7)^2 < (10/21)^2=100/441<1/3`.
For an odd cycle of length `L>=3` (not necessarily induced), the inequality is
`x(C)<= (L-1)/2`. The uniform sum is `L c <= L/3 <= (L-1)/2` because
`(L-1)/(2L)>=1/3` for `L>=3`. For a clique `K`, `|K|<=2^n` (a clique in a strong product
of triangle-free cycles projects to an edge/vertex in every coordinate), and the uniform
sum is `|K| c <= 2^n (theta/7)^n = (2theta/7)^n <1`, since `theta<7/2`. The C5 statement
is identical with `(sqrt5/5)^2=1/5<1/3` and `2sqrt5/5<1`. QED.

*Scope note.* `R=theta` gives `rho_clq=theta` and `rho_OC(C7^n)=theta^n` for `n>=2`;
`R=VSC` (which has uniform optimizers) shows odd-cycle/clique cuts are redundant on the
VSC uniform point for `n>=2`; `R=rho_k` (if invariant) would be equally redundant. Only
at `n=1` can these cuts bite; at `n=1` odd-cycle closure gives `alpha(C7)=3` and
`alpha(C5)=2`.

## 2. A different concrete relaxation: odd-cycle-closed theta body `rho_OC`

Define

```
rho_OC(G) = max { sum_{v in V(G)} x_v :
                  x in TH(G),  x(C) <= (|C|-1)/2 for every odd cycle C of G }.
```

`STAB(G) <= rho_OC(G) <= theta(G)`, so validity is proved. (Monotonicity under
cohomomorphism and submultiplicativity are not proved; they are not needed for the
closure-rate evaluation.)

**Exact values.**

* `rho_OC(C7)=3`: upper bound from the odd 7-cycle constraint `sum x<=3`; lower bound from
  any independent 3-set. `rho_OC(C5)=2`: odd 5-cycle constraint `sum x<=2`; independent
  2-set.
* For `n>=2`, the uniform theta point of `C7^n` has density `(theta/7)^n <= (10/21)^2
  < 1/3`. Every odd cycle of length `L>=3` then satisfies the inequality as in Theorem 5;
  every clique satisfies it since `(2theta/7)^n<1`. Therefore
  `rho_OC(C7^n)=theta^n` for all `n>=2`. (Similarly `rho_OC(C5^n)=theta(C5)^n` for
  `n>=2`.)
* `rho_OC(G27)=9`: G27=srg(27,10,1,5) has `omega=3` (verified by bitset max-clique) and
  `theta=9`; the uniform theta point `x=(1/3)1` satisfies all clique and odd-cycle
  inequalities (`L/3 <=(L-1)/2` for L>=3), so the value equals `theta(G27)=9`. Fails the
  suggested G27 quality gate `<=7`.

The closure is exact:
`rho_OC(C7)=3`, `rho_OC(C7^{2k})=theta^{2k}`, so
`liminf_n rho_OC(C7^n)^{1/n}=theta(C7)`.
The finite `n=1` cut to 3 is irrelevant to the liminf. This is a clean example of a local
odd-cycle cut that bites at `n=1` but is asymptotically invisible.

The clique-closed theta body `rho_clq(G)=max{sum x: x in TH(G), x(K)<=1 for cliques K}`
equals `theta` on C5, C7, C5², C7², G27: the uniform theta point satisfies every clique
inequality because `(2theta/7)^n<1` (C7^n), `(2sqrt5/5)^n<1` (C5^n), and for G27
`omega=3`, density `1/3`, clique sum `1`.

**G27-repaired hybrid.** `rho_hyb = min(rho_OC, H_f)` has
`rho_hyb(C5)=2`, `rho_hyb(C7)=3`, `rho_hyb(C7^n)=theta^n` for `n>=2`,
`rho_hyb(G27)<=H_f(G27)<=7`, so it passes the G27 gate; its closure rate on C7 is still
exactly `theta` (because `theta^n < (7/2)^n` for n>=2). It is bookkeeping, not a strict
bound.

## 3. VSC and Lasserre closures: quantitative obstruction

The variable-split closure `VSC` (from the prior 2026-12-18 campaign) was re-computed
here by the symmetry-reduced perspective SDP on C5,C7,C5²,C7²; it reproduces the prior
values (`C7²=10.936722073` CLARABEL, SCS `10.936467`; `C5²=5.0`; `C5=2`; `C7=3`). Prior
SCS-only `VSC(C7³)=36.5122192204`.

```
n   VSC(C7^n)           theta^n            VSC/theta^n    root
1   3.000000           3.317667           0.904250       3.000000
2   10.93672207        11.00691570        0.993623       3.307071525
3   36.51221922        36.51728327        0.999861       3.317513841
```

Hence `F_VSC(C7) in [3.3175138407, 3.3176672074]`. The relative gaps
`delta_n=1-VSC/theta^n` are `0.09575, 0.006377, 0.0001387`; `delta_3/delta_2=0.02175`
(a 46× shrink). If this trend continues, `delta_n -> 0`, so `r_n -> 1` and
`F_VSC(C7)=theta`, not below. To get `F_VSC(C7) <= c theta` with `c<1` one needs
`VSC(C7^n) <= (c theta)^n` for infinitely many n; the recorded values fail at the
observed powers for natural candidates:

* `c=3.30`: thresholds `c²=10.89 < VSC(C7²)=10.9367`, `c³=35.937 < VSC(C7³)=36.5122`;
* `c=sqrt(11)=3.316625`: `c²=11` passes `n=2` (`10.9367<=11`) but `c³=36.482873 <
  VSC(C7³)=36.512219` fails at `n=3`;
* `c=VSC(C7³)^{1/3}=3.31751384`: by construction passes `n=2` and equals at `n=3`.

Thus no constant from the observed data extends to a smaller root; the finite-level drops
are not a strict closure.

**Fixed level `rho_2`.** `rho_2(C5)=2`, `rho_2(C7)=3`, `rho_2(C5²)>=5`,
`rho_2(C7²)>=10`; recorded finite values include `Las_2^+(C7^4)` lower bound
`114.630277` (root `3.272087`) and earlier `C7²`/`C7³` sandwiches. By Theorem 3.1 and
prior Bucket-27, `rho_2(C7^n)/theta^n -> 1`; hence `liminf_n rho_2(C7^n)^{1/n}=theta`.
No finite-level value can repair this at the rate level.

**Pointwise min illusion.** `rho_min = min(theta, rho_clq, rho_OC, rho_2, VSC, H_f)`
satisfies `rho_min >= alpha` (all components do) and at C5/C7 gives `2,3`; at C7² it is at
most `10.936722`, at C7³ at most `36.512219`, at G27 at most `7` (via `H_f`). Its closure
rate is `theta` if every component is theta-tight (proved for theta, rho_clq, rho_OC,
rho_2, H_f; VSC is open but numerically theta-tight). By Theorem 4, a finite min of
theta-tight closures cannot produce a strict rate; at best it inherits VSC if VSC itself
were strict. So the suggested min constructions do not create a new strictness engine.

## 4. Calibration table

| object | C5 | C7 | C5² | C7² | C7³ | G27 | closure rate at C7 | status |
|---|---:|---:|---:|---:|---:|---:|---|---|
| alpha (reference) | 2 | 3 | 5 | 10 | 33 | 6 | Theta(C7) | lower |
| theta | 2.236068 | 3.317667 | 5 | 11.006916 | 36.517283 | 9 | theta | closed baseline |
| rho_clq | 2.236068 | 3.317667 | 5 | 11.006916 | 36.517283 | 9 | theta | theta-tight |
| **rho_OC (new)** | **2** | **3** | **5** | **11.006916** | **36.517283** | **9** | **theta exactly** | **KILLED (theta-tight; G27 fail)** |
| VSC | 2 | 3 | 5 | 10.936722 | 36.512219 (SCS only) | n/a | in [3.31751384, theta], evidence theta | finite-level only; not closed |
| rho_2 (Lasserre-2) | 2 | 3 | >=5 | >=10 | prior bounds | n/a | theta (fixed-level theorem) | theta-tight |
| rho_hyb=min(rho_OC,H_f) | 2 | 3 | 5 | 11.006916 | 36.517283 | <=7 | theta exactly | G27-repaired, still dead |
| min(theta,...,VSC,H_f) | 2 | 3 | <=5 | <=10.936722 | <=36.512219 | <=7 | theta unless VSC strict | inherits only |

Exact C5/C7/C7²/C7³ theta values: `sqrt5`, `7cos(pi/7)/(1+cos(pi/7))`,
`11.006915699018139`, `36.51728326918374`; `theta(G27)=9`; `alpha(C7³)=33` recorded
(prior exact). `theta(C7)` is `<10/3` by the exact rational cubic certificate.

## 5. Verdict, recommendation, missing lemma/falsifier

* **No strict closure found.** The new `rho_OC` and `rho_clq` closures are exactly
  `theta`-tight. Fixed-level `rho_2` closures are `theta`-tight by the prior Bucket-27
  theorem. Finite pointwise minima of theta-tight closures are theta-tight by
  Theorem 4. Local odd-cycle/clique cuts are redundant for `n>=2` by Theorem 5.
* **Least bad finite-level object:** VSC (prior `rho`, recomputed). It is the only one
  with strict finite-level drops below `theta^n` at `n=2,3`, but the relative gaps shrink
  46× and the roots rise toward theta. If any closure is kept on a watch list, keep
  `F_VSC`; do **not** quote `10.936722^{1/2}`, `36.512219^{1/3}`, `sqrt(11)`, or
  `114.630277^{1/4}` as Theta bounds.
* **Missing lemma / falsifier for the least-bad object:** prove `F_VSC(C7)<theta` by
  exhibiting `c<1` with `VSC(C7^{⊠n}) <= (c theta)^n` for infinitely many `n`
  (equivalently an exponential absolute deficit), or falsify it by proving
  `VSC(C7^{⊠n})/theta^n -> 1` (or any lower bound `>=1-o(1)`), which makes the closure
  exactly theta. The recorded n=2,3 data point to the latter.
* **Recommendation to lead:** do not pursue rho_OC/rho_clq/fixed-level/min closures; do
  not spend compute on further fixed-level local cuts. The only genuinely open closure
  question in the locally defined class is whether VSC's finite-level gap can persist
  exponentially; current evidence says no.

## 6. Files and reproduction

Scripts:
[01_structural_certificates.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w4_alternative_closure/scripts/01_structural_certificates.py>),
[02_odd_cycle_theta.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w4_alternative_closure/scripts/02_odd_cycle_theta.py>),
[03_vsc_recompute.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w4_alternative_closure/scripts/03_vsc_recompute.py>),
[04_closure_ledger.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w4_alternative_closure/scripts/04_closure_ledger.py>).

Outputs:
[01_structural_certificates.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/01_structural_certificates.json>),
[02_odd_cycle_theta.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/02_odd_cycle_theta.json>),
[03_vsc_recompute.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/03_vsc_recompute.json>),
[closure_ledger.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/closure_ledger.json>).

Run from this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_structural_certificates.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_odd_cycle_theta.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_vsc_recompute.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_closure_ledger.py
```

All phase-0 files and prior campaigns were read-only inputs. No files were written
outside this worker directory; no git, no package installs, no compiled artifacts, no
`__pycache__`.
