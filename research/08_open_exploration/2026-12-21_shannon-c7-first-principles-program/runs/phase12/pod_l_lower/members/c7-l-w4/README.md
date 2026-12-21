# c7-l-w4 — Phase 12: independent line quotient graphs and alpha audit

**Worker:** `c7-l-w4` (Pod L, `task-106`). **Wrapped at lead deadline; partial exact alpha.**

## 1. Independent line/orbit enumeration (verified)

- Projective lines in `F7^4`: **400**; `D4^×={0,±1}^4\\{0}` has **80** vectors
  hitting **40** lines.
- **Independent lines** (no nonzero scalar multiple in D4): **360**.
- Under signed coordinate permutations `B4` (order **384**, preserve D4):
  independent lines split into **8 orbits**, sizes
  `[24,48,48,32,32,32,48,96]`, reps:
  `(0,0,1,2),(0,1,1,2),(0,1,1,3),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)`.
- **"Five line orbit types" clarification:** there are **8** B4-orbits, with
  distinct quotient spectra; **five are theta-tight** per w1/w5 Delsarte LP
  (our types **3,4,5,6,7**). The earlier lead `aut_d4.cpp` bug (only iterated
  over D-hit lines) printed 0 independent/0 orbits; corrected count is 360/8.

## 2. Quotient graphs Q_H independently built and verified

`Q_H` is the quotient of the **strong product** `C7^⊠4` (difference in
`D4={0,±1}^4`; not tensor `{±1}^4`): vertices are cosets `F7^4/H` (343),
adjacency classes of D4 differences modulo H. Verified all graphs are
loopless undirected 343-vertex Cayley graphs with degrees and full edge
counts/eigenvalues matching w1/w2:

| type | rep | degree | edges | λ_min |
|---|---|---|---|---|
|0|(0,0,1,2)|62|10633|-17.84069|
|1|(0,1,1,2)|68|11662|-19.44457|
|2|(0,1,1,3)|74|12691|-21.04844|
|3|(0,1,2,3)|80|13720|-22.65232|
|4|(1,1,1,2)|72|12348|-14.75063|
|5|(1,1,1,3)|78|13377|-15.41550|
|6|(1,1,2,2)|76|13034|-13.94869|
|7|(1,1,2,3)|80|13720|-17.21744|

## 3. Exact alpha results

MILP: binary max independent set over graph (translation symmetry: fixed
`x0=1`, neighbors of 0 excluded; allowed~262–280 vertices), HiGHS 30s/type.
Every reported witness was verified pairwise independent.

- **type0** `(0,0,1,2)` deg62: **α=10 exact** (HiGHS `kOptimal`, witness valid).
- **type1** `(0,1,1,2)` deg68: incumbent **14** verified, 30s `kTimeLimit`.
- **type2** `(0,1,1,3)` deg74: incumbent **14** verified, timeout.
- **type3** `(0,1,2,3)` deg80: incumbent **14** verified, timeout.
- **type4** `(1,1,1,2)` deg72: incumbent **15** verified, timeout;
  with universal upper15 ⇒ **α=15 exact**.
- **type5** `(1,1,1,3)` deg78: incumbent **15** verified, timeout;
  with universal upper15 ⇒ **α=15 exact**.
- **types6,7:** our MILP stopped before them at lead deadline. Siblings:
  w5 reports lower15 for type7 `(1,1,2,3)` (⇒α=15 exact if accepted) and
  lower14 for type6 `(1,1,2,2)` (⇒α∈{14,15}).

**Universal upper15** via lift from `α(C7^⊠4)=108`: an independent set of
size s in Q_H lifts to 7s independent points; s≤108/7<16 ⇒ s≤15. This is
lead-provided/known (not independently recomputed here).

Summary: exact proven here `α(type0)=10`, `α(type4)=15`, `α(type5)=15`
(using upper15); `14≤α≤15` for types1,2,3; types6,7 sibling bounds only.

## 4. Sibling audit

- **w1:** 8 reps/360 independent; theta-tight five; degree/edge/spectra match
  our graphs. `alpha_q4_milp.py` initially crashed (`KeyError degree`);
  heuristic seeds later: 15,15,14,14,15 (some mappings; vertex labels differ).
- **w2:** degrees/eigenvalues/spectra match ours for all8. Its printed
  theta-tight list has **six** orbits, conflicting with w1/w5's **five**
  theta-tight; it includes `(0,1,1,2)` whose `theta'`=17.180 while printing
  theta=17.307 — likely theta misclassification; flagged.
- **w5:** found verified independent sets size15 for `(1,1,1,2)` type4 and
  `(1,1,2,3)` type7; best14 for other tested reps. No exact upper claim;
  theta values for non-tight reps consistent.
- **Lead:** initial `aut_d4` output 0 independent due D-hit-only loop; later
  corrected independent360/group384; upper15 via α(C7^4)=108.

## Files

- `scripts/01_alpha_quotients.py`.
- `outputs/alpha_type0.json`..`alpha_type5.json`, `outputs/alpha_all.json`
  (partial), `outputs/01_run.log`, `outputs/phase12_final.json`,
  `outputs/SHA256SUMS.txt`.
- `scratch/` empty; no binaries.
