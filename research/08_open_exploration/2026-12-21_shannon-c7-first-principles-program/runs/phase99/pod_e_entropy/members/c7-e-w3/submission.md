# p99-w3 — independent nested-F2 recurrence audit, exact n63 structured coset minimum/rate, H63 fixed point, multi-coset bounds, validator

**Role:** w3 (theory / independent verification / validator), Pod E, Phase 99.
**Scope:** write only under `runs/phase99/pod_e_entropy/members/c7-e-w3/`.
**Caveat:** all rates here are recurrence-only parameters of the F2+additive tower; nothing here is a new bound on Theta(C7), and no unconditional Theta claim is made.

## Headline (all verified in this member directory)

1. **Exact n63 structured coset minimum.** With the actual Phase97 record kernel
   `n63new = F2(A=n21, B=n42new)` and the record coordinate **j=34** (global B column =
   21+13, an x-block column of n42; `U[:,34] = -t*`; the Phase97 JSON `05_nested_candidates.json`
   records `j=34, pnz=0.5227389042557563`):
   - `R63(0) = 2.84008643017900191315092990259456201088263443240508244501443908539893073986153220`
     — reproduces the Phase97/96 exact n63 record string to all 80 printed digits (difference 0).
   - `R63_min = 2.83949109391909807395668001585879505491639380509433859456909989568892663657503287`
     at the two cosets `(tA,s,t) = (0,0,+t*)` and `(0,0,-t*)` (n42 inner syndrome target).
   - `delta63 = 0.00059533625990383919424988673576695596624062731074385044533918971000410328649933`
     = `delta21` exactly to all 90 printed digits.
   - Only those two cosets lie below `R63(0)`; all 343 in-span triples `(tA,s,t) in F7^3` were
     evaluated and all off-span cosets are excluded by `loss_min` margins (see below).
   - Peer/parent float values `R63_0=2.8400864301789843`, `R63_min=2.8394910939190785` differ
     from the exact values by `+1.76e-14`, `+1.96e-14` (float n21 spectrum `R21(0)=0.9468978101681138`
     vs exact `0.946897810168119208484...`); the exact values here are authoritative and
     match Phase97's Decimal n63 record exactly.

2. **n63 effective fixed point — no improvement over gamma21.**
   - `H63(p) = max(p, max_k [(1-p) q0[k] + p qt[k]])`; with `q0 = q63(0,0,0)`, `qt = q63(0,0,+t*)`.
   - Fixed point `p*63 = 0.52604754180084351532382738598965980407686699685761751725992123971346079495580994...`
     at `k*=13`, `lambda = qt[13]-q0[13] = 0.11333260925716318089337155428306484659484215885594314...`.
   - `p*63 = p*21` to every computed digit (coordinate 13 sits in the untouched n21 y-block of n63;
     `q0[13]=0.466429201295...`, `qt[13]=0.579761810552...` are exactly the n21 values).
   - `gamma63 = (R63(0) - delta63*p*63)/63 = 0.04507576595242753318195482853984977649050228650845517650743926641583758145477591...`
   - `gamma21 = 0.04507545880914532789506210472726768071006710973361303344170737726434758558620227...`
   - `gamma63 - gamma21 = +3.0714328220528689272381258209578043517677484214306573188915148999586857364e-7`
     (**n63 is worse; equal to the Phase98 pure depth-2 F2[n21] chain rate .045075765952427…**).
   - Ideal `R63_min/63 = 0.04507128720506504879296317485490150880819672706498950150109682374109407359642909...`
     is below gamma21, but activating it at drop delta63 requires
     `p_req = 0.55855022655594067435911318950524577065597277360780285006967618615738508487927150...`,
     whereas `p*63 - p_req = -0.03250268475509715903528580351558596657910577675018533280975494644392428992346156`.
     So the ideal is **not achievable** by the fixed point / single-column H map.
   - As a source B for the next single-column F2 step with outer A=n21, the best coordinate is
     column 55 with `pmax63 = 0.525672565274772564637721362175990382554498404194316445454970...`;
     `F2(A=n21,B=n63)` rate `=0.04507942010009733787811268247976658254260484543968783722751561209215550397415002...`,
     above gamma21 by `+3.96129095200998305057775249890183253773570607480378580823482780791838794775e-6`.
     (Search over non-coordinate functionals of n63 was not attempted; the coordinate value is the
     value relevant to the current record's single-column construction.)

3. **Coordinate correction (important).** The Phase97 record's outer column is **j=34** in the 42-column
   B=n42 block (`U[:,34]=-t*=(0,0,4,0,0,1,0)`), i.e. x-block index 13 of n42 — not column 13 of the
   n42 y-block.  Using j=13 (y-block) gives a different/mismatched value; using j=34 reproduces
   the exact Phase97 n63 Decimal value to 80 digits.  The x-block value distribution is
   `P^{(s,t)}(x13=v) = sum_w P_t(y10=w) P^{D21((s+w)t*)}_{13}(v)`, which we verified explicitly
   on small two-level codes (script 07) and which matches the audited Phase97 n24/n63 values.

## Method (self-contained, no shared lib94/95/96 imports)

- `scripts/w3_lib.py`: pinned K21, own MITM coset enumeration, own Decimal pi/cos/u, own Decimal
  trie DP for R_phi (copies no legacy code; only numpy + stdlib decimal).
- `scripts/01_coset_stats.py`: MITM enumeration of all seven cosets `c*t*`, `c=0..6`
  (sizes 7721, 7517, 8123, 7972, 7972, 8123, 7517; all rows checked against `K21 y = c*t* mod7`).
  Builds exact integer **Q(u) coefficient tables**: `cw_c[w]`, joint `T_c[w,a,b]` of coordinates
  (10,13) values, per-coordinate nonzero `nz_c[k,a,b]`, `nzk_c[k]`.  `outputs/n21_cosets_stats.npz`.
- `scripts/02_rphi_dec_check.py` + `scripts/03_n63_exact.py`: Decimal trie R_phi for n21 cosets
  `0,t*,2t*,3t*` (and negation symmetry for `-`); reproduces the audited 330-digit Phase97 cache
  values for `0` and `±t*` to 123/124 digits (all digits emitted at precision 100) and resolves
  `delta21=R21(0)-R21(t*)=0.00059533625990383919424988673576695596624062731074385...`.
  All probabilities are exact ratios of integer Q(u) polynomials evaluated in 90-digit Decimal.
- **Nested recurrence (verified):**
  `R_new(tA,tB) = R_B(tB) + sum_{v in {-1,0,1}} P_{tB}(y_j=v) R_A(tA + v*t_A_low)`.
  `scripts/04_nested_recurrence_verify.py` enumerates explicit D sets for n24 = F2(n21,n3,j=0)
  (rows up to 31k) and finds direct R_phi vs formula difference `0` to 60 printed digits and
  all 24 coordinate marginals equal to 50 digits for 7 cosets, including exact n24 zero-coset
  match to the Phase95 record to 50 digits.  `scripts/07_compose_verify.py` enumerates a
  two-level small code (A=n9,B=n3 then B'=this code, functional on B' x-block coordinate 8);
  direct vs composed R_phi difference `0` to 45 digits and all 21 marginals equal to 40 digits
  in 4 cases.  This validates the x-block composition used for n63.
- **Global minimization for n63:**
  - `R42(s,t) = R21(t) + sum_w P_t(y10=w) R21(s+w t*)`; accurate to 80 digits against the
    audited Phase98 values (`R42(0,0)` and `R42_min`, `argmin (s,t)=(0,±1)`).
  - `R63(tA,s,t) = R42(s,t) + sum_v Px13(s,t;v) R21(tA+v t*)` for `(tA,s,t) in F7^3` (343 values).
    Exact minimum at `(0,0,±1)`; only these two below `R63(0)`.
  - Off-span exclusion: for any n21 syndrome not in `{0,±t*}`, Phase95/97/98 full audited spectrum
    gives `R21 >= R0 + loss_min`, `loss_min = 0.05588606702367638` (stored float array; exact
    `loss_min - 2*delta21 = 0.05469539450387414 > 0`).  If `t` (n42 inner syndrome) is not in span(t*),
    `R63 >= 3R0 + loss_min - 2*delta21 > R63(0)`; if `s` or `tA` is off-span the same bound applies
    because all three R21 arguments are then high.  Inside span, all 7^3 triples were enumerated.
    Hence the minimum over all `7^21` n63 cosets is exactly `R63_min` above (given the audited
    stored high-coset spectrum).

## H63 map / effective p / multi-coset bounds (script 05)

- `scripts/05_maps_bounds.py` recomputes exact threshold constants:
  - `p*_21 = (R21(0)-21*gamma21)/delta21` to all 80 digits, so any factor using the n21 drop
    must have effective low-coset probability **strictly > p*** to beat gamma21; the H map
    fixed point is exactly p*, so single-coset H iteration stays at gamma21.
  - For n63: `p_req = 0.55855022655594067435911318950524577065597...` (p*63−p_req = −0.03250...).
  - Penalty threshold: if a map lands mass `P_bad` on high cosets (loss >= loss_min), then even with
    all remaining mass on the low coset the gain is at most `delta*(1-P_bad)-loss_min*P_bad`;
    beating `delta*p*` requires `P_bad < delta*(1-p*)/(delta+loss_min) = 0.004995645777776628...`
    (using L2 as the smallest in-span high loss: `< 0.003547068606629183...`).
- **Rank >=2 maps (conditional structural bound).**  Let `U:F7^{nB}->F7^7` have rank >=2 and let
  `H* = max_{a != 0, c in F7} P(a.y=c)` for the B coset distribution (prior Phase98 numerical
  rank-1 concentration search gave H* ~ 0.909081 for n21).  For any target `tA`, the low+neutral
  set `{tA-Uy in {0,±t*}}` is contained in an affine line in `F7^7` parallel to span(t*).  If
  `t* in Im(U)` its preimage is one nonzero linear equation `a.y=c`; if not, it meets Im(U) in
  at most one point, i.e. at most one codim>=2 fiber (also inside a hyperplane).  Therefore
  `P(low)+P(neutral) <= H*` and hence `P_bad >= 1-H*`.  The zero-coset gain is then
  `<= delta*H* - loss_min*(1-H*) = -0.00453989644523599... < 0` at H*=0.909081: **no rank>=2 map
  can even keep R_new(0) at R0, let alone beat baseline**, under the H* concentration bound.
  This is a conditional theorem: we did not independently exhaust all `a in F7^21`; our own
  independent random dense tests gave max atom 0.41992, and the sparse coordinate functional
  gives P(y10=0)=0.50315; the .909081 value is taken from Phase98's rank-1 hill climb and should
  be treated as numerically supported, not reproved here.
- **Rank-1 maps on B=n21 coset 0 (independent search).**
  - best single coordinate (zero-shift zero-coset gain): `j=10, c=1`, gain `0.00029579490119080...`
    (equals `delta21 * 0.4968534945908336`).
  - exhaustive 7560 pair functionals `(c1 y_j+c2 y_k)` zero-shift best: `0.0001516615080...`
    (worse than single coordinate).
  - 6000 random dense functionals best zero-shift gain: 0; coordinate ascent from best random
    ends at a functional with shifted gain `delta63` (shifted target coset tA=1); this is the
    trivial row-space functional (e.g. `a=e11+e16` gives `a.y=0` deterministically on
    D21(0)) mapping the zero coset to neutral 0.  It gives `R_new(t*,tB)=R_B(tB)+Rmin` at shifted
    coset `tA=t*` — i.e. just the trivial A-coset drop δ, not a reduction of `R_new(0)` or of the
    effective rate.  With zero shift it gives no gain.
  - Negative controls: random rank-1/2/3/4/7 multi-column maps (full n21 spectrum lookup) gave
    best gains `-0.3498, -0.5477, -0.5816, -0.6455, -0.6800`; structured rank-2 maps
    `t* a^T + e1 b^T` gave best gain `-0.1866`.  Search is not exhaustive over all U; no
    candidate raising effective p above p* was found in these tests or in Phase98/97 searches.

## Validator (script 06)

`scripts/06_validator.py` validates any candidate JSON:
`{name, n, R_zero, R_min, q0[], qt[], claimed:{pstar,gamma,improved,required_p}}`.
It recomputes `p* = max_k q0_k/(1-(qt_k-q0_k))`, checks `H(p*)=p*` residual, recomputes
`gamma=(R_zero-delta*p*)/n`, compares to exact gamma21, checks required p, and for names
`n21,n42,n63` checks the exact R values and q vectors from `outputs/03_n63_exact.json`.
- Self-test (`outputs/06_validator_selftest.json/.log`): n21, n42, n63 all **PASS**; a forged
  n63 candidate claiming `p*=0.56` and `improved=true` is **rejected** (`pstar_claim_ok=false`,
  PASS=false); SELFTEST PASS.  Example CLI: `... 06_validator.py --candidate my_candidate.json`.

## Caveats / open items

- Recurrence-only parameters; corridor and Theta(C7) unchanged; EOH out of scope.
- The off-span exclusion uses the audited Phase95/97/98 stored n21 full spectrum only for the
  high-coset lower bound `loss_min` (float table); all in-span values are exact Decimal.  The
  margin `0.0547` is much larger than any float/table uncertainty (~1e-12).
- Rank>=2 no-gain bound is conditional on the numerical `H*` concentration value from Phase98;
  rank-1 searches are heuristic (exhaustive only for singles/pairs on B=n21 coset0); no global
  theorem over all linear/multi-column maps is claimed.
- The ideal n63 rate is not achievable with the current fixed point; raising p beyond p*63
  (needed p>0.55855) would require a new mechanism not found here.

## Files

- `scripts/`: `w3_lib.py`, `00_probe.py`, `01_coset_stats.py`, `02_rphi_dec_check.py`,
  `03_n63_exact.py`, `04_nested_recurrence_verify.py`, `05_maps_bounds.py`,
  `06_validator.py`, `07_compose_verify.py`.
- `outputs/`: `n21_cosets_stats.npz`, `01_coset_stats.json`, `02_rphi_dec.json`,
  `03_n63_exact.json`, `03_n63_exact.log`, `04_nested_recurrence_verify.json`,
  `05_maps_bounds.json`, `06_validator_selftest.json`, `06_validator_selftest.log`,
  `07_compose_verify.json`, `07_compose_verify.log`.
- `submission.json`, `submission.md` (this README).
