# c7-e-w3 — Phase 98 resume: recurrence fixed-point/rate theory, exact Q spectra, rigorous vs search-based negatives

**Member:** `c7-e-w3` (Pod E, Phase 98 resume). **Status:** FINALIZED.
Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All writes are in `resume_scripts/`, `resume_outputs/`, and this member root. Own libraries
(`own_lib.py`, `hit_lib.py`, `lib96.py`, `mitm30_lib.py`) copied from my audited Phase97 work;
read-only inputs: Phase95 w1 saved spectra (`n9,n12,n15,n18,n21`), Phase96 w3 R tokens,
Phase98 peer outputs (w1/w2/w5).

## Results (all recurrence-only; corridor unchanged; no Theta claim)

1. **Exact Q(u) spectra for old n3/n6 (new in Phase98).**
   - n3: 7 cosets; `R(0)=0.1524906629536503240341201809927...`; minimum is R(0) (argmin 0), no sub-baseline coset.
   - n6: 49 cosets; `R(0)=0.2968474043413580240593243258670...`; minimum is R(0) (argmin 0), no sub-baseline coset.
   - Exact algebraic-integer weights: `Z` is constant over all cosets (`Z3 = -1+2u+4u^2`, `Z6 = -47+28u+108u^2` in Q(u), u=1/(2cos(pi/7)), u^3=2u^2+u-1); per-coordinate nonzero
     numerator triples `N_{c,k}` stored for every coset. R computed by own Decimal prefix-trie
     (170 digits). Hitting verified exhaustively (0 bad nonzero words). Thus n3,n6 are rigorously
     excluded as outer F2 factors (R_min/n = .05083/.04947 > gamma21).
2. **Independent exact re-derivation of the old n12/n21 theory (170-digit Decimal).**
   Rebuilt all 7 cosets c*t* of both A from own MITM coset engine, exact Q(u) triples for Z,N_k,
   Decimal q vectors, symmetries c<->-c. Exact results:
   - `R21(0)=0.946897810168119208484079903856647386892...`, `R21(t*)=0.946302473908215369289830017120880430926...`, `delta21=0.000595336259903839...`.
   - `R12(0)=0.559088280289615205663072590188940904293...`, `R12(t*)=0.555536385034178105760125454327290877863...`, `delta12=0.00355189525543710...`.
   - shared fixed point `p*=0.5260475418008435153238273859896598040768669968576...` (n12 and n21 agree to <1e-140; c=1..6 share p*; c=0 threshold is max q0).
   - active slopes `lambda21=0.113332609257163180893371554...`, `lambda12=0.137172119833950295169386067...`.
   - exact rates `gamma21=(R21(0)-delta21 p*)/21=0.04507545880914532789506210472726768071...`,
     `gamma12=0.04643498454347987000804413665103061479...`; matches Phase97 reference.
3. **Recurrence fixed-point/rate theorem (general outer A, rank-1 fixed direction).**
   For outer A and direction w with cyclic coset table R_A(cw), define a_k=q_{A,0}[k],
   b_k=q_{A,w}[k], delta_w=R_A(0)-R_A(w). Then
   `H_{A,w}(p)=max(p, max_k[(1-p)a_k+p b_k])`, and `G_{A,w}(p)<=p` iff
   `p >= p*_{A,w} = max_k a_k/(1-b_k+a_k)` (den>0). If `max_k a_k <= p*` and
   `G(p*)<=p*` (both checked exactly for old A), `p<=p*` is invariant. From p0<p*,
   p_j increases to p* (with the general caveat: if a line with negative slope overshoots p*,
   the iteration freezes at the first iterate above p*; absent here since max q0<p*).
   Telescoping `R_k=R_0+k R_A(0)-delta_w sum_{j<k} p_j` gives
   `R_k/n_k -> gamma_{A,w}=(R_A(0)-delta_w p*)/n_A`. For the old factors every action
   `(A,c)` has per-step increment `R_A(0)-max(delta_c,0)p >= b_c n_A` on p<=p* with
   `min_c b_c = gamma21` attained at A=n21,c=+-1; hence any recurrence word from atoms with
   single-column coordinate F2 (A in {n12,n21}, any c) satisfies `R_phi(n) >= gamma21 n`.
   This is the rigorous closure/optimality theorem for that class (verified 86/86 checks).
4. **Rigorous bounds for alternative outer A / general multi-column maps.**
   (a) *Unconditional closure bound*: any F2 step with outer A (ANY source D_B, ANY U,
   including multi-column/rank>=2) adds `sum_y p_B(y) R_A(-Uy) >= R_A,min := min_t R_A(t)` to R
   and n_A to n. Hence any word built from atoms and outer factors in S has
   `R/n >= min(min_atoms R_i/n_i, min_{A in S} R_A,min/n_A)`. Therefore if
   `R_A,min/n_A >= gamma21`, i.e. `delta_A <= delta*_A := R_A(0)-gamma21 n_A`, outer A can
   **never** appear in a word beating gamma21 regardless of source or multi-column U. This is
   rigorous and source-independent.
   Old factors with full spectra: n3,n6,n9,n12,n15,n18 all have `R_A,min/n_A > gamma21` and are
   rigorously excluded as outer beaters (n12's delta .00355 < delta* .01818; n21 delta
   .0005953 > delta* .00031318 is NOT excluded, as expected since it attains gamma21).
   For new bases the required spectrum drop is `delta_A > delta*_A` equivalently raw drop at
   p* `> delta*_A/p*`: table (R_A(0) from Phase96 verified tokens):
   n24: delta*=0.0174258 (drop>.03313); n30:.0133695(.02541); n33:.0167312(.03181);
   n36:.0113794(.02163); n39:.0088078(.01674); n42:.00033056(.0006283); n45:.0174432(.03316);
   n48:.0220940(.04200); n51:.0133789(.02543); n54:.0166566(.03166); n57:.0113823(.02164);
   n60:.0088098(.01675); n66:.0175968(.03345); n72:.0133800(.02543).
   Full table for all multiples of 3, 24..300, in `resume_outputs/01_theory98.json`.
   (b) *Multi-column mean-LP relaxation*: for any target distribution mu (any U),
   `mean_k \bar q_k = sum_t mu_t qbar_t`, `qbar_t=Ea[t]/n_A`; if a step keeps pmax<=p* then
   contribution `>= L_A(p*):=min{sum mu_t R_A(t): sum mu_t qbar_t<=p*}`. Old A: n12
   L/n=.0462947 (certifies >gamma21), n21 L/n=.0450620 (below gamma21, so relaxation does not
   exclude n21 — expected, it is the optimal factor). For any new A this LP is a cheap
   necessary condition from the spectrum's `Ea` array.
   (c) *Search-based negatives (NOT formal proofs over all maps)*: peer w2 exhaustive rank1
   (n3,n6,n9,n12), sparse pairs (n15,n18,n21), dense ILS and targeted rank>=2 trials all
   negative; w1/w2 report no multi-column gain. Rigorous exclusion over arbitrary nested-
   source multi-column U remains open (matches Phase97 caveat).
5. **Candidate validation (exact rank/D/hit/Decimal) and refutation of w1's "IMPROVED".**
   - w1 `03_exact_gain` flagged a non-coordinate functional `a*=(0,0,0,3,0,5,1)` on projected
     n12 coordinates with gain .0002702162732877 > its coordF .0002691986101371. **Refuted as
     a baseline-evaluation artifact**: exact weighted mass on +-1 cosets for a* and coordinate
     j=10 are identical in Q(u) (`p_{+-1}=0.4538884853585832315815...`, diff 0E-170); exact
     gain `delta21*p=0.0002702162732867974175...`; own exhaustive FFT over all 7^7 rank1
     functionals gives max .0002702162732868 at the same value as the coordinate, margin
     1.8e-17 (float noise); w2 exhaustive agrees (margin 4e-18).
   - First-level candidate `F2(B=n12,A=n21,U=a* x t*)`: n=33, rank=11, exact D size
     `sum_c N_B(a.y=c)|A(c t*)| = 1,158,465`, hitting by structural theorem (for dual
     (alpha,beta), alpha!=0 gives 3/4 in A-block, alpha=0 gives 3/4 in B-block). Exact Decimal
     `R=1.50571587418444761672963682646277992868...` (equals coordinate and known secondary
     n33 token 1.5057158741844476). It is **not** a new record: best n33 is
     1.5042213188876498895..., candidate is larger by 0.00149456. No candidate to propagate;
     Phase97 closure/table N=10000 unchanged.
   - Outer A=n42 (structured coset spectrum, peer w5 result re-derived): `q0[10]=q1[10]`
     exactly (diff 0E-170); `R42(0,0)=2R21(0)-q0[10]delta21 =
     1.8934998254350485577028798961591018...` matches Phase96 token42 to 5e-166; low coset
     drops exactly delta21; effective coordinate rate
     `gamma42=(R42(0,0)-delta21 p*)/42 = 0.04507587262521383892893... > gamma21`; to beat
     gamma21 would require p>=0.555241589010853444... > p*=0.526047541800843515...
     So outer n42 does not improve (within structured/rank1 analysis).
6. **Closure/propagation.** No improved p*, rate, or first-level record exists among the
   checked candidates; therefore no DP extension is triggered and Phase97's N=10000 closure
   and 3233 strict records stand. Any future candidate must be replayed exactly with
   `reclib.py`; the threshold table identifies exactly which outer A can possibly help.

## Files

| path | what |
|---|---|
| `resume_scripts/01_theory98.py` | n3/n6 exact Q spectra; n12/n21 exact q/p*/lambda/gamma; invariance, per-action bounds, alternative-A thresholds, multi-column mean LP; **PASS 86/86** |
| `resume_scripts/02_candidate_validation.py` | own D_n12 mass stats; exhaustive rank1 FFT; referee w1 artifact; exact n33 candidate rank/D/hit/Decimal; n42 structured rate; **PASS 18/18** |
| `resume_scripts/{own_lib,hit_lib,lib96,mitm30_lib,reclib}.py` | own exact libraries (copied from audited Phase97 work) |
| `resume_outputs/01_theory98.{json,log}` | full spectra tables, q vectors, fixed points, thresholds, checks |
| `resume_outputs/02_candidate_validation.{json,log}` | candidate exact data, refutation, n42 rate |
| `submission.json`, `submission.md` | final handoff |

## Honest limitations

Recurrence-only bounds; no global Theta claim. General multi-column/rank>=2 maps on nested
sources are excluded only by search (w1/w2), not by a proof; the unconditional R_min/n bound
and the mean-LP are rigorous but sufficient conditions only (they do not exclude n21 itself).
Structured n42 spectrum analysis relies on w5's exact derivation (ingredients independently
re-derived here). D-size depends on the pmax tie coordinate at saturation (not relevant to the
non-saturated first-level candidate n33).
