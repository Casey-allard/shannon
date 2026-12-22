# c7-e-w5 — Phase99 independent PTC audit (p99-w5)

**Verdict: PASS 55/55 declared checks** (plus n21 marginal validation on 5 cosets, max abs error 1.1e-16). The corrected n63new structured coset result is verified: actual minimum `R63_min = 2.839491093919098073956680015858795054916393805094338594569099895688926636575032867...` at syndrome `(t_A=0, s=0, t=±t*)`, `δ63=δ21`, and **n63 as outer A gives no rate below γ21** (`γ63 > γ21` at the actual fixed point). No verified Phase99 rate strictly below γ21; recurrence-only, corridor unchanged.

## Why the preliminary R63(0) was wrong
n63new is `F2(A=n21, B=n42new, j=34)`: coordinate **34 of the 42-vector** is the n42 **x-block** coordinate 13 (U[:,34]=-t*). For n42 coset `(s,t)` (s=A0 target, t=B0 target), codeword `(y0,x0)` has `y0∈C21(t)`, `x0∈C21(s+y0_10 t*)`; hence
- `R42(s,t) = R21(t) + Σ_w q10_w(t) R21(s+w t*)`;
- `P_{s,t}(x0_13=v) = Σ_w q10_w(t) P13_{s+w t*}(v)` (hitting Z-constancy, no extra tilt);
- `R63(t_A,s,t) = R42(s,t) + Σ_v P_{s,t}(x0_13=v) R21(t_A+v t*)`.

The preliminary value `2.8401199533869406` came from using z-block coordinate 13 with the untitled n42 y-marginal; it is not the record. The x-block formula gives `R63(0)=2.840086430178984` (float; exact below), matching the Phase97 exact n63 record. **w2 `outputs/02_n63_min.json` is stale/wrong for the record; use `03_n63_xblock.json`/`04_scan_j.json`.**

## Exact results (independent Decimal 85 digits + verified against w1 150-digit/w3 90-digit)
- `R63(0) = 2.840086430179001913150929902594562010882634432405082445014439085398930739861532201201848954060943990128551669766057854793...` (matches Phase97 record; our trie85 difference -6.6e-82).
- `R63_min = 2.839491093919098073956680015858795054916393805094338594569099895688926636575032867333445238744487816526164684058408659597...` (two ties: t=+t* and -t*; s=0,tA=0).
- `δ63 = R63(0)−R63_min = δ21 = 0.0005953362599038391942498867357669559662406273107438504453391897100041032864993338684037153164561736023869857...` exactly in Decimal (80+ digits).
- Exact brute sum lower bound `R42min+R21min = 1.8929044891751447185086...+0.9463024739082153692898... = 2.839206963083360087798...`; the brief/lead float `2.839206963085572` is high by `2.21e-12` (immaterial; bound not attained).
- `p*63 = p*21 = 0.526047541800843515323827385989659804076866996857617517259921239713460794955809936041061796097741786121214399...` exactly in Q(u) (active coordinate 13 of the n63 y0 block is the n21 coset coordinate-13 marginal); `λ21=λ63=0.11333260925716318089337155428306484659...`.
- `γ21 = 0.045075458809145327895062104727267680710067109733613033441707377...`;
  `γ63 = 0.0450757659524275331819548285398497764905022865084551765074392664158375814547759130109445...` (`γ63−γ21 = 3.0714328220528689272381258209578e-7 > 0`).
- Ideal `R63_min/63 = 0.045071287205065048792963174854901508808196727... < γ21`, **but effective at actual p* is above**; beating γ21 requires `p ≥ 0.5585502265559406743591131895052457706559727736078... > p*`.
- Alternative tie constructions (`n63_tie` and `n42_j13` in w2 `08_exact_decimal.json`) have ideal rate below γ21 but effective rate **exactly γ21** at p*=p*21, not below; beating requires strict `p>p*`. The record n63 itself is strictly worse at p*; w2 z-block j13 alt effective `.0450757346865240...` is also >γ21.

## Global-min proof / lower bound
Full n21 spectrum has only ±t* below R0 (`δ21=.0005953362599`, `loss_min=.05588606702368182`). Since `R63 ≥ R(t)+2 Rt` and `R(t)≥R0` for all t≠±t*, only t∈{0,±t*} can attain ≤ candidate; t=0 gives `R63(0)>R63_min`; t=±t* is minimized exhaustively over the 7×7 line pairs `s=c_s t*`, `t_A=c_A t*` (off-line offsets add ≥loss_min, bounds 2.895>candidate). Min is at `cs=0,ca=0` with value `R63_min`. Thus `R63_min` is the actual structured coset min over all `F7^21` targets, not merely the brute sum lower bound.

## Exact recurrence/Q, rank/D/hit
- `Z` triples constant over all line cosets c=0..6; exact Q(u) (`u^3=2u^2+u-1`) p*, λ, γ21 match Phase97 audited constants to ≥80 digits; our Decimal `R_phi(0)`, `R_phi(±t*)` match Phase97 cache, w1 04 and w3 02/03.
- Explicit `K21(7×21)` rank 7, `K42(14×42)` rank 14, `K63(21×63)` rank 21=n/3, with `U42[:,10]=-t*`, `U63[:,34]=-t*`.
- Hitting: K21 exhaustive over all 823,542 nonzero messages (every row has a 3/4 coordinate); K42/K63 by structural induction plus 20,000 random spotchecks each, zero failures.
- D sizes exact: `D21=7721`, `Dt=7517`, `D42=58,460,833`, `D63=443,581,757,513` (matches Phase96 `443581757513`), computed by exact integer recurrence.

## Multi-coset/multi-column maps
Negative search evidence only (not a global proof):
- w1 `05_general_search.json` exhaustive rank1 functionals supported on ≤4 ambient coordinates on B=n21 zero coset: 210+1330+5985 subsets, 10,080+454,860+14,364,000 FFT evals; max realized gain equals coordinate baseline `.0002957949011908`; every reported pmax63 ≤ `.5256725653 < p*`; random dense/hillclimb reach baseline only.
- w1 final also gives a conditional gain-budget argument: for any coset distribution, `E ≥ R0 − δA + cB` (A=mass(±t*), B=mass(other nonzero)); beating baseline requires `B < 0.00499564578` (n21) / `0.00504780925` (n63). For rank≥2 linear maps with image containing t*, a functional β vanishing on t* has bad mass `≥Pr(β·y≠0)`; searched max `Pr(β·y=0)=0.90908101997354` (support≤4 exhaustive + random dense/hill on d_eff=13), outside mass `.09091898 ≫ Bmax`, so no such searched linear map beats baseline. **The hyperplane max is search-based, not a formal all-β certificate**; nonlinear/constant maps are not linear F2 constructions. No proof over every conceivable map.
- w2 `04_scan_j` over all 42 coordinates: j=34 is unique minimum R0 (record); alternatives effective rate >γ21 at p*.
- Phase98/99 w2/w3 rank1/sparse-pair/ILS/rank2 bounds all negative; no map found with effective p > p*.

## Peer snapshot / corrections
- w1 `02_n63_corrected`, `03_q_and_rate`, `04_exact_decimal`, `05_general_search`: consistent; w1 q63 vectors independently reproduced (`maxdiff 5.6e-16`).
- w2 `03_n63_xblock`, `04_scan_j`, `08_exact_decimal`: consistent; **stale `02_n63_min.json` wrong z-block R63_0 flagged**; w2 08 pstar token differs from exact by `1.1e-102` (102-digit token truncation, immaterial).
- w3 `02_rphi_dec`, `03_n63_exact`: consistent to printed 80 digits; argmins t=1,6 match.
- At final w5 poll w1 README/submission(.json/.md) present and consistent; w2/w3 final README/submission docs still absent at snapshot; lead should re-poll w2/w3 docs before root finalization.

## Caveats
Recurrence-only, not Theta(C7); corridor unchanged; EOH out of scope. Full n21 stored spectrum not re-enumerated here (Phase98 w5 MITM spotchecks + our exact MITM/Decimal at 0,±t* validate). General rank≥2/multi-column map non-improvement is search evidence (w1 gain-budget + searched hyperplane gap; hyperplane max not formally exhaustive over all β), not a proof over all nonlinear maps.

## Files
- `scripts/01_n21_marginals.py` — syndrome-domain convolution for all 7^7 n21 cosets, joint (y10,y13) marginals; validation vs MITM.
- `scripts/02_n63_structured_audit.py` — structured R63 min/bounds, q63 reproduction, rate claims.
- `scripts/03_exact_decimal_rank_audit.py` — exact Decimal/Q(u), rank/D/hit, exact R63 and γ63.
- `scripts/04_peer_outputs_audit.py` — w1/w2/w3 output poll/audit.
- `scripts/audit_lib.py`, `scripts/lib94_copy.py` — audited/decimal helpers + pinned K21/N21 engine (copied from prior read-only audit code).
- `outputs/` — logs, `n21_joint_marginals_10_13.npz`, `ptc_p99_*.json`, `ptc_p99_final_summary.json`.
