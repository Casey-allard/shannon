# c7-e-w5 Phase99 submission

**PASS 55/55 checks — corrected n63new structured coset min verified; no rate below γ21; recurrence-only audit.**

- **n63 construction:** `n63new = F2(A=n21, B=n42new, j=34)` where coordinate 34 of the 42-vector is n42's **x-block** coordinate 13. Exact formula: `R42(s,t)=R21(t)+Σ_w q10_w(t)R21(s+w t*)`; `P_{s,t}(x0_13=v)=Σ_w q10_w(t)P13_{s+w t*}(v)`; `R63(tA,s,t)=R42(s,t)+Σ_v P_{s,t}(x0_13=v)R21(tA+v t*)`. The preliminary z-block j=13 value `2.8401199533869406` is **not** the record; x-block gives the exact Phase97 record.
- **Exact values (our trie85 reproduced to ≥80 digits; matches w1 150-digit/w2/w3 90-digit):**
  - `R63(0)=2.840086430179001913150929902594562010882634432405082445014439085398930739861532201201848954060943990128551669766057854793...`
  - `R63_min=2.839491093919098073956680015858795054916393805094338594569099895688926636575032867333445238744487816526164684058408659597...` at `(tA=0,s=0,t=+t*)` and `(-t*)` (two ties).
  - `δ63=δ21=0.0005953362599038391942498867357669559662406273107438504453391897100041032864993338684037153164561736023869857...`
  - Brute sum lower bound `R42min+R21min=2.839206963083360087798...`, not attained; brief/lead float `2.839206963085572` is high by `2.21e-12`.
  - `p*63=p*21=0.5260475418008435153238273859896598040768669968576175172599212397134607949558...` exactly in Q(u) (active coord 13 same marginals); `λ21=λ63=.113332609257163180893371554...`; `γ21=.045075458809145327895062104727...`; `γ63=.0450757659524275331819548285398497764905022865084551765074392664... > γ21` by `3.0714328220528689272381258209578e-7`. Ideal `R63_min/63=.045071287205065048792963174854901508808196727...<γ21`, but effective at actual p* >γ21; requires `p≥.5585502265559406743591131895052457706559727736078...>p*`.
- **Global-min proof:** full n21 spectrum only ±t* below R0; `R63≥R(t)+2Rt` restricts t to {0,±t*}; t=0 gives R63(0); ±t* minimized exhaustively over 7×7 line pairs `s,tA∈span(t*)`; off-line excluded by `loss_min=.05588606702368182` bounds 2.895>candidate.
- **Tie alternatives:** w2 exact `n63_tie` and `n42_j13` have ideal rate <γ21 but effective rate **exactly γ21** at p*, not below; strict improvement requires p>p* (no map found). w2 z-block j13 alt effective rate `.0450757346865240...` also >γ21.
- **Rank/D/hit:** explicit K21 rank7, K42 rank14, K63 rank21=n/3; K21 hitting exhaustive over all 823,542 nonzero messages; K42/K63 structural induction + 20k spotchecks each; `D21=7721, Dt=7517, D42=58,460,833, D63=443,581,757,513` exact matching Phase96.
- **Maps:** w1 exhaustive rank1 (≤4 ambient coords, 14.86M FFT evals) max realized gain equals coordinate baseline `.0002957949011908`; all reported pmax63≤`.5256725653<p*`; random dense/hillclimb negative. w2/w3 negative. Search evidence only, not global proof over rank≥2/multi-column.
- **Corrections/flags:** w2 `outputs/02_n63_min.json` is stale wrong z-block and must not be cited as record (use `03_n63_xblock/04_scan_j`); w2 08 pstar differs at `1.1e-102` from 102-digit token truncation; brief sum-lower-bound float high by `2.21e-12`. At audit snapshot w1/w2/w3 README/submission docs were not yet present; lead should re-poll.
- **Caveats:** recurrence-only; not Theta(C7); corridor unchanged; EOH out of scope; full n21 stored spectrum not re-enumerated (validated by MITM/Decimal at 0,±t* + Phase98 spotchecks); general map negative evidence not proof.

Files: `README.md`, `submission.json`, `submission.md`, `scripts/01..04` (+ audited helpers), `outputs/` logs, NPZ marginals, `ptc_p99_*.json`, `ptc_p99_final_summary.json`.
