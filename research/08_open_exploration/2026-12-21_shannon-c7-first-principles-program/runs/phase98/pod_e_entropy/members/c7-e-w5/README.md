# c7-e-w5 — Phase98 resume PTC audit (p98r-w5)

**Verdict: PASS 60/60 checks.** Independent audit of the Phase97
baseline rate/records and of the Phase98 candidate/new-rate outputs produced by
pod-E peers w1/w2/w3 at audit time. **No Phase98 recurrence rate below
gamma21=.045075458809145327895... was verified**; all peer candidates are
negative or ideal-only (n42).

## Files
- `resume_scripts/01_phase97_audit.py` — reruns member's own Phase97 w5
  independent DP/recipe/exact-Q(u) audits (redirected to `resume_outputs/`).
- `resume_scripts/02_phase97_300digit_records.py` — 300-digit replay of all
  3233 w1 recipes; brute hitting/rank of all atom kernels.
- `resume_scripts/03_spectra_audit.py` — independent full spectra n3,n6,n9,n12;
  stored-array summaries + MITM spot checks n15,n18,n21; scalar tables.
- `resume_scripts/04_phase98_candidate_audit.py` — exact Q(u) n42 structured
  coset analysis, w1 func-scan/μ checks.
- `resume_scripts/05_peer_audit.py` — audit of w1/w2/w3 resume outputs.
- `resume_outputs/` logs + JSONs + `ptc_phase98_resume_final_summary.json`.

## Key results (all PASS)
1. **Phase97 fixed point/rates (exact Q(u))**: p*(n21)=p*(n12)=
   .526047541800843515323827385989659804076866996857...; λ21=.113332609257...
   λ12=.137172119833...; γ21=.045075458809145327895062104727..., γ12=
   .046434984543479870008044136651...; exact triples prove equality/contraction.
2. **Phase97 records**: all 3233 lengths n=303..9999 strict lower than both
   additive baselines; recipes exact replay rank=n/3 all, lengths sum n all,
   Rphi agrees with w1 300-digit strings to relative 2.79e-261 (>=260 digits;
   w1 300-digit tail limited), pmax to 2.47e-299; D recursion matches 30/35
   milestone D exactly, remaining 5 are fixed-point coordinate ties giving
   valid records. Independent DP min R/n=.045075492100159216 at n9996, tail
   R(n)=R(n-21)+.9465846349920519... holds for 3233/3233 n>=303.
   Atom ranks=n/3 and brute-force hitting pass for all 7 atoms.
3. **Spectra**: full independent recompute n3,n6,n9,n12 (n9 maxabs 3.6e-15,
   n12 7.6e-15 vs stored); n15,n18,n21 stored arrays agree with w1 summaries
   and MITM spot checks (maxabs <=1.32e-13). n9,n15,n18 no coset below R0;
   n21 only ±t* below R0 (δ21=.0005953362599, loss_min=.0558860670);
   n12 only ±t* below R0 (δ12=.0035518952554); scalar tables c=0..6 match.
4. **Phase98 candidate n42 (A=n21,B=n21,j=10)**: exact Q(u) shows
   q0[10]=qt[10] (triples equal), so R42(0,t*)=R42(0,0)-δ21. Independently
   R42(0,0)=1.8934998254350485577... matches closure record; global minimum
   over the fixed n42 kernel is R42_low=1.8929044891751447185... at
   (s_B=±t*, s_A=0): all 7^7 s_A checked (min at 0); s_B=0 excluded by
   R0+Rmin=1.893200284>Rlow; all other s_B excluded by loss_min. Ideal rate
   .04506915450422296<γ21, **but effective at p* is .04507587262521384>γ21**;
   requires p>=.5552415890>p*=.52604754. NOT an improvement.
5. **Peers**: w2/w3 outputs consistent and negative; w1 corrected μ output
   matches exact n42. **w1 `03_exact_gain.json` improved flag for B=n12 is a
   false positive**: best pivot vector [0,0,0,3,0,5,1] is exactly the original
   coordinate j=10 restriction; its gain equals the true best coordinate gain
   (.0002702162732877), while w1's coordinate baseline omitted original
   coordinate 10. w1 02_func_scan max-pnz values reproduce but full spectral
   loss is positive (high cosets ±2,±3), so pnz is not gain.
6. **Notes**: canonical n6 kernel (lib95) loss_min=.004014777443516637; w5
   p96_lib K6 is a different kernel with same R0/pmax. w1's first float32 μ
   cache had 2.98e-8 normalization error (R42 artifact +2.82e-8) fixed at 09:55.
   No verified Phase98 rate improvement; recurrence-only; corridor unchanged.

## Caveats
- Full n15/n18/n21 arrays were not re-enumerated (stored Phase95 arrays + MITM
  spot checks + n12/n9 full recomputation validate the pipeline).
- Peer docs/README may still be in flux; audited snapshot files are listed in
  `resume_outputs/ptc_phase98_peer_audit.json`.
