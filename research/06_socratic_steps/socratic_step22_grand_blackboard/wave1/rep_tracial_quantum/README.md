# Wave 1 — seat rep_tracial_quantum (H22-repTQ)

**Task:** task-20 · **Seat:** rep-tracial-quantum · **Date:** 2026-12-16 · **Anchor:** 110162c
**Dir:** `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/`
**Round-1 independence:** no other Wave-1 seat directory was read.

## 0. Headline

- **Reconstructed** the Stage-29 degree-3 tracial SDP `Tracial_NC` from its written definition
  (its code does not survive in the repo) and validated the reconstruction at n=1,2 [Numerical]:
  `3.0000000053` (n=1) and **`10.30136962`** (n=2, Clarabel `optimal`, max|Im|=0); the `M>=0`
  variant gives `10.26028277` (published `10.26028283`).
- **Correction [Numerical]:** the quoted `Tracial_NC(C7^2)=10.30141420` (Stage-29 headline;
  BEAT1 printed `10.30143432`) is **not reproducible**; the faithful A3-Hermitian optimum equals
  the independent `S3_signed` figure `10.30136955`. n=2 root `3.2095747` (not `3.209582`),
  Aitken moves 3.312575 -> 3.312586. No qualitative consequence.
- **`Tracial_NC(C7^4)` was NOT computed** (honest miss). Delivered instead: the validated n<=2
  engine; the exact **B4/Wedderburn reduction** of the n=4 SDP (20 irreps, max block 60,
  75 blocks per matrix, svec dimension 103,297 vs 5.58M raw, 54x); the trivial bracket
  `108 <= Tracial_NC(C7^4) <= 121.1522`, `L_NC in [3.278639, 3.317667]`.
- Not reached: wreath decomposition of the level-3 moment matrix, a new quantum point,
  char-7 7-integrality. No new quantum candidate (Step-21 screen: all theta_alpha >= vartheta).
- No background jobs left running (Sec. 8).

## 1. Hypothesis Cards

### H22-repTQ-1 — Tracial n=4 via B4-Wedderburn   State: raised (first test partial)
Claim (exact, one sentence): Tracial_NC(C7^4), the optimum of the bordered degree-3 tracial
moment SDP, is the missing datum of the tracial sequence; if L_NC := lim_n Tracial_NC(C7^n)^(1/n)
is < vartheta_7 then Theta(C7) <= L_NC < vartheta_7.
Type: exact computation / tracial spectral-point candidate.
Assumption broken: "the degree-3 tracial relaxation is a finite-n (n<=3) artefact; its asymptotic
limit cannot be evaluated because the constraint is strong-product-supermultiplicative".
Nearest prior: S29_A_TRACIAL_SPECTRUM.md Sec 1.3 (Thm S29-A1.3: roots 3.000000, 3.209582,
3.278639; Aitken 3.312577); STEP21_SYNTHESIS Sec 2 Bridge D (S2); spectral_synth/README.md L131-145.
Why not sealed: fixed-level Tracial-NPA_k is strong-product-supermultiplicative (S29-A1.5) --
that forbids tensoring a fixed-n certificate, not the n->inf limit of the level-3 sequence.
The tracial asymptotic point is left open (Stage-29 Open Lemma S29-Tracial-Mult).
Path to Theta(C7): alpha(C7^n) <= Tracial_NC(C7^n) for all n => Theta(C7) <= L_NC;
if L_NC < vartheta_7 then Theta(C7) < vartheta_7. (If L_NC = vartheta_7, the datum is silent.)
First test: compute Tracial_NC(C7^4) with the B4-Wedderburn reduction (2401 vertices; 2321x2321
anchored matrix; 2402x2402 complement block). Success: root_4 < 3.3126 (Aitken line) or at
least < vartheta; kill: root_4 >= Aitken and rising toward vartheta.
Calibration: W32.3 n/a (not a Delta(G) spectral point; no complement-sacrifice inequality);
G1 C5: Tracial_NC(C5^2) must equal 5.000000 (Stage 29: 5.000000014; not re-run here);
G27: Tracial_NC(G27) <= 7 (Stage 30 quoted Tracial_NC(H27)=47/7=6.714; not re-run here); G0 n/a.
Result / evidence: n=1,2 validation + exact n=4 reduction design; n=4 value still missing.
Bracket: 108 (= alpha(C7^4), quoted from Stage 29) <= Tracial_NC(C7^4) <= 121.1522 (=vartheta_7^4);
L_NC in [3.278639, 3.317667]. [Numerical bracket; nothing here proves a limit < vartheta.]
What would make me abandon it: a computed root_4 >= 3.3126 with the sequence still rising
(and no smaller-n anomaly), or a proof that L_NC = vartheta_7.

### H22-repTQ-2 — n=2 tracial value: 10.30141420 is solver noise   State: tested -> refuted [Numerical]
Claim: the Stage-29 headline Tracial_NC(C7^2)=10.30141420 is unattainable by the stated
A3-Hermitian degree-3 SDP; the true optimum is 10.30136962 (= the independent S3_signed value).
Type: exact computation / calibration correction.
Assumption broken: "a reported optimal Clarabel value is exact at the 1e-5 level".
Nearest prior: BEAT1 table 10.30143432; BEAT2 10.30141420; S29 receipt 10.30239589
(optimal_inaccurate); S3_signed 10.30136955.
Why not sealed: n/a (bookkeeping). Path to Theta(C7): moves the n=2 step of the Aitken sequence
by 7e-6 only (3.312575 -> 3.312586); no qualitative change.
First test: rebuild the SDP from the written definition and solve with Clarabel 0.11.1 in
complex Hermitian form (M 41x41, complement block 50x50): base 10.30136962 [optimal, max|Im|=0];
+2-point moment PSD 10.30136969 (no change); +M>=0 -> 10.26028277 (published 10.26028283,
6e-8 match); drop zero entries (x`y) -> 10.74876 (invalid); drop cyclic A3 -> 10.47255 (invalid).
Result: as above. Verdict [Numerical]: n=2 tracial value 10.3013696 +- 1e-7, 4.3e-6 relative
below the headline; no qualitative change.
Calibration: W32.3 n/a; G1/G27 not re-run.

## 2. The reconstructed Tracial_NC SDP (exact; reproduce from here)

Graph C7^{boxtimes n}: V=Z7^n (N=7^n), adjacency d in {-1,0,1}^n \ {0};
A = non-neighbours of 0, |A| = 7^n - (3^n-1) (n=2: 41; n=3: 317; n=4: 2321).
Variables: rho1 in R; rho2: V -> R with rho2(0)=rho1, rho2(-d)=rho2(d),
rho2(d)=0 for d in {-1,0,1}^n\{0}, rho2(d) >= 0; M in C^{A x A} Hermitian.
Constraints:
  (i)   M >= 0 (anchored 3-point moment matrix M(x,y)=tau(P_0 P_x P_y));
  (ii)  cyclic A3: M(x,y)=M(y-x,-x) when y-x in A; M(x,y)=0 if x`y;
        boundary M(0,y)=M(x,x)=rho2(x);
  (iii) bordered complement block
        L = [[1-rho1, (rho1*1-rho2)^T], [rho1*1-rho2, R2-M]] >= 0,
        R2(x,y)=rho2(x-y), M expanded by zeros to V x V (size 1+N).
Objective: max N*rho1.
The solver optimum has max|Im M| = 0; with cyclic A3 + Hermitian this is S3-symmetric, so the
A3-complex and S3-real models coincide (10.30136962 vs 10.30136955). "Class_M>=0" = add M>=0
entrywise. Scripts: verify_small.py (real S3 model), verify_cyclic.py (complex A3 model),
verify_variants.py (ablations).

## 3. First-test numbers (Clarabel 0.11.1, CPU; 8 threads for the final runs)

| object | our value | published |
|---|---:|---:|
| n=1 Tracial_NC | 3.000000005 | 3.00000000 |
| n=2 Tracial_NC (A3 complex) | 10.30136962 | 10.30141420 (BEAT2/S29) / 10.30143432 (BEAT1) |
| n=2 class M>=0 | 10.26028277 | 10.26028283 |
| n=2 S3_signed | 10.30136962 | 10.30136955 / 10.30136976 |
| n=3 Tracial_NC | not computed | 35.24365683 (root 3.27863906) |
| n=3 class M>=0 | not computed | 35.12730744 |

Ablations at n=2 (complex A3 model): base 10.30136962 [optimal];
+2-point moment PSD 10.30136969 [optimal, no change]; +M>=0 10.26028277 [optimal];
drop x`y zero entries 10.74876 [optimal_inaccurate]; drop cyclic A3 10.47255
[optimal_inaccurate]; drop both 11.00691587 [optimal_inaccurate] = vartheta_7^2.
Two-point PSD adds nothing; the zero entries and cyclic A3 are both essential.

## 4. B4-Wedderburn reduction of the n=4 SDP (exact design deliverable)

B4 = (Z2)^4 sdp S4 (order 384, 20 irreps; character table from the class algebra in
char_decomp.py: reproduces the Stage-29 n=3 block sizes exactly -- anchored max block 27,
bordered max block 30, as reported there). Permutation-representation multiplicities (d,m)
(d = irrep dimension, m = multiplicity = PSD block size; d copies of each m x m block):
- Anchored M on A (2321): (2,6) (1,14) (2,19) (4,56) (3,15) (6,57) (4,38) (3,42) (4,4)
  (6,18) (3,15) (3,3) (8,32) (6,30) (1,31) (6,35) (1,1) (4,12) (8,58)
  -> 75 PSD blocks (sum d), max m = 58, svec dimension 49,597.
- Bordered L on {0} u V (2402): (2,6) (1,15) (2,20) (4,60) (3,15) (6,60) (4,40) (3,45)
  (4,4) (6,18) (3,15) (3,3) (8,32) (6,30) (1,36) (6,36) (1,1) (4,12) (8,60)
  -> 75 PSD blocks, max m = 60, svec dimension 53,700.
Total blocked svec dimension 103,297 vs raw 5,580,684 -> 54.0x reduction.
n=3 validation of the same character pipeline: B3 (10 irreps), anchored blocks max 27
(svec 3,209), bordered max 30 (svec 3,810); 7,019 vs raw 109,399 (15.6x), matching the
published Stage-29 max_blk = 27/30.

## 5. Calibration status

- W32.3: n/a -- Tracial_NC is a degree-3 tracial moment SDP optimum, not a multiplicative
  Delta(G) spectral point; no complement-sacrifice inequality is claimed. If L_NC < vartheta,
  a window point follows only by the abstract duality argument, not constructed here.
- G1 C5: Stage-29 has Tracial_NC(C5^2)=5.000000014, Class_M>=0=5.0000000069; our engine was
  run only on C7^n in Round 1 (C5 not re-run) -- flagged as untested here.
- G27: Stage-30 quoted Tracial_NC(H27)=47/7=6.7143 <= 7 (unverified here).
- G0/A38: not applicable (deterministic SDP, no search null).
- Internal checks: n=1 exact 3.0; n=2 M>=0 matches published to 6e-8; B3 block sizes match
  published max_blk 27/30; ablated models produce invalid but sensible higher values.

## 6. Novelty vs prior

- archive_search "Tracial_NC" (8 hits): Stage29 Thm S29-A1.3 (n=1,2,3), spectral_synth S2,
  Step16 Anchored1.5. No prior n=4 value. This seat: (a) independent reconstruction of the
  Tracial_NC SDP (code absent from repo) validated at n=1,2; (b) first exact B4-Wedderburn
  block structure for the n=4 SDP; (c) correction of the n=2 headline value.
- No new quantum point: Step-21 screen already gave theta_alpha >= vartheta for all alpha,
  theta_alpha in [vartheta, alpha*]=[3.3177,3.5]; nothing new added.

## 7. Verdict and next step

- Seat verdict: Tracial n=4 is still the missing datum; this seat did NOT close it.
  What advanced: SDP reconstruction + n=2 correction + exact B4 reduction (the prerequisite
  for the n=4 solve).
- Next step: build an orthonormal B4 isotypic basis (20 irreps; char table in char_decomp.py),
  assemble the block-diagonal SDP of svec dimension 103,297 (75+75 PSD blocks, max 60),
  solve with CLARABEL. First validate B3 at n=3 (blocked svec dim 7,019, 20+20 blocks,
  max 27/30 already matches published): must reproduce 35.24365683. Then n=4 gives root_4
  and the next Aitken point.
- Cost estimate: n=4 blocked SDP `1e5 svec dimension; should fit in wick's 59 GB; untested
  because the Round-1 window ended first.

## 8. Files and job status

- README.md (this file), results_small.json (all numbers above),
  verify_small.py (S3-real model n=1,2), verify_cyclic.py (complex A3 model n=1,2),
  verify_variants.py + verify_variants.log (ablations), char_decomp.py (B3/B4 characters,
  block sizes), orbits_probe.py / orbits_probe2.py (orbit-count scratch; probe2 was killed
  after running `20 min -- it was not needed for any conclusion).
- Running jobs: NONE. All wick processes from this seat were stopped/ended before this README
  was written (last one: verify_variants pid 860367 killed after all 5 lines were logged;
  orbits_probe2 pid 809123/809120 killed, no result used).
