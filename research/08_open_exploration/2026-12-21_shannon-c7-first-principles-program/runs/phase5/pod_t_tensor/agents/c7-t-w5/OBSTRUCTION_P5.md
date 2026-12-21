# Phase-5 obstruction theory, lower bounds and audit (w5, `c7-t-w5`)

**Scope.** Pod T Phase 5 (task-76).  Exact/rational results unless marked `[numerical]`.
Evidence in this directory:
- `scripts/audit_w2_all_phase5.py` → `outputs/audit_w2_all_phase5.json` / `.log` — exact audit of all 11
  Phase-5 w2 certificates.
- `scripts/exact_audit_E77_17.py` → `outputs/exact_audit_E77_17.json` / `.log` — exact-rational
  Fraction Krawczyk64 audit of w3's E77_17.
- `scripts/audit_w2_phase5.py` → `outputs/audit_w2_phase5_certs.json` — earlier audit of the first 8.
- `scripts/lib_exact.py`.

---

## 1. All-`T` support-size threshold (carried, sharp)

Independent MILP over the 35 coordinate 4-subsets `W`: minimum coordinate-blocking set = **7**
in both P3 (56 offdiag) and F357 (70 offdiag) universes; all 77 families via mode permutations.
Therefore **every sound P3/77 fitting tensor with ≤6 nonzero off-diagonal triples (support ≤13)
is coordinate-sealed: `Q(T)>=4` for all `T` on that support with nonzero diagonal, any field.**
Sharp at 7: O7 blocks all W with 7 triples.

**Extension attempt beyond ≤6 (no proof):** For the 30 P3 size-7 coordinate-blocking supports of
w4, all-ones tensors are mostly block-ansatz certified, but the *same fixed block ansatz* does
not work for arbitrary coefficients: solving `(A⊗A⊗C)T=D4` linearly for C with the all-ones
block partition fails for random coefficients on at least two supports (P3 idx 25, 28; errors
0.9, 0.5).  Random-coefficient tensors on size-7 blocking supports still have numerical D4
solutions (rms ~1e-16) with general maps, so the size threshold is probably not true sharp,
but no all-`T` proof beyond ≤6 was obtained.  The size-14 pure-slice class
`T=Σ_x e_x⊗e_x⊗w_x`, `w_x` supported on `N[x]`, has `rank(W)≥4` over F2 exhaustively (min
rank 4 among all 2^14 matrices) and no counterexample found over F3/F5/F7, so **all-T
`Q(T)>=4` for the size-21 strata (diag+14 offdiag rel(0,±1)) over F2 is rigorous by exhaustive
rank check** (choose 4 independent rows -> D4); a uniform all-field proof of rank(W)≥4 was not
completed.

---

## 2. Audit: all 11 Phase-5 w2 exact certificates verified over Q

From `phase5/pod_t_tensor/agents/c7-t-w2/outputs/all_certificates_phase5.json` and
`phase5_exact_scan.json`, we rebuilt each tensor `T=1` on diagonal + support `O` and verified
the persisted maps exactly over Fractions (`outputs/audit_w2_all_phase5.json`):

**11/11 exact `(A⊗B⊗C)T = D4`** (mode convention: for most A=B block certificates the exact
contraction holds after applying the permutation `[0,2,1]` to maps A,B,C, matching w2's
`mode_pair`; P3rec9 and E77_17 verify literally in the stored order):
`P3rec6, P3rec8, P3rec10, P3rec11, P3rec13, P3rec15` (A=B block partitions),
`E77_2` (A=B block), `coordblock_p3_23_ones` (A=B block), `P3rec9` (partial A=B block),
`E77_7` and `E77_17` (partial A=B block).

Status consequence: **all 7 hard P3 candidates are now exact certified**
(`P3rec6,8,9,10,11,13,15`; plus earlier rec0..5,7,12,14); **hard 77 sealed = E77_2,7,8,9,17,20,30**
(new w2: 2,7; w3 Krawczyk64: 9,20,8,30,17).  **Remaining certificate-less set (9):**
`E77_0, E77_6, E77_10, E77_11, E77_13, E77_16, E77_24, E77_28, F567_O34_allones`.
No Q(T)=3 witness; no Q~<theta; no new H.

---

## 3. Exact-rational audit: E77_17 Krawczyk64 (w3 Phase-5)

`E77_17_rank(7,7,7)_sz32` = `escape77_milp supports[17]`, 32 offdiag, 37 nnz (diag7+32),
ranks `(7,7,7)`, F357 escape-free.
w3 `p5_search.json:krawczyk64_new`: numeric residual 2.158e-13 (best 8.63e-13), maps-only rank
64, radius 1.03201046e-8, binary margin 7.7139266e-9, 64 free / 20 fixed variables, xstar persisted.
**Our independent exact-rational Fraction interval audit** (`outputs/exact_audit_E77_17.json`):
- exact rank of full 64×84 Jacobian at xstar centers mod 1000003 and 1000033: `[64,64]`;
- rational preconditioner Y rank mod both primes `[64,64]`;
- Krawczyk inclusion on **all 64 equations** of the full 64×64 square subsystem at radius
  `1/10^8`: **true**, exact min margin **`7.396319396551111e-09`** (positive).
Verdict **ACCEPT** → `(A⊗B⊗C)T=D4` has a real solution, so **`Q(T)>=4` for E77_17 is
computer-assisted exact** (independent of the w2 exact block certificate). Maps-only rank 64
at the root gives generic `Q>=4` on a Zariski-open dense subset of its 39-dimensional support
stratum.

(Earlier in Phase 4 we independently accepted E77_9 exact margin 9.5567914e-11 and E77_20
9.9893508e-11; PodV/w1 also accepted E77_9,20,8,30 with exact margins.  w3 Phase-5 reports
E77_17 only as new Krawczyk64 pass; no other new rank-64 points.)

---

## 4. Phase-5 audit of w1/w3/w4 and hard-screen status

- **w3 `p5_search.json`** screen of 16 remaining candidates: F567 O34 max numeric maps-only
  rank **58** (best residual 1.75e-16; symmetric ansatz 37–39; w1 `f567quick` max 59); hard P3
  max ranks 51–59; hard E77 max ranks 56–60; coordblock_p3_23_ones max 56; **only E77_17 reached
  rank 64 and Krawczyk64 PASS**. Phase-5 perturbation restarts do not exceed ranks 58–61.
  All other hard candidates remain numeric-only (tiny D4 residuals ~1e-16).
- **w1 `search_remaining`:** numeric diagnostics only; no new exact certificate; its own E77_2
  Krawczyk attempt failed inclusion (negative margin) but E77_2 is already exact by w2's block
  certificate.  w1 exact audits of E77_9/E77_20/E77_17 accepted by PodV.
- **w2 partial-partition scans:** P3rec9, E77_7, E77_17 new exact certs (audited above);
  random extended AB scans kept partial; `all_certificates_phase5.json` remaining list = 9 above.
- **w4 Phase-5 `extend_screen` (running at finalisation) flagged 3 numerical failures**
  (`alg_p3_2_prod_linear` rms 7.94e-6, `alg_p3_2_poly_ijk` rms 3.30e-7,
  `alg_p3_3_prod_linear` rms 1.04e-8, all 7 offdiag on coordinate-blocking supports).
  **Our deeper solves (10 starts, max_nfev 1200) find exact-like D4 solutions for all four
  algebra/algebraic variants tested: idx2 prod_linear 6.6e-17, idx2 poly_ijk 1.1e-15,
  idx3 prod_linear 5.2e-16, idx3 poly_ijk 1.7e-16.**  These flags are shallow-optimization
  false alarms, not evidence of D4 failure or Q=3.
- **w4 `enum_blocking7_escapefree`** is still running at finalisation (no final JSON); no claim
  audited.  Phase-4 accepted w4 facts remain: 420-candidate screen 0 flagged >1e-11, 30+30
  coordinate-blocking supports all ranks (7,7,7), block certs 29/30 P3 & 30/30 77, special
  `coordblock_p3_23_ones` now exact via w2 above, rank-count erratum 10+2=12, Rényi entropies
  fail M1, Koszul LBs border-rank only.
- **F567 O34** remains numeric-only: general maps max numeric rank 58–59, no rank-64 point, no
  Krawczyk/exact certificate; symmetric 37–39.  F357/F367 accepted via repaired 40×40 Krawczyk.

---

## 5. Errata reconciliation / claim status

- w2 Phase-4 "exhaustive A=B block / random general AB no certificate" scan was INVALID (code
  bug, retracted in Phase-4 ledger); Phase-5 exact positive certificates supersede it.
- Original 36×36 O34 Krawczyk withdrawn; repaired 40×40 valid F357/F367 only; F567 numeric.
- w5 containment `im(L_T)⊆im(J)` tangent-only retracted; maps-only rank 64 is the valid
  dominance criterion (Phase-1 full-77 and E77_9/E77_20/E77_17/8/30 strata).
- combined `[δT|maps]` rank 64 not sufficient; PHASE2 wording corrected.
- hard-screen "exact per log" without persisted maps unverified; w2/w3 now persist maps
  (w2 all_certificates_phase5; w3 Krawczyk64 xstar/free/fixed; our audits).
- border-rank/Koszul LBs do not lower-bound subrank/Q~; w4 Phase-2 rank-count slip 10+2=12
  fixed; max-block-ansatz flags false alarms are numerical only.

---

## 6. Rigorous lower bounds after Phase 5 and blocker ML-P5

**Proved / computer-assisted exact:**
- Phase-1 generic `Q>=4` on Zariski-open dense subsets of full 77-support spaces (maps-only
  rank-64 exact witnesses).
- All-`T` `Q>=4` on the 11 Phase-2 coordinate-sealed sparse support strata (incl. all of
  `T_cover` stratum) and on **every support with ≤6 offdiag triples (support ≤13)** (sharp
  threshold; P3 + all 77 families).  All-`T` `Q>=4` on size-21 slice strata over F2 exhaustively.
- Exact `Q(T)>=4` points: 16 Phase-1 exact tensors; O7; O34 F357/F367 (repaired 40×40 Krawczyk);
  E77_9, E77_20, E77_8, E77_30 (Krawczyk64 + PodV exact-rational audits); **E77_17** (our exact
  audit + w2 exact block cert); w2 Phase-5 exact block certs P3rec6,8,10,11,13,15, P3rec9,
  E77_2,7, coordblock_p3_23_ones; coordinate certs P3rec0,1,5,7,12,14 and earlier P3rec2,3,4;
  `T_Q4` has `Q=Q~=4`.
- Generic `Q>=4` on Zariski-open dense subsets of the support strata of the Krawczyk64-sealed
  E77 candidates (maps-only rank 64 at exact roots).

**Open / blocker ML-P5.**  Nine hard candidates lack any exact certificate:
`E77_0, E77_6, E77_10, E77_11, E77_13, E77_16, E77_24, E77_28, F567_O34_allones` (all numeric
D4 residual ≤~1e-11, maps-only ranks 56–61; F567 O34 max 58–59; no rank64).
ML-P5: seal these nine (exact rational D4, certified full-rank Krawczyk/interval real solution,
or structural `Q>=4`), or exhibit a sound `T` with `Q(T)=3` and a spectral point
`H(T)<theta` (equiv. `Q~(T)<theta`).  Sealing all at `Q>=4` would close the entire tensor
spectral-point route at `H>=4>theta`.  No `Q~(T)>=7/2` theorem and no `Q=3`/`Q~<theta`
construction exist; corridor unchanged `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
