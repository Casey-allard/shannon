# Phase-4 obstruction theory, lower bounds and audit (w5, `c7-t-w5`)

**Scope.** Pod T Phase 4 (task-69). All results exact/rational unless marked `[numerical]`.
Evidence files in this directory:
- `outputs/audit_krawczyk64_E77_9.json`, `outputs/audit_krawczyk64.log`,
  `outputs/E77_9_w3reseed_xstar.json` — E77_9 support/rank verification, independent binary64
  Krawczyk reproduction.
- `outputs/exact_audit_E77_9.json` / `.log`, `outputs/E77_20_xstar.json`,
  `outputs/exact_audit_E77_20.json` / `.log` — our exact-rational Fraction interval Krawczyk
  audits of E77_9 and E77_20.
- `outputs/E77_9_numeric_fullrank_point.json` — independently found numeric rank-64 point for
  E77_9 from our earlier search (residual 5.34e-14, smallest singular value 0.0589).
- scripts: `audit_krawczyk64.py`, `exact_audit_E77_9.py`, `audit_E77_20.py`, `lib_exact.py`.

---

## 1. New all-`T` lower bound: support-size threshold via coordinate blocking

For a 4-subset `W⊂{0..6}`, a coordinate-projection certificate for a support `O` exists iff no
triple of `O` has all coordinates in `W` (i.e. `O` does not hit `W`).  If so, for **every**
tensor `T` supported on `diag ∪ O` with nonzero diagonal, `T|_{W^3}` is diagonal nonzero and
coordinate projection onto `W` (one mode row-scaled) gives `D4 <= T`; hence `Q(T)>=4` for ALL
`T` in that support stratum (no genericity, no Krawczyk).

Independently solved by MILP (HiGHS status 0) over the `C(7,4)=35` four-subsets `W`:
- over the 56 P3 off-diagonal triples: **minimum hitting (blocking) set = 7**;
- over the 70 F357 off-diagonal triples: **minimum hitting set = 7** (same explicit example
  works; F367/F567 by mode permutation).

> **Theorem P4-w5-1 (support-size threshold).**  Every sound `P3`- or 77-family fitting tensor
> whose support has at most **6 nonzero off-diagonal triples** (support size `<= 7+6 = 13`) is
> coordinate-sealed: `Q(T) >= 4` for **every** such `T` with nonzero diagonal (over any field).
> More generally any support `O` that fails to meet all 35 four-subsets `W` is all-`T`
> coordinate-sealed.

This extends the Phase-2 11 coordinate-sealed strata with a clean uniform size threshold
(7 is the sharp blocking threshold: O7 blocks all W with 7 triples).
No claim is made for supports with 7 or more off-diagonal triples blocking all W: some have
exact point/block certificates (e.g. O7, E77_9, E77_20) but no all-`T` proof.

Other valid all-`T` classes remain: all 11 Phase-2 coordinate-sealed support strata (including
the whole `T_cover = <4>` 4-clique block-diagonal stratum), and any support with an unblocked W.

---

## 2. Phase-4 certificate audits: E77_9 and E77_20 Krawczyk64 (accepted)

### E77_9 (hard 77 escape, no coordinate/block certificate)
- Support: `escape77_milp.json supports[9]`; **33 off-diagonal triples**; `T_nnz=40`; verified
  all entries in F357, escape-free against 3752 F357 monomial hyperedges; exact all-ones
  Q-ranks `(7,7,7)`.
- Independent numeric reproduction (our seed run): residual `7.688374375771069e-15`,
  maps-only Jacobian numeric rank **64**, smallest singular value `0.0103664` (well-conditioned).
  (Our earlier independent search also found a rank-64 solution, saved in
  `E77_9_numeric_fullrank_point.json`.)
- w3 `p4_krawczyk_general.json` / log: `KRAWCZYK64_PASS_REAL_D4`, radius `1e-10`, min margin
  `9.547096446738124e-11`, free 64 / fixed 20, all 64 equations of the 64×64 square subsystem
  (rank 64 > full row rank 64; the 20 fixed variables are held at the numeric center).
- Our independent binary64 interval reimplementation reproduced the inclusion with the same
  margin `9.547096446738124e-11` (`outputs/audit_krawczyk64_E77_9.json`).
- **Our exact-rational Fraction interval audit** (using the exact binary rationals of xstar,
  w3's free/fixed split, exact `Phi`, exact Jacobian, rational preconditioner `Y` from the
  float inverse rounded to denominator `10^7`, radius `1/10^10`):
  - exact rank of full `J` at xstar centers mod `1000003` and `1000033`: `[64,64]`;
  - rational preconditioner rank mod both primes: `[64,64]`;
  - Krawczyk inclusion on all 64 equations: **true**;
  - exact min margin `9.556791400835072e-11` (positive), `max_K_width_float 3.6e-16`.
  See `outputs/exact_audit_E77_9.json` / `.log`; verdict **ACCEPT**.
  Pod V `c7-v-w1` and w1 exact-rational audits independently accepted the same certificate.
- Therefore `(A⊗B⊗C)T = D4` has a real solution: **`Q(T) >= 4` is computer-assisted exact**
  for E77_9 (previously a hard 77 escape with no coordinate/block certificate).  Since the
  maps-only Jacobian has rank 64 at the numeric center with nonzero minor (and the Krawczyk
  box is tiny), the exact root also has maps-only rank 64; therefore by the valid maps-only
  submersion criterion, **`Q(T)>=4` on a nonempty Zariski-open dense subset of the 40-dimensional
  E77_9 support stratum** (generic on the stratum).

### E77_20 (hard 77 escape, rank `(7,7,6)`, size34)
- Support: `escape77_milp.json supports[20]`; **34 off-diagonal triples**; `T_nnz=41`; exact
  all-ones Q-ranks `(7,7,6)`; escape-free/inclusion-maximal (w4 list, w5 Phase-2 audit all 31).
- Independent numeric reproduction: attempts seed 31→rank59 res 3.81e-14, seed48→rank62 res
  2.10e-16, seed65→**rank64** res `6.261180059822963e-16`; exact rank of full J at xstar
  centers mod two primes `[64,64]`; `Jsel` float condition ~39715; max |G(xstar)| ~1.35e-15.
- w3 Krawczyk64: `KRAWCZYK64_PASS_REAL_D4`, radius `1e-10`, min margin
  `8.956090209732981e-11`.
- **Our exact-rational Fraction audit**: Y rank `[64,64]` mod two primes; inclusion on all 64
  equations **true**; exact min margin **`9.98935078879464e-11`**; verdict **ACCEPT**
  (`outputs/exact_audit_E77_20.json` / `.log`).  w1 independently accepted too.
- Hence **`Q(T) >= 4` computer-assisted exact** for E77_20, and maps-only rank 64 at the exact
  root gives **generic `Q(T)>=4` on a Zariski-open dense subset of the 41-dimensional support
  stratum**.

### Hard-screen status (w3 `p4_screen_all.json`, 34 candidates)
At the time of that screen (before the two Krawczyk64 acceptances), exact `Q>=4` held for 9 P3
candidates: `P3rec0,1` (coordinate W), `P3rec2,3,4` (block `A=B`), `P3rec5,7,12,14`
(coordinate W).  Numeric-only then (25): O34 three, hard P3 `rec6,8,9,10,11,13,15`, and 15 E77.
After Phase-4 repairs:
- O34 F357/F367: accepted computer-assisted exact via Pod-V-audited repaired **40×40**
  Krawczyk (original 36×36 withdrawn); **O34 F567 remains numeric-only** (best general-map
  numeric rank observed 59 in our search; w1 `f567quick.log` max 59 with residual ~1e-15;
  symmetric ansatz rank 37–39; no rank-40 symmetric point; no Krawczyk).
- E77_9, E77_20: accepted exact via Krawczyk64 above.
- Still numeric-only (no exact certificate): hard P3 `rec6,8,9,10,11,13,15`; E77_0,2,6,7,8,10,
  11,13,16,17,24,28,30; O34 F567.  All have numeric D4 residual ≤~1e-11 (mostly 1e-16..1e-14;
  E77_20 screen residual 3.4e-8 but our/w1 re-search reached 6e-16 and rank64) and numeric
  maps-only ranks 51..62; no `Q=3` signal.

---

## 3. Other Phase-4 audits (w1/w2/w4)

- **w2 coordinate screen (complete, 26 hard candidates):** exactly **2** have coordinate
  certificates: `P3rec0` W=[1,3,4,6], `P3rec1` W=[1,3,5,6] (exact contraction verified; maps
  persisted in `w2/outputs/coord_screen_phase4.json`).  Other **24 hard candidates have no
  coordinate W**.  This agrees with w3's `P3rec0/1` coordinate results.  Partial block-ansatz
  scan: P3 rec0,1,2,3,6 no `A=B` ordered-block or random general `(A,B)` cert (not exhaustive
  for remaining candidates); LS residuals tiny (P3 7.2e-16..2.0e-13; 77 tested 1.7e-14..2.9e-11).
- **w4 Phase-4:**
  - `hard_screen.json`: 420 candidate tensors screened for numerical D4 failure; **0 flagged
    >1e-11**; rms min `2.61e-17`, median `4.20e-15`, max `4.54e-12` (diagnostic only).
  - new `coord_blocking_exact.json`: 30 P3 and 30 77 coordinate-blocking supports, all ranks
    `(7,7,7)`, escape-free by construction; block-ansatz all-ones certificates for 29/30 P3 and
    30/30 77 supports.  The single P3 support without block cert (index 23,
    `coordblock_p3_23_ones`, 7 offdiag, ranks `(7,7,7)`, no coordinate cert) has numeric D4
    residual `3.44e-16` — a new hard candidate (no exact certificate here); 77 list all has
    block certs.
  - rank-count erratum fixed: of 60 P3 maximal random-greedy escape supports, 12 drop one rank:
    **10 `(7,6,7)` + 2 `(7,7,6)`** =12, remaining 48 `(7,7,7)`.
  - Rényi entropy probes: entropies increase under the restriction counterexample for Rényi
    orders 2,3,5,∞ (e.g. `2^H`: T `1.2005` → X `1.9973` at order 2) — consistent with
    flattening-entropy failing M1; not a valid monotone functional.
  - Koszul border-rank LBs (mod 2,3,5): reported for special/new supports; lower-bound border
    rank, do NOT lower-bound subrank/Q~ (erratum).
- **w1:** numeric general-map search for F567 O34 reached max rank 59 (our independent search
  also 59); exact-rational audits of E77_9/E77_20 accepted (independently reproduced by us).
  No exact F567 O34 certificate yet.
- **w3 p4_screen_all.json is stale** for E77_9/E77_20 (says exact_Q4 false for them; Krawczyk64
  came later); its exact-P3 statuses and numeric ranks are fine.  Krawczyk64 script audited:
  full 64 equations, 64 selected columns free, 20 fixed, square 64×64, correct interval
  Krawczyk formula; our binary64 reimplementation and exact Fraction audit agree.

---

## 4. Errata reconciliation (Phase-2 → Phase-4)

- Original 36×36 Krawczyk on O34 (w3) withdrawn; repaired 40×40 accepted for F357/F367;
  F567 remains numeric-only (no rank-40 symmetric point).
- w5 containment `im(L_T)⊆im(J)` tangent-only retracted; maps-only rank 64 is the valid
  dominance criterion.  Phase-1 full-77 dominance stands; new: E77_9/E77_20 exact roots have
  maps-only rank 64 (by continuity from numeric nonzero minor) → generic dominance on their
  strata.
- `PHASE2_RESULTS` "combined [L_T|J] rank64" wording invalid (no claim relied on it); removed.
- w3 hard-screen "exact per log" without persisted maps → reported-unverified; Phase-4 now has
  persisted maps/certificates for E77_9/E77_20 and w2 persisted coordinate maps for P3rec0/1.
- w4 rank-count slip corrected (10+2=12); border-rank LBs do not lower-bound subrank.
- O34 status: F357/F367 accepted exact; F567 numeric-only; all other hard candidates remain
  numeric unless listed exact above.  No Q(T)=3 witness; no Q~<theta; no H<theta; no corridor move.

---

## 5. Updated blocker (ML-P4)

> **ML-P4.**  For the remaining sparse escape candidates with no exact `D4<=T` argument —
> O34 F567, hard P3 `rec6,8,9,10,11,13,15`, E77 `0,2,6,7,8,10,11,13,16,17,24,28,30`, w4's
> `coordblock_p3_23_ones`, and other sparse escapes — either exhibit an exact rational
> `D4<=T` certificate, or a certified full-rank (Krawczyk/interval) real solution / structural
> `Q(T)>=4` proof; **or** exhibit a sound tensor with `Q(T)=3` and a spectral point
> `H(T)<theta` (equivalently `Q~(T)<theta`, weaker `<3.5`).

Rigorous lower bounds now: Phase-1 generic full-77 `Q>=4`; all-`T` `Q>=4` on the 11 Phase-2
coordinate-sealed strata; **all-`T` `Q>=4` for every support with ≤6 nonzero off-diagonal
triples (support ≤13)**; exact points for 16 Phase-1 tensors + O34 F357/F367 + E77_9 + E77_20 +
O7 + P3rec0..5,7,12,14; `T_Q4` Q=Q~=4; generic `Q>=4` on Zariski-open dense subsets of the
E77_9 (40-dim) and E77_20 (41-dim) support strata and of full 77 spaces.  Still no
`Q~(T)>=7/2` theorem and no `Q(T)=3` witness.
