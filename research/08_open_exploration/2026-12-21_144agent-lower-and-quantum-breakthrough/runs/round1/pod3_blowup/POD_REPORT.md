# Pod 3 Round-1 report — composition, blow-up and asymptotic lift engine

- **Campaign:** `2026-12-21_144agent-lower-and-quantum-breakthrough`
- **Timeline:** tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3`; shared task `task-24`
- **Pod:** `pod3_blowup` (`runs/round1/pod3_blowup/`)
- **Headcount:** **24** = 1 lead (`lq-pod3`) + 23 direct workers (`lq-p3-w01..w23`), exactly as in `ROSTER.json`; no further agents spawned.
- **Protocol and baseline:** `POD3_PROTOCOL.md`; exact baseline `B = 32588407547461085/10^16 = 3.2588407547461085`; a discrete witness `(d,M)` beats it iff `M*10^(16d) > 32588407547461085^d` (pure integer).
- **Machine-readable report:** `POD_REPORT.json` (member list, statuses, witnesses, hashes, counts).

## Executive result

**No baseline-beating witness was produced in Round 1; no corridor movement is claimed.**
All five campaign seeds `d4 M=108`, `d5 M=367`, `d6 M=1118`, `d7 M=3686`,
`d8 M=12143` were independently re-verified by two exact methods (0 conflicts,
SHA-256 prefixes match `seeds/README.md`). All 148 recorded lift witness/generator
objects across the 23 members are strictly below `B` (**0 baseline-beating**).
Every pure strong-product, automorphism-twist, weighted vertex-blow-up,
torus-circular-goodbox lift of the seeds was either explicitly constructed and
shown below `B`, or killed with an exact falsifier record.

Best certified roots in this pod (all exact integer comparisons against `B`):

| object | d | M | root (display) | relation to B |
|---|---:|---:|---|---|
| best single seed / pure product | 5,10,15,20 | 367, 367²=134689, … | `3.25786596678351595...` | below |
| best **saved materialized** lift | 10 | **134,705** (`w07` Gao binary product; =367²+16) | `3.25790466561505627...` | below (threshold d10 = 135,093) |
| Itty/BPZ `q2` d10 reconstruction (generator/materialized-in-run, sha `f921e642...`) | 10 | 134,753 | `3.25802073729324535...` | below |
| BPZ multi-gadget d500 reconstruction (`w08`) | 500 | 3394053...3489 (257 digits) | `3.25882798592000703...` | below by 1.2769e-5 |
| Tandon Theorem-2 d500 reconstruction (`w09`) | 500 | 3394053...1281 (257 digits) | `3.25883262035326630...` | below by 8.1344e-6 |
| certified baseline `B` | — | — | `3.2588407547461085` | — |

Saved witness files are listed per member in `POD_REPORT.json` (58 materialized
discrete, 29 exact rational torus, 55 compact generators). A pod-internal
verifier `agents/lq-p3-w22/pod3_verify.py` (two independent exact discrete methods,
exact Fraction torus checks, compact-generator factor/block-lemma checks) passed
41/41 selftests and verified 5/5 seeds and 4/4 crosscheck fixtures
(`agents/lq-p3-w22/selftest_output.txt`, `seed_verification.json`,
`crosscheck.json`); the shared campaign verifier passed the seed plus d8 M=11664
product witness (`agents/lq-p3-w18/external_verifier_report.json`). The optional
full `--scan` over all 148 records was stopped at hard-sync finalization; it can
be rerun with `pod3_verify.py --scan --out-dir agents/lq-p3-w22`. Independent
per-member exact verification reports are in each member directory (e.g. w02,
w07, w08, w18, w19, w21).

## Main scientific findings

1. **Exact seeds and thresholds (w01, w17).** `seed_audit.json`, `threshold_table.*`
   verify all five seeds by big-int box/bitset and direct cyclic pairwise methods
   and certify `M_min(d)=floor(B^d)+1` for `d=1..24` in pure integers:
   `d=4..20: 113, 368, 1198, 3904, 12721, 41455, 135093, 440246, 1434689,
   4675422, 15236456, 49653182, 161811813, 527318930, 1718448418, 5600149739,
   18249996200`. Seeds are short of threshold by `5,1,80,218,578` at d=4..8.
2. **Strong-product closure kills all pure products (w02, w18, w23).** The block
   lemma proves Cartesian concatenation is independent with `D=sum d_i`,
   `M=prod M_i`; the rate is a size-weighted geometric mean and never exceeds the
   best factor `367^(1/5) = 3.25786596678... < B`. All 61 nonempty seed multisets
   with `D<=20` and all 201 ordered products (D<=20) were enumerated; 0 beat B.
   Materialized exact witnesses: d8 M=11664, d9 M=39636, d10 M=120744 and
   d10 M=134689 (w02 and w18; exact big-int bitset checks), plus compact
   generators for all best products up to d=20 (and d=26 in w18).
3. **Automorphism vs non-automorphism twists (w03, w23).** `Aut(C7^{⊠d})=D14^d ⋊ S_d`
   twists are isometries (size-neutral); multipliers `a∈{2,3,4,5}` destroy
   independence with explicit conflicting pairs (exhaustive diagonal classification:
   only `{1,6}^d` survive on seeds). Mixed conditional automorphism twists are valid
   (block lemma) but never exceed `|A||B|`; union searches (König bipartite MIS)
   found zero strict increases (w03 d4 2519 unions, d5 501 unions).
4. **Continuous torus ↔ discrete Z7 exactly equivalent (w04, w16, w23).**
   The map `T(x)_i = floor(2 x_i) mod 7` sends every rational torus packing with
   cyclic `L∞>=1` injectively to an independent set in `C7^{⊠d}` of the same size;
   `a→a/2` is an exact isometric section. Boundary cases, denominators, translations
   and negative fixtures were checked exactly (w04: 17 witness JSONs, 29/29 negative
   selftests). w16 built exact rational HNF-lattice torus packings (sizes
   `49,343,343,2401,2401,16807,117649` at d=4..10) and seed torus witnesses; none
   beat seeds or B. Conclusion: torus packings cannot exceed discrete `α(C7^d)`.
5. **Private-pair census and the d=5 literature discrepancy (w07, w11, w19, w20, w21).**
   The campaign `d5_M367.txt` has exactly **7** private neighbours (7 centres
   degree 1), not the literature's 8; census: d4 6, d5 7, d6 219/214 centres,
   d7 1261/1257, d8 2194/1866. All seeds are maximal (0 addable). Private-neighbour
   expansions: valid `I×{0} ∪ S×{2}` lifts reach d5 M=112, d6 M=372 (w11), far
   below product/seed; general private-graph edge counts are recorded.
6. **Small recursive gadget lifts (w07, w08, w09, w13).**
   - w07 extracted an exact Gao gadget profile `(367,4,367,349,9,9)` from the seed
     and built a **d=10 M=134,705** Gao binary-product code (+16 over pure
     `367²=134,689`), materialized and exact-verified; still below B (d10 threshold
     135,093).
   - w08 extracted all BPZ rules/terminal codes exactly (10 binary/ternary rules,
     3 terminal codes, 1,682+4,403 separation conditions passed), built the public
     seven-family base gadget, materialized d10 `M=134,753` (`sha256 f921e642...`
     of sorted base-7 encoding) and reproduced the d=500 BPZ recursion exactly
     (root `3.2588279859... < B`).
   - w09 independently verified the Tandon Theorem-2 certificate ledger and
     arithmetic (`M_star` 257-digit, root `3.2588326203... < B`); decoded the
     canonical PS base (8 private pairs) and produced compact generators d10
     M=134,753, d15 M=49,495,055 and d500 `M_star`.
   - w13 reconstructed the exact Stage21C1 d8 M=12143 lift from public
     `ShannonC7/TandonDataLower.lean` fibres and a 70-vertex C5×C7³ catalyst
     (`tau(h)=2h mod 5`); w10 independently proved set equality
     (12143/12143, canonical SHA `98c7c85c...`) by two exact methods. Generalizations
     of this lift in d=6..12 gave rates all below B; w10 proved a baseR5 d=8
     count-LP kill `W(U)<=371·33=12243<12721`.
7. **BMRST linear/subgroup codes and weighted blow-ups (w05, w12, w06, w23).**
   Best F7-linear subgroup codes for d=4..12 match `7^k` with k=floor(log7 θ^d)
   (d5 M=343; d12 M=823543 compact); coset-union d6 M=1029; all below B.
   Weighted vertex blow-ups realize uniform e=1,2,3 families (`W=3^d|A|`,
   `10^d|A|`) and fail to beat seeds/B; w06 proved the all-pairs fiber theorem
   (`W(A)<=∏α(C7^{⊠e_i})`) and recorded three exact kills for weaker conditions.
   w23 independently formalizes the retained-base realization criterion: fibers
   over the base words `a∈A` need internal independence and cross-separation only
   for **adjacent** base pairs; the independent base itself separates non-adjacent
   pairs. Its e=1 exhaustive check gives 1,640 realizable size profiles (exactly
   `s_a+s_{a+1}<=3`), max sum 10, uniform `w∈{0,1}`; crude ambient ceiling tends
   to 3.5 but no explicit seed lift approaches B.
8. **Polak–Schrijver / circular graphs (w15, w23).** PS Proposition 2.1 verified
   exactly: 382 independent points in `C_{108,382}^5` (72,771/72,771 pairs, min
   distance 108). But `382/108=191/54>7/2`, so it does not map to `C_7^5` (explicit
   confusable pair `t=7,15`); the PS adaptation reproduces the 367-code (intersection
   10 with seed), variants 357–362, never ≥368. Ratio `<=7/2` circular graphs have
   equal `α` to C7.
9. **Bohman–Holzman/Zhu good boxes (w14, w23).** Validated the complement
   machinery on `C̄7` (d4 M=17 witness reproduced); C7 analogue fails: boundary
   skeleton maxima `2,8,26 < 3^k=(3,9,27)`, `B(1)` not 2-good, expansions at most
   double size per dimension (rate ≤2<B); C7→C̄7 hom pullback gives only d4 M=17.
10. **Direct d=4/d=5 augmentation pushes (w19, w20, w21).**
    - d=5 seed 367: 0 addable, 7 single-neighbour vertices; exhaustive exchanges
      `|R|<=4` (2,012 candidate R at r=4), all 3,430 2D fibers, 490 3D fibers and
      35 4D fibers have max gain ≤0; K=1/K=2 MILP optima exactly 367; K=3 pool
      MILP hit time limit (dual bound 373, not a certificate). No ≥368 found.
    - d=4 seed 108: exhaustive deletion repair r≤3 (max `α-r=0`), all 1,992 single
      blocker repairs, all 2,401 translations (union α=108), 28 axis + many affine
      slices, LNS plateau walks — no size ≥109, so no ≥113; global MILP only
      20 s probe (not optimality).
    - Global optimality of 108/367 is **not** claimed.

## Member deliverables (all 23 workers complete: README.md, submission.json, scripts, exact outputs)

| agent | focus | status | key exact result | dir (under `agents/`) |
|---|---|---|---|---|
| lq-p3-w01 | seed audit + exact comparator | computer-assisted (exact) | seeds valid; thresholds d1..24 | `lq-p3-w01` |
| lq-p3-w02 | strong-product engine | computer-assisted (exact) | 61 multisets/201 ordered products, 0 beat; 3 materialized witnesses, 53 generators | `lq-p3-w02` |
| lq-p3-w03 | twisted glueings | computer-assisted (exact) | automorphisms isometric; non-auto killed; unions no gain; mixed twist d6 M=1080 | `lq-p3-w03` |
| lq-p3-w04 | torus→discrete lift theorem/CLI | proved (written proof) | exact `floor(2x)` theorem; 17 torus/discrete witnesses; 29/29 negative tests | `lq-p3-w04` |
| lq-p3-w05 | BMRST subgroup codes | computer-assisted (exact) | d5 M=343; max-k d4..12; coset d6 M=1029; all <B | `lq-p3-w05` |
| lq-p3-w06 | fiber substitution engine | proved (written proof) | cross-separation theorem; e1/e2/e3 lifts <B; 3 kills | `lq-p3-w06` |
| lq-p3-w07 | Gao gadget/product | computer-assisted (exact) | 7 private pairs census; d10 M=134705 materialized (+16 over product); <B | `lq-p3-w07` |
| lq-p3-w08 | BPZ multi-gadget | computer-assisted (exact) | rules verified; d10 134753; d500 BPZ root 3.2588279859 <B | `lq-p3-w08` |
| lq-p3-w09 | heterogeneous rules/ledger | computer-assisted (exact) | 22/22 profiles; d500 M_star root 3.2588326204 <B; compact gens | `lq-p3-w09` |
| lq-p3-w10 | d8 lift provenance | computer-assisted (exact) | exact set equality 12143/12143; baseR5 d8 kill | `lq-p3-w10` |
| lq-p3-w11 | private-pair expansions | computer-assisted (exact) | census all seeds; expanded M=112 d5 / M=372 d6; no baseline beat | `lq-p3-w11` |
| lq-p3-w12 | weighted vertex blow-up | computer-assisted (exact) | fiber families e1/2/3; all below B; exact witness d8 M=8748 | `lq-p3-w12` |
| lq-p3-w13 | C5 catalyst lifts | computer-assisted (exact) | Stage21C1 rule; exact C5 codes; lifts d6..12 below B | `lq-p3-w13` |
| lq-p3-w14 | BH/Zhu good boxes | killed | C7 analogue `r_max<3^k`, expansion rate≤2; C̄7 M=17 validated | `lq-p3-w14` |
| lq-p3-w15 | PS circular graphs | computer-assisted (exact) | PS 382 verified; ratio>7/2 no lift; adaptation 367; no ≥368 | `lq-p3-w15` |
| lq-p3-w16 | torus lattice packings | computer-assisted (exact) | HNF codes M=7^k d4..10; 29 exact torus/discrete witnesses | `lq-p3-w16` |
| lq-p3-w17 | root certificates/ledger | computer-assisted (exact) | exact thresholds d1..24; 3002 multiplicity products checked | `lq-p3-w17` |
| lq-p3-w18 | compact generators | computer-assisted (exact) | 9 explicit witnesses incl d10 M=134689; 15 generators d11..d26 | `lq-p3-w18` |
| lq-p3-w19 | d5 M368 search A | computer-assisted (exact) | exhaustive exchanges r≤4, fibers, tabu smoke; best 367 | `lq-p3-w19` |
| lq-p3-w20 | d4 M113 search | computer-assisted (exact) | exhaustive deletions r≤3, blocker repairs, translations; best 108 | `lq-p3-w20` |
| lq-p3-w21 | d5 M368 search B | computer-assisted (exact) | K1/K2 MILP optimal 367; LNS slices/slabs/layers no gain; best 367 | `lq-p3-w21` |
| lq-p3-w22 | pod verifier/red-team | computer-assisted (exact) | 41/41 selftests; seeds 5/5; verifier CLI + reports | `lq-p3-w22` |
| lq-p3-w23 | lift theory/kill ledger | proved (written proof) | exact lemmas 1–6 + kill ledger; no lift family beats B | `lq-p3-w23` |

Lead artifacts: `ROSTER.json` (headcount 24), `POD3_PROTOCOL.md`,
`common/lead_ledger.py` + `common/lead_ledger.json` (independent seed/product audit:
all seeds verified by vectorized exact exhaustive neighborhood check; 61 products
all below baseline; materialized d8 M=11664, d9 M=39636, d10 M=120744 and
d10 M=134689), `common/witnesses/`, `common/generators/`,
`common/build_pod_report.py`, `POD_REPORT.json`, this file.

## Blockers and Round-2 hand-off

- No new record: `d5 M>=368`, `d4 M>=113`, `d6 M>=1198`, etc. remain unattained in
  this pod's searches. Global optimality was not proved; only explicit families
  were exhausted.
- The strongest independently reproduced recursive constructions (BPZ d500
  `3.2588279859`, Tandon d500 `3.2588326204`) are **below** the campaign baseline
  `B=3.2588407547461085`; they need a heterogeneous/better base gadget to beat B.
  The public d5 367-code in `seeds/` is not the 8-private-pair PS code (only 7
  private pairs); the 8-pair canonical PS base is available from public repo data
  and was independently decoded by w08/w09.
- The d8 M=12143 seed is exactly the Stage21C1 baseR5 lift; no larger lift was
  found in the tested catalyst/base variations, and a count-LP kills baseR5 d=8
  beating B.
- Round-2 engines ready for incoming Pod 1/2 records: exact witness verifier
  (`agents/lq-p3-w22/pod3_verify.py`), torus→discrete lift (`agents/lq-p3-w04/`),
  compact generator/materialization CLI (`agents/lq-p3-w18/scripts/cli.py`),
  Gao/BPZ rule machinery (`agents/lq-p3-w07`, `w08`, `w09`), exact threshold
  comparator (`agents/lq-p3-w01/exact_baseline.py`,
  `agents/lq-p3-w17/rootcert.py`). Any new factor with rate above `B` can be
  multiplied/hashed immediately; e.g. d5 M=368 gives d10 M=135,424 > 135,093.
- All work is constructive/exact lower-bound lifting. No closed upper-bound bucket
  (1–37) was revived; no protected path was modified.
