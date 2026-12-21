# p6-w21 — $d=1..7$ record-code / benchmark sanity kill script

**Agent:** `p6-w21` (Pod 6, `pod6_redteam`, worker of `pod6-redteam`)  
**Status:** `computer-assisted (exact arithmetic)` for the floor ceilings and
the record-code independence checks; 60-digit Decimal values and float
cross-checks are numerical reporting only.  $d=1..3$ exact $\alpha$ values are
trusted inputs from the master obstruction map.

## What this checks

This is an adversarial sanity filter, **not** a candidate upper-bound engine.
It encodes the known benchmarks from
`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
and
`.../2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md`,
and applies the Lovász-theta ceiling.

For every $d=1,\ldots,7$:

1. $\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))$.
2. Lovász theta is multiplicative under the strong product and
   $\alpha(G)\le\vartheta(G)$, hence
   $$\alpha(C_7^{\boxtimes d})\le \vartheta(C_7^{\boxtimes d})
     =\vartheta(C_7)^d .$$
   Since $\alpha$ is an integer,
   $$\boxed{\alpha(C_7^{\boxtimes d})\le \lfloor\vartheta(C_7)^d\rfloor.}$$
   The map uses $\vartheta(C_7^d)=\vartheta(C_7)^d$ in Bucket 27 (line 46);
   the formula/threshold is in map line 4 and §1 line 12.
3. Any claimed independent-set size $M>\lfloor\vartheta(C_7)^d\rfloor$ is
   **impossible**.  Any $M\le\lfloor\vartheta(C_7)^d\rfloor$ is only
   **consistent**, never verified by this ceiling.

## Exact ceiling table (certified)

$\vartheta(C_7)=3.317667207394095392733208298072381371461931021996677379180551\ldots$
(60 fractional digits; 120-digit work precision).

| $d$ | $\vartheta(C_7)^d$ | $\lfloor\vartheta(C_7)^d\rfloor$ | known exact $\alpha$ | known lower bound $L_d$ | ceiling $-$ $L_d$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 3.317667207394095393 | **3** | 3 | 3 | 0 |
| 2 | 11.006915699018135571 | **11** | 10 | 10 | 1 |
| 3 | 36.517283269183725247 | **36** | 33 | 33 | 3 |
| 4 | 121.152193205291892002 | **121** | — | 108 | 13 |
| 5 | 401.942658501070650121 | **401** | — | 367 | 34 |
| 6 | 1333.511977361805620155 | **1333** | — | 1109 | 224 |
| 7 | 4424.148957960519806728 | **4424** | — | 3686 | 738 |

The 60-digit values and fractional parts are in `output.json`.

### Why the floors are exact arithmetic, not float folklore

`record_kill.py` computes `exact_rational_floor_table()` with `fractions.Fraction`
only:

* $c=\cos(\pi/7)$ is the root in $(0.9,0.91)$ of
  $p(x)=8x^3-4x^2-4x+1$ (map/classical Chebyshev identity).
  $p(0.9)=-1/125<0$, $p(0.91)=9521/125000>0$, and $p'(x)>0$ on $[0.9,0.91]$,
  so the root is unique there.
* 120 exact bisection steps bracket $c$ with rationals `lo`, `hi`
  (width $<10^{-30}$).
* $v(c)=7c/(1+c)$ is increasing for $c>0$, so
  $v(\text{lo})^d\le\vartheta(C_7)^d\le v(\text{hi})^d$.
* For every $d=1..7$, both rational endpoints have the same integer floor;
  that integer is therefore certified exactly.

Independently, a 120-digit `Decimal` Taylor evaluation of $\pi$ (Machin),
$\cos(\pi/7)$, and $\vartheta(C_7)$ gives the same floors, and every
120-digit power lies strictly inside the corresponding exact rational
interval.  The float floors also agree with all exact floors, and the float
power closest to an integer boundary is $d=2$ with distance
$0.006915699018\ldots>10^{-6}$; no float floor is a boundary artifact.

## Record-code benchmark rows

$M^{1/d}$ and headroom to $\vartheta(C_7)=3.317667207394\ldots$:

| $d$ | $M$ | $M^{1/d}$ | $\vartheta-M^{1/d}$ | floor headroom $\lfloor\vartheta^d\rfloor-M$ | $M/\lfloor\vartheta^d\rfloor$ | $M/\vartheta^d$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 108 | 3.223709795470626 | 0.093957411923470 | 13 | 0.892561983471074 | 0.891440733697610 |
| 5 | 367 | 3.257865966783516 | 0.059801240610579 | 34 | 0.915211970074813 | 0.913065563552326 |
| 6 | 1109 | 3.217278013254208 | 0.100389194139888 | 224 | 0.831957989497374 | 0.831638574551107 |
| 7 | 3670 | 3.230263938885203 | 0.087403268508893 | 754 | 0.829566003616637 | 0.829538072717114 |
| 7 | 3686 | 3.232272032089433 | 0.085395175304662 | 738 | 0.833182640144665 | 0.833154587475554 |

For comparison, the exact-known rows have finite roots
$3$, $\sqrt{10}=3.162277660168379\ldots$, and
$33^{1/3}=3.207534329995826\ldots$ (all strictly below $\vartheta(C_7)$).
The best-known finite roots are near 82.96–91.52% of the integer ceiling.
All record sizes are far below the theta ceiling, so the ceiling is a hard
kill rule but not a proof of any of these lower bounds.

### Record seeds independently checked

The staged seed files named in `record_seed_verification` were loaded from the
repository, and each was checked for C₇^⊠d independence by exhaustive
mod-7 neighbor lookup (offsets in $\{-1,0,1\}^d$, first nonzero entry $+1$):

| $d$ | $M$ | seed | parsed | unique | conflicts |
|---:|---:|---|---:|---:|---:|
| 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` | 108 | 108 | 0 |
| 5 | 367 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` | 367 | 367 | 0 |
| 6 | 1109 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` | 1109 | 1109 | 0 |
| 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` | 3670 | 3670 | 0 |
| 7 | 3686 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` | 3686 | 3686 | 0 |

Thus the lower bounds $\alpha(C_7^{\boxtimes d})\ge M$ for
$d=4,5,6,7$ are directly witnessed by the repository files (not merely quoted).
The $d\le3$ exact values are trusted from the map:
$\alpha(C_7)=3$ (also brute-forced here over all $2^7$ subsets),
$\alpha(C_7^{\boxtimes2})=10$ (map Bucket 19, line 38; Bucket 26, line 45),
$\alpha(C_7^{\boxtimes3})=33$ (map Bucket 26, line 45).
The script does not reprove the last two values.

### Certified lower bounds and finite roots

The map's certified lower bound is $\Theta(C_7)\ge 3.258840066218353$.  It is
an asymptotic/Sup lower bound, **not** a claim that every finite record root
exceeds it; all finite roots above lie below it.  The closest is the $d=5$
record:
$367^{1/5}=3.257865966783516$, only $0.000974099434837$ below the certified
lower bound.  Also, $\bigl(3.258840066218353\bigr)^d$ exceeds every record
size for $d=4..7$ (e.g. $112.785>108$, $367.549>367$, $1197.783>1109$,
$3903.384>3686$), consistent with the lower bound being asymptotic.

## Kill rule / API

### `audit_claimed_alpha(d, M)` — claimed **exact** value $\alpha(C_7^{\boxtimes d})=M$

Returns, in priority order:

1. `IMPOSSIBLE_ABOVE_VARTHETA_CEILING`: $M>\lfloor\vartheta(C_7)^d\rfloor$.
2. `IMPOSSIBLE_BELOW_KNOWN_LOWER`: $M<L_d$, where
   $L_d=\max(\text{known exact},\text{best known record size})$:
   $(3,10,33,108,367,1109,3686)$.
3. `IMPOSSIBLE_EXACT_KNOWN` (new explicit exact-known reject): $d\in\{1,2,3\}$
   and $M\ne(3,10,33)_d$.  This is needed because the theta ceiling alone
   cannot reject $d=2,M=11$ (ceiling floor 11) or $d=3,M\in\{34,35,36\}$
   (ceiling floor 36).
4. `PLAUSIBLE_NOT_VERIFIED`: all necessary checks pass; this is not a proof.

Examples (all in `output.json`):

* `(1,4)` → `IMPOSSIBLE_ABOVE_VARTHETA_CEILING` (ceiling 3).
* `(2,11)` → `IMPOSSIBLE_EXACT_KNOWN`; theta-only check says within ceiling 11.
* `(3,34)` → `IMPOSSIBLE_EXACT_KNOWN`; theta-only ceiling is 36.
* `(4,107)` → `IMPOSSIBLE_BELOW_KNOWN_LOWER`; `(4,108)` → plausible;
  `(4,121)` → plausible; `(4,122)` → above ceiling.
* `(7,3670)` → `IMPOSSIBLE_BELOW_KNOWN_LOWER` as a claimed exact alpha
  (3686 is known); `(7,3686)` → plausible; `(7,4424)` → plausible;
  `(7,4425)` → above ceiling.

### `audit_record_size(d, M)` — claimed independent-set **size**

A subset of a larger independent set is still independent, so a smaller $M$
is not impossible as a witness size.  This function only checks
$M\le\lfloor\vartheta(C_7)^d\rfloor$ and reports floor headroom / the
$\vartheta^d-M$ gap.  All five staged record sizes pass.

### `theta_ceiling_verdict(d, M)`

The pure ceiling check: `WITHIN_VARTHETA_CEILING` for
$M\le\lfloor\vartheta^d\rfloor$ (in particular all $M=$ floor, for every
$d=1..7$), else `IMPOSSIBLE_ABOVE_VARTHETA_CEILING`.  The apparent tension in
the assignment is made explicit: **the theta ceiling alone accepts $M=$ floor
for all $d=1..7$, but the full exact-known audit rejects $d=2,M=11$ and
$d=3,M=34,35,36$.**  The output reports both verdicts side by side.

## Self-tests

`selftest()` runs **78/78 PASS** (embedded in `output.json`), including:

* exact-rational floors, 120-digit Decimal floors, and float floors all equal
  `[3,11,36,121,401,1333,4424]`; Decimal powers lie in exact rational intervals;
  float boundary margin is safe; polynomial root bracket width $<10^{-30}$;
* brute force $\alpha(C_7)=3$ (7 maximum independent sets);
* for every $d=1..7$: `floor+1` and `floor+2` rejected above the ceiling;
  theta-only accepts `floor`; record-size audit accepts `floor` and rejects
  `floor+1`;
* $d=1,M=4$ rejected (above ceiling 3);
* $d=2,M=11$ rejected by exact-known table (while theta ceiling floor is 11);
* $d=3,M=34,35,36$ rejected by exact-known $\alpha=33$; $M=37$ rejected above
  ceiling 36;
* exact values $3,10,33$ plausible; below-known-lower values rejected;
  at-floor values for $d=4..7$ plausible and one above rejected;
* $d=7,M=3670$ below known lower (3686), $M=3686$ plausible;
* all five staged record sizes within ceiling, all five seed files parsed with
  the exact expected vertex count and **0 conflicts**.

## Files and rerun

Run from the repository root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
python3 -B -W error \
research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w21/script.py
```

The stdout is byte-identical to the captured `output.json` (verified by a
second run), exits 0, and contains the full tables, citations, audits, seed
checks, and self-tests.

* `record_kill.py` — importable module + CLI
  (`--selftest`, `--audit D M`, `--table`, `--full`, `--no-seeds`).
  `--audit` exits 0 for plausible and 2 for an impossible claim.
* `script.py` — deterministic driver that runs the full audit and writes JSON
  to stdout; captured in `output.json`.
* `output.json` — exact captured output (78/78 self-tests; all expectations
  OK).
* `submission.json` — evidence-contract record.
* `README.md` — this file.

## What was killed / found

* **Killed:** any claimed independent-set size $M>\lfloor\vartheta(C_7)^d\rfloor$;
  in particular all $M\ge$ `floor+1` for $d=1..7$, and the full claimed-exact
  alpha values $d=2,M=11$ and $d=3,M=34,35,36$, plus any claimed exact alpha
  below the known lower bound $(3,10,33,108,367,1109,3686)$.
* **Found:** all staged record codes are directly verified conflict-free and
  comfortably within the ceiling; the gap between best-known lower bounds and
  the theta ceiling is large (13, 34, 224, 738 at $d=4..7$), so the theta
  ceiling alone gives no tight upper bound and no proof of the records.
* **Falsifier:** exhibit a conflict-free independent set in
  $C_7^{\boxtimes d}$ of size $\lfloor\vartheta(C_7)^d\rfloor+1$ for any
  $d=1..7$, or a conflict in one of the five seed files, or a failure of a
  script self-test.

Closest closed buckets: **3** (Lovász theta / Hilbert-space upper bounds) and
**19/26** (exact small-$d$ $\alpha$ benchmarks).  This is not a new
upper-bound proposal; it only applies the already-known theta ceiling as a
sanity/kill rule.
