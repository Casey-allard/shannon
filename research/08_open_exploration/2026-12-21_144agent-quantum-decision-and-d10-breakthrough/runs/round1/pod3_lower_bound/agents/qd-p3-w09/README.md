# qd-p3-w09 — Varying the d=5 Gao gadget / auxiliary set X at d=10

- **Agent:** `qd-p3-w09` (Pod 3 `pod3_lower_bound`, direct worker, d=10 seat)
- **Write scope:** this directory only. No git, no installs, no new agents.
- **Environment for every Python run:** `CUDA_VISIBLE_DEVICES=""` and
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- **Status:** `computer-assisted (exact arithmetic + bounded heuristic search)`;
  all reported exact profiles/conditions are exact integer verifications.

## Headline result

**New verified d=10 witness: `M=134714`** (campaign seed `134705` + 9),
sha256 `79242ce6007a45ec1fc21542658adc50db7887864dcc081231190216e45f794c`.
It is **below** the canonical-PS value `134753` and **below** the certified-baseline
d=10 threshold `135093`. **No witness > 134753 (nor any baseline-beating witness)
was found.** The pinned verifier accepted it (`ok=true`, 1/1 accepted, 0 failed,
bigint + direct methods agree, `beats_certified_baseline=false`).

The witness is a Gao binary product of two copies of the alternate exact-verified
d=5 `M=367` code hash
`26172bddbfb212a9f0c8a59bd499e6d540a76ad281c8f58cfba1bbb5e1ceaee3`
(read-only prior artifact
`2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod1_lower_records/agents/lq-p1-w23/config_d5_M367_void.json`),
using partial orientation `t=5` and auxiliary `X = I + (1,0,0,1,1)`. Gadget profile:

```
(a,t,s,o,h,v) = (367, 5, 367, 344, 14, 9)
M = (367-5)^2 + 5*367 + 367*5 = 131044 + 3670 = 134714 = 367^2 + 5^2.
```

Exact comparisons: `134714 = 134705 + 9 = 134753 - 39 = 135093 - 379`;
`134714 * 10^160 > 32588407547461085^10` is **False** (stored in
`best_witness_info.json`).

For reference, the canonical PS base `I5` with the strengthened auxiliary
`X5` (both from the read-only prior `lq-p3-w09/base_data.json`) was also
re-verified from raw coordinates: profile `(367,8,367,322,26,19)`,
`M = 359^2 + 2*8*367 = 134753` (below threshold by 340). This is the known
canonical-PS value, not a new discovery of this seat.

## Exact commands run (all captured stdout/stderr on disk)

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod3_lower_bound/agents/qd-p3-w09
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""

$PY -B -W error enumerate_translations.py      # ~56 s (paired with load)
$PY -B -W error scan_prior_codes.py            # ~37 s
$PY -B -W error probe_orientation_counts.py    # <1 s
$PY -B -W error analyze_codes_gadgets.py       # ~13 min (FFT over 148 gadget types)
$PY -B -W error cross_code_aux_search.py       # ~32 s
$PY -B -W error probe_aux_repair.py            # ~3 s
$PY -B -W error aux_ils_search.py 75           # ~80 s
$PY -B -W error aux_energy_walk.py 80 12345    # ~82 s
$PY -B -W error symmetry_unit_scan.py          # ~43 s
$PY -B -W error verify_canonical_cross_gadget.py
$PY -B -W error materialize_best_witness.py   # ~6 s

cd ../../../..
$PY -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round1/pod3_lower_bound/agents/qd-p3-w09/qd-p3-w09-discrete-d10-M134714-v1.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w09/pinned_verifier_report.json \
  > runs/round1/pod3_lower_bound/agents/qd-p3-w09/pinned_verifier_stdout.txt \
  2> runs/round1/pod3_lower_bound/agents/qd-p3-w09/pinned_verifier_stderr.txt   # ~59 s
```

`-B -W error` is important: it caught and we fixed a NumPy `irfftn(..., s=...)`
`axes=None` deprecation warning and an unclosed-file `ResourceWarning`.

## Part (a) — seed d=5 code: all 1322 valid partial orientations x all translations

Script: `enumerate_translations.py` -> `translation_enumeration.json`.

- Seed `seeds/d5_M367.txt` has `367` points and exactly **7** private pairs
  (independent exact incidence census; also in `translation_enumeration.json`).
- All `3^7 = 2187` partial orientation states were enumerated; **1322** nonempty
  states give independent complementary transversals `P_H,P_V` (exactly the
  prior count; `1323` including the empty state).
- Every orientation was tested against **all `7^5 = 16807` translations**
  `c` (22,218,854 orientation-shift pairs). For `Z = N(P_H) cap N(P_V)` we
  computed `r(c)=|(I+c) cap Z|` (and `h,v` at minima) by FFT-rounded integer
  cross-correlation; **all 1224 shifts with `r(c)=0` were individually
  re-verified by direct exact integer set enumeration** (all passed).
- `X = I+c` has `s=367`; with removals allowed the maximal admissible subset is
  `X=(I+c)\Z` of size `s=367-r(c)`. Only `t <= 4` admits `s=367`:

| t | valid orientations | orientations with some r=0 | shifts with r=0 | min r any orient. | best s=367-r | best full-s367 profile `(a,t,s,o,h,v)` | best M |
|---:|---:|---:|---:|---:|---:|---|---:|
| 1 | 14 | 14 | 1082 | 0 | 367 | (367,1,367,351,7,9) | 134690 |
| 2 | 80 | 42 | 94 | 0 | 367 | (367,2,367,349,8,10) | 134693 |
| 3 | 240 | 32 | 40 | 0 | 367 | (367,3,367,349,8,10) | 134698 |
| 4 | 404 | 8 | 8 | 0 | 367 | **(367,4,367,349,9,9)** | **134705** |
| 5 | 376 | 0 | 0 | 2 | 365 | — (removal profile only) | 134694 |
| 6 | 176 | 0 | 0 | 4 | 363 | — | 134677 |
| 7 | 32 | 0 | 0 | 6 | 361 | — | 134654 |

With removals the exact best symmetric product over all `(orientation, shift)`
is still `134705` at `t=4,s=367`; next are `t=5,s=365` -> 134694,
`t=6,s=363` -> 134677, `t=7,s=361` -> 134654.

**Exact ceiling for the seed family:** with only 7 private pairs, `t1,t2 <= 7`
and (using the known size of `I`) `s1,s2 <= 367`; the formula
`M=(367-t1)(367-t2)+t1*s2+s1*t2` is at most `367^2+7^2 = 134738`, still 355
below the d=10 baseline threshold `135093`.

## Part (b) — asymmetric pairs of gadgets

Script results in `translation_enumeration.json` and `code_gadget_analysis.json`.

- For the seed, exact best over all ordered pairs of gadget types `(t1,s1)`,
  `(t2,s2)` (different orientations/translations allowed) is `M=134705` at
  `t1=t2=4, s1=s2=367`; best mixed full/with-removal pairs give 134701
  (`t=4,s=367` with `t=5,s=365` or `t=3,s=367`). No asymmetric seed pair exceeds 134705.
- Across all 21 distinct prior d=5 `M=367` codes (see part c), every valid
  partial orientation of every code was combined with all translations of
  that code's own `I` (`analyze_codes_gadgets.py`: 148 `(code,t)` gadget types;
  per-type minimum `r(c)` re-verified with exact integer difference counting,
  not only FFT rounding). Exact best pair over all same-code and cross-code
  combinations is **`M=134714`** at code `26172bddbfb2`, `t=5,s=367`
  (state `[1,1,0,0,2,2,2,0,0,0,0,0]`, shift `(1,0,0,1,1)`), profile
  `(367,5,367,344,14,9)`.
- Cross-code auxiliary using a **different** d=5 367-code:
  canonical PS `I5` with `X5` (read-only prior `base_data.json`) gives exact
  profile `(367,8,367,322,26,19)` and `M=134753`
  (`canonical_cross_gadget_verification.json`). All seven gadget conditions
  (independence of `I5,X5,P_H,P_V`, exact private pairs, complementary
  transversals, `X disjoint Z`) passed exact integer checks.
- Best complete results by family:

| family | max t with s=367 | best M | beats 134705? | reaches 134753? | reaches 135093? |
|---|---:|---:|---|---|---|
| seed, translations | 4 | 134705 | = | no | no |
| seed, translations+removals, asymmetric | 4 | 134705 | = | no | no |
| 21 prior 367 codes, own-code translations | 5 | **134714** | +9 | no | no |
| canonical PS + X5 cross-code | 8 | 134753 | +48 | = | no |
| theoretical seed cap (7 pairs, s<=367) | 7 | 134738 | +33 | no | no |

No d=10 M >= 135093 was found; in fact no witness > 134753 was produced.

## Part (c) — other d=5 M=367 codes and C7^5 symmetries

Script: `scan_prior_codes.py` -> `prior_codes_census.json`;
`probe_orientation_counts.py` -> `orientation_counts.json`;
`symmetry_unit_scan.py` -> `symmetry_unit_scan.json`.

- Scanning **read-only** prior-campaign JSON artifacts (77 files matching
  `claimed_M: 367`, plus the prior canonical `base_data.json`, the 14-file
  alternate library and filename `*367*.json` matches) yielded **21 distinct
  valid d=5 M=367 independent sets** after exact re-verification (duplicates
  collapsed by point-set hash). Private-pair census `t`:
  `{5:1, 6:4, 7:9, 8:4, 10:2, 12:1}`.
  Sources include the campaign seed, canonical PS (`t=8`), the 14-set
  `lq-p2-w22` library, `lq-p1-w23` configs (`t=12` and `t=6`), `lq-p1-w03`
  pt367 files, and the prior `w09` decoded `X5` (`t=10`).
- **Translations and graph symmetries** (coordinate permutations `S5`,
  coordinate sign flips `±1`, translations) are automorphisms of `C7^{boxtimes 5}`:
  they map any 367-code to a graph-isomorphic copy, preserving the private-pair
  census and the full set of achievable gadget profiles bijectively.
- **Unit-multiplier scan:** for each of the 21 codes we tested all
  `u in (Z/7Z*)^5` (7776 multipliers). A multiplier is inadmissible if some
  nonzero difference `d` has all `u_i d_i in {0,1,6} mod 7`; the conflict set
  was accumulated exactly until 7744 conflicts were found (leaving at most 32).
  For **every one of the 21 codes**, exactly `7744` multipliers conflict and
  the admissible set is exactly the **32 sign flips** `{±1}^5` (no
  non-automorphism unit multiplier survives; `non_sign_admissible = 0`).
  Combined with `S5` permutations, the entire affine unit/permutation orbit
  gives no new censuses and no better gadgets.
- No d=5 independent set of size > 367 was found or constructed; the 21-code
  scan contains only size-367 sets (and the maximum valid selected-pair count
  `t` in any orientation is 10, for the `X5`-code).

## Part (d) — auxiliary X not of the form I+c

Scripts/outputs: `cross_code_aux_search.py` -> `cross_code_aux_t9plus.json`;
`probe_aux_repair.py` -> `probe_aux_repair_output.json`;
`aux_ils_search.py` -> `aux_ils_result.json`;
`aux_energy_walk.py` -> `aux_energy_fail_seed12345.json`.

1. **Cross-code translations as X.** Only the `X5` code
   (`09358577e9e3`, `t_priv=10`) has valid orientations with `t>=9`
   (`320` at `t=9`, `32` at `t=10`; all other codes max out at `t<=8`).
   For all 352 such orientations we tested `X = B + c` for all translations
   of all 21 known 367-codes (FFT exact-rounded, 7,392 correlations).
   **Zero-overlap hits: 0.** Best overlaps: `t=9` min overlap **4** (with
   canonical PS unshifted, same for 8 orientations), `t=10` min overlap **6**
   (canonical PS unshifted, 10 orientations). With the best overlap removed,
   `t=10` gives only `s=361` -> M=134669; `t=9` gives `s=363` -> M=134698.
2. **Greedy repair in the allowed induced subgraph** `V\Z` (`|Z|=1240` for
   the best `t=10` orientation): removing the 6 overlap points of canonical PS
   yields `s=361`; greedy fill (10 random orders, all 10 low-overlap t=10
   orientations) reaches only **s=363**, profile `(367,10,363,327,18,18)`,
   `M = 357^2 + 20*363 = 134709` (< 134714, < 134753).
3. **Iterated local search** (remove `r` random points, greedy random refill;
   37,654 iterations in 75 s from the repaired size-363 set and a pool of
   greedy-repaired candidates): best remains **s=363** (`aux_ils_result.json`);
   no independent `X` of size >=366 in `V\Z` was found. (Target for beating
   134753 at t=10 is `s>=366`; reaching the baseline threshold would need
   `s>=383` at t=10, above the known 367 bound and inside the theta upper bound 401.)
4. **Simulated-annealing walk over exact 367-codes** (1-swaps via `f(x)=1`
   outside vertices), minimizing `E=|S cap Z|`: start canonical PS `E=6`;
   233,911 iterations / 93,145 accepted moves, **best E=4**, never 0
   (`aux_energy_fail_seed12345.json`). This is bounded stochastic evidence,
   not an optimality proof.
5. **No auxiliary improvement was found** beyond the translation families;
   no X of size >367 exists in our constructions (consistent with all prior
   d5 searches; no d5 code >367 was found).

## Pinned verifier result for the M=134714 witness

```
tool: verify_lower_and_quantum.py v1.1.0
ok: true
accepted_as_certificate: 1, checked: 1, passed: 1, failed: 0
checks: schema all ok, unique=134714, conflict_bigint_bitmask ok,
        conflict_direct_cyclic ok, methods_agree {bigint_conflict:false,
        direct_conflict:false}
details: beats_certified_baseline=false, root_M=3.25792643188985,
         minimal_integer_M_to_beat_baseline=135093
sha256: 79242ce6007a45ec1fc21542658adc50db7887864dcc081231190216e45f794c
```

Full report: `pinned_verifier_report.json` (stdout/stderr captured as
`pinned_verifier_stdout.txt`, `pinned_verifier_stderr.txt`).

## Honest limitations

- The M=134714 witness is valid exact discrete data and is accepted by the
  pinned verifier, but it is **not** a baseline beat (short by 379 at d=10; it
  is 39 below the canonical-PS 134753 value and 24 below the seed-family
  theoretical ceiling 134738).
- Part (d) maximization of `|X|` inside `V\Z` is heuristic/bounded; it does not
  prove `alpha(C7^{boxtimes 5}) = 367` nor rule out an auxiliary of size >=366
  for the t=10 orientation. All exact reports are exact integer arithmetic;
  FFT counts were rounded and every reported minimum/zero used in a record was
  re-verified by direct exact set/difference enumeration.
- No d=5 >367 code was found; the 32-retracted-cavity claim from the lead was
  explicitly retracted and is not used here.
- All writes are confined to this directory; no git, no installs, no agents
  spawned, no `__pycache__`/`.pyc`/binaries left.

## Artifact hash index (sha256)

| artifact | sha256 |
|---|---|
| `qd-p3-w09-discrete-d10-M134714-v1.json` | `79242ce6007a45ec1fc21542658adc50db7887864dcc081231190216e45f794c` |
| `pinned_verifier_report.json` | `7c5e847e23433835131acae5b76c47a312fa0021bc8a0907c3a5a0cbd539d93f` |
| `best_witness_info.json` | `669ea7a983108af2a10319898d406d319a4e2414616ae4da37c9df9edf3619ff` |
| `code_gadget_analysis.json` | `9fa39ecca1dcdff57f8a9240d0b3036beeac192f65e8f2b298fa848c24d5ff2c` |
| `translation_enumeration.json` | `62c7d9a67c553a6922865988da89b4617994df9134c2c7fd0b8bf4ece2c369db` |
| `prior_codes_census.json` | `01495701db83ac5e72131ba1236b5beabe4b521781af5851512b6dd22cee3778` |
| `cross_code_aux_t9plus.json` | `26544af5259c8759770c79988a3b96dbe94b947f6818298c74f5039d81fe95cd` |
| `symmetry_unit_scan.json` | `1a37947d9ebb68b7d5b31285f53ab9cd49da919966b44afdce65d642c677443b` |
| `canonical_cross_gadget_verification.json` | `fe52776a85ddbcb65473436cbe04cbd67eb5f7be1b406ece3689b2c6bf2310f9` |
| `aux_ils_result.json` | `71ba8cc70d3ed16d4d149750aecdf7ee96df5286e37ccce656ee5e3cd077b8af` |
| `aux_energy_fail_seed12345.json` | `fb3741908f07fe316ebde6309eb9f4d945492171afe8edc7d938cbc36c378918` |

Status: `computer-assisted (exact arithmetic)`; best newly materialized and
verifier-accepted witness `d=10, M=134714`; no baseline beat; no >134753 witness.
