# p4-w16 — Product/tensor lower-bound table for d = 6, 7, 8

**Agent:** `p4-w16` (Pod 4, `pod4_witness`)
**Status:** `computer-assisted (exact arithmetic)`
**Candidate for the shared gate:** no (`is_candidate = false`, `gate_passed = false`)

## Bottom line (all numbers below are exactly verified)

Using the best verified base seeds at proper dimensions d = 1..7, every unordered
factorization of d ∈ {6,7,8} into parts `< d` was built as a concatenation
(Cartesian/strong-product) code and verified with a standalone exact
zero-conflict verifier. All **45** product codes have `conflicting_pairs = 0`,
`duplicates = 0`, `out_of_range = 0` (257,363 vertices; 1,094,411,008 unordered
pairs checked exactly).

| d | # factorizations | best pure product (factor dims) | M | rate M^(1/d) | best verified record M | record rate | gap (record − product) | ratio |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 6 | 10 | 1 + 5 (367 × 3) | **1101** | 3.213398252425 | **1109** | 3.217278013254 | **8** | 1.007266122 |
| 7 | 14 | 2 + 5 (10 × 367) | **3670** | 3.230263938885 | **3686** | 3.232272032089 | **16** | 1.004359673 |
| 8 | 21 | 3 + 5 (33 × 367) | **12111** | 3.238899709160 | **12143** | 3.239968212767 | **32** | 1.002642226 |

Best pure-product files (sha256 in `output.json`):

- d=6: `witnesses/products/d6_prod_1_5_M1101.txt` (M=1101)
- d=7: `witnesses/products/d7_prod_2_5_M3670.txt` (M=3670)
- d=8: `witnesses/products/d8_prod_3_5_M12111.txt` (M=12111)

The staged records d=6 (1109), d=7 (3686), d=8 (12143) are also independently
verified zero-conflict in this run (`witnesses/base/d6_M1109.txt`,
`d7_M3686.txt`, `d8_M12143.txt`; 0 conflicting pairs each).

## What is proved vs. only computed

- **Proved (elementary written lemma):** if `I_a ⊆ Z_7^a` is independent in
  `C_7^{⊠a}` and `I_b ⊆ Z_7^b` is independent in `C_7^{⊠b}`, then the
  concatenation `I_a × I_b ⊆ Z_7^{a+b}` is independent in `C_7^{⊠(a+b)}`:
  two distinct pairs differ in at least one block, and that block's independent
  set supplies a coordinate difference in `{2,3,4,5}`. Iterating gives every
  product used here.
- **Exact computer-assisted arithmetic:** every base witness and every one of
  the 45 generated product codes was parsed from explicit coordinates and
  checked with exact Python-big-integer bitmasks. There are no floating-point
  residuals or solver tolerances. The rates are ordinary floating-point
  evaluations of `M^(1/d)` for orientation only.
- **Known exact maxima (classical, cited by the source certificates, not
  re-proved here):** α(C₇)=3, α(C₇^⊠2)=10, α(C₇^⊠3)=33. For d=4..8 the verified
  values are only lower bounds (108, 367, 1109, 3686, 12143), not claimed
  optimal.
- **No asymptotic upper bound is claimed.** No finite witness here is quoted as
  an upper bound on Θ(C₇); the constants 3.258840066218353 (Lean lower
  checkpoint) and 3.3176672073940954 (ϑ(C₇)) are used only for orientation.

## Records exceed all pure products

At every d ∈ {6,7,8} the best verified record strictly exceeds the largest
pure concatenated product of the best verified smaller seeds. The exact gaps
are **8, 16, 32** vertices (and the record per-coordinate rate is larger by
+0.003880, +0.002008, +0.001069 respectively). Hence at these three levels the
records are not accounted for by pure-product constructions and carry a
strictly larger normalized size. This is a finite exact statement about the
listed codes; it says nothing asymptotic and does not claim non-existence of
other product codes built from unknown better factors.

The staged `d7_WIT_STRIKE3` (M=3670) and `d8_WIT_STRIKE3` (M=12111) files have
sizes exactly equal to the best pure-product sizes at d=7 and d=8; we verify
they are independent sets but do not assert that their coordinates are literal
Cartesian products of our canonical seeds. `d8_venn` (M=12119) is also verified.

## Base witnesses verified (copies under `witnesses/base/`)

| key | d | M | pairs C(M,2) | conflicts | rate | sha256 of local witness |
|---|---:|---:|---:|---:|---:|---|
| `d1_M3` | 1 | 3 | 3 | 0 | 3.000000000000 | `1a2e8523dc7de04bde664b7136b794d94224dedb27e23def8c3a66c69fe8474a` |
| `d2_M10` | 2 | 10 | 45 | 0 | 3.162277660168 | `c7f204bf90021c60207717068eb3a639862d126c6fcf049c986dba992accc725` |
| `d3_M33` | 3 | 33 | 528 | 0 | 3.207534329996 | `efd82d500694d1b7592259ecb071f1969e57447026c6d6813c5e0b87473f2ffe` |
| `d3_M33_alt` | 3 | 33 | 528 | 0 | 3.207534329996 | `acbcd5dc227f1b98f9c1bb247a34af6fe70ae418f5b2217059268c7836b53417` |
| `d4_M108` | 4 | 108 | 5778 | 0 | 3.223709795471 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` |
| `d5_M367` | 5 | 367 | 67161 | 0 | 3.257865966784 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` |
| `d6_M1109` | 6 | 1109 | 614386 | 0 | 3.217278013254 | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` |
| `d7_M3686` | 7 | 3686 | 6791455 | 0 | 3.232272032089 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` |
| `d8_M12143` | 8 | 12143 | 73720153 | 0 | 3.239968212767 | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` |

Every base witness has `duplicates_count = 0` and `out_of_range_count = 0`;
all nine pass both the exact check and the recorded-sha256 check. The
canonical `d3_M33` (flux-LP seed) and `d3_M33_alt` (`witness_k3_33.json`) are
two different M=33 independent sets with **0 shared vertices**, both verified
(the canonical one is used in products).

### Provenance of copied base witnesses

- **d1 (M=3):** constructed canonical set `{0, 2, 4} ⊂ Z_7`.
- **d2 (M=10):** converted from `words[]` of
  `external/c7_proof_bundle/certificates/witness_k2_10.json`
  (source sha256 `fdce1ce025497a83c7e6adf372dbec03874c9221e8ba342c6391e0fe090e0f97`).
- **d3 canonical (M=33):** verbatim copy of
  `research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt`
  (sha256 `efd82d50…73f2ffe`).
- **d3 alternate (M=33):** converted from `witness_k3_33.json`
  (source sha256 `554ef429a5e5cd877f8920d5dc18f609a4594b3fa8510edc1407b2897e2b7a70`).
- **d4 (108), d5 (367), d6 (1109), d7 (3686):** verbatim copies of
  `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d{4,5,6,7}_*.txt`,
  byte-identical to the staged pod `data/seed_d*.txt` files (same sha256).
- **d8 record (12143):** verbatim copy of staged
  `data/d8_stage21_12143.txt`, materialized by `p4-lead/materialize_d8_12143.py`
  from `research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json`
  (source sha256 `175b5036d4592103d1ba687c9f267a6cd3ac4225d3a7fbca3cca5138b48f2b5a`)
  and `ShannonC7/TandonDataLower.lean`; the file has two leading comment lines
  plus 12,143 coordinate lines. `output.json` records live provenance checks
  (`source_sha256.matches_recorded = true`).

## All 45 product codes (d = 6, 7, 8)

Every row below is a concatenation of the canonical base witnesses listed
above; each file was written to `witnesses/products/` and independently
verified from disk. `pass = True` means 0 conflicts, 0 duplicates, 0
out-of-range values, and matches expected M.

| d | factor dims | M | rate | sha256 (first 16 hex) | pass |
|---:|---|---:|---:|---|---|
| 6 | 1 + 5 | 1101 | 3.213398252425 | a17f77110938ee57… | True |
| 6 | 3 + 3 | 1089 | 3.207534329996 | d42754db4b68ced8… | True |
| 6 | 2 + 4 | 1080 | 3.203100947529 | cfe5d5929d3bed26… | True |
| 6 | 2 + 2 + 2 | 1000 | 3.162277660168 | 76d73c868a4a7a7f… | True |
| 6 | 1 + 2 + 3 | 990 | 3.156985101980 | 3d065aad1a7f3154… | True |
| 6 | 1 + 1 + 4 | 972 | 3.147345190265 | 546bc86cffc86878… | True |
| 6 | 1 + 1 + 2 + 2 | 900 | 3.107232505954 | d39aa51fe66becd9… | True |
| 6 | 1 + 1 + 1 + 3 | 891 | 3.102032074300 | 5d49e70d63ac3e0c… | True |
| 6 | 1 + 1 + 1 + 1 + 2 | 810 | 3.053145512068 | fb62709429178d80… | True |
| 6 | 1 + 1 + 1 + 1 + 1 + 1 | 729 | 3.000000000000 | f16f6161d77113f0… | True |
| 7 | 2 + 5 | 3670 | 3.230263938885 | 7107063598250d4d… | True |
| 7 | 3 + 4 | 3564 | 3.216767488603 | 1d628e94d4873ac7… | True |
| 7 | 1 + 6 | 3327 | 3.185300429215 | 4fa74e181edfb9f8… | True |
| 7 | 1 + 1 + 5 | 3303 | 3.182007689531 | e5f201cc0c40efc2… | True |
| 7 | 2 + 2 + 3 | 3300 | 3.181594656314 | da13268ee18a8a7b… | True |
| 7 | 1 + 3 + 3 | 3267 | 3.177029920487 | eda2fed9e0c5f580… | True |
| 7 | 1 + 2 + 4 | 3240 | 3.173265645876 | 3d5c2cb7cbe19ebb… | True |
| 7 | 1 + 2 + 2 + 2 | 3000 | 3.138568472156 | c1a073e49b6043d1… | True |
| 7 | 1 + 1 + 2 + 3 | 2970 | 3.134065467374 | 5e0e8c07cdebcdd8… | True |
| 7 | 1 + 1 + 1 + 4 | 2916 | 3.125860882312 | 44189821f3524f36… | True |
| 7 | 1 + 1 + 1 + 2 + 2 | 2700 | 3.091682042541 | 9fb21a34f3d4ecc1… | True |
| 7 | 1 + 1 + 1 + 1 + 3 | 2673 | 3.087246307223 | 289ed38a36151751… | True |
| 7 | 1 + 1 + 1 + 1 + 1 + 2 | 2430 | 3.045496039666 | c85f2217698f65e5… | True |
| 7 | 1 + 1 + 1 + 1 + 1 + 1 + 1 | 2187 | 3.000000000000 | 421820c0826754c2… | True |
| 8 | 3 + 5 | 12111 | 3.238899709160 | 9a3e83bde8fc550e… | True |
| 8 | 4 + 4 | 11664 | 3.223709795471 | 02ff38d1f7b5dd03… | True |
| 8 | 2 + 6 | 11090 | 3.203438887241 | 5df971543b68ca23… | True |
| 8 | 1 + 7 | 11058 | 3.202281992665 | 82e1759f0b160b32… | True |
| 8 | 1 + 2 + 5 | 11010 | 3.200541146259 | 962293be05cc525f… | True |
| 8 | 2 + 3 + 3 | 10890 | 3.196159801076 | 941f0decdb406090… | True |
| 8 | 2 + 2 + 4 | 10800 | 3.192845982675 | 25fca352d84a64d1… | True |
| 8 | 1 + 3 + 4 | 10692 | 3.188837354399 | aa987221afc33387… | True |
| 8 | 2 + 2 + 2 + 2 | 10000 | 3.162277660168 | befab277eb470fa7… | True |
| 8 | 1 + 1 + 6 | 9981 | 3.161525994179 | 33397cf53d9f367b… | True |
| 8 | 1 + 1 + 1 + 5 | 9909 | 3.158666166425 | 0ba1ffed8cd24587… | True |
| 8 | 1 + 2 + 2 + 3 | 9900 | 3.158307410519 | 7c5d4622648052e4… | True |
| 8 | 1 + 1 + 3 + 3 | 9801 | 3.154342145530 | f06eda5676845581… | True |
| 8 | 1 + 1 + 2 + 4 | 9720 | 3.151071684196 | 605f7287ad4944d1… | True |
| 8 | 1 + 1 + 2 + 2 + 2 | 9000 | 3.120903309020 | 021abacb9761d6a0… | True |
| 8 | 1 + 1 + 1 + 2 + 3 | 8910 | 3.116985005000 | a506005ec84ed8ac… | True |
| 8 | 1 + 1 + 1 + 1 + 4 | 8748 | 3.109843948884 | 3c47eeeab82d478c… | True |
| 8 | 1 + 1 + 1 + 1 + 2 + 2 | 8100 | 3.080070288241 | 61014cea55a755a8… | True |
| 8 | 1 + 1 + 1 + 1 + 1 + 3 | 8019 | 3.076203250208 | 5da88a3326e03f73… | True |
| 8 | 1 + 1 + 1 + 1 + 1 + 1 + 2 | 7290 | 3.039771515217 | 9f7c6e275a94a214… | True |
| 8 | 1 + 1 + 1 + 1 + 1 + 1 + 1 + 1 | 6561 | 3.000000000000 | 9e03cd8271fe181f… | True |

Full sha256, pair counts, conflicts lists and per-file stats are in
`output.json` under `products_by_d`.

### Lead candidate list cross-check

All 16 factorizations named in the assignment message are present in the full
enumeration and match the expected arithmetic (parts reordered ascending for
file naming). See `output.json → lead_candidate_check`. The full enumeration
also contains factorizations not explicitly listed in the assignment message
(5 extra at d=6, 9 at d=7, 15 at d=8, for totals 10/14/21).

## Parent arithmetic item: 108 × 10 × 33 is d = 9, not d = 8

`4 + 2 + 3 = 9`, and `108 × 10 × 33 = 35,640`. The product code
`witnesses/products/d9_prod_2_3_4_M35640.txt` was generated and independently
verified: **M = 35,640, conflicting_pairs = 0**, rate
`35640^(1/9) = 3.204578060408`, which is strictly below the certified Lean
lower checkpoint `3.258840066218353` and below `ϑ(C₇) = 3.3176672073940954`.
So it creates no contradiction. The correct d = 8 three-factor partitions are
`4+2+2` (`108×10×10 = 10,800`) and `3+3+2` (`33×33×10 = 10,890`), both verified
in the table above.

## Staged record cross-checks (read-only)

| file | d | M | conflicts | rate | pass |
|---|---:|---:|---:|---:|---|
| `../data/d7_WIT_STRIKE3_3670_coords.txt` | 7 | 3670 | 0 | 3.230263938885 | True |
| `../data/d8_WIT_STRIKE3_12111_coords.txt` | 8 | 12111 | 0 | 3.238899709160 | True |
| `../data/d8_venn_12119.txt` | 8 | 12119 | 0 | 3.239167066444 | True |

## Verifier details and self-tests

- Method: for each coordinate `j` and value `a`, `B[j][a]` is a Python
  big-integer bitmask of unique vertices with coordinate `a`. The conflict
  mask of vertex `u` is
  `AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])`, minus `u` itself. All
  arithmetic is exact integers; pair counts are divided by 2 after checking
  the degree sum is even.
- The script's six self-tests all pass: a deliberate conflicting pair
  (`{(0,0),(1,1)}` → 1 conflicting pair), a conflict-free pair, canonical d=1
  M=3, duplicate detection, wrong-arity detection, and out-of-range detection.
- It is standalone: standard library only (`hashlib`, `itertools`, `json`,
  `math`, `pathlib`), no imports from the lead or any other agent.
- Independent spot-check against the pod lead's `p4-lead/verify_independent_set.py`:
  for d=8 record M=12143 it reports 0 conflicts / 73,720,153 pairs, and for the
  best product `d8_prod_3_5_M12111` 0 conflicts / 73,332,105 pairs — identical
  to our numbers.

## Reproduction

From the directory `runs/round1/pod4_witness/p4-w16`:

```bash
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cmp captured_output.txt output.json
```

The script rewrites all product witness files deterministically from
`witnesses/base/` and prints the JSON now stored byte-for-byte as
`output.json` / `captured_output.txt` (exit 0; deterministic rerun byte-identical;
measured 13.8–38.4 s wall on the local CPU under tournament load). No
`__pycache__`, `.pyc` or compiled binaries are produced or left behind.

## Files

- `script.py` — standalone deterministic computation (sha256 recorded in
  output as `script_sha256`).
- `output.json` — full machine-readable result (also `captured_output.txt`).
- `submission.json` — evidence-contract record.
- `witnesses/base/` — 9 copied base/record witnesses (8 canonical d=1..8 plus
  the disjoint d=3 alternative).
- `witnesses/products/` — 46 generated and verified product codes: all 45
  factorizations of d=6,7,8 plus the single d=9 arithmetic-check product.

## Prior art / relations

- Stage36 receipts and reports already used product controls
  `367×3 = 1101` (d=6) and `367×10 = 3670` (d=7), e.g.
  `05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat2/BEAT2_DIAGNOSTIC_PROBES.md`
  and `.../phase2_track3/S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md`
  (`Keyed_d7_367x10_M3670`, `Keyed_d7_108xMin33_M3564`, `SymSwitch_d6_33sq_M1089`).
  Stage36 §S36_2 also noted `3686 vs 367*10 = 3670`. This worker generalizes
  those spot product controls to **every** unordered factorization of d=6,7,8
  and verifies each product code independently from explicit coordinates.
- Base seeds come from Stage12 (`plan_a1_cont_md/seeds/`), the 2026-12-19
  discrete-torsion-flux-LP d=3 seed, and the proof bundle
  (`external/c7_proof_bundle/certificates/`); the d=8 record materialization
  is from the pod lead's Stage21C1 lift script.

## Killed / failed

Nothing failed and nothing was killed: all verification flags are true. No
candidate gate was run because this is a lower-bound witness table, not a
Species 1/2 upper-bound candidate.

## Closed-bucket check

Closest buckets: **19, 26**. Why not closed: this is not an upper-bound engine
or a relaxation candidate; it only records exact finite independent-set
witnesses (strong-product concatenations) checked by exact integer arithmetic
and makes no claim about Θ(C₇) or any SDP/LP/Lasserre mechanism. The d=2
base M=10 is consistent with the classical exact α(C₇^⊠2)=10 used in Bucket 19
and with the subcube-α facts referenced in Bucket 26.
