# lq-p3-w08 — BPZ multi-gadget recursive construction (exact reproduction)

**Timeline tree:** `tree-cf3b9aaf4be9b9c1`; **tasks:** `lq-pod3`; **shared task:** `task-24`.
**Agent:** `lq-p3-w08` (Pod 3, direct worker; no subagents).
**Status:** `computer-assisted (exact arithmetic)` — rule tables extracted and
all admissibility checks exact; base gadget exact; BPZ recursion exact; final
witness is a **compact generator** in dimension 500. **The reproduced rate is
strictly BELOW the campaign baseline; this is not a new lower-bound record.**

## 1. Paper and extracted tables

Fetched (in `/tmp`, per protocol) and stripped with the Python standard library:

- Source: Ravi Tandon, *Strengthening Recursive Constructions for Zero-Error
  Shannon Capacity*, arXiv:2608.30273v1, Sections 4 and Appendix A.
- `extract_rules.py` reads `/tmp/tandon.txt` (or `/tmp/tandon.html`, or
  fetches the URL if absent) and transcribes every table of Appendix A into
  `bpz_rules.json` (tuple order as listed; no inferred entries).
- Word counts match the paper's stated totals exactly:
  - combining rules: `S2a 20, S2b 17, S3a 58, S3b 45, S3c 48, S3d 46,
    S3e 53, S3f 47, S3g 47, S3h 45` (426 words total);
  - terminal codes: `K3a 19, K4a 49, K4b 57` (125 words total).
- `bpz_rules.json` also records the seven labels `B,N,A,D,O,H,V`, their
  symmetric separation relation (Definition 4 of the paper), the source
  hashes, and per-component word lists.

## 2. Exact rule verification (`verify_rules.py` → `verify_rules_output.json`)

Pure integer finite enumeration; **PASS**.

- All 10 combining rules satisfy condition (i) (independence inside each
  output family) and condition (ii) (separation of output families):
  **1,682** condition-(i) tuple pairs and **4,403** condition-(ii) tuple
  pairs checked, **0 violations**.
- All 3 terminal codes are pairwise separated:
  **2,943** word pairs checked, **0 violations**.

Per-rule checked pairs (condition (i) / condition (ii)):

| rule | words | cond(i) pairs | cond(ii) pairs | violations |
|---|---:|---:|---:|---:|
| S2a | 20 | 25 | 92 | 0 |
| S2b | 17 | 18 | 66 | 0 |
| S3a | 58 | 246 | 797 | 0 |
| S3b | 45 | 213 | 381 | 0 |
| S3c | 48 | 214 | 489 | 0 |
| S3d | 46 | 192 | 453 | 0 |
| S3e | 53 | 213 | 688 | 0 |
| S3f | 47 | 174 | 528 | 0 |
| S3g | 47 | 174 | 528 | 0 |
| S3h | 45 | 213 | 381 | 0 |

Terminal codes: K3a 171 pairs, K4a 1,176 pairs, K4b 1,596 pairs, all separated.

## 3. Base seven-family representation (`base_gadget.json`, `build_base_gadget.py`, `verify_base_gadget.py` → `verify_base_output.json`)

Provenance: the explicit raw coordinate data come from the public repository
artifact `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json`
(outside the campaign, allowed as a public repository source; decoded from
little-endian base-7 indices to `Z_7^5`).  All properties are re-verified from
raw coordinates, **PASS**:

- Seven independent families `F_B=359, F_N=322, F_A=19, F_D=26,
  F_O=8, F_H=8, F_V=8`; every pair of points checked, 0 conflicts.
- All **11** required separation relations hold pairwise on the actual points.
- Gao-gadget consistency: `I = F_B ∪ F_O` (367) and `X = F_N ∪ F_A ∪ F_D`
  (367) are independent; the 8 private pairs `(r,q)` are exact
  (`N(q) ∩ I = {r}`); `P^H`, `P^V` are independent complementary transversals;
  `X^0 = F_N` (322), `X^H = F_D` (26), `X^V = F_A` (19), with
  `X ∩ N(P^H) ∩ N(P^V) = ∅`.
- Cardinality vector `w = (359,322,19,26,8,8,8)` in order `(B,N,A,D,O,H,V)`,
  matching Tandon eqs. (100)–(102); `sigma w = (359,322,26,19,8,8,8)`.
- Seed audit: the campaign seed `seeds/d5_M367.txt` is a different 367-word
  code: it admits only **7** private-pair candidates in `Z_7^5` (not 8), so
  the paper's base gadget cannot be obtained from that file alone.  This is
  recorded in `base_gadget.json` (`seed_d5_audit`) and checked in
  `verify_base_output.json`.

## 4. BPZ recursion (`bpz_recursion.py` → `bpz_recursion_output.json`)

Exact integer recursion from Tandon eq. (103), using the extracted tables:

```
q2  = S2a(w, sigma w)            d=10
n3  = S3a(w, w, w)               d=15
n4  = S3a(q2, w, w)              d=20
n5  = S3a(n3, w, w)              d=25
n6  = S3a(n3, w, q2)             d=30
n8  = S3a(n4, q2, q2)            d=40
n11 = S3a(n5, n3, n3)            d=55
n25 = S3b(n6, n11, n8)           d=125
I500 = K4a(n25, n25, n25, n25)   d=500
```

Key exact sizes (`F_B` for n25; `F_B ∪ F_O` for intermediate representations,
which is an independent set since `B` and `O` are separated):

| stage | d | size | rate |
|---|---:|---:|---:|
| q2 | 10 | 134,753 | 3.258020737… |
| n3 | 15 | 47,006,639 | 3.246962553… |
| n4 | 20 | 17,105,461,921 | 3.248304549… |
| n5 | 25 | 6,235,208,233,199 | 3.249331633… |
| n6 | 30 | 2,278,694,873,541,601 | 3.250295694… |
| n8 | 40 | 305,595,920,552,851,134,721 | 3.251836405… |
| n11 | 55 | 15,097,908,541,874,373,887,136,418,799 | 3.253448538… |
| n25 | 125 | 12,593,797,505,315,299,225,610,769,552,556,855,043,535,417,619,319,645,431,747,882,343 | 3.256876223… |
| **final** | **500** | **M (257 digits, below)** | **3.258827985920007…** |

The final exact size is

```
M = 33940530657597882925191574865912775290145601934564455387323703442021579944400980807795193611076112075323881909090940058499574128346740787309714999247400230617883682426438549034212777014725965605971521485006367332005696041071231504616529306366222412425335489
```

The 100-digit decimal rate `3.258827985920007034526478965794221344845662870648729452759338326545677834065211479944214150981740913`
matches the paper's printed value `3.258827985920007034526478965794221…` to all
33 quoted digits.

### Exact baseline comparison

Campaign baseline `B = 32588407547461085 / 10^16 = 3.2588407547461085`.
With `D=500`, the exact integer test is

```
M * 10^(16*500) > 32588407547461085^500   --->   FALSE
```

(`bpz_recursion_output.json` stores the exact sign; the ratio is
`M*10^8000 / C^500 < 1`).  Numerically `M^(1/500)/B = 0.99999608178887…`,
gap `-0.000012768826…`; the least integer at `D=500` that would beat the
baseline is `M_min` (257 digits) with `M/M_min = 0.9980428084…` and deficit
`M_min - M = 66558388975800160270538139854699025931433719032501488087760909478831838780048694360648376566154263156002142210270871032125587788016227662507641204072678195503427990241666363078999133102131194029284541451729107275068649860363865756572606579664681706166531`.
This BPZ bound (and the paper's heterogeneous Theorem 2 value
`3.258832620353266…`) remain **below** the campaign certified baseline.  This
work is a verified reproduction / lift engine, not a corridor move.

## 5. Compact generator (`bpz_generator.py`, `generator_witness.json`, `generator_check_output.json`)

The d=500 object has far too many points to materialise; it is stored as a
**compact deterministic generator** (`"representation": "compact_generator"`),
never as a point list.  The generator recursively expands the stage DAG above:

- `family_iter(stage, label)` streams explicit `Z_7^D` coordinate tuples for
  any stage/label; `terminal_iter('K4a', ['n25']*4)` streams the final
  independent set.
- `PASS` checks: stage vectors reproduce the recursion output; the complete
  q2 seven-family representation was materialised in memory
  (`279,746` points total: `B 129601, N 105709, A 12236, D 16744, O/H/V 5152
  each`) and all shapes/distinctness/sizes checked.
- The d=10 independent set `F_B(q2) ∪ F_O(q2)` was materialised in memory:
  size `134,753`, canonical little-endian uint32 base-7 code hash
  `sha256 = f921e6420c491aefd532535d8567a7bfefc1dfc70569a2e1d5cafbc8a4b14958`.
- Independence of that materialised set is proved exactly by the block lemma
  from the verified base sets and verified rule conditions: its 7 blocks
  (`T_B` 5 words + `T_O` 2 words) form 21 block pairs, all separated in at
  least one coordinate, 0 failures.  By induction over the verified rule
  admissibility conditions and base separations, every intermediate seven-
  family representation is valid, and the terminal code K4a gives the final
  independent set in `C_7^{\boxtimes 500}`.

Intermediate dimension stages `d=10,15,20,25,30,40,55,125` are recorded as
compact generators in `generator_witness.json`; the final terminal generator
is at `d=500, M` as above (257 digits).

## 6. Better-base attempt (`explore_better_base.py` → `explore_better_base_output.json`)

The campaign d8 seed (`M=12143`, rate `3.23996821277 < B`) is a bare
independent set, not a BPZ seven-family representation.  Treating it as the
degenerate vector `v8=(12143,0,0,0,0,0,0)` and testing all one-step
binary/ternary rules and terminal codes over `{w, sigma_w, v8}` (423
candidates) gives **no** baseline beat: best overall is
`K4b(sigma_w,sigma_w,sigma_w,sigma_w)` at d=20, size 18,184,047,113, rate
`3.25825092629`; best using `v8` is `K4a(w,w,w,v8)` at d=23, size
587,433,738,761, rate `3.24858223198`.  Constructing a genuine seven-family
base at d8 (private pairs/transversals/auxiliary families) remains an open
Round-2 sub-task.

## 7. Exact commands (all pinned)

Run from this directory:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error extract_rules.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_rules.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_base_gadget.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_base_gadget.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error bpz_recursion.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error bpz_generator.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error explore_better_base.py
```

`extract_rules.py` needs `/tmp/tandon.txt` or `/tmp/tandon.html` (or network
to fetch the arXiv HTML).  No packages installed, no GPU, no pycache, no files
written outside the agent directory (apart from `/tmp` paper text).

## 8. Files

- `extract_rules.py`, `bpz_rules.json` — exact Appendix-A tables.
- `verify_rules.py`, `verify_rules_output.json` — rule admissibility/terminal separation.
- `build_base_gadget.py`, `base_gadget.json`, `verify_base_gadget.py`,
  `verify_base_output.json` — explicit base seven-family certificate and checks.
- `bpz_recursion.py`, `bpz_recursion_output.json` — exact stage vectors, M,
  rate, exact baseline inequality.
- `bpz_generator.py`, `generator_witness.json`, `generator_check_output.json` —
  compact generator (d=500 and intermediate stages) and materialised d=10 check.
- `explore_better_base.py`, `explore_better_base_output.json` — negative one-step d8 audit.
- `submission.json` — machine-readable summary and sha256 list.

**Limitations:** reproduction of the BPZ (Tandon Section 4.1) bound only; not
a new record; the d=500 witness is compact, not materialised; the d8 seed was
not turned into a genuine seven-family representation; the heterogeneous
Theorem 2 refinement was not implemented (its published rate is also below the
campaign baseline).
