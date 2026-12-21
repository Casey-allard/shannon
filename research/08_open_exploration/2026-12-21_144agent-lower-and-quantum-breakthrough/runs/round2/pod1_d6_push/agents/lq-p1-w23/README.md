# lq-p1-w23 — Round 2: exact Q(c1) weighted-Lovász-field analysis and variance/augmenting search from d6 M=1120

**Agent:** `lq-p1-w23` · **Pod:** `pod1_d6_push` (R2-1, shared task-29, tree `tree-cf3b9aaf4be9b9c1`)
**Status:** `numerical` — exact negative evidence; **no d6 M>1120 verified witness found**.
**Best verified M (this agent):** **d=6, M=1120** (START witness `lq-p1-w09-d6-M1120-lns-v1`, sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`; both methods pass; shared
Pod-6 verifier accepted: `ok=true`, 12 checks). M=1120 is an intermediate integer record only
(below the certified-baseline threshold **M≥1198**; certified baseline 3.2588407547461085).
No `witness_d6_M*.json` was emitted (no improvement). Only smoke tests of the LNS were run;
the production LNS was not launched, per the lead's Round-2 stop order.

## 1. Exact Q(c1) weighted-Lovász field (`d6_field_analysis.py` → `d6_field_analysis_output.json`)

Reconstructed field (same as Round 1, copied modules `lovasz_field.py`, `search_engine.py`):

```
c1 = 1/(2 cos(pi/7)) = 0.5549581320873712...   (c1^3 = 2 c1^2 + c1 - 1)
Phi_I(x) = sum_{y in I, x-y in {-1,0,1}^6} c1^{wt_H(x-y)}
N_I(x)   = #{y in I : x-y in {-1,0,1}^6}       (bare occupancy)
```

Every `Phi_I(x)` is represented **exactly** as an integer triple `(a,b,c) = a + b·c1 + c·c1²`
in Q(c1); `Phi=0` iff triple `(0,0,0)`; `Phi<0.7` decided exactly by rational interval arithmetic on
c1. Verified exactly (`sum_phi_identity_holds=True` for all three sets):
`sum_x Phi_I(x) = M·(1+2c1)^6 = M·(7/θ(C7))^6`; for M=1120 the exact triple is
`(-2579360, 1536640, 5927040)`. Exact second moment via triple multiplication
`t³=-1+t+2t², t⁴=-2+t+5t²` gives Var from exact Q(c1) arithmetic agreeing with float64 to
`-2.8e-13`. FFT vs direct max abs diff `1.33e-15`; exact-triple vs direct float diff ≤1.6e-14.

| quantity | M1118 seed | M1119 w09 | **M1120 START** |
|---|---:|---:|---:|
| Var(Φ) | 0.0180609204 | 0.017893436 | **0.0185679704** |
| mean Φ = M/θ^6 | — | — | 0.83838... (exact in JSON) |
| global min Φ | 0.094851 | 0.170915 | **0.1474889823** |
| global max Φ | — | — | 1.3039746339 |
| sites Φ=0 (insertable) | 0 | 0 | **0** |
| sites Φ<0.7 (exact) | 18,249 | 17,986 | **18,347** |
| sites Φ<1 / =1 / >1 | 104,041 / 1118 / 12,490 | 104,121 / 1119 / 12,409 | **103,436 / 1120 / 13,093** |
| sites Φ<0.5 | — | — | 1,033 |
| sites Φ<0.9 | — | — | 76,200 |
| bare ≤1 sites (points + exclusive alts) | 1337 (1118+219) | — | **1358 (1120+238)** |
| exclusive alternative sites (not in I) | 219 | 227 | **238** |
| alternatives-per-point histogram (alts only) | — | — | **{1: 230 points, 2: 4 points}** |
| distinct exact Φ values | 791 | 759 | **807** |

M1120 bare-occupancy histogram: `{1:1358, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910,
8:16855, 9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58, 17:32, 18:9, 19:2}`.
"Tight points": every `y∈I` has `Φ_I(y)=1` exactly (1120 sites); all 103,436 sites with `0<Φ<1`
are strictly below the tight value, no site is at Φ=0, and 13,093 sites exceed 1.
Deepest M1120 void: flat site 113811, Φ=0.1474889823, bare=2, triple `[-7,4,16]`; next
sites 32250/111123 at Φ=0.1897015479, bare=2, triple `[-4,2,10]`.

Pairwise set comparison (exact point sets): M1118∩M1119=590 (only 528/529; union 1647);
M1119∩M1120=707 (only 412/413; union 1532); M1118∩M1120=455 (only 663/665; union 1783).
So M1120 differs substantially from both M1118 and M1119 (413 points new vs M1119).

## 2. Exact augmenting-set probe r≤3 (`d6_augment_probe.py` → `d6_augment_probe_output.json`)

For every site x with bare occupancy `r≤3`, its exact conflict set `C(x)⊆I` was extracted via the
729-neighbour box. r=1 and r=2 pools are complete; r=3 pools are grouped by exact c=3 conflict keys
plus contained c=1/c=2 keys. Results:

| set | r1 candidates | r2 candidates | r3 candidates | singles/pair/triple keys | r2 pools tried | r3 pools tried | **found** |
|---|---:|---:|---:|---|---:|---:|---:|
| M1120 | 238 | 1,513 | 4,625 | 234 / 1,364 / 4,176 | 1,029 | 567 | **0** |
| M1119 | 227 | 1,420 | 4,652 | 224 / 1,316 / 4,176 | 519 | 538 | **0** |

No direct insertion (Φ=0), no 1-for-2, 2-for-3 or r=3 augmenting set exists in M1120 (or M1119).
Conclusion: any move to M≥1121 from M1120 needs coordinated reconfiguration of ≥4 points.

## 3. Variance / void relocation coordinate descent from M1120 (`d6_variance_search.py`)

Move: relocate y∈I to an exclusive site x∉I with bare(x)=1 (unique conflict y); preserves M=1120
and independence. Best-improvement coordinate descent, bounded to 50 accepted moves / 25 s each.

| objective | accepted moves | Var before → after | min Φ before → after | #Φ<0.7 before → after | exclusive alts | Φ=0 sites | r≤2 augmenting | incremental-field error | time |
|---|---:|---|---|---|---:|---:|---:|---:|---:|
| var | 19 | 0.01856797 → **0.01696911** | 0.147489 → 0.147489 | 18,347 → 16,748 | 238 → 235 | 0 | 0 | 4.4e-16 | 25.7s |
| void | 17 | 0.01856797 → 0.02017116 | 0.147489 → 0.147489 | 18,347 → **20,078** | 238 → 245 | 0 | 0 | 4.4e-16 | 25.3s |

Both final same-size configurations are exact 0-conflict (both verifier methods pass in
`verify_round2_output.json`) and are saved as exploratory `config_d6_M1120_{var,void}.json`
(**not** record witnesses; M unchanged). After descent: no insertable site (Φ=0), no r≤2
augmenting set; the field minimum stayed 0.147489. Variance descent lowers variance/tightens the
field but creates no slack; void descent raises deep-void count to 20,078 but also raises variance
and creates no insertion site.

## 4. LNS code status (`lns_field.py`)

Implemented a void-guided LNS with a precomputed 729-neighbour table (cache in `/tmp`, deleted
after use) and three move types (void ball around low-bare-count sites, random k-point removal,
local blockers+random). Only short smoke tests were run: seed 101 → 855 iters/5.2 s, seed 102 →
1,348 iters/8.0 s, both final M=1120, gains=0. **No production LNS run and no M>1120 witness.**
(Per lead stop order, no new searches launched.)

## 5. Verification outputs

- `verify_round2_output.json` (my two-method exact verifier `verify_discrete.py`): START M1120 and
  both configs M1120 pass big-integer-bitmask and direct cyclic-Chebyshev; exact Fraction
  `M > 3.2588407547461085^6` is **False** (minimal M to beat baseline = 1198).
- `verify_shared_start_output.json` (shared `checks/verify_lower_and_quantum.py --witness START`):
  `ok=true`, `accepted=true`, 12 schema/conflict checks passed.
- No `.sha256` witness sidecar created for a new record; no new record exists. START's own sha256
  is `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` (matches START sidecar).

## 6. Files in this directory

Scripts: `lovasz_field.py`, `search_engine.py`, `verify_discrete.py` (Round-1 modules copied
unchanged), `d6_field_analysis.py`, `d6_augment_probe.py`, `d6_variance_search.py`, `lns_field.py`.
Outputs: `d6_field_analysis_output.json`, `d6_field_analysis_run.log`,
`d6_augment_probe_output.json`, `d6_augment_probe_run.log`, `d6_variance_search_output.json`,
`d6_variance_search_run.log`, `config_d6_M1120_var.json`, `config_d6_M1120_void.json`,
`verify_round2_output.json`, `verify_shared_start_output.json`, `README.md`, `submission.json`.
No `witness_d6_M*.json` (no improvement), no `__pycache__`/`.pyc`, `/tmp` NB cache deleted.
All Python used `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 7. Falsifier / blockers

- Falsifier for the negative evidence: exhibit an explicit 0-conflict d6 set of size >1120 passing
  both exact methods and shared verifier, or a site with Φ=0 / an augmenting set in M1120, or a
  relocation path reaching M>1120. Seed field statistics are exactly reproducible from
  `d6_field_analysis.py` (integer Q(c1) triples).
- Blockers: M1120 has no insertable void, no r≤3 augmenting set, and variance/void relocation
  cannot increase M; reaching M≥1121 appears to need ≥4-point coordinated moves or longer LNS.
  Production LNS was stopped before launch; no baseline-beating statement is made.
- **Closed-bucket check:** closest buckets 18, 35; not closed — constructive discrete lower-bound
  search in Z_7^6 via physical-space Lovász field, not an upper-bound spectral point; does not
  revive the closed single-vertex P_3^⊠d local-field variance floor (cited only as read-only
  provenance in Round 1).
