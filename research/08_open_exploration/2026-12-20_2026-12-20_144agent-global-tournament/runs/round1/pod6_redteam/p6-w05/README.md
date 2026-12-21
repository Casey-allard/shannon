# p6-w05 — Species-2 gate: submultiplicativity direction & coupling/loophole audit

- **Pod / agent:** Pod 6 (`pod6_redteam`), worker `p6-w05`.
- **Status:** `computer-assisted (exact arithmetic)` — 27 deterministic black-box
  probes of the shared verifier, all with exact IEEE-754 double inputs and
  deterministic outcomes (`assertions_passed=47`, `assertions_failed=0`).
- **Files:** [script.py](script.py), [output.json](output.json), [submission.json](submission.json), this README.
- **Reproduce from the repository root:**
  ```
  export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
  D=research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w05
  python3 -B -W error "$D/script.py" > "$D/output.json"
  ```
- **Method:** every probe writes a temporary `manifest.json` + `evaluate.py` and
  invokes `checks/verify_candidate.py` in a **subprocess** with `--json-out`.
  The verifier is never imported. `output.json` is the exact captured stdout
  (no timestamps, temporary paths, or wall-clock values, so it is deterministic).
- **Provenance:** verifier sha256
  `d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539` (also
  recorded in `output.json`); script sha256
  `0fefe24e00c8532929127a1a3e56ef94a9cd2e9b60158cf64efa4ab5ba464aa1`;
  output.json sha256
  `c76c146bf95460f35c7738f93a0910fb9696e3bdf862622a5ea1a30eb0681bd9`.

---

## 1. Exact inequalities the shared Species-2 gate checks

The verifier is `checks/verify_candidate.py` (`GATE_VERSION = 2026-12-20-v1`).
For a well-formed Species-2 manifest the gate produces **26 checks**: 9 metadata,
3 runtime/output-envelope, 4 `output.values`/`species` checks, and these **10
inequality checks** (plus `output.json` parse):

| Check ID | Condition actually enforced | Direction / tolerance |
|---|---|---|
| `gate1.validity.Kbar_2` | `Kbar_2 >= 2` | lower bound, `m - 1e-12` |
| `gate1.validity.Kbar_3` | `Kbar_3 >= 3` | lower bound, `m - 1e-12` |
| `gate1.validity.Kbar_4` | `Kbar_4 >= 4` | lower bound, `m - 1e-12` |
| `gate1.submultiplicative.C5_sq` | `C5_sq <= C5*C5` | **upper bound only**, `+1e-12` |
| `gate1.submultiplicative.C7_sq` | `C7_sq <= C7*C7` | **upper bound only**, `+1e-12` |
| `gate1.submultiplicative.C7_x_Cbar7` | `C7_x_Cbar7 <= C7*Cbar7` | **upper bound only**, `+1e-12` |
| `gate2.C5` | `C5 >= sqrt(5)` | lower bound, `-1e-12` |
| `gate3.C7_below_vartheta` | `C7 < vartheta(C7) = 3.3176672073940954...` | strict, no tolerance |
| `gate3.Cbar7_above_vartheta` | `Cbar7 > 7/vartheta(C7) = 2.109916264174742...` | strict, no tolerance |
| `complement_duality.C7_Cbar7` | `C7*Cbar7 >= 7` | lower bound, `-1e-9` |

There is **no other inequality check**. `output.values_present` requires the
nine keys `Kbar_2,Kbar_3,Kbar_4,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`;
`output.values_finite` requires them to be finite numbers. **Extra keys in
`output.values` are never inspected or rejected.** The gate has no notion of a
value being computed from a functional on a graph; arbitrary constants suffice.

### What is NOT checked (summary)

The map-proved necessary relations absent from the gate are catalogued in
`output.json` as `gate_missing_or_unchecked_relations` (M1–M14) and summarized
in §4. The headline omissions:

1. **No lower validity bounds** on the three product keys:
   `phi(C5^2) >= 5`, `phi(C7^2) >= 10`, `phi(C7 x Cbar7) >= 7`.
2. **No equality/multiplicativity** on the `<=`-checked products (only the `<=`
   half is checked; a Vrana spectral point satisfies `(S2) phi(G x H)=phi(G)phi(H)`).
3. **No upper bound / normalization on `Kbar_m`** (`phi(Kbar_m)=m`), and no
   monotonicity or product relation among the `Kbar` values, e.g.
   `phi(Kbar_4) <= phi(Kbar_2)^2` (because `Kbar_2 x Kbar_2 = Kbar_4`).
4. **No check of any strong product other than the three listed**: not `C5^3`,
   `C7^3`, `C7 x C5`, `Cbar7^2`, `C5 x Cbar7`, etc.
5. **No co-homomorphism monotonicity**: not `phi(Cbar7) <= phi(C5) <= phi(C7)`,
   and no `C5/Cbar7` ordering.
6. **No fractional-clique-cover caps**: not `phi(C5) <= 2.5`, not
   `phi(Cbar7) <= 7/3`.
7. **No lower validity bound on `C7`**: not `phi(C7) >= 3.258840066218353`
   (nor `>= alpha(C7)=3`). Gate 3 bounds `C7` only from above.
8. **`C7 <= 7` is not a gap**: Gate 3 already gives `C7 < vartheta(C7) < 3.32 < 7`.
9. **No coupling between `Kbar_m` and `C5`/`C7`** exists as a proved relation;
   this is a structural gate gap / heuristic observation, not a violated theorem.

---

## 2. Direct answer to assignment (e): the requested table does NOT violate the squeeze

Table `e1_prompt_table_C7_3p31_Cbar7_2p12_C5_sqrt5`:

```
Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0,
C5=2.23606797749979 (sqrt5), C7=3.31, Cbar7=2.12,
C5_sq=5.000000000000001, C7_sq=10.956100000000001, C7_x_Cbar7=7.017200000000001
```

- **Gate result: PASS** (`exit 0`, `failed_checks=[]`; all 26 checks pass).
- **Map §4 line 83 squeeze check** (`7/phi(C7) <= phi(Cbar7) <= phi(C5) <= 2.5`):
  - `7/3.31 = 2.1148036253776437 <= 2.12` — holds (margin `+0.00519637`).
  - `2.12 <= sqrt5 = 2.23606797749979` — holds (margin `+0.11606798`).
  - `sqrt5 <= 2.5` — holds (margin `+0.26393202`).
  - Also `C5 <= C7` holds (`sqrt5 <= 3.31`).
- **Verdict: NO squeeze violation.** The table is inside the scalar target
  window; it violates none of the map-proved necessary inequalities checked
  here. (This does not make it a real spectral point — it is a synthetic table.)

Gate-passing tables that **do** violate the squeeze (both PROVED-NECESSARY):

| Witness | Passing table (9 required keys) | Violated map §4 line 83 inequality |
|---|---|---|
| `e2_Cbar7_above_C5_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.258840066218353, Cbar7=2.3, C5_sq=5.000000000000001, C7_sq=10.62003857719004, C7_x_Cbar7=7.495332152302212` | `phi(Cbar7) <= phi(C5)` fails: `2.30 > 2.2360679`; all other chain terms hold (`7/3.25884=2.1480 <= 2.30`, `C5<=2.5`, `C5<=C7`). |
| `e3_C5_above_2.5_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.75, C7=3.31, Cbar7=2.12, C5_sq=7.5625, C7_sq=10.956100000000001, C7_x_Cbar7=7.017200000000001` | `phi(C5) <= 2.5` fails: `2.75 > 2.5`; `Cbar7<=C5`, `C5<=C7`, `7/C7<=Cbar7` hold. |

The leftmost squeeze term `7/phi(C7) <= phi(Cbar7)` **is** enforced, exactly by
`complement_duality.C7_Cbar7` (to tolerance `1e-9`). The middle term
`phi(Cbar7) <= phi(C5)` and right cap `phi(C5) <= 2.5` have **no check ID at
all**. (Additional gate-passing squeeze-consistent table `d5` violates the
stronger framework cap `phi(Cbar7) <= 7/3`.)

---

## 3. Loopholes: exact passing tables, observed check IDs, classification

Every "passing" table below returned verifier `exit 0`, `passed: true`,
`failed_checks: []`, and all 26 checks `true`. "Check IDs" lists the existing
gate checks relevant to the exploited keys (all pass) and notes the missing ID.
The per-case full check outcomes and `observed` values are in `output.json`
under `cases[*].core_inequality_checks` and `gate_check_results`.

### L1 — One-sided direction: supermultiplicative rejected, tiny/zero accepted
**(a) of assignment; PROVED-NECESSARY violations**

Rejected controls (show the `<=` direction is enforced):

| Case | Changed value | Verifier result / failed check ID |
|---|---|---|
| `a1_supermultiplicative_C5_sq_rejected` | `C5_sq=5.010000000000001` (`C5^2+0.01`) | exit 2; `failed_checks=["gate1.submultiplicative.C5_sq"]` |
| `a2_supermultiplicative_C7_sq_rejected` | `C7_sq=10.899999999999999` (`C7^2+0.01`) | exit 2; `failed_checks=["gate1.submultiplicative.C7_sq"]` |
| `a3_supermultiplicative_C7_x_Cbar7_rejected` | `C7_x_Cbar7=7.009999999999999` (`C7*Cbar7+0.01`) | exit 2; `failed_checks=["gate1.submultiplicative.C7_x_Cbar7"]` |

Accepted strictly submultiplicative tables (**PASS**, `failed_checks=[]`):

| Case | Exact passing table (9 keys) | Check IDs that pass | PROVED-NECESSARY violations |
|---|---|---|---|
| `a4_submultiplicative_tiny_positive_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=1e-300, C7_sq=1e-300, C7_x_Cbar7=1e-300` | `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`, `gate1.submultiplicative.C7_x_Cbar7` pass; no lower-bound check ID exists | `phi(C5^2)>=5`, `phi(C7^2)>=10`, `phi(C7 x Cbar7)>=7` (validity `phi>=alpha`); also `(S2)` equality |
| `a5_submultiplicative_zero_accepted` | same but `C5_sq=0.0, C7_sq=0.0, C7_x_Cbar7=0.0` | same | same |

Classification: **PROVED-NECESSARY**. A genuine spectral point/upper-bound
functional has `phi(G) >= Theta(G) >= alpha(G)`; `alpha(C5^2)=5`,
`alpha(C7^2)=10` (map §3), and `alpha(C7 x Cbar7) >= 7` (diagonal `{(i,i)}` is
independent: distinct `i,j` cannot be adjacent in both `C7` and `Cbar7`). For
full Vrana spectral points, `(S2) phi(G x H)=phi(G)phi(H)` (map §5; theory
notes) is also violated. Scope note: if "Species 2" were read literally as
only the one-sided submultiplicative class of map §1 Gate 1, the equality part
is a scope gap, but the validity lower bounds still hold for any capacity upper
bound.

### L2 — Garbage negative product values accepted
**(b) of assignment; PROVED-NECESSARY violations**

Each table is the base table with one product key replaced:

| Case | Exact passing table (9 keys) | Check IDs that pass | PROVED-NECESSARY violation |
|---|---|---|---|
| `b1_negative_C5_sq_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=-1.0, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999` | `gate1.submultiplicative.C5_sq` passes (`-1 <= C5^2`); no lower-bound ID | `phi(C5^2) >= alpha(C5^2)=5`; `(S2)` equality |
| `b2_negative_C7_sq_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=5.000000000000001, C7_sq=-7.0, C7_x_Cbar7=6.999999999999999` | `gate1.submultiplicative.C7_sq` passes; no lower-bound ID | `phi(C7^2) >= alpha(C7^2)=10`; `(S2)` equality |
| `b3_negative_C7_x_Cbar7_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=-3.5` | `gate1.submultiplicative.C7_x_Cbar7` passes; no lower-bound ID | `phi(C7 x Cbar7) >= 7`; `(S2)` equality |

Classification: **PROVED-NECESSARY** (validity lower bounds; product equality
for spectral points). Root cause: the three `gate1.submultiplicative.*` checks
are upper bounds only; any negative number satisfies them.

### L3 — `Kbar_m`: unbounded above, uncoupled, non-monotone, violates Kbar submultiplicativity
**(c) of assignment; PROVED-NECESSARY for spectral points (map §1 lists only `>= m`)**

| Case | Exact passing table (9 keys) | Check IDs that pass | PROVED-NECESSARY violations |
|---|---|---|---|
| `c1_Kbar_unbounded_above_accepted` | `Kbar_2=1000000.0, Kbar_3=1000000000000.0, Kbar_4=1e+18, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999` | `gate1.validity.Kbar_2`, `Kbar_3`, `Kbar_4` pass; no upper/coupling ID | `phi(Kbar_2)=2`, `phi(Kbar_3)=3`, `phi(Kbar_4)=4` normalization; also `phi(Kbar_4) <= phi(Kbar_2)^2` fails (`1e18 > 1e12`) |
| `c2_Kbar_4_gt_Kbar_2_squared_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=100.0, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999` | Kbar validity checks pass; no upper/submultiplicativity ID | `phi(Kbar_4)=4` normalization; `phi(Kbar_4) <= phi(Kbar_2)^2 = 4` fails (`100 > 4`), since `Kbar_2 x Kbar_2 = Kbar_4` |
| `c3_Kbar_not_monotone_accepted` | `Kbar_2=10.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999` | Kbar validity checks pass | `phi(Kbar_2)=2` normalization; `phi(Kbar_2) <= phi(Kbar_3)` fails (`10 > 3`) |

Classification: **PROVED-NECESSARY** for Vrana spectral points: `(S1)+(S4)`
force `phi(Kbar_m)=m` exactly (theory notes line 68), subgraph/co-homomorphism
monotonicity forces `Kbar_2 <= Kbar_3 <= Kbar_4`, and map §1 line 10
submultiplicativity forces `phi(Kbar_4) <= phi(Kbar_2)^2` via
`Kbar_2 x Kbar_2 = Kbar_4`. The literal map §1 line 10 only writes
`phi(Kbar_m) >= m`, so the upper/normalization part is a **gate-spec omission**.
`Kbar_m` being unrelated to `C5/C7` is **HEURISTIC/NOT-PROVED** (no displayed
theorem couples them; the gate merely never tries).

### L4 — No check of `C5^3`, `C7^3`, `C7 x C5`, `Cbar7^2`, etc.; extra keys ignored
**(d) of assignment; PROVED-NECESSARY global submultiplicativity, shown via ignored extra keys**

`d1_extra_products_ignored_accepted` — passing required table = base table
(`Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999`)
**plus ignored extra keys**:
```
C5_cube=1e9, C7_cube=1e9, C7_x_C5=1e9, Cbar7_sq=1e9, Cbar7_cube=1e9, C5_x_Cbar7=1e9
```
- Gate result: **PASS**, `failed_checks=[]`.
- `check_ids_mentioning_extra_keys = []`; gate check count stays 26 (identical
  check IDs to base).
- The three existing product checks (`gate1.submultiplicative.C5_sq`,
  `gate1.submultiplicative.C7_sq`, `gate1.submultiplicative.C7_x_Cbar7`) still
  pass.
- If the extra keys are read as the same functional's values, **PROVED-NECESSARY**
  violations result (map §1 line 10 submultiplicativity for all `G,H`):
  `C5_cube > C5^3 ≈ 11.1803`, `C7_cube > C7^3 ≈ 35.937`,
  `C7_x_C5 > C7*C5 ≈ 7.3790`, `Cbar7_sq > Cbar7^2 ≈ 4.4995`,
  `Cbar7_cube > Cbar7^3 ≈ 9.544`, `C5_x_Cbar7 > C5*Cbar7 ≈ 4.742`.
- Structural point: the required nine keys do not define values on any other
  graph, so the gate cannot certify global submultiplicativity at all. No check
  ID exists for `C5^3`, `C7^3`, `C7⊠C5`, `Cbar7^2`, `Cbar7^3`, `C5⊠Cbar7`.

### L5 — No monotonicity / ordering / upper caps
**(d) of assignment; PROVED-NECESSARY**

| Case | Exact passing table (9 keys) | Check IDs that pass | PROVED-NECESSARY violations |
|---|---|---|---|
| `d2_Cbar7_gt_C5_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.3, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=7.589999999999999` | all; relevant: `gate1.submultiplicative.C7_x_Cbar7`, `complement_duality.C7_Cbar7` | `phi(Cbar7) <= phi(C5)` (map §4 line 83) fails: `2.30 > 2.2360679` |
| `d3_C5_gt_C7_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=3.3, C7=3.26, Cbar7=2.2, C5_sq=10.889999999999999, C7_sq=10.6276, C7_x_Cbar7=7.172` | all | `phi(C5) <= phi(C7)` (co-homomorphism monotonicity, map §4 line 80) and `phi(C5) <= 2.5` (map §4 line 83) |
| `d4_C5_above_2.5_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.6, C7=3.3, Cbar7=2.121212121212121, C5_sq=6.760000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999` | all | `phi(C5) <= 2.5` only (chain left/middle hold) |
| `d5_Cbar7_above_7over3_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.5, C7=3.3, Cbar7=2.5, C5_sq=6.25, C7_sq=10.889999999999999, C7_x_Cbar7=8.25` | all | `phi(Cbar7) <= 7/3` (framework: every spectral point `<= chi_bar_f`; theory notes lines 69–72) fails: `2.5 > 2.3333`; note the map §4 displayed squeeze still holds (`Cbar7<=C5=2.5`, `C5<=2.5`) |

Classification: **PROVED-NECESSARY** (basis as listed; `d5` is a framework
theorem stronger than the map §4 displayed chain). No check ID exists for any
of `Cbar7 <= C5`, `C5 <= C7`, `Cbar7 <= C7`, `C5 <= 2.5`, `Cbar7 <= 7/3`.

### L6 — No lower validity bound on `C7`
**(extra finding, same family as (b)/(d); PROVED-NECESSARY)**

| Case | Exact passing table (9 keys) | Check IDs that pass | PROVED-NECESSARY violations |
|---|---|---|---|
| `d6_C7_below_certified_Theta_lower_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.25, C7=3.2, Cbar7=2.2, C5_sq=5.0625, C7_sq=10.240000000000002, C7_x_Cbar7=7.040000000000001` | all 26; `gate3.C7_below_vartheta`, `complement_duality.C7_Cbar7` pass | `phi(C7) >= Theta(C7) >= 3.258840066218353` (map lines 4, 82–89 target window) fails: `3.2 < 3.25884`; all other bounds (incl. `C7_sq>=10`) hold |
| `d7_C7_below_alpha_accepted` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.8, C7=2.5, Cbar7=2.8, C5_sq=7.839999999999999, C7_sq=6.25, C7_x_Cbar7=7.0` | all 26 | `phi(C7) >= alpha(C7)=3` and `>= 3.25884`; also `C5>C7`, `Cbar7>C7`, `C5>2.5`, `Cbar7>7/3`, `C7_sq<10` |

Classification: **PROVED-NECESSARY** (validity `phi >= Theta`; certified Lean
lower bound). Gate 3 constrains `C7` only from above; there is no lower-bound
check ID on `C7`.

### L7 — Notes on the remaining assignment items

- **`C5/Cbar7` relation:** the only proved ordering is `phi(Cbar7) <= phi(C5)`
  (M8/M13; witness `e2`); the gate has no check ID for it and none for any
  `C5/Cbar7` ratio.
- **No upper bound like `C7 <= 7`:** vacuous — `gate3.C7_below_vartheta`
  already enforces `C7 < 3.317667... < 7`. The missing upper bounds are those on
  `Kbar_m` (L3), `C5` (`<=2.5`, L5), `Cbar7` (`<=7/3`, L5), and on product
  sizes absolute (not relative to `C5^2` etc.).
- **Tolerances:** the gate allows `+1e-12` excess for each submultiplicativity
  inequality, `-1e-12` below `sqrt5`, and a `1e-9` deficit on
  `C7*Cbar7 >= 7`. A tiny supermultiplicative excess within `1e-12` would pass.
- **Gate 3 strictness works:** `C7 = vartheta` or `Cbar7 = 7/vartheta` is
  rejected (negative controls `n1`, `n2`).

---

## 4. Classification summary: PROVED-NECESSARY vs HEURISTIC

| Finding | Classification | Basis |
|---|---|---|
| Tiny/zero/negative product keys accepted (`a4`,`a5`,`b1`–`b3`) | **PROVED-NECESSARY violation** | Validity `phi(G) >= alpha(G)`: `alpha(C5^2)=5`, `alpha(C7^2)=10`, `alpha(C7 x Cbar7)>=7`; plus `(S2)` equality for spectral points |
| `Kbar_m` unbounded above; `Kbar_4>Kbar_2^2`; non-monotone (`c1`–`c3`) | **PROVED-NECESSARY violation** for spectral points | Normalization `phi(Kbar_m)=m` from `(S1)+(S4)`; monotonicity `(S3)`; `Kbar_2 x Kbar_2 = Kbar_4` submultiplicativity. Literal map §1 states only `>= m`, so normalization is a gate-spec omission |
| `Kbar_m` unrelated to `C5/C7` | **HEURISTIC / NOT-PROVED** | No displayed theorem couples them beyond individual normalization; missing structural coupling only |
| Unchecked products `C5^3`, `C7^3`, `C7 x C5`, `Cbar7^2`, ... (`d1`) | **PROVED-NECESSARY violation** if extra keys are function values | Map §1 line 10 global strong-product submultiplicativity; gate ignores extra keys and has no key for these graphs |
| `phi(Cbar7) > phi(C5)` (`d2`,`e2`); `phi(C5) > phi(C7)` (`d3`) | **PROVED-NECESSARY violation** | Map §4 lines 80–83 exact co-homomorphisms `Cbar7 <= C5 <= C7` and monotonicity |
| `phi(C5) > 2.5` (`d3`,`d4`,`e3`) | **PROVED-NECESSARY violation** | Map §4 line 83 complement squeeze; `chi_bar_f(C5)=5/2` |
| `phi(Cbar7) > 7/3` (`d5`,`d7`) | **PROVED-NECESSARY violation** | Framework theorem `phi(G) <= chi_bar_f(G)`; `chi_bar_f(Cbar7)=7/3` (theory notes lines 69–72); not in displayed line-83 chain |
| `phi(C7) < 3.258840066218353` or `<3` (`d6`,`d7`) | **PROVED-NECESSARY violation** | Validity `phi >= Theta >= 3.258840066218353`; map lines 4, 82–89 target window |
| `C7 <= 7` "missing upper bound" | **HEURISTIC / VACUOUS** | Implied by `gate3.C7_below_vartheta` (`C7 < 3.31767 < 7`) |
| Extra output keys ignored | **HEURISTIC / ENVELOPE GAP** | Gate only checks presence/finiteness of nine required keys; open-world output schema |

---

## 5. Negative controls (checked directions are genuinely enforced)

| Case | Exact table (9 keys) | Verifier result / failed check IDs |
|---|---|---|
| `base_legal_control` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999` | PASS, exit 0, `failed_checks=[]` |
| `n1_C7_at_vartheta_rejected` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.4, C7=3.317667207394096, Cbar7=2.2, C5_sq=5.76, C7_sq=11.006915699018139, C7_x_Cbar7=7.2988678562670115` | exit 2; `["gate3.C7_below_vartheta"]` |
| `n2_Cbar7_at_threshold_rejected` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.4, C7=3.31, Cbar7=2.109916264174742, C5_sq=5.76, C7_sq=10.956100000000001, C7_x_Cbar7=6.983822834418397` | exit 2; `["gate3.Cbar7_above_vartheta","complement_duality.C7_Cbar7"]` |
| `n3_complement_duality_below_7_rejected` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23606797749979, C7=3.3, Cbar7=2.115, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=6.979500000000001` | exit 2; `["complement_duality.C7_Cbar7"]` |
| `n4_C5_below_sqrt5_rejected` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, C5=2.23, C7=3.3, Cbar7=2.121212121212121, C5_sq=4.9729, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999` | exit 2; `["gate2.C5"]` |
| `n5_Kbar4_below_4_rejected` | `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=3.99, C5=2.23606797749979, C7=3.3, Cbar7=2.121212121212121, C5_sq=5.000000000000001, C7_sq=10.889999999999999, C7_x_Cbar7=6.999999999999999` | exit 2; `["gate1.validity.Kbar_4"]` |

---

## 6. Exact vs numerical

- **Exact / deterministic:** every probe is a fixed table of IEEE-754 doubles
  (with `sqrt5` and `vartheta` computed from the same formulas as the verifier)
  and the verifier is a deterministic pure-Python comparison program. All 27
  pass/fail outcomes and all 47 assertions are exact reproductions of the
  shared gate's `passed` / `failed_checks` fields (the only nondeterministic
  fields of the raw gate result, `evaluated_at_utc` and runtime, are not copied
  into `output.json`). Margins for every intentional violation are `>= 0.005`
  except the certified-lower-bound witness `e2` (exact equality on the lower
  bound, violation of a different inequality) and `d6` (`0.05884` below).
- **Proved-necessary labels:** cited to the written proofs in
  `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (§1 line 10, §3 `alpha(C7^2)=10`,
  §4 lines 80–89) and the Vrana framework notes
  `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_audit.md`
  §1 (lines 36–80) and `literature.md` §2.2. No new theorem is claimed.
- **What is killed / found:** the shared Species-2 gate is a valid filter for
  the ten listed inequalities but certifies **neither** validity/lower bounds
  on the product keys or `C7`, **nor** global submultiplicativity beyond three
  instances, **nor** the map §4 line 83 squeeze terms `phi(Cbar7)<=phi(C5)` and
  `phi(C5)<=2.5`, **nor** monotonicity/normalization of `Kbar_m`. The requested
  table `C7=3.31, Cbar7=2.12, C5=sqrt5` passes the gate and satisfies the full
  displayed squeeze; it is **not** a squeeze counterexample.

---

## 7. Machine-readable output index (`output.json`)

- `gate_checked_inequalities` — exact 12-entry list (envelope + 10 inequalities).
- `gate_missing_or_unchecked_relations` — M1–M14 with classification/basis/witness.
- `verdict_on_prompt_table_e` — full numeric squeeze check for `e1`, plus `e2`,`e3` witnesses.
- `cases` — all 27 records: `table`, `extra_keys`, `observed_gate_passed`,
  `observed_failed_checks`, `gate_check_results` (26 IDs → bool),
  `core_inequality_checks` (ID, passed, observed, required),
  `proved_necessary_violations` (code, classification, relation, value, bound,
  basis, scope), `violation_codes`, `check_ids_mentioning_extra_keys`.
- `violations_by_case`, `summary` — counts, passing/failing lists, 47/47 assertions.
