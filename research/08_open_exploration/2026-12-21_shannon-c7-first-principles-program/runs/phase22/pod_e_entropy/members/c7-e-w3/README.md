# c7-e-w3 — Phase 22: collision moments, quadratic `B₂` target, and obstruction to a moment/KKT proof of `R_J`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-134`) |
| Phase-22 target | analytic proof of `R_J=Σ−ln(E C_i)−target≥c n` via moments/variance/`−ln` expansion/KKT; or identify exact missing moment/KKT bound; test H/S62/p*/p2 |
| Status | `partial` — exact collision moments computed. **`B₂=Σ[z_i+z_i²/2]−target` with `z_i=1−E C_i` is a valid lower bound for `R_J`** (`−ln(1−z)≥z+z²/2`), positive on all tested candidates, minimum `+.04705074` at H n3 (linear `B₁=R₁=−.037884` fails there; quadratic term `+.084955` flips it). All tested `B₂>0`; no negative candidate. **No proof.** Critical correction: `K₂=B₂+½ΣVar(C_i)=ΣE[(1−C)+(1−C)²/2]−target` is a valid lower bound for **`R₂=E[−ln C]`**, but **not for `R_J`**; it can exceed `R_J` (S62 `.250644>.210745`; p2 `.265648>.234697`; p* `.301609>.252734`). Variance of `C_i` is not part of `R_J`; at H `Var=0` and `K₂=B₂`, so variance cannot rescue the worst point. Exact missing lemma: a global KKT/coordinate-compensation lower bound on `z_i=1−E C_i` (or `Σ(z_i+z_i²/2)`) relative to `E[a]ln(1/s)`. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Valid inequalities and correction on variance

`z_i:=1−E C_i∈[0,2/3]` (since `C_i∈[1/3,1]`). For `z∈[0,1)`,
```
−ln(E C_i)=−ln(1−z_i)= z_i+z_i²/2+z_i³/3+… ≥ z_i+z_i²/2.
```
Hence
`B₁:=Σ_i z_i−target ≤ B₂:=Σ_i(z_i+z_i²/2)−target ≤ R_J:=Σ_i−ln(E C_i)−target ≤ R₂≤H−L`.
`B₂` is a valid target for proving `R_J≥c n`; any proof `B₂≥c n` suffices. Higher z-only truncations `B_K=Σ_iΣ_{k≤K}z_i^k/k−target` are also valid lower bounds for `R_J`.

**Correction to a proposed variance strengthening:** raw moments of `C_i` satisfy
`E[(1−C_i)²]=z_i²+Var(C_i)`; so
`K₂:=Σ_i[z_i+½E(1−C_i)²]−target = B₂+½Σ_iVar(C_i)`.
Because `E[−ln C_i]≥(1−E C_i)+½E(1−C_i)²+…`, `K₂` is a lower bound for **`R₂=ΣE[−ln C_i]−target`**, not for `R_J`. Numerically `K₂>R_J` at S62/p2/p* (see table); the claimed inequality `B₂+½ΣVar≤R_J` is **false**. Variance may help a proof of `R₂`, but not of `R_J`; at H all `Var(C_i)=0`, so the entire H quadratic gain `.084955` is the `z_i²/2` term, not variance.

---

## 2. Moments and bounds (`01_moment_bounds.py` → `outputs/01_moment_bounds.json`)

All logs natural; `target=nΛln(1/s)`; `R_J` and `R₂` from exact sequential conditionals.

| point | n | `E C_i` | `Var(C_i)` | `B₁` | `B₂` | `K₂` | `R_J` | `R₂` |
|---|---:|---|---|---:|---:|---:|---:|---:|
| H u1 |3|`.587847,1,1`|`≈0,0,0`|**−.037884**|**+.047051**|+.047051|+.081251|+.081251|
| H s=.6 |3|`.533161,1,1`|≈0|+.004528|+.113497|+.113497|+.166621|+.166621|
| p1 |1|`.709737`|.051377|+.152402|+.194528|+.220217|+.20499990|+.263963|
| p2 |2|`.739722,.850667`|.042144,.036924|+.181092|+.226115|+.265648|+.23469653|+.311469|
| p1² |2|`.709737,.709737`|.051377 each|+.304804|+.389057|+.440434|+.40999981|+.527926|
| p1³ |3|`.709737×3`|.051377 each|+.457207|+.583585|+.660651|+.61499971|+.791889|
| p1⊗p2 |3|`.709737,.739722,.850667`|—|+.333494|+.420643|+.485865|+.43969643|+.575432|
| S62 n3 .6 |3|`.770136,.874110,.929762`|.032358,.035445,.023520|+.168173|+.204982|+.250644|+.21074461|+.287901|
| S65 n3 .6 |3|`.759284,.856054,.932274`|.032297,.041373,.022135|+.183900|+.225526|+.273428|+.23244166|+.315645|
| p* n3 .6 |3|`.831871,.859100,.890986`|.041501,.032433,.030474|+.219403|+.249405|+.301609|+.25273391|+.343801|
| S20 n2 .6 |2|`.803039,.880569`|.044401,.031824|+.163242|+.189770|+.227883|+.19338871|+.262098|
| uniform n1 |1|`.362994`|0|+.327236|+.530125|+.530125|+.703599|+.703599|
| uniform n3 |3|`.362994×3`|0|+.981709|+1.590374|+1.590374|+2.110798|+2.110798|
| H×H |6|two H copies|0|−.075768|+.094101|+.094101|+.16250242|+.16250242|

**Minima:** `B₂` min `+.04705074` at H n3 (H×H `.094101`; p1 `.194528`; p2 `.226115`; S62 `.204982`; p* `.249405`; S20 `.189770`). `R_J` min `.08125121` at H. All `B₂>0`; no negative R_J/B₂ found among these candidates. `B₁` fails only at H u1 (and H×H/direct sums: `−.037884·m`) in this table; H at s=.6 has `B₁=+.004528`.

Per-level H data: `z=(.41215282,0,0)`; `E[(1−C)^k]=(.41215282^k,0,0)` for k=1..4; z-only truncations `B₁=−.037884`, `B₂=.047051`, `B₃=.070388`, `B₄=.077602`, `R_J=.081251`. At S62 the z-series/`K₂` values: `B₁=.168173`, `B₂=.204982` (valid for R_J), `K₂=.250644` (R₂ only); raw-moment truncations vs R₂: `K₁=.168173`, `K₂=.250644`, `K₃=.274214`, `K₄=.282324`, `R₂=.287901`.

---

## 3. Analytic proof attempt for `B₂≥c n`; exact obstruction

### 3.1 Per-coordinate/prefix inequality fails

For a conditional row on ≤3 symbols, let `p=Pr(adjacent|prefix)`, diagonal `1−p`, adjacent masses `u,v`, `p=u+v`. Then
`z=1−C=2p(1−p)+2uv ≥2p(1−p)` (equality when one adjacent direction is absent); `z≤2p−1.5p²` (split `u=v=p/2`). If `u=v=0` (diagonal deterministic) or one neighbor only? At `p=1` deterministic adjacent, `z=0`. The energy share at that prefix is `p ln(1/s)`.

Even the minimal-`z` quadratic expression `h(p)=2p(1−p)+½[2p(1−p)]²−p ln1/s` is negative for `p>p*≈.75187` (u1), and equals `−ln(1/u1)=−.58886<0` at `p=1`. Hence no pointwise inequality `z+z²/2≥p ln1/s+c` can hold for all prefixes. H attains the extreme: levels i=1,2 have conditional rows deterministic-adjacent on a portion of prefixes (`C=1,z=0`), while their energy shares are `.150012` each; i=0 has `z=.412153`, `z+z²/2=.497063` and covers the total target `.450037`. S62/S65 also have negative per-level margins in the linear/earlier decomposition (Phase 17). Thus any proof must be **global/cross-coordinate**.

### 3.2 Why KKT/support/energy do not yet close it

- KKT `W^{⊗n}p≥m1` (equality on support), `m=p^TWp`, coverage and p_x≤m control the distribution/energy but give no inequality relating the **mean conditional collision** `E C_i` (or `z_i`) to the energy target `E[a]ln(1/s)`; H is a boundary point with deterministic rows, so ordinary Hessian/tangent convexity is unavailable.
- `q_i` support≤3 and `C_i∈[1/3,1]` give only `z_i∈[0,2/3]`; `z_i` can vanish at positive-probability prefixes (H i=1,2), so summing per-prefix bounds cannot work. A potential/prefix-compensation inequality is needed, e.g. `S_L=Σ_{i≤L}[z_i+z_i²/2−p_i ln1/s]≥φ(L)` along every path; empirical prefix sums at H `(0.347,0.197,0.047)>0` but no drift proof from KKT exists.
- The z-only expansion `B_K` uses only means `E C_i`; variance/second moments of `C_i` are not in `R_J` (they strengthen `R₂` via `K₂` only). At H variance is zero and `B₂` is the only active quadratic gain; so a variance-based proof cannot establish `R_J` positivity at the worst point.
- `R_J` vs `R_full`/`R_rep` not ordered; `B₂` is a relaxation of `R_J`, so proving `B₂≥c n` is no harder than `R_J` (and strictly easier at non-deterministic points), but still open. No negative `R_J`/`B₂`/`K₂` found; no below-H `B₂` found.

### 3.3 Exact missing lemma

Prove for all u1-face/window global minimizers
```
B₂=Σ_i[z_i+z_i²/2] ≥ E[a] ln(1/s) + c n,   z_i=1−E C_i,
```
or even `B₂≥0` (some c). Equivalently a global compensation/potential inequality lower-bounding `Σ z_i` and `Σ z_i²` (mean conditional collision deviations) by `E[a]ln(1/s)`, with deterministic-adjacent prefixes (z=0, positive energy share) paid by earlier branching. No such inequality follows from KKT/support/energy at present. If one instead proves `K₂≥c n` for the valid R₂ bound, variance adds help, but H still requires the `B₂` estimate; `K₂` positivity is confirmed numerically (`≥.04705`) but unproved.

If uniform `B₂≥c n` (or `R_J/R₂≥c n`) is proved, then `H−L≥c n`, `TRMI(c/lnθ)>0`, conditional `Θ<θ` via Phase 7. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase22/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_moment_bounds.py` → `outputs/01_moment_bounds.json`, `outputs/01_run.log` | exact C_i moments, variances, `E[(1−C)^k]`, pair covariances; `B₁,B₂,K₂,R_J,R₂`; validity flags; candidate table |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter used; read-only inputs: phase-0 w1 `n2_minimizers.json`, exact `c1_exact_check.py`; previous phase outputs. No pycache/network/writes outside this member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| `B₂=Σ(z_i+z_i²/2)−target≤R_J` valid; `B₁` fails at H (`−.037884`), `B₂` positive all tested (min H `+.04705074`); quadratic term at H `.084955` | exact/numeric | §1–2; `01_moment_bounds.json` |
| `K₂=B₂+½ΣVar(C_i)=ΣE[(1−C)+(1−C)²/2]−target≤R₂`, **not** ≤R_J in general (S62 .250644>.210745; p2 .265648>.234697; p* .301609>.252734); at H Var0 and K₂=B₂ | correction/proof | §1–2 |
| Exact moments and variances at H/Hdef/S62/S65/p*/p2/S20/uniform/H×H; all B₂/R_J positive; no negative found | numeric | §2 |
| Pointwise `z+z²/2≥p ln1/s` fails for p>≈.75187; deterministic adjacent p=1 gives z=0, negative margin; H levels i1,2 explicitly; global compensation required | exact obstruction | §3.1 |
| No KKT/support/energy relation to E C_i/z_i; variance not usable for R_J; prefix potential empirical only | obstruction | §3.2 |
| Uniform proof B₂≥c n or R_J≥c n; exact missing global moment/KKT bound | **OPEN** | §3.3; blocker |
| Any Θ(C7) corridor movement | none | — |
