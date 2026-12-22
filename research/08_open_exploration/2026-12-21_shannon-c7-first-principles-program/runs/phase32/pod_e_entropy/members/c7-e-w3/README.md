# c7-e-w3 — Phase 32: support-conditioned mean+variance envelope closes `R2>0` at the n9 best-R2 crystal; uniform gap remains

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-164`) |
| Phase-32 target | `Y_i=−ln C_i∈[0,ln s_i]`; sharp mean+variance envelope `G(μ,v;L)` with `L=ln3`; support-aware refinement/higher moments; prove `Σg_i≥.02082257` at n9 and all crystals or identify obstruction |
| Status | `partial` — **root `L=ln3` envelope reproduced and confirmed insufficient**: at n9 baseline `ΣG=.019878462866` vs actual Jensen gap `.027113328867` (and `R_J+ΣG=−.000944107234<0`). **New valid support-conditioned envelope** `\bar G`: within each prefix-support class `s=1,2,3` use conditional moments `μ_s,v_s` and range `[0,ln s]`; `\bar G_i=μ_i+lnΣ_s a_{i,s} exp(G(μ_{i,s},v_{i,s};\ln s)−μ_{i,s})`. It is a valid lower bound for `g_i`. At n9 baseline `Σ\bar G=.027110716433`, only `2.6124e−6` below the actual gap, and **`R_J+Σ\bar G=+.006288146333>0`**, so this support-aware refinement **certifies `R2>0` at the n9 best-R2 crystal** (robust margin `.006288`; float64, no interval certificate). Remaining tiny residual is level4 support-2 internal variance (`Y∈[0,ln2]` not fully exploited; third moment/atom structure would close it, not needed for positivity). No uniform analytic bound across all crystals: \bar G depends on exact per-support-class moments; proving `Σ\bar G≥−R_J` for all crystals or a distribution-free lower bound remains open. No counterexample. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Setup and sharp `G(μ,v;L)` verification

`Y_i=−ln C_i`, `C_i∈[1/3,1]`, `Y_i∈[0,ln3]`; `g_i=E[Y_i]+ln E[e^{−Y_i}]=E[Y_i]+ln E[C_i]≥0`; `R2=R_J+Σg_i`. For `Y∈[0,L]` with `E Y=μ`, `Var Y=v`, the sharp lower envelope is
`G(μ,v;L)=ln[(d² e^{v/d}+v e^{−d})/(d²+v)]`, `d=L−μ`.
This is `μ+ln(min E[e^{−Y}])`; the extremal measure is supported on ≤3 points (endpoints and an interior atom). Independently checked against a 4001–20001-point linear-program moment solver at random `(μ,v)`: `max|G_formula−G_LP|=5.7e−8` (LP discretization), confirming the formula (the earlier concern about `e^{v/d}` direction was numerical reading; formula is correct).

At n9 best-R2 shear, per-level exact `C_i` distributions were computed from the 39-offset `D=K⊥∩{0,±1}^9` trie (weights `W_d/Z`, `Z=2.4159773526`):

| level | `EC_i` | `E[Y_i]` | `Var(Y_i)` | `g_i` | `G(.;ln3)` | max support s | support mass s=1/2/3 |
|---:|---:|---:|---:|---:|---:|---:|---|
|1|.650216817|.430449407|0|0|0|3|0/0/1|
|2|.819798773|.20101580|.00479871|.002319437|.001819287|3|0/.2070/.7930|
|3|.610892988|.51011494|.02992228|.017281464|.012555849|3|.1002/.1713/.7285|
|4|.818746807|.20070692|.00145749|.000726528|.000552130|3|0/.4640/.5360|
|5|1|0|0|0|0|1|1/0/0|
|6|.735823056|.31355150|.01261325|.006785900|.004951196|3|.1002/.1456/.7542|
|7|1|0|0|0|0|1|1/0/0|
|8|1|0|0|0|0|1|1/0/0|
|9|1|0|0|0|0|1|1/0/0|

`R_J=−.020822570100`, `R2=+.006290758767`, actual `Σg_i=.027113328867`; **root envelope** `ΣG(.;ln3)=.019878462866` (73.3% of gap), `R_J+ΣG=−.000944107234<0`, `c_env=−.000104901`. Since every non-deterministic level attains support size3, per-level `L_i=ln(max_s_i)` gives no improvement (same `.019878462866`). `L=ln7` (earlier) is weaker.

---

## 2. Support-conditioned envelope `\bar G` (new valid refinement)

At level `i`, prefixes have conditional support size `s_i(prefix)∈{1,2,3}`; let `a_{i,s}` be the probability mass of prefixes with support `s`, and let `μ_{i,s},v_{i,s}` be conditional mean/variance of `Y_i` within that class. Since `Y_i∈[0,ln s]` on support class `s` (`s=1⇒Y=0`), we have for each `s`:
`E[e^{−Y_i}|s] ≥ exp(G(μ_{i,s},v_{i,s};\ln s)−μ_{i,s})`.
By the law of total expectation over support classes:
```
E[e^{−Y_i}] = Σ_s a_{i,s} E[e^{−Y_i}|s] ≥ Σ_s a_{i,s} exp(G_s−μ_{i,s}),
\bar G_i := μ_i + ln[Σ_s a_{i,s} exp(G_s−μ_{i,s})] ≤ g_i.
```
This uses only the observable support-class probabilities and conditional first two moments; it is valid independently of how prefixes mix. At n9, results: `Σ\bar G=0.027110716433`, shortfall vs actual gap `2.6124e−6`, and **`R_J+Σ\bar G=+.006288146333>0`**. Per-level gaps almost vanish: level2/3/6 support classes have `Y` essentially constant for each support size (so their conditional bounds are exact to ~1e−13); only level4 support-2 has internal variance (`Y` takes `.228692/.248042`), giving the residual `2.612e−6`. Thus the support-conditioned envelope **certifies R2>0 at the n9 best-R2 crystal** (margin `.006288`, not just nonnegative). The simple `G(.;ln3)` failed because it pooled support classes; accounting for support/deterministic atoms is essential.

**Possible closure of residual:** at level4 support-2, using exact atom values/two-point structure or a third-moment bound would raise the bound by `2.612e−6` to the exact gap; this is optional for positivity and not needed for the `.006288` margin.

---

## 3. All-crystals status, analytic obstruction, no overclaim

- The support-conditioned inequality `\bar G_i≤g_i` is a **valid theorem for any crystal** once its support-class masses and conditional moments are given. At the n9 bottleneck it proves `R2>0`. Other crystals (n6 K*, n6 lead K, n12/n15 direct sums, H n3 etc.) were not recomputed here; w1/w4 scan them. Since `R_J` is most negative at the n9 best-R2 shear (`−.02082257`, vs K* `−.02039812`) and R2 actual is smallest there (.006291), this is the critical test; still no distribution-free proof across all crystals.
- **Missing uniform theorem:** a lower bound on `Σ\bar G` (or on support-class moments) independent of the crystal, or verification for all crystals; support-conditioned `\bar G` depends on exact conditional moments and support-class weights, which are not known a priori. Without such a bound, no all-crystal positivity proof; no counterexample found.
- Higher moments/more detailed atomic structure can only tighten; at n9 residual `.2.6e−6` is tiny. The root mean+variance envelope failed by `.000944`; support-conditioning fixes it because most support classes are effectively atomic. No claim higher moments fail elsewhere.
- No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase32/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_envelope_support.py` → `outputs/01_envelope_support.json`, `outputs/01_run.log` | n9 C/Y conditional moments, support masses, `G(.;ln3)`, per-level `L=max_s`, support-conditioned `\bar G` and residual; all A/B numbers |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase28–31 results/synthesis, phase32 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| `G(μ,v;L)=ln[(d²e^{v/d}+v e^{-d})/(d²+v)]` is sharp mean+variance envelope (μ+ln min E e^-Y, 3-point extremal); LP audit max error 5.7e−8 | verified formula+LP | §1 |
| n9 root envelope: `ΣG(.;ln3)=.019878462866`, gap `.027113328867`, `R_J+ΣG=−.000944107234`; per-level max support all3 (active levels) so L_i=ln max_s same | exact numeric | §1; `01_envelope_support.json` |
| New support-conditioned bound `\bar G_i=μ_i+lnΣ_s a_s exp(G(μ_s,v_s;ln s)−μ_s)≤g_i`; n9 `Σ\bar G=.027110716433`, residual 2.6124e−6, **`R_J+Σ\bar G=.006288146333>0`**; certifies R2>0 at n9 best-R2 crystal in float64 | proof+exact numeric computation | §2 |
| Residual source level4 support2 internal variance; higher moments/atoms could close; not needed for positivity margin .006288 | numeric | §2 |
| All-crystal verification/uniform bound on \bar G; no distribution-free proof; no counterexample | **OPEN**; w1/w4 needed | §3 |
| Any Θ(C7) corridor movement | none | — |
